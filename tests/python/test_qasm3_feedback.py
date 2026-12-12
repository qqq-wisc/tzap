"""Compare the complete quantum channels of small O3 feedback programs.

Use the reference parser for control flow and Qiskit for individual gates.
The interpreter is deliberately limited to the two-qubit fixtures below. It
rejects unknown instructions rather than silently skipping any operation.
"""

import operator
from collections import defaultdict
from dataclasses import replace
from functools import lru_cache

import numpy as np
import pytest
import tzap

pytest.importorskip("openqasm3")
pytest.importorskip("qiskit_qasm3_import")
from openqasm3 import ast, dumps
from openqasm3.parser import parse
from qiskit.qasm3 import loads
from qiskit.quantum_info import Operator

HEADER = 'OPENQASM 3.1; include "stdgates.inc"; qubit[2] q;\n'
BINARY = {
    "==": operator.eq,
    ">": operator.gt,
    "+": operator.add,
    "-": operator.sub,
    "^": operator.xor,
    "&": operator.and_,
    "&&": operator.and_,
    "||": operator.or_,
}


def _value(expr, env):
    if isinstance(expr, ast.Identifier):
        return env[expr.name]
    if isinstance(expr, (ast.IntegerLiteral, ast.BooleanLiteral)):
        return expr.value
    if isinstance(expr, ast.UnaryExpression):
        return {"!": operator.not_, "-": operator.neg}[expr.op.name](
            _value(expr.expression, env)
        )
    if isinstance(expr, ast.BinaryExpression):
        return BINARY[expr.op.name](_value(expr.lhs, env), _value(expr.rhs, env))
    raise AssertionError(expr)


def _index(wire, env):
    assert wire.name.name == "q"
    [[index]] = wire.indices
    i = _value(index, env)
    assert i in (0, 1)
    return i


@lru_cache(None)
def _gate(statement):
    return Operator(loads(HEADER + statement)).data


def _iterations(expr, env):
    if isinstance(expr, ast.DiscreteSet):
        return [_value(x, env) for x in expr.values]
    step = _value(expr.step, env) if expr.step else 1
    stop = _value(expr.end, env) + (1 if step > 0 else -1)
    return range(_value(expr.start, env), stop, step)


class _NeedOutcome(Exception):
    """Explore both continuations of this branch."""


class _Path:
    def __init__(self, outcomes, take):
        self.bits = iter(outcomes)
        self.env = {"take": take}
        self.events = []
        self.k = np.eye(4, dtype=complex)

    def measure(self, wire, target=None, reset=False):
        i = _index(wire, self.env)
        outcome = next(self.bits, None)
        if outcome is None:
            raise _NeedOutcome
        # Measurement has Kraus operator |b><b|. For reset use |0><b|
        # and sum the two unobserved outcomes in _channels.
        local = np.zeros((2, 2))
        local[0 if reset else outcome, outcome] = 1
        op = np.kron(local, np.eye(2)) if i else np.kron(np.eye(2), local)
        self.k = op @ self.k
        if target:
            self.env[target.name] = outcome
        self.events.append(
            (
                "reset" if reset else "measure",
                i,
                (target.name, outcome) if target else None,
            )
        )

    def run(self, statements):
        for s in statements:
            if isinstance(s, ast.QuantumGate):
                wires = [
                    replace(q, indices=[[ast.IntegerLiteral(_index(q, self.env))]])
                    for q in s.qubits
                ]
                self.k = _gate(dumps(replace(s, qubits=wires))) @ self.k
            elif isinstance(s, ast.QuantumBarrier):
                self.events.append(dumps(s))
            elif isinstance(s, ast.QuantumReset):
                self.measure(s.qubits, reset=True)
            elif isinstance(s, ast.QuantumMeasurementStatement):
                self.measure(s.measure.qubit, s.target)
            elif isinstance(s, ast.ClassicalDeclaration):
                if isinstance(s.init_expression, ast.QuantumMeasurement):
                    self.measure(s.init_expression.qubit, s.identifier)
                else:
                    self.env[s.identifier.name] = _value(s.init_expression, self.env)
            elif isinstance(s, ast.ClassicalAssignment):
                name = s.lvalue.name
                rhs = _value(s.rvalue, self.env)
                self.env[name] = (
                    rhs
                    if s.op.name == "="
                    else BINARY[s.op.name[:-1]](self.env[name], rhs)
                )
            elif isinstance(s, ast.BranchingStatement):
                body = s.if_block if _value(s.condition, self.env) else s.else_block
                if signal := self.run(body):
                    return signal
            elif isinstance(s, ast.SwitchStatement):
                value = _value(s.target, self.env)
                arm = next(
                    (
                        block
                        for labels, block in s.cases
                        if value in [_value(label, self.env) for label in labels]
                    ),
                    s.default,
                )
                if arm and (signal := self.run(arm.statements)):
                    return signal
            elif isinstance(s, (ast.ForInLoop, ast.WhileLoop)):
                is_for = isinstance(s, ast.ForInLoop)
                for i in (
                    _iterations(s.set_declaration, self.env) if is_for else range(8)
                ):
                    if is_for:
                        self.env[s.identifier.name] = i
                    elif not _value(s.while_condition, self.env):
                        break
                    signal = self.run(s.block)
                    if signal == "end":
                        return signal
                    if signal == "break":
                        break
                    # Normal completion and continue both start the next iteration.
                else:
                    assert is_for, "while loop exceeded fixture bound"
                if is_for:
                    del self.env[s.identifier.name]
            elif isinstance(
                s, (ast.BreakStatement, ast.ContinueStatement, ast.EndStatement)
            ):
                return dumps(s).strip().rstrip(";")
            else:
                raise TypeError(s)
        return None


def _channels(source, take):
    program = parse(source)
    assert source.startswith(HEADER + "input bool take;")
    assert isinstance(program.statements[2], ast.IODeclaration)
    pending = [()]
    channels = defaultdict(lambda: np.zeros((16, 16), dtype=complex))
    total = np.zeros((4, 4), dtype=complex)
    while pending:
        outcomes = pending.pop()
        path = _Path(outcomes, take)
        try:
            exit_kind = path.run(program.statements[3:])
        except _NeedOutcome:
            assert len(outcomes) < 8
            pending.extend([outcomes + (0,), outcomes + (1,)])
            continue
        # The unnormalized Choi matrix includes the probability of this
        # history and its final state for every possible input density matrix.
        key = (tuple(path.events), tuple(sorted(path.env.items())), exit_kind)
        channels[key] += np.outer(path.k, path.k.conj())
        total += path.k.conj().T @ path.k
    np.testing.assert_allclose(total, np.eye(4), atol=1e-11, rtol=0)
    return channels


PROGRAMS = {
    "feedback": """
        h q[0]; cx q[0],q[1]; bit b = measure q[0];
        if (b) { t q[1]; t q[1]; cz q[0],q[1]; reset q[0]; }
        else if (take) { x q[1]; x q[1]; h q[0]; } else { z q[1]; z q[1]; }
        barrier q;
        b = measure q[1];
        if (b && take) pow(2) @ x q[0]; else pow(2) @ t q[1];
        measure q[0]; h q[1]; measure q[1] -> b;
    """,
    "loop": """
        bit b = measure q[0]; uint[8] n = 0;
        for int i in [1:-1:0] {
            h q[i]; h q[i]; ry(0.375) q[i];
            b = measure q[i];
            if (!b) continue;
            cz q[0],q[1];
            n += 1;
            if (take) break;
            x q[i]; x q[i]; z q[i];
        }
        for int j in {0, 1} { t q[j]; t q[j]; }
        switch (n) {
            case 0, 2 { x q[0]; x q[0]; cx q[0],q[1]; }
            default { reset q[1]; h q[0]; h q[0]; }
        }
    """,
    "classical": """
        bit b = measure q[1]; uint[8] n = 0;
        if (take) n = 2;
        while (n > 0) {
            n -= 1;
            cz q[0],q[1]; t q[n]; t q[n];
            b = measure q[n];
            if (b || ((n & 1) == 0)) { h q[1]; h q[1]; rx(0.25) q[0]; }
        }
        n = (n + 3) ^ 2;
        if (b && (n == 1)) { z q[n]; z q[n]; x q[n]; }
    """,
    "repeat": """
        uint[8] n = 3; bit b = measure q[0];
        while (n > 0) {
            n -= 1; cz q[0],q[1];
            h q[1]; h q[1]; cx q[0],q[1]; h q[0]; b = measure q[0];
            if (b && take) break;
            if (n == 1) continue;
            barrier q[0]; t q[1]; t q[1]; reset q[0];
        }
        if (b) end;
        h q[0]; h q[0]; negctrl @ x q[0],q[1];
    """,
}


@pytest.mark.parametrize("name", PROGRAMS)
@pytest.mark.parametrize("parallel", [False, True])
def test_o3_preserves_every_feedback_channel(name, parallel):
    source = HEADER + "input bool take;\n" + PROGRAMS[name]
    # Forced parallelism may give each gate its own chunk. Request a CZ
    # expansion so this also exercises real rewrites on many-core machines.
    result = tzap.optimize_qasm(
        source, level="O3", parallel=parallel, decompose_cz=parallel
    )
    if parallel:
        assert "cz " in source and "cz " not in result.qasm
    else:
        assert result.report.output.gates < result.report.input.gates
    for take in (False, True):
        before = _channels(source, take)
        after = _channels(result.qasm, take)
        assert before.keys() == after.keys(), result.qasm
        for key in before:
            np.testing.assert_allclose(
                before[key],
                after[key],
                atol=1e-11,
                rtol=0,
                err_msg=f"{take=}, {key=}\n{result.qasm}",
            )


def test_channel_oracle_detects_a_wrong_feedback_gate():
    source = HEADER + "input bool take; bit b = measure q[0]; if (b) x q[1];"
    before = _channels(source, True)
    after = _channels(source.replace("if (b)", "if (!b)"), True)
    assert before.keys() == after.keys()
    assert any(not np.allclose(before[key], after[key]) for key in before)
