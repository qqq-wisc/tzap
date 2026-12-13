"""Compare the complete quantum channels of small O3 feedback programs.

Use the reference parser for control flow and Qiskit for individual gates.
The interpreter is deliberately limited to the two-qubit fixtures below. It
rejects unknown instructions rather than silently skipping any operation.
"""

import operator
from collections import ChainMap, defaultdict
from dataclasses import replace
from functools import lru_cache

import numpy as np
import pytest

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
    "/": operator.truediv,
    "-": operator.sub,
    "^": operator.xor,
    "&": operator.and_,
    "&&": operator.and_,
    "||": operator.or_,
}


def _value(expr, env):
    if isinstance(expr, ast.Identifier):
        return env[expr.name]
    if isinstance(expr, ast.BitstringLiteral):
        return tuple((expr.value >> i) & 1 for i in range(expr.width))
    if isinstance(expr, ast.IndexExpression):
        [index] = expr.index
        return _value(expr.collection, env)[_value(index, env)]
    if isinstance(expr, (ast.IntegerLiteral, ast.BooleanLiteral, ast.FloatLiteral)):
        return expr.value
    if isinstance(expr, ast.UnaryExpression):
        return {"!": operator.not_, "-": operator.neg}[expr.op.name](
            _value(expr.expression, env)
        )
    if isinstance(expr, ast.BinaryExpression):
        return BINARY[expr.op.name](_value(expr.lhs, env), _value(expr.rhs, env))
    raise AssertionError(expr)


def _index(wire, env):
    if isinstance(wire, ast.Identifier):
        # A scalar alias stores the wire selected at declaration time.
        i = env[wire.name]
    elif isinstance(wire, ast.IndexExpression):
        assert wire.collection.name == "q"
        [index] = wire.index
        i = _value(index, env)
    else:
        assert wire.name.name == "q"
        [[index]] = wire.indices
        i = _value(index, env)
    assert i in (0, 1)
    return i


@lru_cache(None)
def _gate(statement):
    return Operator(loads(HEADER + statement)).data


def _iterations(expr, env):
    if isinstance(expr, ast.Identifier):
        return env[expr.name]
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
        self.env = ChainMap({"take": take})
        self.events = []
        self.k = np.eye(4, dtype=complex)

    def block(self, statements, bindings=None):
        # Iteration variables and declarations are local. An assignment
        # updates the nearest binding, including on break or continue.
        outer = self.env
        self.env = outer.new_child(bindings)
        try:
            return self.run(statements)
        finally:
            self.env = outer

    def write(self, target, value, op="="):
        index = None
        if isinstance(target, ast.IndexedIdentifier):
            [[subscript]] = target.indices
            index = _value(subscript, self.env)
            target = target.name
        name = target.name
        scope = next(frame for frame in self.env.maps if name in frame)
        old = scope[name] if index is None else scope[name][index]
        if op != "=":
            value = BINARY[op[:-1]](old, value)
        if index is None:
            scope[name] = value
            return name
        bits = list(scope[name])
        bits[index] = value
        scope[name] = tuple(bits)
        return f"{name}[{index}]"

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
        destination = self.write(target, outcome) if target else None
        self.events.append(
            (
                "reset" if reset else "measure",
                i,
                (destination, outcome) if target else None,
            )
        )

    def run(self, statements):
        for s in statements:
            if isinstance(s, ast.QuantumGate):
                wires = [
                    ast.IndexedIdentifier(
                        ast.Identifier("q"), [[ast.IntegerLiteral(_index(q, self.env))]]
                    )
                    for q in s.qubits
                ]
                args = [
                    ast.FloatLiteral(float(_value(arg, self.env)))
                    for arg in s.arguments
                ]
                self.k = _gate(dumps(replace(s, qubits=wires, arguments=args))) @ self.k
            elif isinstance(s, ast.QuantumBarrier):
                self.events.append(dumps(s))
            elif isinstance(s, ast.QuantumReset):
                self.measure(s.qubits, reset=True)
            elif isinstance(s, ast.QuantumMeasurementStatement):
                self.measure(s.measure.qubit, s.target)
            elif isinstance(s, ast.AliasStatement):
                self.env[s.target.name] = _index(s.value, self.env)
            elif isinstance(s, ast.ClassicalDeclaration):
                if isinstance(s.init_expression, ast.QuantumMeasurement):
                    self.env[s.identifier.name] = None
                    self.measure(s.init_expression.qubit, s.identifier)
                else:
                    self.env[s.identifier.name] = _value(s.init_expression, self.env)
            elif isinstance(s, ast.ClassicalAssignment):
                self.write(s.lvalue, _value(s.rvalue, self.env), s.op.name)
            elif isinstance(s, ast.BranchingStatement):
                body = s.if_block if _value(s.condition, self.env) else s.else_block
                if signal := self.block(body):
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
                if arm and (signal := self.block(arm.statements)):
                    return signal
            elif isinstance(s, (ast.ForInLoop, ast.WhileLoop)):
                is_for = isinstance(s, ast.ForInLoop)
                for i in (
                    _iterations(s.set_declaration, self.env) if is_for else range(8)
                ):
                    if not is_for and not _value(s.while_condition, self.env):
                        break
                    bindings = {s.identifier.name: i} if is_for else {}
                    signal = self.block(s.block, bindings)
                    if signal == "end":
                        return signal
                    if signal == "break":
                        break
                    # Normal completion and continue both start the next iteration.
                else:
                    assert is_for, "while loop exceeded fixture bound"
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
    "counter_writes": """
        bit[2] bits = "10";
        for int i in [0:1] {
            let saved = q[i];
            h q[i]; i = 1 - i; h q[i];
            t q[i]; bits[i] = measure q[i]; tdg q[i];
            if (bits[i] && take) { i ^= 1; x saved; }
            else { bits[i] ^= 1; }
            x q[i]; cz q[0],q[1];
            if (bits[i]) continue;
            h saved;
        }
    """,
    "nested_shadow": """
        int i = 1;
        for int i in [1:-1:0] {
            t q[i]; t q[i];
            for int i in {0, 1} {
                x q[i]; i ^= 1; x q[i];
                if (take) break;
                continue;
            }
            measure q[i]; i = 1;
            if (take) continue;
            cz q[0],q[1];
        }
        measure q[i];
    """,
    "counter_in_while": """
        int i = 1;
        for int j in [0:1] {
            while (i > 0) {
                x q[j]; j ^= 1; x q[j];
                i -= 1;
                if (take) continue;
                cz q[0],q[1];
            }
            t q[j]; t q[j]; measure q[j];
            i = 1;
        }
    """,
    "counter_feedback": """
        bit[2] bits = "01";
        for int i in {0, 1} {
            h q[i]; bits[i] = measure q[i];
            if (bits[i]) { i ^= 1; }
            t q[i]; t q[i];
            bits[i] = measure q[i];
            if (bits[i] && take) break;
            cz q[0],q[1];
        }
        if (bits[0]) x q[1];
    """,
    "mutable_loop_bit": """
        bit[2] bits = "01";
        for bit b in bits {
            if (b) x q[0];
            t q[0]; t q[0];
            b = measure q[0];
            if (b && take) continue;
            cz q[0],q[1];
        }
        if (bits[0]) h q[1];
    """,
    "mutable_angle": """
        float[64] theta = 0.25;
        for int i in [0:1] {
            rz(theta) q[i]; theta += 0.125; rz(-theta) q[i];
            if (take) { h q[i]; h q[i]; theta = -theta; continue; }
            cz q[0],q[1];
        }
    """,
    "cross_readout": """
        h q[0]; cx q[0],q[1]; t q[0]; bit b = measure q[0]; tdg q[0];
        if (b && take) { x q[1]; } else { h q[1]; }
        h q[1]; t q[1]; b = measure q[1]; t q[1];
        if (b) { cz q[0],q[1]; x q[0]; }
        t q[0]; measure q[0]; tdg q[0];
    """,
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
    import tzap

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


def test_counter_oracle_restores_outer_names_and_rebinds_after_continue():
    path = _Path([1, 0, 1], True)
    path.run(parse(PROGRAMS["nested_shadow"]).statements)
    assert path.events == [
        ("measure", 1, None),
        ("measure", 0, None),
        ("measure", 1, None),
    ]
    assert dict(path.env) == {"take": True, "i": 1}


def test_counter_oracle_snapshots_the_alias_before_the_update():
    path = _Path([0, 1], True)
    path.run(
        parse("""
        for int i in {0} {
            let saved = q[i];
            i += 1;
            measure saved;
            measure q[i];
        }
    """).statements
    )
    assert path.events == [("measure", 0, None), ("measure", 1, None)]


def test_counter_oracle_selects_destinations_after_feedback():
    path = _Path([1, 0, 0, 1], True)
    path.run(parse(PROGRAMS["counter_feedback"]).statements)
    assert path.events == [
        ("measure", 0, ("bits[0]", 1)),
        ("measure", 1, ("bits[1]", 0)),
        ("measure", 1, ("bits[1]", 0)),
        ("measure", 1, ("bits[1]", 1)),
    ]
    assert dict(path.env) == {"take": True, "bits": (1, 1)}


def test_counter_oracle_detects_cancellation_across_index_write():
    source = HEADER + "input bool take; for int i in {0} { h q[i]; i += 1; h q[i]; }"
    before = _channels(source, True)
    after = _channels(source.replace("h q[i];", ""), True)
    assert before.keys() == after.keys()
    assert any(not np.allclose(before[key], after[key]) for key in before)
