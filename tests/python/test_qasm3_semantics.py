"""Independent comparison of classical control and quantum operations."""

import random

import pytest
import tzap

openqasm3 = pytest.importorskip("openqasm3")
pytest.importorskip("qiskit_qasm3_import")
from openqasm3 import ast, dumps
from openqasm3.parser import parse
from qiskit.qasm3 import loads
from qiskit.quantum_info import Operator

HEADER = 'OPENQASM 3.1; include "stdgates.inc"; qubit[3] q;\n'


def _blocks(statements):
    """Replace each run of gates by a slot, including empty runs.

    Strip the gates out of this test's AST. The remaining tree retains
    every condition, assignment, loop bound, measurement, and reset.
    """
    gates = []
    retained = []
    for stmt in statements:
        if isinstance(stmt, ast.QuantumGate):
            gates.append(dumps(stmt))
            continue
        yield "".join(gates)
        gates.clear()
        retained.append(stmt)
        if isinstance(stmt, ast.BranchingStatement):
            yield from _blocks(stmt.if_block)
            yield from _blocks(stmt.else_block)
        elif isinstance(stmt, (ast.ForInLoop, ast.WhileLoop)):
            yield from _blocks(stmt.block)
        elif isinstance(stmt, ast.SwitchStatement):
            for _, body in stmt.cases:
                yield from _blocks(body.statements)
            if stmt.default:
                yield from _blocks(stmt.default.statements)
    statements[:] = retained
    yield "".join(gates)


@pytest.mark.parametrize("level", ["O1", "O2", "O3"])
def test_all_paths_preserve_feedback_and_unitaries(level):
    """Compare full operators on both sides of every classical operation.

    This covers both measurement outcomes and arbitrary loop counts without
    sampling a particular input state or simulating a classical compiler.
    """
    rng = random.Random(321)
    gates = [
        "h q[0];",
        "s q[1];",
        "t q[2];",
        "tdg q[2];",
        "x q[1];",
        "cx q[2],q[1];",
        "swap q[0],q[2];",
        "cswap q[2],q[1],q[0];",
        "crz(2*pi) q[1],q[2];",
        "ctrl @ p(pi/3) q[0],q[1];",
        "negctrl @ x q[1],q[2];",
        "inv @ s q[0];",
        "U(0,pi/4,0) q[1];",
        "ry(0.125) q[0];",
        "sx q[1];",
        "ccx q[1],q[0],q[2];",
    ]

    def run():
        return "h q[1]; h q[1]; " + " ".join(rng.choices(gates, k=6))

    for _ in range(4):
        source = (
            HEADER
            + f"""
        bit[3] flags;
        uint[8] n = 0;
        {run()}
        flags = measure q;
        if ((flags[0] && !flags[1]) || (uint[3](flags) == 3)) {{
            {run()}
            n = (uint[8](flags) << 1) ^ 3;
            {run()}
        }} else {{
            reset q[1];
            {run()}
        }}
        for int i in [0:2] {{
            {run()}
            flags[i] = measure q[2];
            if (!flags[i]) continue;
            switch (n & 3) {{
                case 0, 2 {{ {run()} }}
                case 1 {{ x q[0]; x q[0]; }}
                default {{ {run()} }}
            }}
        }}
        while (n > 0) {{
            {run()}
            n -= 1;
            if (n == 2) break;
            {run()}
        }}
        {run()}
        measure q -> flags;
        """
        )
        result = tzap.optimize_qasm(source, level=level, fixpoint=True)
        assert (
            result.report.numerical.synthesis_error_scope
            == "accepted_angle_per_gate_execution"
        )
        left, right = parse(source), parse(result.qasm)
        before, after = list(_blocks(left.statements)), list(_blocks(right.statements))
        assert dumps(left) == dumps(right)
        assert before != after
        for original, optimized in zip(before, after, strict=True):
            if original == optimized:
                continue
            a = Operator(loads(HEADER + original))
            b = Operator(loads(HEADER + optimized))
            assert a.equiv(b), (original, optimized)


def test_classical_parameters_and_legacy_integer_division():
    for header in ["", "OPENQASM 2.0;"]:
        result = tzap.optimize_qasm(header + "qreg bit[1]; rz(1/2) bit;", level="O1")
        assert "rz((1/2))" in result.qasm
        assert "per_input_gate" in result.report.numerical.synthesis_error_scope
    rng = random.Random(31)
    for _ in range(32):
        n, m = rng.randint(-12, 12), rng.randint(1, 9)
        source = (
            HEADER
            + f"""
        const int[16] a = {n};
        const int[16] b = {m};
        const angle[8] theta = pi/4;
        h q[0]; h q[0];
        rx(a/b) q[0]; ry(a%b) q[1]; rz(theta*3) q[2];
        """
        )
        result = tzap.optimize_qasm(source, passes=["CancelGates"])
        quotient = int(n / m)
        expected = (
            HEADER
            + f"rx({quotient}) q[0]; ry({n - quotient * m}) q[1]; rz(3*pi/4) q[2];"
        )
        # Compare against independently evaluated parameters. Import only
        # the emitted gates since Qiskit does not implement typed constants.
        body = "".join(
            dumps(s)
            for s in parse(result.qasm).statements
            if isinstance(s, ast.QuantumGate)
        )
        assert not any(name in body for name in ("a /", "a %", "theta", "h q"))
        assert Operator(loads(expected)).equiv(Operator(loads(HEADER + body))), (
            result.qasm
        )


def test_modifiers_and_relative_phase():
    # H,H forces serialization even for a lone controlled rotation. A global
    # phase of its target operation is observable on the control qubit.
    header = 'OPENQASM 3.1; include "stdgates.inc"; qubit a; qubit b; qubit c; '
    for operation in [
        "ctrl @ gphase(pi/3) a;",
        "negctrl @ gphase(pi/3) a;",
        "negctrl @ ctrl @ gphase(pi/3) a,b;",
        "ctrl @ ctrl @ x b,c,a;",
        "inv @ pow(7) @ sx b;",
        "inv @ negctrl @ rx(2*pi) b,c;",
        "ctrl @ u1(pi/4) a,b;",
        "ctrl @ phase(pi/3) a,b;",
        "u2(0.1,0.3) c;",
        "u3(0.1,0.2,0.3) c;",
        "negctrl @ negctrl @ x a,b,c;",
        "pow(-2) @ ctrl @ s a,b;",
        "ctrl @ U(pi/2,0,pi) a,b;",
    ]:
        source = header + "h a; h a; " + operation
        output = tzap.optimize_qasm(source, passes=["CancelGates"]).qasm
        assert "h a; h a;" not in output
        assert Operator(loads(source)).equiv(
            Operator(loads(output)), atol=1e-11, rtol=1e-11
        ), (source, output)


def test_large_intermediates_and_emitted_fractions_preserve_control_phase():
    for expression in [
        "9007199254740992.0 + 1.0 - 9007199254740992.0",
        "(pi + pi/18014398509481984 - pi)*18014398509481984",
        "1000000000000000.1",
    ]:
        src = HEADER + f"h q[0]; h q[0]; crz({expression}) q[0], q[1];"
        out = tzap.optimize_qasm(src, level="O1").qasm
        assert "h q[0]" not in out
        assert Operator(loads(src)).equiv(Operator(loads(out)), atol=1e-11, rtol=1e-11)


def test_negative_control_power_uses_the_zero_control_subspace():
    import numpy as np

    header = 'OPENQASM 3.1; include "stdgates.inc"; qubit a; qubit b; '
    # Construct the matrix directly. With a as the low bit, only |b=1,a=0>
    # receives the phase. Importing a powered negative control can lose its
    # polarity in some versions of the reference importer.
    for gate, ticks in [("s", 2), ("sdg", -2), ("t", 1), ("tdg", -1), ("p(pi/4)", 1)]:
        for n in [-3, -2, -1, 1, 2, 3]:
            src = header + f"h b; h b; pow({n}) @ negctrl @ {gate} a,b;"
            out = tzap.optimize_qasm(src, level="O1").qasm
            phase = np.exp(1j * ticks * n * np.pi / 4)
            expected = Operator(np.diag([1, 1, phase, 1]))
            assert expected.equiv(Operator(loads(out)), atol=1e-11, rtol=1e-11), out
