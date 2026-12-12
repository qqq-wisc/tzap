"""O3 integration checks for the paired mbu and reqomp benchmark format.

Set TZAP_QASM3_BENCHMARKS to run the same checks on an external collection.
The compact examples always run. No benchmark files are written.
"""

import os
import re
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import pytest
import tzap

pytest.importorskip("qiskit_qasm3_import")
from openqasm3.parser import parse
from qiskit.qasm3 import loads
from qiskit.quantum_info import Operator

HEADER = 'OPENQASM 3.0;\ninclude "stdgates.inc";\n'
RCCX = """gate rccx a, b, t0 {
  h t0;
  t t0;
  cx b, t0;
  tdg t0;
  cx a, t0;
  t t0;
  cx b, t0;
  tdg t0;
  h t0;
}
"""

# Each benchmark instruction occupies a line. Keep every other line fixed,
# including custom gate bodies, calls, measurement targets and branch braces.
GATE = re.compile(r"(x|cx|ccx|id|h|z|ry|U)(?:\((.*)\))? (q\[\d+\](?:, *q\[\d+\])*);")
WIRE = re.compile(r"q\[(\d+)\]")


def _runs(source):
    gates = []
    for line in source.splitlines():
        if not line.strip():
            continue
        match = GATE.fullmatch(line.strip())
        if match:
            name, args, operands = match.groups()
            gates.append((name, args, tuple(WIRE.findall(operands))))
        else:
            yield gates, line
            gates = []
    yield gates, None


def _angle(expression):
    # Changed rotations in this corpus have decimal or rational arguments.
    numerator, slash, denominator = expression.strip("()").partition("/")
    return Fraction(numerator) / (Fraction(denominator) if slash else 1)


def _signature(gates, wires):
    # A bit is a polynomial over GF(2). A monomial is a bit mask of input
    # variables. Set XOR implements addition, mask OR implements product.
    bits = {wire: {1 << i} for i, wire in enumerate(sorted(wires))}
    angles = defaultdict(Fraction)
    rotated = {q[-1] for name, _, q in gates if name in ("ry", "U")}
    for name, params, operands in gates:
        *controls, target = operands
        assert len(set(operands)) == len(operands)
        if name in ("ry", "U"):
            assert not controls
            theta, *rest = params.split(",")
            assert list(map(_angle, rest)) == ([0, 0] if name == "U" else [])
            # U(theta,0,0) = Ry(theta). Moving X past Ry reverses its
            # angle. Group rotations by the Boolean function that determines
            # the target bit immediately before each rotation.
            angles[target, frozenset(bits[target])] += _angle(theta)
            continue
        assert params is None
        if name == "id":
            assert not controls
            continue
        assert len(controls) == {"x": 0, "cx": 1, "ccx": 2}[name]
        # A rotated target must never act as a classical control.
        assert rotated.isdisjoint(controls)
        product = {0}
        for control in controls:
            previous, product = product, set()
            for left in previous:
                for right in bits[control]:
                    product ^= {left | right}
        bits[target] ^= product
    return bits, {key: value for key, value in angles.items() if value}


def _operator(gates, wires):
    # Only the small Hadamard blocks require a dense matrix.
    assert len(wires) <= 5
    ids = {wire: i for i, wire in enumerate(sorted(wires))}
    source = HEADER + f"qubit[{len(wires)}] q;\n"
    for name, params, operands in gates:
        assert params is None
        source += name + " " + ",".join(f"q[{ids[q]}]" for q in operands) + ";\n"
    return Operator(loads(source))


def _compare(before, after):
    for (a, left), (b, right) in zip(_runs(before), _runs(after), strict=True):
        assert left == right
        if a == b:
            continue
        # Strip the common prefix and suffix before allocating any matrices.
        while a and b and a[-1] == b[-1]:
            a.pop()
            b.pop()
        start = 0
        while start < min(len(a), len(b)) and a[start] == b[start]:
            start += 1
        a, b = a[start:], b[start:]
        wires = {q for _, _, operands in a + b for q in operands}
        if any(name in ("h", "z") for name, _, _ in a + b):
            assert _operator(a, wires).equiv(_operator(b, wires), atol=1e-11, rtol=0)
        else:
            assert _signature(a, wires) == _signature(b, wires)


def _check(source):
    result = tzap.optimize_qasm(source, level="O3")
    parse(result.qasm)
    _compare(source, result.qasm)
    assert tzap.optimize_qasm(result.qasm, level="O3").qasm == result.qasm
    return result


def test_mbu_feedback_keeps_custom_calls_and_correction_order():
    source = (
        HEADER
        + RCCX
        + """bit[2] mbu_m0;
qubit[801] q;
rccx q[0], q[1], q[800];
sdg q[800];
h q[800];
mbu_m0[1] = measure q[800];
reset q[800];
if (mbu_m0[1]) {
  cz q[0], q[1];
}
cx q[1], q[2];
cx q[1], q[2];
cx q[0], q[2];
if (mbu_m0[1]) {
  cz q[0], q[2];
}
h q[1];
x q[1];
h q[1];
"""
    )
    result = _check(source)
    # Ten native unitaries plus measurement and reset. No charge for rccx.
    assert result.report.input.gates == 12
    assert "cx q[1]" not in result.qasm
    assert "z q[1];" in result.qasm


def test_reqomp_local_cu1_and_large_rotations():
    source = (
        HEADER
        + RCCX
        + """gate cu1(p0) a, b {
  p(0.5*p0) a;
  cx a, b;
  p((-0.5)*p0) b;
  cx a, b;
  p(0.5*p0) b;
}
qubit[20] q;
rccx q[0], q[1], q[19];
cu1(pi/2) q[19], q[18];
cx q[19], q[18];
U(32.5, 0, 0) q[18];
cx q[19], q[18];
U(-32.5, 0, 0) q[18];
id q[18];
cx q[19], q[18];
U(-3.0, 0, 0) q[18];
cx q[19], q[18];
U(3.0, 0, 0) q[18];
ccx q[19], q[0], q[18];
ry(270549120.0) q[18];
ry(-270549120.0) q[18];
"""
    )
    result = _check(source)
    # Only the four CX gates count as two-qubit operations. A locally
    # defined cu1 must not be counted or rewritten as a native CP.
    assert result.report.input.two_qubit == 4
    assert "U(" not in result.qasm and "id q" not in result.qasm


def test_comparison_detects_wrong_controls_angles_and_boundaries():
    for prefix, suffix in [
        ("cx q[0],q[1];", "cx q[1],q[0];"),
        ("ccx q[0],q[1],q[2];", "cx q[1],q[2];"),
        ("ry(1.0) q[0];", "ry(-1.0) q[0];"),
        ("x q[0];\nreset q[0];", "reset q[0];\nx q[0];"),
    ]:
        with pytest.raises(AssertionError):
            _compare(prefix, suffix)


if root := os.getenv("TZAP_QASM3_BENCHMARKS"):
    files = sorted(Path(root).glob("*/*.qasm3"))
    if not files:
        raise ValueError(f"No benchmark pairs under {root}")

    @pytest.mark.parametrize(
        "path", files, ids=[f"{p.parent.name}/{p.name}" for p in files]
    )
    def test_external_benchmark(path):
        _check(path.read_text(encoding="utf-8"))
