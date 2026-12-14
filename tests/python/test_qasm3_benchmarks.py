"""O3 integration checks for the paired mbu and reqomp benchmark format.

Set TZAP_QASM3_BENCHMARKS to run the same checks on an external collection.
The compact examples always run. No benchmark files are written.
"""

import os
import re
from collections import defaultdict
from difflib import SequenceMatcher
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
# including custom gate bodies, measurement targets and branch braces.
GATE = re.compile(
    r"(x|cx|ccx|rccx|id|h|z|ry|U)(?:\((.*)\))? (q\[\d+\](?:, *q\[\d+\])*);"
)
WIRE = re.compile(r"q\[(\d+)\]")


def _runs(source):
    gates = []
    # Check the known, equivalent controlled-phase definitions and aliases.
    for a, b in (("a", "b"), ("_gate_q_0", "_gate_q_1")):
        body = f"""gate cu1(p0) {a}, {b} {{
  p(0.5*p0) {a};
  cx {a}, {b};
  p((-0.5)*p0) {b};
  cx {a}, {b};
  p(0.5*p0) {b};
}}"""
        source = source.replace(body, "gate cu1(lambda) a,b { cp(lambda) a,b; }")
    source = source.replace("cu1(pi/2) q[", "cp(((1.0/2.0)*pi)) q[")
    for line in source.splitlines():
        line = line.strip().replace(", ", ",")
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


class _Booleans:
    """A shared reduced ordered decision diagram. IDs 0 and 1 are constants."""

    def __init__(self):
        self.nodes = [None, None]
        self.ids = {}
        self.cache = {}

    def node(self, var, low, high):
        if low == high:
            return low
        key = var, low, high
        if key not in self.ids:
            assert len(self.nodes) < 250_000
            self.ids[key] = len(self.nodes)
            self.nodes.append(key)
        return self.ids[key]

    def apply(self, a, b, product=False):
        if a > b:
            a, b = b, a
        if a == b:
            return a if product else 0
        if not a:
            return 0 if product else b
        if a == 1 and product:
            return b
        key = (a, b, product)
        if key not in self.cache:
            var, lo, hi = self.nodes[b]
            v, x, y = self.nodes[a] if a > 1 else (var, a, a)
            if var < v:
                x = y = a
            if v < var:
                lo = hi = b
            self.cache[key] = self.node(
                min(var, v), self.apply(x, lo, product), self.apply(y, hi, product)
            )
        return self.cache[key]


def _signature(gates, wires, diagram):
    bits = {wire: diagram.node(i, 0, 1) for i, wire in enumerate(reversed(wires))}
    xor = diagram.apply

    def multiply(x, y):
        return diagram.apply(x, y, True)

    angles = defaultdict(Fraction)
    # The phase exponent modulo four consists of two Boolean bits.
    low, high = 0, 0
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
            angles[target, bits[target]] += _angle(theta)
            continue
        assert params is None
        if name == "id":
            assert not controls
            continue
        assert len(controls) == {"x": 0, "cx": 1, "ccx": 2, "rccx": 2}[name]
        # A rotated target must never act as a classical control.
        assert rotated.isdisjoint(controls)
        product = 1
        for control in controls:
            product = multiply(product, bits[control])
        if name == "rccx":
            # RCCX(a,b,t) contributes i^(a b) (-1)^(a t) before t ^= a b.
            assert target not in rotated
            high = xor(high, multiply(bits[controls[0]], bits[target]))
            high = xor(high, multiply(low, product))
            low = xor(low, product)
        bits[target] = xor(bits[target], product)
    return bits, low, high, {key: value for key, value in angles.items() if value}


def _operator(gates, wires):
    # Only the small Hadamard blocks require a dense matrix.
    assert len(wires) <= 5
    ids = {wire: i for i, wire in enumerate(sorted(wires))}
    source = HEADER + RCCX + f"qubit[{len(wires)}] q;\n"
    for name, params, operands in gates:
        assert params is None
        source += name + " " + ",".join(f"q[{ids[q]}]" for q in operands) + ";\n"
    return Operator(loads(source))


def _equivalent(a, b):
    if a == b:
        return True
    wires = dict.fromkeys(
        q
        for _, _, operands in sorted(a + b, key=lambda g: -len(g[2]))
        for q in operands
    )
    if any(name in ("h", "z") for name, _, _ in a + b):
        return len(wires) <= 5 and _operator(a, wires).equiv(
            _operator(b, wires), atol=1e-11, rtol=0
        )
    diagram = _Booleans()
    return _signature(a, wires, diagram) == _signature(b, wires, diagram)


def _compare(before, after):
    for (a, left), (b, right) in zip(_runs(before), _runs(after), strict=True):
        assert left == right
        if a == b:
            continue
        # Matching stretches are candidate cut points only. Advance just
        # when the entire preceding change is independently equivalent.
        i = j = 0
        for u, v, size in SequenceMatcher(
            None, a, b, autojunk=False
        ).get_matching_blocks():
            if _equivalent(a[i:u], b[j:v]):
                i, j = u + size, v + size
        assert (i, j) == (len(a), len(b))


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
    # Ten native unitaries, one exact custom gate, measurement and reset.
    assert result.report.input.gates == 13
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
    with pytest.warns(UserWarning, match="cu1"):
        result = _check(source)
    # Four CX operations and the internal controlled phase.
    assert result.report.input.two_qubit == 5
    assert "U(" not in result.qasm and "id q" not in result.qasm


def test_comparison_detects_wrong_controls_angles_and_boundaries():
    for prefix, suffix in [
        ("rccx q[0],q[1],q[2];", "rccx q[1],q[0],q[2];"),
        ("rccx q[0],q[1],q[2];", "ccx q[0],q[1],q[2];"),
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

    @pytest.mark.parametrize(
        "path", files, ids=[f"{p.parent.name}/{p.name}" for p in files]
    )
    def test_external_inlining(path):
        source = path.read_text(encoding="utf-8")

        # Expand the benchmark's specific nine-gate definition independently.
        # This also checks that no qubit arguments have been interchanged.
        def expand(m):
            a, b, c = m.groups()
            return f"h {c}; t {c}; cx {b},{c}; tdg {c}; cx {a},{c}; t {c}; cx {b},{c}; tdg {c}; h {c};"

        def normalized(text):
            text = "".join(text.split())
            for denominator in (2, 4):
                for sign in ("", "-"):
                    text = text.replace(
                        f"(({sign}1.0/{denominator}.0)*pi)", f"{sign}pi/{denominator}"
                    )
            return text

        reference = re.sub(
            r"rccx (q\[\d+\]), *(q\[\d+\]), *(q\[\d+\]);", expand, source
        )
        expected = tzap.optimize_qasm(reference, level="O3")
        actual = tzap.optimize_qasm(source, level="O3", inline_custom_gates=True)
        assert "rccx q[" not in actual.qasm
        assert normalized(expected.qasm) == normalized(actual.qasm)

    @pytest.mark.parametrize("keep", [False, True])
    @pytest.mark.parametrize(
        "path", files, ids=[f"{p.parent.name}/{p.name}" for p in files]
    )
    def test_external_clifford_t(path, keep):
        source = path.read_text(encoding="utf-8")
        result = tzap.optimize_qasm(
            source, level="O3", to_clifford_t=True, keep_ccx=keep
        )

        def readouts(text):
            return re.findall(
                r"(?:\w+(?:\[\d+\])?=)?(?:measure|reset)[^;]+;|if\([^)]+\)",
                "".join(text.split()),
            )

        assert readouts(source) == readouts(result.qasm)
        assert "gate rccx" not in result.qasm and "rccx q[" not in result.qasm
        # Reparse the text without asking for any further decompositions.
        parsed = tzap.optimize_qasm(result.qasm, passes=["CancelGates"])
        assert parsed.report.input.rz == 0
        allowed = {"h", "x", "z", "s", "sdg", "t", "tdg", "cx", "reset", "measure"}
        if keep:
            allowed.update(("ccx", "ctrl(2) @ z"))
        for name in re.findall(
            r"(?:^|[;{}])\s*((?:ctrl\(2\) @ )?\w+)\s+q\[", result.qasm
        ):
            assert name in allowed
