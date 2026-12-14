"""Independent full-operator checks of the emitted Clifford+T circuits."""

import itertools
import random

import pytest
import tzap

np = pytest.importorskip("numpy")
pytest.importorskip("qiskit_qasm3_import")
from qiskit.qasm3 import loads
from qiskit.quantum_info import Operator

HEADER = 'OPENQASM 3.1; include "stdgates.inc";\n'
BASE = {"h", "x", "z", "s", "sdg", "t", "tdg", "cx"}


def converted(source, keep=False, **options):
    result = tzap.optimize_qasm(
        source,
        to_clifford_t=True,
        keep_ccx=keep,
        superopt_murm_entries=512,
        **options,
    )
    out = loads(result.qasm)
    assert set(out.count_ops()) <= BASE | ({"ccx", "ccz"} if keep else set())
    return Operator(out), result.report.numerical


@pytest.mark.parametrize("keep", [False, True])
def test_native_and_nested_gates_in_every_operand_order(keep):
    source = (
        HEADER
        + "gate pair(a) u,v { ry(a) v; cy u,v; }\n"
        + "gate triple a,b,c { pair(pi/4) b,c; cswap b,c,a; }\n"
        + "qubit[3] q;\n"
    )
    for a, b, c in itertools.permutations(range(3)):
        q, r, s = (f"q[{i}]" for i in (a, b, c))
        for gates in [
            f"ch {q},{r}; cswap {r},{s},{q};",
            f"triple {s},{q},{r}; sx {s}; y {q}; swap {s},{r};",
            f"ccx {q},{r},{s}; ctrl(2) @ z {s},{q},{r};",
            f"crx(pi/2) {q},{s}; cry(-pi/2) {r},{q}; cp(pi/2) {s},{r};",
        ]:
            actual, report = converted(source + gates, keep)
            assert report.certified_syntheses == 0
            assert Operator(loads(source + gates)).equiv(actual)


@pytest.mark.parametrize("name", ["rx", "ry", "rz", "p", "crx", "cry", "crz", "cp"])
def test_numeric_rotation_bound_on_full_operator(name):
    operands = "q[1],q[0]" if name.startswith("c") else "q[1]"
    source = HEADER + f"qubit[2] q; h q[1]; {name}(pi/7) {operands}; cx q[0],q[1];"
    epsilon = 1e-5
    actual, report = converted(source, rz_epsilon=epsilon)
    assert report.certified_syntheses == 1
    relative = Operator(loads(source)).data.conj().T @ actual.data
    # Smallest circular arc containing the eigenphases. Centering this arc
    # minimizes spectral distance to identity over one common global phase.
    phases = np.sort(np.angle(np.linalg.eigvals(relative)))
    arc = 2 * np.pi - np.max(np.diff(phases, append=phases[0] + 2 * np.pi))
    assert 2 * np.sin(arc / 4) <= epsilon + 1e-12


def test_controlled_global_phase_survives_custom_expansion():
    source = (
        HEADER
        + """
        gate inner(a) u,v { gphase(a); ctrl @ gphase(a) v; ctrl(2) @ gphase(pi/2) u,v; }
        gate outer q,r { inner(pi/4) r,q; }
        qubit[2] q; h q; gphase(pi/7); outer q[0],q[1];
    """
    )
    expected = loads(HEADER + "qubit[2] q; h q; t q[0]; cp(pi/2) q[1],q[0];")
    actual, report = converted(source)
    assert Operator(expected).equiv(actual)
    assert report.certified_syntheses == 0
    with pytest.raises(tzap.OptimizationError, match="outer"):
        tzap.optimize_qasm(
            source.replace("qubit[2]", "qubit[3]").replace(
                "outer q[", "ctrl @ outer q[2],q["
            ),
            to_clifford_t=True,
        )


def test_seeded_mixed_circuits():
    rng = random.Random(8133)
    for i in range(24):
        gates = []
        for _ in range(30):
            gate = rng.choice(
                [
                    "h",
                    "x",
                    "z",
                    "s",
                    "sdg",
                    "t",
                    "tdg",
                    "cx",
                    "y",
                    "sx",
                    "ch",
                    "cy",
                    "cz",
                    "ccx",
                    "cswap",
                    "swap",
                    "rx(pi/4)",
                    "rz(pi/2)",
                    "ry(-pi/4)",
                    "crz(pi/2)",
                    "cp(pi)",
                ]
            )
            arity = (
                3
                if gate in ("ccx", "cswap")
                else 2
                if gate.startswith("c") or gate == "swap"
                else 1
            )
            args = ",".join(f"q[{q}]" for q in rng.sample(range(3), arity))
            gates.append(f"{gate} {args};")
        source = HEADER + "qubit[3] q; " + " ".join(gates)
        expected = Operator(loads(source))
        for keep in (True, False):
            actual, _ = converted(source, keep, parallel=bool(i % 2))
            assert expected.equiv(actual), source


def test_conversion_failures_and_symbolic_cancellation():
    src = HEADER + "input angle theta; qubit q; rz(theta) q;"
    with pytest.raises(tzap.OptimizationError, match="symbolic"):
        tzap.optimize_qasm(src, to_clifford_t=True)
    result = tzap.optimize_qasm(src + " rz(-theta) q;", to_clifford_t=True)
    assert "rz(" not in result.qasm
    assert result.report.numerical.certified_syntheses == 0
    with pytest.raises(ValueError, match="keep-ccx"):
        tzap.optimize_qasm(src, keep_ccx=True)
    with pytest.raises(ValueError, match="conflicts"):
        tzap.optimize_qasm(src, keep_ccx=True, to_clifford_t=True, decompose_ccx=True)


@pytest.mark.parametrize("keep", [False, True])
def test_qiskit_adapter_qasm2_basis(keep):
    from qiskit import QuantumCircuit
    from tzap.qiskit import optimize

    circuit = QuantumCircuit(3)
    circuit.ch(0, 1)
    circuit.ccx(0, 1, 2)
    circuit.swap(1, 2)
    circuit.ccz(1, 2, 0)
    circuit.cswap(0, 1, 2)
    result = optimize(
        circuit, to_clifford_t=True, keep_ccx=keep, superopt_murm_entries=512
    )
    assert set(result.count_ops()) <= BASE | ({"ccx", "ccz"} if keep else set())
    assert ("ccx" in result.count_ops()) == keep
    assert Operator(circuit).equiv(Operator(result))


@pytest.mark.parametrize("keep", [False, True])
def test_pennylane_adapter_qasm2_basis(keep):
    qml = pytest.importorskip("pennylane")
    from tzap.pennylane import optimize

    tape = qml.tape.QuantumScript(
        [qml.CH([1, 0]), qml.CSWAP([2, 0, 1]), qml.CCZ([1, 2, 0])]
    )
    (result,), _ = optimize(
        tape, to_clifford_t=True, keep_ccx=keep, superopt_murm_entries=512
    )
    names = {op.name for op in result.operations}
    assert ("Toffoli" in names) == keep
    assert not names.intersection({"CY", "CZ", "CH", "CSWAP", "SX"})
    assert Operator(qml.matrix(tape, wire_order=[0, 1, 2])).equiv(
        Operator(qml.matrix(result, wire_order=[0, 1, 2]))
    )
