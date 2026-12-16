import math
from pathlib import Path

import numpy as np
import pennylane as qml
import pytest
from pennylane import numpy as pnp
from tzap import optimize_qasm
from tzap import pennylane as tzap_pennylane
from tzap.pennylane import (
    PennyLaneError,
    _concrete_angle,
    _output_operations,
    _tape_to_qasm,
    optimize,
    tzap_transform,
)


def transform_tape(tape, **options):
    batch, postprocessing = optimize(tape, **options)
    assert len(batch) == 1
    return batch[0], postprocessing


def operation_names(tape):
    return [operation.name for operation in tape.operations]


def test_transform_optimizes_a_quantum_script():
    tape = qml.tape.QuantumScript(
        [
            qml.Hadamard("wire"),
            qml.Hadamard("wire"),
            qml.T(7),
            qml.T(7),
        ],
        [qml.probs(wires=["wire", 7])],
    )

    transformed, _ = transform_tape(tape, level="O1")

    assert operation_names(transformed) == ["S"]
    assert list(transformed.operations[0].wires) == [7]


def test_transform_alias_and_exports():
    from tzap import pennylane

    assert tzap_transform is optimize
    assert set(pennylane.__all__) == {
        "PennyLaneError",
        "optimize",
        "tzap_transform",
    }


def test_null_postprocessing_returns_the_single_execution_result():
    tape = qml.tape.QuantumScript([qml.PauliX(0)], [qml.probs(wires=0)])

    _, postprocessing = transform_tape(tape, level="O1")

    result = np.array([0.0, 1.0])
    assert postprocessing([result]) is result


def test_terminal_measurements_and_observables_are_preserved():
    measurements = [
        qml.expval(qml.PauliZ("alice")),
        qml.var(qml.PauliX("bob")),
        qml.probs(wires=["alice", "bob"]),
    ]
    tape = qml.tape.QuantumScript(
        [qml.Hadamard("alice"), qml.Hadamard("alice")],
        measurements,
    )

    transformed, _ = transform_tape(tape, level="O1")

    assert transformed.measurements == tape.measurements
    assert operation_names(transformed) == []


def test_shots_are_preserved():
    tape = qml.tape.QuantumScript(
        [qml.PauliX(0)],
        [qml.sample(wires=0)],
        shots=[(10, 2), 25],
    )

    transformed, _ = transform_tape(tape, level="O1")

    assert transformed.shots == tape.shots


def test_arbitrary_hashable_wire_labels_round_trip():
    labels = ("left", -3, ("ancilla", 1))
    tape = qml.tape.QuantumScript(
        [
            qml.CNOT(wires=[labels[0], labels[1]]),
            qml.CZ(wires=[labels[1], labels[2]]),
        ],
        [qml.probs(wires=labels)],
    )

    transformed, _ = transform_tape(tape, passes=["CancelGates"])

    assert [tuple(operation.wires) for operation in transformed.operations] == [
        (labels[0], labels[1]),
        (labels[1], labels[2]),
    ]


def test_measurement_only_wires_are_included_in_native_mapping():
    tape = qml.tape.QuantumScript([], [qml.probs(wires=["unused", 9])])

    qasm, wires, _ = _tape_to_qasm(tape)
    transformed, _ = transform_tape(tape, level="O1")

    assert wires == ("unused", 9)
    assert "qreg q[2];" in qasm
    assert transformed.measurements == tape.measurements


def test_wireless_empty_tape_round_trip():
    tape = qml.tape.QuantumScript()

    transformed, _ = transform_tape(tape, level="O1")

    assert transformed.operations == []
    assert transformed.measurements == []


def test_every_supported_operation_crosses_the_bridge():
    tape = qml.tape.QuantumScript(
        [
            qml.PauliX(0),
            qml.Hadamard(1),
            qml.S(2),
            qml.adjoint(qml.S(3)),
            qml.PauliZ(4),
            qml.T(5),
            qml.adjoint(qml.T(6)),
            qml.RZ(0.321, wires=7),
            qml.CNOT(wires=[8, 9]),
            qml.CZ(wires=[10, 11]),
            qml.Toffoli(wires=[0, 1, 2]),
            qml.CCZ(wires=[3, 4, 5]),
        ],
        [qml.probs(wires=range(12))],
    )

    transformed, _ = transform_tape(tape, passes=["CancelGates"])

    assert sorted(operation_names(transformed)) == sorted(operation_names(tape))


def test_native_qasm_bridge_uses_expected_gate_names():
    tape = qml.tape.QuantumScript(
        [
            qml.PauliX("a"),
            qml.adjoint(qml.S("a")),
            qml.adjoint(qml.T("a")),
            qml.RZ(-0.25, wires="a"),
            qml.CNOT(wires=["a", "b"]),
            qml.CCZ(wires=["a", "b", "c"]),
        ]
    )

    qasm, wires, phases = _tape_to_qasm(tape)

    assert wires == ("a", "b", "c")
    assert phases == ()
    assert "x q[0];" in qasm
    assert "sdg q[0];" in qasm
    assert "tdg q[0];" in qasm
    assert "rz((-1/4)) q[0];" in qasm
    assert "cx q[0],q[1];" in qasm
    assert "ccz q[0],q[1],q[2];" in qasm


def test_output_bridge_reconstructs_every_gate():
    qasm = """\
OPENQASM 2.0;
include "qelib1.inc";
qreg q[3];
x q[0];
h q[0];
s q[0];
sdg q[0];
z q[0];
t q[0];
tdg q[0];
rz(0.125) q[0];
cx q[0],q[1];
cz q[0],q[1];
ccx q[0],q[1],q[2];
ccz q[0],q[1],q[2];
"""

    operations = _output_operations(qasm, ("a", "b", "c"))

    assert [operation.name for operation in operations] == [
        "PauliX",
        "Hadamard",
        "S",
        "Adjoint(S)",
        "PauliZ",
        "T",
        "Adjoint(T)",
        "RZ",
        "CNOT",
        "CZ",
        "Toffoli",
        "CCZ",
    ]
    assert list(operations[-1].wires) == ["a", "b", "c"]


def test_existing_global_phase_is_preserved():
    phase = qml.GlobalPhase(0.432)
    tape = qml.tape.QuantumScript(
        [qml.Hadamard(0), phase, qml.Hadamard(0)],
        [qml.probs(wires=0)],
    )

    transformed, _ = transform_tape(tape, level="O1")

    assert len(transformed.operations) == 1
    assert transformed.operations[0] is phase


def test_trainable_global_phase_is_preserved_without_converting_to_float():
    phase = pnp.array(0.2, requires_grad=True)
    tape = qml.tape.QuantumScript(
        [qml.GlobalPhase(phase), qml.PauliX(0)],
        [qml.probs(wires=0)],
    )

    transformed, _ = transform_tape(tape, level="O1")

    assert transformed.operations[0].data[0] is phase


def test_bound_non_trainable_rz_round_trips():
    angle = np.float64(-0.123456789)
    tape = qml.tape.QuantumScript([qml.RZ(angle, wires="q")])

    transformed, _ = transform_tape(tape, passes=["CancelGates"])

    assert transformed.operations[0].data[0] == pytest.approx(float(angle))
    assert list(transformed.operations[0].wires) == ["q"]


def test_trainable_rz_is_rejected_to_protect_autodiff():
    angle = pnp.array(0.2, requires_grad=True)
    tape = qml.tape.QuantumScript([qml.RZ(angle, wires=0)])

    with pytest.raises(PennyLaneError, match="non-trainable.*autodiff"):
        optimize(tape, level="O1")


@pytest.mark.parametrize("angle", [math.inf, -math.inf, math.nan])
def test_non_finite_rz_is_rejected(angle):
    tape = qml.tape.QuantumScript([qml.RZ(angle, wires=0)])

    with pytest.raises(PennyLaneError, match="finite RZ"):
        optimize(tape, level="O1")


def test_non_scalar_rz_is_rejected():
    tape = qml.tape.QuantumScript([qml.RZ(np.array([0.1, 0.2]), wires=0)])

    with pytest.raises(PennyLaneError, match="real scalars"):
        optimize(tape, level="O1")


def test_rz_without_an_angle_is_rejected():
    class MissingAngle:
        data = ()

    with pytest.raises(PennyLaneError, match="exactly one angle"):
        _concrete_angle(MissingAngle())


def test_supported_operation_with_wrong_arity_is_rejected(monkeypatch):
    tape = qml.tape.QuantumScript([qml.PauliX(0)])
    monkeypatch.setattr(tzap_pennylane, "_operation_name", lambda _operation: "cx")

    with pytest.raises(PennyLaneError, match="1 wires, expected 2"):
        _tape_to_qasm(tape)


@pytest.mark.parametrize(
    "operation",
    [
        qml.Identity(wires=0),
        qml.adjoint(qml.Hadamard(0)),
        qml.BasisState(np.array([1]), wires=0),
    ],
)
def test_unsupported_operations_have_actionable_errors(operation):
    tape = qml.tape.QuantumScript([operation])

    with pytest.raises(PennyLaneError, match="does not support PennyLane operation"):
        optimize(tape, level="O1")


def test_unconditioned_mid_circuit_measurement_is_preserved():
    operation = qml.measurements.MidMeasureMP(wires=0)
    tape = qml.tape.QuantumScript(
        [qml.T(0), qml.T(0), operation],
        [qml.probs(wires=0)],
    )

    transformed, _ = transform_tape(tape, level="O1")

    assert operation_names(transformed) == ["S", "MidMeasureMP"]
    assert transformed.operations[-1] is operation


def test_output_bridge_reconstructs_measurement_without_original_tape_metadata():
    operations = _output_operations(
        "measure q[0] -> c[0];",
        ("wire",),
    )

    assert len(operations) == 1
    assert isinstance(operations[0], qml.measurements.MidMeasureMP)
    assert list(operations[0].wires) == ["wire"]


def test_output_bridge_reconstructs_standalone_reset():
    operations = _output_operations("reset q[0];", ("wire",))

    assert len(operations) == 1
    assert isinstance(operations[0], qml.measurements.MidMeasureMP)
    assert operations[0].reset
    assert list(operations[0].wires) == ["wire"]


def test_output_bridge_rejects_unknown_native_operation():
    with pytest.raises(PennyLaneError, match="unsupported.*'unknown'"):
        _output_operations("unknown q[0];", ("wire",))


def test_qnode_unconditioned_mid_circuit_measurement_executes():
    # Analytic execution defers the measurement onto an auxiliary wire.
    device = qml.device("default.qubit", wires=3)

    @optimize(level="O1")
    @qml.qnode(device)
    def circuit():
        qml.Hadamard(0)
        qml.measure(0)
        return qml.probs(wires=[0, 1])

    assert np.allclose(circuit(), np.array([0.5, 0.0, 0.5, 0.0]))


def test_reset_is_preserved_and_executes():
    reset = qml.measurements.MidMeasureMP(wires=0, reset=True)
    tape = qml.tape.QuantumScript(
        [qml.PauliX(0), reset],
        [qml.probs(wires=0)],
    )

    transformed, _ = transform_tape(tape, level="O1")

    assert transformed.operations[-1] is reset
    assert transformed.operations[-1].reset

    # Analytic execution defers the reset's measurement onto an auxiliary wire.
    device = qml.device("default.qubit", wires=2)

    @optimize(level="O1")
    @qml.qnode(device)
    def circuit():
        qml.PauliX(0)
        qml.measure(0, reset=True)
        return qml.probs(wires=0)

    assert np.allclose(circuit(), np.array([1.0, 0.0]))


def test_postselection_is_rejected_as_dynamic():
    tape = qml.tape.QuantumScript(
        [qml.measurements.MidMeasureMP(wires=0, postselect=1)],
        [qml.probs(wires=0)],
    )

    with pytest.raises(PennyLaneError, match="dynamic circuits.*postselection"):
        optimize(tape, level="O1")


def test_qnode_classical_feed_forward_is_rejected():
    device = qml.device("default.qubit", wires=2)

    @optimize(level="O1")
    @qml.qnode(device)
    def circuit():
        measurement = qml.measure(0)
        qml.cond(measurement, qml.PauliX)(1)
        return qml.probs(wires=[0, 1])

    with pytest.raises(PennyLaneError, match="dynamic circuits"):
        circuit()


def test_decompose_cz_option_reaches_native_optimizer():
    tape = qml.tape.QuantumScript([qml.CZ(wires=["a", "b"])])

    transformed, _ = transform_tape(tape, level="O1", decompose_cz=True)

    assert operation_names(transformed) == ["Hadamard", "CNOT", "Hadamard"]


def test_default_pipeline_preserves_toffoli_and_ccz():
    tape = qml.tape.QuantumScript(
        [
            qml.Toffoli(wires=[0, 1, 2]),
            qml.CCZ(wires=[0, 1, 2]),
        ]
    )

    transformed, _ = transform_tape(tape, level="O1")

    assert operation_names(transformed) == ["Toffoli", "CCZ"]


def test_decompose_ccx_option_removes_toffoli_and_ccz():
    tape = qml.tape.QuantumScript(
        [
            qml.Toffoli(wires=[0, 1, 2]),
            qml.CCZ(wires=[0, 1, 2]),
        ]
    )

    transformed, _ = transform_tape(
        tape,
        level="O1",
        decompose_ccx=True,
        superopt_gates="base",
    )

    assert "Toffoli" not in operation_names(transformed)
    assert "CCZ" not in operation_names(transformed)
    assert len(transformed.operations) > 2


def test_decompose_rz_option_removes_rz():
    tape = qml.tape.QuantumScript([qml.RZ(0.321, wires=0)])

    transformed, _ = transform_tape(
        tape,
        level="O1",
        decompose_rz=True,
        rz_epsilon=1e-3,
    )

    assert "RZ" not in operation_names(transformed)
    assert transformed.operations


def test_custom_pipeline_accepts_pass_generator():
    tape = qml.tape.QuantumScript([qml.T(0), qml.T(0)])
    passes = (name for name in ["CancelGates", "PhaseFoldRand"])

    transformed, _ = transform_tape(tape, passes=passes)

    assert operation_names(transformed) == ["S"]


@pytest.mark.parametrize("level", ["O1", "O2", "O3"])
def test_standard_optimization_levels(level):
    tape = qml.tape.QuantumScript([qml.PauliX(0), qml.PauliX(0)])

    transformed, _ = transform_tape(tape, level=level)

    assert transformed.operations == []


def test_invalid_optimizer_options_propagate():
    tape = qml.tape.QuantumScript([qml.PauliX(0)])

    with pytest.raises(ValueError, match="optimization level"):
        optimize(tape, level="invalid")


def test_parallel_transform_path():
    tape = qml.tape.QuantumScript(
        [qml.PauliX(0), qml.PauliX(0)],
        [qml.probs(wires=0)],
    )

    transformed, _ = transform_tape(tape, level="O1", parallel=True)

    # Map-reduce chunking is permitted to optimize independently; this checks
    # that the transformed tape remains executable and measurements survive.
    assert transformed.measurements == tape.measurements
    assert all(
        isinstance(operation, qml.PauliX) for operation in transformed.operations
    )


def test_qnode_decorator_executes_optimized_circuit():
    device = qml.device("default.qubit", wires=2)

    @optimize(level="O1")
    @qml.qnode(device)
    def circuit():
        qml.Hadamard(0)
        qml.Hadamard(0)
        qml.T(1)
        qml.T(1)
        return qml.probs(wires=[0, 1])

    assert np.allclose(circuit(), np.array([1.0, 0.0, 0.0, 0.0]))
    assert "S" in qml.draw(circuit)()
    assert "H" not in qml.draw(circuit)()


def test_qnode_transform_preserves_expectation_value():
    device = qml.device("default.qubit", wires=2)

    @qml.qnode(device)
    def original():
        qml.Hadamard(0)
        qml.CNOT(wires=[0, 1])
        qml.T(1)
        qml.T(1)
        return qml.expval(qml.PauliZ(0) @ qml.PauliZ(1))

    transformed = optimize(original, level="O1")

    assert transformed() == pytest.approx(original())


def test_qnode_with_trainable_rz_fails_clearly_at_execution():
    device = qml.device("default.qubit", wires=1)

    @optimize(level="O1")
    @qml.qnode(device, interface="autograd")
    def circuit(angle):
        qml.RZ(angle, wires=0)
        return qml.expval(qml.PauliX(0))

    with pytest.raises(PennyLaneError, match="autodiff"):
        circuit(pnp.array(0.2, requires_grad=True))


def test_transformed_and_original_tapes_have_same_unitary():
    tape = qml.tape.QuantumScript(
        [
            qml.Hadamard(0),
            qml.CNOT(wires=[0, 1]),
            qml.T(1),
            qml.T(1),
            qml.CZ(wires=[0, 1]),
        ]
    )

    transformed, _ = transform_tape(tape, level="O3")

    original_matrix = qml.matrix(tape, wire_order=[0, 1])
    transformed_matrix = qml.matrix(transformed, wire_order=[0, 1])
    phase = (
        original_matrix.flat[np.argmax(np.abs(original_matrix))]
        / (transformed_matrix.flat[np.argmax(np.abs(original_matrix))])
    )
    assert np.allclose(original_matrix, phase * transformed_matrix)


def test_laplacian_filter_matches_native_pipeline():
    benchmark = (
        Path(__file__).parents[2] / "benchmarks" / "cobble-t" / "laplacian-filter.qasm"
    )
    source_qasm = benchmark.read_text(encoding="utf-8")
    tape = qml.tape.QuantumScript(_output_operations(source_qasm, tuple(range(11))))

    transformed, _ = transform_tape(tape, level="O3")
    native = optimize_qasm(source_qasm, level="O3")
    native_operations = _output_operations(native.qasm, tuple(range(11)))

    assert _operation_signatures(transformed.operations) == _operation_signatures(
        native_operations
    )
    assert len(transformed.operations) == 26_420


def _operation_signatures(operations):
    return [
        (
            operation.name,
            tuple(operation.wires),
            tuple(float(parameter) for parameter in operation.data),
        )
        for operation in operations
    ]


@pytest.mark.parametrize("option", [None, "decompose_rotations", "decompose_rz"])
def test_all_rotation_axes_roundtrip_and_decompose(option):
    tape = qml.tape.QuantumScript(
        [
            qml.Hadamard(0),
            qml.RX(-0.73, 0),
            qml.CNOT([0, 1]),
            qml.RY(1.39, 1),
            qml.RZ(0.37, 0),
        ]
    )
    kwargs = {} if option is None else {option: True}
    output, _ = transform_tape(tape, level="O1", rz_epsilon=1e-3, **kwargs)
    expected = qml.matrix(tape, wire_order=[0, 1])
    actual = qml.matrix(output, wire_order=[0, 1])
    index = np.argmax(np.abs(expected))
    phase = expected.flat[index] / actual.flat[index]
    phase /= abs(phase)
    assert np.allclose(expected, phase * actual, atol=4e-3)
    if option:
        assert not any(op.name in ("RX", "RY", "RZ") for op in output.operations)
    else:
        assert {"RX", "RY", "RZ"}.issubset(operation_names(output))


@pytest.mark.parametrize(
    "operation",
    [
        qml.PhaseShift(0.73, wires=2),
        qml.PauliY(2),
        qml.SX(2),
        qml.SWAP([2, 0]),
        qml.CY([2, 0]),
        qml.CH([2, 0]),
        qml.ControlledPhaseShift(0.73, [2, 0]),
        qml.CRX(0.73, [2, 0]),
        qml.CRY(0.73, [2, 0]),
        qml.CRZ(0.73, [2, 0]),
        qml.CSWAP([2, 0, 1]),
    ],
)
def test_native_standard_gate_transport_preserves_unitary(operation):
    tape = qml.tape.QuantumScript([qml.Hadamard(0), qml.Hadamard(2), operation])
    transformed, _ = transform_tape(tape, level="O1")
    actual = qml.matrix(transformed, wire_order=[0, 1, 2])
    expected = qml.matrix(tape, wire_order=[0, 1, 2])
    overlap = np.vdot(expected, actual)
    assert np.allclose(actual, expected * overlap / abs(overlap), atol=1e-12)
    if operation.num_params:
        lowered, _ = transform_tape(
            tape, level="O1", decompose_rotations=True, rz_epsilon=1e-4
        )
        assert not any(op.num_params for op in lowered.operations)
        actual = qml.matrix(lowered, wire_order=[0, 1, 2])
        overlap = np.vdot(expected, actual)
        assert np.allclose(actual, expected * overlap / abs(overlap), atol=1e-4)


@pytest.mark.parametrize("strict", [False, True])
@pytest.mark.parametrize("device_wires", [None, ["extra", "c", "b", "a"]])
def test_implicit_probabilities_preserve_wire_order(strict, device_wires):
    @qml.qnode(qml.device("default.qubit", wires=device_wires))
    def circuit():
        qml.CSWAP(["a", "b", "c"])
        qml.X("a")
        return qml.probs()

    result = optimize(circuit, level="O1", to_clifford_t=strict)
    np.testing.assert_allclose(result(), circuit(), atol=1e-12)


@pytest.mark.parametrize("device_wires", [None, 3])
@pytest.mark.parametrize("all_cancel", [False, True])
def test_implicit_measurements_keep_cancelled_wires(device_wires, all_cancel):
    @qml.qnode(qml.device("default.qubit", wires=device_wires))
    def circuit():
        qml.X(0)
        qml.X(0)
        qml.X(1)
        if all_cancel:
            qml.X(1)
        return qml.probs(), qml.state()

    transformed = optimize(circuit, level="O1", to_clifford_t=True)
    for actual, expected in zip(transformed(), circuit()):
        np.testing.assert_allclose(actual, expected, atol=1e-12)


@pytest.mark.parametrize("level", ["O1", "O3"])
def test_noncomputational_readout_cannot_let_z_phases_cancel(level):
    ftqc = pytest.importorskip("pennylane.ftqc")
    with qml.tape.QuantumTape() as tape:
        qml.Hadamard(0)
        qml.Z(0)
        m = ftqc.measure_x(0)
        qml.Z(0)
        qml.expval(m)

    with pytest.raises(PennyLaneError, match="computational-basis"):
        optimize(tape, level=level)

    # With the readout explicitly diagonalized, the result must stay one.
    (diagonal,), _ = ftqc.diagonalize_mcms(tape)
    out, _ = transform_tape(diagonal, level=level)
    (result,) = qml.execute([out], qml.device("default.qubit"))
    assert result == pytest.approx(1.0)


def test_gate_subclasses_cannot_inherit_a_standard_gate_translation():
    class DoubleRX(qml.RX):
        @staticmethod
        def compute_matrix(theta):
            return qml.RX.compute_matrix(2 * theta)

    class CustomS(qml.S):
        @staticmethod
        def compute_matrix():
            return qml.X.compute_matrix()

    for op in [DoubleRX(1.0, 0), qml.adjoint(CustomS(0))]:
        with pytest.raises(PennyLaneError, match="does not support"):
            optimize(qml.tape.QuantumScript([op]), level="O1")


@pytest.mark.parametrize("angle", [np.array([0.45]), np.complex128(0.1j)])
def test_scalar_conversion_cannot_drop_a_batch_dimension_or_imaginary_part(angle):
    tape = qml.tape.QuantumScript([qml.RX(angle, 0)], [qml.probs(wires=0)])
    with pytest.raises(PennyLaneError, match="real scalars"):
        optimize(tape, level="O1")


@pytest.mark.parametrize("label", [("a",), ("a", "b"), frozenset({"a"})])
def test_iterable_label_is_one_wire(label):
    tape = qml.tape.QuantumScript([qml.X(wires=[label])], [qml.probs(wires=[label])])
    out, _ = transform_tape(tape, level="O1")
    assert out.wires == tape.wires
    before, after = qml.execute([tape, out], qml.device("default.qubit"))
    np.testing.assert_allclose(after, before)


@pytest.mark.parametrize("keep_a", [True, False])
def test_optimized_helper_preserves_implicit_caller_readout(keep_a):
    def helper():
        qml.H("a")
        qml.H("a")
        qml.X("b")
        if keep_a:
            qml.Z("a")

    def evaluate(fn):
        @qml.qnode(qml.device("default.qubit"))
        def circuit():
            fn()
            return qml.probs()

        return circuit()

    # The implicit wire order is (a, b), so flipping b prepares |01⟩.
    for fn in (helper, optimize(helper, level="O1")):
        np.testing.assert_allclose(evaluate(fn), [0, 1, 0, 0], rtol=0, atol=1e-12)


def test_trainable_float_selected_for_parameter_shift_is_rejected():
    tape = qml.tape.QuantumScript(
        [qml.H(0), qml.RZ(0.25, 0), qml.X(0), qml.RZ(0.5, 0), qml.H(0)],
        [qml.expval(qml.Z(0))],
        trainable_params=[0],
    )
    with pytest.raises(PennyLaneError, match="non-trainable"):
        optimize(tape, level="O1")
    tape.trainable_params = []
    out, _ = transform_tape(tape, level="O1")
    assert out.trainable_params == []


def test_trainable_phase_and_observable_indices_survive_cancellation():
    tape = qml.tape.QuantumScript(
        [qml.RZ(0.25, 0), qml.RZ(-0.25, 0), qml.GlobalPhase(0.2)],
        [qml.expval(qml.s_prod(0.3, qml.Z(0)))],
        trainable_params=[2, 3],
    )
    out, _ = transform_tape(tape, level="O1")
    assert out.get_parameters() == [0.2, 0.3]
