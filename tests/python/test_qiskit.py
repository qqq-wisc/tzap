import math
from pathlib import Path

import pytest
import qiskit
import tzap.qiskit as tzap_qiskit
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, qasm2
from qiskit.circuit import Gate, Instruction, Parameter
from qiskit.circuit.library import CXGate
from qiskit.converters import circuit_to_dag, dag_to_circuit
from qiskit.dagcircuit import DAGCircuit
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager
from qiskit.transpiler.basepasses import TransformationPass
from qiskit.transpiler.exceptions import TranspilerError
from tzap import optimize_qasm
from tzap.qiskit import TzapPass, _dag_to_qasm, optimize


def test_pass_has_qiskit_transformation_pass_contract():
    pass_ = TzapPass(level="O1")

    assert isinstance(pass_, TransformationPass)
    assert pass_.is_transformation_pass
    assert not pass_.is_analysis_pass
    assert tzap_qiskit.__all__ == ["TzapPass", "optimize"]


def test_transformation_pass_optimizes_and_preserves_structure():
    qreg = QuantumRegister(2, "logical")
    creg = ClassicalRegister(1, "readout")
    circuit = QuantumCircuit(
        qreg,
        creg,
        name="kept-name",
        global_phase=math.pi / 7,
        metadata={"purpose": "test"},
    )
    circuit.h(qreg[0])
    circuit.h(qreg[0])
    circuit.t(qreg[1])
    circuit.t(qreg[1])
    circuit.measure(qreg[1], creg[0])

    optimized = PassManager([TzapPass(level="O1")]).run(circuit)

    assert optimized.count_ops() == {"s": 1, "measure": 1}
    assert optimized.name == "kept-name"
    assert optimized.metadata == {"purpose": "test"}
    assert float(optimized.global_phase) == pytest.approx(math.pi / 7)
    assert [register.name for register in optimized.qregs] == ["logical"]
    assert [register.name for register in optimized.cregs] == ["readout"]


def test_pass_and_convenience_function():
    circuit = QuantumCircuit(1)
    circuit.x(0)
    circuit.x(0)

    assert isinstance(TzapPass(level="O1"), TransformationPass)
    assert len(optimize(circuit, level="O1").data) == 0


def test_convenience_function_does_not_mutate_input():
    circuit = QuantumCircuit(1)
    circuit.h(0)
    circuit.h(0)

    optimized = optimize(circuit, level="O1")

    assert len(circuit.data) == 2
    assert len(optimized.data) == 0


def test_run_accepts_and_returns_a_dag():
    circuit = QuantumCircuit(1)
    circuit.x(0)
    circuit.x(0)

    output = TzapPass(level="O1").run(circuit_to_dag(circuit))

    assert isinstance(output, DAGCircuit)
    assert len(output.op_nodes()) == 0


def test_run_serializes_before_no_copy_conversions(monkeypatch):
    circuit = QuantumCircuit(1)
    circuit.x(0)
    circuit.x(0)
    dag = circuit_to_dag(circuit)
    events = []

    def record_dag_to_qasm(input_dag):
        events.append(("dag_to_qasm", None))
        return _dag_to_qasm(input_dag)

    def record_dag_to_circuit(input_dag, *, copy_operations=True):
        events.append(("dag_to_circuit", copy_operations))
        return dag_to_circuit(input_dag, copy_operations=copy_operations)

    def record_circuit_to_dag(input_circuit, *, copy_operations=True):
        events.append(("circuit_to_dag", copy_operations))
        return circuit_to_dag(input_circuit, copy_operations=copy_operations)

    monkeypatch.setattr(tzap_qiskit, "_dag_to_qasm", record_dag_to_qasm)
    monkeypatch.setattr(tzap_qiskit, "dag_to_circuit", record_dag_to_circuit)
    monkeypatch.setattr(tzap_qiskit, "circuit_to_dag", record_circuit_to_dag)

    output = TzapPass(level="O1").run(dag)

    assert len(output.op_nodes()) == 0
    assert events == [
        ("dag_to_qasm", None),
        ("dag_to_circuit", False),
        ("circuit_to_dag", False),
    ]


def test_empty_qiskit_circuit_round_trip():
    circuit = QuantumCircuit(3, name="empty", metadata={"empty": True})

    optimized = optimize(circuit, level="O1")

    assert optimized.num_qubits == 3
    assert len(optimized.data) == 0
    assert optimized.name == "empty"
    assert optimized.metadata == {"empty": True}


def test_every_supported_qiskit_operation_round_trips():
    circuit = QuantumCircuit(14, 1)
    circuit.x(0)
    circuit.h(1)
    circuit.s(2)
    circuit.sdg(3)
    circuit.z(4)
    circuit.t(5)
    circuit.tdg(6)
    circuit.rz(0.321, 7)
    circuit.cx(8, 9)
    circuit.cz(10, 11)
    circuit.ccx(0, 1, 2)
    circuit.ccz(3, 4, 5)
    circuit.reset(12)
    circuit.measure(13, 0)

    optimized = optimize(circuit, passes=["CancelGates"])

    assert dict(optimized.count_ops()) == dict(circuit.count_ops())
    assert _canonical_operations(optimized) == _canonical_operations(circuit)


def test_bound_numeric_rz_round_trips():
    circuit = QuantumCircuit(1)
    circuit.rz(-0.123456789, 0)

    optimized = optimize(circuit, passes=["CancelGates"])

    assert float(optimized.data[0].operation.params[0]) == pytest.approx(-0.123456789)


def test_decompose_cz_option_reaches_native_optimizer():
    circuit = QuantumCircuit(2)
    circuit.cz(0, 1)

    optimized = optimize(circuit, level="O1", decompose_cz=True)

    assert "cz" not in optimized.count_ops()
    assert optimized.count_ops() == {"h": 2, "cx": 1}


def test_default_qiskit_pipeline_preserves_native_toffoli_gates():
    circuit = QuantumCircuit(3)
    circuit.ccx(0, 1, 2)
    circuit.ccz(0, 1, 2)

    optimized = optimize(circuit, level="O1")

    assert optimized.count_ops() == {"ccx": 1, "ccz": 1}


def test_qiskit_decompose_ccx_option_removes_toffoli_gates():
    circuit = QuantumCircuit(3)
    circuit.ccx(0, 1, 2)
    circuit.ccz(0, 1, 2)

    optimized = optimize(
        circuit,
        level="O1",
        decompose_ccx=True,
        superopt_gates="base",
    )

    assert "ccx" not in optimized.count_ops()
    assert "ccz" not in optimized.count_ops()
    assert len(optimized.data) > 2


def test_qiskit_decompose_rz_option_removes_rz():
    circuit = QuantumCircuit(1)
    circuit.rz(0.321, 0)

    optimized = optimize(
        circuit,
        level="O1",
        decompose_rz=True,
        rz_epsilon=1e-3,
    )

    assert "rz" not in optimized.count_ops()
    assert len(optimized.data) > 0


def test_passes_accept_generator_at_construction():
    circuit = QuantumCircuit(1)
    circuit.t(0)
    circuit.t(0)
    passes = (name for name in ["CancelGates", "PhaseFoldRand"])

    optimized = optimize(circuit, passes=passes)

    assert optimized.count_ops() == {"s": 1}


def test_multiple_qiskit_registers_and_measurement_mapping_are_preserved():
    left = QuantumRegister(1, "left")
    right = QuantumRegister(2, "right")
    first = ClassicalRegister(1, "first")
    second = ClassicalRegister(2, "second")
    circuit = QuantumCircuit(left, right, first, second)
    circuit.cx(left[0], right[1])
    circuit.measure(right[0], second[1])

    optimized = optimize(circuit, passes=["CancelGates"])

    assert [register.name for register in optimized.qregs] == ["left", "right"]
    assert [register.name for register in optimized.cregs] == ["first", "second"]
    assert _canonical_operations(optimized) == _canonical_operations(circuit)


def test_measurement_and_reset_order_on_same_wire_is_preserved():
    circuit = QuantumCircuit(1, 2)
    circuit.measure(0, 1)
    circuit.reset(0)
    circuit.measure(0, 0)

    optimized = optimize(circuit, passes=["CancelGates"])

    assert [instruction.operation.name for instruction in optimized.data] == [
        "measure",
        "reset",
        "measure",
    ]
    assert optimized.find_bit(optimized.data[0].clbits[0]).index == 1
    assert optimized.find_bit(optimized.data[2].clbits[0]).index == 0


def test_unsupported_gate_has_actionable_error():
    circuit = QuantumCircuit(1)
    circuit.id(0)

    with pytest.raises(TranspilerError, match="does not support.*'id'"):
        PassManager([TzapPass(level="O1")]).run(circuit)


@pytest.mark.parametrize("operation", ["barrier", "delay"])
def test_other_unsupported_operations_name_the_operation(operation):
    circuit = QuantumCircuit(2)
    if operation == "barrier":
        circuit.barrier()
    elif operation == "swap":
        circuit.swap(0, 1)
    elif operation == "p":
        circuit.p(0.2, 0)
    else:
        circuit.delay(10, 0)

    with pytest.raises(TranspilerError, match=f"'{operation}'"):
        optimize(circuit, level="O1")


def test_unbound_rz_is_rejected():
    circuit = QuantumCircuit(1)
    circuit.rz(Parameter("theta"), 0)

    with pytest.raises(TranspilerError, match="bound real numbers"):
        PassManager([TzapPass(level="O1")]).run(circuit)


@pytest.mark.parametrize("angle", [math.inf, -math.inf, math.nan])
def test_non_finite_rz_is_rejected(angle):
    circuit = QuantumCircuit(1)
    circuit.rz(angle, 0)

    with pytest.raises(TranspilerError, match="finite rz"):
        optimize(circuit, level="O1")


def test_control_flow_is_rejected_as_unsupported():
    circuit = QuantumCircuit(1, 1)
    with circuit.if_test((circuit.clbits[0], True)):
        circuit.x(0)

    with pytest.raises(TranspilerError, match="'if_else'"):
        optimize(circuit, level="O1")


@pytest.mark.skipif(
    int(qiskit.__version__.split(".")[0]) >= 2,
    reason="Qiskit 2 removed classically conditioned gates (c_if)",
)
def test_classically_conditioned_supported_gate_is_rejected():
    circuit = QuantumCircuit(1, 1)
    circuit.x(0).c_if(circuit.cregs[0], 1)

    with pytest.raises(TranspilerError, match="classically conditioned"):
        _dag_to_qasm(circuit_to_dag(circuit))


@pytest.mark.parametrize(
    ("operation", "qargs", "cargs"),
    [
        (Instruction("x", 2, 0, []), [0, 1], []),
        (Instruction("measure", 1, 0, []), [0], []),
        (Instruction("x", 1, 1, []), [0], [0]),
        (Gate("x", 1, []), [0], []),
    ],
)
def test_opaque_operations_with_standard_names_are_rejected(operation, qargs, cargs):
    circuit = QuantumCircuit(2, 1)
    circuit.append(operation, qargs, cargs)

    with pytest.raises(TranspilerError, match=f"does not support.*'{operation.name}'"):
        _dag_to_qasm(circuit_to_dag(circuit))


def _custom(name, num_qubits, params, build):
    definition = QuantumCircuit(num_qubits)
    build(definition)
    gate = Gate(name, num_qubits, params)
    gate.definition = definition
    return gate


@pytest.mark.parametrize(
    ("gate", "qubits"),
    [
        (_custom("x", 1, [], lambda c: c.z(0)), [0]),
        (_custom("h", 1, [], lambda c: (c.s(0), c.t(0))), [1]),
        (_custom("rz", 1, [0.4], lambda c: c.rx(0.4, 0)), [0]),
        (_custom("cx", 2, [], lambda c: c.cz(0, 1)), [1, 0]),
        (
            _custom(
                "outer",
                2,
                [],
                lambda c: c.append(_custom("x", 1, [], lambda d: d.h(0)), [1]),
            ),
            [0, 1],
        ),
        (CXGate(ctrl_state=0), [0, 1]),
    ],
)
def test_custom_definitions_are_inlined_rather_than_trusted_by_name(gate, qubits):
    source = QuantumCircuit(2)
    source.h(0)
    source.append(gate, qubits)
    source.t(1)

    result = optimize(source, level="O1")

    assert Operator(source).equiv(Operator(result))


def test_invalid_native_options_propagate_through_direct_pass_run():
    circuit = QuantumCircuit(1)

    with pytest.raises(ValueError, match="optimization level"):
        TzapPass(level="invalid").run(circuit_to_dag(circuit))


def test_native_ccz_reset_and_measure_round_trip():
    circuit = QuantumCircuit(3, 1)
    circuit.ccz(0, 1, 2)
    circuit.reset(0)
    circuit.measure(2, 0)

    optimized = PassManager([TzapPass(passes=["CancelGates"])]).run(circuit)

    assert optimized.count_ops() == {"ccz": 1, "reset": 1, "measure": 1}


def test_tzap_input_prefers_original_order_for_independent_operations():
    circuit = QuantumCircuit(2)
    circuit.s(1)
    circuit.t(0)

    qasm = _dag_to_qasm(circuit_to_dag(circuit))

    assert qasm.index("s q[1]") < qasm.index("t q[0]")


def test_private_qasm_bridge_emits_flat_registers_and_all_operand_kinds():
    circuit = QuantumCircuit(3, 1)
    circuit.rz(0.25, 0)
    circuit.cx(0, 1)
    circuit.ccz(0, 1, 2)
    circuit.measure(2, 0)

    bridge = _dag_to_qasm(circuit_to_dag(circuit))

    assert "qreg q[3];" in bridge
    assert "creg c[1];" in bridge
    assert "rz((1/4)) q[0];" in bridge
    assert "cx q[0],q[1];" in bridge
    assert "ccz q[0],q[1],q[2];" in bridge
    assert "measure q[2] -> c[0];" in bridge


def test_parallel_qiskit_run_preserves_measurements():
    circuit = QuantumCircuit(2, 2)
    circuit.measure(0, 1)
    circuit.reset(1)

    optimized = optimize(circuit, level="O1", parallel=True)

    assert optimized.count_ops() == {"measure": 1, "reset": 1}


@pytest.mark.parametrize("fixture_name", ["test.qasm", "two_ccx.qasm"])
def test_qiskit_matches_native_pipeline_on_repository_fixtures(fixture_name):
    fixture = Path(__file__).parents[1] / "fixtures" / fixture_name
    source_qasm = fixture.read_text(encoding="utf-8")

    native = optimize_qasm(source_qasm, level="O3")
    qiskit_output = optimize(qasm2.loads(source_qasm), level="O3")
    native_output = qasm2.loads(native.qasm)

    assert _canonical_operations(qiskit_output) == _canonical_operations(native_output)


def test_laplacian_filter_matches_native_cli_pipeline():
    benchmark = (
        Path(__file__).parents[2] / "benchmarks" / "cobble-t" / "laplacian-filter.qasm"
    )
    source_qasm = benchmark.read_text(encoding="utf-8")

    native = optimize_qasm(source_qasm, level="O3")
    qiskit_output = PassManager([TzapPass(level="O3")]).run(qasm2.loads(source_qasm))
    native_output = qasm2.loads(native.qasm)

    assert len(qiskit_output.data) == native.report.output.gates
    assert qiskit_output.depth() == native.report.output.depth
    assert _canonical_operations(qiskit_output) == _canonical_operations(native_output)


def _canonical_operations(circuit):
    circuit = dag_to_circuit(circuit_to_dag(circuit))
    return [
        (
            item.operation.name,
            tuple(float(parameter) for parameter in item.operation.params),
            tuple(circuit.find_bit(bit).index for bit in item.qubits),
            tuple(circuit.find_bit(bit).index for bit in item.clbits),
        )
        for item in circuit.data
    ]


@pytest.mark.parametrize("option", [None, "decompose_rotations", "decompose_rz"])
def test_all_rotation_axes_roundtrip_and_decompose(option):
    import numpy as np
    from qiskit.quantum_info import Operator

    circuit = QuantumCircuit(2)
    circuit.h(0)
    circuit.rx(-0.73, 0)
    circuit.cx(0, 1)
    circuit.ry(1.39, 1)
    circuit.rz(0.37, 0)
    kwargs = {} if option is None else {option: True}
    output = optimize(circuit, level="O1", rz_epsilon=1e-3, **kwargs)
    expected, actual = Operator(circuit).data, Operator(output).data
    index = np.argmax(np.abs(expected))
    phase = expected.flat[index] / actual.flat[index]
    phase /= abs(phase)
    assert np.allclose(expected, phase * actual, atol=4e-3)
    if option:
        assert not any(
            inst.operation.name in ("rx", "ry", "rz") for inst in output.data
        )
    else:
        assert {"rx", "ry", "rz"}.issubset(output.count_ops())


@pytest.mark.parametrize(
    "name", ["p", "y", "sx", "swap", "cy", "cp", "crx", "cry", "crz", "ch", "cswap"]
)
def test_native_standard_gate_transport_preserves_unitary(name):
    from qiskit.quantum_info import Operator

    circuit = QuantumCircuit(3)
    circuit.h(0)
    circuit.h(2)
    if name in ("p", "cp", "crx", "cry", "crz"):
        args = (0.73, 2) if name == "p" else (0.73, 2, 0)
    elif name in ("y", "sx"):
        args = (2,)
    elif name == "cswap":
        args = (2, 0, 1)
    else:
        args = (2, 0)
    getattr(circuit, name)(*args)
    optimized = optimize(circuit, level="O1")
    assert Operator(circuit).equiv(Operator(optimized))
    serialized = optimize_qasm(_dag_to_qasm(circuit_to_dag(circuit)), level="O1").qasm
    assert Operator(circuit).equiv(Operator(qasm2.loads(serialized)))
    if name in ("p", "cp", "crx", "cry", "crz"):
        lowered = optimize(
            circuit, level="O1", decompose_rotations=True, rz_epsilon=1e-4
        )
        assert not set(lowered.count_ops()).intersection(
            {"p", "cp", "crx", "cry", "crz", "rz", "rx", "ry"}
        )
        assert Operator(circuit).equiv(Operator(lowered), atol=1e-4)


def test_serialized_ccz_parses_as_standalone_openqasm2():
    source = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[3];\nccz q[0],q[1],q[2];\n'

    output = optimize_qasm(source, level="O1").qasm

    # Qiskit's own parser, with no custom instruction registered for ccz.
    reparsed = qasm2.loads(output)
    expanded = source.replace(
        "ccz q[0],q[1],q[2];", "h q[2]; ccx q[0],q[1],q[2]; h q[2];"
    )
    assert Operator(reparsed).equiv(Operator(qasm2.loads(expanded)))


def test_qiskit_exported_ccz_definition_is_accepted():
    circuit = QuantumCircuit(3)
    circuit.h(0)
    circuit.ccz(0, 1, 2)
    circuit.ccz(2, 0, 1)
    source = qasm2.dumps(circuit)
    assert "gate ccz" in source

    output = optimize_qasm(source, level="O1").qasm

    assert Operator(qasm2.loads(output)).equiv(Operator(circuit))


def test_custom_gate_phase_does_not_change_outer_attribute():
    child = QuantumCircuit(1, global_phase=0.375)
    child.x(0)
    parent = QuantumCircuit(1, global_phase=0.125)
    parent.append(child.to_gate(), [0])
    output = optimize(parent, level="O1")
    assert output.global_phase == parent.global_phase == 0.125
    assert Operator(output).equiv(Operator(parent))


def test_optimized_circuit_retains_transpiled_logical_order():
    circuit = QuantumCircuit(2)
    circuit.x(0)
    mapped = qiskit.transpile(circuit, initial_layout=[1, 0], optimization_level=0)
    optimized = optimize(mapped, level="O1")
    assert optimized.layout is not None
    assert Operator.from_circuit(optimized).equiv(Operator.from_circuit(mapped))


@pytest.mark.parametrize("nested", [False, True])
def test_product_formula_is_not_an_exact_gate_definition(nested):
    from qiskit.circuit.library import PauliEvolutionGate
    from qiskit.quantum_info import SparsePauliOp

    circuit = QuantumCircuit(1)
    circuit.append(PauliEvolutionGate(SparsePauliOp(["X", "Z"]), time=1), [0])
    if nested:
        outer = QuantumCircuit(1)
        outer.append(circuit.to_gate(), [0])
        circuit = outer
    with pytest.raises(TranspilerError, match="PauliEvolutionGate"):
        optimize(circuit, level="O1")


@pytest.mark.parametrize("nested", [False, True])
@pytest.mark.parametrize("kind", ["UnitaryGate", "HamiltonianGate"])
def test_numerically_generated_definitions_require_explicit_synthesis(kind, nested):
    import numpy as np
    from qiskit.circuit.library import HamiltonianGate, UnitaryGate

    angle = 1e-12
    gate = (
        UnitaryGate(np.diag([1, 1, 1, np.exp(1j * angle)]))
        if kind == "UnitaryGate"
        else HamiltonianGate(np.diag([0, 0, 0, 1]), -angle)
    )
    circuit = QuantumCircuit(2)
    circuit.append(gate, [0, 1])
    if nested:
        outer = QuantumCircuit(2)
        outer.append(circuit.to_gate(), [0, 1])
        circuit = outer
    with pytest.raises(TranspilerError, match=kind):
        optimize(circuit, level="O1")


@pytest.mark.parametrize("name", ["rz", "rx", "ry", "p", "cp", "crx", "cry", "crz"])
def test_constant_parameter_expression_still_needs_binding(name):
    x = Parameter("x")
    circuit = QuantumCircuit(2)
    wires = [0, 1] if name.startswith("c") else [0]
    getattr(circuit, name)(x - x + 1, *wires)
    assert x in circuit.parameters
    with pytest.raises(TranspilerError, match="bound real numbers"):
        optimize(circuit, level="O1")
    bound = circuit.assign_parameters({x: 0.7})
    assert Operator(optimize(bound, level="O1")).equiv(Operator(bound))
