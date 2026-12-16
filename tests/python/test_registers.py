"""Register preservation at the Python boundary, with independent Qiskit semantics."""

import re

import numpy as np
import pytest
import tzap
from qiskit import QuantumCircuit, qasm2
from qiskit.quantum_info import Operator

DECLARATIONS = [
    "creg untouched[1];",
    "qreg c[2];",
    "creg result[2];",
    "qreg work[1];",
    "creg q[1];",
    "qreg spare[1];",
]


def declarations(source):
    return re.findall(r"(?:qreg|creg) [a-zA-Z0-9_]+\[\d+\];", source)


def qiskit_load(source):
    # tzap retains zero-width declarations; Qiskit's QASM 2 importer forbids
    # them. Remove only those declarations from the independent oracle input.
    source = re.sub(r"(?:qreg|creg) [a-zA-Z0-9_]+\[0\];", "", source)
    return qasm2.loads(source, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)


def native_gate_fixture(zero_width):
    layout = DECLARATIONS.copy()
    if zero_width:
        layout.insert(2, "qreg empty_front[0];")
        layout.append("creg empty_end[0];")
    body = """
    h c[0]; cx c[0],work[0];
    p(0.23) c[1]; y work[0]; sx c[0];
    rx(-0.71) work[0]; ry(1.13) c[1];
    swap work[0],c[0]; cy c[1],work[0];
    cp(-0.39) work[0],c[0]; crx(0.83) c[0],c[1];
    cry(-1.27) work[0],c[0]; crz(0.51) c[1],work[0];
    ch work[0],c[1]; cswap c[1],work[0],c[0];
    """
    source = "\n".join(["OPENQASM 2.0;", 'include "qelib1.inc";', *layout, body])
    expected = QuantumCircuit(4)
    expected.h(0)
    expected.cx(0, 2)
    expected.p(0.23, 1)
    expected.y(2)
    expected.sx(0)
    expected.rx(-0.71, 2)
    expected.ry(1.13, 1)
    expected.swap(2, 0)
    expected.cy(1, 2)
    expected.cp(-0.39, 2, 0)
    expected.crx(0.83, 0, 1)
    expected.cry(-1.27, 2, 0)
    expected.crz(0.51, 1, 2)
    expected.ch(2, 1)
    expected.cswap(1, 2, 0)
    return source, layout, Operator(expected).data


@pytest.mark.parametrize("level", ["O1", "O2", "O3", "super"])
@pytest.mark.parametrize("parallel", [False, True])
@pytest.mark.parametrize("decompose", [False, True])
@pytest.mark.parametrize("zero_width", [False, True])
def test_all_new_gate_semantics_and_named_layouts_survive_python_pipelines(
    level, parallel, decompose, zero_width
):
    source, layout, expected = native_gate_fixture(zero_width)
    epsilon = 1e-3
    result = tzap.optimize_qasm(
        source,
        level=level,
        parallel=parallel,
        decompose_rotations=decompose,
        rz_epsilon=epsilon,
        superopt_qubits=2,
        superopt_window_gates=4,
        superopt_murm_entries=500,
    )
    assert declarations(result.qasm) == layout
    actual_circuit = qiskit_load(result.qasm)
    assert actual_circuit.num_qubits == 4
    assert actual_circuit.num_clbits == 4
    assert [register.name for register in actual_circuit.qregs] == [
        "c",
        "work",
        "spare",
    ]
    assert [register.name for register in actual_circuit.cregs] == [
        "untouched",
        "result",
        "q",
    ]
    actual = Operator(actual_circuit).data
    phase = np.vdot(expected, actual)
    phase /= abs(phase)
    # Seven parameterized gates are approximated; their errors accumulate.
    # The extra factor covers the oracle's global-phase alignment convention.
    tolerance = 14 * epsilon if decompose else 1e-10
    assert np.linalg.norm(actual - phase * expected, ord=2) <= tolerance
    np.testing.assert_allclose(actual.conj().T @ actual, np.eye(16), atol=1e-12)
    if decompose:
        assert not re.search(r"\b(?:p|rx|ry|rz|cp|crx|cry|crz)\(", result.qasm)


def instruction_addresses(circuit):
    return [
        (
            instruction.operation.name,
            tuple(circuit.find_bit(bit).index for bit in instruction.qubits),
            tuple(circuit.find_bit(bit).index for bit in instruction.clbits),
        )
        for instruction in circuit.data
    ]


@pytest.mark.parametrize("boundary", ["", "barrier wire1,wire;"])
def test_sparse_wires_survive_repeated_optimization_and_region_remapping(boundary):
    source = f"""OPENQASM 2.0;
include "qelib1.inc";
creg cA[2]; qreg wire[3]; creg cA1[13]; qreg wire1[12];
creg unused[4]; qreg wire11[3]; creg finalBits[3]; qreg spare[7];
h wire1[10]; h wire1[10]; cx wire1[10],wire[2];
measure wire1[10] -> cA1[12];
{boundary}
x wire[2]; x wire[2]; cx wire[2],wire1[10];
ccx wire1[11],wire[0],wire11[1];
reset wire11; measure wire11 -> finalBits;
measure wire[1] -> cA1[12];
"""
    # Each region encounters the same two wires in the opposite order.
    expected = QuantumCircuit(25, 22)
    expected.cx(13, 2)
    expected.measure(13, 14)
    if boundary:
        expected.barrier(*range(3, 15), *range(3))
    expected.cx(2, 13)
    expected.ccx(14, 0, 16)
    expected.reset(range(15, 18))
    expected.measure(range(15, 18), range(19, 22))
    expected.measure(1, 14)

    layout = declarations(source)
    for _ in range(2):
        source = tzap.optimize_qasm(source, passes=["CancelGates"], parallel=False).qasm
        assert declarations(source) == layout
        assert instruction_addresses(qiskit_load(source)) == instruction_addresses(
            expected
        )


@pytest.mark.parametrize("quantum_sizes", [(3,), (1, 2), (2, 1), (1, 1, 1)])
@pytest.mark.parametrize("classical_sizes", [(3,), (1, 2), (2, 1), (1, 1, 1)])
@pytest.mark.parametrize("parallel", [False, True])
def test_generated_partitions_keep_broadcasts_and_repeated_measurement_destinations(
    quantum_sizes, classical_sizes, parallel
):
    layout = []
    quantum = []
    classical = []
    body = []
    for index in range(max(len(quantum_sizes), len(classical_sizes))):
        if index < len(classical_sizes):
            size = classical_sizes[index]
            name = f"result_{index}"
            layout.append(f"creg {name}[{size}];")
            classical.extend(f"{name}[{bit}]" for bit in range(size))
        if index < len(quantum_sizes):
            size = quantum_sizes[index]
            name = f"data_{index}"
            layout.append(f"qreg {name}[{size}];")
            quantum.extend(f"{name}[{bit}]" for bit in range(size))
            body.extend(f"h {name}[{bit}];" for bit in range(size))
    body.extend(
        [
            f"cx {quantum[2]},{quantum[0]};",
            f"measure {quantum[2]} -> {classical[2]};",
            f"reset {quantum[2]};",
            f"measure {quantum[0]} -> {classical[1]};",
            f"measure {quantum[2]} -> {classical[1]};",
        ]
    )
    body.append("reset data_0;")
    if quantum_sizes[0] == classical_sizes[0]:
        body.append("measure data_0 -> result_0;")
    source = "\n".join(["OPENQASM 2.0;", 'include "qelib1.inc";', *layout, *body])
    result = tzap.optimize_qasm(source, passes=["CancelGates"], parallel=parallel)
    assert declarations(result.qasm) == layout
    # Fixed flat addresses form an independent oracle; source register names
    # and broadcasting never enter the construction of the expected circuit.
    expected = QuantumCircuit(3, 3)
    expected.h(range(3))
    expected.cx(2, 0)
    expected.measure(2, 2)
    expected.reset(2)
    expected.measure(0, 1)
    expected.measure(2, 1)
    expected.reset(range(quantum_sizes[0]))
    if quantum_sizes[0] == classical_sizes[0]:
        expected.measure(range(quantum_sizes[0]), range(classical_sizes[0]))
    assert instruction_addresses(qiskit_load(result.qasm)) == instruction_addresses(
        expected
    )


@pytest.mark.parametrize(
    "source",
    [
        "qreg data;",
        "qreg data[1] extra;",
        "qreg data[-1];",
        "creg result[1.5];",
        "qreg data[4294967296];",
        "creg result[4294967296];",
        "qreg data[0]; creg data[0];",
        "qreg data[1]; qreg data[2];",
        "qreg Upper[1];",
        "qreg _data[1];",
        "qreg pi[1];",
        "creg measure[1];",
        "qreg data[1]; creg result[0]; measure data[0] -> result[0];",
        "qreg empty[0]; h empty[0];",
        "qreg data[1]; creg result[1]; measure result[0] -> data[0];",
        "qreg data[1]; creg result[1]; h result[0];",
    ],
)
def test_invalid_declarations_and_cross_kind_addresses_raise_typed_python_errors(
    source,
):
    # An unversioned scalar qreg can select the OpenQASM 3 frontend.
    with pytest.raises(tzap.QasmError):
        tzap.optimize_qasm("OPENQASM 2.0; " + source, passes=["CancelGates"])


@pytest.mark.parametrize(
    "comment",
    [
        "// ignored; x data[0];",
        "// ignored; measure data[0] -> result[0];",
        "// /* unclosed; x data[0];",
        "// */ /* μ; reset data[0];",
    ],
)
@pytest.mark.parametrize("inline", [False, True])
def test_comments_cannot_create_or_hide_gates_at_the_python_boundary(comment, inline):
    source = (
        "creg result[1]; qreg data[1]; qreg work[1];\n"
        + "h data[0];"
        + (" " if inline else "\n")
        + comment
        + "\nt work[0];"
    )
    result = tzap.optimize_qasm(source, passes=["CancelGates"])
    assert result.report.input.gates == 2
    assert result.report.output.gates == 2
    assert "h data[0];\nt work[0];" in result.qasm
    assert "measure " not in result.qasm and "reset " not in result.qasm


@pytest.mark.parametrize(
    "statement",
    [
        "h data[0]suffix;",
        "cx data[0],garbage,work[0];",
        "h data[0],;",
        "measure data[0] -> result]junk[0];",
        "measure data[0] -> result[0]suffix;",
        "measure data[0] -> result[0],garbage;",
        "reset data[0]junk;",
        *[f"{name} data[0],data[0];" for name in ["cx", "cz", "cy", "ch", "swap"]],
        *[f"{name}(0.3) data[0],data[0];" for name in ["cp", "crx", "cry", "crz"]],
        *[
            f"{name} {operands};"
            for name in ["ccx", "ccz", "cswap"]
            for operands in [
                "data[0],data[0],work[0]",
                "data[0],work[0],data[0]",
                "data[0],work[0],work[0]",
                "data[0],data[0],data[0]",
            ]
        ],
        *[f"{name}(1/0) data[0];" for name in ["p", "rz", "rx", "ry"]],
        *[f"{name}(0/0) data[0],work[0];" for name in ["cp", "crx", "cry", "crz"]],
        "p(1e9999999999999) data[0];",
        "p(1/(1/0)) data[0];",
        'include "foo;x data[0];";',
        'include "qelib1.inc;x data[0];";',
        'include "custom.inc";',
    ],
)
def test_audited_malformed_inputs_raise_qasm_errors_instead_of_panics(statement):
    source = "qreg data[1]; creg result[1]; qreg work[1];\n" + statement
    with pytest.raises(tzap.QasmError, match="line 2"):
        tzap.optimize_qasm(source, passes=["CancelGates"])


@pytest.mark.parametrize(
    "quantum,classical,left,right",
    [
        (1, 4294967295, "data", "result"),
        (1, 4294967295, "data[0]", "result"),
        (4294967295, 1, "data", "result"),
        (4294967295, 1, "data", "result[0]"),
    ],
)
def test_impossible_huge_broadcasts_fail_before_expanding_storage(
    quantum, classical, left, right
):
    source = (
        f"qreg data[{quantum}]; creg result[{classical}];\nmeasure {left} -> {right};"
    )
    with pytest.raises(tzap.QasmError, match="operand size mismatch"):
        tzap.optimize_qasm(source, passes=["CancelGates"])


@pytest.mark.parametrize("name", ["p", "rx", "ry", "rz", "cp", "crx", "cry", "crz"])
@pytest.mark.parametrize(
    "angle",
    [-1e16, 1e16, -1e20, 1e20, -1e30, 1e30, np.finfo(float).max],
)
@pytest.mark.parametrize("parallel", [False, True])
def test_large_finite_angles_decompose_with_bounded_operator_error(
    name, angle, parallel
):
    controlled = name.startswith("c")
    operands = "work[0],data[0]" if controlled else "data[0]"
    # Match the exact input to Qiskit's binary64 value. For example, 1e30
    # as an exact decimal and the nearest float differ by many full turns.
    numerator, denominator = float(angle).as_integer_ratio()
    source = (
        "OPENQASM 2.0; creg unused[1]; qreg data[1]; qreg work[1];\n"
        f"{name}({numerator}/{denominator}) {operands};"
    )
    epsilon = 1e-3
    result = tzap.optimize_qasm(
        source,
        passes=["DecomposeRotations"],
        rz_epsilon=epsilon,
        parallel=parallel,
    )
    assert declarations(result.qasm) == declarations(source)
    expected_circuit = QuantumCircuit(2)
    method = getattr(expected_circuit, name)
    if controlled:
        method(angle, 1, 0)
    else:
        method(angle, 0)
    expected = Operator(expected_circuit).data
    actual = Operator(qiskit_load(result.qasm)).data
    phase = np.vdot(expected, actual)
    phase /= abs(phase)
    # Trace-based phase alignment can add at most another epsilon to the
    # existence-of-a-global-phase synthesis bound.
    assert np.linalg.norm(actual - phase * expected, ord=2) <= 2 * epsilon
    assert not re.search(r"\b(?:p|rx|ry|rz|cp|crx|cry|crz|u1|cu1)\(", result.qasm)


def test_named_export_retains_exact_decimals_outside_binary64_range():
    source = "OPENQASM 2.0; qreg data[1]; p(1e999) data[0];"
    output = tzap.optimize_qasm(source, passes=["CancelGates"]).qasm
    assert declarations(output) == declarations(source)
    assert f"u1({10**999}) data[0];" in output
