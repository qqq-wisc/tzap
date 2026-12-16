"""Independent Qiskit checks of native Pauli folding and its numeric policy."""

import random
import re
from fractions import Fraction
from itertools import product
from math import pi, remainder

import numpy as np
import pytest
import tzap
from mpmath import mp
from qiskit import qasm2
from qiskit.quantum_info import Operator

# All six orders of RX/RY/RZ, with the Clifford transitions that make their
# axes equal and their signed contributions in the last gate's physical axis.
MIXED_CHAINS = [
    ("rx", "s", "ry", "sx", "rz", (1, 1, 1)),
    ("rx", "h", "rz", "sx", "ry", (-1, -1, 1)),
    ("ry", "s", "rx", "h", "rz", (-1, 1, 1)),
    ("ry", "sx", "rz", "h", "rx", (1, 1, 1)),
    ("rz", "h", "rx", "s", "ry", (1, 1, 1)),
    ("rz", "sx", "ry", "s", "rx", (1, -1, 1)),
]


def source(body):
    return (
        'OPENQASM 2.0;\ninclude "qelib1.inc";\n'
        "qreg data[1];\ncreg result[2];\nqreg work[2];\nqreg spare[0];\n" + body
    )


def load(text):
    return qasm2.loads(
        text.replace("qreg spare[0];", ""),
        custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS,
    )


def reduce_large_literals(text):
    """Reduce single-qubit angles before Qiskit rounds them to binary64."""
    ctx = mp.clone()
    ctx.dps = 380

    def reduce_angle(match):
        angle = ctx.mpf(match[2])
        reduced = ctx.fmod(angle, 4 * ctx.pi)
        return f"{match[1]}({float(reduced)!r})"

    return re.sub(
        r"\b(rx|ry|rz|u1|p)\((-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\)", reduce_angle, text
    )


def assert_equiv(original, optimized):
    expected = Operator(load(original)).data
    actual = Operator(load(optimized)).data
    phase = np.vdot(expected, actual)
    phase /= abs(phase)
    assert np.linalg.norm(actual - phase * expected, ord=2) < 1e-10
    assert re.findall(r"(?:qreg|creg) \w+\[\d+\];", original) == re.findall(
        r"(?:qreg|creg) \w+\[\d+\];", optimized
    )


@pytest.mark.parametrize("gate", ["rx", "ry", "rz", "p"])
@pytest.mark.parametrize("parallel", [False, True])
@pytest.mark.parametrize("fixpoint", [False, True])
def test_native_rotation_folding_preserves_swapped_register_addresses(
    gate, parallel, fixpoint
):
    original = source(
        f"{gate}(0.125) data[0];\nswap data[0],work[0];\n{gate}(0.25) work[0];\n"
    )
    result = tzap.optimize_qasm(
        original,
        passes=["PhaseFoldPauli"],
        parallel=parallel,
        fixpoint=fixpoint,
    )
    assert_equiv(original, result.qasm)
    if not parallel:
        # SWAP expands to three CNOTs in OpenQASM 2.
        assert result.report.output.gates == 4
        last = load(result.qasm).data[-1]
        assert last.operation.params == [0.375]
        assert load(result.qasm).find_bit(last.qubits[0]).index == 1


@pytest.mark.parametrize("level", ["O1", "O2", "O3", "super"])
@pytest.mark.parametrize("parallel", [False, True])
@pytest.mark.parametrize(
    "body",
    [
        "rx(0.125) data[0]; h data[0]; rz(0.25) data[0];",
        "ry(0.125) data[0]; s data[0]; rx(0.25) data[0];",
        "ry(0.125) data[0]; sx data[0]; rz(0.25) data[0];",
    ],
)
def test_default_levels_use_native_pauli_folding(level, parallel, body):
    original = source(body)
    result = tzap.optimize_qasm(
        original,
        level=level,
        parallel=parallel,
        superopt_qubits=2,
        superopt_window_gates=4,
        superopt_murm_entries=500,
    )
    assert_equiv(original, result.qasm)
    if not parallel:
        # SX expands to H S H.
        assert result.report.output.gates == (4 if "sx " in body else 2)
        assert result.report.output.rz == 1


@pytest.mark.parametrize("chain", MIXED_CHAINS)
@pytest.mark.parametrize(
    "angles", list(product((0.125, -0.125), (0.25, -0.25), (0.5, -0.5)))
)
@pytest.mark.parametrize("parallel", [False, True])
def test_all_mixed_rx_ry_rz_orders_and_angle_signs_match_qiskit(
    chain, angles, parallel
):
    first, clifford1, middle, clifford2, last, coefficients = chain
    original = source(
        f"{first}({angles[0]}) data[0]; {clifford1} data[0]; "
        f"{middle}({angles[1]}) data[0]; {clifford2} data[0]; "
        f"{last}({angles[2]}) data[0];"
    )
    result = tzap.optimize_qasm(
        original, passes=["PhaseFoldPauli"], parallel=parallel, fixpoint=True
    )
    assert_equiv(original, result.qasm)
    if not parallel:
        assert result.report.output.gates == 3 + 2 * (
            clifford2 == "sx" or clifford1 == "sx"
        )
        rotations = [
            inst.operation
            for inst in load(result.qasm).data
            if inst.operation.name in ("rx", "ry", "rz")
        ]
        assert len(rotations) == 1
        assert rotations[0].name == last
        assert rotations[0].params == [sum(a * c for a, c in zip(angles, coefficients))]


@pytest.mark.parametrize("chain", MIXED_CHAINS)
@pytest.mark.parametrize(
    "angles",
    [(1e16, 2e16, 4e16), (1e16, 1.0, -1e16), (0.1, 0.2, 0.3), (0.23, -0.39, 1.17)],
)
def test_mixed_rx_ry_rz_chains_fold_exact_decimals(chain, angles):
    first, clifford1, middle, clifford2, last, coefficients = chain
    original = source(
        f"{first}({angles[0]}) data[0]; {clifford1} data[0]; "
        f"{middle}({angles[1]}) data[0]; {clifford2} data[0]; "
        f"{last}({angles[2]}) data[0];"
    )
    result = tzap.optimize_qasm(original, passes=["PhaseFoldPauli"])
    assert_equiv(reduce_large_literals(original), reduce_large_literals(result.qasm))
    expected = sum(Fraction(str(a)) * c for a, c in zip(angles, coefficients))
    rotations = re.findall(r"\b(rx|ry|rz)\(([^;]*)\) data\[0\];", result.qasm)
    basis_gates = 2 + 2 * (clifford1 == "sx" or clifford2 == "sx")
    assert result.report.output.gates == basis_gates + bool(expected)
    if expected:
        [(name, value)] = rotations
        assert name == last
        assert Fraction(value.strip("()")) == expected
    else:
        assert not rotations


@pytest.mark.parametrize("chain", MIXED_CHAINS)
def test_mixed_rx_ry_rz_on_one_wire_cannot_fold_through_noncommuting_axes(chain):
    first, _, middle, _, last, _ = chain
    original = source(
        f"{first}(0.125) data[0]; {middle}(0.25) data[0]; "
        f"{last}(0.5) data[0]; {first}(0.125) data[0];"
    )
    result = tzap.optimize_qasm(original, passes=["PhaseFoldPauli"], fixpoint=True)
    assert_equiv(original, result.qasm)
    assert result.report.output.gates == 4
    assert [inst.operation.name for inst in load(result.qasm).data] == [
        first,
        middle,
        last,
        first,
    ]


@pytest.mark.parametrize("chain", MIXED_CHAINS)
def test_mixed_rx_ry_rz_on_three_wires_fold_under_an_entangling_frame(chain):
    first, _, middle, _, last, _ = chain
    original = source(
        "cx data[0],work[0]; cy work[0],work[1]; "
        f"{first}(0.125) data[0]; {middle}(0.25) work[0]; {last}(0.5) work[1]; "
        f"{first}(0.25) data[0]; {middle}(0.5) work[0]; {last}(1.0) work[1];"
    )
    result = tzap.optimize_qasm(original, passes=["PhaseFoldPauli"], fixpoint=True)
    assert_equiv(original, result.qasm)
    assert result.report.output.gates == 5
    actual = load(result.qasm)
    rotations = [
        inst for inst in actual.data if inst.operation.name in ("rx", "ry", "rz")
    ]
    assert [inst.operation.name for inst in rotations] == [first, middle, last]
    assert [inst.operation.params[0] for inst in rotations] == [0.375, 0.75, 1.5]
    assert [actual.find_bit(inst.qubits[0]).index for inst in rotations] == [0, 1, 2]


@pytest.mark.parametrize("gate", ["rx", "ry", "rz", "p"])
@pytest.mark.parametrize("angles", [(1e308, 1e308), (0.1, 0.2), (1e16, 1e16)])
def test_numeric_merges_retain_the_exact_decimal_sum(gate, angles):
    original = source("\n".join(f"{gate}({angle}) data[0];" for angle in angles))
    result = tzap.optimize_qasm(original, passes=["PhaseFoldPauli"])
    assert_equiv(reduce_large_literals(original), reduce_large_literals(result.qasm))
    assert result.report.output.gates == 1
    name = "u1" if gate == "p" else gate
    [value] = re.findall(rf"\b{name}\(([^;]*)\) data\[0\];", result.qasm)
    assert Fraction(value.strip("()")) == sum(Fraction(str(a)) for a in angles)


@pytest.mark.parametrize("gate", ["rx", "ry", "rz", "p"])
def test_numeric_merges_preserve_small_contributions(gate):
    original = source(
        f"{gate}(1e16) data[0]; {gate}(1.0) data[0]; {gate}(-1e16) data[0];"
    )
    result = tzap.optimize_qasm(original, passes=["PhaseFoldPauli"])
    assert_equiv(original, result.qasm)
    assert result.report.output.gates == 1
    [gate] = load(result.qasm).data
    assert gate.operation.params == [1.0]


@pytest.mark.parametrize(
    "named, clifford, gate, expected",
    [
        ("t", "h", "rx", 0.1 + pi / 4),
        ("tdg", "h", "rx", 0.1 - pi / 4),
        ("t", "sx", "ry", 0.1 - pi / 4),
        ("tdg", "sx", "ry", 0.1 + pi / 4),
        ("t", "z", "rz", 0.1 + pi / 4),
        ("tdg", "z", "p", 0.1 - pi / 4),
    ],
)
def test_named_t_angles_fold_into_arbitrary_numeric_rotations(
    named, clifford, gate, expected
):
    original = source(f"{named} data[0]; {clifford} data[0]; {gate}(0.1) data[0];")
    result = tzap.optimize_qasm(original, passes=["PhaseFoldPauli"])
    assert_equiv(original, result.qasm)
    ops = [inst.operation for inst in load(result.qasm).data]
    # RZ can keep the discrete T and the rational rotation separate.
    if gate == "rz":
        assert [op.name for op in ops] == ["z", "t", "rz"]
        assert ops[-1].params == [0.1]
    else:
        assert result.report.output.gates == (4 if clifford == "sx" else 2)
        assert abs(remainder(ops[-1].params[0] - expected, 2 * pi)) < 1e-14


@pytest.mark.parametrize(
    "body",
    [
        "rx(0.1) data[0]; h data[0]; t data[0];",
        "ry(0.1) data[0]; sx data[0]; t data[0];",
        "p(0.1) data[0]; t data[0];",
    ],
)
@pytest.mark.parametrize("parallel", [False, True])
@pytest.mark.parametrize("explicit", [False, True])
def test_rotation_moved_to_named_t_keeps_exact_phase_and_register(
    body, parallel, explicit
):
    original = source(body)
    result = tzap.optimize_qasm(
        original,
        level="O1",
        parallel=parallel,
        passes=["PhaseFoldPauli"] if explicit else None,
    )
    assert_equiv(original, result.qasm)
    if not parallel:
        last = load(result.qasm).data[-1].operation
        assert last.name == "rz"
        assert last.params == [0.1]
        assert load(result.qasm).data[-2].operation.name == "t"
        assert result.report.output.t == 1
        assert result.report.output.rz == 1


@pytest.mark.parametrize("parallel", [False, True])
def test_random_native_gate_circuits_match_independent_qiskit_operators(parallel):
    rng = random.Random(0x61254789)
    wires = ["data[0]", "work[0]", "work[1]"]
    for _ in range(100):
        gates = []
        for _ in range(30):
            q, other, third = rng.sample(wires, 3)
            category = rng.randrange(4)
            if category == 0:
                gates.append(
                    f"{rng.choice(['h', 's', 'sdg', 'x', 'y', 'z', 'sx', 't', 'tdg'])} {q};"
                )
            elif category == 1:
                gates.append(
                    f"{rng.choice(['rx', 'ry', 'rz', 'p'])}({rng.randint(-16, 16) / 8}) {q};"
                )
            elif category == 2:
                gates.append(
                    f"{rng.choice(['cx', 'cy', 'cz', 'swap', 'ch'])} {q},{other};"
                )
            else:
                gates.append(f"{rng.choice(['cswap', 'ccx'])} {q},{other},{third};")
        gate = rng.choice(["rx", "ry", "rz", "p"])
        gates.extend(
            [
                f"{gate}(0.125) data[0];",
                "h data[0];",
                "h data[0];",
                f"{gate}(0.25) data[0];",
            ]
        )
        original = source("\n".join(gates))
        result = tzap.optimize_qasm(
            original, passes=["PhaseFoldPauli"], parallel=parallel
        )
        assert_equiv(original, result.qasm)
        if not parallel:
            assert result.report.output.gates < result.report.input.gates
