"""PennyLane transform integration for tzap."""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence

import pennylane as qml
from pennylane.tape import QuantumScript

from ._angles import angle_radians, exact_float_expression, sdk_qasm
from ._core import optimize_qasm


class PennyLaneError(ValueError):
    """A PennyLane circuit cannot be represented safely by tzap."""


# PennyLane chooses a concrete wrapper class when constructing an adjoint.
with qml.QueuingManager.stop_recording():
    _ADJOINT_TYPE = type(qml.adjoint(qml.S(0)))


_SIMPLE_OPERATIONS = (
    (qml.PauliX, "x"),
    (qml.Hadamard, "h"),
    (qml.S, "s"),
    (qml.PauliZ, "z"),
    (qml.T, "t"),
    (qml.RZ, "rz"),
    (qml.RX, "rx"),
    (qml.RY, "ry"),
    (qml.PhaseShift, "p"),
    (qml.PauliY, "y"),
    (qml.SX, "sx"),
    (qml.SWAP, "swap"),
    (qml.CY, "cy"),
    (qml.CH, "ch"),
    (qml.ControlledPhaseShift, "cp"),
    (qml.CRX, "crx"),
    (qml.CRY, "cry"),
    (qml.CRZ, "crz"),
    (qml.CSWAP, "cswap"),
    (qml.CNOT, "cx"),
    (qml.CZ, "cz"),
    (qml.Toffoli, "ccx"),
    (qml.CCZ, "ccz"),
)

_ARITIES = {
    "x": 1,
    "h": 1,
    "s": 1,
    "sdg": 1,
    "z": 1,
    "t": 1,
    "tdg": 1,
    "rz": 1,
    "rx": 1,
    "ry": 1,
    "p": 1,
    "y": 1,
    "sx": 1,
    "swap": 2,
    "cy": 2,
    "ch": 2,
    "cp": 2,
    "crx": 2,
    "cry": 2,
    "crz": 2,
    "cswap": 3,
    "cx": 2,
    "cz": 2,
    "ccx": 3,
    "ccz": 3,
}


def _operation_name(operation) -> str:
    if isinstance(operation, qml.ops.op_math.Conditional):
        raise PennyLaneError(
            "tzap does not support dynamic circuits with classical feed-forward"
        )

    # Subclasses can replace compute_matrix while keeping the same wires
    # and parameters. Only lower operators whose action we know.
    if type(operation) is _ADJOINT_TYPE:
        if type(operation.base) is qml.S:
            return "sdg"
        if type(operation.base) is qml.T:
            return "tdg"
        raise PennyLaneError(
            f"tzap does not support PennyLane operation {operation.name!r}; only adjoints of "
            "S and T are supported"
        )

    for operation_type, name in _SIMPLE_OPERATIONS:
        if type(operation) is operation_type:
            return name
    raise PennyLaneError(
        f"tzap does not support PennyLane operation {operation.name!r}; decompose to "
        f"{[kind.__name__ for kind, _ in _SIMPLE_OPERATIONS]}, Adjoint(S), "
        "and Adjoint(T) before applying tzap"
    )


def _concrete_angle(operation) -> float:
    name = getattr(operation, "name", "rotation")
    try:
        angle = operation.data[0]
    except (AttributeError, IndexError) as error:
        raise PennyLaneError(f"{name} must have exactly one angle") from error

    if qml.math.requires_grad(angle) or qml.math.is_abstract(angle):
        raise PennyLaneError(
            f"tzap requires {name} angles to be concrete and non-trainable; "
            "optimizing a trainable or traced angle would break autodiff"
        )
    # float() can silently discard a length-one batch or an imaginary part.
    if qml.math.ndim(angle) != 0 or qml.math.iscomplexobj(angle):
        raise PennyLaneError(f"tzap requires {name} angles to be real scalars")
    try:
        value = float(angle)
    except (TypeError, ValueError) as error:
        raise PennyLaneError(
            f"tzap requires {name} angles to be real scalars"
        ) from error
    if not math.isfinite(value):
        raise PennyLaneError(f"tzap requires finite {name} angles")
    return value


def _tape_to_qasm(
    tape: QuantumScript,
) -> tuple[str, Sequence[object], Sequence[object]]:
    wires = tuple(tape.wires)
    # QuantumScript derives wire order by first appearance. For conventional
    # integer or string labels, a canonical ordering avoids changing tzap's
    # greedy window choices merely because a high-numbered wire happened to
    # receive the first operation. Mixed/custom labels may not be orderable,
    # in which case PennyLane's own order remains the deterministic fallback.
    try:
        wires = tuple(sorted(wires))
    except TypeError:
        pass
    wire_indices: dict[object, int] = {wire: index for index, wire in enumerate(wires)}
    global_phases = []
    lines = [
        "OPENQASM 2.0;",
        'include "qelib1.inc";',
        f"qreg q[{len(wires)}];",
    ]
    mid_measurements = [
        operation
        for operation in tape.operations
        if isinstance(operation, qml.measurements.MidMeasureMP)
    ]
    measurement_indices = {
        id(operation): index for index, operation in enumerate(mid_measurements)
    }
    if mid_measurements:
        lines.append(f"creg c[{len(mid_measurements)}];")

    for operation in tape.operations:
        if type(operation) is qml.GlobalPhase:
            global_phases.append(operation)
            continue

        if isinstance(operation, qml.measurements.MidMeasureMP):
            # Folding a Z phase across a measurement is sound only in the
            # computational basis. Subclasses include X and Y readouts.
            if (
                type(operation) is not qml.measurements.MidMeasureMP
                or len(operation.wires) != 1
            ):
                raise PennyLaneError(
                    "tzap requires single-wire computational-basis mid-circuit "
                    "measurements; diagonalize other measurement bases first"
                )
            if operation.postselect is not None:
                raise PennyLaneError(
                    "tzap does not support dynamic circuits with postselection"
                )
            wire = wire_indices[operation.wires[0]]
            cbit = measurement_indices[id(operation)]
            lines.append(f"measure q[{wire}] -> c[{cbit}];")
            if operation.reset:
                lines.append(f"reset q[{wire}];")
            continue

        name = _operation_name(operation)
        operation_wires = tuple(operation.wires)
        if len(operation_wires) != _ARITIES[name]:
            raise PennyLaneError(
                f"operation {operation.name!r} has {len(operation_wires)} wires, expected {_ARITIES[name]}"
            )
        operands = ",".join(f"q[{wire_indices[wire]}]" for wire in operation_wires)
        if name in ("rz", "rx", "ry", "p", "cp", "crx", "cry", "crz"):
            lines.append(
                f"{name}({exact_float_expression(_concrete_angle(operation))}) {operands};"
            )
        else:
            lines.append(f"{name} {operands};")

    return "\n".join(lines) + "\n", wires, tuple(global_phases)


def _index(operand: str) -> int:
    return int(operand[operand.index("[") + 1 : operand.index("]")])


def _indices(operands: str) -> list[int]:
    return [_index(operand.strip()) for operand in operands.split(",")]


def _output_operations(
    qasm: str,
    wires: Sequence[object],
    mid_measurements: Sequence[qml.measurements.MidMeasureMP] = (),
):
    operations = []
    resets_to_skip: dict[object, int] = {}
    with qml.QueuingManager.stop_recording():
        for raw_line in qasm.splitlines():
            line = raw_line.strip()
            if not line or line.startswith(
                ("OPENQASM", "include ", "gate ", "qreg ", "creg ")
            ):
                continue

            statement = line.removesuffix(";")
            if statement.startswith("measure "):
                source, target = statement[len("measure ") :].split(" -> ")
                wire = wires[_index(source)]
                cbit = _index(target)
                if cbit < len(mid_measurements):
                    measurement = mid_measurements[cbit]
                else:
                    measurement = qml.measurements.MidMeasureMP(wires=[wire])
                operations.append(measurement)
                if measurement.reset:
                    resets_to_skip[wire] = resets_to_skip.get(wire, 0) + 1
                continue

            name, operands = statement.split(" ", 1)
            wire_operands = [wires[index] for index in _indices(operands)]
            if "(" in name:
                gate_name, angle_text = name.split("(", 1)
                gate_name = {"u1": "p", "cu1": "cp"}.get(gate_name, gate_name)
                operation_type = next(
                    kind for kind, gate in _SIMPLE_OPERATIONS if gate == gate_name
                )
                operations.append(
                    operation_type(angle_radians(angle_text[:-1]), wires=wire_operands)
                )
            elif name in ("y", "swap", "cy", "ch", "cswap"):
                operation_type = next(
                    kind for kind, gate in _SIMPLE_OPERATIONS if gate == name
                )
                operations.append(operation_type(wires=wire_operands))
            elif name == "x":
                operations.append(qml.PauliX(wires=wire_operands))
            elif name == "h":
                operations.append(qml.Hadamard(wires=wire_operands))
            elif name == "s":
                operations.append(qml.S(wires=wire_operands))
            elif name == "sdg":
                operations.append(qml.adjoint(qml.S(wires=wire_operands)))
            elif name == "z":
                operations.append(qml.PauliZ(wires=wire_operands))
            elif name == "t":
                operations.append(qml.T(wires=wire_operands))
            elif name == "tdg":
                operations.append(qml.adjoint(qml.T(wires=wire_operands)))
            elif name == "cx":
                operations.append(qml.CNOT(wires=wire_operands))
            elif name == "cz":
                operations.append(qml.CZ(wires=wire_operands))
            elif name == "ccx":
                operations.append(qml.Toffoli(wires=wire_operands))
            elif name == "ccz":
                operations.append(qml.CCZ(wires=wire_operands))
            elif name == "reset":
                wire = wire_operands[0]
                if resets_to_skip.get(wire, 0):
                    resets_to_skip[wire] -= 1
                else:
                    operations.append(
                        qml.measurements.MidMeasureMP(wires=[wire], reset=True)
                    )
            else:
                raise PennyLaneError(
                    "tzap returned an operation unsupported by the PennyLane "
                    f"adapter: {name!r}"
                )
    return operations


@qml.transform
def _optimize_transform(
    tape: QuantumScript,
    *,
    composable: bool = False,
    level: str = "O3",
    passes: Iterable[str] | None = None,
    fixpoint: bool = False,
    decompose_rotations: bool = False,
    decompose_rz: bool = False,
    decompose_cz: bool = False,
    decompose_ccx: bool = False,
    to_clifford_t: bool = False,
    keep_ccx: bool = False,
    rz_epsilon: float = 1e-10,
    parallel: bool = False,
    superopt_qubits: int | None = None,
    superopt_window_gates: int | None = None,
    superopt_murm_entries: int | None = None,
    superopt_gates: str = "auto",
):
    """Optimize a PennyLane tape, quantum function, or QNode with tzap.

    Terminal measurements and observables are retained by copying the input
    ``QuantumScript`` with only its operation list replaced. Rotation parameters
    must be concrete, finite, and non-trainable.

    Global phase is not tracked: the output equals the input only up to an
    unknown phase, and existing ``GlobalPhase`` operations are copied unchanged.
    Never apply ``qml.ctrl`` to an optimized function; that turns the unknown
    phase into a wrong relative phase. Control first, then optimize.
    """

    # Reading the public property eagerly marks every plain float trainable
    # on a new QuantumScript. Honor a selection already made on the tape.
    selected = getattr(tape, "_trainable_params", None)
    if selected is not None:
        for i in selected:
            info = tape.par_info[i]
            if (
                info["op_idx"] < len(tape.operations)
                and type(info["op"]) is not qml.GlobalPhase
            ):
                raise PennyLaneError(
                    "tzap requires non-trainable rotation parameters to preserve autodiff"
                )
    qasm, wires, global_phases = _tape_to_qasm(tape)
    pass_list = None if passes is None else tuple(passes)
    result = optimize_qasm(
        qasm,
        level=level,
        passes=pass_list,
        fixpoint=fixpoint,
        decompose_rotations=decompose_rotations,
        decompose_rz=decompose_rz,
        decompose_cz=decompose_cz,
        decompose_ccx=decompose_ccx,
        to_clifford_t=to_clifford_t,
        keep_ccx=keep_ccx,
        rz_epsilon=rz_epsilon,
        parallel=parallel,
        superopt_qubits=superopt_qubits,
        superopt_window_gates=superopt_window_gates,
        superopt_murm_entries=superopt_murm_entries,
        superopt_gates=superopt_gates,
    )
    optimized_operations = [
        *global_phases,
        *_output_operations(
            sdk_qasm(result.qasm),
            wires,
            tuple(
                operation
                for operation in tape.operations
                if isinstance(operation, qml.measurements.MidMeasureMP)
            ),
        ),
    ]
    transformed_tape = tape.copy(operations=optimized_operations)
    # With no device wire list, all-wire measurements use the tape's wire
    # order, including wires whose last operation just cancelled. An explicit
    # measurement wire list would also narrow results on fixed-width devices.
    # An unmeasured helper can also feed an all-wire readout in its caller.
    if (
        (composable and not tape.measurements)
        or any(not m.wires for m in tape.measurements)
    ) and transformed_tape.wires != tape.wires:
        with qml.QueuingManager.stop_recording():
            anchor = qml.GlobalPhase(0.0, wires=tape.wires)
        transformed_tape = tape.copy(operations=[anchor, *optimized_operations])

    # Rebuilt angles are constants. Retain trainable indices only for
    # original global phases and measurement parameters, in their new slots.
    keep = set(range(len(tape.par_info))) if selected is None else set(selected)
    phase_indices = [
        i
        for i, info in enumerate(tape.par_info)
        if info["op_idx"] < len(tape.operations) and type(info["op"]) is qml.GlobalPhase
    ]
    measurement_indices = [
        i
        for i, info in enumerate(tape.par_info)
        if info["op_idx"] >= len(tape.operations)
    ]
    anchor_count = len(transformed_tape.operations) - len(optimized_operations)
    first_measurement = len(transformed_tape.par_info) - len(measurement_indices)
    transformed_tape.trainable_params = [
        pos
        for start, indices in (
            (anchor_count, phase_indices),
            (first_measurement, measurement_indices),
        )
        for pos, old in enumerate(indices, start)
        if old in keep
    ]

    def null_postprocessing(results):
        return results[0]

    return (transformed_tape,), null_postprocessing


def optimize(
    tape=None,
    *,
    level: str = "O3",
    passes: Iterable[str] | None = None,
    fixpoint: bool = False,
    decompose_rotations: bool = False,
    decompose_rz: bool = False,
    decompose_cz: bool = False,
    decompose_ccx: bool = False,
    to_clifford_t: bool = False,
    keep_ccx: bool = False,
    rz_epsilon: float = 1e-10,
    parallel: bool = False,
    superopt_qubits: int | None = None,
    superopt_window_gates: int | None = None,
    superopt_murm_entries: int | None = None,
    superopt_gates: str = "auto",
):
    """Optimize a PennyLane tape, quantum function, or QNode with tzap.

    The result equals the input only up to global phase; never apply
    ``qml.ctrl`` to it. Called without a circuit-like first argument, this
    returns a decorator.
    This wrapper keeps parameterized-decorator syntax consistent across
    PennyLane versions whose transform dispatchers differ on that syntax.
    """

    options = {
        "level": level,
        "passes": None if passes is None else tuple(passes),
        "fixpoint": fixpoint,
        "decompose_rotations": decompose_rotations,
        "decompose_rz": decompose_rz,
        "decompose_cz": decompose_cz,
        "decompose_ccx": decompose_ccx,
        "to_clifford_t": to_clifford_t,
        "keep_ccx": keep_ccx,
        "rz_epsilon": rz_epsilon,
        "parallel": parallel,
        "superopt_qubits": superopt_qubits,
        "superopt_window_gates": superopt_window_gates,
        "superopt_murm_entries": superopt_murm_entries,
        "superopt_gates": superopt_gates,
    }

    def apply_transform(target):
        return _optimize_transform(target, composable=callable(target), **options)

    if tape is None:
        return apply_transform
    return apply_transform(tape)


tzap_transform = optimize

__all__ = ["PennyLaneError", "optimize", "tzap_transform"]
