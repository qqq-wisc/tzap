"""Qiskit transpiler integration for tzap."""

from __future__ import annotations

import math
from collections.abc import Iterable
from typing import Any

from qiskit import QuantumCircuit
from qiskit.circuit import Measure, Reset
from qiskit.circuit.library import (
    CCXGate,
    CCZGate,
    CHGate,
    CPhaseGate,
    CRXGate,
    CRYGate,
    CRZGate,
    CSwapGate,
    CXGate,
    CYGate,
    CZGate,
    HamiltonianGate,
    HGate,
    PauliEvolutionGate,
    PhaseGate,
    RXGate,
    RYGate,
    RZGate,
    SdgGate,
    SGate,
    SwapGate,
    SXGate,
    TdgGate,
    TGate,
    UnitaryGate,
    XGate,
    YGate,
    ZGate,
)
from qiskit.converters import circuit_to_dag, dag_to_circuit
from qiskit.dagcircuit import DAGCircuit
from qiskit.transpiler import PassManager, TransformationPass
from qiskit.transpiler.exceptions import TranspilerError

from ._angles import angle_radians, exact_float_expression, sdk_qasm
from ._core import optimize_qasm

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
    "measure": 1,
    "reset": 1,
}

# Standard operations are recognized by class, never by name: any custom gate
# may be called "x" while implementing something else.
_STANDARD = {
    XGate: "x",
    HGate: "h",
    SGate: "s",
    SdgGate: "sdg",
    ZGate: "z",
    TGate: "t",
    TdgGate: "tdg",
    RZGate: "rz",
    RXGate: "rx",
    RYGate: "ry",
    PhaseGate: "p",
    YGate: "y",
    SXGate: "sx",
    SwapGate: "swap",
    CYGate: "cy",
    CHGate: "ch",
    CPhaseGate: "cp",
    CRXGate: "crx",
    CRYGate: "cry",
    CRZGate: "crz",
    CSwapGate: "cswap",
    CXGate: "cx",
    CZGate: "cz",
    CCXGate: "ccx",
    CCZGate: "ccz",
    Measure: "measure",
    Reset: "reset",
}

# Nesting bound for inlining custom definitions, against cyclic definitions.
_MAX_DEFINITION_DEPTH = 64


def _standard_name(operation: Any) -> str | None:
    """tzap's name for a standard Qiskit operation, or None for anything else.

    ``base_class`` sees through Qiskit's singleton subclasses. Controlled
    gates must use the default all-ones control state; an open control has the
    same class but a different operator.
    """

    name = _STANDARD.get(getattr(operation, "base_class", type(operation)))
    controls = getattr(operation, "num_ctrl_qubits", 0)
    if controls and operation.ctrl_state != (1 << controls) - 1:
        return None
    return name


def _inline_definitions(dag: DAGCircuit, depth: int = 0) -> None:
    """Replace every non-standard operation that has a definition by it."""

    for node in dag.op_nodes():
        if _standard_name(node.op) is not None:
            continue
        if getattr(node.op, "condition", None) is not None:
            continue  # rejected with a clear error during serialization
        # These definitions can invoke numerical synthesis or product
        # formulas, including inside an otherwise exact custom definition.
        if isinstance(node.op, (PauliEvolutionGate, HamiltonianGate, UnitaryGate)):
            raise TranspilerError(
                f"tzap cannot inline {type(node.op).__name__} because its definition "
                "may be approximate. Synthesize the gate explicitly first."
            )
        try:
            definition = node.op.definition
        except Exception:  # noqa: BLE001 - opaque operations may raise
            definition = None
        if definition is None:
            continue  # rejected with a clear error during serialization
        if depth >= _MAX_DEFINITION_DEPTH:
            raise TranspilerError(
                f"custom operation {node.op.name!r} nests definitions more than "
                f"{_MAX_DEFINITION_DEPTH} levels deep"
            )
        inner = circuit_to_dag(definition)
        _inline_definitions(inner, depth + 1)
        dag.substitute_node_with_dag(node, inner)


def _dag_to_qasm(dag: DAGCircuit) -> str:
    """Serialize exactly tzap's gate subset, with flat stable bit indices."""

    _inline_definitions(dag)
    qubit_indices = {bit: index for index, bit in enumerate(dag.qubits)}
    cbit_indices = {bit: index for index, bit in enumerate(dag.clbits)}
    lines = [
        "OPENQASM 2.0;",
        'include "qelib1.inc";',
        f"qreg q[{len(dag.qubits)}];",
    ]
    if dag.clbits:
        lines.append(f"creg c[{len(dag.clbits)}];")

    # Qiskit's default topological tie-breaker sorts independent operations by
    # their bit operands. That is semantically valid, but it changes the
    # linearized gate stream passed to tzap and can alter its greedy window
    # choices compared with optimizing the original QASM through the CLI.
    # Prefer the DAG's operation-node order while still asking Qiskit for a
    # valid topological traversal. The fallback rank applies to input/output
    # nodes, which the topological sorter also presents to the key function.
    insertion_rank = {node: index for index, node in enumerate(dag.op_nodes())}
    nodes = dag.topological_op_nodes(
        key=lambda node: f"{insertion_rank.get(node, -1):020d}"
    )
    for node in nodes:
        operation = node.op
        name = _standard_name(operation)
        if name is None:
            raise TranspilerError(
                f"tzap does not support Qiskit operation {operation.name!r} "
                f"({type(operation).__name__}) without a definition; transpile "
                f"to the standard gates {list(_ARITIES)} before running TzapPass"
            )
        if getattr(operation, "condition", None) is not None:
            raise TranspilerError(
                "tzap does not support classically conditioned operations"
            )
        if len(node.qargs) != _ARITIES[name]:
            raise TranspilerError(
                f"operation {name!r} has {len(node.qargs)} qubits, expected {_ARITIES[name]}"
            )

        qubits = [qubit_indices[bit] for bit in node.qargs]
        operands = ",".join(f"q[{index}]" for index in qubits)
        if name in ("rz", "rx", "ry", "p", "cp", "crx", "cry", "crz"):
            try:
                parameter = operation.params[0]
                # Qiskit retains bindable names even in constant expressions
                # such as x - x + 1, which float() accepts.
                if getattr(parameter, "parameters", None):
                    raise ValueError("unbound parameter")
                angle = float(parameter)
            except (IndexError, TypeError, ValueError) as error:
                raise TranspilerError(
                    f"tzap requires {name} angles to be bound real numbers"
                ) from error
            if not math.isfinite(angle):
                raise TranspilerError(f"tzap requires finite {name} angles")
            lines.append(f"{name}({exact_float_expression(angle)}) {operands};")
        elif name == "measure":
            if len(node.cargs) != 1:
                raise TranspilerError("measure must target exactly one classical bit")
            lines.append(f"measure {operands} -> c[{cbit_indices[node.cargs[0]]}];")
        else:
            if node.cargs:
                raise TranspilerError(
                    f"operation {name!r} unexpectedly has classical operands"
                )
            lines.append(f"{name} {operands};")

    return "\n".join(lines) + "\n"


def _rebuild_on_original_bits(
    original: QuantumCircuit, optimized_qasm: str
) -> QuantumCircuit:
    # tzap's serializer emits only primitive one-line statements. Parsing this
    # known output ourselves avoids Qiskit's QASM exporter/importer inventing
    # custom gate definitions (notably for CCZ).
    flat = QuantumCircuit(original.num_qubits, original.num_clbits)
    for raw_line in optimized_qasm.splitlines():
        line = raw_line.strip()
        if not line or line.startswith(
            ("OPENQASM", "include ", "gate ", "qreg ", "creg ")
        ):
            continue
        statement = line.removesuffix(";")
        if statement.startswith("measure "):
            source, target = statement[len("measure ") :].split(" -> ")
            flat.measure(_index(source), _classical_index(target))
            continue

        name, operands = statement.split(" ", 1)
        if "(" in name:
            gate_name, angle_text = name.split("(", 1)
            gate_name = {"u1": "p", "cu1": "cp"}.get(gate_name, gate_name)
            getattr(flat, gate_name)(
                angle_radians(angle_text[:-1]), *_indices(operands)
            )
        elif name == "reset":
            flat.reset(_indices(operands)[0])
        else:
            getattr(flat, name)(*_indices(operands))

    rebuilt = original.copy_empty_like()
    for instruction in flat.data:
        qargs = [rebuilt.qubits[flat.find_bit(bit).index] for bit in instruction.qubits]
        cargs = [rebuilt.clbits[flat.find_bit(bit).index] for bit in instruction.clbits]
        rebuilt.append(instruction.operation, qargs, cargs)
    return rebuilt


def _index(operand: str) -> int:
    return int(operand[operand.index("[") + 1 : operand.index("]")])


def _classical_index(operand: str) -> int:
    return _index(operand)


def _indices(operands: str) -> list[int]:
    return [_index(operand.strip()) for operand in operands.split(",")]


class TzapPass(TransformationPass):
    """Run tzap as a Qiskit transformation pass.

    Input operations must already be in tzap's supported basis. Circuit name,
    metadata, quantum/classical registers, and bit identities are retained.

    Global phase is not tracked: the output equals the input only up to an
    unknown phase, and ``global_phase`` is copied from the input unchanged.
    Do not call ``.control()`` (or otherwise control) the optimized circuit;
    that turns the unknown phase into a wrong relative phase. Add controls
    first, then optimize.
    """

    def __init__(
        self,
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
    ) -> None:
        super().__init__()
        self._options: dict[str, Any] = {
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

    def run(self, dag: DAGCircuit) -> DAGCircuit:
        # Inlining a composite operation adds its phase to the DAG.
        outer_phase = dag.global_phase
        source_qasm = _dag_to_qasm(dag)
        original = dag_to_circuit(dag, copy_operations=False)
        original.global_phase = outer_phase
        result = optimize_qasm(source_qasm, **self._options)
        rebuilt = _rebuild_on_original_bits(original, sdk_qasm(result.qasm))
        return circuit_to_dag(rebuilt, copy_operations=False)


def optimize(circuit: QuantumCircuit, **options: Any) -> QuantumCircuit:
    """Optimize a Qiskit circuit with a one-pass Qiskit ``PassManager``.

    The result equals ``circuit`` only up to global phase; see ``TzapPass``.
    """

    optimized = PassManager([TzapPass(**options)]).run(circuit)
    if circuit.layout is not None:
        # A new PassManager starts without the previous layout. The pass
        # preserves physical bit positions, so the original mapping still applies.
        result = circuit.copy_empty_like()
        result.data = optimized.data
        return result
    return optimized


__all__ = ["TzapPass", "optimize"]
