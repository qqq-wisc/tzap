"""Python interface to tzap's native optimizer."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from typing import Any

from . import _native

TzapError = _native.TzapError
QasmError = _native.QasmError
OptimizationError = _native.OptimizationError


@dataclass(frozen=True)
class Metrics:
    """Circuit metrics collected in one traversal by tzap."""

    gates: int
    two_qubit: int
    depth: int
    t: int
    rz: int


@dataclass(frozen=True)
class NumericalReport:
    """No added rounding in folding; input interpretation and synthesis differ."""

    preserved_expressions: int
    numerical_fallbacks: int
    skipped_rounded_folds: int
    skipped_nonfinite_folds: int
    skipped_coefficient_limit_folds: int
    uncertified_syntheses: int
    randomized_matching: bool
    certified_syntheses: int = 0
    failed_certifications: int = 0
    certified_error_bound: float | None = 0.0
    input_policy: str = "exact_symbolic"
    folding: str = "no_added_rounding"
    synthesis_error_scope: str = (
        "accepted_angle_per_input_gate; summed_bound_covers_synthesis_only"
    )


@dataclass(frozen=True)
class OptimizationReport:
    """Input/baseline metrics and metrics after the staged optimization."""

    input: Metrics
    baseline: Metrics
    output: Metrics
    numerical: NumericalReport


@dataclass(frozen=True)
class OptimizationResult:
    """Optimized OpenQASM and the metrics for that optimization run."""

    qasm: str
    report: OptimizationReport


def _metrics(raw: tuple[int, int, int, int, int]) -> Metrics:
    return Metrics(*raw)


def optimize_qasm(
    qasm: str,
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
    inline_custom_gates: bool = False,
    include_paths: list[str] | None = None,
    rz_epsilon: float = 1e-10,
    parallel: bool = False,
    superopt_qubits: int | None = None,
    superopt_window_gates: int | None = None,
    superopt_murm_entries: int | None = None,
    superopt_gates: str = "auto",
) -> OptimizationResult:
    """Optimize an OpenQASM 2.0, 3.0, or 3.1 program with tzap.

    ``level`` accepts ``"O1"``, ``"O2"``, ``"O3"`` (the default), or
    ``"Osuper"``. Supplying ``passes`` replaces the level's default pipeline.
    Pass names are the same as the CLI's ``--passes`` names.

    Native ``ccx``, ``ccz``, ``cz``, phase gates, and rotations are preserved unless
    their matching ``decompose_*`` option is enabled. ``decompose_rotations``
    lowers P, RZ/RX/RY, CP, and CRZ/CRX/CRY. ``decompose_rz`` is a compatibility alias.
    ``decompose_ccx`` lowers CCX and CCZ. Both options leave CH and CSWAP native.
    ``superopt_gates`` is
    ``"auto"``, ``"base"``, or an explicit comma-separated synthesis basis.

    ``to_clifford_t`` requires every executable unitary gate to be in
    H, X, Z, S, Sdg, T, Tdg, CX. ``keep_ccx`` also permits CCX and CCZ.
    Rotation synthesis uses ``rz_epsilon`` per gate. Unresolved rotations
    and unsupported operations raise an optimization error.

    The program frontend preserves control flow and applies passes to gate
    sequences within basic blocks. Counts sum native operations statically.
    Supply include_paths to enable local OpenQASM files. Includes are
    expanded into the result. Use inline_custom_gates to expand eligible
    calls before optimization. Calibration and timing boundaries stay in
    the source. Synthesis bounds apply per execution of a gate.

    OpenQASM 2 output preserves register names, sizes, declaration order,
    and measurement destinations. Broadcasts can become indexed operations.
    OpenQASM 2 programs preserve guards, barriers, and opaque calls.
    Adjacent unitary operations with identical guards can optimize together.
    Flat OpenQASM 2 output uses original ``qelib1.inc`` names. P and CP are
    written as ``u1``/``cu1``, and SX, SWAP, CSWAP, CRX, and CRY as exact
    expansions (CRX/CRY around ``crz``). Report metrics count those statements.

    The CPU-heavy optimizer releases Python's GIL while it runs.
    """

    pass_list: Sequence[str] | None
    pass_list = None if passes is None else tuple(passes)
    return _optimize_with_report(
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
        inline_custom_gates=inline_custom_gates,
        include_paths=include_paths,
        rz_epsilon=rz_epsilon,
        parallel=parallel,
        superopt_qubits=superopt_qubits,
        superopt_window_gates=superopt_window_gates,
        superopt_murm_entries=superopt_murm_entries,
        superopt_gates=superopt_gates,
    )


def _optimize_with_report(qasm: str, **options: Any) -> OptimizationResult:
    optimized, raw_report = _native._optimize_qasm(qasm, **options)
    if raw_report[4]:
        numerical = NumericalReport(
            *raw_report[3], synthesis_error_scope="accepted_angle_per_gate_execution"
        )
    else:
        numerical = NumericalReport(*raw_report[3])
    report = OptimizationReport(
        input=_metrics(raw_report[0]),
        baseline=_metrics(raw_report[1]),
        output=_metrics(raw_report[2]),
        numerical=numerical,
    )
    return OptimizationResult(optimized, report)
