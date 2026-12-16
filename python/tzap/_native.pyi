class TzapError(Exception): ...
class QasmError(TzapError): ...
class OptimizationError(TzapError): ...

__version__: str
__all__ = [
    "OptimizationError",
    "QasmError",
    "TzapError",
    "__version__",
    "_optimize_qasm",
    "_qasm_note",
    "_sdk_qasm",
    "_write_output",
]

def _optimize_qasm(
    qasm: str,
    *,
    level: str = "O3",
    passes: list[str] | None = None,
    fixpoint: bool = False,
    decompose_rotations: bool = False,
    decompose_rz: bool = False,
    decompose_cz: bool = False,
    decompose_ccx: bool = False,
    to_clifford_t: bool = False,
    keep_ccx: bool = False,
    inline_custom_gates: bool = False,
    include_paths: list[str] | None = None,
    rz_epsilon: float = ...,
    parallel: bool = False,
    superopt_qubits: int | None = None,
    superopt_window_gates: int | None = None,
    superopt_murm_entries: int | None = None,
    superopt_gates: str = "auto",
    protected_output: str | None = None,
) -> tuple[
    str,
    tuple[
        tuple[int, int, int, int, int],
        tuple[int, int, int, int, int],
        tuple[int, int, int, int, int],
        tuple[int, int, int, int, int, int, bool, int, int, float | None],
        bool,
    ],
]: ...
def _qasm_note(qasm: str) -> str | None: ...
def _sdk_qasm(qasm: str) -> str: ...
def _write_output(path: str, text: str) -> None: ...
