# tzap API

## Circuits

A `Circuit` holds a list of gates over a fixed number of qubits.

```rust
use tzap::circuit::{Circuit, Gate};

let mut circuit = Circuit::new(2);
circuit.apply(Gate::h(0));
circuit.apply(Gate::cnot { control: 0, target: 1 });
circuit.apply(Gate::t(0));
```

To use `measure` gates, allocate classical bits with
`Circuit::with_cbits(num_qubits, num_cbits)` instead of `Circuit::new`.

### Named registers and construction

OpenQASM 2 circuits retain all `qreg` and `creg` declarations in source order,
including unused and zero-width registers. Each kind has its own sequence
of wire numbers. The first classical bit has ID 0 regardless of the number
of qubits declared before it. A register's offset is the sum of earlier
widths of the same kind.

```rust
use tzap::{circuit::{Circuit, Gate}, qasm, registers::RegisterSpec};

let mut circuit = Circuit::from_registers([
    RegisterSpec::quantum("data", 2),
    RegisterSpec::classical("flag", 1),
    RegisterSpec::quantum("work", 1),
])?;
circuit.apply(Gate::measure { qubit: 2, cbit: 0 });
let layout = circuit.register_layout();
assert_eq!(layout.quantum(2).unwrap().to_string(), "work[0]");
assert!(circuit.try_to_qasm()?.contains("measure work[0] -> flag[0];"));
assert!(qasm::try_serialize_flattened(&circuit)?.contains("measure q[2] -> c[0];"));
# Ok::<(), Box<dyn std::error::Error>>(())
```

**Rust migration** — Read `circuit.num_qubits()` and `circuit.num_cbits()`
through methods. The former public count fields could drift from the
declarations. Use `Circuit::from_gates` for a conventional circuit or
`Circuit::from_registers` for named storage. Read operations with `gates()`.
The conventional constructors create `q` and, for positive classical widths,
`c`. Use `try_new` and `try_with_cbits` to reject totals above `u32::MAX`
at construction.

`register_layout().declarations()` lists the kind, name, size and offset of
each register. `quantum(id)` and `classical(id)` return a declaration and
local index, or `None` for an invalid ID. Passes share the immutable layout.
Use `empty_like()` to clear the operations while retaining every declaration.
`with_gates(gates)` and `Circuit::from_parts(circuit.shared_layout(), gates)`
check operand bounds and distinctness. `apply` and `from_gates` check
distinctness only. Use `validate_operands()` to check bounds separately.

`qasm::serialize_flattened` and `qasm::try_serialize_flattened` deliberately
combine each space into a conventional register without changing wire IDs.
Neither modifies the original circuit.

### Supported gates

| Gate | Constructor |
|------|------------|
| X | `Gate::x(qubit)` |
| H | `Gate::h(qubit)` |
| S | `Gate::s(qubit)` |
| Sdg | `Gate::sdg(qubit)` |
| Z | `Gate::z(qubit)` |
| T | `Gate::t(qubit)` |
| Tdg | `Gate::tdg(qubit)` |
| Rz | `Gate::rz(angle, qubit)` |
| Phase | `Gate::p(angle, qubit)` |
| Y | `Gate::y(qubit)` |
| Square root of X | `Gate::sx(qubit)` |
| Rx, Ry | `Gate::rx(angle, qubit)`, `Gate::ry(angle, qubit)` |
| SWAP | `Gate::swap(first, second)` |
| CY, CH | `Gate::cy { control, target }`, `Gate::ch { control, target }` |
| CP | `Gate::cp { lambda, control, target }` |
| CRX, CRY, CRZ | `Gate::crx { theta, control, target }` (likewise `cry`, `crz`) |
| CSWAP | `Gate::cswap { control, first, second }` |
| CNOT | `Gate::cnot { control, target }` |
| CZ | `Gate::cz { control, target }` |
| Toffoli | `Gate::ccx { control1, control2, target }` |
| CCZ | `Gate::ccz { control1, control2, target }` |
| Measure | `Gate::measure { qubit, cbit }` |
| Reset | `Gate::reset(qubit)` |

Operands are `Qubit` and `CBit`, both aliases for `u32`. Integer literals
still work unannotated; a `usize` index needs `as u32`.

All parameterized gates take a checked `Angle`, rather than an `f64`. This is a Rust
source compatibility change. Explicit fractions retain mathematical pi;
numeric inputs retain their exact finite binary64 value. `angle::Angle` and
`symbolic_angle::Angle` are the same type:

```rust
use tzap::{angle::Angle, circuit::Gate};
let symbolic = Gate::rz(Angle::pi_fraction(1, 7)?, 0);
let numeric = Gate::rz_f64(0.3, 0)?;
assert!(Gate::rz_f64(f64::NAN, 0).is_err());
# Ok::<(), tzap::angle::AngleError>(())
```

`Gate::p_f64`, `Gate::rx_f64`, and `Gate::ry_f64` provide the same checked
numeric construction as `Gate::rz_f64`. `Gate::angle()` borrows a parameter
without changing it. Controlled gate equality compares literal parameters:
CRX/CRY/CRZ at 2π retain their control-branch phase.

A numeric `PI/4` is not inferred to be an exact pi fraction. Default folding
never adds rounding, snaps a small rotation to zero, or wraps a float modulo
a floating approximation to pi. Arithmetic promotes to arbitrary-precision
coefficients when needed. A resource limit or unproved rewrite leaves the affected
gates intact. Named T/S/Z gates retain exact discrete arithmetic.

Use `AngleContext` to construct general expressions, for example
`ctx.parse("sin(pi/7) + sqrt(2)/3")?`. All eight parameterized gate families
store these expressions directly. Equality and hashing compare literal scalars;
`0`, `2*pi`, and `4*pi` are distinct. Gate-aware proof queries supply a rotation
period explicitly. Controlled RX/RY/RZ use `4*pi` to retain relative phases.

Each optimization pipeline owns an arithmetic context; parallel workers own
independent contexts. `Pass::run_with_state` accepts a `PassState` for shared
interning and configurable `Limits`. Values survive that context's destruction.

### OpenQASM 2 circuit I/O

QASM decimal literals and expressions are exact: `0.1+0.2` means `3/10`.
`sin`, `cos`, `tan`, `exp`, `ln`, `sqrt`, and integer powers remain symbolic.
Serialization preserves exact scalar expressions. `parse_numeric_sdk` explicitly
interprets finite numeric literals as binary64 inputs; Qiskit and PennyLane
imports instead encode their existing float parameters as exact rational text.
Safe SDK export emits exact named phases and sums of binary64 parameters when
possible, and rejects unsupported conversions. Explicit lossy export records
uncertified conversions. Certified rotation synthesis encloses the whole
expression before independently verifying the resulting gate word.

An external reader that evaluates each arithmetic step in binary64 can
round an exact QASM expression differently. Use `tzap::qasm::serialize_sdk`
when exporting to such a reader. For exact QASM output, the writer can
retain the original angle expression if expanding it would exceed the
default reader's limits. If a proposed fold would make the parameter
unreadable, the pass keeps the original gates.

Use LF or CRLF for line endings. A lone carriage return in a `//` comment
is ambiguous across readers and is rejected. Register sizes and indices use
decimal integers without leading zeros. Each reset or measurement takes one
quantum operand, which may be a whole register.

Parse from and convert to OpenQASM 2.0. `from_qasm` returns
`Result<Circuit, String>`:

```rust
use tzap::circuit::Circuit;

let circuit = Circuit::from_qasm("
    OPENQASM 2.0;
    include \"qelib1.inc\";
    qreg q[2];
    h q[0];
    cx q[0],q[1];
").expect("invalid QASM");

let qasm_string = circuit.to_qasm();
```

Use `circuit.try_to_qasm()` for a structured `qasm::QasmWriteError` or
`tzap::qasm::try_serialize(&circuit)` for a string error. Both check operands,
register widths above `u32::MAX`, runtime symbols and angles that the default
OpenQASM 2 reader cannot represent. The convenience methods
`Circuit::to_qasm` and `tzap::qasm::serialize` panic in those cases. To keep
runtime declarations in scope, rewrite the surrounding OpenQASM 3 program.

The parser accepts every gate above, including `u1` for P and `cu1` for CP.
Serialization emits those QASM 2 aliases and expands SX, SWAP, and CSWAP
exactly. CRX and CRY serialize as basis changes around CRZ, retaining the
original checked angle without half-angle rounding. Only names from the
original `qelib1.inc` are needed for these expansions. Gate metrics
use `tzap::qasm::for_each_emitted_in` to account for the circuit's layout. For a standalone circuit
whose register names conflict with that library, exact export uses built-in
`U` and `CX` instead. Numeric SDK export can reject those names when a gate
requires a library definition. A register named `ccz` makes the writer
expand CCZ as H, CCX, H. `emitted_gate_names` accounts for these cases.

The QASM parser accepts `ccz` as a native circuit gate. `DecomposeToffoli`
lowers both `ccx` and `ccz` to Clifford+T.

Expressions may span lines. Native QASM serialization retains complete exact
expressions, including mixed pi and rational values. Resource and domain failures
produce explicit errors. Unbound free parameters remain outside the supported subset. Custom formals
are resolved and bound during inlining. `qasm::serialize_sdk` performs exact numeric export;
`serialize_numeric_lossy` explicitly permits approximation and counts each
uncertified conversion.

Custom `gate` definitions are fully inlined into existing `Gate` variants before
optimization. Parameterized bodies can call earlier definitions using scoped
formal parameters and qubits. All unitary calls support whole-register
broadcasting. `U`, `CX`, `u1`, `u2`, `u3`, and `id` lower to the existing basis;
serialization inlines the bodies and retains register declarations.

`tzap::qasm::parse_with_limits(source, ParseLimits)` exposes expansion budgets.
Defaults are custom call depth 256, expression nesting 256, ten million emitted
operations from custom calls or native register broadcasts, and twenty million
work units. Each call visit, bound qubit, bound parameter, and expression
opcode consumes one unit; cached constant expressions cost one unit instead.
Whole-register measurement and reset share these budgets with gate calls.
Each expanded measurement or reset costs one gate and one unit of work.
Even identity broadcasts consume work. Alias checks
run once before broadcasting rather than per lane. Explicit indexed native
statements are not capped. Checks and fallible
reservation happen before implicit expansion. Angles use exact symbolic
arithmetic; parameter binding does not reduce angles modulo a period. The parser
rejects recursion, forward references, conflicting names, nonunitary bodies,
barriers, classical guards, opaque calls and unsupported includes or expressions. Errors contain
statement line numbers and a bounded call trace for parameter evaluation failures.

## OpenQASM 2.0 programs

Use `qasm::parse_program` for classical equality guards, opaque declarations,
barriers, calls to `cu3` and interleaved declarations. The program parser
groups unguarded measurements with the surrounding gates. A guarded
measurement stays intact because evaluating the guard again after writing
one bit could change the result. Adjacent guarded gates must have the same
guard to share a region. Barriers and opaque calls separate regions.
For trusted imports, call `qasm::resolve_includes(source, directories)` first.
Gate definitions using standard `qelib1.inc` names are rejected even without
an explicit import. The program writer also rejects a register name that
would conflict with an import required by Clifford+T conversion.

```rust
use tzap::{qasm, optimize::{Level, Options}};

let src = r#"OPENQASM 2.0;
include "qelib1.inc";
qreg q[1];
creg c[1];
measure q -> c;
if(c==1) x q;
if(c==1) x q;
barrier q;"#;
let program = qasm::parse_program(src).unwrap();
let out = program.optimize(&Options { level: Level::O3, ..Default::default() }).unwrap();
assert!(out.qasm.contains("measure q -> c;"));
assert!(!out.qasm.contains("if("));
assert!(out.qasm.contains("barrier q;"));
```

Both versions use `tzap::program::Program` and `tzap::program::Output`.
For compatible 2.0 input, the CLI and Python use the flat circuit path.
A 2.0 program exposes its complete declaration list via
`Program::register_layout()`. Individual regions use compact local IDs.
The CLI reports `input.registers` and `output.registers` as ordered records
with `kind` (`quantum` or `classical`), `name`, `size` and `offset`.
An empty declaration list is `[]`. OpenQASM 3 uses `null` because scopes
and dynamic widths need not define a single global layout.

PBC conversion shares the layout via `PbcCircuit::register_layout()`.
PBC 0.1 text and diagrams use numeric IDs. Adding `--visualize-pbc`
preserves the QASM layout.
For rewritten 2.0 regions, the report counts expanded operations as emitted.
For example, a guarded CCZ becomes three guarded gates (H, CCX, H).

## OpenQASM 3 programs

Use `tzap::qasm3` for OpenQASM 3.0 and 3.1.

```rust
use tzap::{qasm3, optimize::{Level, Options}};

let source = r#"OPENQASM 3.1;
include "stdgates.inc";
qubit[2] q;
t q[0];
bit b = measure q[0];
tdg q[0];
switch (int(b)) {
    case 0 { h q[1]; h q[1]; }
    default { t q[1]; t q[1]; }
}
"#;
let program = qasm3::parse(source)?;
assert_eq!(program.regions().len(), 3); // measured block and two switch arms
let output = program.optimize(&Options { level: Level::O1, ..Default::default() })?;
assert!(output.qasm.contains("s q[1];"));
assert_eq!(output.report.output.gates, 2); // measurement and S
# Ok::<(), Box<dyn std::error::Error>>(())
```

The frontend follows the [3.1 grammar](https://openqasm.com/versions/3.1/grammar/index.html).
`OPENQASM 3;` and `OPENQASM 3.0;` select 3.0. Switch statements and standalone
scopes require 3.1. Without a header, `qasm3::parse` defaults to 3.1. The CLI
and Python detect distinctive 3.x syntax and default to 2.0 for ambiguous
legacy inputs. If a rewrite removes the last distinctive 3.x syntax,
tzap adds a 3.1 header to prevent a second run from selecting 2.0.
Include the version for reliable dispatch.

### What gets optimized

`Program::source` borrows the original text. Each `Program::regions` circuit
numbers qubits and writable classical bits locally. `Program::optimize` and `optimize_with`
map results back to source operands and preserve the rest of the program.
They visit branch arms, loop bodies, nested scopes, and eligible `def` bodies
independently. They never unroll a loop or move gates across a control-flow
edge. A replacement for an unbraced conditional or loop body stays inside
that body even if the replacement contains zero or several gates.

- The [standard library](https://openqasm.com/versions/3.1/language/standard_library.html)
  uses native circuit gates. The frontend resolves broadcasts, constant
  slices and aliases, physical labels, and simple loop indices. It splits
  runs when subscripts may alias. Supported modifiers include inverses,
  bounded integer powers, and controls with known native equivalents.
  A native CCZ can be emitted as `ctrl(2) @ z`.
- A resolved measurement enters the region as one `Gate::measure` per qubit.
  Repeated writes to the same bit and aliases of that bit use the same slot.
  A discarded result gets a private slot. The writer checks the ordered
  qubit and bit pairs and retains the original measurement statement,
  including a register broadcast. It keeps the original region if a rewrite
  splits a broadcast. For example, `t q; b = measure q; tdg q;` can reduce to
  `b = measure q;`. A pair of X rotations cannot cancel across that measurement.
- Feedback, other classical operations, resets, barriers, pragmas, annotations,
  and unresolved calls end a run. A validated fixed gate on up to three
  qubits can enter as `Gate::Custom`. SuperOpt checks the exact matrix.
  The default synthesis basis can reuse these calls as replacements.
  Use `qasm3::parse_with_options(source, true)` to expand eligible calls
  before the passes. A modified custom call stays intact.
  Definitions of `U` and standard library gates are rejected even without
  an explicit import. Local definitions of `ccz` and `cu1` take precedence
  over the corresponding shortcuts. A recognized CCZ implementation can
  still use the native CCZ representation.
  Gate and `defcal` declarations must be global. The frontend checks all
  global bindings for conflicts with explicit or inserted `stdgates.inc`
  imports, regardless of declaration order.
  Ordinary optimization preserves timed statements, boxes, calibration
  bodies, and calibrated gate names. Strict Clifford+T conversion rejects
  programs with `defcal` because it cannot verify their calibrated behavior.
  Subroutines stay intact when the source uses `durationof`
  or a box with a specified duration.
- The frontend provides `stdgates.inc`. For trusted external files, call
  `qasm3::resolve_includes(source, directories)` and pass the returned text
  to the parser. This step expands nested includes in source order.
  The CLI searches relative to the input and accepts repeatable `-I` paths.
  Python string input requires `include_paths` for external files.
  A missing file or a cycle stops the run before optimization.
- This is a source optimizer. It checks syntax and resolved gate operands
  but leaves general classical type checking, external linking, and scheduling
  to the target compiler. Decomposition applies only to eligible regions.
  Strict Clifford+T output also checks statically resolvable operands in
  boxes and annotated scopes, including aliases and broadcast lanes.
  PBC conversion and visualization reject OpenQASM 3 input.

### Parameters and reporting

For eligible logical gate parameters, tzap treats decimal literals and
multiples of pi as exact mathematical values. Integer division truncates
toward zero. The evaluator checks the width of integer constants and leaves
uncertain promotions and overflow in the source. For classical constants of
type `float[32]` or `float[64]`, it checks for rounding before substitution.
It assumes binary64 for an unsized `float`.
Explicit `angle[n]` constants can enter a pass when representable exactly
as ticks, with modular addition and truncating division. Runtime `angle` and
`float` names can enter P and axis rotations as symbols. Both phase passes
can cancel opposite angles. The writer checks widths and avoids introducing
floating-point arithmetic that can round. Casts, calls, and unsupported
arithmetic stay in source. This model does
not simulate target-specific floating-point or gate-binding rounding.

A `Program::rewrite_regions` callback must preserve the region's symbol
bindings. It may return symbolic P, Rx, Ry and Rz gates. Symbolic controlled
rotations are rejected because modular angle arithmetic can change a
relative phase on the control.

Before using a floating-point gate argument, tzap compares its exact value
with binary64 evaluation in source order. The allowed difference is one
binary64 spacing at a full turn (2⁻⁵⁰ radians). If the bound exceeds that
limit, the gate stays in the source. This check also covers arithmetic
inside custom gate bodies after argument binding. The writer applies the same check to
emitted parameters and keeps the input region on failure. This check is
per parameter and provides no bound on accumulated program error.

Rotation synthesis bounds apply per gate execution. A loop can repeat a
synthesized gate arbitrarily often, so no program-wide bound is reported.

Register widths must be compile-time constants. If tzap cannot evaluate a
width, operations on that register stay in the source. In this case
`Program::has_unresolved_widths()` returns true, `Program::num_qubits()`
counts only resolved qubits, and the CLI reports `null` for `input.qubits`
in JSON.

Counts are static. They sum the native operations in each region once,
plus resolved measurements and resets outside those regions. Opaque statements do not contribute
to those counts. Depth sums local depths and does not estimate scheduled
latency. The CLI's JSON report adds `openqasm3.regions` and
`openqasm3.metrics`. For conversion, input counts and gate sets describe
the regions after binding custom gates for the requested target. Use
`Version::parse_for_optimization` to inspect those regions in Rust.
Python's `optimize_qasm` returns the same static metrics.

For both OpenQASM versions, the CLI's JSON `output.gate_set` lists names
from executable statements in the output, excluding gate definitions.
For example, it distinguishes `u1` from `p` and retains modifiers such as
`ctrl(2) @ z`. The native `Output::gate_set` in Rust tracks the operations
used for optimization and basis checks.

## Optimizing

`tzap::optimize` runs the same staged workflow as the `tzap` CLI: optimize
the input circuit, apply requested decompositions, then optimize the changed
circuit again. There is no need to assemble one pass at a time to get the
CLI's results.

```rust,ignore
use tzap::circuit::Circuit;
use tzap::optimize::{Options, optimize};

let circuit = Circuit::from_qasm(qasm)?;
let (optimized, report) = optimize(&circuit, &Options::default())?;

println!(
    "{} → {} gates, {} → {} T",
    report.baseline.gates, report.output.gates,
    report.baseline.t, report.output.t,
);
# Ok::<(), Box<dyn std::error::Error>>(())
```

`Options::default()` is the CLI's default: `-O3`, sequential, and no
CCX/CCZ, CZ, or Rz decomposition.

| Field | Default | Meaning |
|-------|---------|---------|
| `level` | `Level::O3` | `O1` (cancel + phase-fold), `O2` (adds SuperOpt, 2 rounds), `O3` (same, to a fixpoint), `Osuper` (`O3` with the bigger SuperOpt bounds) |
| `passes` | `None` | An explicit `Vec<PassName>` pipeline overrides `level`. List decompositions as passes and leave the selective decomposition flags off |
| `fixpoint` | `false` | Repeat until the gate count stops falling. Only consulted for pipelines that aren't already fixpoint loops (`passes`, or `O1`) |
| `decompose_rotations` | `false` | Decompose P, Rz/Rx/Ry, CP, and CRz/CRx/CRy into Clifford+T |
| `decompose_rz` | `false` | Compatibility alias for `decompose_rotations` |
| `decompose_cz` | `false` | Decompose CZ into H+CX+H before optimizing |
| `decompose_ccx` | `false` | Decompose CCX and CCZ into Clifford+T |
| `to_clifford_t` | `false` | Require H, X, Z, S, Sdg, T, Tdg, and CX for all unitary gates |
| `keep_ccx` | `false` | Also permit CCX and CCZ during Clifford+T conversion |
| `rz_epsilon` | `1e-10` | Per-input-gate certified spectral epsilon for rotation decomposition |
| `parallel` | `false` | Optimize gate-contiguous chunks concurrently, then concatenate |
| `superopt` | all `None` | Per-run overrides for the SuperOpt window/MURM bounds |
| `superopt_gates` | `Auto` | Base MURM basis plus native CZ/CCX/CCZ gates present in the current stage |

`Report` carries three sets of `Metrics` (`gates`, `two_qubit`, `depth`, `t`,
`rz`): `input` as handed in, `baseline` (the same original input comparison
point), and `output`. All three count statements as `to_qasm` writes them
(`tzap::qasm::for_each_emitted`): a SWAP counts as three CX gates, CRX/CRY
include their basis changes, and CSWAP counts its CCX, so the numbers describe
the emitted program. Requested decompositions are opt-in middle stages:
optimize the input circuit, decompose CCX/CCZ then CZ then rotations, and optimize
again when a decomposition changed the circuit.

`t` and `count_t` include exact T-equivalent P/Rz/Rx/Ry rotations, the
half-angle terms of CP/CRx/CRy/CRz, and CH's two T gates. `rz` and `count_rz`
count arbitrary-angle terms still requiring synthesis: one per ordinary
rotation or phase gate, two per controlled rotation, and three per CP.
Only proven exact angles are classified as Clifford+T; decimal approximations
remain arbitrary-angle terms. Native CCX/CCZ/CSWAP are counted as gates rather
than assigned an implicit T cost.

`Report::numerical` records resource-limited folds, randomized matching,
certified syntheses and their outward-summed error bounds. Legacy preserved-source,
numeric-fallback and rounded/nonfinite-fold fields remain present and are zero
under the `exact_symbolic` input policy.

`PhaseFoldRand` tests Boolean expressions by evaluating their polynomials in
GF(2¹²⁸). Each new variable gets 16 fresh bytes from the operating system.
If a read fails, the pass returns its input unchanged. Assuming independent
uniform samples, a nonzero polynomial of degree at most 2³² evaluates to zero
with probability at most 2⁻⁹⁶. This bound covers one equality. Matching up to
complement tests two equalities, and a run must account for all candidate
pairs and constant tests across all passes. Exact angle arithmetic does not
eliminate this risk.

Explicit `DecomposeRotations` requests permit approximation of complete symbolic
input angles. An integer interval evaluator bounds target conversion and reduction;
an independent verifier checks the resulting gate words, including full controlled
operators. Epsilon is a positive finite binary64 spectral bound per input gate.
Exact decompositions take priority. Approximation requests below `1e-80` or
beyond evaluator resource limits fail explicitly. The lower bound applies to
the whole gate before splitting a controlled rotation into terms. Summed
bounds cover synthesis error, and the existing probabilistic matching contract
remains separate. Exact folds add no arithmetic rounding.
`DecomposeRotations::try_run` and the optimizer return errors when certification fails; the infallible `Pass` adapter
returns the original circuit. Exact quarter turns lower without approximation.

Y, SX, SWAP, CY, CH, and CSWAP have exact input matrices for SuperOpt; its
synthesis basis remains unchanged. The individual decomposition passes leave CH and CSWAP
native. `to_pbc` lowers Y, SX, CY, SWAP, CH, CSWAP, quarter-turn single-qubit
rotations, and Clifford-angle controlled rotations exactly. For other rotations,
`tzap::pbc::needs_decomposition` is true and the `UnsupportedGate` error names
the pass to run first.

The post-decomposition MURM basis excludes every gate family requested for
decomposition, including gates named in an explicit `superopt_gates` basis.
Within an explicit `passes` pipeline, `Auto` is resolved independently at each
SuperOpt occurrence from the circuit produced by the preceding passes.
After `DecomposeCz` or `DecomposeToffoli`, later SuperOpt passes exclude CZ
or the CCX and CCZ family respectively, including in later fixpoint rounds.
In a preset pipeline with rotation decomposition enabled, a final synthesis
step lowers any numeric rotations exposed by cancellation of runtime symbols.

### Reporting progress

`optimize` is silent. To report progress, implement `Observer` (every method
defaults to doing nothing) and call `optimize_with`:

```rust,ignore
use tzap::circuit::Circuit;
use tzap::optimize::{Metrics, Observer, Options, optimize_with};

struct Log;

impl Observer for Log {
    fn progress_update(&self, round: Option<usize>, current: &Circuit, baseline: Metrics) {
        eprintln!("round {round:?}: {} → {} gates", baseline.gates, current.gates.len());
    }
}

let (optimized, _) = optimize_with(&circuit, &Options::default(), &Log)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

Events fire from whichever thread reaches them, so an `Observer` must be
`Sync`; under `parallel`, `chunk_done` is called concurrently from rayon
workers. The chunk workers' own pipelines are always observed by `Silent`,
since their events would otherwise interleave. Set `tracks_chunks` to `true`
to receive the `chunks_start`/`chunk_done`/`chunks_end` events — they're
skipped by default, along with the whole-circuit stitch needed to compute
their metrics.

## Passes

The passes below are the building blocks `tzap::optimize` composes. Reach for
them directly to build a pipeline it doesn't offer.

Every pass implements the `Pass` trait:

```rust,ignore
use tzap::pass::Pass;

pub trait Pass {
    fn name(&self) -> &str;
    fn run(&self, circuit: &Circuit) -> Circuit;
}
```

A custom pass only needs to supply `name` and `run`.

### Available passes

| Pass | Import | Description |
|------|--------|-------------|
| `DecomposeToffoli` | `tzap::decompose` | Breaks CCX and CCZ gates into Clifford+T |
| `DecomposeCz` | `tzap::decompose` | Explicitly lowers CZ gates to H+CX+H |
| `DecomposeRotations` | `tzap::decompose` | Decomposes phase gates and ordinary/controlled rotations into Clifford+T |
| `ToCliffordT` | `tzap::clifford_t` | Converts all unitary gates to the requested basis or returns an error |
| `CancelGates` | `tzap::cancel` | Removes adjacent self-inverse gate pairs (HH, XX, etc.) |
| `SuperOpt` | `tzap::super_opt` | Replaces small windows using its shared MURM |
| `PhaseFoldRand` | `tzap::phase_fold_rand` | Merges T/Rz gates across the circuit via randomized parity tracking |
| `PhaseFoldPauli` | `tzap::phase_fold_pauli` | Merges T/Rz rotations across Clifford gates using exact axis and commutation checks; a measurement allows axes that commute with Z on its qubit, and a reset allows axes that act trivially on its qubit |
| `CnotMin` | `tzap::cnot_min` | Re-synthesizes CNOT-dihedral blocks to cut two-qubit gates |

Every optimization level runs `PhaseFoldPauli` right after `PhaseFoldRand`:
`PhaseFoldRand` also merges S, S† and Z phases, and `PhaseFoldPauli` then finds
the folds across H. It handles every gate kind, and also runs
independently on the original circuit. The CLI equivalent for the combined
pipeline is `--passes CancelGates,PhaseFoldRand,PhaseFoldPauli`. In
`PhaseFoldPauli`, fingerprints only locate possible matches. The pass checks
axis equality and intervening commutation exactly. Arbitrary Rz angles use
exact symbolic addition. Rz angles
close to a Clifford+T angle are not rounded to it.

### Running passes

Run a single pass:

```rust,ignore
use tzap::decompose::DecomposeToffoli;

let optimized = DecomposeToffoli.run(&circuit);
```

Run a pipeline:

```rust,ignore
use tzap::decompose::DecomposeToffoli;
use tzap::cancel::CancelGates;
use tzap::phase_fold_rand::PhaseFoldRand;
use tzap::pass::{Pass, PassResult, run_passes, count_t};

let passes: Vec<&dyn Pass> = vec![
    &DecomposeToffoli,
    &CancelGates,
    &PhaseFoldRand,
];

let result: PassResult = run_passes(&circuit, &passes);
println!("{} gates, {} T", result.circuit.gates.len(), count_t(&result.circuit));
```

`run_passes` returns a `PassResult`:

```rust,ignore
pub struct PassResult {
    pub circuit: Circuit,
    pub t_after_first: usize,       // T-count after only the first pass
    pub gates_after_first: usize,   // gate count after only the first pass
}
```

The `t_after_first` / `gates_after_first` fields are useful for
attributing reductions to the leading decomposition pass when reporting
end-to-end numbers. Helpers `count_t` and `count_rz` are also exposed
from `tzap::pass`.

### SuperOpt

`SuperOpt` is a peephole pass. It scans each maximal connected subcircuit window
and replaces it with the smallest equivalent circuit from a precomputed
MURM, applying a rewrite only when it strictly reduces the
gate count. Every replacement is verified by matrix equality up to global phase
before use, so rewrites are always semantics-preserving. Matrices use exact
Clifford+T arithmetic; Rz gates act as window barriers and are left unchanged.
The pass accepts unitary circuits only.

```rust,ignore
use tzap::super_opt::{SuperOpt, MurmConfig};

let pass = SuperOpt::new(3, 10, MurmConfig::default())?;
let result = pass.run(&circuit)?;
println!("{} rewrites", result.rewrites.len());
# Ok::<(), Box<dyn std::error::Error>>(())
```

Parameters:

- `max_qubits` — maximum distinct qubits in a scanned window.
- `window_gates` — maximum gates in a scanned window.
- `MurmConfig::new(max_qubits, max_gates, max_entries_per_qubit)` — bounds
  for the MURM, independent of the window size; `default()` is
  `(3, 8, 200_000)`. A MURM entry can only ever be used when it's strictly
  smaller than the window it would replace, so `max_gates` never needs to exceed
  `window_gates - 1`.

For a materially more thorough (but slower to build) configuration — the CLI's
`-Osuper` uses exactly this — try:

```rust,ignore
use tzap::super_opt::{SuperOpt, MurmConfig};

let pass = SuperOpt::new(5, 30, MurmConfig::new(5, 29, 5_000_000))?;
# Ok::<(), tzap::super_opt::SuperOptError>(())
```

**MURM construction and caching.** Building the MURM is the
expensive part — breadth-first enumeration over the gate library, bounded by
`max_gates` and `max_entries_per_qubit`. The exact basis is part of
`MurmConfig` and the cache identity. MURMs are cached two ways:

1. **Per-process, in-memory.** Every `SuperOpt::new` call with the same
   `MurmConfig` shares one already-built MURM for the life of the
   process (`Arc`-backed, keyed by config).
2. **On disk, across processes.** The built MURM is also persisted under
   `<cache root>/murm/` (one file per distinct config), so a later
   process with the same config loads it in well under a second instead of
   rebuilding it. The reader bounds every stored length, validates roots,
   parent ordering, gate operands/basis, metadata, exact EOF, and a full-body
   checksum before accepting a MURM. A missing, stale, or corrupt cache file
   is never a hard error — it triggers a fresh build, which then gets cached
   for next time. Call `tzap::super_opt::murm_is_cached(config)` to check up
   front whether a matching cache candidate exists (useful for deciding
   whether the next `SuperOpt::new` is likely to be slow); the subsequent load
   remains authoritative and may rebuild a candidate whose body is invalid.

   The cache root follows the XDG Base Directory Specification:
   `$XDG_CACHE_HOME/tzap`, falling back to `$HOME/.cache/tzap`, with
   `$TZAP_CACHE_DIR` overriding both. A native Windows process has none of
   those, so `%LOCALAPPDATA%\tzap` and then `%USERPROFILE%\.cache\tzap` are
   tried after them. `tzap::super_opt::set_cache_dir(dir)`
   overrides it for the process (call it once, before any MURM is built);
   `cache_dir()` reports the location in force, `cache_entries()` lists what
   is cached, and `clear_cache()` deletes it. Pre-MURM synthesis tables under
   `~/.tzap/superopt-tables/` use an incompatible format and are not read as
   MURMs. Both listing and clearing require a recognized filename and a
   matching current MURM header. Obsolete tables may be deleted manually.

`SuperOpt` also implements `tzap::pass::Pass`. Chain `.without_subcircuits()` when
only the optimized circuit is needed, to skip retaining per-window diagnostics.
Chain `.incremental()` when repeatedly re-running the same pass instance on
successive versions of one evolving circuit (e.g. inside a fixpoint loop) — it
anchors new windows only near what changed since the previous `run` call,
which is unsound if the instance ever sees unrelated circuits or concurrent
chunks, so don't share an incremental instance across parallel workers.

### Clifford+T output

```rust,ignore
use tzap::clifford_t::ToCliffordT;

let target = ToCliffordT { keep_ccx: true, ..Default::default() };
let converted = target.try_run(&circuit)?;
```

Use `Options::to_clifford_t` or Python's `to_clifford_t=True` for the full
optimization pipeline. Presets optimize native gates first. Conversion then
expands remaining custom gates, lowers fixed gates such as CH and CSWAP,
and folds angles before synthesis. When conversion changes the circuit, a
second optimization stage restricts SuperOpt to the output basis.

With explicit passes, `to_clifford_t` converts after the listed passes.
List `ToCliffordT` to choose the conversion point instead. After conversion,
SuperOpt can use only gates allowed by both `superopt_gates` and the target.
If they have no gates in common, tzap skips SuperOpt for that stage.
`keep_ccx` permits both CCX and CCZ and conflicts
with `decompose_ccx` and `DecomposeToffoli`. It does not prevent cancellation.
OpenQASM 3 spells CCZ as `ctrl(2) @ z`.

Program conversion checks the emitted source, including calls outside
optimization regions. It fails if a runtime angle survives, a call has no
known implementation, or a protected scope prevents a required rewrite.
Measurements, resets, barriers, and classical control flow remain in the
program. The error budget applies to each synthesized rotation. A loop can
execute the same rotation many times, so the program report omits a total
error bound when synthesis occurs.

### DecomposeRotations epsilon

Control the approximation precision with the `epsilon` field (default `1e-10`):

```rust,ignore
use tzap::decompose::DecomposeRotations;

let pass = DecomposeRotations { epsilon: 1e-6 };
let cliffordt = pass.run(&circuit);
```

`DecomposeRz`, `PassName::DecomposeRz`, `--decompose-rz`, and `decompose_rz`
remain compatibility aliases with the generalized rotation behavior.

`PhaseFoldPauli` folds P/RX/RY/RZ and T/T† using signed Pauli axes and checked
angle sums. Y, SX, CY, and SWAP update its Clifford frame. Controlled rotations,
CH, and CSWAP end its analysis region. Numeric sums that would round or overflow
are declined; exact pi fractions stay symbolic, including mixed symbolic and
numeric contributions. Qiskit and PennyLane convert emitted symbolic angles to
framework numeric parameters explicitly when rebuilding their circuits.
