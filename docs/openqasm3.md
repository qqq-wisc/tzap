# How tzap optimizes OpenQASM 3.1

An OpenQASM program can measure a qubit and use the result to select the next gate.
The optimizer must preserve this decision.

The OpenQASM 3 frontend keeps the source program and builds small circuits for the existing passes.
Each circuit contains a sequence of gates that can run together on one path.
The passes never have to interpret a classical expression or follow a branch.

## Follow one program through the optimizer

Save this program as `feedback.qasm`.

```qasm
OPENQASM 3.1;
include "stdgates.inc";
input float[64] theta;
qubit[2] q;
bit flag = measure q[0];
if (flag) {
    h q[1]; h q[1]; x q[1];
} else {
    t q[1]; t q[1];
}
rz(theta) q[1];
x q[1]; x q[1];
```

Run the optimizer.

```sh
tzap feedback.qasm -O1 -o optimized.qasm --json
```

The output program contains these statements.

```qasm
OPENQASM 3.1;
include "stdgates.inc";
input float[64] theta;
qubit[2] q;
bit flag = measure q[0];
if (flag) {
    x q[1];
} else {
    s q[1];
}
rz(theta) q[1];
```

The measurement still writes to `flag`. The same condition selects the same branch.
The rotation still reads `theta` at run time. The passes can use its name without knowing its value.

The optimizer processes three **regions**. A region is a sequence of gates that the frontend can give to one pass pipeline.

| Region | Input | Result |
| --- | --- | --- |
| True branch | H, H, X | The two H gates cancel. X remains. |
| False branch | T, T | The two T gates combine to form S. |
| After the branch | RZ(theta), X, X | The two X gates cancel. RZ(theta) remains. |

The report counts nine operations before optimization and four after optimization.
Both counts include the measurement, both branches, and the symbolic rotation.
A single execution takes only one branch.

## Select the language version

Use a version header when you can. The CLI and Python use the same selection rules.

| Input | Frontend |
| --- | --- |
| `OPENQASM 2.0;` | The [2.0 frontend](openqasm2.md), with a fast path for flat circuits |
| `OPENQASM 3;` or `OPENQASM 3.0;` | The program parser with the 3.0 syntax rules |
| `OPENQASM 3.1;` | The program parser with 3.1 features, including `switch` and standalone scopes |
| No header | Detect 3.x syntax. Keep the 2.0 interpretation for ambiguous legacy circuits. |

For example, a 2.0 circuit can use `bit` as a register name.
The word alone cannot identify the version.
The version also affects arithmetic. In a 2.0 gate parameter, `1/2` represents one half.
In 3.1, division of these two integer literals gives zero. Use `1.0/2` for one half.
A rewrite can remove the last statement that identifies a headerless 3.x program.
If the next run would select 2.0, the writer adds an `OPENQASM 3.1;` header.

In Rust, use `tzap::qasm3::parse` for a program. This entry point assumes 3.1 if the header is absent.
Use `tzap::qasm::parse_program` for a 2.0 program or `Circuit::from_qasm` for a flat 2.0 circuit.
In Python, use `tzap.optimize_qasm` for either version.

## How a basic block becomes one or more circuits

A basic block is a sequence of statements with one entry and no internal branch.
A pass can use only part of a block if the block also contains classical operations or other constraints.

1. The parser records the source positions of statements and the bodies of control statements.
2. The frontend resolves the names, parameters, and qubits of each eligible gate.
3. It assigns local qubit numbers and appends the gate to the current circuit.
4. When a statement ends the region, the frontend saves the circuit and its map back to the source.
5. The optimizer runs the requested passes on each circuit independently.
6. The writer replaces changed regions and applies the include and gate-name rules below. It copies the other source text.

The frontend visits each arm of an `if` or `switch` separately.
It processes a `for` or `while` body once. It leaves the number of iterations to the program.
A gate at the end of one iteration cannot cancel a gate at the start of the next.

A declaration, assignment, measurement, reset, barrier, or unresolved call ends the current region.
The same rule applies to `break`, `continue`, `return`, and `end`.
If an unbraced body becomes empty or expands to several gates, the writer adds braces.
This keeps each replacement under the original condition.

## How tzap handles classical data

The parser recognizes classical syntax. A separate evaluator computes a limited set of constant values.
It uses those values for gate parameters, modifiers, register sizes, and indices.
It leaves the original declarations and classical statements in the file.

| Construct | What the frontend does |
| --- | --- |
| `input`, `output`, mutable variables, and measurement results | Preserve reads and writes. Leave decisions that depend on these values to the program. |
| `const int[n]` and `const uint[n]` | Check the width and signedness. Stop evaluation if an intermediate value can overflow or the conversion is uncertain. |
| Integer expressions | Apply operator precedence. Truncate division toward zero. Treat `**` as a power and `^` as bitwise XOR. Leave bitwise operations in the source. |
| Decimal and pi terms in gate parameters | Use exact rational coefficients for expressions of the form `a*pi + b`. Write fractions with a decimal point to prevent integer division. |
| Classical floating-point constants | Check for rounding before substituting a value. Support 32-bit and 64-bit precision. Assume binary64 for an unsized `float`. |
| `angle[n]` | Represent one turn by 2ⁿ ticks. Use exact initial ticks, wrap addition and subtraction, and truncate division by a supported integer. |
| Arrays, bit strings, casts, complex values, functions, and external calls | Preserve the expression and its evaluation order. Keep a dependent gate in place when its parameter cannot be resolved. |

For example, `const angle[4] a = 7*pi/8;` gives seven ticks.
The expression `a/2` gives three ticks, or `3*pi/8`.
Ordinary division of the real number `7*pi/8` would give `7*pi/16`.
The declared type changes the result.

Floating-point evaluation can change the angle before a gate runs.
For example, `(1e20 + 1.0) - 1e20` gives one in exact arithmetic and zero in binary64.
The frontend checks both results. It keeps the original gate if the difference can exceed 2⁻⁵⁰ radians.
This limit is the spacing between adjacent binary64 values near one full turn.
The writer checks each new parameter again. The limit applies separately to each parameter.

Each nested scope has its own bindings.
If a local name hides `pi`, a replacement that requires the built-in `pi` spelling is unsafe.
The writer then keeps the original region.

The parser follows the [3.1 grammar](https://openqasm.com/versions/3.1/grammar/index.html).
Two features follow [Types and Casting](https://openqasm.com/versions/3.1/language/types.html)
where the reference grammar omits an expression form.
The parser accepts `++` in array initializers and assignments as well as aliases.
It also distinguishes the math function `pow(base, exponent)` from the gate modifier `pow(n) @`.
It leaves the math function for the target compiler to evaluate.

## Parameters and register widths

### Constant propagation and symbolic folding

tzap propagates supported `const` bindings within their scope.
For example, with `const float step = pi/4;`, two calls to `rz(step) q;` can become `s q;`.
The declaration stays in the source. tzap does not propagate a value from a mutable assignment,
predict a measurement, or select a branch.

A run-time parameter can still participate in a rewrite.

```qasm
input angle[8] theta;
qubit q;
rz(theta) q;
rz(theta) q;
barrier q;
rz(theta) q;
rz(-theta) q;
```

The first two rotations combine to give `rz(2*theta) q;`. The rotations after the barrier cancel.
The barrier stays in place. An assignment, a measurement, or a change of scope also ends a region.
Two reads of the same name on opposite sides of that boundary cannot cancel.

The frontend creates a symbol in the existing [angle package](../src/symbolic_angle/context.rs).
`PhaseFoldRand` groups phases that act on the same Boolean function.
`PhaseFoldPauli` groups rotations about matching Pauli operators.
Both passes use the angle package to add or subtract symbolic coefficients.
Neither pass samples a value for `theta`.

The writer combines integer multiples and sums of compatible `angle` values.
A sign change also works for `float`. A sum of two floats can round, so the writer
keeps the input if a rewrite would introduce that sum. It also rejects mixed widths,
implicit float-to-angle conversions, and sums that mix a symbol with a literal phase.
Casts, calls, and division of a run-time angle stay in the source.
Rotation synthesis skips unbound parameters.

### Register widths

A gate angle can be a run-time input. The example above uses `theta` this way.
A [register width must be a compile-time constant](https://openqasm.com/versions/3.1/language/types.html#compile-time-constants).
For example, `const uint[8] n = 4; qubit[n] data;` declares four qubits.
An `input uint[8] n` cannot supply that width in OpenQASM 3.1.

The target compiler can sometimes evaluate a constant expression that tzap cannot evaluate.
For example, tzap leaves the shift in `const uint[8] n = 1 << 2;` in the source.
If the program declares `qubit[n] data;`, tzap preserves operations on `data`, including `data[0]`.
It can still optimize separate runs of gates on registers of known width.

In this case, the CLI reports an unknown qubit count.
The JSON field `input.qubits` is `null`. The native gate counts cover only resolved operations.

## How tzap identifies qubits

A source operand has a spelling and a storage location. Different spellings can refer to the same qubit.

```qasm
qubit[4] data;
let tail = data[2:3];
x tail[1];
x data[-1];
```

Both gates act on `data[3]`, so they can cancel.
The frontend resolves negative indices relative to the selected register or view.
It also resolves constant sets, ranges, and concatenated aliases.
A register broadcast expands into individual operations. A scalar can be shared across the lanes of a broadcast.

Within a loop, repeated uses of `data[i]` can refer to one local wire.
If the next gate uses `data[0]`, the two wires might coincide.
The frontend ends the region unless it can establish the required identity or separation.

A hardware label such as `$900000` uses one local wire.
The qubit count includes each distinct hardware label, even in a call that stays in the source.
Inside a subroutine, a qubit parameter can refer to a hardware qubit that the body also names directly.
For example, `f($0)` makes `q` and `$0` identical in `def f(qubit q) { h q; z $0; h q; }`.
The frontend separates the operations so the two H gates cannot cancel across the Z gate.

## Includes, gates, and subroutines

OpenQASM uses `include` to bring declarations into a program.
The frontend recognizes [`stdgates.inc`](https://openqasm.com/versions/3.1/language/standard_library.html) directly.
It shares the native gate table with the 2.0 parser.
The 3.1 writer can emit `sx`, `swap`, `cswap`, `crx`, and `cry` directly.
It can write a native CCZ as `ctrl(2) @ z`.

The CLI reads other files at the position of the `include` statement.
It first searches the directory of the file that contains the statement.
For standard input it starts in the current directory.
For nested includes it then checks the main input directory and the directories
specified by `-I` or `--include-path`, in order. The output contains the imported source.
A later run can use the output without those files.

```sh
tzap main.qasm -I ./gates -I ./vendor -O3 -o out.qasm
```

In Python, supply `include_paths` to enable file access for a string.
The Rust parser also requires an explicit step for file access.

```python
result = tzap.optimize_qasm(source, include_paths=["./gates"], inline_custom_gates=True)
```

```rust,ignore
let text = tzap::qasm3::resolve_includes(source, &["./gates".into()])?;
let program = tzap::qasm3::parse_with_options(&text, true)?;
for warning in program.warnings() {
    eprintln!("{warning}");
}
```

Use file access only with trusted programs. Search paths allow absolute names and `..`.
A missing file, an include cycle, or an expansion beyond the size or depth limit stops
the run before optimization. The CLI leaves the output file untouched.
Python raises `tzap.QasmError`. An imported calibration can affect later gate calls.
tzap must resolve the imports before it can decide which operations are safe to rewrite.

A program that uses only the built-in `U` and `gphase` operations needs no added include.

| Operation | Treatment |
| --- | --- |
| Native gate | Keep its native representation for the passes. Apply requested decompositions only in eligible regions. |
| `U`, `u2`, `u3` | Use an equivalent sequence of axis rotations when the overall phase cannot be observed. |
| `ctrl`, `negctrl`, `inv`, `pow` | Resolve supported controls, inverses, and bounded integer powers. Keep unsupported combinations intact, including `negctrl(n)` for `n > 1`. |
| `cu` | Keep the general call. For constant arguments with a zero first angle, use phase on the control and controlled phase on the pair. |
| User-defined `gate` | Use a validated custom operation, expand the call on request, or preserve it as a boundary. Apply the same rules to local and imported gates. |
| `def` subroutine | Optimize eligible regions in the body. Keep the call and its arguments in place. |
| `extern` | Keep the declaration and calls. The optimizer never executes external code. |

A control can make a global phase observable.
For example, a full turn about Z adds a phase of −1 to the target state.
With a control, that sign applies to only one control state.
The frontend keeps the controlled rotation distinct and avoids phase-losing expansions under a control.

This also affects `cu(theta, phi, lambda, gamma)`.
The [3.1 definition](https://openqasm.com/versions/3.1/language/standard_library.html#gate-cu)
uses a phase of `gamma` with controlled `U`.
The [reference include file](https://github.com/openqasm/openqasm/blob/main/examples/stdgates.inc)
uses `gamma - theta/2` instead. With a zero first parameter, both give the same result.
For other values, tzap preserves the call so the target compiler applies its convention.

### What the passes see

[`Circuit`](../src/circuit.rs) is a struct. Its gate list contains values of the `Gate` enum.
`GateKind` identifies the operation without its operands.
The [name table](../src/qasm/definitions.rs) maps input spellings to operations.
For example, `cx` and `CX` both produce `Gate::cnot`. A resolved `cry` produces one
`Gate::cry` with its angle and both qubits. A pass can keep that gate intact.

The [OpenQASM 3 frontend](../src/qasm3/lower.rs) checks local definitions and calibrations
before it uses the name table. Consider this fragment from a circuit with a user-defined
relative-phase Toffoli gate named `rccx`.

```qasm
cx q[0], q[1];
rccx q[0], q[1], q[2];
cx q[0], q[1];
cx q[1], q[2];
cx q[1], q[2];
```

If the definition of `rccx` uses the usual H, T, Tdg and CX sequence, all five
operations enter one circuit. The second operation is `Gate::Custom`. It contains
a reference to the validated definition and an ordered list of qubits. Its matrix is the
product of the matrices of the operations in the body. Exchanging its two controls
can change the phase. Replacing it with an ordinary CCX can also change the phase.

A pass without a rule for this gate preserves it and the dependencies on its qubits.
O3 can remove the final pair of CX gates. SuperOpt can also remove two consecutive
calls to the same `rccx` on the same ordered qubits. It checks the complete unitary
of a candidate window up to one overall phase.

### When SuperOpt can use a custom gate

A definition must have no parameters and use one to three qubits.
The frontend must be able to expand the entire body into at most 256 supported
fixed operations. The exact cyclotomic matrix calculation must succeed.
For example, `p(pi/4)` can become T in a definition. A general rotation remains outside
this check. tzap does not attempt to prove that every possible expression has a
matrix in the ring.

In the default `auto` mode, SuperOpt builds a small table for the custom definitions
used in the current circuit. It tries ordered placements of single calls and pairs
that contain a custom call. For example, if `duo a,b` means `h a; cx a,b;`,
SuperOpt can replace that two-gate sequence with one call to `duo`.
It checks the exact matrix after a lookup. The table uses at most 16 definitions
and 4096 candidates per width. These limits restrict the search for replacements.
They do not change the input matrix. Explicit synthesis bases and `base` exclude
custom replacements. The shared native cache on disk contains no local definitions.

### When to inline

Use `--inline-custom-gates` to expose the operations inside a gate to all passes.
The frontend binds actual parameters and qubits, then expands nested calls
before optimization. It uses the constants in scope at each definition.
This option also works for supported parameterized gates and gates with more
than three qubits. A gate formal uses continuous arithmetic. For example,
passing an integer to a gate does not make division of its formal parameter
an integer division. A gate parameter can wrap by a full turn. If that
wrap could change the result of a division or a controlled rotation,
tzap keeps the original call. It applies this check to nested calls too.

The original definition remains available to other calls. A modifier on a custom
call, an unsupported expression, a barrier in the body, or an unresolved child
can prevent expansion. The frontend then keeps the entire call. It never emits
a partial expansion. A call that stays outside the circuit ends the region.

### When a file redefines an internal gate

The internal operation takes precedence. tzap warns with the name and line number,
and removes or replaces the conflicting definition in the output.
This rule can change a program that deliberately assigns a different meaning
to a built-in name. Rename such a gate and its calls to preserve the local meaning.
For example, a conflicting `cu1` becomes a definition that calls `cp`.
A recognized equivalent CCZ definition can stay in the file.
If the parameter or operand count conflicts with the internal signature,
tzap reports an error. Calibrated names stay outside the optimizer.

The report counts each exact custom call once. With inlining, it counts the expanded
operations instead. It excludes definitions and calls left outside the circuits.
These static counts describe the work exposed to the passes.

## Timing, calibrations, and output

The frontend preserves delays, timed calls, boxes, annotations, pragmas, and calibration bodies.
It excludes calibrated gate names from rewrites.
If the program uses `durationof` or a timed box, the optimizer also preserves subroutine bodies.
A caller can observe the duration of another routine through a nested call.
For example, a decomposition in a subroutine could make a call exceed the duration of `box[1dt]`.

The writer checks new gate names against local declarations and calibrations.
It also checks that it can express new parameters safely.
If a check fails, the writer restores the entire original region and its counts.

The JSON field `openqasm3.regions` gives the number of circuits sent to the optimizer.
The field `openqasm3.metrics` identifies the counts as `static_native`.
Depth is the sum of local depths. It does not predict elapsed time.
A synthesis error bound applies to one execution of a gate. A loop may execute that gate many times.

The target compiler remains responsible for general type checks and scheduling.
PBC conversion and visualization require an eligible flat OpenQASM 2 circuit.

## Where to inspect the implementation

| File | Responsibility |
| --- | --- |
| [src/main.rs](../src/main.rs) and [src/python.rs](../src/python.rs) | Select the frontend and return the output and report. |
| [src/qasm3/syntax.rs](../src/qasm3/syntax.rs) | Parse statements, expressions, scopes, and source positions. |
| [src/qasm3/imports.rs](../src/qasm3/imports.rs) | Find and expand imported files. |
| [src/qasm3/custom.rs](../src/qasm3/custom.rs) | Bind gate parameters and validate custom operations. |
| [src/super_opt/custom.rs](../src/super_opt/custom.rs) | Build and check candidate replacements for local gates. |
| [src/qasm3/value.rs](../src/qasm3/value.rs) | Evaluate supported constants with type and width checks. |
| [src/qasm3/wires.rs](../src/qasm3/wires.rs) | Resolve storage locations, aliases, and indices. |
| [src/qasm3/lower.rs](../src/qasm3/lower.rs) | Form circuits and apply the rules for native gates. |
| [src/qasm3.rs](../src/qasm3.rs) | Run the existing optimizer, write changes, and sum the metrics. |

## How to check O3

The [CLI tests](../tests/qasm3_o3.rs) run the `tzap -O3` binary.
Each valid case requires a change. For example, the test for a barrier puts two Z gates
and one X gate on each side. O3 must remove both pairs of Z gates and leave one X gate
on each side, even when the barrier names a different qubit.

| Feature | What the integration tests check |
| --- | --- |
| Version, includes, declarations, scopes, names and comments | The [grammar tests](../tests/qasm3_grammar.rs) reparse the output. The [version tests](../tests/qasm_versions.rs) check dispatch and OpenQASM 2 compatibility. The CLI must reject an unresolved include before writing output. |
| Types, literals, casts, operators, math functions, arrays, bit slices, inputs and outputs | The grammar and CLI tests check source order and spelling. The [operator tests](../tests/python/test_qasm3_semantics.py) also check signed division, remainders, angle constants and run-time parameters against independent calculations. |
| Registers, aliases, sets, ranges, broadcasts and physical qubits | The operator tests compare register operations with explicit single-wire operands. The CLI tests check changing indices, unknown widths and hardware labels. |
| Gates, modifiers and subroutines | The operator tests cover all 32 [standard gate names](https://openqasm.com/versions/3.1/language/standard_library.html), `U`, `gphase`, controls and custom gates. The CLI tests check calls, external functions, subroutine bodies and early returns. |
| Decisions, loops, measurements, reset and exits | The [feedback tests](../tests/python/test_qasm3_feedback.py) follow both measurement results through `if`, `switch`, `for`, `while`, `break`, `continue` and `end`. The CLI tests also check single-statement bodies that expand or disappear. |
| Barriers, delays, boxes, durations, stretch, calibration, pragmas and annotations | The CLI tests check exact boundaries and preservation of protected source. They do not simulate controller code or hardware timing. |

The feedback tests use the OpenQASM reference parser and Qiskit.
For each recorded outcome history, they compare the probability and final quantum state
for every input state of the two-qubit examples. They sum over unobserved reset and
discarded measurement results. They also check the final classical values and how the program exits.
These checks cover bounded examples. They do not prove equivalence for arbitrary programs.

To run the focused checks, use these commands from the repository root.

```sh
cargo test --lib qasm3::
cargo test --test openqasm3 --test qasm3_grammar --test qasm3_blocks --test qasm_versions --test qasm3_o3
uv run --extra test python -m pytest tests/python/test_python_cli.py tests/python/test_openqasm3.py tests/python/test_qasm3_*.py
```

### Run the paired OpenQASM 3.0 benchmarks

To run the upstream grammar fixtures and examples, check out the
[OpenQASM repository](https://github.com/openqasm/openqasm) at tags
`spec/v3.0.0` and `spec/v3.1.0` in separate directories. Set the paths below.

```sh
TZAP_OPENQASM_30=/path/to/3.0 TZAP_OPENQASM_31=/path/to/3.1 \
  cargo test --lib qasm3::tests::upstream -- --ignored --nocapture
```

The tests check syntax separately from binding. They optimize each valid
example at O3 and parse the result again. For the examples with binding
errors they check the diagnostic.

The [custom gate tests](../tests/qasm3_custom.rs) exercise the CLI flags, include order,
diagnostics, and both phase passes. The [matrix checks](../tests/python/test_qasm3_custom.py)
compare all six operand orders of a relative-phase Toffoli. They also bind run-time
parameters after optimization and compare the resulting operators.

The [benchmark tests](../tests/python/test_qasm3_benchmarks.py) include small examples of
the `mbu` and `reqomp` circuits. To include the full collection, set the path to the
directory that contains the circuit families.

```sh
TZAP_QASM3_BENCHMARKS="$HOME/Downloads/benchmark-circuits" \
  uv run --extra test python -m pytest -q tests/python/test_qasm3_benchmarks.py
```

The tests read each `*/*.qasm3` file, run O3, parse the output independently and run O3 again.
They check that the second run leaves the output unchanged.
They compare the classical statements and control boundaries in order.
For the changed gate sequences, they use Boolean decision diagrams for bits and RCCX phases,
exact rational coefficients for Y rotations, and small matrices for Hadamard blocks.
This comparison assumes the collection's one-instruction-per-line format and gate set.
A second test expands each benchmark `rccx` call independently into nine gates.
It compares O3 on that source with O3 using `--inline-custom-gates`.
The comparison accepts equivalent spacing and spellings of pi fractions.
