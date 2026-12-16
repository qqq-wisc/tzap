# tzap-lean

`tzap-lean` optimizes quantum circuits in OpenQASM 2 and 3 programs. Lean 4 checks the deterministic rewrite proofs and a failure bound for randomized phase folding. The CLI uses the Rust frontend from this repository to parse and emit source files.

## Build and run

Install [Lean through elan](https://lean-lang.org/install/) and [Rust with Cargo](https://rustup.rs/). From the repository root, run

```sh
cd lean
lake exe cache get
lake build
lake exe tzap-lean input.qasm optimized.qasm -O3
```

Lake builds two executables in `.lake/build/bin`. Keep `tzap-lean-frontend` next to `tzap-lean` if you move the executables.

The default level is `-O3`. It repeats the pipeline while the number of gates decreases. The first run builds a synthesis table and saves it in `~/.tzap-lean/murms`. Use `-O1` to skip synthesis. To use only deterministic passes, specify them explicitly.

```sh
lake exe tzap-lean input.qasm out.qasm --passes CancelGates,PhaseFoldPauli --fixpoint
lake exe tzap-lean input.qasm out.qasm -I ./gates --inline-custom-gates
```

CCX, CCZ, CZ and Rz stay native by default. Use `--decompose-ccx` to lower CCX and CCZ or `--decompose-cz` to lower CZ. After decomposition the optimizer runs again. Lean does not implement approximate Rz synthesis, Clifford re-synthesis, parallel execution or PBC conversion.

`--superopt-gates auto` adds the optional gates present in the current stage to the base synthesis set. Use `base` for the fixed Clifford+T set or specify a list such as `h,x,z,s,sdg,t,tdg,cx,cz`.

## What happens to a program

1. [Frontend.rs](Frontend.rs) uses the same readers and source writer as the Rust CLI. The readers resolve imports, bind names and identify straight-line regions. They retain the classical statements and control flow. Resolved measurements can share a region with gates. A reset, barrier, classical computation or feedback decision separates regions. A guarded OpenQASM 2 measurement stays intact so that the guard is evaluated once. The source writer reapplies OpenQASM 2 guards to each emitted statement.
2. The frontend sends each region to Lean once. It numbers qubits and writable classical bits separately. Aliases of the same bit use the same number. An unknown width or an index that may alias another index can prevent a rewrite. For example, a loop body that uses only `q[i]` can be optimized when the register width is known. The optimizer need not unroll the loop.
3. [ProgramIO.lean](TzapLean/ProgramIO.lean) runs Lean passes. Native intervals contain H, X, Z, S, S†, T, T†, CX, CZ, CCX, CCZ, measurements and Rz with a rational multiple of π. Additional rotations about X, Y and Z can have real parameters. A standalone phase gate has the same channel as Rz. A controlled phase retains its control and relative phase.
4. Lean checks the ordered list of measured qubits and destination bits before it returns a replacement. The source writer retains each measurement statement and checks that register broadcasts stay together. If the writer cannot express it in the current scope, it keeps the original region. The Rust frontend reparses the result before writing the output. The displayed counts are static. A loop body contributes once.

Use `-o` to specify an output after `--passes` or `--superopt-gates`. For a
regular file the frontend writes a temporary file in the destination directory
and replaces the destination only after the write succeeds. It rejects paths
that would overwrite an included library. In explicit pipelines, SuperOpt
keeps earlier CZ and Toffoli decompositions in effect across fixpoint rounds.

The frontend knows `qelib1.inc` and `stdgates.inc`. It searches the input directory and each directory added with `-I` or `--include-path`. Use trusted inputs because includes can read files outside those directories. A missing include is an error. The shared frontend applies the same rules for redefinitions and warnings as the Rust CLI.

OpenQASM 2 gate definitions use the shared expander. For OpenQASM 3, use `--inline-custom-gates` to expand eligible calls before optimization. Otherwise a retained custom call acts as an opaque operation. Gates without a Lean rewrite rule also stay opaque. Passes cannot move other operations across them. The Lean synthesis table does not acquire custom gate entries.

## Phase folding

[PauliAlgebra.lean](TzapLean/PauliAlgebra.lean) represents an angle as a rational multiple of π, an exact rational in radians, a real parameter, a negation or a sum. A parameter can stand for a complete expression. Each occurrence refers to the original Rust angle. Lean proves the rule for every real valuation. The frontend uses the shared symbolic angle package to reconstruct the expression and check whether it can be emitted.

For example, for any value of `theta` the following body reduces to `h q;`.

```qasm
rz(theta) q;
h q;
rx(-theta) q;
```

[PhaseFoldPauli.lean](TzapLean/PhaseFoldPauli.lean) checks the exact identity `B P = ± Q B` for the intervening circuit B and rotation generators P and Q. H takes Z to X. The two angles in the example then add to zero. When the sign is negative, the first angle changes sign. An example is `rz(theta) q; x q; rz(theta) q;`, which reduces to X.

A Z-basis measurement has two projectors, (I + Z)/2 and (I − Z)/2. If the rotation generator commutes with Z on the measured qubit, the rotation commutes with both projectors. For example, `t q; b = measure q; tdg q;` can reduce to `b = measure q;`. An X rotation on that qubit fails the check. The exact search can cross a unitary sequence before a measurement if the sequence preserves the rotation generator. For example, a CNOT preserves Z on its control.

The search looks ahead up to eight operations and uses exact local matrices on at most three wires. It limits the combined comparison words to ten Hadamards. A failed check leaves the operations in place. This bounded search can miss folds found by the Rust tableau algorithm.

`PhaseFoldRand` uses the existing nonlinear phase-polynomial analysis on native intervals. It draws fresh 128-bit field tags from the operating system. The proof bounds the probability of a false match by the number of comparison pairs times 2⁻⁹⁶ per invocation under independent uniform sampling. On mixed regions the exact Pauli rule handles symbolic rotations. An explicit `PhaseFoldRand` run includes this step if the pass list omits `PhaseFoldPauli`.

## What Lean proves

[Program.lean](TzapLean/Program.lean) maps each classical bit store to an unnormalized density matrix. A measurement can split the state between stores. A classical write sums contributions that end at the same store. A branch sends each store to its selected arm. Each region can write only its local bits. Its parameters depend only on the other bits. `hideScratch` initializes private bits for discarded results to zero and sums over their final values. Local bindings retain the off-diagonal matrix blocks for entangled spectator wires.

Predicates, classical updates, loop bindings, parameter values and external effects are inputs to the model. The model includes register guards, switches, sequences, calls, returns, break, continue and termination. A finite loop approximation keeps branches that have exited and discards the probability still running at the cutoff. The proofs hold for every cutoff. They do not require the loop to terminate.

| Theorem | Guarantee |
|---|---|
| `Pauli.fold_correct` | Folding preserves the channel for every real parameter valuation and interpretation of opaque operations. |
| `Pauli.crosses_sound` | Moving a commuting rotation past a measurement preserves both outcomes and the conditional quantum states. |
| `Program.applyLocal_spectators` | A local channel cannot transfer probability between stores that differ on an unrelated bit. |
| `Program.replace_regions` | Equivalent regions are interchangeable under the same program control flow. |
| `Program.optimize_correct` | Repeated deterministic sweeps, including lifted native passes, preserve program semantics. |
| `Program.pipeline_error` | Given the specified seed distribution at each compilation site, the probability that any program behavior changes is at most the sum of the site bounds. Reusing compiled code in a loop adds no new draw. |
| `RegionCodec.checkedRewrite_sound` | Each accepted response decodes to the intended operations and preserves the ordered measurement pairs. |

The proof starts with the bound regions and their surrounding program. Rust parsing, classical expression evaluation, wire binding, import expansion, the Rust half of the protocol and source emission are trusted. The CLI does not build a second Lean syntax tree for the complete source. Reparsing catches syntax errors. It does not establish a theorem about source text. The executable also relies on the compiler, runtime, IO driver and randomness assumptions. The separate flat `Qasm` adapter retains its checked serializer for standalone Lean circuits.

## Tests

`lake build` checks the proofs and the regression cases in [ProgramTests.lean](TzapLean/ProgramTests.lean). Run the end-to-end tests from this directory with Python 3.10 or later and pytest. Install Qiskit and `qiskit-qasm3-import` for independent operator comparisons.

```sh
python -m pytest -q tests/test_program.py
TZAP_QASM3_BENCHMARKS=~/Downloads/benchmark-circuits python -m pytest -q tests/test_program.py
```

These tests run O3 with a reduced synthesis table to keep the suite fast. The external collection is optional.
