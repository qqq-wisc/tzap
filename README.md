# ⚡️ tzap

[![CI](https://github.com/qqq-wisc/tzap/actions/workflows/ci.yml/badge.svg)](https://github.com/qqq-wisc/tzap/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/tzap-opt.svg)](https://crates.io/crates/tzap-opt)
[![PyPI](https://img.shields.io/pypi/v/tzap.svg)](https://pypi.org/project/tzap/)
![Rust](https://img.shields.io/badge/Rust-000000?logo=rust&logoColor=white)
![Lean 4](https://img.shields.io/badge/Lean_4-black?logo=lean&logoColor=white)
![License: Apache 2.0](https://img.shields.io/badge/license-Apache%202.0-blue)

[![arXiv](https://img.shields.io/badge/arXiv-2605.13929-b31b1b.svg)](https://arxiv.org/abs/2605.13929)
[![arXiv](https://img.shields.io/badge/arXiv-2612.11797-b31b1b.svg)](https://arxiv.org/abs/2612.11797)
[![arXiv](https://img.shields.io/badge/arXiv-2612.08014-b31b1b.svg)](https://arxiv.org/abs/2612.08014)

[**Installation**](#installation) · [**Using tzap**](#running-tzap) &nbsp;**|**&nbsp;  [Qiskit integration](https://github.com/qqq-wisc/tzap/blob/main/docs/qiskit.md) · [PennyLane integration](https://github.com/qqq-wisc/tzap/blob/main/docs/pennylane.md)

A super fast, Rust-based optimizer for quantum circuits, with
optional conversion to optimized Pauli-based computation (PBC) circuits.
- tzap is state-of-the-art in *speed*, *scalability*, and *gate-count reduction*.
- tzap **minimizes T-count** with a new linear-time phase folding algorithm, based on [this paper](https://arxiv.org/abs/2605.13929).
- tzap implements a new and fast **superoptimization** pass, based on [this paper](https://arxiv.org/abs/2612.08014).
- A **formally verified** Lean port of tzap is available in [`lean`](lean/).

tzap is **multiple orders of magnitude** faster than other optimizers&mdash;and **linearly** **scales** to **millions** of gates!
Here's a runtime comparison to two powerful optimizers on increasingly larger circuits.

<p align="center">
  <img src="https://raw.githubusercontent.com/qqq-wisc/tzap/main/assets/comparison.svg"
       alt="Runtime comparison of tzap, VOQC, and QuiZX on GF multipliers"
       style="width: 90%; height: auto;">
</p>

## Installation

You can use tzap as a command-line utility or a library.

### Install the binary

These options install the standalone native `tzap` executable.

**Homebrew** (macOS/Linux):

```bash
brew install qqq-wisc/tap/tzap
```

**Prebuilt release binary** (macOS/Linux):

```bash
curl -LsSf https://github.com/qqq-wisc/tzap/releases/latest/download/tzap-opt-installer.sh | sh
```

You can also build and install tzap from [crates.io](https://crates.io/crates/tzap-opt) (`cargo install tzap-opt`) or build from source (`cargo install --path .`).
You can also use tzap through the Rust API; see the [Rust API documentation](https://github.com/qqq-wisc/tzap/blob/main/docs/API.md).

### Integrations with Qiskit and PennyLane
You can also use tzap as a Python library and apply it as a
Qiskit optimization pass or PennyLane transform. See the
[Qiskit API guide](https://github.com/qqq-wisc/tzap/blob/main/docs/qiskit.md) or
[PennyLane API guide](https://github.com/qqq-wisc/tzap/blob/main/docs/pennylane.md) for framework-specific setup.

## Running tzap

The standard command-line workflow is described below.

**Optimize a circuit**

```bash
tzap input.qasm -o output.qasm
```

For example, using a benchmark in this repo:

```console
$ tzap benchmarks/feynman/hwb12.qasm -o optimized.qasm
⚡️ tzap v0.7.0
  Parsed benchmarks/feynman/hwb12.qasm (5.5 MB) in 0.079s
	├─ 20 qubits · 514,412 gates
	└─ Circuit gates: {h, x, t, tdg, cx}
  Optimizing input circuit
  Loaded MURM in 0.039s
	└─ Synthesis basis: {h, x, z, s, sdg, t, tdg, cx}

  Converged after 6 rounds

  ┌─ Final result · 44.6% fewer gates · 1.379s ────────────────┐
  │ Gates    ━━━━━━━━━╸──────────── ↓44.6% · 514,412 → 284,848 │
  │ 2q gates ━━━━╸───────────────── ↓22.1% · 191,803 → 149,500 │
  │ T/Tdg    ━━━━━━━━━━╸─────────── ↓49.9% · 171,465 →  85,889 │
  │ Depth    ━━━━━━╸─────────────── ↓28.4% · 274,781 → 196,865 │
  └────────────────────────────────────────────────────────────┘
  wrote optimized.qasm
```

**Optimization levels**

| Level | Description |
|---|---|
| `-O1` | phase folding (`PhaseFoldRand`, then `PhaseFoldPauli`) + basic gate cancellation. Fastest; captures most of the T-gate reduction. |
| `-O2` | Adds superoptimization to `-O1`. |
| **`-O3`** | **Default.** Repeats `-O2` until reaching a fixpoint.  |
| `-Osuper` | Like `-O3`, but with more superoptimization power (slower on first use). |

```bash
tzap benchmarks/feynman/hwb12.qasm -O1 -o optimized.qasm
```

For an explicit pipeline, pass the names as one comma-separated argument,
for example `--passes CancelGates,PhaseFoldRand`. After a pass list or an
explicit gate list such as `--superopt-gates h,cx,t`, use `-o` for the output
file. Both CLIs reject duplicate output arguments and repeated
`--superopt-gates` lists. With `--passes`, include decompositions in the list.
Use `--fixpoint` with an explicit pipeline or `-O1`. The capped `-O2` level
rejects it, and `-O3` and `-Osuper` already run to a fixpoint.

For regular files, both CLIs write a temporary file in the destination
directory and replace the destination only after the write succeeds. This
requires write access to the directory. A symlink to an existing file keeps
pointing to the replaced file. Other hard links keep the old contents.
Pipes and devices receive output directly.

**Optional decomposition**

```bash
tzap input.qasm --to-clifford-t -o output.qasm
```

`--to-clifford-t` limits unitary gates to H, X, Z, S, Sdg, T, Tdg, and CX.
Add `--keep-ccx` to allow CCX and CCZ too. tzap expands custom gates and
preserves classical control flow, measurements, resets, and barriers.
If a gate or runtime angle cannot be lowered, conversion fails.

To decompose only selected gates, use these flags.

| Flag | Gates | Decomposition |
|---|---|---|
| `--decompose-ccx` | CCX, CCZ | Clifford+T |
| `--decompose-cz` | CZ | H, CX, H |
| `--decompose-rotations` | P, Rx, Ry, Rz and their controlled forms | Clifford+T |

`--decompose-rotations` leaves runtime angles intact. Both rotation synthesis
and `--to-clifford-t` use `--epsilon` per synthesized rotation (default `1e-10`).
The selective flags leave CSWAP intact. OpenQASM 2 writes CSWAP as CX, CCX,
CX, so use `--to-clifford-t` to exclude CCX from the final output.

**PBC circuits**

Use `--to-pbc` to convert a circuit to PBC and optimize its Pauli rotations:

```bash
tzap input.qasm --to-pbc -o output.pbc
```

Choose a separate SVG path for `--visualize-pbc`. The drawing cannot
overwrite the input or share a destination with the circuit or JSON report.
See the [PBC guide](docs/pbc.md) for supported gates, options, and examples.

## Circuit support

tzap supports OpenQASM 2 and 3. OpenQASM 2 output keeps register names,
sizes, declaration order, and measurement destinations, including unused
registers. The CLI's `--json` report maps each register to its wire numbers.
See [named registers](docs/API.md#named-registers-and-construction) for the
Rust API and explicit flattened export.

Both frontends reject custom definitions of standard gates. Choose a
distinct name for a custom operation, even when omitting the library include.

## Correctness

1. **Fuzzing and equivalence verification** on small random circuits and benchmark circuits.
2. **Lean port:** the core optimizer is implemented and proven sound in Lean 4 — see [`lean/`](lean/).
3. **Symbolic arithmetic:** angles use exact symbolic arithmetic without floating-point rounding; numerical approximation is used when interfacing with gridsynth.

## Citation

If you use tzap in your research, please cite the following papers:

```bibtex
@misc{albarghouthi2026tzap,
      title={Linear-Time T-Gate Optimization via Random Abstraction}, 
      author={Aws Albarghouthi},
      year={2026},
      eprint={2605.13929},
      archivePrefix={arXiv},
      primaryClass={cs.PL},
      url={https://arxiv.org/abs/2605.13929}, 
}
```

```bibtex
@misc{albarghouthi2026superopt,
      title={Fast Quantum-Circuit Superoptimization}, 
      author={Aws Albarghouthi},
      year={2026},
      eprint={2612.08014},
      archivePrefix={arXiv},
      primaryClass={cs.PL},
      url={https://arxiv.org/abs/2612.08014}, 
}
```
