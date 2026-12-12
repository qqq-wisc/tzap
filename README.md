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

A super fast, Rust-based optimizer for large Clifford+T/Rz circuits, with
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

`PhaseFoldPauli` folds native P/RX/RY/RZ rotations across commuting operations.
It retains exact pi fractions and declines numeric sums that add rounding.

**Optional decomposition**

CCX, CCZ, CZ, phase gates, and ordinary/controlled rotations stay native by default. To decompose them, use:

- `--decompose-ccx` to decompose CCX, CCZ, and CSWAP
- `--decompose-cz` to decompose CZ into CX+H
- `--decompose-rotations` to decompose P, Rz/Rx/Ry, CP, and CRz/CRx/CRy via gridsynth, and CH exactly
  (`--decompose-rz` remains a compatibility alias)

T/Tdg metrics include exact T-equivalent phase and axis rotations, including
the half-angle terms of controlled rotations and CH's two T gates. Rz metrics
count remaining arbitrary-angle terms: one for P/Rz/Rx/Ry, two for CRx/CRy/CRz,
and three for CP. These resource counts do not require decomposition flags.

**PBC circuits**

Use `--to-pbc` to convert a circuit to PBC and optimize its Pauli rotations:

```bash
tzap input.qasm --to-pbc -o output.pbc
```

Clifford gates, T, CCX/CCZ, and exact π/4-multiple rotations convert directly.
Use `--decompose-rotations` for CH and other rotations, and `--decompose-ccx` for
CSWAP, before PBC conversion. Resets are unsupported by PBC.
See the [PBC guide](docs/pbc.md) for the format, options, and examples.

## Circuit support

### OpenQASM 3.1 and 3.0

The CLI and Python `tzap.optimize_qasm` accept OpenQASM 3 programs and return
the same language version. In Rust, use [`tzap::qasm3::parse`](docs/API.md#openqasm-3-programs).
For example, running `tzap in.qasm -O1 -o out.qasm` on this program cancels
the two Hadamards only in the first arm and folds the two T gates in the other.

```qasm
OPENQASM 3.1;
include "stdgates.inc";
qubit[2] q;
bit flag = measure q[0];
if (flag) {
    h q[1];
    h q[1];
} else {
    t q[1];
    t q[1];
}
```

Each pass operates on straight-line runs of resolved gates within one basic
block. Control flow, classical computation, measurement destinations, resets,
barriers, and timing constraints stay in place. Native gates such as `swap`,
`sx`, `crx`, and `cswap` stay native. Both phase passes can fold symbolic
rotations. SuperOpt can use small exact custom gates such as `rccx`.

The CLI resolves trusted includes relative to the input. Add directories with
`-I ./gates`. Use `--inline-custom-gates` to expand eligible calls before the
passes run. Python accepts `include_paths=["./gates"]` and
`inline_custom_gates=True`. A conflicting gate definition produces a warning
and the internal definition takes precedence. The
[program API](docs/API.md#openqasm-3-programs) describes the optimization
boundaries, numerical assumptions, and static metrics. The
[OpenQASM 3.1 guide](docs/openqasm3.md) traces a measurement and its branches
through the optimizer. PBC requires OpenQASM 2.

### OpenQASM 2.0

tzap supports a subset of OpenQASM 2.0:

- **Gates:** `h`, `x`, `z`, `s`, `sdg`, `t`, `tdg`, `p` (`u1`), `y`, `sx`, `rx`, `ry`, `rz`, `swap`, `cx`, `cy`, `ch`, `cp` (`cu1`), `crx`, `cry`, `crz`, `cswap`, `ccx`, `ccz`, `cz`, `U`, `CX`, `u2`, `u3`, `id`, `measure`, `reset`
- **Declarations:** `qreg`, `creg`
- **Custom gates:** custom gate definitions are supported and inlined before optimization
- **Not supported:** classical conditionals (`if`), `opaque`, barriers inside definitions, and includes besides `qelib1.inc`. Top-level barriers are ignored.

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
