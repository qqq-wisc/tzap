# OpenQASM 2.0 programs in tzap

Use the CLI or Python to optimize a complete program. In Rust, use
`tzap::qasm::parse_program`. The [OpenQASM 2.0 specification](https://arxiv.org/pdf/1707.03429)
defines a conditional operation on a whole classical register.

## Follow a measurement

```qasm
OPENQASM 2.0;
include "qelib1.inc";
qreg data[2];
creg result[2];
h data;
measure data -> result;
if(result==2) t data[0];
if(result==2) t data[0];
if(result==2) measure data -> result;
if(result==2) x data[1];
barrier data;
x data[1];
```

At O3 the two conditional T gates can become one conditional S gate.
Both T gates read the same register and compare it with the same value.
Neither operation writes to that register.

The next measurement can change `result`. tzap keeps the entire measurement
in one statement. Splitting it into two conditional measurements could test
a new value after the first bit changes. The following X gate must read
the new value. The barrier also stays in place.

## Where passes run

The parser assigns a local qubit number to each wire that a region uses.
It records the original register name and index for each number. Each pass
receives an ordinary `Circuit`. The same driver runs the passes for 2.0
and [3.x programs](openqasm3.md).

| Source operation | What tzap does |
| --- | --- |
| Unconditional gate | Add it to the current unconditional region. |
| `if(c==n)` on a gate | Start a region or extend one with the same guard. Repeat the guard on **each** emitted statement. Keep the integer as digits so wide registers work. |
| Measurement or reset, with or without a guard | End the region and keep the original operation. |
| Barrier | End the region on all wires, even if the barrier names only some wires. |
| Register or gate declaration | End the region. Make the declaration available to later statements. |
| Opaque call | Check parameters and operands. Preserve the call. No pass can cross it. |
| Call to a gate that contains a barrier or an opaque call | Keep the complete call, including when another gate calls it indirectly. |

The writer uses the original wire names. If it cannot express the entire
replacement in the current scope, it keeps the original region.

## Gates and parameters

The parser accepts the built-in operations `U` and `CX` and all 23 names
in the original [qelib1.inc](https://github.com/openqasm/openqasm/blob/2.0/examples/qelib1.inc).
It keeps native gates in the existing gate representation. It lowers
`U`, `u2`, and `u3` to rotations up to an overall phase. It keeps `cu3`
as a checked call because library versions can differ in the phase on
the controlled branch. A wrapper that calls `cu3` also stays intact.

For an ordinary custom gate, the parser binds the actual parameters and
wires, then expands nested calls in declaration order. It broadcasts a
register argument over its wires. Register arguments in the same call
must have equal widths. An indexed operand stays fixed in every lane.

The 2.0 frontend honors local definitions of names that the program has
not imported. For example, the original library has no `swap` gate.
A local `gate swap` can have a different body. A conflicting declaration
of an imported name is an error. Without the library the writer can use
`U` and `CX` to avoid introducing a conflicting name.

Parameters use exact scalar arithmetic. In 2.0, `1/2` means one half and
`^` means exponentiation. The parser supports `pi`, parentheses, unary
minus, arithmetic, `sin`, `cos`, `tan`, `ln`, `exp`, and `sqrt`. It reports
a known domain error such as division by zero. If it cannot prove that
an expression has a real value, it keeps the original call and ends the
region. No partially expanded gates enter the optimizer.

## Includes and output

The CLI searches the input directory, then directories supplied with
`-I`. A nested include searches its own directory first. Standard library
includes stay in the source. Other files expand at the include site.
A missing file or an include cycle stops the run before output is written.
Enable file access only for trusted input. Absolute paths and parent
directory references are allowed.

```sh
tzap input.qasm -O3 -I ./gates -o output.qasm
```

```python
import tzap

result = tzap.optimize_qasm(source, level="O3", include_paths=["./gates"])
```

Python string input has no file access by default. In Rust call
`qasm::resolve_includes` before `qasm::parse_program` to load local files.
Use a version header to remove ambiguity in files that mix legacy names
with syntax shared by 3.x.

Ordinary flat circuits keep the existing fast path and canonical register
names. `Circuit::from_qasm` has no representation for guards, barriers or
opaque calls. It rejects them. Use the program API to retain these features.
PBC conversion remains limited to eligible flat circuits.

For program output, `--json` reports `openqasm2.regions` and static native
counts. These counts include each resolved gate, measurement and reset
once per wire. They exclude opaque calls and other calls kept outside the
circuits. A guard can prevent an operation from executing at run time.

## Reproduce the checks

The [CLI tests](../tests/qasm2_program.rs) check boundaries, diagnostics
and reparsing. The [Python tests](../tests/python/test_qasm2_program.py)
compare unitary matrices and the complete quantum channel for each
classical result. They use Qiskit to read emitted OpenQASM independently.

```sh
cargo test --release --test qasm2_program --test qasm_versions
uv run --extra test python -m pytest tests/python/test_qasm2_program.py
```

For the upstream examples, check out the OpenQASM repository at tag
`2.0`. Set the path to the root of that checkout.

```sh
TZAP_OPENQASM_20=/path/to/2.0 cargo test --release --test qasm2_program upstream_20 -- --ignored
```
