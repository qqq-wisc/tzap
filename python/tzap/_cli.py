"""Console entry point shipped in the Python wheel."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from ._core import TzapError
from ._core import _optimize_with_report as optimize_qasm
from ._native import __version__, _qasm_note, _write_output


class _PositionalOutput(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if namespace.passes and values not in (None, "-"):
            parser.error(
                "use a comma-separated --passes list and -o for the output file"
            )
        if namespace.superopt_gates not in (None, "base", "auto") and values not in (
            None,
            "-",
        ):
            parser.error("use -o for the output file after --superopt-gates")
        setattr(namespace, self.dest, values)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="tzap", description="fast Clifford+T/Rz circuit optimizer"
    )
    parser.add_argument(
        "input", help="input OpenQASM 2.0, 3.0, or 3.1 file or - for stdin"
    )
    parser.add_argument(
        "output_positional", nargs="?", action=_PositionalOutput, help=argparse.SUPPRESS
    )
    parser.add_argument(
        "-o",
        "--output",
        action="append",
        help="write optimized QASM to this file or - for stdout",
    )
    levels = parser.add_mutually_exclusive_group()
    levels.add_argument("-O1", action="store_const", const="O1", dest="level")
    levels.add_argument("-O2", action="store_const", const="O2", dest="level")
    levels.add_argument("-O3", action="store_const", const="O3", dest="level")
    levels.add_argument("-Osuper", action="store_const", const="Osuper", dest="level")
    parser.set_defaults(level="O3")
    levels.add_argument(
        "--passes", action="append", help="comma-separated explicit pass pipeline"
    )
    parser.add_argument("--fixpoint", action="store_true")
    parser.add_argument("--decompose-rotations", "--decompose-rz", action="store_true")
    parser.add_argument("--decompose-cz", action="store_true")
    parser.add_argument("--decompose-ccx", action="store_true")
    parser.add_argument("--to-clifford-t", action="store_true")
    parser.add_argument("--keep-ccx", action="store_true")
    parser.add_argument("--inline-custom-gates", action="store_true")
    parser.add_argument("-I", "--include-path", action="append", default=[])
    parser.add_argument("--superopt-gates", action="append")
    parser.add_argument("--epsilon", type=float, default=1e-10)
    parser.add_argument("--parallel", action="store_true")
    parser.add_argument(
        "-v", "--version", action="version", version="tzap " + __version__
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    try:
        try:
            return _main(argv)
        finally:
            # argparse exits directly after printing help or the version.
            sys.stdout.flush()
    except BrokenPipeError:
        with open(os.devnull, "w") as sink:
            os.dup2(sink.fileno(), sys.stdout.fileno())
        return 0


def _main(argv: list[str] | None) -> int:
    parser = _parser()
    args, extra = parser.parse_known_args(argv)
    if extra:
        # Intermixed parsing would turn a stray pass name following
        # "input --passes LIST" into a writable positional filename.
        # A trailing "-" is unambiguously stdout.
        if args.passes and extra != ["-"]:
            parser.error(
                "use a comma-separated --passes list and -o for the output file"
            )
        args = parser.parse_intermixed_args(argv)
    if args.passes and len(args.passes) > 1:
        parser.error(
            "--passes was given more than once. Combine all passes in one comma-separated list"
        )
    if args.passes and args.passes[0].rstrip().endswith(","):
        parser.error("--passes requires another pass name after the comma")
    if args.passes and any(not name.strip() for name in args.passes[0].split(",")):
        parser.error("--passes contains an empty pass name")
    if args.passes and args.input.lstrip().startswith(","):
        parser.error("keep the comma-separated --passes list in one argument")
    if args.superopt_gates and len(args.superopt_gates) > 1:
        parser.error("--superopt-gates specified twice")
    args.superopt_gates = args.superopt_gates[0] if args.superopt_gates else "auto"
    if args.superopt_gates not in ("base", "auto") and args.input.lstrip().startswith(
        ","
    ):
        parser.error("keep the comma-separated --superopt-gates list in one argument")
    if args.output and (len(args.output) > 1 or args.output_positional is not None):
        parser.error("output specified twice")
    if args.fixpoint and args.level == "O2":
        parser.error("-O2 cannot be combined with --fixpoint, use -O3 instead")
    output = args.output[0] if args.output else args.output_positional
    if output == "":
        parser.error("output path cannot be empty")
    try:
        if args.input == "-":
            raw = getattr(sys.stdin, "buffer", None)
            qasm = raw.read().decode("utf-8") if raw is not None else sys.stdin.read()
        else:
            qasm = Path(args.input).read_bytes().decode("utf-8")
        if note := _qasm_note(qasm):
            print(note, file=sys.stderr)
        passes = None
        if args.passes is not None:
            passes = [name.strip() for name in args.passes[0].split(",")]
        result = optimize_qasm(
            qasm,
            protected_output=output,
            level=args.level,
            passes=passes,
            fixpoint=args.fixpoint,
            decompose_rotations=args.decompose_rotations,
            decompose_cz=args.decompose_cz,
            decompose_ccx=args.decompose_ccx,
            to_clifford_t=args.to_clifford_t,
            keep_ccx=args.keep_ccx,
            inline_custom_gates=args.inline_custom_gates,
            include_paths=[str(Path(args.input).parent), *args.include_path],
            superopt_gates=args.superopt_gates,
            rz_epsilon=args.epsilon,
            parallel=args.parallel,
        )
        if output and output != "-":
            _write_output(output, result.qasm)
    except (OSError, TzapError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1

    if output == "-":
        sys.stdout.write(result.qasm)
        sys.stdout.flush()
    report = result.report
    print(
        f"{report.baseline.gates} -> {report.output.gates} gates; {report.baseline.t} -> {report.output.t} T/Tdg",
        file=sys.stderr,
    )
    if output and output != "-":
        print(f"wrote {output}", file=sys.stderr)
    return 0
