import os
import subprocess
import sys
from types import SimpleNamespace

import pytest
from qiskit import qasm2
from tzap import _cli

QASM = """\
OPENQASM 2.0;
include "qelib1.inc";
qreg q[1];
h q[0];
h q[0];
"""


def run_module(*args):
    return subprocess.run(
        [sys.executable, "-m", "tzap", *map(str, args)],
        check=False,
        capture_output=True,
        text=True,
    )


def fake_result(qasm=QASM):
    metrics = SimpleNamespace(gates=0, t=0)
    report = SimpleNamespace(baseline=metrics, output=metrics)
    return SimpleNamespace(qasm=qasm, report=report)


def test_module_version():
    completed = run_module("--version")

    assert completed.returncode == 0
    assert completed.stdout.startswith("tzap ")
    assert completed.stderr == ""


def test_module_help():
    completed = run_module("--help")

    assert completed.returncode == 0
    assert "fast Clifford+T/Rz circuit optimizer" in completed.stdout
    assert "--decompose-rz" in completed.stdout
    assert "--decompose-ccx" in completed.stdout
    assert "--superopt-gates" in completed.stdout


def test_module_optimizes_openqasm31_at_o3(tmp_path):
    source = tmp_path / "feedback.qasm"
    output = tmp_path / "output.qasm"
    program = """OPENQASM 3.1;
include "stdgates.inc";
input angle θ;
qubit q;
bit b = measure q;
if (b) { h q; h q; rz(θ) q; }
else { x q; barrier q; x q; }
"""
    source.write_text(program, encoding="utf-8")
    completed = run_module(source, "-O3", "-o", output)
    assert completed.returncode == 0, completed.stderr
    assert completed.stderr.count("Note: OpenQASM 3 support is experimental") == 1
    assert output.read_text(encoding="utf-8") == program.replace("h q; h q; ", "")

    source.write_text(program + 'include "missing.inc";', encoding="utf-8")
    rejected = run_module(source, "-O3", "-o", output)
    assert rejected.returncode != 0
    assert "missing.inc" in rejected.stderr
    assert output.read_text(encoding="utf-8") == program.replace("h q; h q; ", "")


def test_module_optimizes_to_output_flag(tmp_path):
    source = tmp_path / "input.qasm"
    output = tmp_path / "output.qasm"
    source.write_text(QASM, encoding="utf-8")

    completed = run_module(source, "-O1", "-o", output)

    assert completed.returncode == 0
    assert "experimental" not in completed.stderr
    assert "2 -> 0 gates" in completed.stderr
    assert "wrote" in completed.stderr
    assert output.exists()
    assert len(qasm2.load(output).data) == 0


def test_module_supports_positional_output(tmp_path):
    source = tmp_path / "input.qasm"
    output = tmp_path / "output.qasm"
    source.write_text(QASM, encoding="utf-8")

    completed = run_module(source, output, "-O1")

    assert completed.returncode == 0
    assert output.exists()


@pytest.mark.parametrize("output", [["-o", "-"], ["-"]])
def test_module_uses_standard_streams_for_dash(tmp_path, output):
    literal = tmp_path / "-"
    literal.write_text("sentinel")
    completed = subprocess.run(
        [sys.executable, "-m", "tzap", "-", "-O1", *output],
        cwd=tmp_path,
        check=False,
        input=QASM,
        text=True,
        capture_output=True,
    )
    assert completed.returncode == 0, completed.stderr
    assert len(qasm2.loads(completed.stdout).data) == 0
    assert "2 -> 0 gates" in completed.stderr
    assert literal.read_text() == "sentinel"


def test_module_rejects_capped_fixpoint_but_supports_o1(tmp_path):
    source = tmp_path / "input.qasm"
    source.write_text(QASM)
    completed = run_module(source, "-O2", "--fixpoint")
    assert completed.returncode == 2
    assert "--fixpoint" in completed.stderr and "-O2" in completed.stderr
    assert run_module(source, "-O1", "--fixpoint").returncode == 0


def test_module_rejects_incomplete_pass_list_before_writing(tmp_path):
    source = tmp_path / "input.qasm"
    source.write_text(QASM)
    output = tmp_path / "PhazeFoldRand"
    output.write_text("sentinel")
    completed = run_module("--passes", "CancelGates,", source, output)
    assert completed.returncode == 2
    assert "--passes" in completed.stderr
    assert output.read_text() == "sentinel"


def test_module_custom_pass_pipeline(tmp_path):
    source = tmp_path / "input.qasm"
    output = tmp_path / "output.qasm"
    source.write_text(QASM, encoding="utf-8")

    completed = run_module(
        source,
        "-o",
        output,
        "--passes",
        "CancelGates,PhaseFoldRand",
    )

    assert completed.returncode == 0
    assert len(qasm2.load(output).data) == 0


def test_module_missing_input_is_an_argparse_error():
    completed = run_module()

    assert completed.returncode == 2
    assert "required" in completed.stderr


def test_module_missing_file_is_reported_without_traceback(tmp_path):
    completed = run_module(tmp_path / "missing.qasm", "-O1")

    assert completed.returncode == 1
    assert "Error:" in completed.stderr
    assert "Traceback" not in completed.stderr


def test_module_bad_qasm_is_reported_without_traceback(tmp_path):
    source = tmp_path / "bad.qasm"
    source.write_text(
        "OPENQASM 2.0; qreg q[1]; unknown q[0];",
        encoding="utf-8",
    )

    completed = run_module(source, "-O1")

    assert completed.returncode == 1
    assert "unsupported" in completed.stderr
    assert "Traceback" not in completed.stderr


def test_module_rejects_invalid_epsilon_cleanly(tmp_path):
    source = tmp_path / "input.qasm"
    source.write_text(QASM, encoding="utf-8")

    completed = run_module(source, "-O1", "--epsilon", "0")

    assert completed.returncode == 1
    assert "positive, finite" in completed.stderr


def test_module_reports_output_write_failures_without_traceback(tmp_path):
    source = tmp_path / "input.qasm"
    source.write_text(QASM, encoding="utf-8")

    completed = run_module(source, "-O1", "-o", tmp_path)

    assert completed.returncode == 1
    assert "Error:" in completed.stderr
    assert "Traceback" not in completed.stderr


@pytest.mark.parametrize("rotation_flag", ["--decompose-rotations", "--decompose-rz"])
def test_main_forwards_every_optimizer_flag(monkeypatch, tmp_path, rotation_flag):
    source = tmp_path / "input.qasm"
    source.write_text(QASM, encoding="utf-8")
    captured = {}

    def optimize_qasm(qasm, **options):
        captured["qasm"] = qasm
        captured["options"] = options
        return fake_result()

    monkeypatch.setattr(_cli, "optimize_qasm", optimize_qasm)

    exit_code = _cli.main(
        [
            str(source),
            "-Osuper",
            "--fixpoint",
            rotation_flag,
            "--inline-custom-gates",
            "-I",
            "gates",
            "--decompose-cz",
            "--decompose-ccx",
            "--superopt-gates",
            "base",
            "--epsilon",
            "0.001",
            "--parallel",
        ]
    )

    assert exit_code == 0
    assert captured == {
        "qasm": QASM,
        "options": {
            "protected_output": None,
            "level": "Osuper",
            "passes": None,
            "fixpoint": True,
            "decompose_rotations": True,
            "inline_custom_gates": True,
            "include_paths": [str(tmp_path), "gates"],
            "decompose_cz": True,
            "decompose_ccx": True,
            "to_clifford_t": False,
            "keep_ccx": False,
            "superopt_gates": "base",
            "rz_epsilon": 0.001,
            "parallel": True,
        },
    }


@pytest.mark.parametrize(
    ("flag", "expected_level"),
    [("-O1", "O1"), ("-O2", "O2"), ("-O3", "O3"), ("-Osuper", "Osuper")],
)
def test_main_forwards_every_optimization_level(
    monkeypatch, tmp_path, flag, expected_level
):
    source = tmp_path / "input.qasm"
    source.write_text(QASM, encoding="utf-8")
    captured = {}

    def optimize_qasm(_qasm, **options):
        captured.update(options)
        return fake_result()

    monkeypatch.setattr(_cli, "optimize_qasm", optimize_qasm)

    assert _cli.main([str(source), flag]) == 0
    assert captured["level"] == expected_level


def test_main_normalizes_comma_separated_passes(monkeypatch, tmp_path):
    source = tmp_path / "input.qasm"
    source.write_text(QASM, encoding="utf-8")
    captured = {}

    def optimize_qasm(_qasm, **options):
        captured.update(options)
        return fake_result()

    monkeypatch.setattr(_cli, "optimize_qasm", optimize_qasm)

    assert (
        _cli.main(
            [
                str(source),
                "--passes",
                " CancelGates, PhaseFoldRand ",
            ]
        )
        == 0
    )
    assert captured["passes"] == ["CancelGates", "PhaseFoldRand"]


@pytest.mark.parametrize(
    ("flags", "expected"),
    [
        (["--keep-ccx"], "requires"),
        (["--to-clifford-t", "--decompose-ccx", "--keep-ccx"], "conflicts"),
        (["--passes", "ToCliffordT,DecomposeToffoli", "--keep-ccx"], "conflicts"),
        (["--passes", "ToCliffordT", "--passes", "CancelGates"], "more than once"),
        (["--passes", "ToCliffordT", "-O3"], "--passes"),
        (["--to-clifford-t", "--epsilon", "nan"], "positive, finite"),
        (["--to-clifford-t", "--passes", "Unknown"], "unknown pass"),
        (["--to-clifford-t", "--superopt-gates", "rz"], "SuperOpt"),
        (["--to-clifford-t"], "symbolic"),
    ],
)
def test_clifford_t_errors_preserve_existing_output(tmp_path, flags, expected):
    src = tmp_path / "input.qasm"
    dst = tmp_path / "output.qasm"
    src.write_text(
        'OPENQASM 3.1; include "stdgates.inc"; input angle a; qubit q; rz(a) q;'
    )
    dst.write_text("sentinel")
    result = run_module(src, "-o", dst, *flags)
    assert result.returncode != 0
    assert expected in result.stderr
    assert "Traceback" not in result.stderr and result.stdout == ""
    assert dst.read_text() == "sentinel"


@pytest.mark.parametrize(
    "flags",
    [
        ["--to-clifford-t", "--decompose-cz", "--decompose-rz", "--parallel"],
        ["--passes", "CancelGates,ToCliffordT,SuperOpt", "--fixpoint"],
        ["--to-clifford-t", "--passes", "CancelGates"],
    ],
)
def test_clifford_t_with_custom_includes_and_keep_ccx(tmp_path, flags):
    src = tmp_path / "input.qasm"
    dst = tmp_path / "output.qasm"
    gates = tmp_path / "library"
    gates.mkdir()
    (gates / "custom.inc").write_text("gate foo a,b,c { cswap a,b,c; }")
    src.write_text(
        'OPENQASM 3.1; include "stdgates.inc"; include "custom.inc"; qubit[3] q; foo q[0],q[1],q[2];'
    )
    result = run_module(
        src,
        "-o",
        dst,
        "-I",
        gates,
        "--inline-custom-gates",
        "--keep-ccx",
        "--superopt-gates=base",
        *flags,
    )
    assert result.returncode == 0, result.stderr
    output = dst.read_text()
    assert "ccx " in output and "cswap" not in output and "foo" not in output


@pytest.mark.parametrize(
    "fragment", [",PhazeFoldRand", "PhaseFoldRand", "PhazeFoldRand"]
)
@pytest.mark.parametrize(
    "option", [["--passes", "CancelGates"], ["--passes=CancelGates"]]
)
def test_pass_fragment_cannot_become_output(tmp_path, fragment, option):
    source = tmp_path / "input.qasm"
    source.write_text(QASM)
    destination = tmp_path / fragment
    destination.write_text("sentinel")
    result = subprocess.run(
        [sys.executable, "-m", "tzap", source, *option, fragment],
        cwd=tmp_path,
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2
    assert "--passes" in result.stderr
    assert destination.read_text() == "sentinel"


@pytest.mark.parametrize("extra", [",Typo", "PhaseFoldRand"])
def test_pass_list_preceding_source_cannot_shift_input_to_output(tmp_path, extra):
    source = tmp_path / "input.qasm"
    source.write_text(QASM)
    (tmp_path / extra).write_text(QASM)
    result = subprocess.run(
        [sys.executable, "-m", "tzap", "--passes", "CancelGates", extra, source],
        cwd=tmp_path,
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2
    assert "--passes" in result.stderr
    assert source.read_text() == QASM


def test_pass_list_allows_trailing_stdout(tmp_path):
    source = tmp_path / "input.qasm"
    source.write_text(QASM)
    result = run_module(source, "--passes", "CancelGates", "-")
    assert result.returncode == 0, result.stderr
    assert len(qasm2.loads(result.stdout).data) == 0


@pytest.mark.skipif(os.name != "posix", reason="POSIX pipe semantics")
@pytest.mark.parametrize("args", [["-", "-O1", "-o", "-"], ["--help"], ["--version"]])
def test_closed_stdout_pipe_exits_cleanly(args):
    reader, writer = os.pipe()
    os.close(reader)
    with os.fdopen(writer, "wb") as pipe:
        result = subprocess.run(
            [sys.executable, "-m", "tzap", *args],
            input=QASM,
            text=True,
            stdout=pipe,
            check=False,
            stderr=subprocess.PIPE,
        )
    assert result.returncode == 0
    assert result.stderr == ""


def test_output_paths_must_be_nonempty_and_unique(tmp_path):
    source = tmp_path / "in.qasm"
    source.write_text(QASM)
    other = tmp_path / "other.qasm"
    for options in [["--output="], ["-o", other, "-o", source], [other, "-o", source]]:
        assert run_module(source, *options).returncode == 2
        assert source.read_text() == QASM
        assert not other.exists()


@pytest.mark.skipif(os.name != "posix", reason="POSIX file-size limit")
def test_failed_in_place_conversion_leaves_source_intact(tmp_path):
    source = tmp_path / "in.qasm"
    initial = 'OPENQASM 2.0; include "qelib1.inc"; qreg q[3]; ccx q[0],q[1],q[2];'
    source.write_text(initial)
    # Set the cap in a fresh interpreter, keeping the pytest process unaffected.
    result = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import resource,signal,sys\n"
                "from tzap._cli import main\n"
                "signal.signal(signal.SIGXFSZ, signal.SIG_IGN)\n"
                "resource.setrlimit(resource.RLIMIT_FSIZE, (90,90))\n"
                "sys.exit(main())"
            ),
            source,
            "-O1",
            "--to-clifford-t",
            "-o",
            source,
        ],
        capture_output=True,
        check=False,
    )
    assert result.returncode == 1
    assert b"Error:" in result.stderr
    assert source.read_text() == initial
    assert list(tmp_path.iterdir()) == [source]


def test_broken_named_output_is_a_write_error(tmp_path, monkeypatch, capsys):
    def disconnected(path, text):
        raise BrokenPipeError("output pipe disconnected")

    source = tmp_path / "in.qasm"
    source.write_text(QASM)
    monkeypatch.setattr(_cli, "_write_output", disconnected)
    assert _cli.main([str(source), "-O1", "-o", "pipe"]) == 1
    assert "output pipe disconnected" in capsys.readouterr().err


def test_wheel_protects_included_library_and_split_basis_args(tmp_path):
    src = tmp_path / "in.qasm"
    text = 'OPENQASM 3.0; include "stdgates.inc"; include "g.inc"; qubit q; foo q;'
    src.write_text(text)
    library = tmp_path / "g.inc"
    library.write_text("gate foo a { x a; }")
    result = run_module(src, "-O1", "-o", library)
    assert result.returncode == 1
    assert "included file" in result.stderr
    assert library.read_text() == "gate foo a { x a; }"
    for fragment in [",z", "z"]:
        (tmp_path / fragment).write_text(QASM)
        for args in [
            [src, "--superopt-gates", "x", fragment],
            ["--superopt-gates", "x", fragment, src],
        ]:
            result = subprocess.run(
                [sys.executable, "-m", "tzap", *args],
                cwd=tmp_path,
                capture_output=True,
                check=False,
            )
            assert result.returncode == 2
            assert src.read_text() == text
            assert (tmp_path / fragment).read_text() == QASM


def test_module_preserves_carriage_returns_for_validation(tmp_path):
    source = tmp_path / "in.qasm"
    source.write_bytes(b"OPENQASM 2.0; qreg q[1]; x q[0]; // note\rx q[0];\n")
    result = run_module(source, "-O1")
    assert result.returncode != 0
    assert "carriage return" in result.stderr


def test_module_rejects_repeated_basis(tmp_path):
    source = tmp_path / "in.qasm"
    source.write_text(QASM)
    result = run_module(source, "--superopt-gates", "cz", "--superopt-gates", "base")
    assert result.returncode == 2
    assert "--superopt-gates" in result.stderr


@pytest.mark.parametrize("passes", [",CancelGates", "CancelGates, ,PhaseFoldRand"])
def test_module_rejects_empty_pass_names(tmp_path, passes):
    source = tmp_path / "input.qasm"
    source.write_text(QASM)
    result = run_module(source, "--passes", passes)
    assert result.returncode == 2
    assert "--passes" in result.stderr
