"""Exercise the built Lean binary, including the OpenQASM source boundary."""

import os
import random
import re
import subprocess
from pathlib import Path

import pytest

EXE = Path(__file__).resolve().parents[1] / ".lake/build/bin/tzap-lean"
Q3 = 'OPENQASM 3.1; include "stdgates.inc";\n'
Q2 = 'OPENQASM 2.0; include "qelib1.inc";\n'


def optimize(tmp_path, source, *args, error=None):
    inp, out = tmp_path / "input.qasm", tmp_path / "output.qasm"
    inp.write_text(source)
    out.write_text("untouched")
    run = subprocess.run(
        [EXE, inp, out, *(args or ["-O3"]), "--superopt-murm-entries", "384"],
        check=False,
        text=True,
        capture_output=True,
        timeout=90,
    )
    if source.startswith("OPENQASM"):
        assert run.stderr.count("Note: OpenQASM 3 support is experimental") == int(
            source.startswith("OPENQASM 3")
        ), run.stderr
    if error:
        assert run.returncode != 0 and error in run.stderr, run.stderr
        assert out.read_text() == "untouched"
    else:
        assert run.returncode == 0, run.stderr
    return out.read_text()


def compact(text):
    return re.sub(r"\s+", "", text)


def test_qasm2(tmp_path):
    prefix = (
        Q2
        + """gate both a { t a; t a; } opaque wait a;
        qreg q[2]; creg c[2]; measure q -> c;
    """
    )
    source = (
        prefix
        + """
        if(c==1) both q[0]; if(c==1) s q[0];
        if(c==2) x q[0]; if(c==3) x q[0];
        barrier q; x q[1]; wait q[0]; x q[1]; reset q;
        h q; h q;
    """
    )
    expected = (
        prefix
        + """
        if(c==1) z q[0]; if(c==2) x q[0]; if(c==3) x q[0];
        barrier q; x q[1]; wait q[0]; x q[1]; reset q;
    """
    )
    assert compact(optimize(tmp_path, source)) == compact(expected)


@pytest.mark.parametrize("version", ["3.0", "3.1"])
def test_parameters_and_feedback(tmp_path, version):
    source = (
        Q3.replace("3.1", version)
        + """
        input angle[16] theta;
        input uint[32] size;
        qubit[size] q;
        bit b;
        for int i in [0:2] {
            if (b) { rz(theta) q[i]; h q[i]; rx(-theta) q[i]; }
            else { ry(theta) q[i]; h q[i]; ry(theta) q[i]; }
            b = measure q[i];
            if (!b) continue;
        }
        while (b) { x q[0]; x q[0]; b = measure q[0]; if (b) break; }
    """
    )
    # Unknown register widths keep the source intact. A concrete width
    # enables local rewriting even with a loop-dependent index.
    assert optimize(tmp_path, source) == source
    source = source.replace("qubit[size]", "qubit[3]")
    expected = (
        source.replace("rz(theta) q[i]; h q[i]; rx(-theta) q[i];", "h q[i];")
        .replace("ry(theta) q[i]; h q[i]; ry(theta) q[i];", "h q[i];")
        .replace("x q[0]; x q[0];", "")
    )
    assert compact(optimize(tmp_path, source)) == compact(expected)


def test_boundaries(tmp_path):
    head = (
        Q3
        + """
        input bool take; extern notify(int);
        def work(qubit w) { reset w; }
        qubit q; qubit r; bit b; int n = 2;
    """
    )
    boundaries = [
        "barrier;",
        "barrier r;",
        "reset q;",
        "measure q;",
        "bit temp = measure q;",
        "let alias = q;",
        "b = !b;",
        "n += 1;",
        "notify(n);",
        "work(q);",
        "if (b) reset r; else barrier;",
        "switch (n) { case 0, 2 {} default {} }",
        "for int i in [0:1] {}",
        "while (b) { break; }",
        "delay[20ns] q;",
        "box[3dt] { h q; h q; }",
        "pragma vendor keep;\n",
        "@vendor.keep metadata\nh q;",
    ]
    source = head + "".join(
        f"if (take) {{ z q; z q; x q; {stmt} x q; z q; z q; }}\n" for stmt in boundaries
    )
    assert compact(optimize(tmp_path, source)) == compact(
        source.replace("z q; z q;", "")
    )


@pytest.mark.parametrize("header,reg", [(Q2, "qreg q[1];"), (Q3, "qubit[1] q;")])
def test_imports(tmp_path, header, reg):
    lib = tmp_path / "lib"
    lib.mkdir()
    source = header + 'include "local.inc"; ' + reg + " pair q[0]; x q[0]; x q[0];"
    optimize(tmp_path, source, error="include")
    (lib / "local.inc").write_text('include "inner.inc";\n')
    (lib / "inner.inc").write_text(
        header.split("; ", 1)[1] + "gate pair w { h w; h w; }\n"
    )
    out = optimize(tmp_path, source, "-I", lib, "--inline-custom-gates", "-O3")
    assert "pair q" not in out and "x q" not in out
    assert out.count("include ") == 1
    (lib / "inner.inc").write_text('include "local.inc";')
    optimize(tmp_path, source, "-I", lib, error="cyclic include")


@pytest.mark.parametrize("name", ["PhaseFoldPauli", "PhaseFoldRand"])
def test_symbolic_pass(tmp_path, name):
    head = Q3 + "input angle[12] a; input angle[12] b; qubit q; qubit r;"
    body = "rz(a) q; rx(b) r; rz(-a) q; ry(a) q; h q; ry(a) q;"
    assert compact(optimize(tmp_path, head + body, "--passes", name)) == compact(
        head + "rx(b) r; h q;"
    )


def test_custom_and_controlled(tmp_path):
    source = (
        Q3
        + """
        gate relative a,b,c {
            h c; t c; cx b,c; tdg c; cx a,c; t c; cx b,c; tdg c; h c;
        }
        qubit[3] q;
        h q[2]; h q[2]; relative q[0],q[1],q[2]; ctrl @ p(pi/3) q[0],q[1];
    """
    )
    out = optimize(tmp_path, source)
    assert "relative q" in out and "h q[2]" not in out
    flat = optimize(tmp_path, source, "-O3", "--inline-custom-gates")
    assert "relative q" not in flat
    equivalent(source, out)
    equivalent(source, flat)


def equivalent(left, right):
    pytest.importorskip("qiskit_qasm3_import")
    from qiskit.qasm3 import loads
    from qiskit.quantum_info import Operator

    assert Operator(loads(left)).equiv(Operator(loads(right)), atol=1e-11, rtol=1e-11)


def test_random_unitaries(tmp_path):
    rng = random.Random(104)
    head = Q3 + "qubit[3] q;\n"
    pool = [
        "rz(pi/3) q[0];",
        "p(0.1) q[0];",
        "x q[0];",
        "y q[1];",
        "sx q[2];",
        "s q[0];",
        "sdg q[1];",
        "h q[0];",
        "h q[2];",
        "t q[0];",
        "tdg q[2];",
        "rx(-pi/3) q[0];",
        "ry(0.25) q[0];",
        "ry(-0.25) q[0];",
        "swap q[0],q[2];",
        "cx q[1],q[2];",
        "cz q[0],q[1];",
        "ccx q[0],q[1],q[2];",
        "crz(2*pi) q[1],q[2];",
    ]
    for _ in range(15):
        source = head + "h q[2]; h q[2]; " + " ".join(rng.choices(pool, k=16))
        out = optimize(tmp_path, source)
        assert compact(source) != compact(out)
        equivalent(source, out)


def test_angle_values(tmp_path):
    source = (
        Q3
        + """input angle[16] theta; qubit[2] q;
        rz(theta) q[0]; h q[0]; rx(theta) q[0];
        ry(theta) q[1]; x q[1]; ry(theta) q[1];
        rz(0.1) q[1]; rz(0.2) q[1];"""
    )
    out = optimize(tmp_path, source)
    assert compact(source) != compact(out)
    for theta in ("0", "pi/8", "3*pi/4", "pi", "31*pi/16"):

        def bind(s, theta=theta):
            return s.replace("input angle[16] theta;", "").replace(
                "theta", f"({theta})"
            )

        equivalent(bind(source), bind(out))


@pytest.mark.skipif(
    not os.getenv("TZAP_QASM3_BENCHMARKS"), reason="external benchmark collection"
)
def test_benchmarks(tmp_path):
    files = list(Path(os.environ["TZAP_QASM3_BENCHMARKS"]).rglob("*.qasm3"))
    assert files
    for file in files:
        out = optimize(tmp_path, file.read_text())
        optimize(tmp_path, out, "--passes", "CancelGates")


def test_all_feedback_paths(tmp_path):
    """Compare each unitary and the remaining classical AST independently."""
    openqasm = pytest.importorskip("openqasm3")
    from openqasm3 import ast
    from openqasm3.parser import parse

    header = Q3 + "qubit[2] q;\n"
    source = (
        header
        + """
        bit b;
        int[8] n = 4;
        h q[0]; h q[0]; cx q[0],q[1];
        b = measure q[0];
        if (b && (n & 1) == 0) {
            rz(pi/3) q[1]; h q[1]; rx(-pi/3) q[1];
            n += 1;
            t q[0]; t q[0];
        } else {
            reset q[1]; x q[0]; x q[0];
        }
        for int i in [0:1] {
            ry(0.3) q[0]; h q[0]; ry(0.3) q[0];
            b = measure q[1];
            if (!b) continue;
            switch (n % 3) {
                case 0, 1 { s q[1]; s q[1]; }
                default { z q[0]; z q[0]; }
            }
        }
        while (n > 0) {
            n -= 1;
            if (n == 2) break;
            h q[1]; h q[1]; x q[0];
        }
    """
    )

    def extract(text):
        program = parse(text)
        regions = []

        def visit(stmts):
            keep = []
            gates = []
            for stmt in stmts:
                if isinstance(stmt, ast.QuantumGate):
                    gates.append(openqasm.dumps(stmt))
                    continue
                regions.append("".join(gates))
                gates.clear()
                keep.append(stmt)
                if isinstance(stmt, ast.BranchingStatement):
                    visit(stmt.if_block)
                    visit(stmt.else_block)
                elif isinstance(stmt, (ast.ForInLoop, ast.WhileLoop)):
                    visit(stmt.block)
                elif isinstance(stmt, ast.SwitchStatement):
                    for _, body in stmt.cases:
                        visit(body.statements)
                    visit(stmt.default.statements)
            regions.append("".join(gates))
            stmts[:] = keep

        visit(program.statements)
        return openqasm.dumps(program), regions

    before, left = extract(source)
    after, right = extract(optimize(tmp_path, source))
    assert before == after
    changed = [(a, b) for a, b in zip(left, right, strict=True) if a != b]
    assert len(changed) == 8
    for a, b in changed:
        equivalent(header + a, header + b)


@pytest.mark.parametrize("header,decl", [(Q2, "qreg q[2];"), (Q3, "qubit[2] q;")])
def test_invalid_gate_does_not_replace_output(tmp_path, header, decl):
    optimize(
        tmp_path, header + decl + " h q[0]; h q[0]; x q[3];", error="index 3 out of"
    )


@pytest.mark.parametrize(
    "args", [("-O3",), ("--passes", "PhaseFoldPauli"), ("--passes", "PhaseFoldRand")]
)
@pytest.mark.parametrize("header", [Q2, Q3.replace("3.1", "3.0"), Q3])
def test_readout_folds_and_guarded_overwrites(tmp_path, header, args):
    if header == Q2:
        declarations = "qreg data[2]; creg first[3]; creg second[2];"
        broadcast = "measure data -> second;"
        write = "measure data[1] -> first[2];"
        guard = "if(second==1) measure data -> second; if(second==1) x data[1];"
    else:
        declarations = "qubit[2] data; bit[3] first; bit[2] second;"
        broadcast = "second = measure data;"
        write = "first[2] = measure data[1];"
        guard = "if(second == 1) { second = measure data; } if(second == 1) x data[1];"
    prefix = header + declarations
    source = (
        prefix + f"t data[0]; {broadcast} t data[0]; "
        f"t data[1]; {write} tdg data[1]; {guard}"
    )
    out = optimize(tmp_path, source, *args)
    assert compact(out) == compact(prefix + broadcast + "s data[0];" + write + guard)


def test_aliases_discards_and_noncommuting_rotation(tmp_path):
    prefix = (
        Q3
        + """
        input angle[12] theta;
        qubit[2] data;
        bit[3] left;
        bit[3] right;
        let targets = right[2] ++ left[0];
    """
    )
    source = (
        prefix
        + """
        rz(theta) data[0]; targets = measure data; rz(-theta) data[0];
        h data[0]; right[2] = measure data[1]; h data[0];
        rx(theta) data[0]; measure data[0]; rx(-theta) data[0];
        t data[1]; bit copy = measure data[1]; tdg data[1];
        if (copy && right[2]) x data[0];
    """
    )
    expected = (
        prefix
        + """
        targets = measure data;
        right[2] = measure data[1];
        rx(theta) data[0]; measure data[0]; rx(-theta) data[0];
        bit copy = measure data[1];
        if (copy && right[2]) x data[0];
    """
    )
    assert compact(optimize(tmp_path, source)) == compact(expected)


def test_live_readout_in_loop(tmp_path):
    head = Q3 + "input angle[16] a; qubit[2] q; bit[2] c;"
    body = """
        for int i in [0:1] {
            rz(a) q[i]; c[i] = measure q[i]; rz(-a) q[i];
            if (c[i]) { x q[i]; }
            h q[i]; c[i] = measure q[i]; h q[i];
        }
    """
    out = optimize(tmp_path, head + body)
    expected = body.replace("rz(a) q[i];", "").replace("rz(-a) q[i];", "")
    assert compact(out) == compact(head + expected)


def test_o3_measured_channels(tmp_path, monkeypatch):
    """Use the same independent two-qubit interpreters as the Rust suite."""
    np = pytest.importorskip("numpy")
    monkeypatch.syspath_prepend(
        str(Path(__file__).resolve().parents[2] / "tests/python")
    )
    import test_qasm2_program as q2
    import test_qasm3_feedback as q3

    def compare(source, channels, inputs):
        out = optimize(tmp_path, source)
        for value in inputs:
            before, after = channels(source, value), channels(out, value)
            assert before.keys() == after.keys(), out
            for key in before:
                np.testing.assert_allclose(
                    before[key], after[key], atol=1e-11, rtol=0, err_msg=out
                )

    compare(q2.OVERWRITE, q2._channels, range(4))
    for body in q3.PROGRAMS.values():
        compare(q3.HEADER + "input bool take;\n" + body, q3._channels, [False, True])


def test_symbolic_fold_through_cnot_and_readout(tmp_path):
    prefix = Q3 + "input float[64] a; qubit[2] q; bit b; "
    middle = "cx q[0],q[1]; b = measure q[0];"
    feedback = "if (b) x q[1];"
    source = prefix + "rz(a) q[0]; " + middle + " rz(-a) q[0]; " + feedback
    for args in [("-O3",), ("--passes", "PhaseFoldPauli")]:
        assert compact(optimize(tmp_path, source, *args)) == compact(
            prefix + middle + feedback
        )


def test_output_protection(tmp_path):
    lib = tmp_path / "g.inc"
    lib.write_text("gate f a { x a; }")
    src = tmp_path / "src.qasm"
    original = Q2 + 'include "g.inc"; qreg q[1]; f q;'
    src.write_text(original)
    for args in [
        ["-o", "out", "src.qasm"],
        ["-o", "out", "-o", "src.qasm"],
        ["-o", "--decompose-cz"],
        ["--passes", "CancelGates,", "Typo"],
        ["--passes", "CancelGates,,"],
        ["--superopt-gates", "cz", "--superopt-gates", "base"],
        ["-o", "g.inc"],
    ]:
        result = subprocess.run(
            [EXE, src, *args], cwd=tmp_path, capture_output=True, check=False
        )
        assert result.returncode != 0, args
        assert src.read_text() == original
        assert lib.read_text() == "gate f a { x a; }"
        assert set(tmp_path.iterdir()) == {src, lib}


@pytest.mark.skipif(os.name != "posix", reason="requires a file size resource limit")
def test_failed_in_place_write_preserves_input(tmp_path):
    import resource
    import signal

    def cap_file_size():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (128, 128))

    source = Q2 + "qreg q[3]; ccx q[0],q[1],q[2];"
    assert len(optimize(tmp_path, source, "-O1", "--decompose-ccx")) > 128
    src = tmp_path / "input.qasm"
    result = subprocess.run(
        [EXE, src, "-o", src, "-O1", "--decompose-ccx"],
        capture_output=True,
        check=False,
        preexec_fn=cap_file_size,
    )
    assert result.returncode != 0
    assert src.read_text() == source


@pytest.mark.parametrize("extra", [[], ["--fixpoint"]])
def test_superopt_respects_earlier_decompositions(tmp_path, extra):
    source = Q2 + "qreg q[2]; cz q[0],q[1];"
    out = optimize(
        tmp_path,
        source,
        "--passes",
        "DecomposeCz,SuperOpt",
        "--superopt-gates",
        "cz",
        *extra,
    )
    assert "cz " not in out and "cx " in out
    assert "cz " in optimize(tmp_path, source, "-O1", "--fixpoint")
