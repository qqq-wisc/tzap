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
        "b = measure r;",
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
    (lib / "inner.inc").write_text("gate pair w { h w; h w; }\n")
    out = optimize(tmp_path, source, "-I", lib, "--inline-custom-gates", "-O3")
    assert "pair q" not in out and "x q" not in out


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
