"""End-to-end O3 comparisons with an independent OpenQASM 2 parser."""

import random
import re
from collections import defaultdict
from functools import lru_cache

import numpy as np
import pytest

pytest.importorskip("qiskit")
from qiskit import qasm2
from qiskit.quantum_info import Operator

HEADER = 'OPENQASM 2.0; include "qelib1.inc"; qreg q[3]; creg c[2]; '
GATES = [
    "U(0.3,0,pi) q[0]",
    "CX q[0],q[2]",
    "u3(pi/3,pi/2,-1/4) q[0]",
    "u2(pi/5,pi/2) q[1]",
    "u1(1/2) q[2]",
    "cx q[1],q[0]",
    "id q",
    "x q",
    "y q[1]",
    "z q",
    "h q[2]",
    "s q",
    "sdg q[0]",
    "t q",
    "tdg q[2]",
    "rx(-pi^2) q[0]",
    "ry(2^-2) q[1]",
    "rz(2^3^2) q[2]",
    "cz q[1],q[2]",
    "cy q[0],q[2]",
    "ch q[1],q[0]",
    "ccx q[2],q[0],q[1]",
    "crz(2*pi) q[1],q[0]",
    "cu1(pi/5) q[2],q[0]",
    "cu3(pi/3,-pi/5,0.5) q[0],q[1]",
]


def _operator(source):
    return Operator(qasm2.loads(source, strict=True))


def _run(source):
    import tzap

    result = tzap.optimize_qasm(source, level="O3").qasm
    qasm2.loads(result, strict=True)
    return result


def _branch(source, value):
    def active(match):
        return match[2] if int(match[1]) == value else ""

    return re.sub(r"if\(c==(\d+)\)\s*([^;]+;)", active, source)


@pytest.mark.parametrize("gate", GATES)
def test_qelib1_and_builtins_on_taken_and_skipped_paths(gate):
    source = HEADER + f"if(c==2) x q; if(c==2) x q; if(c==2) {gate};"
    out = _run(source)
    assert out != source
    for value in (0, 2):
        before = _operator(_branch(source, value))
        assert before.equiv(_operator(_branch(out, value))), out


def test_scoped_formals_functions_and_broadcasts():
    header = (
        HEADER
        + """
    gate f(a,b) r { ry(sin(a)+cos(b)-tan(a/2)) r; rz(ln(exp(b))+sqrt(a^2)) r; }
    gate g(v) a,b { f(v/2,v+1) b; CX a,b; }
    """
    )
    rng = random.Random(205)
    choices = GATES + ["f(1/2,pi/7) q", "g(0.25) q[1],q[2]"]
    for _ in range(24):
        calls = ["x q", "x q", *rng.choices(choices, k=10)]
        source = header + " ".join(f"if(c==3) {op};" for op in calls)
        out = _run(source)
        for value in (0, 3):
            assert _operator(_branch(source, value)).equiv(
                _operator(_branch(out, value))
            ), out


PAIR = 'OPENQASM 2.0; include "qelib1.inc"; qreg q[2]; creg c[2]; '


@lru_cache(None)
def _unitary(operation):
    return _operator(PAIR + operation + ";").data


def _channels(source, initial=0):
    """Track each classical result and its full two-qubit quantum channel.

    Read a register guard once per statement, even when a broadcast writes
    that same register. Qiskit supplies matrices only for unitary statements.
    """
    states = [(initial, np.eye(4))]
    for op in source.removeprefix(PAIR).split(";"):
        op = op.strip()
        if not op or op.startswith("barrier "):
            continue
        guard = re.match(r"if\(c==(\d+)\)\s*", op)
        if guard:
            op = op[guard.end() :]
        active, skipped = [], []
        for bits, matrix in states:
            group = active if not guard or int(guard[1]) == bits else skipped
            group.append((bits, matrix))

        if op.startswith(("measure ", "reset ")):
            reset = op.startswith("reset ")
            indices = [int(i) for i in re.findall(r"\[(\d+)\]", op)]
            wires = [indices[0]] if indices else [0, 1]
            for wire in wires:
                paths = []
                for outcome in [0, 1]:
                    local = np.zeros((2, 2))
                    local[0 if reset else outcome, outcome] = 1
                    k = np.kron(local, np.eye(2)) if wire else np.kron(np.eye(2), local)
                    for bits, matrix in active:
                        if not reset:
                            target = indices[1] if indices else wire
                            bits = (bits & ~(1 << target)) | outcome << target
                        paths.append((bits, k @ matrix))
                active = paths
        else:
            active = [(bits, _unitary(op) @ matrix) for bits, matrix in active]
        states = active + skipped
    channels = defaultdict(lambda: np.zeros((16, 16), complex))
    for bits, k in states:
        channels[bits] += np.kron(k.conj(), k)
    return channels


OVERWRITE = (
    PAIR
    + """
    t q[0]; measure q[0] -> c[1]; tdg q[0];
    if(c==3) x q[1];
    t q[1]; measure q[1] -> c[1]; t q[1];
    if(c==1) h q[0];
"""
)


@pytest.mark.parametrize("initial", range(4))
def test_o3_preserves_unwritten_bit_and_both_feedback_reads(initial):
    out = _run(OVERWRITE)
    assert "tdg " not in out
    before, after = _channels(OVERWRITE, initial), _channels(out, initial)
    assert before.keys() == after.keys()
    for value in before:
        np.testing.assert_allclose(before[value], after[value], atol=1e-12, rtol=0)


@pytest.mark.parametrize("guard", range(4))
def test_classical_feedback_measurement_overwrite_and_reset(guard):
    source = (
        PAIR
        + f"""
    h q; cx q[0],q[1]; barrier q;
    measure q -> c;
    if(c=={guard}) t q; if(c=={guard}) t q;
    if(c=={guard}) h q; if(c=={guard}) measure q -> c;
    if(c==1) reset q[0]; if(c==2) cx q[1],q[0];
    if(c==3) x q; if(c==3) x q;
    measure q[1] -> c[0]; if(c==2) z q[1];
    """
    )
    out = _run(source)
    assert out != source
    assert f"if(c=={guard}) measure q -> c;" in out
    before, after = _channels(source), _channels(out)
    assert before.keys() == after.keys()
    for value in before:
        np.testing.assert_allclose(before[value], after[value], atol=1e-12, rtol=0)


def test_trusted_imports_are_opt_in_and_resolve_with_legacy_names(tmp_path):
    import tzap

    (tmp_path / "f.inc").write_text("gate f(a) b { U(0,0,a) b; }")
    src = 'include "f.inc"; qreg bit[1]; f(1/2) bit; barrier bit;'
    with pytest.raises(tzap.QasmError, match="unresolved include"):
        tzap.optimize_qasm(src)
    out = tzap.optimize_qasm(src, include_paths=[str(tmp_path)]).qasm
    assert out.startswith("\ngate f(")
    assert "1/2" in out
    assert _operator("OPENQASM 2.0;" + out).equiv(
        _operator("OPENQASM 2.0; qreg bit[1]; U(0,0,1/2) bit;")
    )


@pytest.mark.parametrize("boundary", ["", "barrier q;"])
def test_large_exact_fraction_is_finite_in_binary64_readers(boundary):
    src = HEADER + f"{boundary} rz(1+1.0e-309) q; h q; h q;"
    out = _run(src)
    assert _operator(src).equiv(_operator(out))


@pytest.mark.parametrize(
    "body",
    [
        "gate foo a { U(pi,0,pi) a; } qreg x[1]; barrier x; foo x[0];",
        "qreg data[1]; creg x[1]; U(pi,0,pi) data[0]; measure data[0] -> x[0];",
    ],
)
def test_conversion_cannot_import_a_gate_with_a_register_name(body):
    import tzap

    src = "OPENQASM 2.0; " + body
    qasm2.loads(src, strict=True)
    _run(src)
    with pytest.raises(
        tzap.OptimizationError, match=r"register 'x' conflicts with qelib1\.inc"
    ):
        tzap.optimize_qasm(src, to_clifford_t=True)


def test_keep_ccx_counts_guarded_ccz_as_written():
    import tzap

    src = (
        HEADER + "gate ccz a,b,d { h d; ccx a,b,d; h d; } if(c==1) ccz q[0],q[1],q[2];"
    )
    result = tzap.optimize_qasm(src, level="O1", to_clifford_t=True, keep_ccx=True)
    qasm2.loads(result.qasm, strict=True)
    taken = qasm2.loads(_branch(result.qasm, 1), strict=True)
    assert taken.count_ops() == {"h": 2, "ccx": 1}
    assert taken.size() == result.report.output.gates == 3
    assert taken.depth() == result.report.output.depth == 3
    assert _operator(_branch(src, 1)).equiv(Operator(taken))


def test_guarded_u_repeated_optimization_preserves_both_paths_and_counts():
    import tzap

    src = (
        "OPENQASM 2.0; gate phase0(a) r { U(0,0,a) r; } qreg q[1]; creg c[1]; "
        "if(c==0) phase0(pi/4) q[0]; if(c==0) U(0,0,pi/4) q[0];"
    )
    first = tzap.optimize_qasm(src, level="O1")
    assert first.report.input.gates == 2
    assert first.report.output.gates == first.report.output.depth == 1
    assert first.qasm.endswith("if(c==0) U(0,0,pi/2) q[0];")
    second = tzap.optimize_qasm(first.qasm, level="O1")
    assert second.qasm == first.qasm
    assert second.report.input.gates == second.report.output.gates == 1
    for value in (0, 1):
        assert _operator(_branch(src, value)).equiv(
            _operator(_branch(second.qasm, value))
        )
