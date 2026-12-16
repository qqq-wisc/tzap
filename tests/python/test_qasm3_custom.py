"""Independent unitary checks on custom gates and classical parameters."""

import itertools
import math
import re

import pytest
import tzap

pytest.importorskip("qiskit_qasm3_import")
from openqasm3.parser import parse
from qiskit.qasm3 import loads
from qiskit.quantum_info import Operator

HEADER = 'OPENQASM 3.1; include "stdgates.inc";\n'
RCCX = """gate relative a,b,c {
    h c; t c; cx b,c; tdg c; cx a,c; t c; cx b,c; tdg c; h c;
}
"""


def _equivalent(before, after):
    parse(after)
    assert Operator(loads(before)).equiv(Operator(loads(after)), atol=1e-11, rtol=0)


@pytest.mark.parametrize("inline", [True, False])
def test_rccx_order_and_relative_phase(inline):
    call = "relative q[0],q[1],q[2];"
    for i, j, k in itertools.permutations(range(3)):
        source = (
            HEADER
            + RCCX
            + "qubit[3] q; h q[1]; h q[1]; "
            + call
            + f" relative q[{i}],q[{j}],q[{k}];"
        )
        out = tzap.optimize_qasm(source, level="O3", inline_custom_gates=inline).qasm
        _equivalent(source, out)
        if not inline:
            assert ("relative q[" not in out) == ((i, j, k) == (0, 1, 2))


def test_local_representatives_depend_on_the_body():
    for action in ("h", "z", "h"):
        source = (
            HEADER
            + f"""gate duo a,b {{ {action} a; cx a,b; }}
qubit[4] q;
duo q[0],q[1]; h q[2]; cx q[2],q[3];"""
        )
        out = tzap.optimize_qasm(source, level="O3").qasm
        _equivalent(source, out)
        assert ("duo q[2],q[3];" in out) == (action == "h")


def test_inline_and_include_options(tmp_path):
    source = HEADER + 'include "pair.inc"; qubit[2] q; pair(pi/2) q[1],q[0];'
    body = "gate pair(a) u,v { rz(a/2) v; cx u,v; rz(a/2) u; }"
    (tmp_path / "pair.inc").write_text(body, encoding="utf-8")
    with pytest.raises(tzap.QasmError, match="pair.inc"):
        tzap.optimize_qasm(source)
    out = tzap.optimize_qasm(
        source, include_paths=[str(tmp_path)], inline_custom_gates=True
    ).qasm
    assert "pair.inc" not in out and "pair(pi" not in out
    _equivalent(source.replace('include "pair.inc";', body), out)


def test_standard_gate_definition_is_rejected():
    source = HEADER + "gate x a { h a; } qubit q; x q; x q; x q;"
    with pytest.raises(tzap.QasmError, match="line 2.*'x'"):
        tzap.optimize_qasm(source)


@pytest.mark.parametrize(
    "options", [{}, {"inline_custom_gates": True}, {"to_clifford_t": True}]
)
def test_local_ccz_and_cu1_have_their_declared_meaning(options):
    source = (
        HEADER
        + "gate ccz a,b,c { x a; } gate cu1(t0) a,b { x b; } "
        + "qubit[3] q; ccz q[0],q[1],q[2]; cu1(pi) q[1],q[2];"
    )
    _equivalent(source, tzap.optimize_qasm(source, **options).qasm)


def test_inlining_cannot_amplify_rounding_of_gate_arguments():
    source = (
        HEADER
        + "gate amp(a) b { rz(65536*(65536*(65536*(64*a)))) b; } "
        + "qubit q; h q; amp(0.1+0.2) q; amp(-0.3) q; h q;"
    )
    # The two binary64 rotations differ by one radian after scaling.
    _equivalent(source, tzap.optimize_qasm(source, inline_custom_gates=True).qasm)


@pytest.mark.parametrize("passes", [None, ["PhaseFoldRand"], ["PhaseFoldPauli"]])
def test_bind_symbols_after_phase_folding(passes):
    declarations = "input angle[8] alpha; input angle[8] beta;"
    source = (
        HEADER
        + declarations
        + """
qubit[2] q;
cx q[0],q[1]; rz(alpha) q[1]; cx q[0],q[1];
cx q[0],q[1]; rz(beta) q[1]; cx q[0],q[1];
rz(alpha) q[0]; rz(-alpha) q[0];
"""
    )
    out = tzap.optimize_qasm(source, level="O3", passes=passes).qasm
    parse(out)
    assert out.count("rz(") == 1, out
    for x, y in [(0, 0), (1, 255), (32, 64), (192, 137), (255, 255)]:

        def bound(s, x=x, y=y):
            s = s.replace(declarations, "")
            for name, ticks in [("alpha", x), ("beta", y)]:
                s = re.sub(rf"\b{name}\b", str(math.tau * ticks / 256), s)
            return s

        _equivalent(bound(source), bound(out))


def test_controls_keep_relative_phase():
    source = (
        HEADER
        + RCCX
        + """qubit[4] q;
ctrl @ relative q[0],q[1],q[2],q[3];
cu(0,pi/2,-pi/4,pi/8) q[1],q[3];
cu(pi/2,pi/3,pi/4,pi/7) q[3],q[1];"""
    )
    out = tzap.optimize_qasm(source, inline_custom_gates=True).qasm
    assert "ctrl @ relative" in out and "cu(pi/2" in out and "cu(0," not in out
    _equivalent(source, out)
