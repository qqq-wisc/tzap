"""End-to-end program tests through the public string API."""

import random

import pytest
import tzap

HEADER = 'OPENQASM 3.1;\ninclude "stdgates.inc";\n'


def test_program_preserves_dynamic_structure_and_reports_native_counts():
    source = (
        HEADER
        + """qubit[2] data;
bit flag = measure data[0];
switch (int(flag)) {
  case 0 { x data; x data; }
  default { swap data[0],data[1]; }
}
"""
    )
    result = tzap.optimize_qasm(source, passes=["CancelGates"])
    assert result.qasm == source.replace("x data; x data;", "")
    assert result.report.input.gates == 6
    assert result.report.output.gates == 2
    assert result.report.output.two_qubit == 1


def test_invalid_program_and_valid_legacy_input():
    with pytest.raises(tzap.QasmError, match="line 4"):
        tzap.optimize_qasm(HEADER + "qubit q;\nif (true) { x q[1]; }")
    output = tzap.optimize_qasm("OPENQASM 2.0; qreg q[1]; h q[0];", level="O1")
    assert output.qasm.startswith("OPENQASM 2.0;")


@pytest.mark.parametrize("level", ["O1", "O3"])
def test_independent_qiskit_operator_oracle(level):
    """Optional interoperability check with the reference parser and Qiskit."""
    pytest.importorskip("qiskit_qasm3_import")
    from qiskit.qasm3 import loads
    from qiskit.quantum_info import Operator

    rng = random.Random(310)
    gates = [
        "sx a;",
        "rx(pi/6) c;",
        "ry(-0.35) a;",
        "rz(2*pi) b;",
        "p(pi/4) a;",
        "ctrl @ rz(2*pi) a,c;",
        "ctrl @ x b,c;",
        "ctrl(2) @ z a,b,c;",
        "negctrl @ y c,b;",
        "inv @ s a;",
        "cp(pi/2) b,a;",
        "crx(pi/5) c,b;",
        "cry(pi/2) a,c;",
        "ch b,a;",
        "cswap c,b,a;",
        "ccx a,b,c;",
        "swap a,c;",
        "U(0.5,pi/2,pi/4) b;",
    ]
    for _ in range(24):
        source = HEADER + "qubit a; qubit b; qubit c; h c; h c;\n"
        source += "\n".join(rng.choices(gates, k=24))
        output = tzap.optimize_qasm(source, level=level, fixpoint=True).qasm
        assert Operator(loads(source)).equiv(
            Operator(loads(output)), atol=1e-11, rtol=1e-11
        ), (source, output)


def test_unresolved_include_names_the_file_and_line():
    source = HEADER + 'qubit q; h q; h q;\ninclude "hardware.inc";'
    with pytest.raises(
        tzap.QasmError, match=r"line 4: unresolved include 'hardware\.inc'"
    ):
        tzap.optimize_qasm(source, level="O1")
