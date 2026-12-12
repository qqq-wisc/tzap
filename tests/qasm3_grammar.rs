//! Exercise the syntax families in spec/v3.1.0/source/grammar through the
//! public frontend, including serialization, reparsing and version dispatch.
use tzap::{
    optimize::{Options, PassName},
    qasm3::{is_qasm3, parse},
};

fn cancel(source: &str) -> String {
    let p = parse(source).unwrap_or_else(|e| panic!("{e}\n{source}"));
    assert_eq!(p.source(), source);
    let output = p
        .optimize(&Options {
            passes: Some(vec![PassName::CancelGates]),
            ..Default::default()
        })
        .unwrap()
        .qasm;
    parse(&output).unwrap_or_else(|e| panic!("{e}\n{output}"));
    output
}

fn preserved(body: &str) {
    let source = format!("OPENQASM 3.1;\n{body}");
    assert_eq!(cancel(&source), source);
}

#[test]
fn dispatch_legacy_registers_and_headerless_features() {
    for source in [
        "qreg bit[1]; x bit[0];",
        "gate f(angle) a { rx(angle) a; } qreg q[1]; f(pi) q[0];",
        "qreg q[1]; // $4; if (true) {}\nx q;",
        "/* $4; */ qreg q[1]; barrier q;",
        "include \"qelib1.inc\"; qreg q[1];",
        "qreg q[1]; missing q;",
        "OPENQASM 2.0; qreg q[1]; if (c==0) x q;",
    ] {
        assert!(!is_qasm3(source), "{source}");
    }
    // A 3.x marker selects the program parser even if the import will fail.
    assert!(is_qasm3("include \"qelib1.inc\"; qreg q[1]; bit b;"));
    for source in [
        "barrier $0;",
        "measure $0;",
        "reset $4;",
        "x $7;",
        "qreg q; x q;",
        "qreg q[1 + 2];",
        "qreg q[1]; x q; measure q;",
        "qreg q[1]; creg c[1]; c = measure q;",
        "qreg q[1]; if (true) { x q; }",
        "qreg q[1]; { reset q; }",
        "qreg q[1]; qreg r[1]; let both = q ++ r;",
        "qreg q[1]; x q; f();",
        "f(1.0) + 4;",
        "qreg q[1]; end;",
        "/* OPENQASM 2.0; */ OPENQASM 3.1;",
    ] {
        assert!(is_qasm3(source), "{source}");
        parse(source).unwrap_or_else(|e| panic!("{e}\n{source}"));
    }
}

#[test]
fn versions_and_reserved_words() {
    for version in ["3", "3.0"] {
        let header = format!("\u{feff}// v\r\nOPENQASM {version};");
        let source = format!("{header} qubit switch; bit case; int default;");
        assert!(is_qasm3(&source));
        assert_eq!(cancel(&source), source);
        for body in ["{ int i; }", "switch(1) { case 1 {} }"] {
            assert!(parse(&format!("{header} {body}")).is_err());
        }
    }
    for word in [
        "switch", "case", "default", "void", "readonly", "measure", "true", "im",
    ] {
        assert!(
            parse(&format!("OPENQASM 3.1; int {word};")).is_err(),
            "{word}"
        );
    }
    for source in [
        "OPENQASM 2.0;",
        "OPENQASM 3.2;",
        "OPENQASM 4;",
        "OPENQASM 3.;",
        "OPENQASM 3.1.0;",
        "OPENQASM 3.1",
        "OPENQASM 3.1; OPENQASM 3;",
        "int n; OPENQASM 3.1;",
        "OPENQASM 3.1; /*",
    ] {
        assert!(parse(source).is_err(), "{source}");
    }
    preserved(
        "int case1; int default_value; bool switcher; int _α0; int 量子; int Ⅳ; int ʰ; int ǅ;",
    );
    for ident in ["\u{345}", "a\u{345}", "ⓐ", "a١", "a²"] {
        assert!(parse(&format!("int {ident};")).is_err(), "{ident}");
    }
}

#[test]
fn scalar_literals_casts_operators_and_assignment() {
    preserved(
        r#"input bool flag;
output bit[4] result;
const int[32] n = 0Xf_f + 0x1 + 0B10_01 + 0b1 + 0o7_0 + 1_234;
float[64] a = 1.e+2 + .4_5e-1 + 3E0 + 0.0;
complex[float[64]] z = (a - 2.0im) + 5 im;
angle[32] θ = angle[32](π / 2) + angle[32](tau / 4);
bit[4] mask = "10_10";
uint[8] u = uint[8](mask);
int v = -2 ** 3 ** 2 + (~n & 3) ^ ((n << 2) | (n >> 1));
bool b = !(u == v || u != v) && (u < v || u > v || u <= v || u >= v);
result = bit[4](u / 2 * 2 % 7 - 1);
extern sample(float, float,) -> float;
a = sample(a, sample(1., 2.),);
"#,
    );
    for op in [
        "=", "+=", "-=", "*=", "/=", "&=", "|=", "~=", "^=", "<<=", ">>=", "%=", "**=",
    ] {
        preserved(&format!("qubit q; int i = 4; x q; i {op} 1; x q;"));
    }
}

#[test]
fn arrays_ranges_aliases_and_subroutines() {
    // Documented in types.rst under "Array concatenation and slicing"
    // though omitted from the reference grammar's ordinary expressions.
    preserved("array[int[8], 2] a = {1, 2}; array[int[8], 4] b = a ++ a; b[0:3] = b[0:1] ++ a;");
    preserved(
        r#"input array[float[32], 2] weights;
output array[int[16], 2] results;
array[int[16], 2, 3] table = {{0, 1, 2,}, {3, 4, 5},};
array[int[16], 2, 3] copy = array[int[16], 2, 3](table);
extern update(mutable array[int[16], #dim=2], readonly array[float[32], 2], creg[2]);
def index(readonly array[int[16], 2, 3] a, int i, int j,) -> int[16] {
    return a[i, j];
}
def write(mutable array[int[16], #dim=2] a, qubit[2] q, bit b) {
    a[0][1] = index(a, 1, 0);
    if (b) reset q;
    return;
}
def legacy(qreg q[2], creg c[2]) { measure q -> c; }
qubit[6] q;
let view = q[0:2:4] ++ q[{5, 3, 1,}];
let rest = q[1:];
let head = q[:2];
let all = q[:];
let odds = q[1:2:5];
results[0] = table[1, -1];
results[1] = table[:, 1][0];
write(table, q[0:1], false);
"#,
    );
}

#[test]
fn branches_loops_and_measurement_forms() {
    let p = parse("def read(qubit wire) -> bit { return measure wire; }").unwrap();
    assert_eq!(p.gate_count(), 1);
    preserved(
        r#"include 'stdgates.inc';
qubit q;
bit c = measure q;
c ^= measure q;
measure q -> c;
measure q;
def read(qubit wire) -> bit { return measure wire; }
array[int, 2] values = {0, 1};
for int i in values {
    if (i == 0) continue;
    else if (i == 1) break;
}
for uint[8] i in {0, 2, 4,} reset q;
for int i in [3:-1:0] {
    while (c) { c = measure q; if (!c) break; }
    switch (i) {
        case 0, 1, { reset q; }
        case 2 { { bit tmp = read(q); } }
        default { if (c) reset q; else barrier q; }
    }
}
end;"#,
    );
}

#[test]
fn gates_modifiers_timing_calibration_and_line_directives() {
    preserved(
        r#"include "stdgates.inc";
defcalgrammar 'openpulse';
cal { arbitrary(token); { nested { pulse } } }
defcal measure $0 -> bit { capture(); }
defcal reset target {}
defcal delay(duration d) $1 {}
defcal pulse(angle[32] θ, pi/4) $0, $1 { play(θ); }
gate phase_pair(θ,) a, b, {
    gphase(θ);
    U(θ, 0, π) a;
    ctrl @ U(0, θ, 0) a, b;
}
#pragma vendor { not a statement;
pragma another ;; @anything
@vendor.foo metadata { ; }
@keep
phase_pair(pi/4) $0, $1;
inv @ pow(2) @ negctrl(1) @ ctrl @ phase_pair(pi/2) $0, $1, $2, $3;
ctrl @ gphase(pi) $1;
pulse(pi/2, pi/4)[5dt] $0, $1;
barrier;
barrier $0, $1;
stretch slack;
duration d = durationof({ barrier $1; delay[1dt] $1; }) + slack;
box[d] { delay[.5 µs] $0; }
box { delay[3e-3s]; }
"#,
    );
    for unit in ["dt", "ns", "us", "µs", "ms", "s"] {
        preserved(&format!("delay[2.5 {unit}] $0;"));
    }
}

#[test]
fn duration_detection_uses_tokens() {
    for preamble in [
        "// durationof({\n",
        "/* durationof */ ",
        "pragma vendor durationof\n",
        "cal { durationof } ",
        "int durationof1 = 0; ",
        "bool _durationof = true; ",
    ] {
        let prefix = format!("OPENQASM 3.1; {preamble}def f(qubit q) {{ ");
        assert_eq!(
            cancel(&format!("{prefix}x q; x q; }}")),
            format!("{prefix} }}")
        );
    }
    for preamble in ["", "pragma vendor /*\n", "@note /*\nint n;", "cal { /* }"] {
        preserved(&format!(
            "def f(qubit q) {{ x q; x q; }} {preamble} duration d = durationof /* gap */ ({{ f($0); }});"
        ));
    }
}

#[test]
fn nested_duration_blocks_do_not_reparse_each_other_exponentially() {
    // At statement start, the prefix can be an indexed lvalue, the
    // designator of a timed gate, or the start of a classical expression.
    for (prefix, suffix) in [
        ("f[durationof({", "})];"),
        ("f(durationof({", "}));"),
        ("bit[durationof({", "})](0);"),
    ] {
        let valid = format!("{}barrier;{}", prefix.repeat(14), suffix.repeat(14));
        preserved(&valid);
        let invalid = valid.replace("barrier;", "barrier +;");
        assert!(parse(&invalid).is_err());
    }
}

#[test]
fn malformed_statements_are_rejected_by_the_grammar() {
    for source in [
        "include '';",
        "include /* gap */ 'stdgates.inc';",
        "defcalgrammar /* gap */ 'openpulse';",
        "defcalgrammar 42;",
        "pragma   \n",
        "@one\n@two\n",
        "@one\npragma opaque\n",
        "@one\n{}",
        "defcal x $0 -> bit -> bit {}",
        "cal { nested { }",
        "extern f(qubit);",
        "def f(array[int, 3] arg) {}",
        "def f(mutable array[int, #dim=] arg) {}",
        "gate bad(a, , b) q {}",
        "inv(1) @ x $0;",
        "inv @x $0;",
        "pow @ x $0;",
        "ctrl(1, 2) @ x $0, $1;",
        "U(1)(2) $0;",
        "delay[] $0;",
        "delay[1.5ps] $0;",
        "durationof(x $0;);",
        "if (i += 1) {}",
        "for int i in [] {}",
        "for int i in [1:2:] {}",
        "while (true);",
        "switch (i) { case 1 x $0; }",
        "switch (i) { case 0,, {} }",
        "switch (i) { default 1 {} }",
        "int[8, 8] i;",
        "bool[4] b;",
        "complex[32] c;",
        "array[uint, #dim=2] a;",
        "array[int, 2] a = {};",
        "array[bit, 1] a = {measure $0};",
        "array[int, 2] a = [1, 2];",
        "bit c = (measure $0);",
        "c = measure $0 -> b;",
        "int n = 0o8;",
        "int n = 0b12;",
        "int n = 0xg;",
        "int n = 1__2;",
        "bit[2] b = \"10_\";",
        "float f = 5.e-;",
        "int v = a ++ b;",
        "v = 1 ++ 2;",
        "v = a ++ f();",
        "v += a ++ b;",
        "f(a ++ b);",
        "v = a ?? b;",
        "v = f(,);",
        "v = a[{1}, 2];",
        "v = a[::];",
        "v = a[1:2:3:4];",
    ] {
        let error = parse(source)
            .err()
            .unwrap_or_else(|| panic!("accepted {source}"));
        assert!(error.contains("column"), "{source}\n{error}");
    }
}
