//! End-to-end OpenQASM 3.1 checks through the actual tzap -O3 binary.
//! Each successful input must change. Expected text pins both the surviving
//! operations and the side of each control-flow or scheduling boundary.
#[path = "support/mod.rs"]
mod support;

use std::fmt::Write;
use support::Tzap;

const HEADER: &str = "OPENQASM 3.1;\ninclude \"stdgates.inc\";\n";

fn check(source: &str, expected: &str) {
    check_cli(
        &format!("{HEADER}{source}"),
        &format!("{HEADER}{expected}"),
        &[],
    );
}

fn check_cli(source: &str, expected: &str, extra: &[&str]) {
    assert_ne!(source, expected, "fixture must require a rewrite");
    let mut args = vec!["-", "-q", "-O3", "-o", "-"];
    args.extend_from_slice(extra);
    let run = Tzap::new(&args).stdin(source).run().ok(source);
    assert_eq!(run.stdout, expected);
    tzap::qasm3::parse(&run.stdout).expect("the complete output must reparse");
}

#[test]
fn a_pass_can_cancel_on_each_side_but_never_across_a_boundary() {
    let mut source = String::from(
        "input bool take; input angle theta;\n\
         extern notify(int);\n\
         gate local(a) w { gphase(a); h w; h w; }\n\
         def work(qubit w) { reset w; }\n\
         qubit q; qubit r; bit b; int n = 2;\n",
    );
    for boundary in [
        "barrier;",
        "barrier q;",
        "barrier r;",
        "barrier q,r;",
        "reset q;",
        "reset r;",
        "measure q;",
        "b = measure q;",
        "bit copy = measure q;",
        "int v = n;",
        "const int k = 3;",
        "let view = q;",
        "b = !b;",
        "n += 1;",
        "notify(n);",
        "work(q);",
        "n = n + 2 ** 3 ** 2 - 512;",
        "if (b || !bool(n)) work(q);",
        "if (b) {}",
        "if (b) reset r; else barrier;",
        "switch (n) { case 0, 2 {} default {} }",
        "for int i in [0:1] {}",
        "while (b) { break; }",
        "{}",
        "rz(sin(theta)) q;",
        "pow(0.5) @ x q;",
        "ctrl @ U(0,pi,pi) q,r;",
        "negctrl(2) @ gphase(pi) q,r;",
        "gphase(pi/3);",
        "local(pi/3) q;",
        "ctrl @ local(pi/3) r,q;",
        "delay[20ns] q;",
        "delay[10dt];",
        "x[5dt] q;",
        "box { h q; h q; }",
        "box[3dt] { h q; h q; }",
        "pragma vendor keep;\n",
        "#pragma vendor no_reorder\n",
        "@vendor.keep metadata\nh q;",
    ] {
        // In particular, do not move X across a barrier on a disjoint wire.
        writeln!(
            source,
            "if (take) {{ z q; z q; x q; {boundary} x q; z q; z q; }}"
        )
        .unwrap();
    }
    let expected = source
        .replace("z q; z q; x q;", "x q;")
        .replace("x q; z q; z q;", "x q;");
    check(&source, &expected);
}

#[test]
fn nested_branches_loops_and_early_exits_stay_on_the_same_paths() {
    let source = "input bool take; output bit flag; qubit[3] q;
def read(qubit a, bool early) -> bit {
    h a; h a; x a; if (early) return measure a;
    x a; h a; h a; return measure a;
}
flag = read(q[0], take);
if (flag) pow(2) @ x q[0]; else if (take) pow(2) @ t q[0]; else reset q[1];
for int i in [2:-1:0] {
    t q[i]; t q[i]; if (flag) continue;
    switch (i) {
        case 0, 2 { h q[i]; h q[i]; flag = measure q[i]; }
        default { if (take) break; h q[i]; h q[i]; }
    }
}
int n = 2; while (n > 0) {
    n -= 1; if (flag) break;
    x q[2]; x q[2]; if (take) end;
    t q[1]; t q[1];
}
for int j in {0, 2} pow(2) @ x q[j];";
    let expected = "input bool take; output bit flag; qubit[3] q;
def read(qubit a, bool early) -> bit {
    x a; if (early) return measure a;
    x a; return measure a;
}
flag = read(q[0], take);
if (flag) {  } else if (take) s q[0]; else reset q[1];
for int i in [2:-1:0] {
    s q[i]; if (flag) continue;
    switch (i) {
        case 0, 2 {  flag = measure q[i]; }
        default { if (take) break;  }
    }
}
int n = 2; while (n > 0) {
    n -= 1; if (flag) break;
     if (take) end;
    s q[1];
}
for int j in {0, 2} {  }";
    check(source, expected);
}

#[test]
fn alias_views_dynamic_indices_and_classical_destinations_keep_their_identity() {
    let source = "input int offset; const uint[8] n = 2**2;
qubit[n] data; bit[4] bits; let dest = bits[0:1] ++ bits[-1];
let rev = data[-1:-1:0]; let pair = rev[{0,2}];
h pair; h data[3]; h data[1];
x data[0]; z data[offset]; x data[0];
dest = measure data[1:3];
for bit b in dest { if (b) { x pair; x pair; } }
for int i in [0:2] {
    h data[0]; z data[i]; h data[0]; t data[i]; t data[i];
    let saved = data[i]; i += 1; x data[i]; z saved; x data[i];
}";
    // A dynamic index may equal zero, and a dynamic alias snapshots the
    // index before the assignment. Both pairs around Z must survive.
    let expected = source
        .replace("h pair; h data[3]; h data[1];\n", "")
        .replace("x pair; x pair;", "")
        .replace("t data[i]; t data[i];", "s data[i];");
    check(source, &expected);
}

#[test]
fn timing_calibrations_and_directives_remain_opaque_even_with_active_rewrites() {
    let source = r#"defcalgrammar "openpulse";
cal { arbitrary { controller_code(); } }
defcal x $7 { play(channel, waveform); }
defcal s $7 { play(channel, phase); }
defcal measure $7 -> bit { capture(); }
def f(qubit a) { h a; h a; }
stretch slack;
duration span = durationof({ f($7); });
stretch fill = 2 * slack + 12ns;
duration gap = (64ns - 4ns) / 2;
float ratio = gap / 1ns;
delay[fill] $7;
box[span] { delay[slack] $7; f($7); }
x $7; x $7; barrier $7; t $7; t $7;
@vendor.keep reason
if (true) { h $7; h $7; }
bit result = measure $7;
if (result) { z $7; z $7; h $7; }
"#;
    check(source, &source.replace("z $7; z $7; h $7;", "h $7;"));
}

#[test]
fn invalid_programs_cannot_overwrite_an_existing_result() {
    let tmp = tempfile::tempdir().unwrap();
    let dest = tmp.path().join("optimized.qasm");
    std::fs::write(&dest, "existing result").unwrap();
    for suffix in [
        "if (true) { x q;",
        "barrier q",
        "for int i in [] {}",
        "switch (1) { case 1 x q; }",
        "let a = q[::];",
        "rz(pi+) q;",
        "rz(pow(2)) q;",
        "pow(2,3) @ x q;",
        "cx q,q;",
        "x q[1];",
        "include \"unresolved.inc\";",
    ] {
        let input = format!("{HEADER}qubit q; h q; h q;\n{suffix}");
        let run = Tzap::new(&["-", "-O3", "-q", "--json", "-o", dest.to_str().unwrap()])
            .stdin(&input)
            .run()
            .failed(suffix);
        assert!(
            run.stdout.is_empty() && run.stderr.contains("line 4"),
            "{suffix}: {}",
            run.stderr
        );
        assert_eq!(std::fs::read_to_string(&dest).unwrap(), "existing result");
    }
}

#[test]
fn builtin_functions_and_classical_data_survive_neighboring_rewrites() {
    let source = r#"input float[64] θ;
output bit[8] result;
const int[8] a = 4;
const uint[4] b = 3;
const int[8] cube = pow(a,b);
const float[64] inverse = pow(a,-2);
const bit[8] mask = "0010_1010";
const float[64] trig = arccos(0.5) + arcsin(0.5) + arctan(1.0) + sin(π) + cos(τ) + tan(0.0);
const float[64] real_value = sqrt(4.0) + log(euler) + exp(0.5) + ceiling(ℇ) + floor(pi);
const complex[float[64]] amplitude = 1.0 + 2.0im;
complex[float[64]] product = pow(amplitude,amplitude);
float[64] part = real(product) + imag(amplitude);
array[int[8], 2] weights = {a, cube};
array[int[8], 4] both = weights ++ weights;
both[0:3] = weights[0:1] ++ both[1:2];
extern update(mutable array[int[8], #dim=1]);
def total(readonly array[int[8], 2] items) -> int {
    int sum = 0;
    for int item in items { sum += item; }
    return sum;
}
qubit q;
h q; h q; x q;
update(both);
int[8] word = both[0];
bit[4] even = word[0:2:7];
word[4:7] = "1010";
both[0][0] = word[-1];
angle[8] phase_value = angle[8](θ);
uint[8] raw = uint[8](phase_value[0:7]);
int v = mod(total(weights), 3) + int(sizeof(both,0));
result = rotl(mask, v) ^ rotr(mask, popcount(mask));
x q; h q; h q;
if (result[0] && bool(v)) {
    z q; z q; rz(pow(θ, 2.0)) q; z q; z q;
}
pow(2) @ t q;"#;
    let expected = source
        .replace("h q; h q; x q;", "x q;")
        .replace("x q; h q; h q;", "x q;")
        .replace(
            "z q; z q; rz(pow(θ, 2.0)) q; z q; z q;",
            " rz(pow(θ, 2.0)) q; ",
        )
        .replace("pow(2) @ t q;", "s q;");
    check(source, &expected);
}

#[test]
fn unknown_width_does_not_prevent_independent_rewrites() {
    // A compiler can resolve this constant, but tzap leaves shifts intact.
    let source = "const uint n = 1 << 2; qubit[n] a; qubit b;
h b; h b; x a[0]; x a[0]; h b; h b; x a; x a; t b; t b;";
    check(
        source,
        &source.replace("h b; h b;", "").replace("t b; t b;", "s b;"),
    );
}

#[test]
fn builtin_gates_without_imports_keep_the_physical_labels() {
    check_cli(
        "OPENQASM 3.1; U(0,0,pi) $50; U(0,0,pi) $50; gphase(0.125); barrier $50;",
        "OPENQASM 3.1;  gphase(0.125); barrier $50;",
        &[],
    );
}

#[test]
fn expanding_a_single_statement_preserves_the_dangling_else() {
    let prefix = format!("{HEADER}qreg data[2]; creg bits[2]; measure data -> bits; ");
    check_cli(
        &format!("{prefix}if (bits[0]) if (bits[1]) cz data[0],data[1]; else reset data;"),
        &format!(
            "{prefix}if (bits[0]) if (bits[1]) {{ h data[1];\ncx data[0],data[1];\nh data[1]; }} else reset data;"
        ),
        &["--decompose-cz"],
    );
}

#[test]
fn readouts_and_live_classical_bits_survive_cross_measurement_folds() {
    for readout in [
        "measure q;",
        "b = measure q;",
        "measure q -> b;",
        "bit temp = measure q;",
        "b /* keep */ = measure q;",
    ] {
        check(
            &format!("qubit q; bit b; t q; {readout} t q; if (b) x q;"),
            &format!("qubit q; bit b;  {readout} s q; if (b) x q;"),
        );
    }
    check(
        "qubit q; qubit r; bit b; x q; measure r -> b; x q;",
        "qubit q; qubit r; bit b;  measure r -> b; ",
    );
    check(
        "qubit q; bit b; t q; b = measure q; tdg q; x q; b = measure q; x q;",
        "qubit q; bit b;  b = measure q; x q; b = measure q; x q;",
    );
}

#[test]
fn counter_and_angle_updates_preserve_the_side_of_each_use() {
    let body = "qubit[2] q; bit[2] bits; float[64] theta = 0.25;
for int i in [0:1] {
    h q[i]; i = 1 - i; h q[i];
    t q[i]; bits[i] = measure q[i]; tdg q[i];
    if (bits[i]) { i ^= 1; } else { bits[i] ^= 1; }
    rz(theta) q[i]; theta += 0.125; rz(-theta) q[i];
    for int i in {1, 0} { x q[i]; i ^= 1; x q[i]; if (bits[i]) break; }
    x q[i]; i ^= 1; x q[i];
}";
    let expected = body.replace(
        "\n    t q[i]; bits[i] = measure q[i]; tdg q[i];",
        " bits[i] = measure q[i]; ",
    );
    for version in ["3.0", "3.1"] {
        let head = format!("OPENQASM {version};\ninclude \"stdgates.inc\";\n");
        check_cli(&format!("{head}{body}"), &format!("{head}{expected}"), &[]);
    }
}
