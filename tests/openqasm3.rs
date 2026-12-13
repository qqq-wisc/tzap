#[path = "support/mod.rs"]
mod support;

use support::{Json, Tzap};
use tzap::{
    circuit::{Gate, GateKind},
    optimize::{Level, Options, PassName},
    qasm3::{is_qasm3, parse},
};

const HEADER: &str = "OPENQASM 3.1;\ninclude \"stdgates.inc\";\n";
fn run(body: &str, pass: PassName) -> String {
    let source = format!("{HEADER}{body}");
    let out = parse(&source)
        .unwrap()
        .optimize(&Options {
            passes: Some(vec![pass]),
            ..Default::default()
        })
        .unwrap();
    parse(&out.qasm).unwrap();
    out.qasm.strip_prefix(HEADER).unwrap().to_owned()
}
fn cancel(body: &str) -> String {
    run(body, PassName::CancelGates)
}

#[test]
fn versions_comments_and_headerless_input() {
    for v in ["3", "3.0", "3.1"] {
        let src = format!("// OPENQASM 2.0;\n/* preamble */ OPENQASM {v}; qubit q; x q; x q;");
        assert!(is_qasm3(&src));
        let p = parse(&src).unwrap();
        assert_eq!(p.source(), src);
        let result = p
            .optimize(&Options {
                level: Level::O1,
                ..Default::default()
            })
            .unwrap();
        assert_eq!(result.qasm, src.replace("x q; x q;", ""));
    }
    assert!(!is_qasm3("/* OPENQASM 3; */ OPENQASM 2.0; qreg q[1];"));
    assert!(!is_qasm3("include \"qelib1.inc\"; qreg r[1];"));
    for src in [
        "qubit q;",
        "include 'stdgates.inc';",
        "defcalgrammar \"pulse\";",
        "x $42;",
    ] {
        assert!(is_qasm3(src), "{src}");
    }
    assert!(parse("OPENQASM 3.0; qubit switch; x switch;").is_ok());
    assert!(parse("OPENQASM 3.0; switch(1) { case 1 {} }").is_err());
    assert!(parse("OPENQASM 3.0; {}").is_err());
    assert!(parse("OPENQASM 3.1; {}").is_ok());
    assert!(parse("OPENQASM 3.2;").is_err());
}

#[test]
fn nested_basic_blocks_are_independent() {
    let source = "qubit[2] q; bit c; c = measure q[0];
if (c) {
    h q[0]; h q[0]; x q[1];
    while (c) {
        x q[1]; z q[0]; z q[0]; if (!c) break;
        continue;
    }
    x q[1];
} else if (c == 0) {
    switch (int(c)) {
        case 0, 1 { h q; h q; x q[1]; }
        default { x q[1]; h q[0]; h q[0]; }
    }
}
for uint i in [0:1] { h q[i]; h q[i]; }
{ x q[1]; x q[1]; }
end;";
    let out = cancel(source);
    assert_eq!(out.matches("x q[1];").count(), 5, "{out}");
    for removed in ["h q", "z q"] {
        assert!(!out.contains(removed), "{out}")
    }
    for kept in [
        "c = measure q[0];",
        "if (c)",
        "while (c)",
        "if (!c) break;",
        "continue;",
        "else if",
        "switch (int(c))",
        "case 0, 1",
        "default",
        "for uint i in [0:1]",
        "end;",
    ] {
        assert!(out.contains(kept), "{out}")
    }
}

#[test]
fn stable_region_boundaries_including_empty_paths() {
    for fence in [
        "barrier;",
        "barrier q;",
        "reset q;",
        "measure q;",
        "measure q -> b;",
        "b = measure q;",
        "b = !b;",
        "if (b) {}",
        "for int i in {0,1} {}",
        "while (b) {break;}",
        "switch(int(b)) {default {}}",
        "delay[20ns] q;",
        "box[10dt] { x q; x q; }",
        "pragma vendor opaque ; { }\n",
        "@vendor.keep metadata\nx q;",
        "custom q;",
        "rz(theta) q;",
        "pow(theta) @ x q;",
        "ctrl @ U(pi,0,pi) q,r;",
        "cal {custom { inner } ; }",
        "gphase(pi);",
        "end;",
    ] {
        let src = format!("input angle theta; qubit q; qubit r; bit b; x q; {fence} x q;");
        assert_eq!(cancel(&src), src, "fence {fence}");
    }
}

#[test]
fn single_statement_expansion_stays_conditional() {
    let out = run(
        "qubit a; qubit b; bit c; if(c) cz a,b; else while(c) cz b,a;",
        PassName::DecomposeCz,
    );
    assert!(
        out.contains("if(c) { h b;\ncx a,b;\nh b; } else while(c) { h a;\ncx b,a;\nh a; }"),
        "{out}"
    );
    let out = cancel("qubit q; if(true) pow(2) @ x q; else h q;");
    assert!(out.contains("if(true) {  } else h q;"), "{out}");
}

#[test]
fn classical_and_pulse_language_round_trip() {
    let source = r#"input float[64] θ;
output bit[3] counts;
const int[32] n = 3;
array[complex[float[64]], 2] phases = {1.0+2im, -0.1e-3im};
array[int[8], 2, 2] a = {{0x01, 0o7}, {0b10, 1_0}};
extern calc(readonly array[float[64], #dim=2], int) -> float;
def mutate(mutable array[int[8],2,2] v, qubit[n] ψ) -> bit {
  v[1,0] <<= 2;
  bool b = !(v[0,1] < 3) && true;
  if (b) return measure ψ[0];
  return bit(0);
}
qubit[n] data;
stretch t0;
duration span = durationof({ h data; h data; }) + 2 * t0;
box[span] { delay[1.5µs] data; x data; x data; }
counts = "0_01";
counts[0] = mutate(a, data);
"#;
    assert_eq!(cancel(source), source);
    let pulse =
        "defcalgrammar \"openpulse\";\ndefcal x $0 { play(channel, wave); {foo} }\nx $0; x $0;";
    assert_eq!(cancel(pulse), pulse);
}

#[test]
fn scoped_definitions_aliases_and_broadcasts() {
    let src = "gate ccz a,b,c { x c; x c; gphase(pi/3); }
def foo(qubit[2] q, bit b) { if (b) { h q; h q; } return; }
qubit[4] ψ; qubit extra; let pair = ψ[{3,1}];
let all = pair ++ ψ[0:2:2];
x all; x ψ; h extra; h extra;
ccz ψ[0],ψ[1],ψ[2]; ctrl @ ccz extra,ψ[0],ψ[1],ψ[2];";
    let out = cancel(src);
    assert!(out.contains("gate ccz a,b,c { ctrl(2) @ z a,b,c; }"));
    assert!(out.contains("if (b) {  }"));
    assert!(out.contains("let all = pair ++ ψ[0:2:2];"));
    assert!(!out.contains("x all;"));
    assert!(out.contains("ctrl(2) @ z all[2],all[1],all[3]; ctrl @ ccz extra,ψ[0],ψ[1],ψ[2];"));
    let out = cancel("qubit[3] q; let rev = q[2:-1:0]; z rev; z q[1];");
    assert!(
        out.contains("z rev[0];") && out.contains("z rev[2];"),
        "{out}"
    );
    assert!(!cancel("x $123456789; x $123456789;").contains("x $"));
}

#[test]
fn every_native_gate_has_a_direct_path() {
    let body = "qubit[3] q; bit c;
h q[0]; x q[0]; z q[0]; s q[0]; sdg q[0]; t q[0]; tdg q[0]; rz(π/5) q[0];
cx q[0],q[1]; cz q[1],q[2]; ccx q[0],q[1],q[2]; ctrl(2) @ z q[0],q[1],q[2];
p(0.125) q[0]; y q[1]; sx q[2]; rx(pi/5) q[0]; ry(pi/6) q[0]; swap q[0],q[1];
cy q[1],q[2]; cp(pi/9) q[0],q[1]; crx(pi) q[1],q[2]; cry(pi) q[0],q[1];
crz(pi/2) q[1],q[2]; ch q[1],q[2]; cswap q[0],q[1],q[2];
c = measure q[0]; reset q[2]; gate local3 a { h a; t a; } local3 q[0];";
    let p = parse(body).unwrap();
    assert_eq!(p.gate_count(), GateKind::ALL.len());
    assert_eq!(p.gate_set().iter().collect::<Vec<_>>(), GateKind::ALL);
    let region = p.regions().next().unwrap();
    assert_eq!(region.gates().len(), 26);
    assert_eq!(region.num_cbits, 1);
    assert!(matches!(
        region.gates().last(),
        Some(Gate::measure { qubit: 0, cbit: 0 })
    ));
    let out = cancel(&body.replace("bit c;", "bit c; x q[2]; x q[2];"));
    for name in [
        "sx ",
        "swap ",
        "cswap ",
        "crx(",
        "cry(",
        "cp(",
        "p(",
        "ctrl(2) @ z",
    ] {
        assert!(out.contains(name), "{name}: {out}");
    }
    assert!(!out.contains("qelib1"));
}

#[test]
fn typed_expressions_modifiers_and_comments() {
    let src = "const uint[8] n=2**2; qubit[n] q; const float a=τ/8;
    ctrl @ x q[0],q[1]; ctrl @ ctrl @ z q[0],q[1],q[2]; ctrl @ swap q[0],q[1],q[2];
    inv @ t q[1]; ctrl @ rz(2*pi) q[2],q[3]; ctrl @ gphase(a) q[3];
    rz(1/2) q[0]; rz(1.0/2) q[0];";
    let p = parse(src).unwrap();
    let c = p.regions().next().unwrap();
    assert_eq!(p.num_qubits(), 4);
    assert_eq!(
        c.gates().iter().map(Gate::kind).collect::<Vec<_>>(),
        [
            GateKind::Cx,
            GateKind::Ccz,
            GateKind::Cswap,
            GateKind::Tdg,
            GateKind::Crz,
            GateKind::P,
            GateKind::Rz,
            GateKind::Rz
        ]
    );
    assert_eq!(
        c.gates()[4].angle().unwrap().to_f64_lossy().unwrap(),
        std::f64::consts::TAU
    );
    assert_eq!(
        c.gates()[5].angle().unwrap().to_f64_lossy().unwrap(),
        std::f64::consts::FRAC_PI_4
    );
    assert!(c.gates()[6].angle().unwrap().is_zero());
    assert_eq!(c.gates()[7].angle().unwrap().to_f64_exact(), Some(0.5));
    let out = run(
        "qubit q; h /*a*/ q; // b\nh q; rz(pi/6) q; rz(pi/6) q;",
        PassName::CancelGates,
    );
    assert!(
        out.contains("/*a*/") && out.contains("// b\n") && !out.contains("h q;"),
        "{out}"
    );
    let out = run("qubit q; rz(pi/6) q; rz(pi/6) q;", PassName::PhaseFoldPauli);
    assert!(out.contains("1.0/3"), "{out}");
}

#[test]
fn malformed_input_never_writes_a_partial_program() {
    for body in [
        "qubit q",
        "qubit q; if (true) { x q;",
        "qubit[0] q;",
        "qubit q; x r;",
        "qubit[3] q; x q[3];",
        "qubit q; cx q,q;",
        "qubit q; rz() q;",
        "qubit q; rz(pi+) q;",
        "qubit[3] a; qubit[2] b; cx a,b;",
        "qubit[2] q; bit c; c = measure q;",
        "qubit q; qubit q;",
        "qubit q; x q[0:0:1];",
        "/*",
        "cal { { }",
        "OPENQASM 3;",
    ] {
        let src = format!("{HEADER}{body}");
        assert!(parse(&src).is_err(), "{body}");
    }
    let tmp = tempfile::tempdir().unwrap();
    let dest = tmp.path().join("out.qasm");
    std::fs::write(&dest, "untouched").unwrap();
    Tzap::new(&["-", "-o", dest.to_str().unwrap()])
        .stdin("OPENQASM 3; qubit q; x q; x q; if(")
        .run()
        .failed("invalid");
    assert_eq!(std::fs::read_to_string(dest).unwrap(), "untouched");
}

#[test]
fn cli_streams_json_and_pbc() {
    let src =
        format!("{HEADER}qubit[2] q; bit b; if(b) {{ h q; h q; }} else {{ swap q[0],q[1]; }}");
    let out = Tzap::new(&[
        "-",
        "--passes",
        "CancelGates",
        "--fixpoint",
        "-q",
        "-o",
        "-",
    ])
    .stdin(&src)
    .run()
    .ok("stream");
    assert!(out.stdout.starts_with(HEADER) && !out.stdout.contains("h q;"));
    let json = Tzap::new(&["-", "--json", "-q", "-O1"])
        .stdin(&src)
        .run()
        .ok("report");
    let j = Json::parse(&json.stdout);
    assert_eq!(j.at("openqasm3/regions").as_usize(), 2);
    assert_eq!(j.at("metrics/input/gates").as_usize(), 5);
    assert_eq!(j.at("metrics/output/gates").as_usize(), 1);
    assert_eq!(j.at("output/gate_set").strings(), ["swap"]);
    for args in [
        &["-", "--to-pbc", "-o", "-"][..],
        &["-", "--passes", "CancelGates,ToPbc", "-o", "-"],
        &["-", "--visualize-pbc", "drawing.svg"],
    ] {
        let failure = Tzap::new(args).stdin(&src).run().failed("PBC");
        assert!(failure.stderr.contains("OpenQASM 3"), "{}", failure.stderr);
    }
}

#[test]
fn no_library_or_physical_renumbering_is_introduced() {
    let src = "OPENQASM 3.1; U(0,0,pi/4) $900000; U(0,0,pi/4) $900000;";
    let p = parse(src).unwrap();
    assert_eq!(p.num_qubits(), 1);
    assert_eq!(p.regions().next().unwrap().num_qubits, 1);
    let out = p
        .optimize(&Options {
            level: Level::O1,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(out.qasm, "OPENQASM 3.1; U(0,0,pi/2) $900000;");
    parse(&out.qasm).unwrap();
}

#[test]
fn calibrated_custom_and_runtime_operations_cannot_be_reinterpreted() {
    let s = "defcal x $0 { play(foo); } x $0; x $0; h $1; h $1;";
    assert_eq!(cancel(s), "defcal x $0 { play(foo); } x $0; x $0; ");
    let s = "qubit q; int i; x q; rz(i ^ 2) q; x q; i+=1; x q;";
    assert_eq!(cancel(s), s);
    let s = "qubit a; qubit[2] b; cx a,b; cx a,b;";
    assert_eq!(parse(s).unwrap().gate_count(), 4);
    assert!(parse("qubit[1] a; qubit[2] b; cx a,b;").is_err());
    assert!(parse("OPENQASM 3; switch(0) { default {} }").is_err());
    assert!(parse("OPENQASM 3.1; qubit q = 0;").is_err());
}

#[test]
fn native_ccz_keeps_equivalent_definitions_and_warns_on_conflicts() {
    for body in [
        "h a; ccx c,b,a; h a;",
        "ctrl(2) @ z a,b,c;",
        "ctrl @ ctrl @ z b,c,a;",
    ] {
        let definition = format!("gate ccz a,b,c {{ {body} }}");
        let src = format!("{HEADER}{definition} qubit[3] q; ccz q[0],q[1],q[2];");
        let p = parse(&src).unwrap();
        assert!(p.gate_set().contains(GateKind::Ccz));
        let result = p
            .optimize(&Options {
                passes: Some(vec![PassName::DecomposeToffoli]),
                ..Options::default()
            })
            .unwrap();
        assert!(result.qasm.contains(&definition));
        assert!(!result.qasm.contains("ccz q[0]"));
    }
    for body in [
        "h a; ccx a,b,c; h a;",
        "h c; ccx a,b,c; h c; gphase(pi);",
        "ctrl(2) @ z b,b,c;",
    ] {
        let src = format!("{HEADER}gate ccz a,b,c {{ {body} }} qubit[3] q; ccz q[0],q[1],q[2];");
        let program = parse(&src).unwrap();
        assert!(program.gate_set().contains(GateKind::Ccz));
        assert!(program.warnings()[0].contains("ccz"));
        assert!(
            program
                .optimize(&Options::default())
                .unwrap()
                .qasm
                .contains("gate ccz a,b,c { ctrl(2) @ z a,b,c; }")
        );
    }
}
