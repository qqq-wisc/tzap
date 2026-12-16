//! Version selection must preserve the legacy parser, serializer and errors.
#[path = "support/mod.rs"]
mod support;
use support::{Json, Tzap};
use tzap::{
    circuit::Circuit,
    optimize::{Options, PassName, optimize},
    qasm3::{is_qasm3, parse},
};

fn cancel() -> Options {
    Options {
        passes: Some(vec![PassName::CancelGates]),
        ..Default::default()
    }
}

fn cli(source: &str) -> support::Run {
    Tzap::new(&["-", "-q", "--passes", "CancelGates", "-o", "-"])
        .stdin(source)
        .run()
}

#[test]
fn headerless_legacy_names_remain_legal_in_registers_and_gates() {
    for name in [
        "bit", "qubit", "ctrl", "angle", "delay", "duration", "for", "while", "pow", "int",
        "input", "output", "switch", "def", "array", "box", "end", "const",
    ] {
        let src = format!("qreg {name}[2]; creg m[2]; h {name}; measure {name} -> m;");
        assert!(Circuit::from_qasm(&src).is_ok(), "{src}");
        assert!(!is_qasm3(&src), "{src}");
    }
    for s in [
        "qreg q[2]; gate box(angle) a { rz(angle/2) a; } box(pi) q;",
        "include \"qelib1.inc\"; qreg q[1]; /* $0 */ rz(1/2) q; // qubit x;",
        "qreg q[3]; u3(pi,0,pi) q; crx(1/3) q[2],q[1]; cswap q[2],q[1],q[0];",
    ] {
        let expected = optimize(&Circuit::from_qasm(s).unwrap(), &cancel())
            .unwrap()
            .0
            .to_qasm();
        for source in [s.to_owned(), format!("// OPENQASM 3.1;\nOPENQASM 2.0; {s}")] {
            assert_eq!(cli(&source).ok(&source).stdout, expected, "{source}");
        }
    }
}

#[test]
fn explicit_versions_and_parser_errors_are_never_reinterpreted() {
    for body in ["qubit a;", "x q[1];", "unknown q;"] {
        let src = format!("OPENQASM 2.0; qreg q[1]; creg c[1]; {body}");
        let error = Circuit::from_qasm(&src).unwrap_err();
        let run = cli(&src).failed(&src);
        assert!(
            run.stdout.is_empty() && run.stderr.contains(&error),
            "{}",
            run.stderr
        );
    }
    for src in [
        "OPENQASM 3.0; {}",
        "OPENQASM 3.2;",
        "OPENQASM 4.0;",
        "OPENQASM 3.1; qubit q; x q[2];",
    ] {
        assert!(cli(src).failed(src).stdout.is_empty());
    }
}

#[test]
fn same_spelling_has_different_division_semantics_by_version() {
    let body = "qreg q[1]; rz(1/2) q[0];";
    for version in ["", "OPENQASM 2.0; "] {
        let src = format!("{version}{body}");
        let flat = Circuit::from_qasm(&cli(&src).ok(&src).stdout).unwrap();
        assert_eq!(flat.gates()[0].angle().unwrap().to_f64_exact(), Some(0.5));
    }
    for version in ["3", "3.0", "3.1"] {
        let src = format!("OPENQASM {version}; {body}");
        let program = parse(&src).unwrap();
        assert!(
            program.regions().next().unwrap().gates()[0]
                .angle()
                .unwrap()
                .is_zero()
        );
        assert!(
            cli(&src)
                .ok(&src)
                .stdout
                .starts_with(&format!("OPENQASM {version};"))
        );
    }
}

#[test]
fn source_context_controls_whether_gates_can_be_reemitted() {
    let header = "OPENQASM 3.1; include \"stdgates.inc\"; ";
    for body in [
        "qubit q; const float a=pi/4; if (true) { float pi=0.0; h q; h q; rx(a) q; }",
        "def f(qubit q) { h q; h q; } qubit r; duration span = durationof({ f(r); });",
    ] {
        let src = format!("{header}{body}");
        assert_eq!(parse(&src).unwrap().optimize(&cancel()).unwrap().qasm, src);
    }
    let src = format!("{header}/* durationof */ def f(qubit q) {{ h q; h q; }}");
    assert_eq!(
        parse(&src).unwrap().optimize(&cancel()).unwrap().qasm,
        src.replace("h q; h q;", "")
    );
}

#[test]
fn serialized_coefficients_remain_native_and_exact_after_reparsing() {
    for expr in [
        "1e-30",
        "1e20",
        "pi/7+0.1",
        "-2.0/9",
        "1e-21*pi",
        "0.5*pi-1e-24",
    ] {
        let s = format!("OPENQASM 3.1; include \"stdgates.inc\"; qubit q; h q; h q; rx({expr}) q;");
        let before = parse(&s).unwrap();
        let out = before.optimize(&cancel()).unwrap().qasm;
        assert!(!out.contains("h q"), "{out}");
        let after = parse(&out).unwrap();
        assert_eq!(after.gate_count(), 1, "{out}");
        assert_eq!(
            &before.regions().next().unwrap().gates()[2..],
            after.regions().next().unwrap().gates(),
            "{out}"
        );
    }
}

#[test]
fn unprintable_denominator_keeps_the_entire_original_run() {
    let s =
        "OPENQASM 3.1; qubit q; x q; x q; reset q; h q; h q; z q; rx(1e-320) q; reset q; x q; x q;";
    let out = parse(s).unwrap().optimize(&cancel()).unwrap();
    assert_eq!(out.qasm, s.replace("x q; x q;", ""));
    assert_eq!(out.report.output.gates, 6);
}

#[test]
fn unresolved_includes_fail_before_any_output() {
    let tmp = tempfile::tempdir().unwrap();
    let dest = tmp.path().join("out.qasm");
    std::fs::write(&dest, "untouched").unwrap();
    for source in [
        "OPENQASM 3.0;\ninclude 'hardware.inc';\nqubit q; h q; h q;",
        "OPENQASM 3.1; include \"stdgates.inc\"; qubit q; h q; h q;\ninclude \"hardware.inc\";",
        "qubit q;\ninclude \"hardware.inc\";",
    ] {
        let err = parse(source).err().expect("unresolved include");
        assert!(
            err.contains("line 2: unresolved include 'hardware.inc'"),
            "{err}"
        );
        assert!(
            err.contains("stdgates.inc") && err.contains("Inline"),
            "{err}"
        );
        let run = cli(source).failed(source);
        assert!(run.stdout.is_empty() && run.stderr.contains(&err));
        let run = Tzap::new(&["-", "--json", "-o", dest.to_str().unwrap()])
            .stdin(source)
            .run()
            .failed(source);
        assert!(run.stdout.is_empty() && run.stderr.contains(&err));
        assert_eq!(std::fs::read_to_string(&dest).unwrap(), "untouched");
    }
}

#[test]
fn unresolved_width_is_not_zero_and_does_not_disable_independent_regions() {
    let src = "OPENQASM 3.1; include \"stdgates.inc\";
const uint[8] n = 1 << 2; qubit[n] data; qubit anc;
h anc; h anc; x data; x data; h data[0]; h data[0]; z anc; z anc;";
    let p = parse(src).unwrap();
    assert!(p.has_unresolved_widths());
    assert_eq!(p.num_qubits(), 1);
    assert_eq!(p.regions().len(), 2);
    let out = p.optimize(&cancel()).unwrap();
    assert_eq!(
        out.qasm,
        src.replace("h anc; h anc;", "")
            .replace("z anc; z anc;", "")
    );
    for (src, expected) in [
        (src.to_owned(), None),
        (src.replace("1 << 2", "4"), Some(5)),
    ] {
        let run = Tzap::new(&["-", "--json", "-O1"])
            .stdin(&src)
            .run()
            .ok(&src);
        let json = Json::parse(&run.stdout);
        let count = json.at("input/qubits");
        match expected {
            None => {
                assert!(count.is_null());
                assert!(run.stderr.contains("unknown qubit count"), "{}", run.stderr);
            }
            Some(n) => assert_eq!(count.as_usize(), n),
        }
    }
}

#[test]
fn removing_the_last_version_marker_keeps_integer_division_on_reentry() {
    for bom in ["", "\u{feff}"] {
        let s = format!("{bom}qreg q[1]; pow(2) @ U(0,0,pi) q[0]; barrier q; U(1/2,0,0.25) q[0];");
        let out = Tzap::new(&["-", "-q", "-O1", "-o", "-"])
            .stdin(&s)
            .run()
            .ok(&s)
            .stdout;
        assert!(out.starts_with(&format!("{bom}OPENQASM 3.1;")), "{out}");
        assert!(out.contains("U(1/2,0,0.25)"));
        assert_eq!(cli(&out).ok(&out).stdout, out);
    }
}

#[test]
fn experimental_note_follows_the_input_dialect_and_stays_off_stdout() {
    let note = "Note: OpenQASM 3 support is experimental";
    for (source, expected) in [
        ("OPENQASM 3; qubit q;", 1),
        ("OPENQASM 3.0; qubit q;", 1),
        ("OPENQASM 3.1; qreg q[1];", 1),
        ("qubit q;", 1),
        ("// OPENQASM 3.1;\nOPENQASM 2.0; qreg q[1];", 0),
        ("qreg qubit[1];", 0),
    ] {
        for args in [&["-", "-O1", "--json"][..], &["-", "-O1", "-o", "-"]] {
            let run = Tzap::new(args).stdin(source).run().ok(source);
            assert_eq!(
                run.stderr.lines().filter(|&s| s == note).count(),
                expected,
                "{source}"
            );
            assert!(!run.stdout.contains(note));
            if args.contains(&"--json") {
                Json::parse(&run.stdout);
            }
        }
        assert!(cli(source).ok(source).stderr.is_empty());
    }
}
