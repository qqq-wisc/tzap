//! Full-program OpenQASM 2.0 tests use the actual O3 CLI and reparse its output.
#[path = "support/mod.rs"]
mod support;
use std::{fs, path::PathBuf};
use support::{Json, Tzap};
use tzap::{
    qasm::{parse, parse_program},
    qasm3::is_qasm3,
};

const HEADER: &str = "OPENQASM 2.0; include \"qelib1.inc\"; qreg q[3]; creg c[3]; ";

fn o3(source: &str) -> String {
    let out = Tzap::new(&["-", "-O3", "-q", "-o", "-"])
        .stdin(source)
        .run()
        .ok(source)
        .stdout;
    assert!(!is_qasm3(&out), "{out}");
    parse_program(&out).unwrap_or_else(|e| panic!("{e}: {out}"));
    out
}

#[test]
fn equality_groups_only_adjacent_unitaries_on_the_same_register_and_value() {
    let source = format!(
        "{HEADER}creg d[3]; if(c==1) t q; if ( c == 1 ) t q;
        if(c==0) x q; if(c==1) x q; if(d==1) x q;
        if(d==1) measure q -> d; if(d==1) x q; if(d==1) reset q;
        if(d==1) x q; x q;"
    );
    let out = o3(&source);
    assert_eq!(out.matches("if(c==1) s q[").count(), 3, "{out}");
    assert!(out.contains("if(c==0) x q; if(c==1) x q; if(d==1) x q;"));
    assert!(out.contains("if(d==1) measure q -> d; if(d==1) x q; if(d==1) reset q;"));
    assert_eq!(out.matches("x q;").count(), 6);
    let run = Tzap::new(&["-", "--json", "-O3"])
        .stdin(&source)
        .run()
        .ok(&source);
    assert_eq!(
        Json::parse(&run.stdout).at("openqasm2/regions").as_usize(),
        7
    );
}

#[test]
fn declarations_and_barriers_split_blocks_and_keep_their_source() {
    for prefix in ["", "OPENQASM 2.0; "] {
        let s = format!(
            "{prefix}qreg bit[2]; h bit; barrier bit; h bit; qreg r[1]; h bit; creg m[2]; barrier r, bit[1]; h bit; h bit; measure bit -> m; reset bit;"
        );
        assert!(parse(&s).is_err());
        assert_eq!(o3(&s), s.replace("h bit; h bit;", ""));
    }
}

#[test]
fn headerless_feedback_stays_real_valued_and_guarded_writes_are_atomic() {
    let body = "qreg q[2]; creg c[2]; if(c==0) x q; rz(1/2) q; rz(1/2) q; if(c==0) measure q -> c;";
    for prefix in ["", "OPENQASM 2.0; ", "\u{feff}// 3.1\n"] {
        let src = format!("{prefix}{body}");
        assert!(!is_qasm3(&src));
        let out = o3(&src);
        assert!(out.contains("if(c==0) measure q -> c;"));
        assert_eq!(out.matches("U(0,0,1)").count(), 2, "{out}");
        assert!(o3(&out).contains("if(c==0) x q;"));
    }
}

#[test]
fn guarded_u_rewrites_are_stable_without_a_library() {
    let header = "OPENQASM 2.0; qreg q[1]; creg c[1]; ";
    let src = format!("{header}if(c==0) U(0,0,pi/4) q[0]; if(c==0) U(0,0,pi/4) q[0];");
    let run = |src: &str| {
        Tzap::new(&["-", "-O1", "-q", "-o", "-"])
            .stdin(src)
            .run()
            .ok(src)
            .stdout
    };
    let out = run(&src);
    assert_eq!(out, format!("{header}if(c==0) U(0,0,pi/2) q[0];"));
    assert_eq!(parse_program(&src).unwrap().gate_count(), 2);
    assert_eq!(parse_program(&out).unwrap().gate_count(), 1);
    assert_eq!(run(&out), out);
    let measured =
        format!("{header}if(c==0) U(0,0,pi/4) q[0]; measure q -> c; if(c==0) U(0,0,pi/4) q[0];");
    let measured = run(&measured);
    assert_eq!(measured.matches("if(c==0)").count(), 2);
    assert!(measured.contains("measure q -> c;"));
    assert_eq!(run(&measured), measured);
}

#[test]
fn program_euler_expansion_omits_only_proven_zero_terms() {
    for (op, expected) in [
        ("U(0,0,0)", 0),
        ("U(0,pi-pi,pi/7)", 1),
        ("U(0,pi,1e-23)", 2),
        ("u2(0,0)", 1),
        ("u3(pi/3,0,pi/7)", 2),
        ("wrapper(pi/7)", 1),
    ] {
        let src = format!(
            "{HEADER}gate inner(a) r {{ U(0,0,a) r; }} gate wrapper(a) r {{ inner(a) r; }}
            if(c==0) {op} q;"
        );
        assert_eq!(
            parse_program(&src).unwrap().gate_count(),
            3 * expected,
            "{op}"
        );
    }
}

#[test]
fn barriers_and_opaque_calls_in_nested_definitions_are_transitive_fences() {
    for (decl, body) in [
        ("opaque pulse(t) a;", "pulse(pi) a;"),
        ("", "barrier a,b;"),
        ("", "cu3(pi/3,0,pi) a,b;"),
    ] {
        let source = format!(
            "{HEADER}{decl} gate inner a,b {{ h a; {body} h a; }} gate wrapper a,b {{ inner b,a; }} h q; wrapper q[0],q[1]; h q; if(c==2) wrapper q[0],q[1]; h q; barrier q; x q; x q;"
        );
        assert_eq!(o3(&source), source.replace("x q; x q;", ""));
    }
}

#[test]
fn local_native_spellings_are_resolved_before_emitting_replacements() {
    let s = "OPENQASM 2.0; opaque x a; gate foo a { U(pi,0,pi) a; } qreg q[1]; x q; x q; barrier q; foo q; U(0,0,pi) q; U(0,0,pi) q;";
    let out = o3(s);
    assert!(
        out.contains("x q; x q; barrier q; U(") && !out.contains("foo q;"),
        "{out}"
    );
    let s = format!("{HEADER}gate swap a,b {{ x a; }} swap q[0],q[1]; x q[0];");
    assert!(!o3(&s).contains("swap q[0]"));
}

#[test]
fn standard_gate_definitions_are_rejected_with_or_without_an_include() {
    for prefix in ["", "include \"qelib1.inc\"; "] {
        for def in [
            "gate h a { U(pi,0,pi) a; }",
            "gate cu3(a,b,c) r,t { CX r,t; }",
        ] {
            let src = format!("OPENQASM 2.0; {prefix}{def} qreg q[2];");
            assert!(parse(&src).is_err());
            assert!(parse_program(&src).is_err());
            let run = Tzap::new(&["-", "-q", "-o", "-"])
                .stdin(&src)
                .run()
                .failed(&src);
            assert!(run.stdout.is_empty() && run.stderr.contains("conflicting gate name"));
        }
    }
}

#[test]
fn explicit_and_inserted_libraries_must_not_conflict_with_registers() {
    let dir = tempfile::tempdir().unwrap();
    let dst = dir.path().join("out.qasm");
    fs::write(&dst, "saved").unwrap();
    for src in [
        "OPENQASM 2.0; include \"qelib1.inc\"; qreg x[1];",
        "OPENQASM 2.0; creg t[1]; include \"qelib1.inc\";",
        "OPENQASM 2.0; gate foo a { U(pi,0,pi) a; } qreg x[1]; barrier x; foo x[0];",
        "OPENQASM 2.0; qreg q[1]; creg x[1]; U(pi,0,pi) q[0]; measure q[0] -> x[0];",
    ] {
        assert_eq!(parse_program(src).is_err(), src.contains("include"));
        let run = Tzap::new(&["-", "-O1", "--to-clifford-t", "-o", dst.to_str().unwrap()])
            .stdin(src)
            .run()
            .failed(src);
        assert!(
            run.stderr.contains("conflicts with qelib1.inc"),
            "{}",
            run.stderr
        );
        assert_eq!(fs::read_to_string(&dst).unwrap(), "saved");
    }
    // Measurement-only programs do not need a library.
    let src = "OPENQASM 2.0; qreg x[1]; creg z[1]; measure x -> z;";
    let run = Tzap::new(&["-", "-q", "--to-clifford-t", "-o", "-"])
        .stdin(src)
        .run()
        .ok(src);
    assert_eq!(run.stdout, src);
}

#[test]
fn reports_count_each_guarded_statement_emitted_for_a_native_gate() {
    let dir = tempfile::tempdir().unwrap();
    let dst = dir.path().join("out.qasm");
    for (body, options, expected) in [
        (
            "ccz",
            &["--to-clifford-t", "--keep-ccx"][..],
            &["h", "ccx"][..],
        ),
        ("cswap", &[][..], &["cx", "ccx"][..]),
    ] {
        let src =
            format!("{HEADER}if(c==1) x q[0]; if(c==1) x q[0]; if(c==1) {body} q[0],q[1],q[2];");
        let mut args = vec!["-", "-q", "-O1", "--json", "-o", dst.to_str().unwrap()];
        args.extend_from_slice(options);
        let run = Tzap::new(&args).stdin(&src).run().ok(&src);
        let report = Json::parse(&run.stdout);
        let out = fs::read_to_string(&dst).unwrap();
        assert_eq!(out.matches("if(c==1)").count(), 3, "{out}");
        assert_eq!(parse_program(&out).unwrap().gate_count(), 3);
        assert_eq!(report.at("output/gate_set").strings(), expected);
        assert_eq!(report.at("metrics/output/gates").as_usize(), 3);
        assert_eq!(report.at("metrics/output/depth").as_usize(), 3);
    }
}

#[test]
fn every_generated_statement_keeps_the_guard_and_source_wire_identity() {
    let src = format!("{HEADER}qreg r[2]; if(c==3) h r; if(c==3) h r; if(c==3) swap r[1],q[2];");
    let out = o3(&src);
    assert_eq!(out.matches("if(c==3) cx ").count(), 3, "{out}");
    assert!(
        out.contains("cx r[1],q[2];") && out.contains("cx q[2],r[1];"),
        "{out}"
    );
    let s = format!("{HEADER}if(c==2) ccx q[1],q[2],q[0];");
    let out = Tzap::new(&["-", "-q", "--decompose-ccx", "-o", "-"])
        .stdin(&s)
        .run()
        .ok(&s)
        .stdout;
    let body = out.strip_prefix(HEADER).unwrap();
    assert!(body.lines().count() > 1);
    assert!(
        body.lines().all(|l| l.trim().starts_with("if(c==2) ")),
        "{out}"
    );
}

#[test]
fn guard_values_are_not_limited_to_host_integers() {
    let s =
        "OPENQASM 2.0; qreg q[1]; creg b[130]; if(b==340282366920938463463374607431768211456) h q;";
    assert_eq!(o3(s), s);
}

#[test]
fn preserve_unproved_domains_without_removing_a_partial_gate_body() {
    let s = format!(
        "{HEADER}gate f(t) a {{ x a; rz(1/sin(t)) a; }} h q; h q; f(exp(10)) q; h q; h q; rz(1/sin(exp(10))) q; x q; x q;"
    );
    assert_eq!(o3(&s), s.replace("h q; h q;", "").replace("x q; x q;", ""));
}

#[test]
fn nested_includes_use_relative_paths_and_preserve_opaque_declarations() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    fs::create_dir(root.join("nested")).unwrap();
    fs::write(root.join("nested/pulse.inc"), "opaque pulse(t) a;").unwrap();
    fs::write(
        root.join("nested/g.inc"),
        "include \"pulse.inc\"; gate f a { pulse(pi) a; }",
    )
    .unwrap();
    for header in ["OPENQASM 2.0; ", ""] {
        let s = format!(
            "{header}include \"nested/g.inc\"; qreg q[1]; creg c[1]; if(c==0) f q; h q; h q; rz(1/2) q;"
        );
        let out = Tzap::new(&["-", "-q", "-O3", "-I", root.to_str().unwrap(), "-o", "-"])
            .stdin(&s)
            .run()
            .ok(&s)
            .stdout;
        assert!(
            out.contains("opaque pulse(t) a;")
                && out.contains("if(c==0) f q;")
                && !out.contains("h q;"),
            "{out}"
        );
        assert!(!out.contains("include"));
        parse_program(&out).unwrap();
    }
    fs::write(root.join("nested/pulse.inc"), "include \"g.inc\";").unwrap();
    let file = root.join("test.qasm");
    fs::write(&file, "OPENQASM 2.0; include \"nested/g.inc\";").unwrap();
    assert!(
        Tzap::new(&[file.to_str().unwrap()])
            .run()
            .failed("cycle")
            .stderr
            .contains("cyclic include")
    );
}

#[test]
fn invalid_statements_never_write_output() {
    for body in [
        "creg q[1]; if(q==0) x q;",
        "if(c==00) x q;",
        "OPENQASM 2.0;",
        "opaque f(a) r; f(1/0) q;",
        "gate ff(theta) a { barrier a; rz(theta/0) a; } ff(1) q;",
        "barrier q; rz(1/sin(exp(10))+1/0) q;",
        "barrier q; crz(1/sin(exp(10))) q[0],q[0];",
        "barrier q; u3(1/sin(exp(10)),1/0,0) q;",
        "if(q==1) x q;",
        "if(c[0]==1) x q;",
        "if(c=1) x q;",
        "if(c==-1) x q;",
        "if(c==1) if(c==1) x q;",
        "if(c==1) barrier q;",
        "if(c==1) qreg r[2];",
        "if(c==1) measure q -> c[0];",
        "if(c==1) reset q[3];",
        "if(c==1) { x q; }",
        "barrier;",
        "barrier c;",
        "barrier q[3];",
        "gate f a { barrier b; }",
        "gate f a { barrier a[0]; }",
        "gate f a { if(c==1) x a; }",
        "opaque x a;",
        "opaque f(a) a;",
        "opaque f a,b; f q[0],q[0];",
        "opaque f(t) a; f q;",
        "opaque f a; f c;",
        "opaque f a { h a; }",
        "cu3(0,1) q[0],q[1];",
        "include \"stdgates.inc\";",
        "include \"missing-file.inc\";",
        "if(c==0) rz(1/sin(exp(10))+bad) q;",
        "if(c==0) rz(1/0) q;",
    ] {
        let s = format!("{HEADER}{body}");
        let run = Tzap::new(&["-", "-O3", "-o", "-"])
            .stdin(&s)
            .run()
            .failed(body);
        assert!(
            run.stdout.is_empty() && !run.stderr.contains("panicked"),
            "{body}"
        );
    }
}

#[test]
#[ignore = "requires OpenQASM tag 2.0 in TZAP_OPENQASM_20"]
fn upstream_20() {
    let Some(root) = std::env::var_os("TZAP_OPENQASM_20") else {
        eprintln!("Skipping upstream examples. Set TZAP_OPENQASM_20 to a release checkout.");
        return;
    };
    let dir = PathBuf::from(root).join("examples");
    let mut totals = (0, 0);
    for f in fs::read_dir(dir).unwrap() {
        let path = f.unwrap().path();
        if path.extension().is_none_or(|s| s != "qasm") {
            continue;
        }
        let s = fs::read_to_string(&path).unwrap();
        if path
            .file_name()
            .unwrap()
            .to_str()
            .unwrap()
            .starts_with("invalid_")
        {
            Tzap::new(&["-", "-O3"]).stdin(&s).run().failed(&s);
            totals.1 += 1;
        } else {
            o3(&o3(&s));
            totals.0 += 1;
        }
    }
    assert_eq!(totals, (13, 2));
}

#[test]
fn comment_text_cannot_change_the_dialect_or_expose_a_false_block_comment() {
    for prefix in ["// include\n", "include \"ext.inc\"; ", "/* include */"] {
        for body in [
            "if(c==0) ctrl @ U(pi,0,pi) q[0],q[1];",
            "measure q;",
            "if(c==0) rz(2**3) q;",
        ] {
            assert!(
                is_qasm3(&format!("{prefix}qreg q[2]; creg c[1]; {body}")),
                "{prefix}{body}"
            );
        }
    }
    let s =
        "OPENQASM 2.0; qreg q[1]; barrier q; U(0,0, // text\r\n /* hidden */\n pi) q; U(0,0,pi) q;";
    let out = o3(s);
    assert!(
        out.contains("// text") && out.contains("/* hidden */"),
        "{out}"
    );
    let s = "OPENQASM 2.0; qreg q[1]; gate f a { barrier a,a; } f q;";
    assert_eq!(o3(s), s);
}

#[test]
fn named_cregs_keep_order_width_and_targets_across_folds() {
    let prefix =
        "OPENQASM 2.0; include \"qelib1.inc\"; qreg data[2]; creg first[3]; creg second[2]; ";
    let core = "t data[0]; measure data -> second; t data[0]; x data[1]; measure data[0] -> first[2]; x data[1];";
    for suffix in [
        "",
        " if(second==1) measure data -> second; if(second==1) x data[1];",
    ] {
        let source = format!("{prefix}{core}{suffix}");
        let out = o3(&source);
        // The flat writer expands a broadcast into individual measurements.
        // The program writer retains the original guarded and unguarded statements.
        let measured = if suffix.is_empty() {
            "measure data[0] -> second[0]; measure data[1] -> second[1];"
        } else {
            "measure data -> second;"
        };
        let expected =
            format!("{prefix} {measured} s data[0]; measure data[0] -> first[2]; {suffix}");
        assert_eq!(
            out.split_whitespace().collect::<Vec<_>>(),
            expected.split_whitespace().collect::<Vec<_>>()
        );
        let p = parse_program(&source).unwrap();
        let c = p.regions().next().unwrap();
        assert_eq!((c.num_cbits(), c.gates().len()), (3, 7));
    }
}

#[test]
fn nested_libraries_share_the_builtin_qelib_once() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    fs::write(root.join("qelib1.inc"), "invalid local shadow").unwrap();
    fs::write(
        root.join("pair.inc"),
        "include \"qelib1.inc\"; gate pair a { h a; h a; }",
    )
    .unwrap();
    let path = root.join("main.qasm");
    fs::write(
        &path,
        "OPENQASM 2.0; include \"qelib1.inc\"; include \"pair.inc\"; qreg q[1]; pair q;",
    )
    .unwrap();
    let run = Tzap::new(&[path.to_str().unwrap(), "-O3", "-o", "-"])
        .run()
        .ok("nested qelib1.inc");
    assert!(!run.stderr.contains("experimental"));
    assert_eq!(run.stdout.matches("qelib1.inc").count(), 1);
    assert!(!run.stdout.contains("pair q;"), "{}", run.stdout);
    parse_program(&run.stdout).unwrap();
}

#[test]
fn large_distributed_angle_remains_readable_in_both_writers() {
    let expr = "(sin(1)+sin(2))*1.0000000000000002^1100";
    for prefix in ["", "barrier q; h q[0]; h q[0];"] {
        let source =
            format!(r#"OPENQASM 2.0; include "qelib1.inc"; qreg q[1]; {prefix} rz({expr}) q[0];"#);
        let args = ["-", "-O1", "-o", "-", "-q"];
        let text = Tzap::new(&args).stdin(&source).run().ok("first run").stdout;
        let again = Tzap::new(&args).stdin(&text).run().ok("reparse").stdout;
        assert_eq!(again, text);
        assert!(text.contains("rz("));
    }
}

#[test]
fn unchanged_builtin_text_reports_its_original_gate_set() {
    use tzap::optimize::{Level, Options};
    let src = "OPENQASM 2.0; qreg q[1]; barrier q; U(pi/2,0,pi) q[0];";
    let program = parse_program(src).unwrap();
    let output = program
        .optimize(&Options {
            level: Level::O1,
            decompose_rotations: true,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(output.qasm, src);
    assert_eq!(output.gate_set, program.gate_set());
    assert_eq!(output.report.output.gates, 2);
}

#[test]
fn comment_terminators_must_be_unambiguous() {
    for end in ["\n", "\r\n"] {
        let src = format!("{HEADER}x q[0]; // note{end}x q[0];\n");
        assert_eq!(parse(&src).unwrap().gates().len(), 2);
        parse_program(&src).unwrap();
    }
    let src = format!("{HEADER}x q[0]; // note\rx q[0];\n");
    assert!(parse(&src).is_err());
    assert!(parse_program(&src).is_err());
}

#[test]
fn reject_ambiguous_operands_and_shadowed_forward_references() {
    for stmt in [
        "reset q[0],q[1];",
        "x q[00];",
        "measure q[0],q[1] -> c[0],c[1];",
    ] {
        let src = format!("{HEADER}{stmt}");
        assert!(parse(&src).is_err(), "{src}");
        assert!(parse_program(&src).is_err(), "{src}");
    }
    for definition in ["gate swap a,b { x a; }", "opaque swap a,b;"] {
        let src = format!("{HEADER}gate f a,b {{ swap a,b; }} {definition} f q[0],q[1];");
        assert!(parse_program(&src).is_err(), "{src}");
    }
}
