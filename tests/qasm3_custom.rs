//! OpenQASM 3 gate libraries and runtime parameters through the CLI.
#[path = "support/mod.rs"]
mod support;

use std::fs;
use support::Tzap;
use tzap::{circuit::Gate, qasm3::parse};

const HEADER: &str = "OPENQASM 3.1; include \"stdgates.inc\";\n";
const RCCX: &str = "gate rccx a,b,c { h c; t c; cx b,c; tdg c; cx a,c; t c; cx b,c; tdg c; h c; }";

fn run(body: &str, extra: &[&str]) -> String {
    let mut args = vec!["-", "-q", "-o", "-"];
    args.extend_from_slice(extra);
    let src = format!("{HEADER}{body}");
    let text = Tzap::new(&args).stdin(&src).run().ok(body).stdout;
    parse(&text).unwrap();
    text.strip_prefix(HEADER).unwrap().to_owned()
}

#[test]
fn relative_phase_toffoli_is_a_single_ordered_exact_gate() {
    let decl = format!("{RCCX} qubit[3] q; ");
    let call = "rccx q[2],q[0],q[1];";
    let src = format!("{HEADER}{decl}{call}");
    let program = parse(&src).unwrap();
    let region = program.regions().next().unwrap();
    let [Gate::Custom(gate)] = region.gates() else {
        panic!("expected a custom gate")
    };
    assert_eq!(gate.name(), "rccx");
    assert_eq!(gate.operands(), [0, 1, 2]);
    assert_eq!(gate.expand().count(), 9);
    for args in [&["-O3"][..], &["--passes", "SuperOpt"]] {
        assert_eq!(run(&format!("{decl}{call} {call}"), args), decl);
        let different = format!("{decl}{call} rccx q[0],q[2],q[1];");
        assert_ne!(run(&different, args), decl);
    }
    let single = run(
        &format!("{decl}{call}"),
        &["--passes", "CancelGates", "--inline-custom-gates"],
    );
    assert_eq!(single.matches("cx q[").count(), 3);
    assert!(!single.contains("rccx q"));
}

#[test]
fn custom_library_provides_new_representatives_only_in_auto_mode() {
    let src = "gate duo a,b { h a; cx a,b; } qubit[4] q; duo q[0],q[1]; h q[2]; cx q[2],q[3];";
    let out = run(src, &["--passes", "SuperOpt"]);
    assert!(out.ends_with("duo q[2],q[3];"), "{out}");
    assert_eq!(
        run(src, &["--passes", "SuperOpt", "--superopt-gates", "base"]),
        src
    );
    let phase = "gate myt a { p(pi/4) a; } qubit q; myt q; tdg q;";
    assert!(!run(phase, &["-O3"]).contains("myt q;"));
    let identity = "gate noop a { h a; h a; } qubit q; noop q;";
    assert!(!run(identity, &["-O3"]).contains("noop q;"));
}

#[test]
fn unused_formal_wires_still_contribute_to_matrix_cache_keys() {
    let src = "gate three a,b,c { h a; t a; } gate first a,b { h a; } gate second a,b { t a; }
    qubit[8] q; three q[0],q[1],q[2]; first q[3],q[4]; second q[3],q[5];
    first q[6],q[7]; second q[6],q[7];";
    let text = run(src, &["--passes", "SuperOpt"]);
    assert!(
        text.contains("three q[3],q[4],q[5];") || text.contains("three q[3],q[5],q[4];"),
        "{text}"
    );
    assert!(!text.contains("three q[6]"));
}

#[test]
fn inline_is_lexical_transactional_and_handles_unbraced_broadcasts() {
    let decl = "const float k=pi/4; gate pair(a) x1 { rz(a) x1; rz(k) x1; }
gate big(a) a1,b,c,d { pair(a) d; cx b,c; x a1; }
qubit[4] q; ";
    let src = format!("{decl}if(true) big(pi/4) q[0],q[1],q[2],q[3];");
    assert_eq!(run(&src, &["-O3"]), src);
    let out = run(&src, &["-O3", "--inline-custom-gates"]);
    for fragment in ["if(true) { ", "s q[3];", "cx q[1],q[2];", "x q[0];", " }"] {
        assert!(out.contains(fragment), "{out}")
    }
    let doubled = format!("{decl}pair(-pi/4) q;");
    assert_eq!(run(&doubled, &["--inline-custom-gates", "-O3"]), decl);
    let src = "gate opaque1 a { h a; barrier a; h a; } gate foo a { x a; opaque1 a; }
qubit q; foo q; inv @ foo q;";
    assert_eq!(run(src, &["--inline-custom-gates", "-O3"]), src);
    let src =
        "gate half(theta) a { rz(theta/2) a; } const angle[3] beta=pi/4; qubit q; half(beta) q;";
    let out = run(src, &["--inline-custom-gates", "-O3"]);
    assert!(out.contains("rz(((1.0/8.0)*pi)) q;"), "{out}");
}

#[test]
fn builtins_only_and_native_redefinitions() {
    let src = "OPENQASM 3.1; gate foo(a) w { U(a,0,0) w; } qubit q; foo(pi/2) q;";
    let out = Tzap::new(&["-", "-O3", "-q", "--inline-custom-gates", "-o", "-"])
        .stdin(src)
        .run()
        .ok(src)
        .stdout;
    assert!(
        !out.contains("ry(") && !out.contains("foo(pi/2)") && out.contains("U(("),
        "{out}"
    );
    for body in [
        "gate h a { z a; }",
        "gate U(a,b,c) q { }",
        "gate CX a,b { x a; }",
        "gate u1(a) q { x q; }",
        "gate phase(a) q { x q; }",
        "gate cphase(a) q,r { x q; }",
        "gate cu(a,b,c,d) q,r { x q; }",
    ] {
        for header in [HEADER, "OPENQASM 3.0;"] {
            let src = format!("{header}\n{body} qubit q;");
            let run = Tzap::new(&["-", "-q", "-o", "-"])
                .stdin(&src)
                .run()
                .failed(&src);
            assert!(run.stdout.is_empty());
            assert!(run.stderr.contains("standard gate"), "{}", run.stderr);
        }
    }
}

#[test]
fn nonstandard_shortcuts_respect_their_local_definitions() {
    for (definition, call) in [
        ("gate ccz a,b,c { x a; }", "ccz q[0],q[1],q[2];"),
        ("gate cu1(t0) a,b { x a; }", "cu1(pi) q[0],q[1];"),
        ("gate ccz a { x a; }", "ccz q[0];"),
    ] {
        let body = format!("{definition} qubit[3] q; {call}");
        assert_eq!(run(&body, &["-O1"]), body);
        let inline = run(&body, &["-O1", "--inline-custom-gates"]);
        assert!(inline.ends_with("x q[0];"), "{inline}");
        let strict = run(&body, &["-O1", "--to-clifford-t", "--keep-ccx"]);
        assert!(
            !strict.contains("gate ") && strict.ends_with("x q[0];"),
            "{strict}"
        );
    }
    let body =
        "gate ccz a,b,c { x a; } qubit[3] q; ctrl(2) @ z q[0],q[1],q[2]; ccz q[0],q[1],q[2];";
    let strict = run(body, &["-O1", "--to-clifford-t", "--keep-ccx"]);
    assert!(
        strict.ends_with("ctrl(2) @ z q[0],q[1],q[2];\nx q[0];"),
        "{strict}"
    );
    // An opaque use must not fall back to the shortcut, even with --keep-ccx.
    let source =
        format!("{HEADER}gate ccz a,b,c {{ barrier a; x a; }} qubit[3] q; ccz q[0],q[1],q[2];");
    let rejected = Tzap::new(&["-", "--to-clifford-t", "--keep-ccx", "-q", "-o", "-"])
        .stdin(&source)
        .run()
        .failed(&source);
    assert!(rejected.stdout.is_empty() && rejected.stderr.contains("ccz"));
}

#[test]
fn inlining_checks_binary64_after_scaling_in_nested_calls() {
    for gates in [
        "gate amp(a) b { rz(65536*(65536*(65536*(64*a)))) b; }",
        "gate inner(a) b { rz(65536*(65536*(65536*a))) b; } gate amp(a) b { inner(64*a) b; }",
    ] {
        let body = format!("{gates} qubit q; h q; amp(0.1+0.2) q; amp(-0.3) q; h q;");
        assert_eq!(run(&body, &["-O1", "--inline-custom-gates"]), body);
        let source = format!("{HEADER}{body}");
        let rejected = Tzap::new(&["-", "-O1", "--to-clifford-t", "-q", "-o", "-"])
            .stdin(&source)
            .run()
            .failed(&source);
        assert!(rejected.stdout.is_empty() && rejected.stderr.contains("amp"));
    }
    // Exact zero is just below zero in binary64. Wrapping first makes
    // division by two observable.
    let body = "gate half(a) b { rz(a/2) b; } qubit q; half(0.3-0.2-0.1) q;";
    assert_eq!(run(body, &["-O1", "--inline-custom-gates"]), body);
    let body = "gate twice(a) b { rz(a*2) b; } qubit q; twice(pi/4) q;";
    assert!(run(body, &["-O1", "--inline-custom-gates"]).ends_with("s q;"));
}

#[test]
fn nested_file_includes_prioritize_siblings_and_report_cycles_before_output() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let sub = root.join("lib");
    fs::create_dir(&sub).unwrap();
    let src = root.join("main.qasm");
    fs::write(
        &src,
        format!("{HEADER}include \"lib/outer.inc\"; qubit q; outer q;"),
    )
    .unwrap();
    fs::write(
        sub.join("outer.inc"),
        "include \"stdgates.inc\"; include \"inner.inc\"; gate outer a { inner a; }",
    )
    .unwrap();
    fs::write(root.join("inner.inc"), "gate inner a { z a; }").unwrap();
    fs::write(sub.join("inner.inc"), "gate inner a { h a; h a; }").unwrap();
    let out = Tzap::new(&[src.to_str().unwrap(), "-O3", "-q", "-o", "-"])
        .run()
        .ok("relative include")
        .stdout;
    assert_eq!(out.matches("stdgates.inc").count(), 1);
    assert!(out.contains("h a; h a;") && !out.contains("outer q;"));
    let input = format!("{HEADER}include \"outer.inc\"; qubit q; outer q;");
    let run = || {
        Tzap::new(&["-", "-O3", "-I", sub.to_str().unwrap(), "-q", "-o", "-"])
            .stdin(&input)
            .run()
    };
    assert!(!run().ok("search paths").stdout.contains("outer q;"));
    fs::write(sub.join("inner.inc"), "include \"outer.inc\";").unwrap();
    let rejected = run().failed("cyclic include");
    assert!(rejected.stdout.is_empty() && rejected.stderr.contains("cyclic include"));
    fs::write(sub.join("inner.inc"), "gate broken {").unwrap();
    assert!(run().failed("syntax error").stderr.contains("inner.inc"));
}

#[test]
fn phase_passes_fold_symbols_without_sampling_them() {
    for args in [
        &["--passes", "PhaseFoldRand"][..],
        &["--passes", "PhaseFoldPauli"],
        &["-O3"],
    ] {
        for name in ["p", "rz"] {
            let src = format!(
                "input angle[8] θ; qubit q; {name}(θ) q; {name}(θ) q; barrier q; {name}(θ) q; {name}(-θ) q;"
            );
            let out = run(&src, args);
            assert!(
                out.contains("(2*θ)") && out.ends_with("barrier q; "),
                "{out}"
            );
        }
    }
    let src = "input angle a; qubit q; h q; h q; rz(a) q; t q;";
    let out = run(src, &["-O3"]);
    assert!(out.contains("rz(a)") && !out.contains("h q;"), "{out}");
    let src = "input angle a; qubit q; rz(a) q;";
    assert_eq!(run(src, &["-O3", "--decompose-rotations"]), src);
}

#[test]
fn symbolic_values_are_local_to_a_straight_line_run() {
    let src = "angle[8] a; qubit q; bit b; rz(a) q; a = pi/2; rz(-a) q; b = measure q; rz(a) q; if(b) rz(-a) q;";
    assert_eq!(
        run(src, &["-O3"]),
        src.replace("rz(-a) q; b = measure q; rz(a) q;", " b = measure q; ")
    );
    let src = "input float[32] u; input float[32] v; input angle[8] a; qubit[2] q;
rz((u+v)-u) q[0]; rz(-v) q[0]; barrier q;
rz(u) q[1]; rz(v) q[1]; barrier q; rz(a) q[0]; rz(u) q[0];
cu(0,a,-a,0) q[0],q[1];";
    assert_eq!(run(src, &["-O3"]), src);
    let src = "input float[32] u; qubit q; rz(u) q; rz(-u) q;";
    assert!(!run(src, &["-O3"]).contains("rz("));
}

#[test]
fn symbolic_gate_arguments_and_loop_indices_survive_inlining() {
    let decl = "input angle[8] a; gate twice(t0) b { rz(t0) b; rz(t0) b; } qubit[2] q; ";
    let src = format!("{decl}for int i in [0:1] {{ twice(a) q[i]; }}");
    assert_eq!(
        run(&src, &["-O3", "--inline-custom-gates"]),
        format!("{decl}for int i in [0:1] {{ rz(2*a) q[i]; }}")
    );
    let src = "input angle[8] a; qubit q; rx(a) q; rx(a) q; barrier q; ry(a) q; ry(-a) q;";
    assert_eq!(
        run(src, &["-O3"]),
        "input angle[8] a; qubit q; rx(2*a) q; barrier q; "
    );
}

#[test]
fn imported_calibrations_prevent_rewriting_custom_bodies() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(
        dir.path().join("pulse.inc"),
        "defcal x $0 { play(channel, wave); }",
    )
    .unwrap();
    let body = "gate pair a { x a; x a; } pair $0; pair $0;";
    let src = format!("{HEADER}include \"pulse.inc\"; {body}");
    let run = Tzap::new(&[
        "-",
        "-O3",
        "-I",
        dir.path().to_str().unwrap(),
        "--inline-custom-gates",
        "-q",
        "-o",
        "-",
    ])
    .stdin(&src)
    .run()
    .ok(&src);
    assert!(run.stdout.ends_with(body));
}

#[test]
fn formal_angle_wrap_is_observable_under_division_and_control() {
    for operation in [
        "rz((a+a)/2) v;",
        "rz((-a)/2) v;",
        "crz(-a) u,v;",
        "ctrl @ rx(-a) u,v;",
        "cry(a+a) u,v;",
        "rz((a/a)*a) v;",
    ] {
        let source = format!(
            "gate f(a) u,v {{ {operation} }} const angle[8] k=3*pi/2; qubit q; qubit r; h q; h q; f(k) q,r;"
        );
        assert_eq!(
            run(&source, &["-O3", "--inline-custom-gates"]),
            source.replace("h q; h q;", "")
        );
    }
    let source = "gate half(a,b) r { p((a+b)/2) r; } gate wrapped r { half(3*pi/2,3*pi/2) r; } qubit q; wrapped q; s q;";
    assert_eq!(run(source, &["-O3"]), source);
    assert_eq!(run(source, &["-O3", "--inline-custom-gates"]), source);
}

#[test]
fn global_names_respect_explicit_and_inserted_standard_imports() {
    for declaration in [
        "qubit x;",
        "bit h;",
        "const int cx = 1;",
        "qubit q; let z = q;",
        "input float[64] ry;",
        "def phase(int n) {}",
        "extern swap(int);",
    ] {
        for body in [
            format!("include \"stdgates.inc\"; {declaration}"),
            format!("{declaration} include \"stdgates.inc\";"),
        ] {
            let src = format!("OPENQASM 3.1;\n{body}");
            let error = parse(&src).err().expect("conflicting global binding");
            assert!(
                error.contains("line 2") && error.contains("stdgates.inc"),
                "{error}"
            );
        }
        let src = format!("OPENQASM 3.1; {declaration} U(pi,0,pi) $0;");
        parse(&src).unwrap();
        let run = Tzap::new(&["-", "--to-clifford-t", "-q", "-o", "-"])
            .stdin(&src)
            .run()
            .failed(&src);
        assert!(
            run.stdout.is_empty() && run.stderr.contains("stdgates.inc"),
            "{}",
            run.stderr
        );
    }
    // Built-in U is always bound. Local names may still shadow global ones.
    assert!(parse("OPENQASM 3.1; bit U;").is_err());
    let locals = "def f(qubit x) { int U; reset x; } qubit q; if(true) { int s; t q; t q; }";
    assert_eq!(run(locals, &["-O1"]), locals);
}

#[test]
fn gate_declarations_are_global_even_in_opaque_scopes() {
    for body in [
        "box { gate x a { h a; } x $0; }",
        "def f() { gate local a { h a; } }",
        "gate f a { gate x b { h b; } x a; }",
        "if (true) gate local a { h a; }",
        "for int i in [0:1] { gate ccz a,b,c { ctrl(2) @ z a,b,c; } }",
        "duration d = durationof({ gate x a { h a; } x $0; });",
        "box { defcal x $0 { play(ch, wave); } }",
    ] {
        let source = format!("{HEADER}{body}");
        let error = parse(&source).err().expect("nested gate declaration");
        assert!(error.contains("global scope"), "{body}: {error}");
    }
}

#[test]
fn name_conflicts_are_checked_even_in_opaque_scopes() {
    for body in [
        "qubit x; gate h a { U(pi/2,0,pi) a; } h x;",
        "gate h a { U(pi/2,0,pi) a; } qubit x; h x;",
        "gate h a { U(pi/2,0,pi) a; } extern x(int);",
        "gate h a { U(pi/2,0,pi) a; } def x(int n) {}",
        "gate h a,b { ctrl @ U(pi/2,0,pi) a,b; } qubit a; qubit b; box { h a,b; }",
        "gate cu(a,b,c) u,v { } qubit q; qubit r; box { cu(0,0,0) q,r; }",
    ] {
        let source = format!("OPENQASM 3.1; {body}");
        let run = Tzap::new(&["-", "-O3", "-q", "-o", "-"])
            .stdin(&source)
            .run()
            .failed(&source);
        assert!(run.stdout.is_empty());
        assert!(
            run.stderr.contains("conflict") || run.stderr.contains("incompatible"),
            "{}",
            run.stderr
        );
    }
    let source = "OPENQASM 3.1; gate f a { U(pi/2,0,0) a; } qubit q; if(true) { int U; f q; }";
    let run = Tzap::new(&["-", "-O3", "--inline-custom-gates", "-q", "-o", "-"])
        .stdin(source)
        .run()
        .ok(source);
    assert_eq!(run.stdout, source);
}

#[test]
fn include_search_order_preserves_scope_and_repeated_executable_files() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let first = root.join("first");
    let second = root.join("second");
    fs::create_dir(&first).unwrap();
    fs::create_dir(&second).unwrap();
    fs::write(root.join("stdgates.inc"), "invalid local shadow").unwrap();
    fs::write(root.join("decl.inc"), "const uint n = 2;").unwrap();
    fs::write(first.join("decl.inc"), "wrong input directory priority").unwrap();
    fs::write(
        first.join("body file.inc"),
        "\u{feff}x q[n-1]; // no newline",
    )
    .unwrap();
    fs::write(second.join("body file.inc"), "wrong search path priority").unwrap();
    let path = root.join("input.qasm");
    fs::write(
        &path,
        format!(
            "{HEADER}include 'decl.inc'; qubit[n] q;
        include \"body file.inc\"; barrier q; include \"body file.inc\";
        barrier q; t q[0]; t q[0];"
        ),
    )
    .unwrap();
    let run = Tzap::new(&[
        path.to_str().unwrap(),
        "-I",
        first.to_str().unwrap(),
        "--include-path",
        second.to_str().unwrap(),
        "-O3",
        "-o",
        "-",
    ])
    .run()
    .ok("include search");
    assert_eq!(
        run.stderr
            .matches("Note: OpenQASM 3 support is experimental")
            .count(),
        1
    );
    assert_eq!(run.stdout.matches("x q[n-1];").count(), 2, "{}", run.stdout);
    assert!(run.stdout.contains("s q[0];"));
    assert_eq!(parse(&run.stdout).unwrap().num_qubits(), 2);
}

#[test]
fn local_includes_are_rejected_even_in_opaque_scopes() {
    for body in [
        "box { include \"missing.inc\"; }",
        "def f() { include \"missing.inc\"; }",
        "gate f a { include \"missing.inc\"; }",
        "if (true) include \"missing.inc\";",
        "for int i in [0:1] { include \"stdgates.inc\"; }",
        "duration d = durationof({ include \"missing.inc\"; });",
    ] {
        let source = format!("{HEADER}qubit q; {body} h q; h q;");
        let run = Tzap::new(&["-", "-O3", "-o", "-"])
            .stdin(&source)
            .run()
            .failed(body);
        assert!(
            run.stdout.is_empty() && run.stderr.contains("global scope"),
            "{}",
            run.stderr
        );
    }
}

#[test]
fn region_backend_cannot_capture_a_different_custom_definition() {
    let foreign = format!("{HEADER}gate f a {{ x a; }} qubit q; f q;");
    let alternate = parse(&foreign).unwrap();
    let replacement = alternate.regions().next().unwrap();
    for definition in ["", "gate f a { z a; }"] {
        let source = format!("{HEADER}{definition} qubit q; x q;");
        let program = parse(&source).unwrap();
        let result = program.rewrite_regions(|c| {
            assert_eq!(c.to_qasm(), replacement.to_qasm());
            Ok(replacement.clone())
        });
        assert!(result.err().unwrap().contains("custom gate 'f'"));
    }
    assert!(alternate.rewrite_regions(|c| Ok(c.clone())).is_ok());
}

#[test]
fn standalone_export_rejects_runtime_symbols_even_named_pi() {
    for symbol in ["pi", "theta"] {
        let source = format!(
            "{HEADER}def f(float[64] {symbol}, qubit q) {{ rz({symbol}) q; }} qubit w; f(0.0,w);"
        );
        let program = parse(&source).unwrap();
        let region = program.regions().next().unwrap();
        assert!(
            tzap::qasm::try_serialize(region)
                .unwrap_err()
                .contains("symbolic")
        );
    }
}

#[test]
fn callbacks_cannot_emit_controlled_modular_angles_or_unbound_names() {
    let src = format!("{HEADER}input angle[8] theta; qubit c; qubit q; h c; rz(theta) q;");
    let program = parse(&src).unwrap();
    let result = program.rewrite_regions(|region| {
        let mut out = region.clone();
        let a = region.gates()[1].angle().unwrap();
        for theta in [a.clone(), a.checked_neg().unwrap()] {
            out.apply(Gate::crz {
                theta,
                control: 0,
                target: 1,
            });
        }
        Ok(out)
    });
    assert!(result.err().unwrap().contains("controlled symbolic"));
    let missing = tzap::angle::AngleContext::default()
        .symbol("missing")
        .unwrap();
    for a in [missing.clone(), missing.checked_neg().unwrap()] {
        let result = program.rewrite_regions(|region| {
            let mut out = region.clone();
            out.apply(Gate::rz(a.clone(), 1));
            Ok(out)
        });
        assert!(result.err().unwrap().contains("unbound"));
    }

    let src = format!("{HEADER}input float[64] theta; qubit q; rz(theta) q;");
    let result = parse(&src)
        .unwrap()
        .rewrite_regions(|region| {
            let mut out = region.clone();
            let a = region.gates()[0].angle().unwrap();
            out.apply(Gate::rz(a.checked_neg().unwrap(), 0));
            Ok(out)
        })
        .unwrap();
    assert!(result.qasm.contains("rz(-theta)"), "{}", result.qasm);
}

#[test]
fn strict_output_checks_operands_in_protected_scopes() {
    let opts = tzap::optimize::Options {
        to_clifford_t: true,
        ..Default::default()
    };
    for call in ["x q[2];", "t missing;", "z c;", "cx q[0],a;", "cx q,r;"] {
        for body in [
            format!("box {{ {call} }}"),
            format!("@preserve\n{call}"),
            format!("@preserve\nif (true) {{ {call} }}"),
        ] {
            let src = format!("{HEADER}qubit[2] q; qubit[1] r; bit c; let a = q[0]; {body}");
            assert!(parse(&src).unwrap().optimize(&opts).is_err(), "{src}");
        }
    }
    let src = format!("{HEADER}qubit[2] q; box {{ let a = q[0]; cx a,q[1]; }}");
    let output = parse(&src).unwrap().optimize(&opts).unwrap();
    assert!(output.qasm.contains("cx a,q[1]"));
}
