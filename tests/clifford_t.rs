//! Exercise actual output text through the CLI and both OpenQASM frontends.
#[path = "support/mod.rs"]
mod support;

use std::fs;
use support::{Json, Tzap};
use tzap::{
    circuit::{GateKind, GateSet},
    super_opt::BASE_GATE_SET,
};

const HEADER: &str = "OPENQASM 3.1; include \"stdgates.inc\";\n";

fn run(src: &str, options: &[&str]) -> String {
    let mut args = vec!["-", "-o", "-", "-q", "--superopt-murm-entries", "512"];
    args.extend_from_slice(options);
    Tzap::new(&args).stdin(src).run().ok(src).stdout
}

fn check(src: &str, keep: bool) -> GateSet {
    let mut allowed =
        BASE_GATE_SET.union(GateSet::from_kinds([GateKind::Measure, GateKind::Reset]));
    if keep {
        allowed.insert(GateKind::Ccx);
        allowed.insert(GateKind::Ccz);
    }
    let set = if src.contains("OPENQASM 2.0") {
        tzap::qasm::parse_program(src).unwrap().gate_set()
    } else {
        tzap::qasm3::parse(src).unwrap().gate_set()
    };
    assert!(set.is_subset(allowed), "{set}: {src}");
    assert!(!src.contains("gate "), "{src}");
    set
}

#[test]
fn all_native_gates_under_presets_and_explicit_pipelines() {
    let src = format!(
        "{HEADER}gate custom1 a {{ h a; t a; }} qubit[3] q; bit answer;
        h q[0]; x q[1]; y q[2]; z q[0]; sx q[1]; s q[2]; sdg q[0]; t q[1]; tdg q[2];
        p(pi/4) q[0]; rx(pi/4) q[1]; ry(pi/4) q[0]; rz(-pi/4) q[2];
        cx q[1],q[0]; cy q[2],q[1]; cz q[1],q[0]; ch q[2],q[1]; swap q[1],q[2];
        cp(pi/2) q[0],q[1]; crx(pi/2) q[1],q[2]; cry(pi) q[1],q[0]; crz(-pi/2) q[2],q[1];
        custom1 q[1]; barrier q; ccx q[2],q[0],q[1]; barrier q;
        ctrl(2) @ z q[1],q[0],q[2]; barrier q; cswap q[2],q[1],q[0];
        answer = measure q[2]; reset q[0];"
    );
    assert_eq!(
        tzap::qasm3::parse(&src).unwrap().gate_set().iter().count(),
        GateKind::ALL.len()
    );
    for opts in [
        &["--to-clifford-t", "-O1"][..],
        &["--to-clifford-t", "-O2", "--parallel"],
        &["--to-clifford-t", "-O3", "--superopt-gates", "cz,ccx,ccz"],
        &["--to-clifford-t", "-Osuper", "--superopt-qubits", "3"],
        &["--passes", "ToCliffordT"],
        &[
            "--passes",
            "ToCliffordT,SuperOpt,PhaseFoldPauli",
            "--superopt-gates",
            "cz,ccz",
            "--fixpoint",
        ],
        &["--passes", "CancelGates", "--to-clifford-t"],
    ] {
        for keep in [false, true] {
            let mut args = opts.to_vec();
            if keep {
                args.push("--keep-ccx");
            }
            let out = run(&src, &args);
            let set = check(&out, keep);
            assert_eq!(set.contains(GateKind::Ccx), keep, "{args:?}");
            assert_eq!(set.contains(GateKind::Ccz), keep, "{args:?}");
            assert!(out.contains("answer = measure q[2]; reset q[0];"));
            assert_eq!(out.matches("barrier q;").count(), 3);
        }
    }
}

#[test]
fn custom_includes_expand_nested_parameterized_and_wide_gates() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(
        dir.path().join("defs.inc"),
        "gate pair(theta) a,b { ry(theta) a; cy a,b; }
         gate wide a,b,c,d { pair(pi/4) b,a; cswap c,b,d; }",
    )
    .unwrap();
    let src = format!(
        "{HEADER}include \"defs.inc\"; qubit[4] q; bit b;
        if (b) wide q[2],q[0],q[3],q[1]; else ch q[1],q[0];"
    );
    let out = run(
        &src,
        &["--to-clifford-t", "-I", dir.path().to_str().unwrap()],
    );
    check(&out, false);
    assert!(!out.contains("wide") && !out.contains("pair"));
    assert!(out.contains("if (b) {") && out.contains("else {"));
}

#[test]
fn guards_measurements_and_loops_preserve_classical_storage() {
    let two = "OPENQASM 2.0; include \"qelib1.inc\"; gate foo a,b { ch a,b; }
        qreg data[2]; creg flag[2]; creg answer[3];
        if(flag==1) foo data[1],data[0]; measure data[0] -> answer[2];";
    let out = run(two, &["--to-clifford-t"]);
    let set = check(&out, false);
    assert!(set.contains(GateKind::Cx));
    assert!(out.contains("measure data[0] -> answer[2];"));
    let parsed = tzap::qasm::parse_program(&out).unwrap();
    assert_eq!(out.matches("if(flag==1)").count(), parsed.gate_count() - 1);
    let three = format!(
        "{HEADER}qubit[3] q; bit[2] b; input angle theta;
         for int i in [0:2] {{ rz(theta) q[i]; rz(-theta) q[i]; sx q[i]; }}
         b[1] = measure q[1]; while(b[1]) {{ ch q[0],q[2]; b[1] = measure q[0]; }}"
    );
    let out = run(&three, &["--to-clifford-t", "--parallel"]);
    check(&out, false);
    assert!(!out.contains("rz("));
    for text in [
        "for int i in [0:2]",
        "q[i]",
        "b[1] = measure q[1]",
        "while(b[1])",
        "b[1] = measure q[0]",
    ] {
        assert!(out.contains(text), "{out}");
    }
}

#[test]
fn builtins_and_unknown_width_in_basis() {
    for source in [
        "OPENQASM 3.0; qubit q; U(0,0,pi/4) q;",
        "OPENQASM 2.0; qreg q[1]; creg flag[1]; if(flag==0) U(0,0,pi/4) q[0];",
        "OPENQASM 3.1; input uint n; qubit[n] q; h q;",
    ] {
        let out = run(source, &["--to-clifford-t"]);
        check(&out, false);
        assert!(out.contains("include") && !out.contains("U("), "{out}");
        if source.contains("qubit[n]") {
            assert!(out.contains("h q;"));
        }
    }
}

#[test]
fn unsupported_source_never_overwrites_output() {
    let dir = tempfile::tempdir().unwrap();
    let dst = dir.path().join("out.qasm");
    fs::write(&dst, "sentinel").unwrap();
    for (src, expected) in [
        (
            "OPENQASM 3.1; input angle theta; qubit q; rz(theta) q;",
            "symbolic",
        ),
        ("OPENQASM 2.0; opaque foo a; qreg q[1]; foo q;", "foo"),
        ("OPENQASM 3.1; qubit q; if (true) mystery q;", "mystery"),
        ("OPENQASM 3.1; input uint n; qubit[n] q; sx q;", "sx"),
        ("OPENQASM 3.1; qubit q; box { y q; }", "y"),
        ("OPENQASM 3.1; qubit q; ry(pi/4)[1ns] q;", "timed"),
        ("OPENQASM 3.1; qubit q; cal { waveform }", "calibration"),
        (
            "OPENQASM 3.1; include \"stdgates.inc\"; defcal x $0 { pulse(); } x $0;",
            "defcal",
        ),
        (
            "OPENQASM 3.1; include \"stdgates.inc\"; gate foo a { h a; } defcal foo $0 { pulse(); } x $0;",
            "defcal",
        ),
        (
            "OPENQASM 3.1; defcal measure $0 -> bit { capture(); } bit b = measure $0;",
            "defcal",
        ),
        (
            "OPENQASM 3.1; qubit q; duration d = durationof({x q;});",
            "durationof",
        ),
        ("OPENQASM 3.1; qubit q; @vendor keep\nry(pi/4) q;", "ry"),
        ("OPENQASM 3.1; qubit q; gate a u { barrier u; } a q;", "a"),
        (
            "OPENQASM 3.1; qubit q; def f(qubit a) { bad a; } f(q);",
            "bad",
        ),
        (
            "OPENQASM 3.1; include \"stdgates.inc\"; qubit q; if(true) { int h; sx q; }",
            "scope",
        ),
    ] {
        let result = Tzap::new(&["-", "--to-clifford-t", "-o", dst.to_str().unwrap()])
            .stdin(src)
            .run()
            .failed(src);
        assert!(result.stderr.contains(expected), "{src}: {}", result.stderr);
        assert_eq!(fs::read_to_string(&dst).unwrap(), "sentinel");
    }
}

#[test]
fn conflicting_flags_and_pbc_pipeline() {
    let src = "OPENQASM 2.0; qreg q[3]; ccx q[0],q[1],q[2]; rz(pi/7) q[0];";
    for options in [
        &["--keep-ccx"][..],
        &["--keep-ccx", "--to-clifford-t", "--decompose-ccx"],
        &["--keep-ccx", "--passes", "DecomposeToffoli,ToCliffordT"],
    ] {
        let mut args = vec!["-", "-o", "-"];
        args.extend_from_slice(options);
        let err = Tzap::new(&args).stdin(src).run().failed(src);
        assert!(err.stderr.contains("--keep-ccx"));
    }
    for options in [
        &[
            "--to-clifford-t",
            "--keep-ccx",
            "--to-pbc",
            "--epsilon",
            "1e-3",
        ][..],
        &["--passes", "ToCliffordT,ToPbc", "--epsilon", "1e-3"],
        &["--passes", "ToPbc", "--to-clifford-t", "--epsilon", "1e-3"],
    ] {
        assert!(!run(src, options).is_empty());
    }
}

#[test]
fn json_reports_synthesis_per_surviving_rotation() {
    let source = "OPENQASM 2.0; qreg q[3]; rz(pi/7) q[0];
        rx(pi/7) q[1]; rx(-pi/7) q[1]; ccx q[0],q[1],q[2];";
    let report = Tzap::new(&[
        "-",
        "-O3",
        "--to-clifford-t",
        "--keep-ccx",
        "--json",
        "-q",
        "--epsilon",
        "1e-4",
        "--superopt-murm-entries",
        "512",
    ])
    .stdin(source)
    .run()
    .ok("report");
    let json = Json::parse(&report.stdout);
    assert!(json.at("options/to_clifford_t").as_bool());
    assert!(json.at("options/keep_ccx").as_bool());
    assert_eq!(json.at("numerical/certified_syntheses").as_usize(), 1);
    assert!(json.at("numerical/certified_error_bound").as_f64() <= 1.001e-4);
}

#[test]
fn standard_library_precedes_the_first_lowered_gate() {
    for src in [
        r#"OPENQASM 3.1; qubit a; if (true) U(pi,0,pi) a; include "stdgates.inc"; sx a;"#,
        r#"OPENQASM 2.0; qreg a[1]; creg c[1]; if(c==1) U(pi,0,pi) a[0]; include "qelib1.inc"; sx a[0];"#,
    ] {
        let output = run(src, &["--to-clifford-t"]);
        check(&output, false);
        assert_eq!(output.matches("include").count(), 1);
        assert!(
            output.find("include").unwrap() < output.find("if").unwrap(),
            "{output}"
        );
        assert!(!output.contains("U("));
    }
    // No gate calls, so importing stdgates would needlessly capture 'x'.
    let src = "OPENQASM 3.1; qubit x; reset x;";
    assert_eq!(run(src, &["--to-clifford-t"]).trim(), src);
}

#[test]
fn certification_failure_does_not_emit_an_approximation() {
    let source = "OPENQASM 3.1; qubit q; rz(pi/7) q;";
    let error = Tzap::new(&[
        "-",
        "-o",
        "-",
        "-O1",
        "--to-clifford-t",
        "--epsilon",
        "1e-90",
    ])
    .stdin(source)
    .run()
    .failed(source);
    assert!(
        error.stderr.contains("certification precision limit"),
        "{}",
        error.stderr
    );
    assert!(error.stdout.is_empty());
}

#[test]
fn superopt_never_widens_the_requested_basis_after_conversion() {
    let src = "OPENQASM 2.0; qreg q[3]; ch q[0],q[1]; ccx q[0],q[1],q[2];";
    let bases = |args: &[&str]| {
        let mut flags = vec!["-", "--json", "-q", "--superopt-murm-entries=512"];
        flags.extend_from_slice(args);
        let out = Tzap::new(&flags).stdin(src).run().ok("restricted SuperOpt");
        Json::parse(&out.stdout)
            .get("murms")
            .arr()
            .iter()
            .map(|entry| entry.get("basis").strings().join(","))
            .collect::<Vec<_>>()
    };
    let base = BASE_GATE_SET.names().collect::<Vec<_>>().join(",");
    assert_eq!(
        bases(&["--to-clifford-t", "--keep-ccx", "--superopt-gates=base"]),
        [base.clone(), base]
    );
    assert_eq!(
        bases(&["--superopt-gates=h,cz", "--to-clifford-t"]),
        ["h,cz", "h"]
    );
    assert_eq!(
        bases(&[
            "--passes=SuperOpt,ToCliffordT,SuperOpt",
            "--superopt-gates=h,cz,ccx",
            "--keep-ccx"
        ]),
        ["h,cz,ccx", "h,ccx"]
    );
    assert!(bases(&["--passes=ToCliffordT,SuperOpt", "--superopt-gates=cz"]).is_empty());
    assert_eq!(
        bases(&[
            "--passes=SuperOpt",
            "--superopt-gates=h,cz",
            "--to-clifford-t"
        ]),
        ["h,cz"]
    );
}

#[test]
fn repeated_sweeps_remain_in_the_target_basis() {
    let flags = [
        "-",
        "--json",
        "-q",
        "--passes=SuperOpt,CancelGates,ToCliffordT",
        "--fixpoint",
        "--superopt-gates=h,cz",
        "--superopt-murm-entries=512",
    ];
    let out = Tzap::new(&flags)
        .stdin("OPENQASM 2.0; qreg q[1]; h q[0]; h q[0]; x q[0];")
        .run()
        .ok("fixpoint");
    let report = Json::parse(&out.stdout);
    let murms = report.get("murms").arr();
    assert_eq!(murms.len(), 2);
    assert_eq!(murms[0].get("basis").strings(), ["h", "cz"]);
    assert_eq!(murms[1].get("basis").strings(), ["h"]);
}

#[test]
fn selective_decomposition_and_parallel_flags_compose_with_conversion() {
    let source =
        "OPENQASM 2.0; qreg q[3]; ch q[1],q[2]; cz q[2],q[0]; rz(pi/7) q[1]; ccx q[0],q[1],q[2];";
    for keep in [false, true] {
        for mask in 0..8 {
            if keep && mask & 1 != 0 {
                continue;
            }
            let mut args = vec!["--to-clifford-t", "-O1", "--epsilon=1e-3", "--parallel"];
            if keep {
                args.push("--keep-ccx");
            }
            if mask & 1 != 0 {
                args.push("--decompose-ccx");
            }
            if mask & 2 != 0 {
                args.push("--decompose-cz");
            }
            if mask & 4 != 0 {
                args.push(if keep {
                    "--decompose-rz"
                } else {
                    "--decompose-rotations"
                });
            }
            if mask % 2 == 0 {
                args.push("--no-parallel");
            }
            let set = check(&run(source, &args), keep);
            assert_eq!(set.contains(GateKind::Ccx), keep, "{args:?}");
        }
    }
    // A selective request without the output target must still leave CH native.
    let out = run(
        source,
        &[
            "--decompose-rotations",
            "--decompose-cz",
            "-O1",
            "--epsilon=1e-3",
        ],
    );
    assert!(out.contains("ch ") && out.contains("ccx "), "{out}");
}

#[test]
fn malformed_combinations_do_not_write_output_or_consume_flags_as_paths() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(
        dir.path().join("in.qasm"),
        "OPENQASM 2.0; qreg q[1]; y q[0];",
    )
    .unwrap();
    fs::write(dir.path().join("saved.qasm"), "sentinel").unwrap();
    for (extra, expected) in [
        (&["-o", "--to-clifford-t"][..], "-o requires"),
        (&["--cache-dir", "--to-clifford-t"], "--cache-dir requires"),
        (&["-I", "--to-clifford-t"], "--include-path requires"),
        (
            &["--to-clifford-t", "--visualize-pbc", "--keep-ccx"],
            "--visualize-pbc requires",
        ),
        (
            &["--passes", "ToCliffordT", "--passes", "CancelGates"],
            "--passes",
        ),
        (&["--passes", "ToPbc,ToCliffordT"], "after ToPbc"),
        (
            &[
                "--to-clifford-t",
                "--passes",
                "CancelGates",
                "--decompose-rz",
            ],
            "--passes",
        ),
        (&["--to-clifford-t", "--epsilon=NaN"], "--epsilon"),
        (
            &["--to-clifford-t", "--visualize-pbc", "./saved.qasm"],
            "different files",
        ),
        (&["--to-clifford-t", "--json", "-o", "-"], "--json"),
        (
            &["--to-clifford-t", "--passes", "ToCliffordT", "-O3"],
            "--passes",
        ),
        (
            &[
                "--keep-ccx",
                "--to-clifford-t",
                "--to-pbc",
                "--decompose-ccx",
            ],
            "conflicts",
        ),
    ] {
        let output = std::process::Command::new(env!("CARGO_BIN_EXE_tzap"))
            .current_dir(dir.path())
            .args(["in.qasm", "-o", "saved.qasm"])
            .args(extra)
            .output()
            .unwrap();
        let run = support::Run::from(output).failed(&format!("{extra:?}"));
        assert!(
            run.stderr.contains(expected) && !run.stderr.contains("panicked"),
            "{extra:?} {}",
            run.stderr
        );
        assert_eq!(
            fs::read_to_string(dir.path().join("saved.qasm")).unwrap(),
            "sentinel"
        );
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 2);
    }
    for action in ["--clear-cache", "--cache-info"] {
        let rejected = Tzap::new(&[
            action,
            "--cache-dir",
            dir.path().to_str().unwrap(),
            "--to-clifford-t",
        ])
        .run()
        .failed(action);
        assert!(rejected.stderr.contains(action) && rejected.stderr.contains("--to-clifford-t"));
    }
}

#[test]
fn invalid_budget_is_rejected_even_without_gate_regions() {
    let program = tzap::qasm3::parse("OPENQASM 3.1; bit b;").unwrap();
    for epsilon in [f64::NAN, f64::INFINITY, -0.5, 0.0] {
        let opts = tzap::optimize::Options {
            to_clifford_t: true,
            rz_epsilon: epsilon,
            ..Default::default()
        };
        let Err(error) = program.optimize(&opts) else {
            panic!("accepted {epsilon}");
        };
        assert!(error.to_string().contains("epsilon"));
    }
}

#[test]
fn input_metadata_uses_the_regions_selected_for_conversion() {
    let src = format!("{HEADER}gate foo(theta) q {{ ry(theta) q; }} qubit a; foo(pi/4) a;");
    for args in [
        &["-O1", "--to-clifford-t"][..],
        &["--passes", "ToCliffordT"],
    ] {
        let mut flags = vec!["-", "-q", "--json"];
        flags.extend_from_slice(args);
        let result = Tzap::new(&flags).stdin(&src).run().ok("custom input");
        let json = Json::parse(&result.stdout);
        assert_eq!(json.at("input/gate_set").strings(), ["ry"]);
        assert_eq!(json.at("openqasm3/regions").as_usize(), 1);
        assert_eq!(json.at("metrics/input/gates").as_usize(), 1);
    }
}

#[test]
fn conversion_binding_is_scoped_to_the_requested_target() {
    use tzap::optimize::{Level, Options};
    use tzap::program::Version;

    let source = format!("{HEADER}gate foo(theta) a {{ ry(theta) a; }} qubit q; foo(pi/4) q;");
    let options = Options {
        level: Level::O1,
        to_clifford_t: true,
        ..Options::default()
    };
    let program = Version::Three
        .parse_for_optimization(&source, false, &options)
        .unwrap();
    assert_eq!(program.regions().len(), 1);
    check(&program.optimize(&options).unwrap().qasm, false);
    // Neither a later run without a target nor an external backend should
    // inherit the conversion writer's removal of the custom definition.
    let normal = Options {
        to_clifford_t: false,
        ..options
    };
    assert_eq!(program.optimize(&normal).unwrap().qasm, source);
    assert_eq!(
        program.rewrite_regions(|c| Ok(c.clone())).unwrap().qasm,
        source
    );
}

#[test]
fn drawing_preserves_the_same_named_registers_and_output_as_plain_qasm() {
    let dir = tempfile::tempdir().unwrap();
    let drawing = dir.path().join("circuit.svg");
    let out = dir.path().join("result.qasm");
    let source = "OPENQASM 2.0; include \"qelib1.inc\"; qreg data[2];
        creg first[1]; creg second[1]; t data[0]; t data[0];
        measure data[0] -> second[0]; measure data[1] -> first[0];";
    let svg = drawing.to_str().unwrap();
    let with_drawing = run(source, &["-O1", "--visualize-pbc", svg]);
    assert_eq!(with_drawing, run(source, &["-O1"]));
    let plain = run(source, &["-O1", "--to-clifford-t"]);
    let result = Tzap::new(&[
        "-",
        "-O1",
        "--to-clifford-t",
        "--visualize-pbc",
        svg,
        "--json",
        "-o",
        out.to_str().unwrap(),
    ])
    .stdin(source)
    .run()
    .ok("draw a named-register circuit");
    assert_eq!(fs::read_to_string(out).unwrap(), plain);
    assert!(plain.contains("measure data[0] -> second[0];"));
    assert!(plain.contains("measure data[1] -> first[0];"));
    assert!(fs::read_to_string(drawing).unwrap().contains("<svg"));
    let json = Json::parse(&result.stdout);
    assert_eq!(json.at("input/registers"), json.at("output/registers"));
    assert_eq!(json.at("input/registers").arr().len(), 3);
    assert!(result.stdout.contains("\"converted\""));
}

#[test]
fn pbc_conversion_retries_flat_input_after_include_resolution() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("defs.inc"), "gate foo a { t a; }").unwrap();
    let src = "OPENQASM 2.0; include \"qelib1.inc\"; include \"defs.inc\"; qreg q[1]; foo q[0];";
    let output = run(src, &["--to-pbc", "-I", dir.path().to_str().unwrap()]);
    assert_eq!(
        output,
        run(
            &src.replace("include \"defs.inc\";", "gate foo a { t a; }"),
            &["--to-pbc"]
        )
    );
}

#[test]
fn remapping_keeps_classical_targets_in_bounds() {
    use tzap::{
        circuit::{Circuit, remap_subcircuit},
        clifford_t::ToCliffordT,
    };
    let c =
        Circuit::from_qasm("OPENQASM 2.0; qreg q[3]; creg c[5]; measure q[2] -> c[4];").unwrap();
    let sub = remap_subcircuit(c.gates(), &[2]);
    assert_eq!(sub.num_cbits(), 5);
    assert_eq!(
        Circuit::from_qasm(&sub.to_qasm()).unwrap().gates(),
        sub.gates()
    );
    let sub = Circuit::from_gates(1, 4, sub.into_gates()).unwrap();
    assert!(ToCliffordT::default().try_run(&sub).is_err());
}

#[test]
fn explicit_superopt_cannot_reintroduce_decomposed_families() {
    for (gate, pass) in [
        ("cz", "DecomposeCz"),
        ("ccx", "DecomposeToffoli"),
        ("ccz", "DecomposeToffoli"),
    ] {
        let operands = if gate == "cz" {
            "q[0],q[1]"
        } else {
            "q[0],q[1],q[2]"
        };
        let source = format!("OPENQASM 2.0; include \"qelib1.inc\"; qreg q[3]; {gate} {operands};");
        for extra in [vec![], vec!["--fixpoint", "--parallel"]] {
            let passes = format!("{pass},SuperOpt");
            let mut flags = vec!["--passes", passes.as_str(), "--superopt-gates", gate];
            flags.extend(extra);
            let output = run(&source, &flags);
            assert!(!output.contains(&format!("{gate} q[")), "{output}");
        }
    }
}

#[test]
fn protected_calls_still_require_the_target_arity() {
    for bad in ["box { cx q; }", "@mine\nh q,q;", "box { ctrl(2) @ z q; }"] {
        let source = format!("{HEADER} qubit q; {bad}");
        Tzap::new(&["-", "-q", "-O1", "--to-clifford-t", "--keep-ccx", "-o", "-"])
            .stdin(&source)
            .run()
            .failed(&source);
    }
}

#[test]
fn numeric_and_symbolic_rotations_keep_separate_synthesis_boundaries() {
    for prefix in ["", "rz(a) q; rx(1e-14) q;"] {
        let source = format!("{HEADER} input angle[8] a; qubit q; {prefix} rz(-a) q; rz(pi/8) q;");
        let output = run(&source, &["-O2", "--decompose-rotations"]);
        assert!(!output.contains("pi/8"), "{output}");
        assert!(
            output.contains("t q;") || output.contains("tdg q;"),
            "{output}"
        );
    }
}
