//! End-to-end declaration preservation through every external output boundary.
#[path = "support/mod.rs"]
mod support;
use std::fs;
use support::{Json, Tzap};
use tzap::circuit::Circuit;
use tzap::registers::RegisterSpec;

const INPUT: &str = "OPENQASM 2.0;
include \"qelib1.inc\";
creg untouched[1]; qreg c[1]; creg result[1]; qreg work[1];
creg q[1]; qreg spare[1]; qreg empty[0]; creg empty_result[0];
h c[0]; h c[0]; t c[0]; cx c[0],work[0];
measure work[0] -> q[0]; measure c[0] -> result[0];
";

fn assert_map(report: &Json) {
    let input = report.at("input/registers");
    assert_eq!(input, report.at("output/registers"));
    let expected = [
        ("classical", "untouched", 1, 0),
        ("quantum", "c", 1, 0),
        ("classical", "result", 1, 1),
        ("quantum", "work", 1, 1),
        ("classical", "q", 1, 2),
        ("quantum", "spare", 1, 2),
        ("quantum", "empty", 0, 3),
        ("classical", "empty_result", 0, 3),
    ];
    assert_eq!(input.arr().len(), expected.len());
    for (entry, (kind, name, size, offset)) in input.arr().iter().zip(expected) {
        assert_eq!(entry.get("kind").as_str(), kind);
        assert_eq!(entry.get("name").as_str(), name);
        assert_eq!(entry.get("size").as_usize(), size);
        assert_eq!(entry.get("offset").as_usize(), offset);
    }
}

#[test]
fn stdin_stdout_and_files_use_the_same_named_serializer() {
    let parent = Circuit::from_qasm(INPUT).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.qasm");
    let output = dir.path().join("output.qasm");
    fs::write(&input, INPUT).unwrap();
    for parallel in [false, true] {
        let mut args = vec!["-", "-O1", "-q", "-o", "-"];
        if parallel {
            args.push("--parallel");
        }
        let stdout = Tzap::new(&args).stdin(INPUT).run().ok("named stdout");
        let parsed = Circuit::from_qasm(&stdout.stdout).unwrap();
        assert_eq!(parsed.register_layout(), parent.register_layout());
        assert!(stdout.stdout.contains("measure work[0] -> q[0];"));
        assert!(stdout.stdout.contains("measure c[0] -> result[0];"));
        let mut file_args = vec![
            input.to_str().unwrap(),
            "-O1",
            "-q",
            "--json",
            "-o",
            output.to_str().unwrap(),
        ];
        if parallel {
            file_args.push("--parallel");
        }
        let file = Tzap::new(&file_args).run().ok("named file and JSON");
        assert_eq!(stdout.stdout, fs::read_to_string(&output).unwrap());
        assert_map(&Json::parse(&file.stdout));
    }
}

#[test]
fn pbc_json_retains_the_register_map_while_text_stays_numeric() {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("output.pbc");
    for passes in ["ToPbc", "ToPbc,PbcOpt"] {
        let run = Tzap::new(&[
            "-",
            "--passes",
            passes,
            "--json",
            "-q",
            "-o",
            output.to_str().unwrap(),
        ])
        .stdin(INPUT)
        .run()
        .ok("PBC named map");
        assert_map(&Json::parse(&run.stdout));
        let text = fs::read_to_string(&output).unwrap();
        assert!(text.starts_with("pbc 0.1\n"));
        assert!(text.contains("registers 3"));
        assert!(!text.contains("qreg") && !text.contains("creg"));
    }
}

#[test]
fn cli_preserves_empty_storage_and_reports_invalid_declarations() {
    for source in [
        "OPENQASM 2.0;",
        "creg result[0]; qreg data[0];",
        "qreg data[2]; creg result[3]; h data[0]; h data[0];",
    ] {
        let parent = Circuit::from_qasm(source).unwrap();
        let output = Tzap::new(&["-", "--passes", "CancelGates", "-q", "-o", "-"])
            .stdin(source)
            .run()
            .ok("empty named output");
        let parsed = Circuit::from_qasm(&output.stdout).unwrap();
        assert_eq!(parsed.register_layout(), parent.register_layout());
        assert!(parsed.gates().is_empty());
    }
    for source in [
        "qreg data",
        "creg result[1] extra;",
        "qreg data[1];\ncreg data[1];",
    ] {
        let run = Tzap::new(&["-", "-O1", "-q", "-o", "-"])
            .stdin(source)
            .run()
            .failed("bad declaration");
        assert!(run.stderr.contains("line"));
        assert!(run.stdout.is_empty());
    }
}

#[test]
fn all_cli_levels_and_decomposition_options_preserve_maps_and_flat_gate_behavior() {
    let source = format!(
        "{INPUT}p(pi/4) c[0]; y work[0]; sx spare[0];\n\
         rx(pi/2) work[0]; ry(-pi/4) spare[0]; rz(pi/4) c[0];\n\
         swap c[0],spare[0]; cy spare[0],work[0]; cp(pi/2) c[0],work[0];\n\
         crx(pi/2) work[0],spare[0]; cry(pi/2) spare[0],c[0];\n\
         crz(-pi/2) c[0],spare[0]; ch work[0],c[0];\n\
         cswap c[0],work[0],spare[0]; ccx spare[0],c[0],work[0];\n\
         cz c[0],work[0]; reset spare[0]; measure spare[0] -> q[0];"
    );
    let parent = Circuit::from_qasm(&source).unwrap();
    // Keep native gate forms identical: the public serializer expands SX,
    // SWAP and controlled rotations, which changes optimization opportunities.
    let mut flat_body = source[source.find("h c[0];").unwrap()..].to_string();
    for (address, placeholder) in [
        ("c[0]", "__Q0__"),
        ("work[0]", "__Q1__"),
        ("spare[0]", "__Q2__"),
        ("untouched[0]", "__C0__"),
        ("result[0]", "__C1__"),
        ("q[0]", "__C2__"),
    ] {
        flat_body = flat_body.replace(address, placeholder);
    }
    for index in 0..3 {
        flat_body = flat_body.replace(&format!("__Q{index}__"), &format!("q[{index}]"));
        flat_body = flat_body.replace(&format!("__C{index}__"), &format!("c[{index}]"));
    }
    let flat_source = format!("OPENQASM 2.0; qreg q[3]; creg c[3]; {flat_body}");
    assert_eq!(
        Circuit::from_qasm(&flat_source).unwrap().gates(),
        parent.gates()
    );
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("optimized.qasm");
    for level in ["-O1", "-O2", "-O3", "-Osuper"] {
        for parallel in [false, true] {
            for decompose in [false, true] {
                let mut args = vec![
                    "-",
                    level,
                    "-q",
                    "--json",
                    "-o",
                    output.to_str().unwrap(),
                    "--superopt-qubits",
                    "2",
                    "--superopt-window-gates",
                    "4",
                    "--superopt-murm-entries",
                    "500",
                    "--epsilon",
                    "1e-3",
                ];
                if parallel {
                    args.push("--parallel");
                }
                if decompose {
                    args.extend(["--decompose-rotations", "--decompose-cz", "--decompose-ccx"]);
                }
                let named = Tzap::new(&args).stdin(&source).run().ok("named CLI matrix");
                let report = Json::parse(&named.stdout);
                assert_map(&report);
                let named_output = fs::read_to_string(&output).unwrap();
                let parsed = Circuit::from_qasm(&named_output).unwrap();
                assert_eq!(parsed.register_layout(), parent.register_layout());
                parsed.validate_operands().unwrap();
                let flat = Tzap::new(&args)
                    .stdin(&flat_source)
                    .run()
                    .ok("flat CLI control");
                let flat_parsed =
                    Circuit::from_qasm(&fs::read_to_string(&output).unwrap()).unwrap();
                assert_eq!(
                    parsed.gates(),
                    flat_parsed.gates(),
                    "level={level}, parallel={parallel}, decompose={decompose}"
                );
                // Recover the named result using only the report and the flat file.
                let specs = report.at("output/registers").arr().iter().map(|entry| {
                    let name = entry.get("name").as_str();
                    let size = entry.get("size").as_usize();
                    match entry.get("kind").as_str() {
                        "quantum" => RegisterSpec::quantum(name, size),
                        "classical" => RegisterSpec::classical(name, size),
                        kind => panic!("unexpected register kind {kind}"),
                    }
                });
                let restored = Circuit::from_registers(specs)
                    .unwrap()
                    .with_gates(flat_parsed.into_gates())
                    .unwrap();
                assert_eq!(restored.to_qasm(), named_output);
                assert_eq!(
                    report.at("metrics/output"),
                    Json::parse(&flat.stdout).at("metrics/output")
                );
            }
        }
    }
}

#[test]
fn explicit_cli_pipelines_fixpoints_and_parallel_chunks_keep_named_measurements() {
    let parent = Circuit::from_qasm(INPUT).unwrap();
    let flat_source = tzap::qasm::serialize_flattened(&parent);
    for pipeline in [
        "CancelGates",
        "PhaseFoldPauli",
        "PhaseFoldRand,CnotMin,CancelGates",
        "DecomposeToffoli,DecomposeCz,DecomposeRotations,SuperOpt,CancelGates",
    ] {
        for parallel in [false, true] {
            for fixpoint in [false, true] {
                let mut args = vec![
                    "-",
                    "--passes",
                    pipeline,
                    "-q",
                    "-o",
                    "-",
                    "--superopt-qubits",
                    "2",
                    "--superopt-window-gates",
                    "4",
                    "--superopt-murm-entries",
                    "500",
                ];
                if parallel {
                    args.push("--parallel");
                }
                if fixpoint {
                    args.push("--fixpoint");
                }
                let named = Tzap::new(&args)
                    .stdin(INPUT)
                    .run()
                    .ok("explicit named pipeline");
                let flat = Tzap::new(&args)
                    .stdin(&flat_source)
                    .run()
                    .ok("explicit flat pipeline");
                let parsed = Circuit::from_qasm(&named.stdout).unwrap();
                let flat_parsed = Circuit::from_qasm(&flat.stdout).unwrap();
                assert_eq!(parsed.register_layout(), parent.register_layout());
                assert_eq!(
                    parsed.gates(),
                    flat_parsed.gates(),
                    "pipeline={pipeline}, parallel={parallel}, fixpoint={fixpoint}"
                );
                let restored = parent.with_gates(flat_parsed.into_gates()).unwrap();
                assert_eq!(restored.to_qasm(), named.stdout);
                assert!(named.stdout.contains("measure work[0] -> q[0];"));
                assert!(named.stdout.contains("measure c[0] -> result[0];"));
            }
        }
    }
}

#[test]
fn pbc_cli_maps_survive_weight_bounds_optimization_and_parallel_gate_passes() {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("bounded.pbc");
    for bound in [None, Some("1"), Some("2")] {
        for optimize in [false, true] {
            for parallel in [false, true] {
                let mut args = vec![
                    "-",
                    "--passes",
                    if optimize {
                        "CancelGates,ToPbc,PbcOpt"
                    } else {
                        "CancelGates,ToPbc"
                    },
                    "--json",
                    "-q",
                    "-o",
                    output.to_str().unwrap(),
                ];
                if let Some(bound) = bound {
                    args.extend(["--pbc-max-weight", bound]);
                }
                if parallel {
                    args.push("--parallel");
                }
                let run = Tzap::new(&args).stdin(INPUT).run().ok("PBC CLI matrix");
                assert_map(&Json::parse(&run.stdout));
                let text = fs::read_to_string(&output).unwrap();
                assert!(text.starts_with("pbc 0.1\n"));
                assert!(text.contains("registers 3"));
                assert!(text.contains("-> c2") && text.contains("-> c1"));
            }
        }
    }
}

#[test]
fn program_reports_use_global_declarations_even_with_local_regions() {
    let source = "OPENQASM 2.0; include \"qelib1.inc\"; qreg data[3]; creg flag[1];
        h data[2]; barrier data; creg unused[0]; qreg work[2]; if(flag==1) x work[1];";
    let program = tzap::qasm::parse_program(source).unwrap();
    let layout = program.register_layout().unwrap();
    assert_eq!((layout.num_qubits(), layout.num_cbits()), (5, 1));
    assert_eq!(layout.quantum(4).unwrap().to_string(), "work[1]");
    let run = Tzap::new(&["-", "-O1", "-q", "--json"])
        .stdin(source)
        .run()
        .ok(source);
    let json = Json::parse(&run.stdout);
    assert_eq!(json.at("openqasm2/regions").as_usize(), 2);
    let registers = json.at("input/registers");
    assert_eq!(registers, json.at("output/registers"));
    assert_eq!(registers.arr().len(), 4);
    assert_eq!(registers.arr()[3].get("offset").as_usize(), 3);
    assert_eq!(registers.arr()[2].get("name").as_str(), "unused");
    let source = "OPENQASM 3.0; qubit q; x q;";
    let run = Tzap::new(&["-", "-O1", "-q", "--json"])
        .stdin(source)
        .run()
        .ok(source);
    let json = Json::parse(&run.stdout);
    assert!(json.at("input/registers").is_null());
    assert!(json.at("output/registers").is_null());
}

#[test]
fn ccz_register_does_not_hide_expanded_operations_from_metrics() {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("expanded.qasm");
    let source = r#"OPENQASM 2.0; include "qelib1.inc";
        qreg ccz[1]; qreg work[2]; ccz work[0],ccz[0],work[1];"#;
    let run = Tzap::new(&[
        "-",
        "--passes",
        "CancelGates",
        "-q",
        "--json",
        "-o",
        output.to_str().unwrap(),
    ])
    .stdin(source)
    .run()
    .ok(source);
    let json = Json::parse(&run.stdout);
    let result = Circuit::from_qasm(&fs::read_to_string(output).unwrap()).unwrap();
    assert_eq!(result.gates().len(), 3);
    assert_eq!(json.at("metrics/output/gates").as_usize(), 3);
    assert_eq!(json.at("metrics/output/depth").as_usize(), 3);
    assert_eq!(json.at("output/gate_set").strings(), ["h", "ccx"]);
}
