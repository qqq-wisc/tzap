//! OpenQASM 3 region formation, wire identity, and phase-sensitive lowering.
use tzap::{
    angle::Angle,
    circuit::{Gate, GateKind},
    optimize::{Options, PassName},
    qasm3::parse,
};

fn rewrite(body: &str, pass: PassName) -> String {
    const HEADER: &str = "OPENQASM 3.1; include \"stdgates.inc\"; ";
    let source = format!("{HEADER}{body}");
    let output = parse(&source)
        .unwrap()
        .optimize(&Options {
            passes: Some(vec![pass]),
            ..Options::default()
        })
        .unwrap();
    parse(&output.qasm).unwrap();
    output.qasm.strip_prefix(HEADER).unwrap().to_owned()
}

#[test]
fn negative_indices_address_the_view_before_alias_expansion() {
    for n in 2..=8 {
        let s = format!(
            "qubit[{n}] q; let rev = q[-1:-1:0]; let ends = rev[{{-1, 0}}];
             x ends; x q[0]; x q[-1]; z q[0:-1]; z rev;"
        );
        let p = parse(&s).unwrap();
        let c = p.regions().next().unwrap();
        assert_eq!(c.num_qubits(), n);
        assert_eq!(
            c.gates()[..4],
            [Gate::x(0), Gate::x(1), Gate::x(0), Gate::x(1)]
        );
        let out = rewrite(&s, PassName::CancelGates);
        assert!(!out.contains("x ") && !out.contains("z "), "{out}");
    }
}

#[test]
fn scalar_and_single_element_registers_have_different_broadcast_rules() {
    for scalar in ["q[1]", "q[-1]"] {
        let s = format!("qubit[2] q; qubit[3] r; let a = {scalar}; cx a,r;");
        assert_eq!(parse(&s).unwrap().gate_count(), 3);
    }
    for register in ["q[1:1]", "q[{-1}]", "one"] {
        let s =
            format!("qubit[2] q; qubit[3] r; qubit[1] one; let a = {register}; let b = a; cx b,r;");
        assert!(parse(&s).is_err(), "{s}");
    }
}

#[test]
fn invalid_bindings_and_views_cannot_disappear_in_rewrites() {
    for body in [
        "x q[-4];",
        "x q[2:0];",
        "let a = q[0:1]; let b = a ++ q[1]; x b;",
        "let a = $1;",
        "cx q[-1],q[2];",
        "let a = q[0]; let a = q[1];",
        "const int a = 1; bit a;",
        "int i; x i;",
        "bit c = measure q;",
        "bit[2] c = measure q;",
        "bit[3] c = measure q[-2:-1];",
    ] {
        let s = format!("OPENQASM 3.1; qubit[3] q;\n{body}");
        let err = parse(&s).err().unwrap_or_else(|| panic!("accepted {body}"));
        assert!(err.starts_with("line 2:"), "{err}");
    }
}

#[test]
fn measurement_initializer_and_assignment_keep_the_same_width_rules() {
    let s = "qubit[4] q; bit[2] c = measure q[-2:-1]; c = measure q[0:1];
             if (c[0]) { bit q = measure q[-1]; }";
    let p = parse(s).unwrap();
    assert_eq!(p.gate_count(), 5);
    assert_eq!(p.gate_set().iter().collect::<Vec<_>>(), [GateKind::Measure]);
    assert_eq!(rewrite(s, PassName::CancelGates), s);
}

#[test]
fn classical_aliases_keep_their_shape_and_storage_type() {
    let s = "qubit[3] q; bit[4] bits; let dest = bits[1::2] ++ bits[-1,];
             dest = measure q; for bit b in dest { if (b) { x q; x q; } }";
    let p = parse(s).unwrap();
    assert_eq!(p.gate_count(), 9);
    assert_eq!(
        rewrite(s, PassName::CancelGates),
        s.replace("x q; x q;", "")
    );
    assert!(parse(&s.replace("measure q;", "measure q[1:];")).is_err());
    assert!(parse(&s.replace("x q;", "x dest;")).is_err());
    assert!(parse(&s.replace("bits[-1,]", "q[0]")).is_err());
}

#[test]
fn possible_aliases_split_regions_but_equal_loop_indices_share_one_wire() {
    let s = "qubit[4] q; let tail = q[1:-1]; for int i in [0:2] {
        h tail[0]; z q[i]; h q[1]; z q[i]; x q[i]; x q[i];
        let saved = q[i]; i += 1; h q[i]; z saved; h q[i];
    }";
    let p = parse(s).unwrap();
    let sizes: Vec<_> = p.regions().map(|r| r.gates().len()).collect();
    assert_eq!(sizes, [1, 1, 1, 3, 1, 1]);
    assert_eq!(
        rewrite(s, PassName::CancelGates),
        s.replace("z q[i]; x q[i]; x q[i];", "z q[i];")
    );
}

#[test]
fn generated_gates_must_respect_local_bindings_and_calibrations() {
    let body = "qubit q; if (true) { int s; t q; t q; } else { t q; t q; }";
    assert_eq!(
        rewrite(body, PassName::PhaseFoldPauli),
        "qubit q; if (true) { int s; t q; t q; } else { s q; }"
    );
    let body = "defcal s $0 { play(ch, wave); } t $0; t $0;";
    assert_eq!(rewrite(body, PassName::PhaseFoldPauli), body);
}

#[test]
fn subroutines_inherit_constants_and_access_only_their_own_registers() {
    let s = "const int n = 3; qubit[2] q;
             def f(qubit[n] q) { let tail = q[-1]; h q[2]; h tail; }
             x q[-1]; x q[1];";
    assert_eq!(
        rewrite(s, PassName::CancelGates),
        s.replace("h q[2]; h tail;", "")
            .replace("x q[-1]; x q[1];", "")
    );
    assert!(parse("qubit q; def f() { x q; x q; }").is_err());
    assert!(parse("def f(qubit q, qubit q) {}").is_err());
    let s = "const bit[3] flags = \"100\"; def f(qubit q) {
        let selected = flags[0:1]; for bit b in selected { if (b) { h q; h q; } }
    }";
    assert_eq!(
        rewrite(s, PassName::CancelGates),
        s.replace("h q; h q;", "")
    );
}

#[test]
fn a_formal_can_alias_a_hardware_operand_in_the_same_body() {
    let s = "def f(qubit q) { h q; z $0; h q; } f($0);";
    assert_eq!(parse(s).unwrap().regions().len(), 3);
    // H Z H = X here. Assuming separate wires would leave a Z instead.
    assert_eq!(rewrite(s, PassName::CancelGates), s);
    let s = "def f(qubit q) { h q; h q; x $1; x $1; cx q,$1; } f($0);";
    assert_eq!(
        rewrite(s, PassName::CancelGates),
        "def f(qubit q) {   cx q,$1; } f($0);"
    );
}

#[test]
fn multiple_negative_controls_are_not_reinterpreted_as_a_chain() {
    let s = "qubit[3] q; h q[0]; negctrl(2) @ x q[0],q[1],q[2]; h q[0];";
    assert_eq!(parse(s).unwrap().regions().len(), 2);
    assert_eq!(rewrite(s, PassName::CancelGates), s);
    let chain = s.replace("negctrl(2)", "negctrl @ negctrl");
    let p = parse(&chain).unwrap();
    assert_eq!(p.regions().len(), 1);
    assert_eq!(p.gate_count(), 7);
    assert!(p.gate_set().contains(GateKind::Ccx));
}

#[test]
fn modifier_order_preserves_control_polarity_and_relative_phases() {
    let s = "qubit[3] q; negctrl @ ctrl @ x q[0],q[1],q[2];
             ctrl @ negctrl @ x q[0],q[1],q[2];
             inv @ negctrl @ ctrl @ gphase(pi/3) q[0],q[1];
             ctrl @ inv @ t q[1],q[2]; inv @ ctrl @ rz(2*pi) q[2],q[1];";
    let p = parse(s).unwrap();
    let c = p.regions().next().unwrap();
    let ccx = Gate::ccx {
        control1: 0,
        control2: 1,
        target: 2,
    };
    assert_eq!(
        c.gates(),
        [
            Gate::x(0),
            ccx.clone(),
            Gate::x(0),
            Gate::x(1),
            ccx,
            Gate::x(1),
            Gate::x(0),
            Gate::cp {
                lambda: Angle::pi_fraction(-1, 3).unwrap(),
                control: 0,
                target: 1,
            },
            Gate::x(0),
            Gate::cp {
                lambda: Angle::pi_fraction(-1, 4).unwrap(),
                control: 1,
                target: 2,
            },
            Gate::crz {
                theta: Angle::pi_fraction(-2, 1).unwrap(),
                control: 2,
                target: 1,
            }
        ]
    );
}

#[test]
fn projective_decompositions_do_not_leak_under_control() {
    for gate in [
        "ctrl @ U(0,pi,0) q,r;",
        "negctrl @ u3(pi,0,pi) q,r;",
        "ctrl @ u2(0,pi) q,r;",
        "ctrl @ custom q,r;",
        "pow(0.5) @ x r;",
    ] {
        let s = format!("gate custom a {{ gphase(pi); h a; }} qubit q; qubit r; h q; {gate} h q;");
        assert_eq!(parse(&s).unwrap().regions().len(), 2, "{s}");
        assert_eq!(rewrite(&s, PassName::CancelGates), s);
    }
}

#[test]
fn hard_duration_constraints_cover_indirect_subroutine_calls() {
    let body = "def f(qubit q, qubit r) { cz q,r; }
                def g(qubit a, qubit b) { f(a,b); }";
    let timed = format!("{body} box /* timing */ [1dt] {{ g($0,$1); }}");
    assert_eq!(rewrite(&timed, PassName::DecomposeCz), timed);
    let untimed = format!("{body} /* box[1dt] */ g($0,$1);");
    assert!(!rewrite(&untimed, PassName::DecomposeCz).contains("cz q,r;"));
}

#[test]
fn physical_labels_in_opaque_operations_are_counted_once() {
    let s = "defcal x $4 { pulse($5); }
             def f(qubit q) { x q; x q; }
             pragma vendor $8
             input float[64] theta;
             f($7); rz(theta) $07; // $9
             box { delay[5ns] $3; }";
    assert_eq!(parse(s).unwrap().num_qubits(), 2);
}

#[test]
fn unsafe_source_rounding_ends_the_region_before_passes_run() {
    for expr in [
        "(1e20 + 1.0) - 1e20",
        "(pi * 1e20 + pi) - pi * 1e20",
        "(pi + pi/18014398509481984 - pi)*18014398509481984",
        "(0.1 + 0.2 - 0.3) * 1e18",
        "1000000000000000.1",
        "1e25",
        "pi * 4503599627370496",
        "1.0 / 1e-400",
    ] {
        let body = format!("qubit q; h q; h q; x q; rz({expr}) q; x q;");
        let program = parse(&body).unwrap();
        assert_eq!(program.regions().len(), 2, "{body}");
        let out = rewrite(&body, PassName::CancelGates);
        assert!(
            !out.contains("h q;") && out.contains(&format!("rz({expr}) q;")),
            "{out}"
        );
        assert_eq!(out.matches("x q;").count(), 2, "{out}");
    }
    // The product is exactly representable for binary64 pi, but symbolic
    // reduction of the same coefficient would lose its phase.
    let s = "const float[64] a=pi*4503599627370496; const float[64] b=14148475504056880;
             qubit q; rz(a) q; rz(-b) q;";
    assert_eq!(rewrite(s, PassName::PhaseFoldPauli), s);
}

#[test]
fn unrepresentable_folded_sum_restores_source_and_metrics() {
    let s =
        "OPENQASM 3.1; include \"stdgates.inc\"; qubit q; rz(18014398509481984.0) q; rz(1.0) q;";
    let p = parse(s).unwrap();
    assert_eq!(p.gate_count(), 2);
    let out = p
        .optimize(&Options {
            level: tzap::optimize::Level::O1,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(out.qasm, s);
    assert_eq!(out.report.output.gates, 2);
}

#[test]
fn readout_slots_track_aliases_overwrites_and_discards() {
    let source = "qubit[2] q; bit[6] r; let out = r[4] ++ r[0];
        out = measure q; measure q[1]; measure q[0] -> r[0]; r[4] = measure q[1];";
    let p = parse(source).unwrap();
    let c = p.regions().next().unwrap();
    assert_eq!(p.regions().len(), 1);
    assert_eq!(c.num_cbits(), 3);
    let bits: Vec<_> = c
        .gates()
        .iter()
        .map(|g| match g {
            Gate::measure { cbit, .. } => *cbit,
            _ => panic!("expected measure"),
        })
        .collect();
    assert_eq!(bits, [0, 1, 2, 1, 0]);
    // Untrusted adapters cannot silently change the targets, count or order.
    for edit in 0..4 {
        assert!(
            p.rewrite_regions(|input| {
                let mut gates = input.gates().to_vec();
                match edit {
                    0 => gates.swap(0, 1),
                    1 => gates[0] = Gate::measure { qubit: 0, cbit: 1 },
                    2 => {
                        gates.pop();
                    }
                    _ => gates.push(gates[0].clone()),
                }
                Ok(tzap::circuit::Circuit::from_gates(2, 3, gates).unwrap())
            })
            .is_err()
        );
    }
    // Even if an adapter passes the measurement sequence check, a group
    // split by another gate cannot be printed as one broadcast.
    let out = p
        .rewrite_regions(|input| {
            let mut gates = input.gates().to_vec();
            gates.insert(1, Gate::x(1));
            Ok(tzap::circuit::Circuit::from_gates(2, 3, gates).unwrap())
        })
        .unwrap();
    assert_eq!(out.qasm, source);
}

#[test]
fn measurements_do_not_bridge_classical_reads_or_unknown_aliases() {
    let body = "qubit q; bit[3] b; for int i in [0:2] {
        t q; b[i] = measure q; b[0] = measure q; tdg q;
    }";
    assert_eq!(parse(body).unwrap().regions().len(), 2);
    for op in [
        "b ^= measure q;",
        "b = measure q; if (b) x q;",
        "@vendor\nb = measure q;",
        "b = measure q; b = !b;",
        "b = measure q; barrier;",
    ] {
        let s = format!("qubit q; bit b; t q; {op} tdg q;");
        assert_eq!(rewrite(&s, PassName::PhaseFoldRand), s);
    }
    let s = "defcal measure $0 -> bit { capture(); } bit b; t $0; b = measure $0; tdg $0;";
    assert_eq!(rewrite(s, PassName::PhaseFoldPauli), s);
    let s = "def read(qubit q) -> bit { t q; return measure q; tdg q; }";
    assert_eq!(rewrite(s, PassName::PhaseFoldRand), s);
}

#[test]
fn every_counter_assignment_starts_a_new_wire_map() {
    // Exercise the full assignment grammar. No value analysis is needed
    // to ensure that an assignment separates the two uses of q[i].
    for op in [
        "=", "+=", "-=", "*=", "/=", "&=", "|=", "~=", "^=", "<<=", ">>=", "%=", "**=",
    ] {
        let body = format!(
            "qubit[4] q; for int i in {{1}} {{ h q[i]; i {op} 1; h q[i]; x q[i]; x q[i]; }}"
        );
        let program = parse(&body).unwrap();
        let lengths: Vec<_> = program.regions().map(|c| c.gates().len()).collect();
        assert_eq!(lengths, [1, 3], "{op}");
        assert_eq!(
            rewrite(&body, PassName::CancelGates),
            body.replace(" x q[i]; x q[i];", ""),
            "{op}",
        );
    }
}
