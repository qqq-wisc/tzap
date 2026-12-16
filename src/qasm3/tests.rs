//! Check full matrices on arbitrary input states after serialization and
//! reparsing. Restore source wire order independently of local compaction.
use super::*;
use crate::{
    circuit::Circuit,
    optimize::{Level, Options, PassName, SuperOptBounds},
    unitary::circuits_equiv,
};
use rand::{Rng, SeedableRng, rngs::StdRng};

fn matrices(source: &str) -> Vec<Circuit> {
    let p = parse(source).unwrap();
    p.regions
        .iter()
        .map(|r| {
            let mut c = Circuit::new(3);
            for gate in r.circuit.gates() {
                c.apply(gate.map_qubits(|q| match r.names[q as usize].as_str() {
                    "a" => 0,
                    "b" => 1,
                    "c" => 2,
                    name => panic!("unexpected operand {name}"),
                }));
            }
            c
        })
        .collect()
}

fn check_paths(arms: [&str; 2], options: Options) {
    let s = format!(
        "OPENQASM 3.1; include \"stdgates.inc\"; input bool choose;
        gate rel u,v,w {{ h w; t w; cx v,w; tdg w; cx u,w; t w; cx v,w; tdg w; h w; }}
        qubit a; qubit b; qubit c;
        if (choose) {{ {} }} else {{ {} }}",
        arms[0], arms[1]
    );
    let result = parse(&s).unwrap().optimize(&options).unwrap().qasm;
    let after = matrices(&result);
    let before = matrices(&s);
    assert_eq!(after.len(), 2, "{result}");
    for (i, (a, b)) in before.iter().zip(after.iter()).enumerate() {
        assert!(
            circuits_equiv(a, b, 1e-10),
            "arm {i}, {options:?}\n{s}\n{result}"
        );
    }
}

#[test]
fn every_pass_preserves_both_branch_unitaries() {
    let arms = [
        "ctrl @ swap c,b,a; ccx b,c,a; rel c,a,b; cz b,a; x b; x b; t c; h a;",
        "ctrl(2) @ z b,a,c; cp(pi/2) a,c; rx(pi/4) c; h c; rel b,c,a; h c; s a;",
    ];
    for pass in PassName::ALL
        .iter()
        .map(|(_, p, _)| *p)
        .chain([PassName::PhaseFoldSparse, PassName::PhaseFoldDense])
    {
        for parallel in [false, true] {
            check_paths(
                arms,
                Options {
                    passes: Some(vec![pass]),
                    parallel,
                    superopt: SuperOptBounds {
                        qubits: Some(2),
                        window_gates: Some(4),
                        murm_entries: Some(500),
                    },
                    ..Options::default()
                },
            );
        }
    }
}

#[test]
fn seeded_rewrite_round_trips() {
    let mut rng = StdRng::seed_from_u64(0x0031_0001);
    let gates = [
        "t b;",
        "tdg c;",
        "crz(2*pi) c,a;",
        "x a;",
        "z c;",
        "sx a;",
        "h c;",
        "swap a,b;",
        "cx b,c;",
        "cp(pi/3) b,c;",
        "negctrl @ x c,b;",
        "inv @ s a;",
        "ry(0.375) a;",
        "rx(π/7) c;",
        "rz(-pi/6) b;",
        "ctrl @ y b,c;",
        "ctrl @ rz(-pi/3) c,a;",
        "cswap b,a,c;",
        "p(1.5e-2) c;",
        "ccx a,c,b;",
        "ch c,b;",
        "crx(pi/4) b,c;",
        "cry(pi/3) a,c;",
        "y b;",
        "rel c,a,b;",
        "rel a,c,b;",
    ];
    for _ in 0..48 {
        let mut arm = || {
            let mut s = "h a; h a; ".to_owned();
            for _ in 0..24 {
                s.push_str(gates[rng.gen_range(0..gates.len())]);
                s.push(' ')
            }
            s.push_str("t a; t a; rx(pi/13) c;");
            s
        };
        check_paths(
            [&arm(), &arm()],
            Options {
                level: Level::O1,
                fixpoint: true,
                ..Options::default()
            },
        );
    }
}

#[test]
fn deeply_nested_input_is_bounded() {
    for (start, end) in [("if (true) {", "}"), ("while(false) ", ""), ("{", "}")] {
        let s = format!("{}x $0;{}", start.repeat(500), end.repeat(500));
        assert!(parse(&s).is_err());
    }
    assert!(parse(&format!("rz({}1{}) $0;", "(".repeat(500), ")".repeat(500))).is_err());
}

#[test]
fn runtime_indices_and_aliases_do_not_create_independent_wires() {
    let source = "qubit[2] q; for int i in [0:1] { x q[0]; z q[i]; x q[0]; }";
    assert_eq!(parse(source).unwrap().regions().len(), 3);
    let source = "qubit[2] q; let alias = q[1]; x q[1]; z alias; x q[1];";
    let p = parse(source).unwrap();
    let region = p.regions().next().unwrap();
    assert_eq!(region.num_qubits(), 1);
    assert_eq!(region.gates(), [Gate::x(0), Gate::z(0), Gate::x(0)]);
}

#[test]
fn bound_constants_do_not_leak_past_shadowing_or_classical_writes() {
    let s = "const float theta = pi / 4; qubit q; if (true) {
        float theta = 0.0; rz(theta) q; theta = 1.0; rz(theta) q;
    } rz(theta) q; rz(theta) q;";
    let p = parse(s).unwrap();
    assert_eq!(p.regions().len(), 3);
    for region in p.regions().take(2) {
        assert!(region.gates()[0].angle().unwrap().has_symbols());
    }
    let out = p
        .optimize(&Options {
            level: Level::O1,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(out.qasm.matches("rz(theta)").count(), 2);
    assert!(out.qasm.ends_with("s q;"));
}

#[test]
fn fixed_width_constants_wrap_and_truncate_before_gate_binding() {
    use crate::angle::Angle;
    let s = "qubit q; const angle[4] a = 7*pi/8; const angle[4] b = -pi/8;
             rz(a/2) q; crz(b) q,$1; rz(b+a) q; rz(-a) q;
             const angle[4] needs_rounding = pi/3; rz(needs_rounding) q;";
    let p = parse(s).unwrap();
    let c = p.regions().next().unwrap();
    assert_eq!(c.gates().len(), 4);
    for (gate, n) in c.gates().iter().zip([3, 15, 6, 9]) {
        assert_eq!(gate.angle().unwrap(), &Angle::pi_fraction(n, 8).unwrap());
    }
}

mod upstream;

#[test]
fn measured_blocks_preserve_full_channel_for_every_initial_store() {
    use crate::{circuit::Gate, semantics::channel::circuit_channel};

    // Expand the source bindings independently of the local bit numbering.
    // dst[0] aliases an overwritten bit. Other bits survive the entire block.
    fn expanded(body: &str) -> Circuit {
        let p = parse(body).unwrap();
        assert_eq!(p.regions.len(), 1);
        let r = &p.regions[0];
        assert_eq!(r.circuit.num_cbits(), 2);
        let mut out = Circuit::with_cbits(2, 4);
        let mut addresses = vec![];
        for gate in r.circuit.gates() {
            let mut gate = gate.map_qubits(|q| match r.names[q as usize].as_str() {
                "q[0]" => 0,
                "q[1]" => 1,
                name => panic!("unexpected wire {name}"),
            });
            if let Gate::measure { qubit, cbit } = &mut gate {
                addresses.push((*qubit, *cbit));
                *cbit = [3, 0][*cbit as usize];
            }
            out.apply(gate);
        }
        assert_eq!(addresses, [(0, 0), (1, 1), (1, 0)]);
        out
    }

    let source = r#"OPENQASM 3.1; include "stdgates.inc";
        qubit[2] q; bit[2] left; bit[2] right; let dst = right[1] ++ left[0];
        h q[0]; cx q[0],q[1]; t q[0];
        dst = measure q;
        tdg q[0]; h q[1]; s q[1];
        measure q[1] -> right[1];
        sdg q[1]; h q[0];"#;
    let converted_source = source
        .replace("cx q[0],q[1];", "ch q[0],q[1];")
        .replace("sdg q[1];", "sdg q[1]; sx q[1];");
    for (passes, to_clifford_t) in [
        (None, false),
        (Some(vec![PassName::PhaseFoldRand]), false),
        (Some(vec![PassName::PhaseFoldPauli]), false),
        (None, true),
    ] {
        let source = if to_clifford_t {
            &converted_source
        } else {
            source
        };
        let before = expanded(source);
        let options = Options {
            passes,
            to_clifford_t,
            level: Level::O3,
            ..Default::default()
        };
        let result = parse(source).unwrap().optimize(&options).unwrap();
        assert!(result.qasm.contains("dst = measure q;"));
        assert!(result.qasm.contains("measure q[1] -> right[1];"));
        let after = expanded(&result.qasm);
        if to_clifford_t {
            assert!(
                after.gate_set().is_subset(
                    crate::super_opt::BASE_GATE_SET
                        .union(crate::circuit::GateSet::singleton(GateKind::Measure))
                )
            );
        } else {
            assert!(
                after.gates().len() < before.gates().len(),
                "{}",
                result.qasm
            );
        }
        for initial in 0..16 {
            let bits = (0..4).map(|i| initial & (1 << i) != 0).collect::<Vec<_>>();
            let channel = |c| circuit_channel(c, &bits, Default::default()).unwrap();
            channel(&before).compare(&channel(&after)).unwrap();
        }
    }
}
