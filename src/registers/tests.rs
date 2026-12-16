use super::*;
#[test]
fn ordered_layouts_have_independent_spaces_and_skip_zero_width_ranges() {
    let layout = RegisterLayout::from_specs([
        RegisterSpec::classical("q", 1),
        RegisterSpec::quantum("empty", 0),
        RegisterSpec::quantum("data", 2),
        RegisterSpec::classical("c", 0),
        RegisterSpec::quantum("work", 1),
        RegisterSpec::classical("result", 2),
    ])
    .unwrap();
    assert_eq!((layout.num_qubits(), layout.num_cbits()), (3, 3));
    assert_eq!(
        layout
            .declarations()
            .iter()
            .map(|d| (d.name(), d.offset()))
            .collect::<Vec<_>>(),
        vec![
            ("q", 0),
            ("empty", 0),
            ("data", 0),
            ("c", 1),
            ("work", 2),
            ("result", 1)
        ]
    );
    assert_eq!(layout.quantum(0).unwrap().to_string(), "data[0]");
    assert_eq!(layout.quantum(2).unwrap().to_string(), "work[0]");
    assert_eq!(layout.classical(2).unwrap().to_string(), "result[1]");
    assert!(layout.quantum(3).is_none() && layout.classical(3).is_none());
    assert!(RegisterLayout::from_specs([]).unwrap().quantum(0).is_none());
    assert_ne!(layout, RegisterLayout::synthetic(3, 3).unwrap());
}
#[test]
fn names_counts_and_duplicates_are_validated_without_bit_sized_allocations() {
    for name in ["", "_q", "Upper", "a-b", "pi", "measure", "qreg"] {
        assert!(matches!(
            RegisterLayout::from_specs([RegisterSpec::quantum(name, 1)]),
            Err(RegisterError::InvalidIdentifier { .. })
        ));
    }
    assert!(matches!(
        RegisterLayout::from_specs([
            RegisterSpec::quantum("a", 0),
            RegisterSpec::classical("a", 0)
        ]),
        Err(RegisterError::DuplicateName { .. })
    ));
    assert!(RegisterLayout::synthetic(u32::MAX as usize, 1).is_ok());
    assert!(RegisterLayout::synthetic(1, usize::MAX).is_err());
    let wide = RegisterLayout::synthetic(1, u32::MAX as usize).unwrap();
    assert_eq!(
        wide.classical(u32::MAX - 1).unwrap().index,
        u32::MAX as usize - 1
    );
    assert!(wide.classical(u32::MAX).is_none());
}

use crate::circuit::{Circuit, CircuitError, Gate};
use crate::optimize::{Level, Options, PassName, SuperOptBounds, optimize};
use crate::pass::Pass;
use crate::super_opt::{MurmConfig, SuperOpt};
use crate::{
    cancel::CancelGates,
    cnot_min::CnotMin,
    decompose::{DecomposeCz, DecomposeRotations, DecomposeToffoli},
    phase_fold_pauli::PhaseFoldPauli,
    phase_fold_rand::PhaseFoldRand,
    qasm,
};

fn fixture() -> Circuit {
    Circuit::from_qasm(
        "OPENQASM 2.0;
creg untouched[1]; qreg c[1]; creg result[1]; qreg work[1];
creg q[1]; qreg spare[1]; qreg empty[0]; creg empty_result[0];
h c[0]; h c[0]; t c[0]; cx c[0],work[0]; t work[0];
measure work[0] -> q[0]; measure c[0] -> result[0];
h work[0]; measure work[0] -> result[0];",
    )
    .unwrap()
}

fn preserved(input: &Circuit, output: &Circuit) {
    assert_eq!(input.register_layout(), output.register_layout());
    assert!(
        std::ptr::eq(input.register_layout(), output.register_layout()),
        "whole-circuit passes must share the layout"
    );
    output.validate_operands().unwrap();
    let restored = Circuit::from_qasm(&output.try_to_qasm().unwrap()).unwrap();
    assert_eq!(restored.register_layout(), input.register_layout());
    assert_eq!(restored.gates, output.gates);
}

#[test]
fn checked_construction_and_serialization_reject_both_operand_spaces() {
    let input = fixture();
    assert!(matches!(
        input.with_gates(vec![Gate::h(3)]),
        Err(CircuitError::QuantumOperand {
            gate: 0,
            qubit: 3,
            ..
        })
    ));
    assert!(matches!(
        Circuit::from_parts(
            input.shared_layout(),
            vec![Gate::measure { qubit: 1, cbit: 3 }]
        ),
        Err(CircuitError::ClassicalOperand {
            gate: 0,
            cbit: 3,
            ..
        })
    ));
    for gate in [Gate::reset(3), Gate::measure { qubit: 0, cbit: 3 }] {
        let mut invalid = input.empty_like();
        invalid.apply(Gate::t(0));
        invalid.apply(gate);
        let error = invalid.try_to_qasm().unwrap_err().to_string();
        assert!(error.contains("gate 1"), "{error}");
        assert!(qasm::try_serialize_flattened(&invalid).is_err());
    }
    assert!(Circuit::try_new(usize::MAX).is_err());
    assert!(Circuit::try_with_cbits(1, usize::MAX).is_err());
    assert!(matches!(
        Circuit::from_registers([
            RegisterSpec::quantum("a", 1),
            RegisterSpec::quantum("b", usize::MAX)
        ]),
        Err(RegisterError::CountOverflow { .. })
    ));
}

#[test]
fn declaration_validation_is_complete_and_duplicates_have_source_locations() {
    for body in [
        "qreg data",
        "creg flags",
        "qregdata[1]",
        "qreg data[1] garbage",
        "qreg data]1[",
        "qreg data[1][2]",
        "qreg data[-1]",
        "creg flags[+1]",
        "qreg data[]",
        "qreg _data[1]",
        "qreg Data[1]",
        "creg measure[1]",
        "qreg π[1]",
        "creg result[4294967296]",
        "qreg a[4294967295]; qreg b[1]",
        "creg a[4294967295]; creg b[1]",
        "qreg data[99999999999999999999999999]",
    ] {
        assert!(
            Circuit::from_qasm(&format!("OPENQASM 2.0;\n{body};")).is_err(),
            "{body}"
        );
    }
    for declarations in [
        "qreg a[1];\nqreg a[2];",
        "creg a[0];\ncreg a[0];",
        "qreg a[0];\ncreg a[0];",
    ] {
        let error = Circuit::from_qasm(&format!("OPENQASM 2.0;\n{declarations}")).unwrap_err();
        assert!(
            error.contains("line 3") && error.contains("line 2") && error.contains("duplicate"),
            "{error}"
        );
    }
    for body in [
        "qreg data[1]; h data[0]; qreg extra[0];",
        "qreg data[1]; h data[0]; creg flags[0];",
        "qreg data[1]; h data[1];",
        "qreg data[1]; creg flags[1]; measure data[0] -> flags[1];",
    ] {
        assert!(Circuit::from_qasm(body).is_err(), "{body}");
    }
}

#[test]
fn explicit_flat_export_and_empty_layouts_have_distinct_interfaces() {
    let input = fixture();
    let named = input.to_qasm();
    assert!(named.contains("creg untouched[1];\nqreg c[1];\ncreg result[1];\nqreg work[1];\ncreg q[1];\nqreg spare[1];\nqreg empty[0];\ncreg empty_result[0];"));
    assert!(named.contains("measure work[0] -> q[0];"));
    let flat = Circuit::from_qasm(&qasm::serialize_flattened(&input)).unwrap();
    assert_ne!(flat.register_layout(), input.register_layout());
    assert_eq!(flat.gates, input.gates);
    assert_eq!(input.to_qasm(), named);
    assert!(
        !Circuit::from_qasm("OPENQASM 2.0;")
            .unwrap()
            .to_qasm()
            .contains("qreg")
    );
    assert!(Circuit::new(0).to_qasm().contains("qreg q[0];"));
    let zero = Circuit::from_qasm("creg a[0]; qreg b[0];").unwrap();
    preserved(&zero, &CancelGates.run(&zero));
    assert!(zero.to_qasm().contains("creg a[0];\nqreg b[0];"));
}

#[test]
fn every_native_gate_and_export_expansion_uses_named_addresses() {
    let gates = "p(0.23) a[0]; y a[0]; sx b[0]; rx(-0.37) c[0]; ry(0.83) a[0]; rz(0.7) b[0]; swap a[0],c[0]; cy a[0],b[0]; cp(0.71) c[0],b[0]; crx(0.23) a[0],c[0]; cry(-0.49) b[0],a[0]; crz(0.61) c[0],b[0]; ch a[0],b[0]; cswap c[0],a[0],b[0]; ccx a[0],b[0],c[0]; ccz c[0],b[0],a[0]; cz b[0],c[0];";
    let input = Circuit::from_qasm(&format!(
        "qreg a[1]; creg flag[1]; qreg b[1]; qreg c[1]; {gates}"
    ))
    .unwrap();
    let serialized = input.to_qasm();
    assert!(!serialized.contains("q["));
    let output = Circuit::from_qasm(&serialized).unwrap();
    assert_eq!(input.register_layout(), output.register_layout());
    assert!(crate::unitary::circuits_equiv(&input, &output, 1e-10));
    let mut measured = input.empty_like();
    measured.apply(Gate::measure { qubit: 2, cbit: 0 });
    measured.apply(Gate::reset(1));
    assert!(
        measured
            .to_qasm()
            .contains("measure c[0] -> flag[0];\nreset b[0];")
    );
}

#[test]
fn standalone_passes_preserve_the_interface_and_exact_classical_channels() {
    use crate::semantics::channel::{ChannelLimits, circuit_channel};
    let input = fixture();
    let superopt = SuperOpt::new(2, 4, MurmConfig::new(2, 3, 500)).unwrap();
    let converted = crate::clifford_t::ToCliffordT::default()
        .try_run(&input)
        .unwrap();
    preserved(&input, &converted);
    let raw = superopt.run(&input).unwrap().circuit;
    preserved(&input, &raw);
    let cnot = CnotMin::default();
    let rotations = DecomposeRotations { epsilon: 1e-3 };
    let passes: [&dyn Pass; 8] = [
        &CancelGates,
        &PhaseFoldPauli,
        &PhaseFoldRand,
        &cnot,
        &DecomposeCz,
        &DecomposeToffoli,
        &rotations,
        &superopt,
    ];
    for pass in passes {
        let output = pass.run(&input);
        preserved(&input, &output);
        for bits in 0..8 {
            let initial = (0..3).map(|i| bits & (1 << i) != 0).collect::<Vec<_>>();
            let expected = circuit_channel(&input, &initial, ChannelLimits::default()).unwrap();
            let actual = circuit_channel(&output, &initial, ChannelLimits::default()).unwrap();
            assert_eq!(
                actual.compare(&expected),
                Ok(()),
                "{} initial={initial:?}",
                pass.name()
            );
        }
        for empty in [
            input.empty_like(),
            Circuit::from_qasm("creg flag[0]; qreg data[0];").unwrap(),
            Circuit::from_qasm("OPENQASM 2.0;").unwrap(),
        ] {
            preserved(&empty, &pass.run(&empty));
        }
    }
}

#[test]
fn driver_matrix_covers_levels_pipelines_fixpoints_parallelism_and_decomposition() {
    let input = Circuit::from_qasm("creg unused[1]; qreg data[2]; creg flag[1]; qreg work[1]; qreg empty[0]; h data[0]; h data[0]; cx data[1],work[0]; cx data[1],work[0]; rz(pi/4) data[0]; rx(pi/2) work[0]; ry(0.3) data[1]; cz data[0],work[0]; ccx data[0],data[1],work[0]; measure work[0] -> flag[0]; reset data[1];").unwrap();
    let bounds = SuperOptBounds {
        qubits: Some(2),
        window_gates: Some(4),
        murm_entries: Some(500),
    };
    for level in [Level::O1, Level::O2, Level::O3, Level::Osuper] {
        for parallel in [false, true] {
            for (rotations, cz, ccx) in [
                (false, false, false),
                (true, false, false),
                (false, true, false),
                (false, false, true),
                (true, true, true),
            ] {
                let options = Options {
                    level,
                    parallel,
                    superopt: bounds,
                    decompose_rotations: rotations,
                    decompose_cz: cz,
                    decompose_ccx: ccx,
                    rz_epsilon: 1e-3,
                    ..Default::default()
                };
                preserved(&input, &optimize(&input, &options).unwrap().0);
            }
        }
    }
    for parallel in [false, true] {
        for fixpoint in [false, true] {
            let options = Options {
                parallel,
                fixpoint,
                superopt: bounds,
                rz_epsilon: 1e-3,
                passes: Some(vec![
                    PassName::DecomposeToffoli,
                    PassName::DecomposeCz,
                    PassName::DecomposeRotations,
                    PassName::PhaseFoldRand,
                    PassName::CnotMin,
                    PassName::SuperOpt,
                    PassName::CancelGates,
                ]),
                ..Default::default()
            };
            preserved(&input, &optimize(&input, &options).unwrap().0);
            let canceled = fixture().with_gates(vec![Gate::h(0), Gate::h(0)]).unwrap();
            let output = optimize(&canceled, &options).unwrap().0;
            preserved(&canceled, &output);
            if !parallel {
                assert!(output.gates.is_empty());
            }
            assert!(crate::unitary::circuits_equiv(&canceled, &output, 1e-10));
            for empty in [
                input.empty_like(),
                Circuit::from_qasm("creg flag[0]; qreg data[0];").unwrap(),
                Circuit::from_qasm("OPENQASM 2.0;").unwrap(),
            ] {
                preserved(&empty, &optimize(&empty, &options).unwrap().0);
            }
        }
    }
}

#[test]
fn pbc_retains_named_storage_through_weight_bounds_frames_and_optimization() {
    use crate::pbc::{OptimizeOptions, PbcCircuit, to_pbc};
    use crate::semantics::channel::{ChannelLimits, circuit_channel, pbc_channel};
    let input = fixture();
    for bound in [
        None,
        std::num::NonZeroUsize::new(1),
        std::num::NonZeroUsize::new(2),
    ] {
        let mut pbc = to_pbc(&input, bound).unwrap();
        assert!(std::ptr::eq(input.register_layout(), pbc.register_layout()));
        let text = pbc.to_text().unwrap();
        assert!(text.starts_with("pbc 0.1\n"));
        assert!(!text.contains("qreg") && !text.contains("creg"));
        for optimize in [false, true] {
            if optimize {
                pbc.optimize_rotations(OptimizeOptions {
                    clifford_to_frame: bound.is_none(),
                    ..Default::default()
                })
                .unwrap();
            }
            assert_eq!(pbc.register_layout(), input.register_layout());
            for initial in [
                &[false, false, false][..],
                &[true, true, true][..],
                &[true, false, true][..],
            ] {
                let expected = circuit_channel(&input, initial, ChannelLimits::default()).unwrap();
                let actual = pbc_channel(&pbc, initial, ChannelLimits::default()).unwrap();
                assert_eq!(actual.compare(&expected), Ok(()));
            }
        }
    }
    let empty = input.empty_like();
    assert_eq!(
        to_pbc(&empty, None).unwrap().register_layout(),
        empty.register_layout()
    );
    let direct = PbcCircuit::from_registers([
        RegisterSpec::quantum("data", 1),
        RegisterSpec::classical("flag", 0),
    ])
    .unwrap();
    assert_eq!(direct.register_layout().declarations()[1].name(), "flag");
}

#[test]
fn generated_partitions_do_not_change_optimization_or_flat_semantics() {
    use rand::{Rng, SeedableRng, rngs::StdRng};
    let mut rng = StdRng::seed_from_u64(0x7265676973746572);
    let options = Options {
        level: Level::O3,
        superopt: SuperOptBounds {
            qubits: Some(2),
            window_gates: Some(4),
            murm_entries: Some(500),
        },
        ..Default::default()
    };
    for case in 0..24 {
        let gates = (0..24)
            .map(|_| match rng.gen_range(0..5) {
                0 => Gate::h(rng.gen_range(0..3)),
                1 => Gate::t(rng.gen_range(0..3)),
                2 => Gate::tdg(rng.gen_range(0..3)),
                3 => Gate::x(rng.gen_range(0..3)),
                _ => {
                    let a = rng.gen_range(0..3);
                    Gate::cnot {
                        control: a,
                        target: (a + 1) % 3,
                    }
                }
            })
            .collect::<Vec<_>>();
        let flat = Circuit::with_cbits(3, 3).with_gates(gates.clone()).unwrap();
        let expected = optimize(&flat, &options).unwrap().0;
        for partition in 0..3 {
            let mut specs = vec![
                RegisterSpec::classical(format!("unused_{case}_{partition}"), 1),
                RegisterSpec::quantum("empty", 0),
            ];
            let mut remaining = 3;
            while remaining != 0 {
                let size = rng.gen_range(1..=remaining);
                specs.push(RegisterSpec::quantum(format!("data_{}", specs.len()), size));
                specs.push(RegisterSpec::classical(format!("flags_{}", specs.len()), 0));
                remaining -= size;
            }
            specs.push(RegisterSpec::classical("result", 2));
            let named = Circuit::from_registers(specs)
                .unwrap()
                .with_gates(gates.clone())
                .unwrap();
            let output = optimize(&named, &options).unwrap().0;
            preserved(&named, &output);
            assert_eq!(
                output.gates, expected.gates,
                "case {case} partition {partition}"
            );
            assert!(crate::unitary::circuits_equiv(&named, &output, 1e-10));
        }
    }
}

#[test]
fn broadcast_measurement_and_reset_serialize_named_local_indices() {
    let input = Circuit::from_qasm("creg unused[1]; qreg lead[1]; creg flags[2]; qreg data[2]; qreg zero[0]; reset data; measure data -> flags; measure data[1] -> flags[0];").unwrap();
    assert_eq!(
        input.gates,
        vec![
            Gate::reset(1),
            Gate::reset(2),
            Gate::measure { qubit: 1, cbit: 1 },
            Gate::measure { qubit: 2, cbit: 2 },
            Gate::measure { qubit: 2, cbit: 1 }
        ]
    );
    let output = CancelGates.run(&input);
    preserved(&input, &output);
    let text = output.to_qasm();
    assert!(text.contains("reset data[0];\nreset data[1];"));
    assert!(text.contains(
        "measure data[0] -> flags[0];\nmeasure data[1] -> flags[1];\nmeasure data[1] -> flags[0];"
    ));
}

#[test]
fn controlled_rotation_expansion_keeps_the_original_cross_register_addresses() {
    let input = Circuit::from_qasm("creg unused[1]; qreg data[1]; qreg work[1]; qreg spare[0]; p(pi/4) work[0]; crx(pi/2) data[0],work[0]; cry(-pi/2) work[0],data[0]; crz(pi/4) data[0],work[0]; cp(pi/4) work[0],data[0];").unwrap();
    let output = DecomposeRotations { epsilon: 1e-3 }.run(&input);
    preserved(&input, &output);
    assert!(crate::unitary::circuits_equiv(&input, &output, 1e-3));
    assert!(!output.to_qasm().contains("q["));
}

mod extensive;

#[test]
fn checked_replacement_rejects_repeated_operands() {
    let parent = fixture();
    assert_eq!(
        parent
            .with_gates(vec![
                Gate::h(1),
                Gate::cnot {
                    control: 0,
                    target: 0
                }
            ])
            .unwrap_err(),
        CircuitError::RepeatedOperand { gate: 1 }
    );
}

#[test]
fn sdk_numeric_and_exact_lowering_share_named_addresses() {
    let input = Circuit::from_qasm("qreg data[1]; creg result[1]; qreg work[1]; creg empty[0]; rz(pi/4) data[0]; rx(0.5) work[0]; measure work[0] -> result[0];").unwrap();
    let lowered = crate::angle::lower_exact_rotations(&input);
    preserved(&input, &lowered);
    let sdk = qasm::serialize_sdk(&input).unwrap();
    let lossy = qasm::serialize_numeric_lossy(&input).unwrap();
    assert_eq!(lossy.uncertified_conversions, 0);
    for text in [sdk, lossy.qasm] {
        let restored = qasm::parse_numeric_sdk(&text).unwrap();
        assert_eq!(restored.register_layout(), input.register_layout());
        assert!(text.contains("measure work[0] -> result[0];"));
        assert!(text.contains("rx(0.5) work[0];"));
    }
    let input = Circuit::from_qasm("qreg data[1]; qreg work[1]; rx(pi/7) work[0];").unwrap();
    let lossy = qasm::serialize_numeric_lossy(&input).unwrap();
    assert_eq!(lossy.uncertified_conversions, 1);
    assert_eq!(
        qasm::parse_numeric_sdk(&lossy.qasm)
            .unwrap()
            .register_layout(),
        input.register_layout()
    );
}

#[test]
fn helper_name_is_not_captured_by_ccz_definition() {
    let input =
        Circuit::from_qasm("qreg ccz[1]; qreg work[2]; ccz work[0],ccz[0],work[1];").unwrap();
    let text = input.try_to_qasm().unwrap();
    assert!(!text.contains("gate ccz"));
    assert!(text.contains("ccx work[0],ccz[0],work[1];"));
    let restored = Circuit::from_qasm(&text).unwrap();
    assert_eq!(restored.register_layout(), input.register_layout());
    assert!(crate::unitary::circuits_equiv(&input, &restored, 1e-12));
    assert_eq!(qasm::emitted_gate_names(&input), ["h", "ccx"]);
}

#[test]
fn region_backends_cannot_substitute_an_unrelated_layout_of_equal_size() {
    let program = qasm::parse_program("qreg data[2]; h data[0];").unwrap();
    let result = program.rewrite_regions(|region| {
        let alternate = Circuit::from_registers([RegisterSpec::quantum("elsewhere", 1)]).unwrap();
        assert_eq!(region.num_qubits(), alternate.num_qubits());
        Ok(alternate.with_gates(region.gates().to_vec()).unwrap())
    });
    assert!(result.is_err());
}

#[test]
fn numeric_only_export_reports_a_library_conflict_without_renaming() {
    let input = Circuit::from_qasm("qreg x[1]; h x[0];").unwrap();
    assert!(
        qasm::serialize_sdk(&input)
            .unwrap_err()
            .contains("register 'x'")
    );
    assert!(input.try_to_qasm().unwrap().contains("U(pi/2,0,pi) x[0];"));
    assert!(
        qasm::try_serialize_flattened(&input)
            .unwrap()
            .contains("h q[0];")
    );
}
