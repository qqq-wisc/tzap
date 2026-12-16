//! Independent address oracles, exhaustive operand cases, and bounded semantic stress.
use super::*;
use crate::circuit::{GateKind, qubit_operands};
use rand::{Rng, SeedableRng, rngs::StdRng};
use std::fmt::Write;

// The flat file carries only q/c IDs. Retain the layout separately, just as
// a caller sending a circuit through a flat-only tool would have to do.
fn through_flat_qasm(input: &Circuit) -> Circuit {
    let layout = input.shared_layout();
    let text = qasm::try_serialize_flattened(input).unwrap();
    let flat = Circuit::from_qasm(&text).unwrap();
    let mut expected = vec![RegisterSpec::quantum("q", input.num_qubits())];
    if input.num_cbits() != 0 {
        expected.push(RegisterSpec::classical("c", input.num_cbits()));
    }
    assert_eq!(
        flat.register_layout(),
        &RegisterLayout::from_specs(expected).unwrap()
    );
    let restored = Circuit::from_parts(layout, flat.into_gates()).unwrap();
    let named = restored.try_to_qasm().unwrap();
    assert_eq!(named, input.try_to_qasm().unwrap());
    let parsed = Circuit::from_qasm(&named).unwrap();
    assert_eq!(parsed.register_layout(), input.register_layout());
    assert_eq!(parsed.gates(), restored.gates());
    assert_eq!(qasm::serialize_flattened(&parsed), text);
    parsed
}

/// Deliberately expands small TEST layouts to a dense address oracle. Production
/// lookup uses range indexes, so this does not repeat its binary-search algorithm.
fn dense_addresses(specs: &[RegisterSpec], kind: RegisterKind) -> Vec<(String, usize)> {
    specs
        .iter()
        .filter(|s| s.kind == kind)
        .flat_map(|s| (0..s.size).map(|i| (s.name.clone(), i)))
        .collect()
}

fn named_partition(qsizes: &[usize], csizes: &[usize]) -> Vec<RegisterSpec> {
    let mut specs = vec![RegisterSpec::quantum("zero_front", 0)];
    for index in 0..qsizes.len().max(csizes.len()) {
        if let Some(&size) = csizes.get(index) {
            specs.push(RegisterSpec::classical(
                if index == 0 {
                    "q".into()
                } else {
                    format!("flag_{index}")
                },
                size,
            ));
        }
        specs.push(RegisterSpec::classical(format!("zero_c_{index}"), 0));
        if let Some(&size) = qsizes.get(index) {
            specs.push(RegisterSpec::quantum(
                if index == 0 {
                    "c".into()
                } else {
                    format!("work_{index}")
                },
                size,
            ));
        }
        specs.push(RegisterSpec::quantum(format!("zero_q_{index}"), 0));
    }
    specs.push(RegisterSpec::classical("zero_back", 0));
    specs
}

fn four_declaration_layouts() -> impl Iterator<Item = Vec<RegisterSpec>> {
    (0..6usize.pow(4)).map(|mut digits| {
        (0..4)
            .map(|index| {
                let choice = digits % 6;
                digits /= 6;
                RegisterSpec {
                    kind: if choice < 3 {
                        RegisterKind::Quantum
                    } else {
                        RegisterKind::Classical
                    },
                    name: format!("storage_{index}"),
                    size: choice % 3,
                }
            })
            .collect()
    })
}

#[test]
fn exhaustive_four_declaration_layouts_match_an_independent_dense_address_oracle() {
    for (code, specs) in four_declaration_layouts().enumerate() {
        let layout = RegisterLayout::from_specs(specs.clone()).unwrap();
        let mut offsets = [0, 0];
        for (spec, decl) in specs.iter().zip(layout.declarations()) {
            let slot = usize::from(spec.kind == RegisterKind::Classical);
            assert_eq!(
                (decl.kind(), decl.name(), decl.size(), decl.offset()),
                (spec.kind, spec.name.as_str(), spec.size, offsets[slot]),
                "layout {code}"
            );
            offsets[slot] += spec.size;
        }
        assert_eq!(
            (layout.num_qubits(), layout.num_cbits()),
            (offsets[0], offsets[1])
        );
        for kind in [RegisterKind::Quantum, RegisterKind::Classical] {
            let oracle = dense_addresses(&specs, kind);
            for (id, (name, index)) in oracle.iter().enumerate() {
                let address = match kind {
                    RegisterKind::Quantum => layout.quantum(id as u32),
                    RegisterKind::Classical => layout.classical(id as u32),
                }
                .unwrap();
                assert_eq!(
                    (address.declaration.name(), address.index),
                    (name.as_str(), *index),
                    "layout {code}, {kind:?}, ID {id}"
                );
            }
            for id in [oracle.len() as u32, oracle.len() as u32 + 1, u32::MAX] {
                assert!(
                    match kind {
                        RegisterKind::Quantum => layout.quantum(id),
                        RegisterKind::Classical => layout.classical(id),
                    }
                    .is_none(),
                    "layout {code}, {kind:?}, ID {id}"
                );
            }
        }
        let empty = Circuit::from_registers(specs).unwrap();
        assert!(through_flat_qasm(&empty).gates().is_empty());
    }
}

#[test]
fn all_measurement_pairs_survive_flat_qasm_for_every_four_declaration_layout() {
    for (code, specs) in four_declaration_layouts().enumerate() {
        // Generate the source from declaration-local addresses and the expected
        // operands independently from enumeration order, without using offsets.
        let mut source = String::new();
        for spec in &specs {
            writeln!(
                source,
                "{} {}[{}];",
                spec.kind.keyword(),
                spec.name,
                spec.size
            )
            .unwrap();
        }
        let quantum = dense_addresses(&specs, RegisterKind::Quantum);
        let classical = dense_addresses(&specs, RegisterKind::Classical);
        let mut gates = Vec::new();
        for (q, (qn, qi)) in quantum.iter().enumerate() {
            writeln!(source, "reset {qn}[{qi}];").unwrap();
            gates.push(Gate::reset(q as u32));
            for (c, (cn, ci)) in classical.iter().enumerate().rev() {
                writeln!(source, "measure {qn}[{qi}] -> {cn}[{ci}];").unwrap();
                gates.push(Gate::measure {
                    qubit: q as u32,
                    cbit: c as u32,
                });
            }
        }
        let input = Circuit::from_qasm(&source).unwrap();
        assert_eq!(
            input.register_layout(),
            &RegisterLayout::from_specs(specs).unwrap(),
            "layout {code}"
        );
        assert_eq!(input.gates(), gates, "layout {code}\n{source}");
        let restored = through_flat_qasm(&input);
        assert_eq!(restored.gates(), gates, "layout {code}");
        assert!(
            restored.to_qasm().ends_with(&source),
            "layout {code}\n{source}"
        );
    }
}

/// Exhaustive match forces each future native gate to acquire these tests.
fn specimen(kind: GateKind, [a, b, c]: [u32; 3], angle: f64, cbit: u32) -> Gate {
    let angle = crate::angle::Angle::from_f64(angle).unwrap();
    match kind {
        GateKind::Custom => Gate::Custom(crate::circuit::CustomGate {
            definition: std::sync::Arc::new(crate::circuit::CustomDefinition {
                name: "triple".into(),
                arity: 3,
                body: vec![
                    Gate::h(0),
                    Gate::cnot {
                        control: 1,
                        target: 2,
                    },
                    Gate::p(angle, 2),
                ],
            }),
            operands: [a, b, c],
        }),
        GateKind::H => Gate::h(a),
        GateKind::X => Gate::x(a),
        GateKind::Z => Gate::z(a),
        GateKind::S => Gate::s(a),
        GateKind::Sdg => Gate::sdg(a),
        GateKind::T => Gate::t(a),
        GateKind::Tdg => Gate::tdg(a),
        GateKind::Y => Gate::y(a),
        GateKind::Sx => Gate::sx(a),
        GateKind::Rz => Gate::rz(angle, a),
        GateKind::P => Gate::p(angle, a),
        GateKind::Rx => Gate::rx(angle, a),
        GateKind::Ry => Gate::ry(angle, a),
        GateKind::Cx => Gate::cnot {
            control: a,
            target: b,
        },
        GateKind::Cz => Gate::cz {
            control: a,
            target: b,
        },
        GateKind::Cy => Gate::cy {
            control: a,
            target: b,
        },
        GateKind::Ch => Gate::ch {
            control: a,
            target: b,
        },
        GateKind::Swap => Gate::swap(a, b),
        GateKind::Cp => Gate::cp {
            lambda: angle,
            control: a,
            target: b,
        },
        GateKind::Crx => Gate::crx {
            theta: angle,
            control: a,
            target: b,
        },
        GateKind::Cry => Gate::cry {
            theta: angle,
            control: a,
            target: b,
        },
        GateKind::Crz => Gate::crz {
            theta: angle,
            control: a,
            target: b,
        },
        GateKind::Ccx => Gate::ccx {
            control1: a,
            control2: b,
            target: c,
        },
        GateKind::Ccz => Gate::ccz {
            control1: a,
            control2: b,
            target: c,
        },
        GateKind::Cswap => Gate::cswap {
            control: a,
            first: b,
            second: c,
        },
        GateKind::Measure => Gate::measure { qubit: a, cbit },
        GateKind::Reset => Gate::reset(a),
    }
}

#[test]
fn every_gate_round_trips_all_wire_permutations_and_register_partitions() {
    let permutations = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let partitions = [vec![3], vec![1, 2], vec![2, 1], vec![1, 1, 1]];
    let mut cases = 0;
    for qsizes in &partitions {
        for csizes in &partitions {
            let specs = named_partition(qsizes, csizes);
            let quantum = dense_addresses(&specs, RegisterKind::Quantum);
            let classical = dense_addresses(&specs, RegisterKind::Classical);
            let parent = Circuit::from_registers(specs).unwrap();
            for kind in GateKind::ALL {
                for ids in permutations {
                    for angle in [-2.3, 0.37] {
                        let gate = specimen(kind, ids, angle, ids[2]);
                        let input = parent.with_gates(vec![gate.clone()]).unwrap();
                        let text = input.try_to_qasm().unwrap();
                        let output = through_flat_qasm(&input);
                        assert_eq!(input.register_layout(), output.register_layout());
                        if let Gate::measure { qubit, cbit } = gate {
                            let (qn, qi) = &quantum[qubit as usize];
                            let (cn, ci) = &classical[cbit as usize];
                            assert!(text.contains(&format!("measure {qn}[{qi}] -> {cn}[{ci}];")));
                            assert_eq!(output.gates, input.gates);
                        } else if let Gate::reset(qubit) = gate {
                            let (name, index) = &quantum[qubit as usize];
                            assert!(text.contains(&format!("reset {name}[{index}];")));
                            assert_eq!(output.gates, input.gates);
                        } else {
                            assert!(
                                crate::unitary::circuits_equiv(&input, &output, 1e-11),
                                "{kind:?} {ids:?} q={qsizes:?} c={csizes:?}\n{text}"
                            );
                        }
                        cases += 1;
                    }
                }
            }
        }
    }
    assert_eq!(cases, 4 * 4 * GateKind::ALL.len() * 6 * 2);
}

#[test]
fn every_quantum_operand_position_is_checked_before_any_serialization() {
    let parent = Circuit::from_registers(named_partition(&[1, 2], &[2, 1])).unwrap();
    let mut checked = 0;
    for kind in GateKind::ALL {
        let gate = specimen(kind, [0, 1, 2], 0.37, 2);
        let (arity, ids) = qubit_operands(&gate);
        for &bad_role in &ids[..arity] {
            for bad_id in [3, u32::MAX] {
                let invalid_gate = gate.map_qubits(|id| if id == bad_role { bad_id } else { id });
                let gates = vec![Gate::h(0), Gate::t(1), invalid_gate];
                let expected = CircuitError::QuantumOperand {
                    gate: 2,
                    qubit: bad_id,
                    num_qubits: 3,
                };
                assert_eq!(
                    parent.with_gates(gates.clone()).unwrap_err(),
                    expected,
                    "{kind:?} role {bad_role}"
                );
                assert_eq!(
                    Circuit::from_parts(parent.shared_layout(), gates.clone()).unwrap_err(),
                    expected
                );
                let mut unchecked = parent.empty_like();
                unchecked.gates = gates;
                for error in [
                    unchecked.try_to_qasm().unwrap_err(),
                    qasm::try_serialize_flattened(&unchecked).unwrap_err(),
                ] {
                    assert_eq!(
                        error,
                        qasm::QasmWriteError::InvalidOperand(expected.clone())
                    );
                    assert!(std::error::Error::source(&error).is_some());
                }
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 90);
    assert!(parent.gates.is_empty());
}

#[test]
fn flat_qasm_reaches_the_last_valid_qubit_and_classical_bit() {
    let input = Circuit::from_qasm(
        "qreg data[4294967294]; creg flag[1]; qreg data1[1]; creg flags[4294967294];
         cx data[4294967293],data1[0];
         measure data1[0] -> flags[4294967293];",
    )
    .unwrap();
    let flat = qasm::serialize_flattened(&input);
    assert!(flat.contains("cx q[4294967293],q[4294967294];"));
    assert!(flat.contains("measure q[4294967294] -> c[4294967294];"));
    assert_eq!(through_flat_qasm(&input).gates(), input.gates());
}

#[test]
fn maximum_classical_addresses_remain_named_without_bit_sized_storage() {
    use crate::pbc::to_pbc;
    let parent = Circuit::from_registers([
        RegisterSpec::classical("head", 1),
        RegisterSpec::quantum("data", 1),
        RegisterSpec::classical("zero", 0),
        RegisterSpec::classical("tail", u32::MAX as usize - 1),
        RegisterSpec::classical("end", 0),
    ])
    .unwrap();
    assert_eq!(parent.register_layout().declarations().len(), 5);
    let input = parent
        .with_gates(vec![Gate::measure {
            qubit: 0,
            cbit: u32::MAX - 1,
        }])
        .unwrap();
    let text = input.to_qasm();
    assert!(text.contains("measure data[0] -> tail[4294967293];"));
    let restored = through_flat_qasm(&input);
    assert_eq!(restored.register_layout(), input.register_layout());
    assert_eq!(restored.gates, input.gates);
    let converted = to_pbc(&input, None).unwrap();
    assert_eq!(converted.register_layout(), input.register_layout());
    assert!(converted.to_text().unwrap().contains("-> c4294967294"));
    let invalid = vec![Gate::measure {
        qubit: 0,
        cbit: u32::MAX,
    }];
    assert!(matches!(
        input.with_gates(invalid),
        Err(CircuitError::ClassicalOperand { cbit: u32::MAX, .. })
    ));
}

#[test]
fn thousands_of_registers_round_trip_every_bit_and_reversed_classical_destinations() {
    let mut specs = Vec::new();
    let n = 4096u32;
    for index in 0..n {
        specs.push(RegisterSpec::classical(format!("result_{index}"), 1));
        if index % 7 == 0 {
            specs.push(RegisterSpec::quantum(format!("zero_{index}"), 0));
        }
        specs.push(RegisterSpec::quantum(format!("data_{index}"), 1));
    }
    let input = Circuit::from_registers(specs)
        .unwrap()
        .with_gates(
            (0..n)
                .flat_map(|id| {
                    [
                        Gate::h(id),
                        Gate::measure {
                            qubit: id,
                            cbit: n - 1 - id,
                        },
                    ]
                })
                .collect(),
        )
        .unwrap();
    let text = input.to_qasm();
    for id in 0..n {
        assert!(
            text.contains(&format!(
                "measure data_{id}[0] -> result_{}[0];",
                n - 1 - id
            )),
            "bit {id}"
        );
    }
    preserved(&input, &CancelGates.run(&input));
    let restored = through_flat_qasm(&input);
    assert_eq!(input.gates, restored.gates);
    assert_eq!(input.register_layout(), restored.register_layout());
}

#[test]
fn cloned_layouts_are_shared_across_threads_while_gate_edits_are_independent() {
    let original = fixture();
    let expected = original.to_qasm();
    std::thread::scope(|scope| {
        let handles = (0..8)
            .map(|index| {
                let mut worker = original.clone();
                let parent = &original;
                scope.spawn(move || {
                    assert!(std::ptr::eq(
                        parent.register_layout(),
                        worker.register_layout()
                    ));
                    worker.gates.push(Gate::x((index % 3) as u32));
                    let restored = Circuit::from_qasm(&worker.to_qasm()).unwrap();
                    assert_eq!(restored.register_layout(), parent.register_layout());
                    assert_eq!(restored.gates, worker.gates);
                    assert_eq!(worker.gates.len(), parent.gates.len() + 1);
                })
            })
            .collect::<Vec<_>>();
        for handle in handles {
            handle.join().unwrap();
        }
    });
    assert_eq!(original.to_qasm(), expected);
}

#[test]
fn seeded_measurement_circuits_preserve_exact_channels_through_pipeline_and_pbc_matrices() {
    use crate::pbc::{OptimizeOptions, to_pbc};
    use crate::semantics::channel::{ChannelLimits, circuit_channel, pbc_channel};
    let seed = 0x7265676368616e6e;
    let mut rng = StdRng::seed_from_u64(seed);
    let bounds = SuperOptBounds {
        qubits: Some(2),
        window_gates: Some(4),
        murm_entries: Some(500),
    };
    let mut comparisons = 0;
    for case in 0..12 {
        let qsizes: &[usize] = if case % 2 == 0 { &[1, 1] } else { &[2] };
        let csizes: &[usize] = match (case / 2) % 3 {
            0 => &[1, 1, 1],
            1 => &[1, 2],
            _ => &[2, 1],
        };
        let specs = named_partition(qsizes, csizes);
        let mut gates = (0..6)
            .map(|_| match rng.gen_range(0..6) {
                0 => Gate::h(rng.gen_range(0..2)),
                1 => Gate::t(rng.gen_range(0..2)),
                2 => Gate::tdg(rng.gen_range(0..2)),
                3 => Gate::x(rng.gen_range(0..2)),
                4 => Gate::cnot {
                    control: 0,
                    target: 1,
                },
                _ => Gate::cz {
                    control: 1,
                    target: 0,
                },
            })
            .collect::<Vec<_>>();
        gates.extend([
            Gate::measure { qubit: 1, cbit: 2 },
            Gate::h(1),
            Gate::measure { qubit: 0, cbit: 1 },
            Gate::measure { qubit: 1, cbit: 1 },
        ]);
        let input = Circuit::from_registers(specs)
            .unwrap()
            .with_gates(gates)
            .unwrap();
        let flat = Circuit::from_qasm(&qasm::serialize_flattened(&input)).unwrap();
        assert_eq!(flat.gates(), input.gates());
        let initials = (0..8)
            .map(|bits| (0..3).map(|i| bits & (1 << i) != 0).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let expected = initials
            .iter()
            .map(|initial| circuit_channel(&input, initial, ChannelLimits::default()).unwrap())
            .collect::<Vec<_>>();
        for level in [Level::O1, Level::O2, Level::O3, Level::Osuper] {
            for parallel in [false, true] {
                let options = Options {
                    level,
                    parallel,
                    superopt: bounds,
                    ..Default::default()
                };
                let output = optimize(&input, &options).unwrap().0;
                preserved(&input, &output);
                let optimized_flat = optimize(&flat, &options).unwrap().0;
                let restored = input.with_gates(optimized_flat.into_gates()).unwrap();
                let named = restored.to_qasm();
                assert_eq!(
                    named,
                    output.to_qasm(),
                    "case {case} {level:?} parallel={parallel}"
                );
                let reparsed = Circuit::from_qasm(&named).unwrap();
                for (initial, expected) in initials.iter().zip(&expected) {
                    let actual =
                        circuit_channel(&reparsed, initial, ChannelLimits::default()).unwrap();
                    assert_eq!(
                        actual.compare(expected),
                        Ok(()),
                        "seed {seed:x} case {case} {level:?} parallel={parallel} initial={initial:?}\n{}",
                        input.to_qasm()
                    );
                    comparisons += 1;
                }
            }
        }
        for bound in [None, std::num::NonZeroUsize::new(1)] {
            for (lazy, clifford_to_frame) in [(false, false), (false, true), (true, true)] {
                let mut pbc = to_pbc(&input, bound).unwrap();
                pbc.optimize_rotations(OptimizeOptions {
                    lazy_cliffords: lazy,
                    clifford_to_frame: clifford_to_frame && bound.is_none(),
                    ..Default::default()
                })
                .unwrap();
                assert!(std::ptr::eq(input.register_layout(), pbc.register_layout()));
                for (initial, expected) in initials.iter().zip(&expected) {
                    let actual = pbc_channel(&pbc, initial, ChannelLimits::default()).unwrap();
                    assert_eq!(
                        actual.compare(expected),
                        Ok(()),
                        "seed {seed:x} case {case} bound={bound:?} lazy={lazy} initial={initial:?}"
                    );
                    comparisons += 1;
                }
            }
        }
    }
    assert_eq!(comparisons, 1344);
}

#[test]
fn storage_named_after_library_gates_round_trips_through_builtins() {
    let parent = Circuit::from_qasm("qreg x[1]; creg z[1]; qreg work[2]; creg t[2];").unwrap();
    for kind in GateKind::ALL {
        let gate = specimen(kind, [2, 0, 1], 0.625, 2);
        let input = parent.with_gates(vec![gate]).unwrap();
        let text = input.try_to_qasm().unwrap();
        let flat = Circuit::from_qasm(&qasm::serialize_flattened(&input)).unwrap();
        let renamed = input.with_gates(flat.into_gates()).unwrap().to_qasm();
        // Restoring a library name can change the gate decomposition.
        for named in [&text, &renamed] {
            assert!(!named.contains("qelib1.inc"), "{named}");
            let restored = Circuit::from_qasm(named).unwrap();
            assert_eq!(restored.register_layout(), input.register_layout());
            if input.has_measurement() {
                assert_eq!(input.gates(), restored.gates());
            } else {
                assert!(
                    crate::unitary::circuits_equiv(&input, &restored, 1e-11),
                    "{kind:?}\n{named}"
                );
            }
        }
        let mut actual = std::collections::BTreeSet::new();
        qasm::statement_names(&text, &mut actual).unwrap();
        let reported = qasm::emitted_gate_names(&input)
            .into_iter()
            .map(String::from)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(actual, reported);
    }
}
