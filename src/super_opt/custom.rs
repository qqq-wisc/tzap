//! Supplemental representatives for exact gate definitions in one circuit.
//! The native MURM and its disk format never contain program-local names.
use super::{
    MurmConfig,
    matrix::{UnitaryFingerprint, UnitaryMatrix, unitary_fingerprint},
    murm::library_gates,
};
use crate::circuit::{Circuit, CustomDefinition, CustomGate, Gate};
use rustc_hash::FxHashMap;
use std::{cell::RefCell, rc::Rc, sync::Arc};

#[derive(Debug)]
pub(super) struct Table {
    config: MurmConfig,
    definitions: Vec<Arc<CustomDefinition>>,
    entries: FxHashMap<UnitaryFingerprint, Vec<(UnitaryMatrix, Vec<Gate>)>>,
}

impl Table {
    pub fn for_circuit(circuit: &Circuit, config: MurmConfig) -> Option<Rc<Self>> {
        let mut definitions = vec![];
        for g in circuit.gates() {
            if let Gate::Custom(call) = g
                && call.definition.arity <= config.max_qubits
                && !definitions.contains(&call.definition)
            {
                definitions.push(call.definition.clone());
                // Bound table construction independently of the number of
                // declarations. Further gates still have exact input semantics.
                if definitions.len() == 16 {
                    break;
                }
            }
        }
        if definitions.is_empty() {
            return None;
        }
        // Adjacent basic blocks often have identical libraries. Keep just
        // the last one per worker. Compare full definitions, never names alone.
        thread_local! {static LAST:RefCell<Option<Rc<Table>>>=const{RefCell::new(None)};}
        LAST.with_borrow_mut(|last| {
            if let Some(table) = last
                && table.config == config
                && table.definitions == definitions
            {
                return Some(table.clone());
            }
            let mut table = Self {
                config,
                definitions,
                entries: FxHashMap::default(),
            };
            for width in 1..=config.max_qubits.min(3) {
                table.populate(width);
            }
            let table = Rc::new(table);
            *last = Some(table.clone());
            Some(table)
        })
    }

    fn populate(&mut self, width: usize) {
        if self.config.max_gates == 0 {
            return;
        }
        let wires = &[0, 1, 2][..width];
        let mut custom = Vec::new();
        for def in &self.definitions {
            if def.arity > width {
                continue;
            }
            // Generate ordered, distinct placements. Even the two controls
            // of a relative-phase Toffoli need not be interchangeable.
            for mut index in 0..width.pow(def.arity as u32) {
                let mut operands = [0; 3];
                for q in &mut operands[..def.arity] {
                    *q = (index % width) as u32;
                    index /= width;
                }
                if (1..def.arity).any(|i| operands[..i].contains(&operands[i])) {
                    continue;
                }
                custom.push(Gate::Custom(CustomGate {
                    definition: def.clone(),
                    operands,
                }));
            }
        }
        if custom.is_empty() {
            return;
        }
        let mut remaining = self.config.max_entries_per_qubit.min(4096);
        let mut insert = |gates: &[Gate]| {
            if remaining == 0 {
                return false;
            }
            remaining -= 1;
            let mut matrix = UnitaryMatrix::identity(width).expect("at most three qubits");
            for gate in gates {
                if matrix.apply_gate_left(gate, wires).is_err() {
                    return true;
                }
            }
            let bucket = self
                .entries
                .entry(unitary_fingerprint(&matrix))
                .or_default();
            if !bucket
                .iter()
                .any(|(other, _)| matrix.equivalent_up_to_global_phase(other))
            {
                bucket.push((matrix, gates.to_vec()));
            }
            true
        };
        for gate in &custom {
            if !insert(std::slice::from_ref(gate)) {
                return;
            }
        }
        if self.config.max_gates >= 2 {
            let native: Vec<_> = library_gates(width, self.config.basis)
                .into_iter()
                .map(|g| g.to_gate())
                .collect();
            for a in &custom {
                for b in native.iter().chain(&custom) {
                    if !insert(&[a.clone(), b.clone()]) || !insert(&[b.clone(), a.clone()]) {
                        return;
                    }
                }
            }
        }
    }

    pub fn lookup(&self, matrix: &UnitaryMatrix) -> Option<&[Gate]> {
        self.entries
            .get(&unitary_fingerprint(matrix))?
            .iter()
            .find_map(|(m, gates)| {
                matrix
                    .equivalent_up_to_global_phase(m)
                    .then_some(gates.as_slice())
            })
    }
}
