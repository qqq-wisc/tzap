//! Strict conversion of a single straight-line region to the tzap base library.
use crate::{
    cancel::CancelGates,
    circuit::{Circuit, Gate, GateKind, GateSet},
    decompose::{DecomposeCz, DecomposeRotations, DecomposeToffoli, fixed_terms},
    optimize::{DEFAULT_RZ_EPSILON, Error},
    pass::Pass,
    phase_fold_pauli::PhaseFoldPauli,
    super_opt::BASE_GATE_SET,
};

/// Lower every unitary gate, preserving measurements and resets in place.
/// Epsilon is the error budget of each rotation presented to synthesis.
#[derive(Clone, Copy, Debug)]
pub struct ToCliffordT {
    pub keep_ccx: bool,
    pub epsilon: f64,
}

impl Default for ToCliffordT {
    fn default() -> Self {
        Self {
            keep_ccx: false,
            epsilon: DEFAULT_RZ_EPSILON,
        }
    }
}

impl ToCliffordT {
    pub fn basis(&self) -> GateSet {
        if self.keep_ccx {
            BASE_GATE_SET.union(GateSet::from_kinds([GateKind::Ccx, GateKind::Ccz]))
        } else {
            BASE_GATE_SET
        }
    }

    fn allowed(&self) -> GateSet {
        self.basis()
            .union(GateSet::from_kinds([GateKind::Measure, GateKind::Reset]))
    }

    pub(crate) fn check(&self, set: GateSet) -> Result<(), Error> {
        let other = set.difference(self.allowed());
        if !other.is_empty() {
            return Err(Error::Conversion(format!(
                "gates outside the target basis: {other}"
            )));
        }
        Ok(())
    }

    pub(crate) fn validate(&self) -> Result<(), Error> {
        if !self.epsilon.is_finite() || self.epsilon <= 0.0 {
            return Err(Error::Conversion(
                "epsilon must be positive and finite".into(),
            ));
        }
        Ok(())
    }

    pub fn try_run(&self, circuit: &Circuit) -> Result<Circuit, Error> {
        self.validate()?;
        circuit.validate_operands().map_err(Error::Conversion)?;
        if circuit.gate_set().is_subset(self.allowed()) {
            return Ok(circuit.clone());
        }
        let mut out = circuit.empty_like();
        let mut emit = |gate: &Gate| {
            if let Some(terms) = fixed_terms(gate) {
                out.gates.extend(terms);
            } else {
                out.gates.push(gate.clone());
            }
        };
        // Custom definitions are already flattened, with operands in the
        // caller's order. Only expand after native optimization.
        for gate in circuit.gates() {
            if let Gate::Custom(call) = gate {
                for term in call.expand() {
                    emit(&term);
                }
            } else {
                emit(gate);
            }
        }
        let kinds = out.gate_set();
        if !self.keep_ccx && (kinds.contains(GateKind::Ccx) || kinds.contains(GateKind::Ccz)) {
            out = DecomposeToffoli.run(&out);
        }
        if kinds.contains(GateKind::Cz) {
            out = DecomposeCz.run(&out);
        }
        if out.gates().iter().any(|g| g.angle().is_some()) {
            // Exact cancellation can remove runtime angles or expose exact
            // quarter turns. Do this before spending any error budget.
            out = PhaseFoldPauli.run(&CancelGates.run(&out));
            if let Some(gate) = out
                .gates()
                .iter()
                .find(|g| g.angle().is_some_and(|a| a.has_symbols()))
            {
                return Err(Error::Conversion(format!(
                    "unresolved symbolic angle in {gate}"
                )));
            }
            out = DecomposeRotations {
                epsilon: self.epsilon,
            }
            .try_run(&out)
            .map_err(Error::Synthesis)?;
        }
        self.check(out.gate_set())?;
        Ok(out)
    }
}
