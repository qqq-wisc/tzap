//! Logical Pauli-based circuits with shared, exact Pauli expressions.
//!
//! Circuit construction does not simulate outcomes. A complete Clifford frame
//! records the output action after the PBC operations.
//! Rotation angles use `exp(-i * k*pi/8 * P)`, unlike QASM's half-angle convention.
//!
//! ```
//! use tzap::pbc::{PauliAngle, PbcCircuit};
//! let mut pbc = PbcCircuit::new(2, 1);
//! let x = pbc.x(0)?;
//! let z = pbc.z(1)?;
//! let product = pbc.product(x.as_ref(), z.as_ref())?;
//! let axis = pbc.hermitian_axis(product, 1024)?;
//! pbc.rotate(axis, PauliAngle::new(1))?;
//! let outcome = pbc.measure(z, Some(0))?;
//! pbc.conditional_pauli(x, outcome)?;
//! println!("{}", pbc.to_ascii()?);
//! # Ok::<(), tzap::pbc::PbcError>(())
//! ```

mod ascii;
mod convert;
mod frame;
mod optimize;
mod pauli;
mod svg;
mod text;

pub use ascii::AsciiOptions;
pub use convert::{ToPbc, needs_decomposition, to_pbc};
pub use frame::CliffordFrame;
pub use optimize::{OptimizeOptions, OptimizeStats, Strategy};
pub(crate) use optimize::{packed_anticommutes, support_signature};
pub use pauli::{ExpandedPauli, Pauli, PauliAxis, PauliNode, PauliRef, Phase};
pub use svg::SvgOptions;
pub use text::TextOptions;

use crate::circuit::{CBit, Gate, GateKind, Qubit, qubit_operands};
use crate::registers::{RegisterError, RegisterLayout, RegisterSpec};
use pauli::{Factors, PauliArena};
use std::fmt;
use std::ops::{Add, Neg};
use std::sync::Arc;

/// Exact multiples of pi/8 modulo pi, ignoring global phase.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PauliAngle(u8);

impl PauliAngle {
    pub fn new(eighths: i64) -> Self {
        Self(eighths.rem_euclid(8) as u8)
    }
    /// The angle as `k*pi/8` with `0 <= k < 8`.
    pub fn eighths(self) -> u8 {
        self.0
    }
    /// The angle as `k*pi/8` with `-3 <= k <= 4`.
    pub fn signed_eighths(self) -> i8 {
        let k = self.0 as i8;
        if k > 4 { k - 8 } else { k }
    }
}

impl Add for PauliAngle {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self((self.0 + rhs.0) % 8)
    }
}

impl Neg for PauliAngle {
    type Output = Self;

    fn neg(self) -> Self {
        Self::new(-i64::from(self.0))
    }
}

impl fmt::Display for PauliAngle {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(
            [
                "0", "pi/8", "pi/4", "3pi/8", "pi/2", "-3pi/8", "-pi/4", "-pi/8",
            ][self.0 as usize],
        )
    }
}

/// Immutable measurement identity, independent of the mutable user classical bits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MeasId {
    owner: u64,
    index: usize,
}

impl MeasId {
    pub fn index(self) -> usize {
        self.index
    }
}

impl fmt::Display for MeasId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "m{}", self.index)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PbcOp {
    Rotate {
        axis: PauliAxis,
        angle: PauliAngle,
    },
    /// +1 eigenvalue yields bit 0; -1 yields bit 1. None keeps the outcome
    /// internal, without writing a user classical bit.
    Measure {
        axis: PauliAxis,
        outcome: MeasId,
        target: Option<CBit>,
    },
    /// Apply exp(-i * angle * axis) when the recorded outcome is 1;
    /// otherwise act as identity. The condition is classical, not coherent.
    ConditionalRotate {
        axis: PauliAxis,
        angle: PauliAngle,
        if_one: MeasId,
    },
}

impl PbcOp {
    pub fn axis(&self) -> PauliAxis {
        match *self {
            Self::Rotate { axis, .. }
            | Self::Measure { axis, .. }
            | Self::ConditionalRotate { axis, .. } => axis,
        }
    }
}

/// The decomposition pass that makes a rejected gate kind convertible.
pub(crate) fn decomposition_pass(kind: GateKind) -> Option<&'static str> {
    match kind {
        GateKind::Rz
        | GateKind::P
        | GateKind::Rx
        | GateKind::Ry
        | GateKind::Cp
        | GateKind::Crx
        | GateKind::Cry
        | GateKind::Crz => Some("DecomposeRotations"),
        _ => None,
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PbcError {
    /// Invalid source instruction; index is zero-based.
    InvalidInput {
        index: usize,
        cause: Box<PbcError>,
    },
    UnsupportedGate(GateKind),
    TooManyQubits,
    QubitOutOfRange(Qubit),
    ClassicalBitOutOfRange(CBit),
    ForeignPauli,
    UnknownMeasurement,
    NonHermitianAxis,
    NonCliffordFrameGate,
    RepeatedOperand,
    ExpansionLimit,
    DrawingLimit,
    UnsupportedTextOperation {
        index: usize,
    },
}

impl fmt::Display for PbcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput { index, cause } => write!(f, "input gate {index}: {cause}"),
            Self::UnsupportedGate(gate) => match decomposition_pass(*gate) {
                Some(pass) => write!(
                    f,
                    "unsupported PBC input gate: {gate:?}; run {pass} before PBC conversion"
                ),
                None => write!(f, "unsupported PBC input gate: {gate:?}"),
            },
            Self::TooManyQubits => f.write_str("PBC qubit count exceeds the supported u32 range"),
            Self::QubitOutOfRange(q) => write!(f, "PBC qubit {q} is out of range"),
            Self::ClassicalBitOutOfRange(c) => write!(f, "PBC classical bit {c} is out of range"),
            Self::ForeignPauli => f.write_str("Pauli reference belongs to another circuit"),
            Self::UnknownMeasurement => f.write_str("measurement is not defined in this circuit"),
            Self::NonHermitianAxis => {
                f.write_str("rotation and measurement axes must be Hermitian")
            }
            Self::NonCliffordFrameGate => f.write_str("output frame only accepts Clifford gates"),
            Self::RepeatedOperand => f.write_str("gate operands must be distinct"),
            Self::ExpansionLimit => f.write_str("Pauli expansion exceeds the cell budget"),
            Self::DrawingLimit => f.write_str("circuit exceeds the ASCII drawing limits"),
            Self::UnsupportedTextOperation { index } => write!(
                f,
                "PBC operation {index} cannot be exported: expected rotations or measurements into classical registers"
            ),
        }
    }
}

impl std::error::Error for PbcError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::InvalidInput { cause, .. } => Some(cause.as_ref()),
            _ => None,
        }
    }
}

/// The kinds of operation [`AxisWeights`] summarizes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AxisKind {
    /// A rotation by an odd multiple of pi/8 (T-type), conditional or not.
    Pi8,
    /// A rotation by a nonzero multiple of pi/4 (Clifford), conditional or not.
    Clifford,
    Measurement,
}

impl AxisKind {
    /// The kind of `op`, or `None` for a zero-angle (identity) rotation.
    pub fn of(op: &PbcOp) -> Option<Self> {
        match op {
            PbcOp::Measure { .. } => Some(Self::Measurement),
            PbcOp::Rotate { angle, .. } | PbcOp::ConditionalRotate { angle, .. } => {
                match angle.eighths() {
                    0 => None,
                    k if k % 2 == 1 => Some(Self::Pi8),
                    _ => Some(Self::Clifford),
                }
            }
        }
    }
}

/// How many operations of one kind there are, and the minimum, median, and
/// maximum of their axis weights (all zero when there are none).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct WeightSummary {
    pub count: usize,
    pub min: usize,
    /// The two middle weights in sorted order: equal for an odd count; the
    /// median is their mean.
    pub middle: (usize, usize),
    pub max: usize,
}

impl WeightSummary {
    pub fn of(weights: &mut [usize]) -> Self {
        weights.sort_unstable();
        let n = weights.len();
        if n == 0 {
            return Self::default();
        }
        Self {
            count: n,
            min: weights[0],
            middle: (weights[(n - 1) / 2], weights[n / 2]),
            max: weights[n - 1],
        }
    }

    pub fn median(&self) -> f64 {
        (self.middle.0 + self.middle.1) as f64 / 2.0
    }
}

/// Weight summaries by kind of operation; see [`AxisKind`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AxisWeights {
    pub pi8: WeightSummary,
    pub clifford: WeightSummary,
    pub measurements: WeightSummary,
}

impl AxisWeights {
    /// Summarize `(kind, weight)` pairs.
    pub fn of(weights: impl IntoIterator<Item = (AxisKind, usize)>) -> Self {
        let mut by_kind: [Vec<usize>; 3] = Default::default();
        for (kind, weight) in weights {
            by_kind[kind as usize].push(weight);
        }
        let [mut pi8, mut clifford, mut measurements] = by_kind;
        Self {
            pi8: WeightSummary::of(&mut pi8),
            clifford: WeightSummary::of(&mut clifford),
            measurements: WeightSummary::of(&mut measurements),
        }
    }
}

/// Result of [`PbcCircuit::max_axis_weights`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MaxAxisWeights {
    /// Over non-Clifford rotations and measurements.
    pub non_clifford: usize,
    /// Over Clifford rotations.
    pub clifford: usize,
}

/// An owned PBC program. Handles are scoped to this circuit. Read-only slices
/// expose the IR; checked methods maintain operand and outcome validity.
///
/// No Clone implementation is provided: duplicating an arena requires remapping
/// its scoped handles, otherwise separately edited clones could alias node IDs.
#[derive(Debug)]
pub struct PbcCircuit {
    layout: Arc<RegisterLayout>,
    arena: PauliArena,
    operations: Vec<PbcOp>,
    output_frame: CliffordFrame,
    measurements: usize,
}

impl PbcCircuit {
    /// # Panics
    /// Panics if `num_qubits` exceeds the supported `u32` qubit-ID range.
    pub fn new(num_qubits: usize, num_cbits: usize) -> Self {
        assert!(
            u32::try_from(num_qubits).is_ok(),
            "PBC qubit count exceeds u32 range"
        );
        Self::from_layout(Arc::new(RegisterLayout::from_counts(num_qubits, num_cbits)))
    }

    /// Create an empty PBC circuit with ordered quantum and classical registers.
    pub fn from_registers(
        specs: impl IntoIterator<Item = RegisterSpec>,
    ) -> Result<Self, RegisterError> {
        Ok(Self::from_layout(Arc::new(RegisterLayout::from_specs(
            specs,
        )?)))
    }

    pub fn register_layout(&self) -> &RegisterLayout {
        &self.layout
    }

    fn from_layout(layout: Arc<RegisterLayout>) -> Self {
        let num_qubits = layout.num_qubits();
        let mut arena = PauliArena::new();
        let output_frame = CliffordFrame::identity(&mut arena, num_qubits);
        Self {
            layout,
            arena,
            operations: Vec::new(),
            output_frame,
            measurements: 0,
        }
    }
    pub fn num_qubits(&self) -> usize {
        self.layout.num_qubits()
    }
    pub fn num_cbits(&self) -> usize {
        self.layout.num_cbits()
    }
    pub fn operations(&self) -> &[PbcOp] {
        &self.operations
    }
    pub fn pauli_nodes(&self) -> &[PauliNode] {
        &self.arena.nodes
    }
    pub fn output_frame(&self) -> &CliffordFrame {
        &self.output_frame
    }
    #[cfg(test)]
    pub(crate) fn frame_matches_gates(&self, gates: &[Gate]) -> bool {
        let mut expected = Self::new(self.num_qubits(), self.num_cbits());
        for gate in gates {
            if expected.push_output_clifford(gate.clone()).is_err() {
                return false;
            }
        }
        (0..self.num_qubits() as u32).all(|q| {
            [self.output_frame.x(q), self.output_frame.z(q)]
                .into_iter()
                .zip([expected.output_frame.x(q), expected.output_frame.z(q)])
                .all(
                    |(a, b)| match (self.expand(a, 1_000_000), expected.expand(b, 1_000_000)) {
                        (Ok(a), Ok(b)) => a == b,
                        _ => false,
                    },
                )
        })
    }
    pub fn measurement_count(&self) -> usize {
        self.measurements
    }
    pub fn identity(&self) -> PauliAxis {
        PauliAxis(self.arena.reference(0))
    }

    pub fn single(&mut self, qubit: Qubit, pauli: Pauli) -> Result<PauliAxis, PbcError> {
        if qubit as usize >= self.num_qubits() {
            return Err(PbcError::QubitOutOfRange(qubit));
        }
        if pauli == Pauli::I {
            return Ok(self.identity());
        }
        Ok(PauliAxis(
            self.arena.push(PauliNode::Single { qubit, pauli }),
        ))
    }
    pub fn x(&mut self, q: Qubit) -> Result<PauliAxis, PbcError> {
        self.single(q, Pauli::X)
    }
    pub fn y(&mut self, q: Qubit) -> Result<PauliAxis, PbcError> {
        self.single(q, Pauli::Y)
    }
    pub fn z(&mut self, q: Qubit) -> Result<PauliAxis, PbcError> {
        self.single(q, Pauli::Z)
    }

    /// Append one ordered product without expanding either operand. Amortized O(1).
    pub fn product(&mut self, left: PauliRef, right: PauliRef) -> Result<PauliRef, PbcError> {
        self.arena.check(left)?;
        self.arena.check(right)?;
        Ok(self.arena.push(PauliNode::Product(left, right)))
    }

    /// Inspect one expression using sparse reachable dependencies, then allocate
    /// the requested dense Q-qubit result. The budget charges Q output cells
    /// plus sparse evaluation work; unrelated arena nodes are never expanded.
    pub fn expand(&self, reference: PauliRef, max_cells: usize) -> Result<ExpandedPauli, PbcError> {
        self.arena.check(reference)?;
        let budget = max_cells
            .checked_sub(self.num_qubits())
            .ok_or(PbcError::ExpansionLimit)?;
        let mut result = ExpandedPauli {
            phase: Phase::One,
            factors: Vec::new(),
        };
        self.arena
            .materialize(&[reference], budget, |_, phase, factors| {
                result.phase = phase;
                result.factors = vec![Pauli::I; self.num_qubits()];
                for (&q, &p) in factors {
                    result.factors[q as usize] = p;
                }
                Ok(())
            })?;
        Ok(result)
    }

    /// Check an arbitrary expression before using it as a physical axis.
    /// This explicit materialization is intended for manual construction;
    /// `to_pbc` constructs axes that are Hermitian by construction.
    pub fn hermitian_axis(
        &self,
        reference: PauliRef,
        max_cells: usize,
    ) -> Result<PauliAxis, PbcError> {
        self.arena
            .materialize(&[reference], max_cells, |_, phase, _| match phase {
                Phase::One | Phase::MinusOne => Ok(()),
                Phase::I | Phase::MinusI => Err(PbcError::NonHermitianAxis),
            })?;
        Ok(PauliAxis(reference))
    }

    pub fn rotate(&mut self, axis: PauliAxis, angle: PauliAngle) -> Result<(), PbcError> {
        self.arena.check(axis.0)?;
        self.operations.push(PbcOp::Rotate { axis, angle });
        Ok(())
    }

    pub fn measure(&mut self, axis: PauliAxis, target: Option<CBit>) -> Result<MeasId, PbcError> {
        self.arena.check(axis.0)?;
        if let Some(c) = target
            && c as usize >= self.num_cbits()
        {
            return Err(PbcError::ClassicalBitOutOfRange(c));
        }
        let outcome = MeasId {
            owner: self.arena.owner,
            index: self.measurements,
        };
        self.operations.push(PbcOp::Measure {
            axis,
            outcome,
            target,
        });
        self.measurements += 1;
        Ok(outcome)
    }

    /// Append a classically conditioned Pauli-string rotation. Angles are
    /// multiples of pi/8, modulo an unobservable phase within the outcome branch.
    pub fn conditional_rotate(
        &mut self,
        axis: PauliAxis,
        angle: PauliAngle,
        if_one: MeasId,
    ) -> Result<(), PbcError> {
        self.arena.check(axis.0)?;
        if if_one.owner != self.arena.owner || if_one.index >= self.measurements {
            return Err(PbcError::UnknownMeasurement);
        }
        self.operations.push(PbcOp::ConditionalRotate {
            axis,
            angle,
            if_one,
        });
        Ok(())
    }

    /// Apply a Pauli string conditionally via a pi/2 rotation. This gives -iP,
    /// equivalent to P up to an unobservable phase in the classical branch.
    pub fn conditional_pauli(&mut self, axis: PauliAxis, if_one: MeasId) -> Result<(), PbcError> {
        self.conditional_rotate(axis, PauliAngle::new(4), if_one)
    }

    /// Compose a Clifford gate into the terminal output frame, regardless of
    /// the order in which the builder's methods are called.
    pub fn push_output_clifford(&mut self, gate: Gate) -> Result<(), PbcError> {
        if !is_output_clifford(&gate) {
            return Err(PbcError::NonCliffordFrameGate);
        }
        check_operands(&gate, self.num_qubits())?;
        self.output_frame.append(&mut self.arena, &gate);
        Ok(())
    }

    /// Materialize every operation's axis within `max_work`, visiting the
    /// operations in order with the axis's overall phase and sparse factors.
    fn visit_axes(
        &self,
        max_work: usize,
        mut visit: impl FnMut(&PbcOp, Phase, &Factors) -> Result<(), PbcError>,
    ) -> Result<usize, PbcError> {
        let roots: Vec<_> = self.operations.iter().map(|op| op.axis().0).collect();
        let stats = self
            .arena
            .materialize(&roots, max_work, |index, phase, factors| {
                visit(&self.operations[index], phase, factors)
            })?;
        Ok(stats.work)
    }

    /// The Pauli weight (number of non-identity factors) of every rotation's
    /// axis, conditional or not, in operation order. Materializes the axes
    /// within `max_work` (sparse evaluation work, as for export).
    pub fn rotation_weights(&self, max_work: usize) -> Result<Vec<usize>, PbcError> {
        let mut weights = Vec::new();
        self.visit_axes(max_work, |op, _, factors| {
            if !matches!(op, PbcOp::Measure { .. }) {
                weights.push(factors.len());
            }
            Ok(())
        })?;
        Ok(weights)
    }

    /// The Pauli weight of every operation's axis, measurements included, in
    /// operation order. Materializes the axes within `max_work`.
    pub fn axis_weights(&self, max_work: usize) -> Result<Vec<usize>, PbcError> {
        let mut weights = Vec::with_capacity(self.operations.len());
        self.visit_axes(max_work, |_, _, factors| {
            weights.push(factors.len());
            Ok(())
        })?;
        Ok(weights)
    }

    /// [`AxisWeights`] of the operations, materializing the axes within
    /// `max_work`. [`PbcCircuit::optimize_rotations`] reports the same before
    /// and after without materializing.
    pub fn axis_weight_summary(&self, max_work: usize) -> Result<AxisWeights, PbcError> {
        let weights = self.axis_weights(max_work)?;
        Ok(AxisWeights::of(
            self.operations
                .iter()
                .zip(weights)
                .filter_map(|(op, w)| Some((AxisKind::of(op)?, w))),
        ))
    }

    /// The largest axis weights: of non-Clifford rotations and measurements,
    /// and of Clifford rotations (angles that are multiples of pi/4), 0 when
    /// there are none. Materializes the axes within `max_work`, as
    /// [`rotation_weights`](Self::rotation_weights) does.
    pub fn max_axis_weights(&self, max_work: usize) -> Result<MaxAxisWeights, PbcError> {
        let mut max = MaxAxisWeights::default();
        self.visit_axes(max_work, |op, _, factors| {
            let slot = match op {
                PbcOp::Rotate { angle, .. } | PbcOp::ConditionalRotate { angle, .. }
                    if angle.eighths() % 2 == 0 =>
                {
                    &mut max.clifford
                }
                _ => &mut max.non_clifford,
            };
            *slot = (*slot).max(factors.len());
            Ok(())
        })?;
        Ok(max)
    }

    /// Visit potentially changed images C†XqC, then C†ZqC, in canonical order.
    /// Skip untouched leaves before materialization. Composite expressions
    /// can still evaluate to the original image and are checked by the visitor.
    pub(crate) fn visit_output_frame(
        &self,
        max_work: usize,
        mut visit: impl FnMut(bool, u32, Phase, &Factors) -> Result<(), PbcError>,
    ) -> Result<usize, PbcError> {
        let n = self.num_qubits();
        let mut rows = Vec::new();
        let mut roots = Vec::new();
        for (index, root) in self.output_frame.roots().enumerate() {
            let (is_z, q) = if index < n {
                (false, index)
            } else {
                (true, index - n)
            };
            let expected = if is_z { Pauli::Z } else { Pauli::X };
            if root.phase == Phase::One
                && self.arena.nodes[root.node]
                    == (PauliNode::Single {
                        qubit: q as u32,
                        pauli: expected,
                    })
            {
                continue;
            }
            rows.push((is_z, q as u32));
            roots.push(root);
        }
        let stats = self
            .arena
            .materialize(&roots, max_work, |index, phase, factors| {
                let (is_z, q) = rows[index];
                visit(is_z, q, phase, factors)
            })?;
        Ok(stats.work)
    }
}

/// The Clifford gates allowed in the output frame.
fn is_output_clifford(gate: &Gate) -> bool {
    use GateKind::*;
    matches!(gate.kind(), H | X | Z | S | Sdg | Cx | Cz)
}

/// Check that a gate's qubit operands are in range and distinct.
fn check_operands(gate: &Gate, num_qubits: usize) -> Result<(), PbcError> {
    let (n, qs) = qubit_operands(gate);
    for (i, &q) in qs[..n].iter().enumerate() {
        if q as usize >= num_qubits {
            return Err(PbcError::QubitOutOfRange(q));
        }
        if qs[..i].contains(&q) {
            return Err(PbcError::RepeatedOperand);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
