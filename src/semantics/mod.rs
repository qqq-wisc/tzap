//! Exact, bounded reference semantics for small quantum circuits.
//!
//! Test-only: this is an independent oracle, not part of optimization. PBC
//! rotations use V(P,k) = (I+P)/2 + omega^k (I-P)/2, omega = exp(i*pi/4).
//! Thus the returned matrix is a unitary representative up to global phase,
//! not necessarily the literal exp(-i*k*pi*P/8). All arithmetic is exact in
//! Q(sqrt(2), i). Qubit 0 is the most significant basis bit.
//! [`channel`] extends this to exact quantum-classical maps with measurements
//! anywhere, for an explicit initial classical store and arbitrary quantum
//! input. Gate inputs reject resets; PBC outputs retain a terminal Clifford
//! frame to restore their quantum output state.

pub(crate) mod channel;
mod matrix;
mod scalar;
pub(crate) mod test_support;
#[cfg(test)]
mod tests;

use crate::circuit::{Circuit, Gate, qubit_operands};
use crate::pbc::{Pauli, PauliNode, PauliRef, PbcCircuit, PbcOp, Phase};
pub(crate) use matrix::Matrix;
use scalar::Scalar;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Limits {
    pub max_qubits: usize,
    /// Conservative bound on simultaneously retained dense scalar entries.
    pub max_matrix_cells: usize,
    /// Bound on dense multiplication terms, including intermediate products.
    pub max_multiply_terms: usize,
    pub max_operations: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_qubits: 5,
            max_matrix_cells: 262_144,
            max_multiply_terms: 10_000_000,
            max_operations: 1024,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Error {
    LimitExceeded,
    UnsupportedOperation { index: usize },
    InvalidOperand { index: usize },
    InvalidInitialStore,
}

// Conservatively covers the accumulator, identity, gate, and intermediate
// matrices in either interpreter, in addition to retained Pauli DAG values.
const SCRATCH_MATRICES: usize = 8;

fn dimensions(
    n: usize,
    matrices: usize,
    multiplications: usize,
    operations: usize,
    limits: Limits,
) -> Result<usize, Error> {
    let fail = Error::LimitExceeded;
    if n > limits.max_qubits || operations > limits.max_operations {
        return Err(fail);
    }
    let dim = 1usize
        .checked_shl(u32::try_from(n).map_err(|_| fail)?)
        .ok_or(fail)?;
    let square = dim.checked_mul(dim).ok_or(fail)?;
    let cells = square.checked_mul(matrices).ok_or(fail)?;
    let terms = square
        .checked_mul(dim)
        .and_then(|x| x.checked_mul(multiplications))
        .ok_or(fail)?;
    if cells > limits.max_matrix_cells || terms > limits.max_multiply_terms {
        return Err(fail);
    }
    Ok(dim)
}

fn phase(p: Phase) -> Scalar {
    match p {
        Phase::One => Scalar::integer(1),
        Phase::MinusOne => Scalar::integer(-1),
        Phase::I => Scalar::i(),
        Phase::MinusI => Scalar::i().neg(),
    }
}

fn single(n: usize, q: u32, entries: [[Scalar; 2]; 2]) -> Matrix {
    let dim = 1 << n;
    let mask = 1 << (n - 1 - q as usize);
    let mut result = Matrix::zero(dim);
    for col in 0..dim {
        let bit = usize::from(col & mask != 0);
        result.set(col & !mask, col, entries[0][bit].clone());
        result.set(col | mask, col, entries[1][bit].clone());
    }
    result
}

fn pauli(n: usize, q: u32, p: Pauli) -> Matrix {
    let zero = Scalar::zero();
    let one = Scalar::integer(1);
    match p {
        Pauli::I => Matrix::identity(1 << n),
        Pauli::X => single(n, q, [[zero.clone(), one.clone()], [one, zero]]),
        Pauli::Y => single(
            n,
            q,
            [[zero.clone(), Scalar::i().neg()], [Scalar::i(), zero]],
        ),
        Pauli::Z => single(n, q, [[one, zero.clone()], [zero, Scalar::integer(-1)]]),
    }
}

/// Direct truth-table semantics for controlled X/Z, with validated operands.
/// Control bits must all be 1; X flips the target and Z negates its |1> state.
fn controlled(n: usize, controls: &[u32], target: u32, flip: bool) -> Matrix {
    let controls = controls
        .iter()
        .fold(0, |mask, &q| mask | (1 << (n - 1 - q as usize)));
    let target = 1 << (n - 1 - target as usize);
    let mut matrix = Matrix::zero(1 << n);
    for col in 0..matrix.dim {
        let active = col & controls == controls;
        let row = if flip && active { col ^ target } else { col };
        let sign = if !flip && active && col & target != 0 {
            -1
        } else {
            1
        };
        matrix.set(row, col, Scalar::integer(sign));
    }
    matrix
}

/// Reject out-of-range or repeated qubit operands of instruction `index`.
fn check_operands(n: usize, gate: &Gate, index: usize) -> Result<(), Error> {
    let (count, qs) = qubit_operands(gate);
    for (i, q) in qs[..count].iter().enumerate() {
        if *q as usize >= n || qs[..i].contains(q) {
            return Err(Error::InvalidOperand { index });
        }
    }
    Ok(())
}

fn gate_matrix(n: usize, gate: &Gate, index: usize) -> Result<Matrix, Error> {
    check_operands(n, gate, index)?;
    let zero = Scalar::zero();
    let one = Scalar::integer(1);
    Ok(match *gate {
        Gate::Custom(ref c) => {
            let mut m = Matrix::identity(1 << n);
            for g in c.expand() {
                m = gate_matrix(n, &g, index)?.mul(&m);
            }
            m
        }
        Gate::x(q) => pauli(n, q, Pauli::X),
        Gate::y(q) => pauli(n, q, Pauli::Y),
        Gate::cy { control, target } | Gate::ch { control, target } => {
            let entries = if matches!(gate, Gate::cy { .. }) {
                [
                    [zero.clone(), Scalar::i().neg()],
                    [Scalar::i(), zero.clone()],
                ]
            } else {
                let h = Scalar::inv_sqrt_two();
                [[h.clone(), h.clone()], [h.clone(), h.neg()]]
            };
            let (c, t) = (
                1 << (n - 1 - control as usize),
                1 << (n - 1 - target as usize),
            );
            let mut matrix = Matrix::zero(1 << n);
            for col in 0..matrix.dim {
                if col & c == 0 {
                    matrix.set(col, col, one.clone());
                } else {
                    let column_bit = usize::from(col & t != 0);
                    let base = col & !t;
                    matrix.set(base, col, entries[0][column_bit].clone());
                    matrix.set(base | t, col, entries[1][column_bit].clone());
                }
            }
            matrix
        }
        Gate::cswap {
            control,
            first,
            second,
        } => {
            let (c, a, b) = (
                1 << (n - 1 - control as usize),
                1 << (n - 1 - first as usize),
                1 << (n - 1 - second as usize),
            );
            let mut matrix = Matrix::zero(1 << n);
            for col in 0..matrix.dim {
                let row = if col & c != 0 && (col & a != 0) != (col & b != 0) {
                    col ^ a ^ b
                } else {
                    col
                };
                matrix.set(row, col, one.clone());
            }
            matrix
        }
        Gate::sx(q) => {
            let diagonal = one.add(&Scalar::i()).half();
            let off_diagonal = one.add(&Scalar::i().neg()).half();
            single(
                n,
                q,
                [
                    [diagonal.clone(), off_diagonal.clone()],
                    [off_diagonal, diagonal],
                ],
            )
        }
        Gate::swap(a, b) => {
            let a = 1 << (n - 1 - a as usize);
            let b = 1 << (n - 1 - b as usize);
            let mut result = Matrix::zero(1 << n);
            for col in 0..result.dim {
                let row = if (col & a != 0) != (col & b != 0) {
                    col ^ a ^ b
                } else {
                    col
                };
                result.set(row, col, Scalar::integer(1));
            }
            result
        }
        Gate::z(q) => pauli(n, q, Pauli::Z),
        Gate::h(q) => {
            let a = Scalar::inv_sqrt_two();
            single(n, q, [[a.clone(), a.clone()], [a.clone(), a.neg()]])
        }
        Gate::s(q) | Gate::sdg(q) | Gate::t(q) | Gate::tdg(q) => {
            let k = match gate {
                Gate::s(_) => 2,
                Gate::sdg(_) => 6,
                Gate::t(_) => 1,
                _ => 7,
            };
            single(n, q, [[one, zero.clone()], [zero, Scalar::omega(k)]])
        }
        Gate::cnot { control, target } | Gate::cz { control, target } => {
            controlled(n, &[control], target, matches!(gate, Gate::cnot { .. }))
        }
        Gate::ccx {
            control1,
            control2,
            target,
        }
        | Gate::ccz {
            control1,
            control2,
            target,
        } => controlled(
            n,
            &[control1, control2],
            target,
            matches!(gate, Gate::ccx { .. }),
        ),
        Gate::rz(ref angle, q) if angle.projective_quarters().is_some() => {
            let k = angle.projective_quarters().unwrap();
            single(n, q, [[one, zero.clone()], [zero, Scalar::omega(k)]])
        }
        Gate::rz(..)
        | Gate::p(..)
        | Gate::rx(..)
        | Gate::ry(..)
        | Gate::cp { .. }
        | Gate::crx { .. }
        | Gate::cry { .. }
        | Gate::crz { .. }
        | Gate::measure { .. }
        | Gate::reset(_) => {
            return Err(Error::UnsupportedOperation { index });
        }
    })
}

pub(crate) fn circuit_unitary(circuit: &Circuit, limits: Limits) -> Result<Matrix, Error> {
    let dim = dimensions(
        circuit.num_qubits(),
        SCRATCH_MATRICES,
        circuit.gates.len(),
        circuit.gates.len(),
        limits,
    )?;
    let mut result = Matrix::identity(dim);
    for (i, gate) in circuit.gates.iter().enumerate() {
        result = gate_matrix(circuit.num_qubits(), gate, i)?.mul(&result);
    }
    Ok(result)
}

fn reference(values: &[Matrix], r: PauliRef) -> Matrix {
    values[r.node_index()].scale(&phase(r.phase()))
}

fn referenced_nodes(circuit: &PbcCircuit) -> usize {
    circuit
        .operations()
        .iter()
        .map(|op| op.axis().as_ref().node_index() + 1)
        .chain((0..circuit.output_frame().len()).flat_map(|q| {
            let q = q as u32;
            [
                circuit.output_frame().x(q).node_index() + 1,
                circuit.output_frame().z(q).node_index() + 1,
            ]
        }))
        .max()
        .unwrap_or(0)
}

/// Apply a Pauli matrix to a state vector. Each column has one nonzero entry.
fn pauli_on_state(matrix: &Matrix, state: &[Scalar]) -> Vec<Scalar> {
    let mut result = vec![Scalar::zero(); matrix.dim];
    for (col, amplitude) in state.iter().enumerate() {
        if amplitude == &Scalar::zero() {
            continue;
        }
        for (row, output) in result.iter_mut().enumerate() {
            let entry = matrix.get(row, col);
            if entry != &Scalar::zero() {
                *output = output.add(&entry.mul(amplitude));
            }
        }
    }
    result
}

/// Reconstruct C up to global phase from F(P)=C†PC. Project a computational
/// seed onto the common +1 eigenspace of F(Zq) to obtain C†|0...0>, then
/// apply products of F(Xq) to obtain the other columns of C†.
fn frame_unitary(circuit: &PbcCircuit, values: &[Matrix], dim: usize) -> Result<Matrix, Error> {
    let n = circuit.num_qubits();
    let xs: Vec<_> = (0..n)
        .map(|q| reference(values, circuit.output_frame().x(q as u32)))
        .collect();
    let zs: Vec<_> = (0..n)
        .map(|q| reference(values, circuit.output_frame().z(q as u32)))
        .collect();
    let zero = Scalar::zero();
    let one = Scalar::integer(1);
    let sqrt_two = Scalar::integer(2).mul(&Scalar::inv_sqrt_two());
    for seed in 0..dim {
        let mut vacuum = vec![zero.clone(); dim];
        vacuum[seed] = one.clone();
        for image in &zs {
            let transformed = pauli_on_state(image, &vacuum);
            vacuum = vacuum
                .iter()
                .zip(&transformed)
                .map(|(a, b)| a.add(b).half())
                .collect();
        }
        let norm = vacuum.iter().fold(zero.clone(), |sum, amplitude| {
            sum.add(&amplitude.mul(&amplitude.conj()))
        });
        if norm == zero {
            continue;
        }
        let mut scale = one.clone();
        for _ in 0..=n {
            if norm.mul(&scale).mul(&scale) == one {
                let vacuum: Vec<_> = vacuum.iter().map(|a| a.mul(&scale)).collect();
                let mut dagger = Matrix::zero(dim);
                for basis in 0..dim {
                    let mut column = vacuum.clone();
                    for (q, image) in xs.iter().enumerate() {
                        if basis & (1 << (n - q - 1)) != 0 {
                            column = pauli_on_state(image, &column);
                        }
                    }
                    for (row, value) in column.into_iter().enumerate() {
                        dagger.set(row, basis, value);
                    }
                }
                return Ok(dagger.adjoint());
            }
            scale = scale.mul(&sqrt_two);
        }
    }
    Err(Error::LimitExceeded)
}

/// Independent dense interpretation, not the production Pauli materializer.
fn pauli_matrices(circuit: &PbcCircuit, nodes: usize, dim: usize) -> Vec<Matrix> {
    let mut values = Vec::with_capacity(nodes);
    for node in &circuit.pauli_nodes()[..nodes] {
        values.push(match *node {
            PauliNode::Identity => Matrix::identity(dim),
            PauliNode::Single { qubit, pauli: p } => pauli(circuit.num_qubits(), qubit, p),
            PauliNode::Product(a, b) => reference(&values, a).mul(&reference(&values, b)),
        });
    }
    values
}

fn rotation(axis: &Matrix, eighths: u8) -> Matrix {
    let omega = Scalar::omega(eighths);
    let a = Scalar::integer(1).add(&omega).half();
    let b = Scalar::integer(1).add(&omega.neg()).half();
    Matrix::identity(axis.dim).scale(&a).add(&axis.scale(&b))
}

pub(crate) fn pbc_unitary(circuit: &PbcCircuit, limits: Limits) -> Result<Matrix, Error> {
    // Reject dynamic operations rather than silently ignoring a measurement or
    // guessing the classical branch of a conditional rotation.
    for (i, op) in circuit.operations().iter().enumerate() {
        if !matches!(op, PbcOp::Rotate { .. }) {
            return Err(Error::UnsupportedOperation { index: i });
        }
    }
    let nodes = referenced_nodes(circuit);
    let operations = circuit
        .operations()
        .len()
        .checked_add(circuit.num_qubits().saturating_mul(2))
        .ok_or(Error::LimitExceeded)?;
    let dim = dimensions(
        circuit.num_qubits(),
        nodes
            .checked_add(SCRATCH_MATRICES)
            .ok_or(Error::LimitExceeded)?,
        nodes.checked_add(operations).ok_or(Error::LimitExceeded)?,
        operations,
        limits,
    )?;
    let values = pauli_matrices(circuit, nodes, dim);
    let mut result = Matrix::identity(dim);
    for op in circuit.operations() {
        let PbcOp::Rotate { axis, angle } = op else {
            unreachable!("validated above")
        };
        let rotation = rotation(&reference(&values, axis.as_ref()), angle.eighths());
        result = rotation.mul(&result);
    }
    result = frame_unitary(circuit, &values, dim)?.mul(&result);
    Ok(result)
}
