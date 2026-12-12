use std::f64::consts::{FRAC_1_SQRT_2, PI};

use crate::circuit::{Circuit, Gate, Qubit};

#[derive(Clone, Copy, Debug)]
pub(crate) struct C {
    re: f64,
    im: f64,
}

impl C {
    pub(crate) const ZERO: C = C { re: 0.0, im: 0.0 };
    pub(crate) const ONE: C = C { re: 1.0, im: 0.0 };

    fn new(re: f64, im: f64) -> C {
        C { re, im }
    }

    fn polar(r: f64, theta: f64) -> C {
        C {
            re: r * theta.cos(),
            im: r * theta.sin(),
        }
    }

    pub(crate) fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    pub(crate) fn conj(self) -> C {
        C {
            re: self.re,
            im: -self.im,
        }
    }

    #[cfg(test)]
    pub(crate) const fn components(self) -> (f64, f64) {
        (self.re, self.im)
    }
}

impl std::ops::Add for C {
    type Output = C;
    fn add(self, rhs: C) -> C {
        C {
            re: self.re + rhs.re,
            im: self.im + rhs.im,
        }
    }
}

impl std::ops::Sub for C {
    type Output = C;
    fn sub(self, rhs: C) -> C {
        C {
            re: self.re - rhs.re,
            im: self.im - rhs.im,
        }
    }
}

impl std::ops::Mul for C {
    type Output = C;
    fn mul(self, rhs: C) -> C {
        C {
            re: self.re * rhs.re - self.im * rhs.im,
            im: self.re * rhs.im + self.im * rhs.re,
        }
    }
}

impl std::ops::Mul<f64> for C {
    type Output = C;
    fn mul(self, rhs: f64) -> C {
        C {
            re: self.re * rhs,
            im: self.im * rhs,
        }
    }
}

/// Dense 2^n × 2^n complex matrix stored in row-major order.
struct Mat {
    dim: usize,
    data: Vec<C>,
}

impl Mat {
    fn identity(num_qubits: usize) -> Mat {
        let dim = 1 << num_qubits;
        let mut data = vec![C::ZERO; dim * dim];
        for i in 0..dim {
            data[i * dim + i] = C::ONE;
        }
        Mat { dim, data }
    }

    fn get(&self, row: usize, col: usize) -> C {
        self.data[row * self.dim + col]
    }

    fn set(&mut self, row: usize, col: usize, v: C) {
        self.data[row * self.dim + col] = v;
    }

    /// Apply a single-qubit gate to every column of the matrix.
    fn apply_single(&mut self, g: [[C; 2]; 2], q: usize, num_qubits: usize) {
        let bit = 1 << (num_qubits - 1 - q);
        for col in 0..self.dim {
            for row in 0..self.dim {
                if row & bit != 0 {
                    continue;
                }
                let r0 = row;
                let r1 = row | bit;
                let a = self.get(r0, col);
                let b = self.get(r1, col);
                self.set(r0, col, g[0][0] * a + g[0][1] * b);
                self.set(r1, col, g[1][0] * a + g[1][1] * b);
            }
        }
    }

    fn apply_controlled_single(&mut self, g: [[C; 2]; 2], control: Qubit, target: Qubit, n: usize) {
        let (cb, tb) = (
            1 << (n - 1 - control as usize),
            1 << (n - 1 - target as usize),
        );
        for row in 0..self.dim {
            if row & cb == 0 || row & tb != 0 {
                continue;
            }
            let other = row | tb;
            for col in 0..self.dim {
                let (a, b) = (self.get(row, col), self.get(other, col));
                self.set(row, col, g[0][0] * a + g[0][1] * b);
                self.set(other, col, g[1][0] * a + g[1][1] * b);
            }
        }
    }

    /// Apply a controlled-NOT: flip target bit when control bit is set.
    fn apply_cnot(&mut self, control: usize, target: usize, num_qubits: usize) {
        let cb = 1 << (num_qubits - 1 - control);
        let tb = 1 << (num_qubits - 1 - target);
        for col in 0..self.dim {
            for row in 0..self.dim {
                if row & cb != 0 && row & tb == 0 {
                    let r1 = row | tb;
                    let a = self.get(row, col);
                    let b = self.get(r1, col);
                    self.set(row, col, b);
                    self.set(r1, col, a);
                }
            }
        }
    }

    /// Apply a controlled-Z: negate amplitudes where both operand bits are set.
    fn apply_cz(&mut self, control: usize, target: usize, num_qubits: usize) {
        let cb = 1 << (num_qubits - 1 - control);
        let tb = 1 << (num_qubits - 1 - target);
        let minus_one = C::new(-1.0, 0.0);
        for col in 0..self.dim {
            for row in 0..self.dim {
                if row & cb != 0 && row & tb != 0 {
                    self.set(row, col, minus_one * self.get(row, col));
                }
            }
        }
    }

    /// Apply a Toffoli: flip target bit when both control bits are set.
    fn apply_ccx(&mut self, c1: usize, c2: usize, target: usize, num_qubits: usize) {
        let c1b = 1 << (num_qubits - 1 - c1);
        let c2b = 1 << (num_qubits - 1 - c2);
        let tb = 1 << (num_qubits - 1 - target);
        for col in 0..self.dim {
            for row in 0..self.dim {
                if row & c1b != 0 && row & c2b != 0 && row & tb == 0 {
                    let r1 = row | tb;
                    let a = self.get(row, col);
                    let b = self.get(r1, col);
                    self.set(row, col, b);
                    self.set(r1, col, a);
                }
            }
        }
    }

    /// Apply a doubly controlled-Z: negate amplitudes where all three bits are set.
    fn apply_ccz(&mut self, q1: usize, q2: usize, q3: usize, num_qubits: usize) {
        let q1b = 1 << (num_qubits - 1 - q1);
        let q2b = 1 << (num_qubits - 1 - q2);
        let q3b = 1 << (num_qubits - 1 - q3);
        let minus_one = C::new(-1.0, 0.0);
        for col in 0..self.dim {
            for row in 0..self.dim {
                if row & q1b != 0 && row & q2b != 0 && row & q3b != 0 {
                    self.set(row, col, minus_one * self.get(row, col));
                }
            }
        }
    }
}

fn gate_matrix_x() -> [[C; 2]; 2] {
    [[C::ZERO, C::ONE], [C::ONE, C::ZERO]]
}

fn gate_matrix_h() -> [[C; 2]; 2] {
    let v = FRAC_1_SQRT_2;
    let p = C::new(v, 0.0);
    let m = C::new(-v, 0.0);
    [[p, p], [p, m]]
}

fn gate_matrix_s() -> [[C; 2]; 2] {
    [[C::ONE, C::ZERO], [C::ZERO, C::new(0.0, 1.0)]]
}

fn gate_matrix_sdg() -> [[C; 2]; 2] {
    [[C::ONE, C::ZERO], [C::ZERO, C::new(0.0, -1.0)]]
}

fn gate_matrix_z() -> [[C; 2]; 2] {
    [[C::ONE, C::ZERO], [C::ZERO, C::new(-1.0, 0.0)]]
}

fn gate_matrix_t() -> [[C; 2]; 2] {
    [[C::ONE, C::ZERO], [C::ZERO, C::polar(1.0, PI / 4.0)]]
}

fn gate_matrix_tdg() -> [[C; 2]; 2] {
    [[C::ONE, C::ZERO], [C::ZERO, C::polar(1.0, -PI / 4.0)]]
}

fn gate_matrix_y() -> [[C; 2]; 2] {
    [[C::ZERO, C::new(0.0, -1.0)], [C::new(0.0, 1.0), C::ZERO]]
}

fn gate_matrix_sx() -> [[C; 2]; 2] {
    let diagonal = C::new(0.5, 0.5);
    let off_diagonal = C::new(0.5, -0.5);
    [[diagonal, off_diagonal], [off_diagonal, diagonal]]
}

// A floating reference, not a certificate: multiply the symbolic and numeric
// phases separately. Converting their sum to one float can erase a quarter turn
// and make the oracle agree with the same bug in an SDK adapter.
fn angle_phase(angle: &crate::angle::Angle, half: bool) -> C {
    use crate::symbolic_angle::{Function, view::ExpressionRef};
    use num_traits::ToPrimitive;
    fn number(r: &crate::symbolic_angle::Rational) -> f64 {
        r.to_big_rational()
            .to_f64()
            .expect("finite reference scalar")
    }
    fn reference(a: &crate::angle::Angle) -> f64 {
        // A trigonometric argument affine in pi is reduced exactly first.
        if let ExpressionRef::Function(f @ (Function::Sin | Function::Cos | Function::Tan), a) =
            a.expression()
            && let Some((p, r)) = a.affine_coefficients()
        {
            let p = p.to_big_rational();
            let turns =
                num_rational::BigRational::new(p.numer() % (p.denom() * 2), p.denom().clone());
            let x = turns.to_f64().unwrap() * PI + reduced(&r.to_big_rational(), 2);
            return match f {
                Function::Sin => x.sin(),
                Function::Cos => x.cos(),
                _ => x.tan(),
            };
        }
        match a.expression() {
            ExpressionRef::Symbol(name) => panic!("bind {name} before matrix evaluation"),
            ExpressionRef::Rational(r) => number(&r),
            ExpressionRef::Pi(r) => number(&r) * PI,
            ExpressionRef::Sum(terms) => terms.map(|(c, a)| number(c) * reference(a)).sum(),
            ExpressionRef::Product {
                coefficient,
                factors,
            } => number(coefficient) * factors.iter().map(reference).product::<f64>(),
            ExpressionRef::Power(a, n) => reference(a).powf(n as f64),
            ExpressionRef::Function(f, a) => {
                let x = reference(a);
                match f {
                    Function::Sin => x.sin(),
                    Function::Cos => x.cos(),
                    Function::Tan => x.tan(),
                    Function::Exp => x.exp(),
                    Function::Ln => x.ln(),
                    Function::Sqrt => x.sqrt(),
                }
            }
        }
    }
    fn phase_of(a: &crate::angle::Angle, scale: &num_rational::BigRational, half: bool) -> C {
        let divisor = if half { 2.0 } else { 1.0 };
        match a.expression() {
            ExpressionRef::Pi(p) => {
                let r = p.to_big_rational() * scale;
                let period = if half { 4 } else { 2 };
                let n = r.numer() % (r.denom() * period);
                C::polar(
                    1.0,
                    num_rational::BigRational::new(n, r.denom().clone())
                        .to_f64()
                        .unwrap()
                        * PI
                        / divisor,
                )
            }
            ExpressionRef::Sum(terms) => terms.fold(C::ONE, |phase, (c, a)| {
                phase * phase_of(a, &(scale * c.to_big_rational()), half)
            }),
            ExpressionRef::Rational(r) => C::polar(
                1.0,
                reduced(&(r.to_big_rational() * scale), if half { 4 } else { 2 }) / divisor,
            ),
            _ => C::polar(1.0, reference(a) * scale.to_f64().unwrap() / divisor),
        }
    }
    phase_of(
        angle,
        &num_rational::BigRational::from_integer(1.into()),
        half,
    )
}
/// `x` reduced exactly modulo `period`·π, then rounded. Rounding a large exact
/// rational first would discard every bit below its binary64 spacing,
/// including any O(1) offset that was added to it.
fn reduced(x: &num_rational::BigRational, period: u32) -> f64 {
    use num_integer::Integer;
    use num_traits::ToPrimitive;
    let magnitude = x.numer().bits().saturating_sub(x.denom().bits()) as usize;
    if magnitude <= 8 {
        return x.to_f64().expect("finite reference scalar");
    }
    let precision = magnitude + 96;
    let tau = machin_pi(precision) * period;
    let scaled = (x.numer() << precision).div_floor(x.denom());
    let half: num_bigint::BigInt = &tau >> 1;
    let turns = (&scaled + half).div_floor(&tau);
    num_rational::BigRational::new(
        scaled - turns * tau,
        num_bigint::BigInt::from(1) << precision,
    )
    .to_f64()
    .expect("reduced reference scalar")
}

/// pi·2^bits by Machin's formula, independent of the interval kernel that the
/// oracle checks. Each series truncation errs by at most one unit, which the
/// guard bits absorb.
fn machin_pi(bits: usize) -> num_bigint::BigInt {
    use num_bigint::BigInt;
    use num_traits::Zero;
    let guard = 32;
    let unit = BigInt::from(1) << (bits + guard);
    let arctan_inverse = |x: u32| {
        let square = BigInt::from(x * x);
        let mut power = &unit / x;
        let mut sum = BigInt::zero();
        let mut k = 0u32;
        while !power.is_zero() {
            let term = &power / (2 * k + 1);
            if k.is_multiple_of(2) {
                sum += term;
            } else {
                sum -= term;
            }
            power /= &square;
            k += 1;
        }
        sum
    };
    (arctan_inverse(5) * 16 - arctan_inverse(239) * 4) >> guard
}

fn gate_matrix_p(theta: &crate::angle::Angle) -> [[C; 2]; 2] {
    [[C::ONE, C::ZERO], [C::ZERO, angle_phase(theta, false)]]
}
fn gate_matrix_rx(theta: &crate::angle::Angle) -> [[C; 2]; 2] {
    let phase = angle_phase(theta, true);
    let diagonal = C::new(phase.re, 0.0);
    let off_diagonal = C::new(0.0, -phase.im);
    [[diagonal, off_diagonal], [off_diagonal, diagonal]]
}
fn gate_matrix_ry(theta: &crate::angle::Angle) -> [[C; 2]; 2] {
    let phase = angle_phase(theta, true);
    let c = C::new(phase.re, 0.0);
    let s = C::new(phase.im, 0.0);
    [[c, s * -1.0], [s, c]]
}
fn gate_matrix_rz(theta: &crate::angle::Angle) -> [[C; 2]; 2] {
    let phase = angle_phase(theta, true);
    [[phase.conj(), C::ZERO], [C::ZERO, phase]]
}

pub(crate) fn circuit_unitary(circuit: &Circuit) -> Vec<Vec<C>> {
    let n = circuit.num_qubits;
    let mut mat = Mat::identity(n);
    fn apply(mat: &mut Mat, n: usize, gate: &Gate) {
        match gate {
            Gate::Custom(c) => {
                for term in c.expand() {
                    apply(mat, n, &term)
                }
            }
            Gate::x(q) => mat.apply_single(gate_matrix_x(), *q as usize, n),
            Gate::h(q) => mat.apply_single(gate_matrix_h(), *q as usize, n),
            Gate::s(q) => mat.apply_single(gate_matrix_s(), *q as usize, n),
            Gate::sdg(q) => mat.apply_single(gate_matrix_sdg(), *q as usize, n),
            Gate::z(q) => mat.apply_single(gate_matrix_z(), *q as usize, n),
            Gate::t(q) => mat.apply_single(gate_matrix_t(), *q as usize, n),
            Gate::tdg(q) => mat.apply_single(gate_matrix_tdg(), *q as usize, n),
            Gate::rz(theta, q) => mat.apply_single(gate_matrix_rz(theta), *q as usize, n),
            Gate::p(theta, q) => mat.apply_single(gate_matrix_p(theta), *q as usize, n),
            Gate::y(q) => mat.apply_single(gate_matrix_y(), *q as usize, n),
            Gate::sx(q) => mat.apply_single(gate_matrix_sx(), *q as usize, n),
            Gate::rx(theta, q) => mat.apply_single(gate_matrix_rx(theta), *q as usize, n),
            Gate::ry(theta, q) => mat.apply_single(gate_matrix_ry(theta), *q as usize, n),
            Gate::cy { control, target } => {
                mat.apply_controlled_single(gate_matrix_y(), *control, *target, n)
            }
            Gate::ch { control, target } => {
                mat.apply_controlled_single(gate_matrix_h(), *control, *target, n)
            }
            Gate::cp {
                lambda,
                control,
                target,
            } => mat.apply_controlled_single(gate_matrix_p(lambda), *control, *target, n),
            Gate::crx {
                theta,
                control,
                target,
            } => mat.apply_controlled_single(gate_matrix_rx(theta), *control, *target, n),
            Gate::cry {
                theta,
                control,
                target,
            } => mat.apply_controlled_single(gate_matrix_ry(theta), *control, *target, n),
            Gate::crz {
                theta,
                control,
                target,
            } => mat.apply_controlled_single(gate_matrix_rz(theta), *control, *target, n),
            Gate::cswap {
                control,
                first,
                second,
            } => {
                let (cb, a, b) = (
                    1 << (n - 1 - *control as usize),
                    1 << (n - 1 - *first as usize),
                    1 << (n - 1 - *second as usize),
                );
                for row in 0..mat.dim {
                    if row & cb != 0 && row & a == 0 && row & b != 0 {
                        let other = row ^ a ^ b;
                        for col in 0..mat.dim {
                            mat.data.swap(row * mat.dim + col, other * mat.dim + col);
                        }
                    }
                }
            }
            Gate::swap(a, b) => {
                let mask_a = 1 << (n - 1 - *a as usize);
                let mask_b = 1 << (n - 1 - *b as usize);
                for row in 0..mat.dim {
                    if row & mask_a == 0 && row & mask_b != 0 {
                        let other = row ^ mask_a ^ mask_b;
                        for col in 0..mat.dim {
                            mat.data.swap(row * mat.dim + col, other * mat.dim + col);
                        }
                    }
                }
            }
            Gate::cnot { control, target } => {
                mat.apply_cnot(*control as usize, *target as usize, n)
            }
            Gate::cz { control, target } => mat.apply_cz(*control as usize, *target as usize, n),
            Gate::ccx {
                control1,
                control2,
                target,
            } => mat.apply_ccx(*control1 as usize, *control2 as usize, *target as usize, n),
            Gate::ccz {
                control1,
                control2,
                target,
            } => mat.apply_ccz(*control1 as usize, *control2 as usize, *target as usize, n),
            Gate::measure { .. } | Gate::reset(_) => {
                panic!("circuit_unitary: measurement/reset is not a unitary operation")
            }
        }
    }
    for gate in &circuit.gates {
        apply(&mut mat, n, gate)
    }
    // convert to Vec<Vec<C>> for external use
    (0..mat.dim)
        .map(|r| (0..mat.dim).map(|c| mat.get(r, c)).collect())
        .collect()
}

/// Check if two unitaries are equal up to a global phase.
/// Finds the phase from the first nonzero entry, then checks all entries.
///
/// Panics if either circuit contains a measurement or reset — those are non-unitary
/// (CPTP) operations and unitary equivalence is not well-defined. Tests that need to
/// compare circuits with measurements should split off the unitary prefix.
pub fn circuits_equiv(a: &Circuit, b: &Circuit, tol: f64) -> bool {
    assert_eq!(a.num_qubits, b.num_qubits);
    assert!(
        !a.has_measurement(),
        "circuits_equiv: left circuit contains measurement/reset — not a unitary"
    );
    assert!(
        !b.has_measurement(),
        "circuits_equiv: right circuit contains measurement/reset — not a unitary"
    );
    let ua = circuit_unitary(a);
    let ub = circuit_unitary(b);
    let dim = ua.len();

    // Take the global phase at the largest entry of `ua`. A unitary has one of
    // modulus at least 1/sqrt(dim), so the pivot cannot amplify an entry's
    // error the way a barely-nonzero one would. Only the phase is used: a
    // magnitude mismatch at the pivot must still fail the comparison below.
    let mut pivot = (0, 0);
    for r in 0..dim {
        for c in 0..dim {
            if ua[r][c].norm_sq() > ua[pivot.0][pivot.1].norm_sq() {
                pivot = (r, c);
            }
        }
    }
    let (r, c) = pivot;
    let overlap = ub[r][c] * ua[r][c].conj();
    let norm = overlap.norm_sq().sqrt();
    let phase = if norm > 0.0 {
        overlap * (1.0 / norm)
    } else {
        C::ONE
    };

    // check: ub[r][c] ≈ phase * ua[r][c] for all r,c
    for r in 0..dim {
        for c in 0..dim {
            let expected = phase * ua[r][c];
            let diff = ub[r][c] - expected;
            if diff.norm_sq() > tol * tol {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::Gate;

    #[test]
    fn identity_is_identity() {
        let c = Circuit::new(1);
        let u = circuit_unitary(&c);
        assert!((u[0][0].re - 1.0).abs() < 1e-10);
        assert!((u[1][1].re - 1.0).abs() < 1e-10);
        assert!(u[0][1].norm_sq() < 1e-20);
        assert!(u[1][0].norm_sq() < 1e-20);
    }

    #[test]
    fn x_squared_is_identity() {
        let mut a = Circuit::new(1);
        a.apply(Gate::x(0));
        a.apply(Gate::x(0));
        let b = Circuit::new(1);
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn h_squared_is_identity() {
        let mut a = Circuit::new(1);
        a.apply(Gate::h(0));
        a.apply(Gate::h(0));
        let b = Circuit::new(1);
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn t_squared_is_s() {
        let mut a = Circuit::new(1);
        a.apply(Gate::t(0));
        a.apply(Gate::t(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::s(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn t_tdg_is_identity() {
        let mut a = Circuit::new(1);
        a.apply(Gate::t(0));
        a.apply(Gate::tdg(0));
        let b = Circuit::new(1);
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn s_is_rz_pi_over_2() {
        let mut a = Circuit::new(1);
        a.apply(Gate::s(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::rz(
            crate::angle_expr::parse("pi / 2.0", 1).unwrap(),
            0,
        ));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn cnot_swap_decomposition() {
        // SWAP = CNOT(0,1) CNOT(1,0) CNOT(0,1)
        let mut a = Circuit::new(2);
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        a.apply(Gate::cnot {
            control: 1,
            target: 0,
        });
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });

        // build SWAP directly: |00⟩→|00⟩, |01⟩→|10⟩, |10⟩→|01⟩, |11⟩→|11⟩
        let u = circuit_unitary(&a);
        assert!((u[0][0].re - 1.0).abs() < 1e-10);
        assert!((u[1][2].re - 1.0).abs() < 1e-10);
        assert!((u[2][1].re - 1.0).abs() < 1e-10);
        assert!((u[3][3].re - 1.0).abs() < 1e-10);
    }

    #[test]
    fn hxh_is_z() {
        // HXH = Z
        let mut a = Circuit::new(1);
        a.apply(Gate::h(0));
        a.apply(Gate::x(0));
        a.apply(Gate::h(0));
        // Z = S^2 = Rz(pi) up to global phase
        let mut b = Circuit::new(1);
        b.apply(Gate::s(0));
        b.apply(Gate::s(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn not_equiv_h_vs_x() {
        let mut a = Circuit::new(1);
        a.apply(Gate::h(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::x(0));
        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn ccx_equiv_decomposition() {
        // Standard Toffoli decomposition into 1- and 2-qubit gates
        let mut a = Circuit::new(3);
        a.apply(Gate::ccx {
            control1: 0,
            control2: 1,
            target: 2,
        });

        let mut b = Circuit::new(3);
        b.apply(Gate::h(2));
        b.apply(Gate::cnot {
            control: 1,
            target: 2,
        });
        b.apply(Gate::tdg(2));
        b.apply(Gate::cnot {
            control: 0,
            target: 2,
        });
        b.apply(Gate::t(2));
        b.apply(Gate::cnot {
            control: 1,
            target: 2,
        });
        b.apply(Gate::tdg(2));
        b.apply(Gate::cnot {
            control: 0,
            target: 2,
        });
        b.apply(Gate::t(1));
        b.apply(Gate::t(2));
        b.apply(Gate::h(2));
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        b.apply(Gate::t(0));
        b.apply(Gate::tdg(1));
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });

        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn ghz_3qubit_two_ways() {
        // Way 1: H(0), CNOT(0,1), CNOT(1,2)
        let mut a = Circuit::new(3);
        a.apply(Gate::h(0));
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        a.apply(Gate::cnot {
            control: 1,
            target: 2,
        });

        // Way 2: H(0), CNOT(0,1), CNOT(0,2) — fan-out from q0
        let mut b = Circuit::new(3);
        b.apply(Gate::h(0));
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        b.apply(Gate::cnot {
            control: 0,
            target: 2,
        });

        // These are NOT equivalent unitaries (same final state on |000⟩ but different maps)
        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn cnot_commute_disjoint_3qubit() {
        // CNOT(0,1) then CNOT(2,1) vs reversed order — disjoint controls, same target
        // These do NOT commute (both write to q1)
        let mut a = Circuit::new(3);
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        a.apply(Gate::cnot {
            control: 2,
            target: 1,
        });

        let mut b = Circuit::new(3);
        b.apply(Gate::cnot {
            control: 2,
            target: 1,
        });
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });

        // Actually XOR is commutative+associative, so these ARE equivalent
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn cnot_no_commute_overlapping() {
        // CNOT(0,1) then CNOT(1,2) vs reversed — these don't commute
        let mut a = Circuit::new(3);
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        a.apply(Gate::cnot {
            control: 1,
            target: 2,
        });

        let mut b = Circuit::new(3);
        b.apply(Gate::cnot {
            control: 1,
            target: 2,
        });
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });

        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn swap_3qubit_cycle() {
        // SWAP(0,1) then SWAP(1,2) = cyclic permutation 0→1→2→0
        // vs SWAP(1,2) then SWAP(0,1) = cyclic permutation 0→2→1→0
        fn swap(c: &mut Circuit, a: Qubit, b: Qubit) {
            c.apply(Gate::cnot {
                control: a,
                target: b,
            });
            c.apply(Gate::cnot {
                control: b,
                target: a,
            });
            c.apply(Gate::cnot {
                control: a,
                target: b,
            });
        }

        let mut a = Circuit::new(3);
        swap(&mut a, 0, 1);
        swap(&mut a, 1, 2);

        let mut b = Circuit::new(3);
        swap(&mut b, 1, 2);
        swap(&mut b, 0, 1);

        // different cyclic directions — not equivalent
        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn double_ccx_is_identity() {
        // Toffoli is self-inverse
        let mut a = Circuit::new(3);
        a.apply(Gate::ccx {
            control1: 0,
            control2: 1,
            target: 2,
        });
        a.apply(Gate::ccx {
            control1: 0,
            control2: 1,
            target: 2,
        });
        let b = Circuit::new(3);
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn t_phase_folding_3qubit() {
        // T on q0, CNOT(0,1), T on q1 is NOT the same as S on q0, CNOT(0,1)
        let mut a = Circuit::new(3);
        a.apply(Gate::t(0));
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        a.apply(Gate::t(1));

        let mut b = Circuit::new(3);
        b.apply(Gate::s(0));
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });

        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn four_qubit_parallel_cnots() {
        // CNOT(0,1) and CNOT(2,3) in either order — fully disjoint, must commute
        let mut a = Circuit::new(4);
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        a.apply(Gate::cnot {
            control: 2,
            target: 3,
        });

        let mut b = Circuit::new(4);
        b.apply(Gate::cnot {
            control: 2,
            target: 3,
        });
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });

        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn four_qubit_h_layer_order() {
        // H on all 4 qubits — order doesn't matter
        let mut a = Circuit::new(4);
        for q in 0..4 {
            a.apply(Gate::h(q));
        }

        let mut b = Circuit::new(4);
        for q in (0..4).rev() {
            b.apply(Gate::h(q));
        }

        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn four_qubit_cnot_ladder_not_reversible() {
        // CNOT ladder 0→1→2→3 vs 3→2→1→0 — different circuits
        let mut a = Circuit::new(4);
        for q in 0..3 {
            a.apply(Gate::cnot {
                control: q,
                target: q + 1,
            });
        }

        let mut b = Circuit::new(4);
        for q in (0..3).rev() {
            b.apply(Gate::cnot {
                control: q,
                target: q + 1,
            });
        }

        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn z_is_s_squared() {
        let mut a = Circuit::new(1);
        a.apply(Gate::z(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::s(0));
        b.apply(Gate::s(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn z_is_rz_pi() {
        let mut a = Circuit::new(1);
        a.apply(Gate::z(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::rz(crate::angle_expr::parse("pi", 1).unwrap(), 0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn sdg_is_rz_neg_half_pi() {
        let mut a = Circuit::new(1);
        a.apply(Gate::sdg(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::rz(
            crate::angle_expr::parse("-pi / 2.0", 1).unwrap(),
            0,
        ));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn s_sdg_is_identity() {
        let mut a = Circuit::new(1);
        a.apply(Gate::s(0));
        a.apply(Gate::sdg(0));
        let b = Circuit::new(1);
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn sdg_s_is_identity() {
        let mut a = Circuit::new(1);
        a.apply(Gate::sdg(0));
        a.apply(Gate::s(0));
        let b = Circuit::new(1);
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn z_z_is_identity() {
        let mut a = Circuit::new(1);
        a.apply(Gate::z(0));
        a.apply(Gate::z(0));
        let b = Circuit::new(1);
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn z_is_self_inverse() {
        let mut a = Circuit::new(1);
        a.apply(Gate::z(0));
        a.apply(Gate::z(0));
        let b = Circuit::new(1);
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn sdg_sdg_is_z() {
        let mut a = Circuit::new(1);
        a.apply(Gate::sdg(0));
        a.apply(Gate::sdg(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::z(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn hzh_is_x() {
        // HZH = X
        let mut a = Circuit::new(1);
        a.apply(Gate::h(0));
        a.apply(Gate::z(0));
        a.apply(Gate::h(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::x(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn hsdgh_is_not_s() {
        // HSdgH ≠ S (different from HZH=X pattern)
        let mut a = Circuit::new(1);
        a.apply(Gate::h(0));
        a.apply(Gate::sdg(0));
        a.apply(Gate::h(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::s(0));
        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn z_commutes_with_cnot_control() {
        // Z on control commutes with CNOT
        let mut a = Circuit::new(2);
        a.apply(Gate::z(0));
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        let mut b = Circuit::new(2);
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        b.apply(Gate::z(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn z_does_not_commute_with_cnot_target() {
        // Z on target does NOT commute with CNOT
        let mut a = Circuit::new(2);
        a.apply(Gate::z(1));
        a.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        let mut b = Circuit::new(2);
        b.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        b.apply(Gate::z(1));
        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn cz_equals_h_cnot_h() {
        let mut native = Circuit::new(2);
        native.apply(Gate::cz {
            control: 0,
            target: 1,
        });

        let mut decomposed = Circuit::new(2);
        decomposed.apply(Gate::h(1));
        decomposed.apply(Gate::cnot {
            control: 0,
            target: 1,
        });
        decomposed.apply(Gate::h(1));
        assert!(circuits_equiv(&native, &decomposed, 1e-10));
    }

    #[test]
    fn cz_is_symmetric() {
        let mut a = Circuit::new(3);
        a.apply(Gate::cz {
            control: 0,
            target: 2,
        });
        let mut b = Circuit::new(3);
        b.apply(Gate::cz {
            control: 2,
            target: 0,
        });
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn cz_squared_is_identity() {
        let mut a = Circuit::new(2);
        a.apply(Gate::cz {
            control: 0,
            target: 1,
        });
        a.apply(Gate::cz {
            control: 1,
            target: 0,
        });
        assert!(circuits_equiv(&a, &Circuit::new(2), 1e-10));
    }

    #[test]
    fn ccz_equals_h_ccx_h() {
        let mut native = Circuit::new(3);
        native.apply(Gate::ccz {
            control1: 0,
            control2: 1,
            target: 2,
        });

        let mut conjugated = Circuit::new(3);
        conjugated.apply(Gate::h(2));
        conjugated.apply(Gate::ccx {
            control1: 0,
            control2: 1,
            target: 2,
        });
        conjugated.apply(Gate::h(2));

        assert!(circuits_equiv(&native, &conjugated, 1e-10));
    }

    #[test]
    fn ccz_is_symmetric_in_all_operands() {
        let mut reference = Circuit::new(3);
        reference.apply(Gate::ccz {
            control1: 0,
            control2: 1,
            target: 2,
        });

        for [control1, control2, target] in [[0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]]
        {
            let mut permuted = Circuit::new(3);
            permuted.apply(Gate::ccz {
                control1,
                control2,
                target,
            });
            assert!(circuits_equiv(&reference, &permuted, 1e-10));
        }
    }

    #[test]
    fn ccz_squared_is_identity() {
        let mut c = Circuit::new(3);
        c.apply(Gate::ccz {
            control1: 0,
            control2: 1,
            target: 2,
        });
        c.apply(Gate::ccz {
            control1: 2,
            control2: 0,
            target: 1,
        });

        assert!(circuits_equiv(&c, &Circuit::new(3), 1e-10));
    }

    #[test]
    fn cz_commutes_with_diagonals_on_both_operands() {
        let mut a = Circuit::new(2);
        a.apply(Gate::t(0));
        a.apply(Gate::sdg(1));
        a.apply(Gate::cz {
            control: 0,
            target: 1,
        });

        let mut b = Circuit::new(2);
        b.apply(Gate::cz {
            control: 1,
            target: 0,
        });
        b.apply(Gate::t(0));
        b.apply(Gate::sdg(1));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn cz_does_not_commute_with_x_on_operand() {
        let mut a = Circuit::new(2);
        a.apply(Gate::x(0));
        a.apply(Gate::cz {
            control: 0,
            target: 1,
        });
        let mut b = Circuit::new(2);
        b.apply(Gate::cz {
            control: 0,
            target: 1,
        });
        b.apply(Gate::x(0));
        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn cz_commutes_with_cnot_when_target_is_outside_operands() {
        let mut a = Circuit::new(3);
        a.apply(Gate::cz {
            control: 0,
            target: 1,
        });
        a.apply(Gate::cnot {
            control: 0,
            target: 2,
        });
        let mut b = Circuit::new(3);
        b.apply(Gate::cnot {
            control: 0,
            target: 2,
        });
        b.apply(Gate::cz {
            control: 0,
            target: 1,
        });
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn cz_does_not_commute_with_cnot_targeting_operand() {
        let mut a = Circuit::new(3);
        a.apply(Gate::cz {
            control: 0,
            target: 1,
        });
        a.apply(Gate::cnot {
            control: 2,
            target: 1,
        });
        let mut b = Circuit::new(3);
        b.apply(Gate::cnot {
            control: 2,
            target: 1,
        });
        b.apply(Gate::cz {
            control: 0,
            target: 1,
        });
        assert!(!circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn sdg_three_times_is_s() {
        let mut a = Circuit::new(1);
        a.apply(Gate::sdg(0));
        a.apply(Gate::sdg(0));
        a.apply(Gate::sdg(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::s(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn s_three_times_is_sdg() {
        let mut a = Circuit::new(1);
        a.apply(Gate::s(0));
        a.apply(Gate::s(0));
        a.apply(Gate::s(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::sdg(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn six_t_is_sdg() {
        // 6T = 6*(π/4) = 3π/2 = Sdg
        let mut a = Circuit::new(1);
        for _ in 0..6 {
            a.apply(Gate::t(0));
        }
        let mut b = Circuit::new(1);
        b.apply(Gate::sdg(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn z_t_is_five_quarter_pi() {
        // Z + T = Rz(π) + Rz(π/4) = Rz(5π/4)
        let mut a = Circuit::new(1);
        a.apply(Gate::z(0));
        a.apply(Gate::t(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::rz(
            crate::angle_expr::parse("5.0 * pi / 4.0", 1).unwrap(),
            0,
        ));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    fn sdg_t_is_tdg() {
        // Sdg + T = -π/2 + π/4 = -π/4 = Tdg
        let mut a = Circuit::new(1);
        a.apply(Gate::sdg(0));
        a.apply(Gate::t(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::tdg(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }

    #[test]
    #[should_panic(expected = "measurement/reset")]
    fn equiv_panics_on_measurement_left() {
        let mut a = Circuit::with_cbits(1, 1);
        a.apply(Gate::measure { qubit: 0, cbit: 0 });
        let b = Circuit::new(1);
        circuits_equiv(&a, &b, 1e-10);
    }

    #[test]
    #[should_panic(expected = "measurement/reset")]
    fn equiv_panics_on_measurement_right() {
        let a = Circuit::new(1);
        let mut b = Circuit::with_cbits(1, 1);
        b.apply(Gate::measure { qubit: 0, cbit: 0 });
        circuits_equiv(&a, &b, 1e-10);
    }

    #[test]
    #[should_panic(expected = "measurement/reset")]
    fn equiv_panics_on_reset() {
        let mut a = Circuit::new(1);
        a.apply(Gate::reset(0));
        let b = Circuit::new(1);
        circuits_equiv(&a, &b, 1e-10);
    }

    #[test]
    fn s_tdg_is_t() {
        // S + Tdg = π/2 - π/4 = π/4 = T
        let mut a = Circuit::new(1);
        a.apply(Gate::s(0));
        a.apply(Gate::tdg(0));
        let mut b = Circuit::new(1);
        b.apply(Gate::t(0));
        assert!(circuits_equiv(&a, &b, 1e-10));
    }
}

#[cfg(test)]
mod native_tests;

#[test]
fn floating_reference_detects_lost_symbolic_quarter_turns() {
    use crate::angle::Angle;
    for magnitude in [1e17, -1e17, f64::MAX] {
        let numeric = Angle::from_f64(magnitude).unwrap();
        let mixed = Angle::pi_fraction(1, 4)
            .unwrap()
            .checked_add_signed(1, &numeric)
            .unwrap();
        let before = Circuit {
            num_qubits: 1,
            num_cbits: 0,
            gates: vec![Gate::p(mixed, 0)],
        };
        let wrong = Circuit {
            num_qubits: 1,
            num_cbits: 0,
            gates: vec![Gate::p(numeric, 0)],
        };
        assert!(!circuits_equiv(&before, &wrong, 1e-12));
    }
    let branch_phase = Circuit {
        num_qubits: 2,
        num_cbits: 0,
        gates: vec![Gate::crz {
            theta: Angle::pi_fraction(2, 1).unwrap(),
            control: 0,
            target: 1,
        }],
    };
    assert!(!circuits_equiv(&branch_phase, &Circuit::new(2), 1e-12));
}

#[test]
fn global_phase_pivot_does_not_amplify_small_entry_errors() {
    let a = Circuit::from_qasm("qreg q[1]; ry(pi-0.003) q[0];").unwrap();
    let b = Circuit::from_qasm("qreg q[1]; ry(pi-0.0028) q[0];").unwrap();
    assert!(circuits_equiv(&a, &b, 1e-3));
    assert!(!circuits_equiv(&a, &b, 1e-5));
    // A pivot that matches only in magnitude must not rescale the matrix.
    let c = Circuit::from_qasm("qreg q[1]; ry(pi-0.003) q[0]; rz(0.5) q[0];").unwrap();
    assert!(!circuits_equiv(&a, &c, 1e-3));
}

#[test]
fn large_exact_rationals_reduce_before_rounding() {
    let folded = Circuit::from_qasm("qreg q[1]; rz(1e20) q[0]; rz(1-1e20) q[0];").unwrap();
    let one = Circuit::from_qasm("qreg q[1]; rz(1) q[0];").unwrap();
    assert!(circuits_equiv(&folded, &one, 1e-9));
    assert!(!circuits_equiv(&folded, &Circuit::new(1), 1e-9));
    for (large, small) in [
        ("p(1e30+1/3) q[0]; p(-1e30) q[0];", "p(1/3) q[0];"),
        ("rx(5e40+2) q[0]; rx(-5e40) q[0];", "rx(2) q[0];"),
        ("p(sin(1e25*pi+1)) q[0];", "p(sin(1)) q[0];"),
        (
            "p(cos(1e25+1/2)-cos(1e25)) q[0];",
            "p(cos(1e25+1/2)-cos(1e25)) q[0];",
        ),
    ] {
        let a = Circuit::from_qasm(&format!("qreg q[1]; {large}")).unwrap();
        let b = Circuit::from_qasm(&format!("qreg q[1]; {small}")).unwrap();
        assert!(circuits_equiv(&a, &b, 1e-9), "{large}");
    }
    let shifted = Circuit::from_qasm("qreg q[1]; p(cos(1e25+1/2)) q[0];").unwrap();
    let unshifted = Circuit::from_qasm("qreg q[1]; p(cos(1e25)) q[0];").unwrap();
    assert!(!circuits_equiv(&shifted, &unshifted, 1e-3));
}
