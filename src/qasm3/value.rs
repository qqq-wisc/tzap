//! Only side-effect-free expressions enter a pass. Treat runtime names as symbols and
//! never evaluate a cast, mutable variable or function call speculatively.
use crate::angle::{Angle, AngleContext};
use num_rational::BigRational;
use num_traits::Signed;
use std::{
    collections::HashMap,
    f64::consts::{PI, TAU},
};

#[derive(Clone)]
pub(super) enum Value {
    // Only angle values permit exact modular arithmetic. None denotes
    // floating point, Some(0) the target's default angle precision.
    Symbolic(Angle, Option<u32>),
    // An angle of unknown precision in a gate definition. Keep the
    // unreduced expression for operations that respect a full turn.
    // Keep the source-order value across nested gate calls. A discrepancy
    // below the binding threshold can grow when the body scales the angle.
    // Fixed-width angle arguments are exact ticks and need no float model.
    Formal(Angle, Option<f64>),
    Int(i64, Option<IntType>),
    // Retain the source-order binary64 value separately from the exact
    // expression. Reconstructing it after simplification loses cancellation.
    Real(Angle, Precision, f64),
    // The bit width is significant even for mathematically equal angles.
    Fixed { bits: u32, ticks: u64 },
}

#[derive(Clone, Copy, PartialEq)]
pub(super) struct IntType {
    signed: bool,
    bits: u32,
}

impl IntType {
    // An omitted width is target-defined. Use the narrowest representation
    // that holds this constant as a lower bound for subsequent operations.
    fn minimum_bits(signed: bool, n: i64) -> u32 {
        if !signed {
            (64 - n.leading_zeros()).max(1)
        } else if n < 0 {
            65 - n.leading_ones()
        } else {
            65 - n.leading_zeros()
        }
    }

    fn contains(self, n: i64) -> bool {
        let limit = 1i128 << (self.bits - u32::from(self.signed));
        let min = if self.signed { -limit } else { 0 };
        (min..limit).contains(&i128::from(n))
    }
}

// Logical gate parameters use exact decimal and pi arithmetic. A classical
// float binding is a different boundary: any intermediate rounding could
// change the result, even if the final expression simplifies to zero.
#[derive(Clone, Copy, PartialEq)]
pub(super) enum Precision {
    Exact,
    NeedsRounding,
    Bound32,
    Bound64,
}

impl Precision {
    fn combine(self, rhs: Self) -> Option<Self> {
        use Precision::*;
        Some(match (self, rhs) {
            (Exact, p) | (p, Exact) => p,
            (NeedsRounding, NeedsRounding) => NeedsRounding,
            (NeedsRounding, _) | (_, NeedsRounding) => return None,
            // In mixed expressions requiring exactness at the lower width
            // is conservative regardless of promotion.
            (Bound32, _) | (_, Bound32) => Bound32,
            (Bound64, Bound64) => Bound64,
        })
    }
}

impl Value {
    fn number(s: &str) -> Option<Self> {
        let s = s.replace('_', "");
        for (prefix, radix) in [("0x", 16), ("0X", 16), ("0o", 8), ("0b", 2), ("0B", 2)] {
            if let Some(n) = s.strip_prefix(prefix) {
                return Some(Self::Int(i64::from_str_radix(n, radix).ok()?, None));
            }
        }
        if s.contains(['.', 'e', 'E']) {
            let a = AngleContext::default().parse(&s).ok()?;
            Self::real(a, Precision::Exact, s.parse().ok()?)
        } else {
            Some(Self::Int(s.parse().ok()?, None))
        }
    }

    fn fits_f32(a: &Angle) -> bool {
        a.to_f64_exact().is_some_and(|x| f64::from(x as f32) == x)
    }

    fn real(a: Angle, precision: Precision, rounded: f64) -> Option<Self> {
        if !rounded.is_finite() {
            return None;
        }
        // For pi multiples check the operation on the standard float[64]
        // value of pi, while keeping the mathematical coefficient for gates.
        let exact = || {
            if let Some(coef) = a.pi_coefficient() {
                let pi = Angle::from_f64(std::f64::consts::PI).ok()?;
                AngleContext::default()
                    .scale(&pi, &coef)
                    .ok()?
                    .to_f64_exact()
            } else {
                a.to_f64_exact()
            }
        };
        let precision = match precision {
            Precision::NeedsRounding => Precision::NeedsRounding,
            Precision::Exact if exact().is_none() => Precision::NeedsRounding,
            Precision::Bound32 if !Self::fits_f32(&a) => return None,
            Precision::Bound64 if exact().is_none() => return None,
            p => p,
        };
        Some(Self::Real(a, precision, rounded))
    }

    pub fn angle(&self) -> Option<Angle> {
        match self {
            Self::Int(i, _) => Angle::rational(*i, 1).ok(),
            Self::Real(a, ..) | Self::Symbolic(a, _) | Self::Formal(a, _) => Some(a.clone()),
            Self::Fixed { bits, ticks } => AngleContext::default()
                .big_pi_fraction((*ticks).into(), (1u64 << (bits - 1)).into())
                .ok(),
        }
    }

    pub(super) fn into_parameter(self) -> Option<Self> {
        if matches!(self, Self::Symbolic(..)) {
            return Some(self);
        }
        Some(Self::Formal(self.gate_angle()?, self.binary64()))
    }

    // Angle parameters wrap after each operation. Integer scaling and
    // addition commute with wrapping. Division and controlled axis rotations
    // do not. Leave those calls intact if the unreduced value might differ
    // from its representative in [0, 2*pi).
    pub fn phase_sensitive_angle(&self) -> Option<Angle> {
        let a = self.gate_angle()?;
        if let Self::Formal(_, rounded) = self {
            // A tiny discrepancy can put the operands on opposite sides
            // of a wrap, which division and controls can distinguish.
            if rounded.is_some_and(|x| !(0.0..TAU).contains(&x)) {
                return None;
            }
            let in_range = if let Some(p) = a.pi_coefficient() {
                let p = p.to_big_rational();
                !p.is_negative() && p.numer() < &(p.denom() * 2)
            } else {
                // A rational lower bound avoids any floating-point comparison.
                let r = a.as_rational()?.to_big_rational();
                !r.is_negative() && r.numer() <= &(r.denom() * 6)
            };
            if !in_range {
                return None;
            }
        }
        Some(a)
    }

    fn binary64(&self) -> Option<f64> {
        match self {
            Self::Real(_, _, x) => Some(*x),
            Self::Int(i, _) => Some(*i as f64),
            Self::Formal(_, x) => *x,
            Self::Fixed { .. } | Self::Symbolic(..) => None,
        }
    }

    // Keep symbolic gates only when source-order binary64 evaluation agrees
    // to within one binary64 spacing at a full turn. A relative tolerance
    // would permit arbitrarily large phase changes for large arguments.
    pub fn gate_angle(&self) -> Option<Angle> {
        let a = self.angle()?;
        if matches!(
            self,
            Self::Fixed { .. } | Self::Symbolic(..) | Self::Formal(_, None)
        ) {
            return Some(a);
        }
        let (p, q) = a.affine_coefficients()?;
        if p.is_zero() && self.precision() != Precision::NeedsRounding {
            return Some(a);
        }
        // The nearest f64 to pi is within 2^-52 of pi. Bound the
        // discrepancy in exact rationals, even for large cancelling terms.
        let p = p.to_big_rational();
        let projected = &p * BigRational::from_float(PI)? + q.to_big_rational();
        let delta = (projected - BigRational::from_float(self.binary64()?)?).abs();
        let unit = BigRational::from_float(f64::EPSILON)?;
        (delta + p.abs() * &unit <= unit * num_bigint::BigInt::from(4)).then_some(a)
    }

    fn precision(&self) -> Precision {
        match self {
            Self::Real(_, p, _) => *p,
            Self::Formal(_, Some(_)) => Precision::NeedsRounding,
            Self::Int(n, _) if (*n as f64) as i128 != i128::from(*n) => Precision::NeedsRounding,
            _ => Precision::Exact,
        }
    }

    fn negate(self) -> Option<Self> {
        match self {
            Self::Formal(a, x) => Some(Self::Formal(a.checked_neg().ok()?, x.map(|x| -x))),
            Self::Symbolic(a, width) => Some(Self::Symbolic(a.checked_neg().ok()?, width)),
            Self::Fixed { bits, ticks } => Some(Self::fixed(bits, ticks.wrapping_neg())),
            Self::Int(n, ty) => Self::checked(n.checked_neg()?, ty),
            Self::Real(a, p, x) => Some(Self::Real(AngleContext::default().neg(&a).ok()?, p, -x)),
        }
    }

    fn checked(n: i64, ty: Option<IntType>) -> Option<Self> {
        ty.is_none_or(|t| t.contains(n)).then_some(Self::Int(n, ty))
    }

    fn fixed(bits: u32, ticks: u64) -> Self {
        Self::Fixed {
            bits,
            ticks: ticks & (u64::MAX >> (64 - bits)),
        }
    }

    fn binary(self, op: &str, b: Self) -> Option<Self> {
        match (&self, &b) {
            (Self::Formal(..), _) | (_, Self::Formal(..)) => {
                let mut ctx = AngleContext::default();
                let (result, rounded) = match (&self, op, &b) {
                    (Self::Formal(x, u), "+" | "-", Self::Formal(y, v)) => {
                        let add = op == "+";
                        let rounded = match (u, v) {
                            (Some(u), Some(v)) => Some(if add { u + v } else { u - v }),
                            (None, None) => None,
                            // Mixed fixed and floating bindings have no common
                            // precision model. Leave this call in the source.
                            _ => return None,
                        };
                        (if add { ctx.add(x, y) } else { ctx.sub(x, y) }, rounded)
                    }
                    (Self::Formal(x, u), "*", Self::Int(n, _))
                    | (Self::Int(n, _), "*", Self::Formal(x, u))
                        if *n >= 0 =>
                    {
                        (
                            ctx.mul(x, &Angle::rational(*n, 1).ok()?),
                            u.map(|v| v * *n as f64),
                        )
                    }
                    (Self::Formal(_, u), "/", Self::Int(n, _)) if *n > 0 => (
                        ctx.div(&self.phase_sensitive_angle()?, &b.angle()?),
                        u.map(|v| v / *n as f64),
                    ),
                    // Angle / angle returns an unsigned integer, not a real ratio.
                    _ => return None,
                };
                if rounded.is_some_and(|v| !v.is_finite()) {
                    return None;
                }
                return Some(Self::Formal(result.ok()?, rounded));
            }
            (Self::Symbolic(..), _) | (_, Self::Symbolic(..)) => {
                // Avoid reassociation of floats and implicit width conversions.
                let mut ctx = AngleContext::default();
                let (result, width) = match (&self, op, &b) {
                    (Self::Symbolic(x, Some(w)), "+" | "-", Self::Symbolic(y, Some(v)))
                        if w == v =>
                    {
                        (
                            if op == "+" {
                                ctx.add(x, y)
                            } else {
                                ctx.sub(x, y)
                            },
                            *w,
                        )
                    }
                    (Self::Symbolic(x, Some(w)), "*", Self::Int(n, None))
                    | (Self::Int(n, None), "*", Self::Symbolic(x, Some(w))) => {
                        (ctx.mul(x, &Angle::rational(*n, 1).ok()?), *w)
                    }
                    _ => return None,
                };
                return Some(Self::Symbolic(result.ok()?, Some(width)));
            }
            (Self::Int(x, left), Self::Int(y, right)) => {
                // Integer promotions depend on the target's native int.
                // Fold only when neither conversion nor arithmetic needs
                // overflow, wrapping, or a choice of mixed signedness.
                let ty = match (left, right) {
                    (Some(l), Some(r)) if l.signed == r.signed => Some(IntType {
                        signed: l.signed,
                        bits: l.bits.max(r.bits),
                    }),
                    (Some(_), Some(_)) => return None,
                    _ => left.or(*right),
                };
                if ty.is_some_and(|t| !t.contains(*x) || !t.contains(*y)) {
                    return None;
                }
                let n = match op {
                    "+" => x.checked_add(*y)?,
                    "-" => x.checked_sub(*y)?,
                    "*" => x.checked_mul(*y)?,
                    "/" => x.checked_div(*y)?,
                    "%" => {
                        // For a signed minimum divided by -1 the quotient
                        // can overflow even when the remainder fits.
                        Self::checked(x.checked_div(*y)?, ty)?;
                        x.checked_rem(*y)?
                    }
                    "**" => x.checked_pow((*y).try_into().ok()?)?,
                    _ => return None,
                };
                return Self::checked(n, ty);
            }
            (Self::Fixed { bits, ticks: x }, Self::Fixed { bits: m, ticks: y }) => {
                let n = *bits.max(m);
                let (x, y) = (x << (n - bits), y << (n - m));
                match op {
                    "+" => return Some(Self::fixed(n, x.wrapping_add(y))),
                    "-" => return Some(Self::fixed(n, x.wrapping_sub(y))),
                    "/" => {
                        return Some(Self::Int(
                            x.checked_div(y)?.try_into().ok()?,
                            Some(IntType {
                                signed: false,
                                bits: n,
                            }),
                        ));
                    }
                    _ => return None,
                }
            }
            (Self::Fixed { bits, ticks }, Self::Int(y, ty))
            | (Self::Int(y, ty), Self::Fixed { bits, ticks }) => {
                let unsigned = IntType {
                    signed: false,
                    bits: *bits,
                };
                if ty.is_some_and(|t| t != unsigned) || !unsigned.contains(*y) {
                    return None;
                }
                let ticks = match op {
                    "*" => ticks.wrapping_mul(*y as u64),
                    "/" if matches!(self, Self::Fixed { .. }) => ticks.checked_div(*y as u64)?,
                    _ => return None,
                };
                return Some(Self::fixed(*bits, ticks));
            }
            (Self::Fixed { .. }, _) | (_, Self::Fixed { .. }) => return None,
            _ => {}
        }
        let precision = self.precision().combine(b.precision())?;
        let (x, y) = (self.angle()?, b.angle()?);
        if precision == Precision::Bound32 && !(Self::fits_f32(&x) && Self::fits_f32(&y)) {
            return None;
        }
        let mut ctx = AngleContext::default();
        let (u, v) = (self.binary64()?, b.binary64()?);
        let (a, rounded) = match op {
            "+" => (ctx.add(&x, &y), u + v),
            "-" => (ctx.sub(&x, &y), u - v),
            "*" if x.as_rational().is_some() || y.as_rational().is_some() => {
                (ctx.mul(&x, &y), u * v)
            }
            "/" if y.as_rational().is_some() => (ctx.div(&x, &y), u / v),
            _ => return None,
        };
        Self::real(a.ok()?, precision, rounded)
    }
}

// Builtins are ordinary global bindings. Removing an inner binding must
// not silently restore a builtin with the same name.
#[derive(Clone)]
pub(super) struct Constants<'a>(HashMap<&'a str, Value>);

impl Default for Constants<'_> {
    fn default() -> Self {
        let pi = Value::Real(Angle::PI, Precision::Exact, PI);
        let tau = Value::Real(Angle::pi_fraction(2, 1).unwrap(), Precision::Exact, TAU);
        Self(HashMap::from([
            ("pi", pi.clone()),
            ("π", pi),
            ("tau", tau.clone()),
            ("τ", tau),
        ]))
    }
}

impl<'a> Constants<'a> {
    pub fn remove(&mut self, name: &str) {
        self.0.remove(name);
    }

    pub fn insert(&mut self, name: &'a str, value: Value) {
        self.0.insert(name, value);
    }

    pub fn closed(&self) -> Self {
        let mut values = self.clone();
        values.0.retain(|_, v| !matches!(v, Value::Symbolic(..)));
        values
    }

    pub fn angle_widths(&self) -> HashMap<String, Option<u32>> {
        self.0
            .iter()
            .filter_map(|(&name, value)| match value {
                Value::Symbolic(_, w) => Some((name.to_owned(), *w)),
                _ => None,
            })
            .collect()
    }

    pub fn has_builtin_pi(&self) -> bool {
        matches!(self.0.get("pi"), Some(Value::Real(_, Precision::Exact, _)))
    }
}

peg::parser! {
    grammar constant(env: &Constants<'_>) for str {
        rule _ = [' '|'\n'|'\r'|'\t']*
        pub rule eval() -> Option<Value> = _ v:expression() _ {v}
        rule expression() -> Option<Value> = precedence! {
            x:(@) _ op:$(['+'|'-']) _ y:@ {x.and_then(|x| x.binary(op,y?))}
            --
            x:(@) _ op:$("*" !"*" / "/" / "%") _ y:@ {x.and_then(|x| x.binary(op,y?))}
            --
            "-" _ y:@ {y.and_then(|y| y.negate())}
            --
            x:@ _ "**" _ y:(@) {x.and_then(|x| x.binary("**",y?))}
            --
            "(" _ x:expression() _ ")" {x}
            s:$(("0x"/"0X") ['0'..='9'|'a'..='f'|'A'..='F'|'_']+
                / "0" ['b'|'B'|'o'] ['0'..='9'|'_']+
                / ['0'..='9'|'.'] ['0'..='9'|'.'|'_']* (['e'|'E'] ['+'|'-']? ['0'..='9'|'_']+)?)
                {Value::number(s)}
            s:$([c if c.is_alphabetic() || c=='_'] [c if c.is_alphanumeric() || c=='_']*) {
                env.0.get(s).cloned()
            }
        }
    }
}

pub(super) fn eval(s: &str, env: &Constants<'_>) -> Option<Value> {
    // Limit recursion in the optional evaluator, independently of syntax.
    if s.len() > 1024 || s.matches(['(', '-', '*']).count() > 48 {
        return None;
    }
    constant::eval(s, env).ok()?
}

pub(super) fn integer(s: &str, env: &Constants<'_>) -> Option<i64> {
    if let Ok(n) = s.parse() {
        return Some(n);
    }
    match eval(s, env)? {
        Value::Int(n, _) => Some(n),
        _ => None,
    }
}

pub(super) fn symbol(ty: &str, name: &str, env: &Constants<'_>) -> Option<Value> {
    let width = if ty.starts_with("float") {
        None
    } else {
        let suffix = ty.strip_prefix("angle")?.trim();
        Some(if suffix.is_empty() {
            0
        } else {
            let bits = integer(suffix.strip_prefix('[')?.strip_suffix(']')?, env)?;
            u32::try_from(bits).ok().filter(|&n| n > 0)?
        })
    };
    Some(Value::Symbolic(
        AngleContext::default().symbol(name).ok()?,
        width,
    ))
}

pub(super) fn bind(ty: &str, s: &str, env: &Constants<'_>) -> Option<Value> {
    let value = eval(s, env)?;
    let width = |suffix: &str| -> Option<u32> {
        let expr = suffix.trim().strip_prefix('[')?.strip_suffix(']')?;
        let bits = u32::try_from(integer(expr, env)?).ok()?;
        (1..=64).contains(&bits).then_some(bits)
    };
    if let Some(suffix) = ty.strip_prefix("float") {
        let precision = match if suffix.is_empty() {
            64
        } else {
            width(suffix)?
        } {
            32 => Precision::Bound32,
            64 => Precision::Bound64,
            _ => return None,
        };
        if matches!(value, Value::Fixed { .. }) || value.precision() == Precision::NeedsRounding {
            return None;
        }
        return Value::real(value.angle()?, precision, value.binary64()?);
    }
    if let Some(suffix) = ty.strip_prefix("angle") {
        let bits = width(suffix)?;
        if let Value::Fixed { bits: from, ticks } = value {
            let ticks = if bits >= from {
                ticks << (bits - from)
            } else {
                // Narrowing may round or truncate, depending on pragmas.
                let shift = from - bits;
                if ticks.trailing_zeros() < shift {
                    return None;
                }
                ticks >> shift
            };
            return Some(Value::Fixed { bits, ticks });
        }
        if value.precision() == Precision::NeedsRounding {
            return None;
        }
        // Bind only exact ticks, leaving non-dyadic conversions in source.
        let a = value.gate_angle()?;
        if a.is_zero() {
            return Some(Value::Fixed { bits, ticks: 0 });
        }
        let (n, d) = a.pi_coefficient()?.as_small()?;
        let scale = 1i128 << (bits - 1);
        if scale % i128::from(d) != 0 {
            return None;
        }
        let ticks = (i128::from(n) * (scale / i128::from(d))).rem_euclid(2 * scale);
        return Some(Value::Fixed {
            bits,
            ticks: ticks as u64,
        });
    }
    let Value::Int(n, _) = value else { return None };
    let (signed, suffix) = if let Some(w) = ty.strip_prefix("uint") {
        (false, w)
    } else {
        (true, ty.strip_prefix("int")?)
    };
    let bits = if suffix.is_empty() {
        IntType::minimum_bits(signed, n)
    } else {
        width(suffix)?
    };
    Value::checked(n, Some(IntType { signed, bits }))
}

#[cfg(test)]
mod tests;
