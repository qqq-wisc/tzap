//! Only closed, side-effect-free expressions enter a pass. In particular,
//! never evaluate a cast, mutable variable or function call speculatively.
use crate::angle::{Angle, AngleContext};
use std::collections::HashMap;

#[derive(Clone)]
pub(super) enum Value {
    Int(i64),
    Real(Angle),
    // The bit width is significant even for mathematically equal angles.
    Fixed { bits: u32, ticks: u64 },
}

impl Value {
    fn number(s: &str) -> Option<Self> {
        let s = s.replace('_', "");
        for (prefix, radix) in [("0x", 16), ("0X", 16), ("0o", 8), ("0b", 2), ("0B", 2)] {
            if let Some(n) = s.strip_prefix(prefix) {
                return i64::from_str_radix(n, radix).ok().map(Self::Int);
            }
        }
        if s.contains(['.', 'e', 'E']) {
            AngleContext::default().parse(&s).ok().map(Self::Real)
        } else {
            s.parse().ok().map(Self::Int)
        }
    }

    pub fn angle(&self) -> Option<Angle> {
        match self {
            Self::Int(i) => Angle::rational(*i, 1).ok(),
            Self::Real(a) => Some(a.clone()),
            Self::Fixed { bits, ticks } => AngleContext::default()
                .big_pi_fraction((*ticks).into(), (1u64 << (bits - 1)).into())
                .ok(),
        }
    }

    fn binary(self, op: &str, b: Self) -> Option<Self> {
        if let (Self::Int(x), Self::Int(y)) = (&self, &b) {
            return Some(Self::Int(match op {
                "+" => x.checked_add(*y)?,
                "-" => x.checked_sub(*y)?,
                "*" => x.checked_mul(*y)?,
                "/" => x.checked_div(*y)?,
                "%" => x.checked_rem(*y)?,
                "**" => x.checked_pow((*y).try_into().ok()?)?,
                _ => return None,
            }));
        }
        if let Self::Fixed { bits, ticks: x } = self {
            let mask = u64::MAX >> (64 - bits);
            let ticks = match (op, b) {
                ("+", Self::Fixed { bits: n, ticks: y }) if n == bits => x.wrapping_add(y),
                ("-", Self::Fixed { bits: n, ticks: y }) if n == bits => x.wrapping_sub(y),
                ("*", Self::Int(y)) if y >= 0 => x.wrapping_mul(y as u64),
                ("/", Self::Int(y)) if y > 0 => x / (y as u64),
                _ => return None,
            };
            return Some(Self::Fixed {
                bits,
                ticks: ticks & mask,
            });
        }
        if let Self::Fixed { bits, .. } = b {
            if matches!(self, Self::Int(0)) && op == "-" {
                return Self::Fixed { bits, ticks: 0 }.binary("-", b);
            }
            return None;
        }
        let (x, y) = (self.angle()?, b.angle()?);
        let mut ctx = AngleContext::default();
        let a = match op {
            "+" => ctx.add(&x, &y),
            "-" => ctx.sub(&x, &y),
            "*" if x.as_rational().is_some() || y.as_rational().is_some() => ctx.mul(&x, &y),
            "/" if y.as_rational().is_some() => ctx.div(&x, &y),
            _ => return None,
        }
        .ok()?;
        Some(Self::Real(a))
    }
}

pub(super) type Constants<'a> = HashMap<&'a str, Value>;

peg::parser! {
    grammar constant(env: &Constants<'_>) for str {
        rule _ = [' '|'\n'|'\r'|'\t']*
        pub rule eval() -> Option<Value> = _ v:expression() _ {v}
        rule expression() -> Option<Value> = precedence! {
            x:(@) _ op:$(['+'|'-']) _ y:@ {x.and_then(|x| x.binary(op,y?))}
            --
            x:(@) _ op:$("*" !"*" / "/" / "%") _ y:@ {x.and_then(|x| x.binary(op,y?))}
            --
            "-" _ y:@ {y.and_then(|y| Value::Int(0).binary("-",y))}
            --
            x:@ _ "**" _ y:(@) {x.and_then(|x| x.binary("**",y?))}
            --
            "(" _ x:expression() _ ")" {x}
            s:$(("0x"/"0X") ['0'..='9'|'a'..='f'|'A'..='F'|'_']+
                / "0" ['b'|'B'|'o'] ['0'..='9'|'_']+
                / ['0'..='9'|'.'] ['0'..='9'|'.'|'_']* (['e'|'E'] ['+'|'-']? ['0'..='9'|'_']+)?)
                {Value::number(s)}
            s:$([c if c.is_alphabetic() || c=='_'] [c if c.is_alphanumeric() || c=='_']*) {
                match s {
                    "pi"|"π"=>Some(Value::Real(Angle::PI)),
                    "tau"|"τ"=>Some(Value::Real(Angle::pi_fraction(2,1).unwrap())),
                    _=>env.get(s).cloned(),
                }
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
        Value::Int(n) => Some(n),
        _ => None,
    }
}

pub(super) fn bind(ty: &str, s: &str, env: &Constants<'_>) -> Option<Value> {
    let value = eval(s, env)?;
    match ty {
        "float" | "float[64]" if !matches!(value, Value::Fixed { .. }) => {
            Some(Value::Real(value.angle()?))
        }
        _ if ty.starts_with("angle") => {
            let width = ty
                .strip_prefix("angle")?
                .trim()
                .strip_prefix('[')?
                .strip_suffix(']')?;
            let bits = u32::try_from(integer(width, env)?).ok()?;
            if !(1..=64).contains(&bits) {
                return None;
            }
            // Bind only exact ticks. Preserve any cast requiring a target
            // rounding decision, including non-dyadic multiples of pi.
            let a = value.angle()?;
            if a.is_zero() {
                return Some(Value::Fixed { bits, ticks: 0 });
            }
            let (n, d) = a.pi_coefficient()?.as_small()?;
            let scale = 1i128 << (bits - 1);
            if scale % i128::from(d) != 0 {
                return None;
            }
            let ticks = (i128::from(n) * (scale / i128::from(d))).rem_euclid(2 * scale);
            Some(Value::Fixed {
                bits,
                ticks: ticks as u64,
            })
        }
        _ => {
            let Value::Int(i) = value else { return None };
            let (signed, width) = if let Some(w) = ty.strip_prefix("uint") {
                (false, w)
            } else {
                (true, ty.strip_prefix("int")?)
            };
            let bits = if width.is_empty() {
                64
            } else {
                integer(width.trim().strip_prefix('[')?.strip_suffix(']')?, env)?
            };
            if !(1..=64).contains(&bits) {
                return None;
            }
            let limit = 1i128 << (bits - i64::from(signed));
            let min = if signed { -limit } else { 0 };
            (min..limit).contains(&i128::from(i)).then_some(value)
        }
    }
}
