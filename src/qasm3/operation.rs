//! Resolve each operation once, before expanding a register broadcast.
//! Never apply a control to a projective decomposition.
use super::{
    syntax::Call,
    value::{eval, integer},
    wires::Scope,
};
use crate::{
    angle::Angle,
    circuit::{CustomDefinition, CustomGate, Gate},
    qasm::Native,
};
use std::sync::Arc;

fn native(name: &str) -> Option<Native> {
    Native::lookup(match name {
        "gphase" | "phase" => "p",
        "cphase" => "cp",
        other => other,
    })
}

pub(super) fn is_standard(name: &str) -> bool {
    !matches!(name, "U" | "ccz" | "cu1") && signature(name).is_some()
}

pub(super) fn signature(name: &str) -> Option<(usize, usize)> {
    match name {
        "cu" => Some((4, 2)),
        "gphase" => None,
        _ => native(name).map(Native::signature),
    }
}

pub(super) enum Resolved {
    Native(Operation),
    Custom(Arc<CustomDefinition>),
    Expanded(Vec<Gate>),
}

impl Resolved {
    pub fn resolve(
        call: &Call<'_>,
        scope: &Scope<'_>,
        inline: bool,
        strict: bool,
    ) -> Result<Option<Self>, String> {
        // A hidden or calibrated U also prevents builtin-only emission
        // when the operation was reached through a user definition.
        if scope.blocked.contains("U") {
            return Ok(None);
        }
        if let Some(definition) = scope.definitions.get(call.name) {
            return definition.instantiate(call, scope, inline, strict);
        }
        if scope.blocked.contains(call.name) {
            return Ok(None);
        }
        Self::internal(call, scope)
    }

    pub fn internal(call: &Call<'_>, scope: &Scope<'_>) -> Result<Option<Self>, String> {
        if call.name == "cu" {
            cu(call, scope)
        } else {
            Operation::resolve(call, scope).map(|op| op.map(Self::Native))
        }
    }

    pub fn cost(&self) -> usize {
        match self {
            Self::Native(op) => op.cost(),
            Self::Custom(_) => 1,
            Self::Expanded(body) => body.len().max(1),
        }
    }
    pub fn emit(&self, q: &[u32], out: &mut Vec<Gate>) {
        match self {
            Self::Native(op) => op.emit(q, out),
            Self::Custom(definition) => {
                let mut operands = [0; 3];
                operands[..q.len()].copy_from_slice(q);
                out.push(Gate::Custom(CustomGate {
                    definition: definition.clone(),
                    operands,
                }));
            }
            Self::Expanded(body) => {
                out.extend(body.iter().map(|gate| gate.map_qubits(|i| q[i as usize])))
            }
        }
    }
}

// CU(theta,phi,lambda,gamma) retains the Euler global phase on the control.
fn cu(call: &Call<'_>, scope: &Scope<'_>) -> Result<Option<Resolved>, String> {
    if !call.modifiers.is_empty() {
        return Ok(None);
    }
    let [theta, phi, lambda, gamma] = call.params.as_slice() else {
        return Err("cu expects four parameters".into());
    };
    if call.operands.len() != 2 {
        return Err("cu expects two operands".into());
    }
    let resolve = || {
        let angle = |s| eval(s, &scope.constants)?.phase_sensitive_angle();
        let (theta, phi, lambda, gamma) =
            (angle(theta)?, angle(phi)?, angle(lambda)?, angle(gamma)?);
        if [&theta, &phi, &lambda, &gamma]
            .iter()
            .any(|a| a.has_symbols())
        {
            return None;
        }
        // The published 3.1 matrix and the reference stdgates.inc
        // differ by a control phase for general theta. Keep cu intact
        // unless the two conventions agree.
        if !theta.is_zero() {
            return None;
        }
        // U(0,phi,lambda) is diagonal. Apply gamma to the control.
        let sum = crate::angle::AngleContext::default()
            .add(&lambda, &phi)
            .ok()?;
        Some(Resolved::Expanded(vec![
            Gate::p(gamma, 0),
            Gate::cp {
                lambda: sum,
                control: 0,
                target: 1,
            },
        ]))
    };
    Ok(resolve())
}

pub(super) struct Operation {
    gate: Native,
    params: Vec<Angle>,
    negative: Vec<usize>,
    repeat: usize,
}

impl Operation {
    pub(super) fn resolve(call: &Call<'_>, scope: &Scope<'_>) -> Result<Option<Self>, String> {
        use Native::*;
        let Some(mut gate) = native(call.name) else {
            return Ok(None);
        };
        let mut power = 1i64;
        let mut controls = 0usize;
        let mut negative = vec![];
        for &(modifier, n) in &call.modifiers {
            let n = match n {
                None => 1,
                Some(s) => match integer(s, &scope.constants) {
                    Some(i) => i,
                    None => return Ok(None),
                },
            };
            match modifier {
                "ctrl" | "negctrl" => {
                    if n < 1 {
                        return Err("control count must be positive".into());
                    }
                    // The 3.1 formula for negctrl(n) tests !(c1 && ... && cn).
                    // Only explicit chains of negctrl test each bit separately.
                    if n > 2 || (modifier == "negctrl" && n > 1) {
                        return Ok(None);
                    }
                    if modifier == "negctrl" {
                        negative.extend(controls..controls + n as usize)
                    }
                    controls += n as usize;
                }
                "inv" => power = -power,
                _ => {
                    let Some(p) = power.checked_mul(n).filter(|p| p.unsigned_abs() <= 256) else {
                        return Ok(None);
                    };
                    power = p;
                }
            }
        }
        if call.name == "gphase" {
            if controls == 0 {
                return Ok(None);
            }
            controls -= 1;
        }
        let (parameters, arity) = gate.signature();
        if parameters != call.params.len() || arity + controls != call.operands.len() {
            return Err(format!(
                "{} expects {parameters} parameters and {} operands",
                call.name,
                arity + controls
            ));
        }
        let Some(mut params) = call
            .params
            .iter()
            .map(|s| {
                let value = eval(s, &scope.constants)?;
                if matches!(gate, Crx | Cry | Crz) || controls > 0 && matches!(gate, Rx | Ry | Rz) {
                    value.phase_sensitive_angle()
                } else {
                    value.gate_angle()
                }
            })
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(None);
        };
        if params.iter().any(Angle::has_symbols)
            && (controls != 0 || !matches!(gate, Rz | Rx | Ry | P))
        {
            return Ok(None);
        }
        for _ in 0..controls {
            gate = match gate {
                X => Cx,
                Y => Cy,
                Z => Cz,
                H => Ch,
                P => Cp,
                Rx => Crx,
                Ry => Cry,
                Rz => Crz,
                Swap => Cswap,
                Cx => Ccx,
                Cz => Ccz,
                S | Sdg | T | Tdg => {
                    let k = match gate {
                        S => 2,
                        Sdg => -2,
                        T => 1,
                        _ => -1,
                    };
                    params.push(Angle::pi_fraction(k, 4).unwrap());
                    Cp
                }
                _ => return Ok(None),
            };
        }
        if power < 0 {
            gate = match gate {
                S => Sdg,
                Sdg => S,
                T => Tdg,
                Tdg => T,
                Sx => {
                    power *= 3;
                    Sx
                }
                U2 | U => return Ok(None),
                _ => {
                    for p in &mut params {
                        let Ok(neg) = p.checked_neg() else {
                            return Ok(None);
                        };
                        *p = neg;
                    }
                    gate
                }
            };
        }
        Ok(Some(Self {
            gate,
            params,
            negative,
            repeat: power.unsigned_abs() as usize,
        }))
    }

    pub(super) fn cost(&self) -> usize {
        self.repeat * self.gate.emitted() + self.negative.len() * 2
    }
    pub(super) fn emit(&self, q: &[u32], out: &mut Vec<Gate>) {
        for &i in &self.negative {
            out.push(Gate::x(q[i]))
        }
        for _ in 0..self.repeat {
            // The projective Euler expansion of U often has one or two
            // zero angles. Don't introduce identity rotations as pass input.
            if matches!(self.gate, Native::U | Native::U2) {
                let mut euler = Vec::with_capacity(3);
                self.gate.emit(&self.params, q, &mut euler);
                out.extend(
                    euler
                        .into_iter()
                        .filter(|g| !g.angle().is_some_and(Angle::is_zero)),
                );
            } else {
                self.gate.emit(&self.params, q, out);
            }
        }
        for &i in self.negative.iter().rev() {
            out.push(Gate::x(q[i]))
        }
    }
}
