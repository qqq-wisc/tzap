//! Resolve a gate in its definition environment. Expansions are transactional:
//! a failure in any child leaves the entire outer call in the source.
use super::{
    lower::Operation,
    syntax::{Call, Definition, Kind},
    value::{Constants, eval},
    wires::Scope,
};
use crate::circuit::{CustomDefinition, CustomGate, Gate};
use std::{collections::HashSet, sync::Arc};

const MAX_DEPTH: usize = 32;
const MAX_BODY: usize = 65_536;

pub(super) struct Template<'a> {
    arity: usize,
    params: Vec<&'a str>,
    calls: Vec<(Call<'a>, Vec<usize>)>,
    env: Scope<'a>,
    depth: usize,
    exact: Option<Arc<CustomDefinition>>,
}

impl<'a> Template<'a> {
    pub fn compile(def: &Definition<'a>, scope: &Scope<'a>) -> Option<Self> {
        let mut names = HashSet::new();
        if def
            .params
            .iter()
            .chain(&def.qubits)
            .any(|n| !names.insert(n))
        {
            return None;
        }
        let mut env = scope.gate_environment();
        let mut depth = 1;
        let mut calls = Vec::new();
        for stmt in &def.body {
            let Kind::Call(call) = &stmt.kind else {
                return None;
            };
            if stmt.annotated || call.name == def.name || scope.custom.contains("U") {
                return None;
            }
            if let Some(child) = scope.definitions.get(call.name) {
                depth = depth.max(child.depth + 1);
                if depth > MAX_DEPTH {
                    return None;
                }
                env.definitions.insert(call.name, child.clone());
            } else if scope.custom.contains(call.name) || !is_internal(call.name) {
                return None;
            }
            let mut used = HashSet::new();
            let indices = call
                .operands
                .iter()
                .map(|q| {
                    if !q.indices.is_empty() || !used.insert(q.name) {
                        return None;
                    }
                    def.qubits.iter().position(|n| *n == q.name)
                })
                .collect::<Option<Vec<_>>>()?;
            calls.push((call.clone(), indices));
        }
        let mut template = Self {
            arity: def.qubits.len(),
            params: def.params.clone(),
            calls,
            env,
            depth,
            exact: None,
        };
        if def.params.is_empty() && def.qubits.len() <= 3 {
            let mut body = vec![];
            let wires = (0..def.qubits.len() as u32).collect::<Vec<_>>();
            let mut work = MAX_BODY;
            template.expand(&[], &scope.constants, &wires, &mut body, &mut work)?;
            // P(k*pi/4) is exactly a product of the named phase gates.
            // Do not use the projective Rz identity inside a definition.
            if body.iter().any(|g| matches!(g, Gate::p(..))) {
                let mut fixed = Vec::with_capacity(body.len());
                for g in body {
                    match g {
                        Gate::p(a, q) if a.projective_quarters().is_some() => {
                            fixed.extend(a.rotation_gates(q))
                        }
                        gate => fixed.push(gate),
                    }
                }
                body = fixed;
            }
            if crate::super_opt::exact_definition(&body, wires.len()) {
                template.exact = Some(Arc::new(CustomDefinition {
                    name: def.name.into(),
                    arity: wires.len(),
                    body,
                }));
            }
        }
        Some(template)
    }

    fn expand(
        &self,
        args: &[&str],
        caller: &Constants<'_>,
        wires: &[u32],
        out: &mut Vec<Gate>,
        work: &mut usize,
    ) -> Option<()> {
        if self.params.len() != args.len() {
            return None;
        }
        let mut env = self.env.clone();
        for (&param, arg) in self.params.iter().zip(args) {
            env.constants
                .insert(param, eval(arg, caller)?.into_parameter()?);
        }
        for (call, indices) in &self.calls {
            *work = work.checked_sub(1)?;
            let q = indices
                .iter()
                .map(|&i| wires.get(i).copied())
                .collect::<Option<Vec<_>>>()?;
            if let Some(child) = env.definitions.get(call.name) {
                if !call.modifiers.is_empty() || child.arity != q.len() {
                    return None;
                }
                child.expand(&call.params, &env.constants, &q, out, work)?;
            } else if call.name == "cu" {
                cu(call, &env).ok()??.emit(&q, out);
            } else {
                let op = Operation::resolve(call, &env).ok()??;
                op.emit(&q, out);
            }
            if out.len() > MAX_BODY {
                return None;
            }
        }
        Some(())
    }

    pub fn instantiate(
        &self,
        call: &Call<'_>,
        scope: &Scope<'_>,
        inline: bool,
    ) -> Result<Option<Resolved>, String> {
        if !call.modifiers.is_empty() {
            return Ok(None);
        }
        if call.params.len() != self.params.len() || call.operands.len() != self.arity {
            return Err(format!(
                "{} expects {} parameters and {} operands",
                call.name,
                self.params.len(),
                self.arity
            ));
        }
        if !inline {
            return Ok(self.exact.clone().map(Resolved::Custom));
        }
        let mut out = vec![];
        let wires = (0..self.arity as u32).collect::<Vec<_>>();
        let mut work = MAX_BODY;
        Ok(self
            .expand(&call.params, &scope.constants, &wires, &mut out, &mut work)
            .map(|()| Resolved::Expanded(out)))
    }
}

pub(super) fn is_internal(name: &str) -> bool {
    crate::qasm::Native::lookup(name).is_some() || matches!(name, "phase" | "cphase" | "cu")
}

pub(super) enum Resolved {
    Native(Operation),
    Custom(Arc<CustomDefinition>),
    Expanded(Vec<Gate>),
}

impl Resolved {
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
pub(super) fn cu(call: &Call<'_>, scope: &Scope<'_>) -> Result<Option<Resolved>, String> {
    if !call.modifiers.is_empty() || scope.custom.contains("U") {
        return Ok(None);
    }
    let [theta, phi, lambda, gamma] = call.params.as_slice() else {
        return Err("cu expects four parameters".into());
    };
    if call.operands.len() != 2 {
        return Err("cu expects two operands".into());
    }
    let resolve = || {
        let angle = |s| eval(s, &scope.constants)?.gate_angle();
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
