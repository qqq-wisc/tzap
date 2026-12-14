//! Resolve a gate in its definition environment. Expansions are transactional:
//! a failure in any child leaves the entire outer call in the source.
use super::{
    operation::{Resolved, signature},
    syntax::{Call, Definition, Kind},
    value::{Constants, eval},
    wires::Scope,
};
use crate::circuit::{CustomDefinition, Gate};
use std::{collections::HashSet, sync::Arc};

const MAX_DEPTH: usize = 32;
const MAX_BODY: usize = 65_536;

pub(super) struct Template<'a> {
    arity: usize,
    params: Vec<&'a str>,
    calls: Vec<(Call<'a>, Vec<usize>)>,
    global_phases: Vec<&'a str>,
    env: Scope<'a>,
    depth: usize,
    exact: Option<Arc<CustomDefinition>>,
}

impl<'a> Template<'a> {
    pub fn compile(def: &Definition<'a>, scope: &Scope<'a>, strict: bool) -> Option<Self> {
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
        let mut global_phases = Vec::new();
        for stmt in &def.body {
            // Only uncontrolled invocations of templates may be expanded.
            // A controlled gphase is a regular call and must be emitted.
            if strict
                && !stmt.annotated
                && let Kind::GlobalPhase(angle) = stmt.kind
            {
                global_phases.push(angle);
                continue;
            }
            let Kind::Call(call) = &stmt.kind else {
                return None;
            };
            if stmt.annotated || call.name == def.name || scope.blocked.contains("U") {
                return None;
            }
            if let Some(child) = scope.definitions.get(call.name) {
                depth = depth.max(child.depth + 1);
                if depth > MAX_DEPTH {
                    return None;
                }
                env.definitions.insert(call.name, child.clone());
            } else if scope.blocked.contains(call.name)
                || (signature(call.name).is_none() && !(strict && call.name == "gphase"))
            {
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
            global_phases,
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
        // Evaluate in the bound environment before discarding global phases.
        // An expression with unknown effects must still prevent expansion.
        for phase in &self.global_phases {
            *work = work.checked_sub(1)?;
            eval(phase, &env.constants)?;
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
            } else {
                Resolved::internal(call, &env).ok()??.emit(&q, out);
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
        strict: bool,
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
        // Retain exact custom gates for SuperOpt. For strict conversion,
        // expand any other resolvable call before forming the circuit.
        if !inline && (!strict || self.exact.is_some()) {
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
