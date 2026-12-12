//! Translate only operations whose complete meaning is known. Never apply a
//! control to a projective decomposition (in particular U or a user gate).
use super::{
    Program, Region,
    custom::{Resolved, Template},
    syntax::{Block, Call, Kind, Statement},
    value::{eval, integer},
    wires::{Index, Lanes, Scope, Wire},
};
use crate::{
    angle::Angle,
    circuit::{Circuit, Gate, GateSet},
    qasm::Native,
};
use std::{
    collections::{HashMap, HashSet},
    ops::Range,
};

pub(super) struct Operation {
    gate: Native,
    params: Vec<Angle>,
    negative: Vec<usize>,
    repeat: usize,
}

impl Operation {
    pub(super) fn resolve(call: &Call<'_>, scope: &Scope<'_>) -> Result<Option<Self>, String> {
        use Native::*;
        if scope.custom.contains(call.name) || scope.custom.contains("U") {
            return Ok(None);
        }
        let Some(mut gate) = Native::lookup(match call.name {
            "gphase" | "phase" => "p",
            "cphase" => "cp",
            s => s,
        }) else {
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
            .map(|s| eval(s, &scope.constants)?.gate_angle())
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

#[derive(Default)]
struct Builder<'a> {
    ids: HashMap<Wire<'a>, u32>,
    // Two different subscripts of the same register may alias at runtime.
    indices: HashMap<usize, Index<'a>>,
    names: Vec<String>,
    spans: Vec<Range<usize>>,
    gates: Vec<Gate>,
    single: bool,
    uses_library: bool,
    force: bool,
}

impl<'a> Builder<'a> {
    fn intern(&mut self, (wire, label): &(Wire<'a>, String)) -> u32 {
        *self.ids.entry(*wire).or_insert_with(|| {
            self.names.push(label.clone());
            (self.names.len() - 1) as u32
        })
    }

    fn finish(&mut self, p: &mut Program, scope: &Scope<'_>) {
        if self.spans.is_empty() {
            return;
        }
        let b = std::mem::take(self);
        let mut circuit = Circuit::new(b.names.len());
        circuit.gates = b.gates;
        let mut shadowed = GateSet::EMPTY;
        for name in &scope.custom {
            if let Some(kind) = crate::circuit::GateKind::parse(name)
                && kind != crate::circuit::GateKind::Custom
            {
                shadowed.insert(kind)
            }
            if *name == "z" {
                shadowed.insert(crate::circuit::GateKind::Ccz)
            }
        }
        p.regions.push(Region {
            angle_widths: if circuit
                .gates()
                .iter()
                .any(|g| g.angle().is_some_and(Angle::has_symbols))
            {
                scope.constants.angle_widths()
            } else {
                HashMap::new()
            },
            circuit,
            force: b.force,
            names: b.names,
            spans: b.spans,
            single: b.single,
            builtins_only: !scope.standard && !b.uses_library,
            pi_shadowed: !scope.constants.has_builtin_pi(),
            shadowed,
        });
    }

    fn add(
        &mut self,
        op: Resolved,
        args: Vec<Lanes<'a>>,
        stmt: &Statement,
        scope: &Scope<'_>,
        p: &mut Program,
    ) -> Result<(), String> {
        let width = args.iter().map(Vec::len).max().unwrap_or(0);
        let Kind::Call(call) = &stmt.kind else {
            unreachable!()
        };
        if args
            .iter()
            .zip(&call.operands)
            .any(|(lanes, arg)| lanes.len() != width && !(lanes.len() == 1 && scope.is_scalar(arg)))
        {
            return Err("incompatible broadcast widths".into());
        }
        let mut local = HashMap::new();
        let compatible =
            |a: Index, b: Index| matches!((a, b), (Index::Fixed(_), Index::Fixed(_))) || a == b;
        for (Wire(id, index), _) in args.iter().flatten() {
            if local
                .insert(*id, *index)
                .is_some_and(|i| !compatible(i, *index))
            {
                self.finish(p, scope);
                return Ok(());
            }
        }
        // Formal parameters cannot overlap each other, but the caller
        // may pass a hardware qubit also named directly in the body.
        if scope.in_subroutine {
            let physical = local.contains_key(&0);
            if physical && local.len() > 1 {
                self.finish(p, scope);
                return Ok(());
            }
            if !self.indices.is_empty() && self.indices.contains_key(&0) != physical {
                self.finish(p, scope);
            }
        }
        if local.iter().any(|(id, index)| {
            self.indices
                .get(id)
                .is_some_and(|i| !compatible(*i, *index))
        }) {
            self.finish(p, scope)
        }
        self.indices.extend(local);
        self.force |= matches!(op, Resolved::Expanded(_));
        if width > 1 || op.cost() > 1 || matches!(op, Resolved::Expanded(_)) {
            p.budget = p
                .budget
                .checked_sub(
                    width
                        .checked_mul(op.cost())
                        .ok_or("gate expansion limit exceeded")?,
                )
                .ok_or("gate expansion limit exceeded")?;
        }
        for lane in 0..width {
            let mut q = smallvec::SmallVec::<[u32; 3]>::from_elem(0, args.len());
            for (i, arg) in args.iter().enumerate() {
                let id = self.intern(&arg[if arg.len() == 1 { 0 } else { lane }]);
                if q[..i].contains(&id) {
                    return Err("gate operands must be distinct".into());
                }
                q[i] = id;
            }
            op.emit(&q, &mut self.gates);
        }
        self.uses_library |=
            !scope.definitions.contains_key(call.name) && !matches!(call.name, "U" | "gphase");
        self.spans.push(stmt.span.clone());
        self.single = stmt.single;
        Ok(())
    }
}

impl Program<'_> {
    pub(super) fn lower<'a>(
        &mut self,
        block: &Block<'a>,
        mut scope: Scope<'a>,
        global: bool,
    ) -> Result<(), String> {
        let mut builder = Builder::default();
        let mut declared = HashSet::new();
        for stmt in block {
            let line_error = |msg: String| {
                format!(
                    "line {}: {msg}",
                    1 + self.source[..stmt.span.start]
                        .bytes()
                        .filter(|&b| b == b'\n')
                        .count()
                )
            };
            if !stmt.annotated
                && let Kind::Call(call) = &stmt.kind
                && let Some(op) = (if let Some(def) = scope.definitions.get(call.name) {
                    def.instantiate(call, &scope, self.inline)
                } else if call.name == "cu" && !scope.custom.contains(call.name) {
                    super::custom::cu(call, &scope)
                } else {
                    Operation::resolve(call, &scope).map(|op| op.map(Resolved::Native))
                })
                .map_err(&line_error)?
            {
                let mut args = Vec::new();
                for arg in &call.operands {
                    if let Some(a) = scope.resolve(arg, true).map_err(&line_error)? {
                        args.push(a)
                    } else {
                        break;
                    }
                }
                if args.len() == call.operands.len() {
                    builder
                        .add(op, args, stmt, &scope, self)
                        .map_err(&line_error)?;
                    continue;
                }
            }
            builder.finish(self, &scope);
            let binding = match &stmt.kind {
                Kind::Declare(d, _) => Some(d.name),
                Kind::Constant(name, ..) | Kind::Alias(name, _) => Some(*name),
                _ => None,
            };
            if let Some(name) = binding
                && !declared.insert(name)
            {
                return Err(line_error(format!("duplicate declaration '{name}'")));
            }
            match &stmt.kind {
                Kind::Include("stdgates.inc") if scope.standard => {
                    self.overrides.push((stmt.span.clone(), String::new()))
                }
                Kind::Include("stdgates.inc") => scope.standard = true,
                // An external file can supply calibrations for any gate.
                // Fail before running passes or writing any output.
                Kind::Include(name) => {
                    return Err(line_error(super::imports::unresolved(name)));
                }
                Kind::NativeCcz => {
                    if stmt.annotated
                        || !scope.standard
                        || ["h", "ccx", "z"]
                            .iter()
                            .any(|name| scope.custom.contains(name))
                    {
                        scope.custom.insert("ccz");
                    }
                }
                Kind::Definition(def) => {
                    if super::custom::is_internal(def.name) && !scope.custom.contains(def.name) {
                        self.override_definition(stmt, def.name, &mut scope);
                    } else if scope.custom.insert(def.name) && !stmt.annotated {
                        if let Some(template) = Template::compile(def, &scope) {
                            scope
                                .definitions
                                .insert(def.name, std::sync::Arc::new(template));
                        }
                    } else {
                        scope.definitions.remove(def.name);
                    }
                }
                Kind::Constant(name, ty, s) => scope.constant(name, ty, s),
                Kind::Declare(d, init) => {
                    // Resolve the initializer in the enclosing environment.
                    // The new binding can hide the measured register.
                    let measured = match init {
                        Some(q) => scope.resolve(q, true).map_err(&line_error)?,
                        None => None,
                    };
                    let n = scope.declare(d, stmt.span.start + 1).map_err(&line_error)?;
                    if let Some(qs) = measured {
                        if !scope.custom.contains("measure")
                            && scope.register_width(d.name).is_some_and(|w| w != qs.len())
                        {
                            return Err(line_error("measurement size mismatch".into()));
                        }
                        self.fixed.gates += qs.len();
                        self.fixed.depth += 1;
                        self.fixed_set.insert(crate::circuit::GateKind::Measure);
                    }
                    if global {
                        self.unresolved_widths |= n == 0 && matches!(d.ty, "qubit" | "qreg");
                        self.num_qubits = self.num_qubits.saturating_add(n)
                    }
                }
                Kind::Alias(name, s) => scope.alias(name, s, self.v31).map_err(&line_error)?,
                // Subroutine durations can be observed indirectly via other calls.
                Kind::Subroutine(args, body) if !stmt.annotated && !self.observes_duration => {
                    let mut inner = scope.subroutine();
                    let mut formals = HashSet::new();
                    for (i, d) in args.iter().enumerate() {
                        if !formals.insert(d.name) {
                            return Err(line_error(format!("duplicate parameter '{}'", d.name)));
                        }
                        inner
                            .declare(d, stmt.span.start + 1 + i)
                            .map_err(&line_error)?;
                    }
                    self.lower(body, inner, false)?;
                }
                Kind::Branches(arms) if !stmt.annotated => {
                    for b in arms {
                        self.lower(b, scope.clone(), false)?
                    }
                }
                Kind::For(name, b) if !stmt.annotated => {
                    let mut inner = scope.clone();
                    inner.loop_variable(name);
                    self.lower(b, inner, false)?;
                }
                Kind::Reset(q) | Kind::Measure(q, _) => {
                    // Keep every classical write and discarded result exactly in
                    // place. Count native operations without changing syntax.
                    if let Some(qs) = scope.resolve(q, true).map_err(&line_error)? {
                        if let Kind::Measure(_, Some(c)) = &stmt.kind
                            && !scope.custom.contains("measure")
                            && let Some(cs) = scope.resolve(c, false).map_err(&line_error)?
                            && cs.len() != qs.len()
                        {
                            return Err(line_error("measurement size mismatch".into()));
                        }
                        let measure = matches!(stmt.kind, Kind::Measure(..));
                        self.fixed.gates += qs.len();
                        self.fixed.depth += 1;
                        self.fixed_set.insert(if measure {
                            crate::circuit::GateKind::Measure
                        } else {
                            crate::circuit::GateKind::Reset
                        });
                    }
                }
                _ => {}
            }
        }
        builder.finish(self, &scope);
        Ok(())
    }
}
