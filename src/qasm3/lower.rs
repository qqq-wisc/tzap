//! Form straight-line regions. Only resolved operations with unambiguous
//! storage can extend a region. Every other statement terminates it.
use super::{
    Program, Region,
    custom::Template,
    operation::{self, Resolved},
    syntax::{Block, Kind, Statement},
    wires::{Index, Lanes, Scope, Wire},
};
use crate::{
    angle::Angle,
    circuit::{Circuit, Gate, GateSet},
    program::Readout,
};
use std::{
    collections::{HashMap, HashSet},
    ops::Range,
};

fn compatible(a: Index, b: Index) -> bool {
    matches!((a, b), (Index::Fixed(_), Index::Fixed(_))) || a == b
}

#[derive(Default)]
struct Builder<'a> {
    ids: HashMap<Wire<'a>, u32>,
    bits: HashMap<Wire<'a>, u32>,
    bit_indices: HashMap<usize, Index<'a>>,
    bit_count: u32,
    readouts: Vec<Readout>,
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
        let mut circuit = Circuit::with_cbits(b.names.len(), b.bit_count as usize);
        circuit.gates = b.gates;
        let mut shadowed = GateSet::EMPTY;
        for name in &scope.blocked {
            // A native CCZ is always printed as ctrl(2) @ z. A local
            // gate named ccz cannot capture that spelling.
            if *name != "ccz"
                && let Some(kind) = crate::circuit::GateKind::parse(name)
                && kind != crate::circuit::GateKind::Custom
            {
                shadowed.insert(kind)
            }
            if *name == "z" {
                shadowed.insert(crate::circuit::GateKind::Ccz)
            }
        }
        p.regions.push(Region {
            readouts: b.readouts,
            legacy: None,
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

    // Use identical alias and physical-wire checks for gates and readouts.
    fn prepare(
        &mut self,
        lanes: impl Iterator<Item = Wire<'a>>,
        scope: &Scope<'_>,
        p: &mut Program,
    ) -> bool {
        let mut local = HashMap::new();
        for Wire(id, index) in lanes {
            if local
                .insert(id, index)
                .is_some_and(|i| !compatible(i, index))
            {
                self.finish(p, scope);
                return false;
            }
        }
        // Formal parameters cannot overlap each other, but the caller
        // may pass a hardware qubit also named directly in the body.
        if scope.in_subroutine {
            let physical = local.contains_key(&0);
            if physical && local.len() > 1 {
                self.finish(p, scope);
                return false;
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
        true
    }

    fn measure(
        &mut self,
        qs: &Lanes<'a>,
        destination: impl Fn(usize) -> Option<Wire<'a>>,
        stmt: &Statement,
        scope: &Scope<'_>,
        p: &mut Program,
    ) -> bool {
        if stmt.annotated || scope.blocked.contains("measure") || qs.len() > p.budget {
            return false;
        }
        // c[i] and c[0] can denote the same bit. Never claim they are
        // independent slots of one block unless their indices are known.
        if (0..qs.len())
            .filter_map(&destination)
            .any(|Wire(id, index)| {
                self.bit_indices
                    .get(&id)
                    .is_some_and(|i| !compatible(*i, index))
            })
        {
            self.finish(p, scope);
        }
        if !self.prepare(qs.iter().map(|lane| lane.0), scope, p) {
            return false;
        }
        if qs.len() > 1 {
            p.budget -= qs.len();
        }
        let start = self.gates.len();
        for (i, lane) in qs.iter().enumerate() {
            let qubit = self.intern(lane);
            // A discarded outcome gets a private bit that no program operand
            // can read. Actual destinations share IDs, including aliases.
            let cbit = if let Some(wire) = destination(i) {
                self.bit_indices.insert(wire.0, wire.1);
                *self.bits.entry(wire).or_insert_with(|| {
                    let id = self.bit_count;
                    self.bit_count += 1;
                    id
                })
            } else {
                let id = self.bit_count;
                self.bit_count += 1;
                id
            };
            self.gates.push(Gate::measure { qubit, cbit });
        }
        self.readouts.push(Readout {
            statement: self.spans.len(),
            gates: start..self.gates.len(),
        });
        self.spans.push(stmt.span.clone());
        self.single = stmt.single;
        true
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
        if !self.prepare(args.iter().flatten().map(|lane| lane.0), scope, p) {
            return Ok(());
        }
        self.force |= matches!(op, Resolved::Expanded(_));
        let cost = match &op {
            Resolved::Custom(def) if p.strict => def.body.len().max(1),
            _ => op.cost(),
        };
        if width > 1 || cost > 1 || matches!(op, Resolved::Expanded(_)) {
            p.budget = p
                .budget
                .checked_sub(
                    width
                        .checked_mul(cost)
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
        // Check the whole global namespace, including declarations before
        // the include and the import inserted by strict conversion.
        let imports_standard = global
            && (scope.standard
                || block
                    .iter()
                    .any(|s| matches!(s.kind, Kind::Include("stdgates.inc"))));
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
                && let Some(op) = Resolved::resolve(call, &scope, self.inline, self.strict)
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
            if let Some(name) = stmt.kind.binding() {
                if global && name == "U" {
                    return Err(line_error(
                        "declaration 'U' conflicts with a standard gate".into(),
                    ));
                }
                if (imports_standard || matches!(stmt.kind, Kind::Definition(_)))
                    && operation::is_standard(name)
                {
                    return Err(line_error(format!(
                        "declaration '{name}' conflicts with a standard gate from stdgates.inc"
                    )));
                }
                if !declared.insert(name) {
                    return Err(line_error(format!("duplicate declaration '{name}'")));
                }
            }
            if let Kind::Measure { q, dest, plain } = &stmt.kind {
                if let Some(qs) = scope.resolve(q, true).map_err(&line_error)? {
                    let cs = if !scope.blocked.contains("measure")
                        && let Some(c) = dest
                    {
                        scope.resolve(c, false).map_err(&line_error)?
                    } else {
                        None
                    };
                    if cs.as_ref().is_some_and(|c| c.len() != qs.len()) {
                        return Err(line_error("measurement size mismatch".into()));
                    }
                    if *plain
                        && (dest.is_none() || cs.is_some())
                        && builder.measure(
                            &qs,
                            |i| cs.as_ref().map(|bits| bits[i].0),
                            stmt,
                            &scope,
                            self,
                        )
                    {
                        continue;
                    }
                    self.fixed.gates += qs.len();
                    self.fixed.depth += 1;
                    self.fixed_set.insert(crate::circuit::GateKind::Measure);
                }
                builder.finish(self, &scope);
                continue;
            }
            if let Kind::Declare(d, Some(q)) = &stmt.kind {
                // Resolve the initializer before introducing a possible shadow.
                let qs = scope.resolve(q, true).map_err(&line_error)?;
                let fresh = d.ty == "bit" && scope.fresh_bit(d.name);
                if !fresh {
                    builder.finish(self, &scope);
                }
                let id = stmt.span.start + 1;
                scope.declare(d, id).map_err(&line_error)?;
                if let Some(qs) = qs {
                    let width = scope.register_width(d.name);
                    if !scope.blocked.contains("measure") && width.is_some_and(|w| w != qs.len()) {
                        return Err(line_error("measurement size mismatch".into()));
                    }
                    if fresh
                        && width == Some(qs.len())
                        && builder.measure(
                            &qs,
                            |i| Some(Wire(id, Index::Fixed(i))),
                            stmt,
                            &scope,
                            self,
                        )
                    {
                        continue;
                    }
                    self.fixed.gates += qs.len();
                    self.fixed.depth += 1;
                    self.fixed_set.insert(crate::circuit::GateKind::Measure);
                }
                builder.finish(self, &scope);
                continue;
            }
            builder.finish(self, &scope);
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
                Kind::GlobalPhase(angle)
                    if self.strict
                        && !stmt.annotated
                        && super::value::eval(angle, &scope.constants).is_some() =>
                {
                    // An unconditional global phase has no observable effect.
                    self.overrides.push((
                        stmt.span.clone(),
                        if stmt.single {
                            "{}".into()
                        } else {
                            String::new()
                        },
                    ));
                }
                Kind::NativeCcz => {
                    if self.strict {
                        self.overrides.push((stmt.span.clone(), String::new()));
                    }
                    if stmt.annotated
                        || !scope.standard
                        || ["h", "ccx", "z"]
                            .iter()
                            .any(|name| scope.blocked.contains(name))
                    {
                        scope.blocked.insert("ccz");
                    }
                }
                Kind::Definition(def) => {
                    // ccz and cu1 are shortcuts, not library declarations.
                    // A user definition takes precedence even if its body
                    // cannot be expanded by the optimizer.
                    if self.strict {
                        self.overrides.push((stmt.span.clone(), String::new()));
                    }
                    if scope.blocked.insert(def.name) && !stmt.annotated {
                        if let Some(template) = Template::compile(def, &scope, self.strict) {
                            scope
                                .definitions
                                .insert(def.name, std::sync::Arc::new(template));
                        }
                    } else {
                        scope.definitions.remove(def.name);
                    }
                }
                Kind::Constant(name, ty, s) => scope.constant(name, ty, s),
                Kind::Declare(d, _) => {
                    let n = scope.declare(d, stmt.span.start + 1).map_err(&line_error)?;
                    if global {
                        self.unresolved_widths |= n == 0 && matches!(d.ty, "qubit" | "qreg");
                        self.num_qubits = self.num_qubits.checked_add(n).ok_or_else(|| {
                            line_error("total qubit count exceeds supported range".into())
                        })?;
                    }
                }
                Kind::Alias(name, s) => scope.alias(name, s, self.v31).map_err(&line_error)?,
                // Subroutine durations can be observed indirectly via other calls.
                Kind::Subroutine(_, args, body) if !stmt.annotated && !self.observes_duration => {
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
                Kind::Reset(q) => {
                    if let Some(qs) = scope.resolve(q, true).map_err(&line_error)? {
                        self.fixed.gates += qs.len();
                        self.fixed.depth += 1;
                        self.fixed_set.insert(crate::circuit::GateKind::Reset);
                    }
                }
                _ => {}
            }
        }
        builder.finish(self, &scope);
        Ok(())
    }
}
