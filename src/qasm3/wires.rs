//! Resolve storage identities separately from spellings. A block uses dense
//! local indices even for very sparse hardware labels or large registers.
use super::{
    syntax::{Decl, Operand, qasm},
    value::{self, Constants, integer},
};
use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

const MAX_LANES: usize = 1_000_000;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(super) enum Index<'a> {
    Fixed(usize),
    Loop(&'a str),
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(super) struct Wire<'a>(pub usize, pub Index<'a>);

#[derive(Clone)]
struct Register<'a> {
    id: usize,
    width: usize,
    scalar: bool,
    alias: Option<Arc<[Wire<'a>]>>,
}

#[derive(Clone, Copy, PartialEq)]
enum Storage {
    Classical,
    Constant,
    Quantum,
    Unknown,
}

#[derive(Clone, Default)]
pub(super) struct Scope<'a> {
    pub constants: Constants<'a>,
    /// Calibrated, locally hidden, or user-defined names that cannot use native lookup.
    pub blocked: HashSet<&'a str>,
    pub definitions: HashMap<&'a str, Arc<super::custom::Template<'a>>>,
    pub standard: bool,
    pub in_subroutine: bool,
    registers: HashMap<&'a str, Register<'a>>,
    loops: HashSet<&'a str>,
    // Even when a register's width or alias is opaque, its type is known.
    storage: HashMap<&'a str, Storage>,
}

pub(super) type Lanes<'a> = Vec<(Wire<'a>, String)>;

impl<'a> Scope<'a> {
    // A subroutine inherits global constants and operations. Mutable
    // storage, including qubit registers, must be passed explicitly.
    pub fn subroutine(&self) -> Self {
        Self {
            constants: self.constants.closed(),
            blocked: self.blocked.clone(),
            definitions: self.definitions.clone(),
            standard: self.standard,
            in_subroutine: true,
            // Not every constant can be evaluated (e.g. bit strings).
            // Its name remains available to classical aliases.
            storage: self
                .storage
                .iter()
                .filter_map(|(&name, &kind)| (kind == Storage::Constant).then_some((name, kind)))
                .collect(),
            ..Self::default()
        }
    }

    pub fn gate_environment(&self) -> Self {
        Self {
            constants: self.constants.closed(),
            standard: self.standard,
            ..Self::default()
        }
    }

    fn shadow(&mut self, name: &'a str, kind: Storage) {
        self.definitions.remove(name);
        self.registers.remove(name);
        self.loops.remove(name);
        self.constants.remove(name);
        self.storage.insert(name, kind);
        // A pass might synthesize a gate whose spelling is hidden in
        // this scope, even though the input never called that gate.
        if super::operation::signature(name).is_some() {
            self.blocked.insert(name);
        }
    }
    pub fn loop_variable(&mut self, name: &'a str) {
        self.shadow(name, Storage::Classical);
        self.loops.insert(name);
    }
    pub fn constant(&mut self, name: &'a str, ty: &str, s: &str) {
        let value = value::bind(ty, s, &self.constants);
        self.shadow(name, Storage::Constant);
        if let Some(x) = value {
            self.constants.insert(name, x);
        }
    }

    pub fn declare(&mut self, d: &Decl<'a>, id: usize) -> Result<usize, String> {
        let quantum = matches!(d.ty, "qubit" | "qreg");
        let width = match d.size {
            Some(s) => integer(s, &self.constants),
            None => Some(1),
        };
        self.shadow(
            d.name,
            if quantum {
                Storage::Quantum
            } else {
                Storage::Classical
            },
        );
        if let Some(symbol) = value::symbol(d.ty, d.name, &self.constants) {
            self.constants.insert(d.name, symbol);
        }
        if !quantum && !matches!(d.ty, "bit" | "creg") {
            return Ok(0);
        }
        let Some(width) = width else { return Ok(0) };
        if width <= 0 {
            return Err(format!("invalid size for {}", d.name));
        }
        let width = usize::try_from(width).map_err(|_| format!("size too large for {}", d.name))?;
        self.registers.insert(
            d.name,
            Register {
                id,
                width,
                scalar: d.size.is_none(),
                alias: None,
            },
        );
        Ok(if quantum { width } else { 0 })
    }

    // Moving a gate past a declaration must not change name resolution.
    pub fn fresh_bit(&self, name: &str) -> bool {
        !self.storage.contains_key(name)
            && !self.blocked.contains(name)
            && !matches!(name, "pi" | "π" | "tau" | "τ")
            && super::operation::signature(name).is_none()
    }

    pub fn register_width(&self, name: &str) -> Option<usize> {
        self.registers.get(name).map(|r| r.width)
    }

    pub fn alias(&mut self, name: &'a str, s: &'a str, v31: bool) -> Result<(), String> {
        let mut wires = Vec::new();
        let mut scalar = false;
        let mut kind = Storage::Unknown;
        if let Ok(ops) = qasm::alias(s, v31) {
            scalar = matches!(ops.as_slice(), [op] if self.is_scalar(op));
            // Concatenation keeps the storage type. Classical aliases can
            // be the target of a measurement or the iterable in a for-loop.
            if let Some(k) = ops.iter().find_map(|op| self.storage.get(op.name)) {
                kind = if *k == Storage::Constant {
                    Storage::Classical
                } else {
                    *k
                };
            }
            for op in ops {
                if op.name.starts_with('$') {
                    return Err("physical qubits cannot be aliased".into());
                }
                let Some(lanes) = self.resolve(&op, kind == Storage::Quantum)? else {
                    wires.clear();
                    break;
                };
                wires.extend(lanes.into_iter().map(|(w, _)| w));
                if wires.len() > MAX_LANES {
                    return Err("alias expansion limit exceeded".into());
                }
            }
        }
        self.shadow(name, kind);
        // A dynamic alias snapshots its index at declaration time.
        if !wires.is_empty() && wires.iter().all(|w| matches!(w.1, Index::Fixed(_))) {
            let mut distinct = HashSet::new();
            if wires.iter().any(|w| !distinct.insert(*w)) {
                return Err(format!("overlapping operands in alias '{name}'"));
            }
            self.registers.insert(
                name,
                Register {
                    id: 0,
                    width: wires.len(),
                    scalar,
                    alias: Some(wires.into()),
                },
            );
        }
        Ok(())
    }

    pub fn check_operands(&self, call: &super::syntax::Call<'a>) -> Result<(), String> {
        let mut args = Vec::with_capacity(call.operands.len());
        let mut width = None;
        for arg in &call.operands {
            // Dynamic indices can be unresolved. Still check all other lanes.
            if let Some(lanes) = self.resolve(arg, true)? {
                if !self.is_scalar(arg)
                    && width.replace(lanes.len()).is_some_and(|n| n != lanes.len())
                {
                    return Err("incompatible broadcast widths".into());
                }
                args.push(lanes);
            }
        }
        for lane in 0..width.unwrap_or(1) {
            let wire = |i: usize| args[i][if args[i].len() == 1 { 0 } else { lane }].0;
            for i in 1..args.len() {
                if (0..i).any(|j| wire(i) == wire(j)) {
                    return Err("gate operands must be distinct".into());
                }
            }
        }
        Ok(())
    }

    pub fn is_scalar(&self, op: &Operand<'_>) -> bool {
        match op.indices.first() {
            Some(index) => !index.contains([':', '{']),
            None => {
                op.name.starts_with('$') || self.registers.get(op.name).is_some_and(|r| r.scalar)
            }
        }
    }

    pub fn resolve(&self, op: &Operand<'a>, quantum: bool) -> Result<Option<Lanes<'a>>, String> {
        let name = op.name;
        if let Some(n) = name.strip_prefix('$') {
            let Ok(n) = n.parse() else { return Ok(None) };
            return Ok(Some(vec![(Wire(0, Index::Fixed(n)), name.to_string())]));
        }
        let Some(&kind) = self.storage.get(name) else {
            return Err(format!("unknown operand '{name}'"));
        };
        if kind == Storage::Unknown {
            return Ok(None);
        }
        if (kind == Storage::Quantum) != quantum {
            return Err(format!("wrong operand type for '{name}'"));
        }
        let Some(r) = self.registers.get(name) else {
            return Ok(None);
        };
        if op.indices.len() > 1 {
            return Ok(None);
        }
        let indices = if let Some(&s) = op.indices.first() {
            if r.alias.is_none() && self.loops.contains(s) {
                return Ok(Some(vec![(
                    Wire(r.id, Index::Loop(s)),
                    format!("{name}[{s}]"),
                )]));
            }
            let Some(values) = self.indices(s, r.width)? else {
                return Ok(None);
            };
            values
        } else {
            if r.width > MAX_LANES {
                return Err("register broadcast limit exceeded".into());
            }
            (0..r.width as i64).collect()
        };
        if indices.is_empty() {
            return Err(format!("empty index set for '{name}'"));
        }
        let mut out = Vec::with_capacity(indices.len());
        for i in indices {
            if i < 0 || i >= r.width as i64 {
                return Err(format!("index {i} out of bounds for '{name}'"));
            }
            let w = match &r.alias {
                Some(a) => a[i as usize],
                None => Wire(r.id, Index::Fixed(i as usize)),
            };
            let label = if r.scalar {
                name.to_owned()
            } else {
                format!("{name}[{i}]")
            };
            out.push((w, label));
        }
        Ok(Some(out))
    }

    fn indices(&self, s: &str, width: usize) -> Result<Option<Vec<i64>>, String> {
        let s = s.strip_suffix(',').unwrap_or(s).trim_end();
        let number = |s: &str| integer(s.trim(), &self.constants);
        // Negative indices count from the end of the *view*. Translate
        // endpoints before walking a range, but never translate its stride.
        let index = |s: &str| {
            let n = number(s)?;
            Some(if n < 0 { width as i64 + n } else { n })
        };
        if let Some(set) = s.strip_prefix('{').and_then(|s| s.strip_suffix('}')) {
            return Ok(set
                .trim_end()
                .trim_end_matches(',')
                .split(',')
                .map(index)
                .collect());
        }
        if !s.contains(':') {
            return Ok(index(s).map(|i| vec![i]));
        }
        let parts: Vec<_> = s.split(':').map(str::trim).collect();
        let (a, step, b) = match parts.as_slice() {
            [a, b] => (*a, Some(1), *b),
            [a, "", b] => (*a, Some(1), *b),
            [a, step, b] => (*a, number(step), *b),
            _ => return Ok(None),
        };
        let Some(step) = step else { return Ok(None) };
        if step == 0 {
            return Err("zero slice step".into());
        }
        let last = width as i64 - 1;
        let start = if a.is_empty() {
            Some(if step > 0 { 0 } else { last })
        } else {
            index(a)
        };
        let end = if b.is_empty() {
            Some(if step > 0 { last } else { 0 })
        } else {
            index(b)
        };
        let (Some(mut i), Some(end)) = (start, end) else {
            return Ok(None);
        };
        let mut result = Vec::new();
        while if step > 0 { i <= end } else { i >= end } {
            if result.len() >= MAX_LANES {
                return Err("slice expansion limit exceeded".into());
            }
            result.push(i);
            let Some(next) = i.checked_add(step) else {
                break;
            };
            i = next;
        }
        Ok(Some(result))
    }
}
