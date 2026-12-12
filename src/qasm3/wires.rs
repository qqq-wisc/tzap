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
    quantum: bool,
    alias: Option<Arc<[Wire<'a>]>>,
}

#[derive(Clone, Default)]
pub(super) struct Scope<'a> {
    pub constants: Constants<'a>,
    pub custom: HashSet<&'a str>,
    pub external: bool,
    pub standard: bool,
    registers: HashMap<&'a str, Register<'a>>,
    loops: HashSet<&'a str>,
    unknown: HashSet<&'a str>,
}

pub(super) type Lanes<'a> = Vec<(Wire<'a>, String)>;

impl<'a> Scope<'a> {
    fn shadow(&mut self, name: &'a str) {
        self.registers.remove(name);
        self.loops.remove(name);
        self.constants.remove(name);
        self.unknown.insert(name);
    }
    pub fn loop_variable(&mut self, name: &'a str) {
        self.shadow(name);
        self.loops.insert(name);
    }
    pub fn constant(&mut self, name: &'a str, ty: &str, s: &str) {
        let value = value::bind(ty, s, &self.constants);
        self.shadow(name);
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
        self.shadow(d.name);
        if !quantum && !matches!(d.ty, "bit" | "creg") {
            return Ok(0);
        }
        let Some(width) = width else { return Ok(0) };
        if width <= 0 {
            return Err(format!("invalid size for {}", d.name));
        }
        let width = width as usize;
        self.registers.insert(
            d.name,
            Register {
                id,
                width,
                scalar: d.size.is_none(),
                quantum,
                alias: None,
            },
        );
        Ok(if quantum { width } else { 0 })
    }

    pub fn alias(&mut self, name: &'a str, s: &'a str, v31: bool) -> Result<(), String> {
        let mut wires = Vec::new();
        if let Ok(ops) = qasm::alias(s, v31) {
            for op in ops {
                if !self.registers.get(op.name).is_some_and(|r| r.quantum) {
                    wires.clear();
                    break;
                }
                let Some(lanes) = self.resolve(&op, true)? else {
                    wires.clear();
                    break;
                };
                wires.extend(lanes.into_iter().map(|(w, _)| w));
                if wires.len() > MAX_LANES {
                    return Err("alias expansion limit exceeded".into());
                }
            }
        }
        self.shadow(name);
        // A dynamic alias snapshots its index at declaration time.
        if !wires.is_empty() && wires.iter().all(|w| matches!(w.1, Index::Fixed(_))) {
            self.registers.insert(
                name,
                Register {
                    id: 0,
                    width: wires.len(),
                    scalar: wires.len() == 1,
                    quantum: true,
                    alias: Some(wires.into()),
                },
            );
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
        let Some(r) = self.registers.get(name) else {
            if self.external || self.unknown.contains(name) {
                return Ok(None);
            }
            return Err(format!("unknown operand '{name}'"));
        };
        if r.quantum != quantum {
            return Err(format!("wrong operand type for '{name}'"));
        }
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
        let mut out = Vec::with_capacity(indices.len());
        for i in indices {
            if i < 0 || i as usize >= r.width {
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
        let number = |s: &str| integer(s.trim(), &self.constants);
        if let Some(set) = s.strip_prefix('{').and_then(|s| s.strip_suffix('}')) {
            return Ok(set
                .trim_end()
                .trim_end_matches(',')
                .split(',')
                .map(number)
                .collect());
        }
        if !s.contains(':') {
            return Ok(number(s).map(|i| vec![i]));
        }
        let parts: Vec<_> = s.split(':').map(str::trim).collect();
        let (a, step, b) = match parts.as_slice() {
            [a, b] => (*a, Some(1), *b),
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
            number(a)
        };
        let end = if b.is_empty() {
            Some(if step > 0 { last } else { 0 })
        } else {
            number(b)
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
