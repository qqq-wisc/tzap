//! OpenQASM 2.0 control flow. A guard reads the entire classical register.
//! It stays constant across a run of unitaries, never across a measurement.
use super::{definitions, inline, scan};
use crate::{
    circuit::{Circuit, Gate, GateSet, qubit_operands},
    program::{Program, Readout, Region},
};
use std::{borrow::Cow, fmt::Write, ops::Range, path::PathBuf};

use crate::registers::{RegisterBuilder as Registers, RegisterKind};

/// Expand includes in a trusted program. An empty search path disables file access.
pub fn resolve_includes<'a>(source: &'a str, paths: &[PathBuf]) -> Result<Cow<'a, str>, String> {
    crate::qasm3::imports::resolve(source, paths, crate::program::Version::Two, &mut |_| {})
}

pub(crate) fn includes(source: &str) -> Result<Vec<(Range<usize>, String)>, String> {
    let mut scanner = scan::Scanner::new(source);
    let mut files = vec![];
    let mut inside = false;
    while let Some(stmt) = scanner.next()? {
        let (key, rest) = scan::identifier(stmt.text.trim());
        if key == "include" && !inside && stmt.end == b';' {
            let name = rest
                .trim()
                .strip_prefix('"')
                .and_then(|s| s.strip_suffix('"'))
                .filter(|s| !s.is_empty() && !s.contains('"'))
                .ok_or_else(|| format!("line {}: invalid include", stmt.line))?;
            if name != "qelib1.inc" {
                files.push((stmt.span, name.to_owned()));
            }
        }
        match stmt.end {
            b'{' => inside = true,
            b'}' => inside = false,
            _ => {}
        }
    }
    Ok(files)
}

pub(crate) fn is_legacy(source: &str) -> bool {
    if super::parse_program(source).is_ok() {
        return true;
    }
    // Before loading an external file we cannot bind calls to its gates.
    // Prefer 2.0 when a headerless file uses legacy declarations and the
    // only extra syntax is an import or an equality guard.
    source.contains("include")
        && includes(source).is_ok_and(|files| !files.is_empty())
        && crate::qasm3::legacy_imports(source)
}

pub(super) fn guarded<'a>(
    rest: &'a str,
    regs: &Registers,
    line: usize,
) -> Result<(String, &'a str), String> {
    let bad = || format!("line {line}: expected if(creg==integer) followed by a quantum operation");
    let (expr, body) = rest
        .strip_prefix('(')
        .and_then(|s| s.split_once(')'))
        .ok_or_else(bad)?;
    let (name, value) = expr.split_once("==").ok_or_else(bad)?;
    let (name, value) = (name.trim(), value.trim());
    if !regs
        .get(name)
        .is_some_and(|d| d.kind() == RegisterKind::Classical)
    {
        return Err(format!("line {line}: unknown classical register '{name}'"));
    }
    if value.is_empty()
        || (value.len() > 1 && value.starts_with('0'))
        || !value.bytes().all(|b| b.is_ascii_digit())
    {
        return Err(bad());
    }
    let body = body.trim();
    match scan::identifier(body).0 {
        "measure" | "reset" | "CX" | "U" => {}
        key if scan::valid_name(key) => {}
        _ => return Err(bad()),
    }
    Ok((format!("if({name}=={value}) "), body))
}

pub(super) fn barrier(rest: &str, regs: &Registers, line: usize) -> Result<(), String> {
    if rest.is_empty() {
        return Err(format!("line {line}: missing barrier operand"));
    }
    for operand in definitions::comma_list(rest) {
        inline::operand(operand, regs, line, false)?;
    }
    Ok(())
}

#[derive(Default)]
pub(super) struct Block {
    readouts: Vec<Readout>,
    spans: Vec<Range<usize>>,
    guard: Option<String>,
}

impl Block {
    pub fn begin(
        &mut self,
        guard: Option<String>,
        program: &mut Program,
        gates: &mut Vec<Gate>,
        regs: &Registers,
        library: bool,
    ) {
        if self.guard != guard {
            self.finish(program, gates, regs, library);
            self.guard = guard;
        }
    }
    pub fn record(&mut self, span: Range<usize>) {
        self.spans.push(span);
    }

    pub fn measure(&mut self, span: Range<usize>, gates: Range<usize>) {
        self.readouts.push(Readout {
            statement: self.spans.len(),
            gates,
        });
        self.record(span);
    }

    pub fn finish(
        &mut self,
        program: &mut Program,
        gates: &mut Vec<Gate>,
        regs: &Registers,
        library: bool,
    ) {
        if self.spans.is_empty() {
            return;
        }
        // Compact only touched wires. A large register may be used at just
        // one index, and earlier blocks may predate later declarations.
        let mut ids = rustc_hash::FxHashMap::default();
        let mut bits = rustc_hash::FxHashMap::default();
        let mut names = Vec::new();
        for gate in gates.iter_mut() {
            if let Gate::measure { cbit, .. } = gate {
                let next = bits.len() as u32;
                *cbit = *bits.entry(*cbit).or_insert(next);
            }
            *gate = gate.map_qubits(|id| {
                *ids.entry(id).or_insert_with(|| {
                    names.push(
                        regs.layout()
                            .quantum(id)
                            .expect("resolved qubit")
                            .to_string(),
                    );
                    (names.len() - 1) as u32
                })
            });
        }
        let mut circuit = Circuit::with_cbits(names.len(), bits.len());
        circuit.gates = std::mem::take(gates);
        program.regions.push(Region {
            readouts: std::mem::take(&mut self.readouts),
            legacy: Some(Emission {
                guard: self.guard.take(),
                library: library || program.strict,
            }),
            force: false,
            angle_widths: Default::default(),
            circuit,
            names,
            spans: std::mem::take(&mut self.spans),
            single: false,
            builtins_only: false,
            pi_shadowed: false,
            shadowed: GateSet::EMPTY,
        });
    }
}

pub(crate) struct Emission {
    guard: Option<String>,
    library: bool,
}

impl Emission {
    /// Expand before writing so the guarded statements and their reported
    /// gate set, counts and depth all describe the same circuit. A program
    /// cannot rely on the flat writer's extra CCZ definition.
    pub fn prepare(circuit: &mut Circuit) {
        if !circuit.gates().iter().any(|gate| {
            matches!(
                gate,
                Gate::ccz { .. }
                    | Gate::Custom(_)
                    | Gate::sx(_)
                    | Gate::swap(..)
                    | Gate::crx { .. }
                    | Gate::cry { .. }
                    | Gate::cswap { .. }
            )
        }) {
            return;
        }
        let mut gates = Vec::with_capacity(circuit.gates().len());
        for gate in circuit.gates() {
            super::for_each_emitted(gate, |g| {
                if let Gate::ccz {
                    control1,
                    control2,
                    target,
                } = *g
                {
                    gates.push(Gate::h(target));
                    gates.push(Gate::ccx {
                        control1,
                        control2,
                        target,
                    });
                    gates.push(Gate::h(target));
                } else {
                    gates.push(g.clone());
                }
            });
        }
        circuit.gates = gates;
    }

    pub fn emit(&self, g: &Gate, names: &[String], out: &mut String) -> Option<()> {
        if let Some(prefix) = &self.guard {
            out.push_str(prefix);
        }
        if self.library {
            out.push_str(super::emitted_name(g.kind()));
            if let Some(a) = g.angle() {
                write!(out, "({})", super::checked_parameter(a).ok()?).unwrap();
            }
        } else if matches!(g, Gate::cnot { .. }) {
            out.push_str("CX");
        } else if qubit_operands(g).0 == 1 {
            out.push_str(&crate::qasm3::builtin(g, |a| {
                super::checked_parameter(a).ok()
            })?);
        } else {
            // No library in scope. Do not introduce or capture a name.
            return None;
        }
        let (arity, ids) = qubit_operands(g);
        for (i, &id) in ids[..arity].iter().enumerate() {
            out.push(if i == 0 { ' ' } else { ',' });
            out.push_str(&names[id as usize]);
        }
        out.push(';');
        Some(())
    }
}
