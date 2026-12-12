//! Source-preserving OpenQASM 3.1 and 3.0 frontend.
//!
//! Each circuit is a contiguous run of resolved gates inside one basic
//! block. The source between runs is immutable. There is deliberately no
//! conversion of a dynamic program into one flat circuit.
mod lower;
mod syntax;
mod value;
mod wires;

use crate::{
    angle_stats::NumericalReport,
    circuit::{Circuit, Gate, GateKind, GateSet, qubit_operands},
    optimize::{self, Metrics, Observer, Options, Report, Silent},
    pass,
};
use std::{fmt::Write, ops::Range};
use syntax::{Kind, qasm};

struct Region {
    circuit: Circuit,
    names: Vec<String>,
    spans: Vec<Range<usize>>,
    single: bool,
    builtins_only: bool,
    pi_shadowed: bool,
    shadowed: GateSet,
}

/// A parsed program borrowing its source. Use [Program::optimize] to run
/// the same pipeline independently on each eligible straight-line region.
pub struct Program<'a> {
    source: &'a str,
    regions: Vec<Region>,
    num_qubits: usize,
    unresolved_widths: bool,
    fixed: Metrics,
    fixed_set: GateSet,
    v31: bool,
    observes_duration: bool,
    budget: usize,
}

/// Output text and static metrics. Each executable region is counted once,
/// regardless of its runtime execution count.
pub struct Output {
    pub qasm: String,
    pub report: Report,
    pub gate_set: GateSet,
}

/// For ambiguous headerless files keep the historical OpenQASM 2 default.
pub fn is_qasm3(source: &str) -> bool {
    if let Ok(version) = qasm::version(source, true) {
        return version.split('.').next() == Some("3");
    }
    // Legacy identifiers can also be 3.x keywords (e.g. qreg bit[1]).
    // Probe the flat parser only when there is no header and a marker.
    // The legacy parser ignores the contents of barriers, including $0.
    (source.contains('$') && qasm::hardware_operand(source, true).is_ok())
        || (qasm::distinctive(source, true).is_ok() && crate::qasm::parse(source).is_err())
}

/// Parse a program. An absent version selects 3.1. A bare major version means 3.0.
pub fn parse(source: &str) -> Result<Program<'_>, String> {
    let v31 = match qasm::version(source, true) {
        Ok("3" | "3.0") => false,
        Ok("3.1") | Err(_) => true,
        Ok(version) => return Err(format!("unsupported OPENQASM version '{version}'")),
    };
    let block = qasm::program(source, v31).map_err(|e| {
        format!(
            "line {}, column {}: expected {}",
            e.location.line, e.location.column, e.expected
        )
    })?;
    let mut p = Program {
        source,
        regions: vec![],
        num_qubits: if source.contains('$') {
            qasm::hardware_count(source, v31).map_err(|e| e.to_string())?
        } else {
            0
        },
        unresolved_widths: false,
        fixed: Metrics::default(),
        fixed_set: GateSet::EMPTY,
        v31,
        observes_duration: (source.contains("durationof") || source.contains("box"))
            && qasm::observes_duration(source, v31).is_ok(),
        budget: crate::qasm::ParseLimits::default().expanded_gates,
    };
    // A defcal can change the meaning of an otherwise standard invocation.
    let mut scope = wires::Scope::default();
    for s in &block {
        if let Kind::Calibration(name) = s.kind {
            scope.custom.insert(name);
        }
    }
    p.lower(&block, scope, true)?;
    Ok(p)
}

impl Program<'_> {
    pub fn source(&self) -> &str {
        self.source
    }

    /// True when a global quantum register has a width we cannot evaluate.
    pub fn has_unresolved_widths(&self) -> bool {
        self.unresolved_widths
    }

    /// Sum of resolved global register widths and distinct referenced hardware
    /// operands. This is a lower bound when [Self::has_unresolved_widths] is true.
    pub fn num_qubits(&self) -> usize {
        self.num_qubits
    }
    pub fn regions(&self) -> impl ExactSizeIterator<Item = &Circuit> {
        self.regions.iter().map(|r| &r.circuit)
    }
    pub fn gate_set(&self) -> GateSet {
        self.regions()
            .fold(self.fixed_set, |set, c| set.union(c.gate_set()))
    }
    pub fn gate_count(&self) -> usize {
        self.fixed.gates + self.regions().map(|c| c.gates().len()).sum::<usize>()
    }
    pub fn optimize(&self, options: &Options) -> Result<Output, optimize::Error> {
        self.optimize_with(options, &Silent)
    }
    pub fn optimize_with(
        &self,
        options: &Options,
        observer: &dyn Observer,
    ) -> Result<Output, optimize::Error> {
        let mut input = self.fixed;
        let mut output = self.fixed;
        let mut numerical = NumericalReport {
            certified_error_bound: Some(0.0),
            ..Default::default()
        };
        let mut gate_set = self.fixed_set;
        let mut text = String::with_capacity(self.source.len());
        let mut cursor = 0;
        for r in &self.regions {
            let (result, report) = optimize::optimize_with(&r.circuit, options, observer)?;
            accumulate(&mut input, &r.circuit);
            // Commit a rewrite only if every new statement can be expressed
            // with the names and numeric literals available in this scope.
            let checkpoint = text.len();
            let result = if r.circuit.gates() == result.gates()
                || r.replace(self.source, &mut cursor, &result, &mut text)
                    .is_some()
            {
                merge(&mut numerical, report.numerical);
                &result
            } else {
                text.truncate(checkpoint);
                &r.circuit
            };
            accumulate(&mut output, result);
            gate_set = gate_set.union(result.gate_set());
        }
        text.push_str(&self.source[cursor..]);
        // A rewrite can remove the last 3.x marker from a headerless
        // program. Preserve the dialect on re-entry (notably 1/2 and ^).
        if cursor != 0
            && qasm::version(self.source, self.v31).is_err()
            && !is_qasm3(&text)
            && is_qasm3(self.source)
        {
            let bom = text.len() - text.trim_start_matches('\u{feff}').len();
            text.insert_str(bom, "OPENQASM 3.1;\n");
        }
        Ok(Output {
            qasm: text,
            report: Report {
                input,
                baseline: input,
                output,
                numerical,
            },
            gate_set,
        })
    }
}

// Metrics::of counts expanded qelib1.inc statements. OpenQASM 3 represents
// the native gates directly, including swap, sx and controlled rotations.
fn accumulate(m: &mut Metrics, c: &Circuit) {
    m.gates += c.gates().len();
    m.depth += pass::depth(c);
    m.two_qubit += pass::count_2q(c);
    for gate in c.gates() {
        let (t, rz) = pass::rotation_counts(gate);
        m.t += t;
        m.rz += rz;
    }
}

fn merge(a: &mut NumericalReport, b: NumericalReport) {
    a.preserved_expressions += b.preserved_expressions;
    a.numerical_fallbacks += b.numerical_fallbacks;
    a.skipped_rounded_folds += b.skipped_rounded_folds;
    a.skipped_nonfinite_folds += b.skipped_nonfinite_folds;
    a.skipped_coefficient_limit_folds += b.skipped_coefficient_limit_folds;
    a.uncertified_syntheses += b.uncertified_syntheses;
    a.certified_syntheses += b.certified_syntheses;
    a.failed_certifications += b.failed_certifications;
    a.randomized_matching |= b.randomized_matching;
    // Loops and subroutines may run arbitrarily often.
    if b.certified_syntheses != 0 {
        a.certified_error_bound = None
    }
}

impl Region {
    fn replace(
        &self,
        source: &str,
        cursor: &mut usize,
        c: &Circuit,
        out: &mut String,
    ) -> Option<()> {
        if !c.gate_set().intersection(self.shadowed).is_empty() {
            return None;
        }
        let start = self.spans[0].start;
        out.push_str(&source[*cursor..start]);
        let wrap = self.single && c.gates().len() != 1;
        if wrap {
            out.push_str("{ ")
        }
        let mut prev = start;
        // Preserve comments, including comments inside a parameter or operand.
        for span in &self.spans {
            let gap = &source[prev..span.start];
            if !gap.trim().is_empty() {
                out.push_str(gap)
            }
            let mut tail = &source[span.clone()];
            while let Some(i) = tail.find('/') {
                tail = &tail[i..];
                if tail.starts_with("//") {
                    let end = tail.find(['\n', '\r']).unwrap_or(tail.len());
                    writeln!(out, "{}", &tail[..end]).unwrap();
                    tail = &tail[end..];
                } else if tail.starts_with("/*") {
                    let end = tail.find("*/").unwrap() + 2;
                    out.push_str(&tail[..end]);
                    out.push(' ');
                    tail = &tail[end..];
                } else {
                    tail = &tail[1..]
                }
            }
            prev = span.end;
        }
        // Look back only through indentation. Repeatedly finding the
        // beginning of a long, single-line program would be quadratic.
        let prefix = &source[..start];
        let line = prefix.trim_end_matches([' ', '\t']);
        let indent = if line.is_empty() || line.ends_with(['\n', '\r']) {
            &prefix[line.len()..]
        } else {
            ""
        };
        for (i, gate) in c.gates().iter().enumerate() {
            if i != 0 {
                out.push('\n');
                out.push_str(indent)
            }
            self.emit(gate, out)?;
        }
        if wrap {
            out.push_str(" }")
        }
        *cursor = prev;
        Some(())
    }

    fn emit(&self, gate: &Gate, out: &mut String) -> Option<()> {
        let start = out.len();
        if self.builtins_only {
            out.push_str(&builtin(gate)?);
        } else {
            // stdgates.inc has no ccz declaration.
            out.push_str(if gate.kind() == GateKind::Ccz {
                "ctrl(2) @ z"
            } else {
                gate.kind().name()
            });
            if let Some(a) = gate.angle() {
                write!(out, "({})", parameter(a)?).unwrap()
            }
        }
        // A pass may introduce pi even if the input never used that name.
        if self.pi_shadowed && out[start..].contains("pi") {
            return None;
        }
        let (arity, ids) = qubit_operands(gate);
        for (i, &id) in ids[..arity].iter().enumerate() {
            out.push(if i == 0 { ' ' } else { ',' });
            out.push_str(&self.names[id as usize]);
        }
        out.push(';');
        Some(())
    }
}

// Render rational coefficients as floating-point expressions, so division
// cannot truncate. Only affine combinations of pi reach the frontend.
fn parameter(angle: &crate::angle::Angle) -> Option<String> {
    fn coefficient(r: crate::symbolic_angle::Rational) -> Option<String> {
        if let Some((n, d)) = r.as_small() {
            return Some(if d == 1 {
                format!("{n}.0")
            } else {
                format!("({n}.0/{d}.0)")
            });
        }
        // A small decimal like 1e-320 would produce an infinite denominator
        // in binary64. Keep the original expression in such cases.
        let r = r.to_big_rational();
        if r.numer().bits() > 1023 || r.denom().bits() > 1023 {
            return None;
        }
        Some(format!("({}.0/{}.0)", r.numer(), r.denom()))
    }
    let (p, q) = angle.affine_coefficients()?;
    let expr = if p.is_zero() {
        coefficient(q)?
    } else if q.is_zero() {
        format!("({}*pi)", coefficient(p)?)
    } else {
        format!("({}*pi+{})", coefficient(p)?, coefficient(q)?)
    };
    // Even an exact sum of two representable angles can need rounding.
    // Recheck the emitted literals and operations before committing it.
    (value::eval(&expr, &Default::default())?
        .gate_angle()?
        .eq(angle))
    .then_some(expr)
}

// A valid program using only U and gphase need not import stdgates.inc.
// Never introduce an undeclared library name or add a conflicting include.
// These single-qubit identities hold up to the region's overall phase.
fn builtin(gate: &Gate) -> Option<String> {
    Some(match gate {
        Gate::h(_) => "U(pi/2,0,pi)".into(),
        Gate::x(_) => "U(pi,0,pi)".into(),
        Gate::y(_) => "U(pi,pi/2,pi/2)".into(),
        Gate::z(_) => "U(0,0,pi)".into(),
        Gate::s(_) => "U(0,0,pi/2)".into(),
        Gate::sdg(_) => "U(0,0,-pi/2)".into(),
        Gate::t(_) => "U(0,0,pi/4)".into(),
        Gate::tdg(_) => "U(0,0,-pi/4)".into(),
        Gate::sx(_) => "U(pi/2,-pi/2,pi/2)".into(),
        Gate::rz(a, _) | Gate::p(a, _) => format!("U(0,0,{})", parameter(a)?),
        Gate::ry(a, _) => format!("U({},0,0)", parameter(a)?),
        Gate::rx(a, _) => format!("U({},-pi/2,pi/2)", parameter(a)?),
        Gate::cp { lambda, .. } => format!("ctrl(2) @ gphase({})", parameter(lambda)?),
        Gate::cz { .. } => "ctrl(2) @ gphase(pi)".into(),
        _ => return None,
    })
}

#[cfg(test)]
mod tests;
