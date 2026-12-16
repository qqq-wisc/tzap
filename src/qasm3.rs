//! Source-preserving OpenQASM 3.1 and 3.0 frontend.
//!
//! Each circuit is a contiguous run of resolved gates inside one basic
//! block. Includes and internal gate conflicts are resolved separately. No
//! dynamic program is converted into one flat circuit.
mod custom;
pub(crate) mod imports;
pub use imports::resolve_includes;
mod lower;
mod operation;
mod syntax;
mod value;
mod wires;

pub use crate::program::{Output, Program};
use crate::{
    circuit::{Gate, GateKind, qubit_operands},
    program::Region,
};
use std::fmt::Write;
use syntax::{Kind, qasm};

/// CLI diagnostic for the OpenQASM 3 frontend.
pub const EXPERIMENTAL_NOTE: &str = "Note: OpenQASM 3 support is experimental";

/// For ambiguous headerless files keep the historical OpenQASM 2 default.
pub fn is_qasm3(source: &str) -> bool {
    if let Ok(version) = qasm::version(source, true) {
        return version.split('.').next() == Some("3");
    }
    // Legacy identifiers can also be 3.x keywords (e.g. qreg bit[1]).
    // Check the full 2.0 syntax, including classical equality guards.
    (source.contains('$') && qasm::hardware_operand(source, true).is_ok())
        || (qasm::distinctive(source, true).is_ok() && !crate::qasm::is_legacy(source))
}

pub(crate) fn legacy_imports(source: &str) -> bool {
    qasm::legacy_imports(source, true).is_ok()
        // A legal 2.0 identifier (for example "bit") may be reserved in
        // 3.x. Never reject a legacy import just because it uses that name.
        || (qasm::legacy_register(source,true).is_ok() && qasm::program(source,true).is_err())
}

pub(crate) fn retain_dialect(source: &str, text: &mut String, v31: bool) {
    if qasm::version(source, v31).is_err() && !is_qasm3(text) && is_qasm3(source) {
        let bom = text.len() - text.trim_start_matches('\u{feff}').len();
        text.insert_str(bom, "OPENQASM 3.1;\n");
    }
}

/// Parse a program. An absent version selects 3.1. A bare major version means 3.0.
pub fn parse(source: &str) -> Result<Program<'_>, String> {
    parse_with_options(source, false)
}

/// Parse a resolved program. Request expansion of supported gate calls
/// before forming the circuits used by all optimization passes.
pub fn parse_with_options(source: &str, inline_custom_gates: bool) -> Result<Program<'_>, String> {
    parse_mode(source, inline_custom_gates, false)
}

pub(crate) fn parse_mode(
    source: &str,
    inline_custom_gates: bool,
    strict: bool,
) -> Result<Program<'_>, String> {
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
    let mut p = Program::new(source, crate::program::Version::Three);
    p.v31 = v31;
    if source.contains('$') {
        p.num_qubits = qasm::hardware_count(source, v31).map_err(|e| e.to_string())?;
    }
    p.observes_duration = (source.contains("durationof") || source.contains("box"))
        && qasm::observes_duration(source, v31).is_ok();
    p.inline = inline_custom_gates;
    p.strict = strict;
    if strict && p.observes_duration && qasm::has_durationof(source, v31).is_ok() {
        return Err("cannot verify gates inside durationof expressions".into());
    }
    // A defcal can change the meaning of an otherwise standard invocation.
    let mut scope = wires::Scope::default();
    for s in &block {
        if let Kind::Calibration(name) = s.kind {
            // Strict conversion removes custom gate declarations. A defcal
            // could then lose its target or change an emitted basis gate.
            if strict {
                return Err(format!(
                    "line {}: cannot verify defcal calibration for '{name}' in Clifford+T conversion",
                    1 + source[..s.span.start].matches('\n').count()
                ));
            }
            scope.blocked.insert(name);
        }
    }
    // A builtin U may become a named gate. If a library directive comes
    // later, lower() will suppress the duplicate at its original position.
    if strict
        && let Some(first) = block.first()
        && block
            .iter()
            .take_while(|s| !matches!(s.kind, Kind::Include("stdgates.inc")))
            .any(contains_call)
    {
        let pos = first.span.start;
        p.overrides
            .push((pos..pos, "include \"stdgates.inc\";\n".into()));
        scope.standard = true;
    }
    p.lower(&block, scope, true)?;
    Ok(p)
}

fn contains_call(stmt: &syntax::Statement<'_>) -> bool {
    match &stmt.kind {
        Kind::Call(_) => true,
        Kind::Branches(arms) => arms.iter().flatten().any(contains_call),
        Kind::For(_, body) | Kind::Subroutine(_, _, body) | Kind::Boxed(body) => {
            body.iter().any(contains_call)
        }
        _ => false,
    }
}

/// Check actual emitted instructions, including unoptimized source spans.
/// A region's gate set alone says nothing about timed or unresolved calls.
pub(crate) fn check_basis(
    source: &str,
    basis: crate::circuit::GateSet,
    v31: bool,
) -> Result<(), String> {
    fn check<'a>(
        source: &str,
        block: &syntax::Block<'a>,
        basis: crate::circuit::GateSet,
        v31: bool,
        mut scope: wires::Scope<'a>,
    ) -> Result<(), String> {
        for stmt in block {
            let error = |reason: String| {
                format!(
                    "line {}: {reason}",
                    1 + source[..stmt.span.start].matches('\n').count()
                )
            };
            match &stmt.kind {
                Kind::Call(call) => {
                    let allowed = call.params.is_empty()
                        && match call.modifiers.as_slice() {
                            [] => {
                                GateKind::parse(call.name)
                                    .is_some_and(|g| basis.contains(g) && g != GateKind::Ccz)
                                    && operation::signature(call.name)
                                        == Some((0, call.operands.len()))
                            }
                            [("ctrl", Some("2"))] if call.name == "z" => {
                                basis.contains(GateKind::Ccz) && call.operands.len() == 3
                            }
                            _ => false,
                        };
                    if !allowed {
                        return Err(error(format!(
                            "cannot lower '{}' to the requested basis",
                            call.name
                        )));
                    }
                    // Protected statements bypass lowering. Check their
                    // operands in the actual output scope as well.
                    scope.check_operands(call).map_err(error)?;
                }
                Kind::Constant(name, ty, value) => scope.constant(name, ty, value),
                Kind::Declare(d, _) => {
                    scope.declare(d, stmt.span.start + 1).map_err(error)?;
                }
                Kind::Alias(name, value) => scope.alias(name, value, v31).map_err(error)?,
                Kind::Branches(arms) => {
                    for arm in arms {
                        check(source, arm, basis, v31, scope.clone())?;
                    }
                }
                Kind::For(name, body) => {
                    let mut inner = scope.clone();
                    inner.loop_variable(name);
                    check(source, body, basis, v31, inner)?;
                }
                Kind::Subroutine(_, args, body) => {
                    let mut inner = scope.subroutine();
                    for (i, d) in args.iter().enumerate() {
                        inner.declare(d, stmt.span.start + 1 + i).map_err(error)?;
                    }
                    check(source, body, basis, v31, inner)?;
                }
                Kind::Boxed(body) => check(source, body, basis, v31, scope.clone())?,
                Kind::OpaqueQuantum | Kind::TimedCall(_) | Kind::GlobalPhase(_) => {
                    return Err(error(
                        "unsupported timed, phase or calibration operation".into(),
                    ));
                }
                Kind::Definition(_) | Kind::NativeCcz => {
                    return Err(error("unresolved gate definition".into()));
                }
                _ => {}
            }
        }
        Ok(())
    }
    let block = qasm::program(source, v31).map_err(|err| format!("invalid output: {err}"))?;
    check(source, &block, basis, v31, wires::Scope::default())
}

// Collect operation spellings for the CLI, without interpreting parameters or
// expanding custom gates. Only executable calls contribute, not gate bodies.
pub(crate) fn statement_names(
    source: &str,
    names: &mut std::collections::BTreeSet<String>,
) -> Result<(), String> {
    fn visit(block: &syntax::Block<'_>, names: &mut std::collections::BTreeSet<String>) {
        for stmt in block {
            let name = match &stmt.kind {
                Kind::Call(call) | Kind::TimedCall(call) if call.modifiers.is_empty() => call.name,
                Kind::Call(call) | Kind::TimedCall(call) => {
                    let mut name = String::new();
                    for (modifier, argument) in &call.modifiers {
                        name.push_str(modifier);
                        if let Some(arg) = argument {
                            write!(name, "({arg})").unwrap();
                        }
                        name.push_str(" @ ");
                    }
                    name.push_str(call.name);
                    names.insert(name);
                    continue;
                }
                Kind::GlobalPhase(_) => "gphase",
                Kind::Measure { .. } | Kind::Declare(_, Some(_)) => "measure",
                Kind::Reset(_) => "reset",
                Kind::Branches(arms) => {
                    for arm in arms {
                        visit(arm, names);
                    }
                    continue;
                }
                Kind::For(_, body) | Kind::Subroutine(_, _, body) | Kind::Boxed(body) => {
                    visit(body, names);
                    continue;
                }
                _ => continue,
            };
            if !names.contains(name) {
                names.insert(name.to_owned());
            }
        }
    }
    let v31 = !matches!(qasm::version(source, true), Ok("3" | "3.0"));
    let block = qasm::program(source, v31).map_err(|e| e.to_string())?;
    visit(&block, names);
    Ok(())
}

impl Region {
    pub(crate) fn emit_three(&self, gate: &Gate, out: &mut String) -> Option<()> {
        let parameter = |a: &crate::angle::Angle| parameter(a, &self.angle_widths);
        let start = out.len();
        if let Gate::Custom(call) = gate {
            out.push_str(call.name())
        } else if self.builtins_only {
            out.push_str(&builtin(gate, parameter)?);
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
// cannot truncate. Check the width of each runtime term before combining it.
fn parameter(
    angle: &crate::angle::Angle,
    widths: &std::collections::HashMap<String, Option<u32>>,
) -> Option<String> {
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
    if angle.has_symbols() {
        use crate::symbolic_angle::view::ExpressionRef;
        return match angle.expression() {
            ExpressionRef::Symbol(name) => widths.get(name).map(|_| name.to_owned()),
            ExpressionRef::Sum(terms) => {
                let mut parts = Vec::new();
                let single = terms.len() == 1;
                let mut width = None;
                for (k, atom) in terms {
                    let ExpressionRef::Symbol(name) = atom.expression() else {
                        return None;
                    };
                    let (n, 1) = k.as_small()? else { return None };
                    let binding = *widths.get(name)?;
                    // A sign change is exact for floats too. All other
                    // combinations need compatible modular angle types.
                    if !single || n.unsigned_abs() != 1 {
                        let w = binding?;
                        if w > 0 && w < 64 && n.unsigned_abs() >= 1u64 << w {
                            return None;
                        }
                        if width.replace(w).is_some_and(|other| other != w) {
                            return None;
                        }
                    }
                    parts.push(match n {
                        1 => name.to_owned(),
                        -1 => format!("-{name}"),
                        ..=-2 => format!("-({}*{name})", n.unsigned_abs()),
                        _ => format!("{n}*{name}"),
                    });
                }
                Some(parts.join("+").replace("+-", "-"))
            }
            _ => None,
        };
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
pub(crate) fn builtin(
    gate: &Gate,
    parameter: impl Fn(&crate::angle::Angle) -> Option<String>,
) -> Option<String> {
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
