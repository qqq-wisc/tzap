//! OpenQASM syntax, binding and source emission for tzap-lean.
//! One synchronous request per static region. Only Lean chooses rewrites.
//! QASM identifiers and source text never enter the line protocol.
#[path = "../src/output_file.rs"]
mod output_file;

use std::{
    collections::HashMap,
    env, fs,
    io::{self, BufRead, Write},
    path::PathBuf,
};
use tzap::{
    angle::{Angle, AngleContext},
    circuit::{Circuit, Gate},
    program::Version,
    qasm3,
};

fn send(c: &Circuit, out: &mut impl Write) -> io::Result<()> {
    let mut atoms = HashMap::new();
    writeln!(out, "region {} {}", c.num_qubits(), c.num_cbits())?;
    for (i, g) in c.gates().iter().enumerate() {
        use Gate::*;
        let name = g.kind().name();
        match g {
            measure { qubit, cbit } => writeln!(out, "measure {qubit} {cbit}")?,
            h(q) | x(q) | z(q) | s(q) | sdg(q) | t(q) | tdg(q) => writeln!(out, "{name} {q}")?,
            cnot {
                control: a,
                target: b,
            }
            | cz {
                control: a,
                target: b,
            } => writeln!(out, "{name} {a} {b}")?,
            ccx {
                control1: a,
                control2: b,
                target: d,
            }
            | ccz {
                control1: a,
                control2: b,
                target: d,
            } => writeln!(out, "{name} {a} {b} {d}")?,
            rz(a, q) | p(a, q) | rx(a, q) | ry(a, q) => {
                // In an unconditional region p and rz give the same channel.
                // Controlled rotations are separate operations and stay fixed.
                let axis = match g {
                    rx(..) => "x",
                    ry(..) => "y",
                    _ => "z",
                };
                if let Some(r) = a.pi_coefficient() {
                    let r = r.to_big_rational();
                    if axis == "z" {
                        writeln!(out, "rz {q} {} {}", r.numer(), r.denom())?;
                    } else {
                        writeln!(out, "rot {axis} {q} p:{}:{}", r.numer(), r.denom())?;
                    }
                } else if let Some(r) = a.as_rational() {
                    let r = r.to_big_rational();
                    writeln!(out, "rot {axis} {q} r:{}:{}", r.numer(), r.denom())?;
                } else {
                    // An opaque real parameter refers to its first occurrence.
                    // Intern its exact additive inverse under the same index.
                    let (id, sign) = *atoms.entry(a.clone()).or_insert((i, ""));
                    if id == i
                        && let Ok(inverse) = a.checked_neg()
                    {
                        atoms.entry(inverse).or_insert((i, " neg"));
                    }
                    writeln!(out, "rot {axis} {q} v:{id}{sign}")?;
                }
            }
            _ => writeln!(out, "fixed {i}")?,
        }
    }
    writeln!(out, ".")?;
    out.flush()
}

fn angle(ctx: &mut AngleContext, c: &Circuit, tokens: &[&str]) -> Option<Angle> {
    let mut stack = Vec::new();
    for tok in tokens {
        let a = match *tok {
            "neg" => ctx.neg(&stack.pop()?).ok()?,
            "add" => {
                let b = stack.pop()?;
                ctx.add(&stack.pop()?, &b).ok()?
            }
            _ => match tok.split(':').collect::<Vec<_>>().as_slice() {
                ["v", i] => c.gates().get(i.parse::<usize>().ok()?)?.angle()?.clone(),
                ["p", n, d] => ctx.big_pi_fraction(n.parse().ok()?, d.parse().ok()?).ok()?,
                ["r", n, d] => ctx.big_rational(n.parse().ok()?, d.parse().ok()?).ok()?,
                _ => return None,
            },
        };
        stack.push(a);
    }
    (stack.len() == 1).then(|| stack.pop().unwrap())
}

fn receive(ctx: &mut AngleContext, c: &Circuit, row: &str) -> Option<Gate> {
    use Gate::*;
    Some(match row.split(' ').collect::<Vec<_>>().as_slice() {
        ["measure", q, c] => measure {
            qubit: q.parse().ok()?,
            cbit: c.parse().ok()?,
        },
        ["fixed", i] => c.gates().get(i.parse::<usize>().ok()?)?.clone(),
        ["rz", q, n, d] => rz(
            ctx.big_pi_fraction(n.parse().ok()?, d.parse().ok()?).ok()?,
            q.parse().ok()?,
        ),
        ["rot", axis, q, tokens @ ..] => {
            let a = angle(ctx, c, tokens)?;
            let q = q.parse().ok()?;
            match *axis {
                "x" => rx(a, q),
                "y" => ry(a, q),
                "z" => rz(a, q),
                _ => return None,
            }
        }
        [name, q] => {
            let q = q.parse().ok()?;
            match *name {
                "h" => h(q),
                "x" => x(q),
                "z" => z(q),
                "s" => s(q),
                "sdg" => sdg(q),
                "t" => t(q),
                "tdg" => tdg(q),
                _ => return None,
            }
        }
        [name, a, b] => {
            let (control, target) = (a.parse().ok()?, b.parse().ok()?);
            match *name {
                "cx" => cnot { control, target },
                "cz" => cz { control, target },
                _ => return None,
            }
        }
        [name, a, b, d] => {
            let (control1, control2, target) = (a.parse().ok()?, b.parse().ok()?, d.parse().ok()?);
            match *name {
                "ccx" => ccx {
                    control1,
                    control2,
                    target,
                },
                "ccz" => ccz {
                    control1,
                    control2,
                    target,
                },
                _ => return None,
            }
        }
        _ => return None,
    })
}

fn run() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let input = PathBuf::from(args.next().ok_or("missing input")?);
    let inline = args.next().as_deref() == Some("inline");
    // The frontend owns both the include identities and the checked writer.
    let output = args.next().filter(|name| !name.is_empty());
    if let Some(name) = &output {
        let path = std::path::Path::new(name);
        if name == "-"
            || output_file::aliases_stream(path, same_file::Handle::stdout())
            || output_file::aliases_stream(path, same_file::Handle::stderr())
        {
            return Err("output path conflicts with the frontend protocol or diagnostics".into());
        }
    }
    let mut dirs = vec![input.parent().unwrap().to_owned()];
    dirs.extend(args.map(PathBuf::from));
    let source = fs::read_to_string(&input).map_err(|e| format!("{}: {e}", input.display()))?;
    let v = if qasm3::is_qasm3(&source) {
        eprintln!("{}", qasm3::EXPERIMENTAL_NOTE);
        Version::Three
    } else {
        Version::Two
    };
    let mut conflict = None;
    let resolved = v.resolve_includes_with(&source, &dirs, |path| {
        if output
            .as_deref()
            .is_some_and(|name| output_file::conflicts_with_library(name, path))
        {
            conflict = Some(path.to_owned());
        }
    })?;
    if let Some(path) = conflict {
        return Err(format!(
            "output would overwrite included file '{}'",
            path.display()
        ));
    }
    let program = v.parse(&resolved, inline)?;
    for warning in program.warnings() {
        eprintln!("warning: {warning}");
    }
    let mut lines = io::stdin().lock().lines();
    let mut out = io::BufWriter::new(io::stdout().lock());
    let result = program.rewrite_regions(|c| {
        send(c, &mut out).map_err(|e| e.to_string())?;
        let mut ctx = AngleContext::default();
        let mut result = c.empty_like();
        loop {
            let row = lines
                .next()
                .ok_or("missing Lean response")?
                .map_err(|e| e.to_string())?;
            match row.as_str() {
                "same" if result.gates().is_empty() => return Ok(c.clone()),
                "." => return Ok(result),
                _ => {
                    let gate = receive(&mut ctx, c, &row)
                        .ok_or("invalid or unrepresentable Lean operation")?;
                    result.try_apply(gate).map_err(|e| e.to_string())?;
                }
            }
        }
    })?;
    // Verify syntax in the original dialect before sending any output text.
    v.parse(&result.qasm, inline)?;
    let response = if let Some(name) = output {
        output_file::write(&name, &result.qasm)
            .map_err(|e| format!("error writing {name}: {e}"))?;
        ""
    } else {
        result.qasm.as_str()
    };
    let r = result.report;
    for m in [r.input, r.output] {
        writeln!(
            out,
            "metrics {} {} {} {} {}",
            m.gates, m.two_qubit, m.t, m.rz, m.depth
        )
        .map_err(|e| e.to_string())?;
    }
    write!(out, "done\n{response}").map_err(|e| e.to_string())?;
    out.flush().map_err(|e| e.to_string())
}

// Route diagnostics to the CLI as a single record, including multiline errors.
fn main() -> std::process::ExitCode {
    if let Err(e) = run() {
        let _ = writeln!(io::stdout().lock(), "error\n{e}");
        return std::process::ExitCode::FAILURE;
    }
    std::process::ExitCode::SUCCESS
}
