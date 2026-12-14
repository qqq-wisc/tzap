//! Source-preserving optimization shared by both OpenQASM frontends.
use crate::{
    angle_stats::NumericalReport,
    circuit::{Circuit, Gate, GateSet},
    optimize::{self, Metrics, Observer, Options, Report, Silent},
    pass, qasm, qasm3,
};
use std::{borrow::Cow, fmt::Write, ops::Range, path::PathBuf};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Version {
    Two,
    Three,
}

/// Keep the flat fast path and its canonical serializer for existing circuits.
/// A flat parser failure is not a language error until the full parser checks it.
pub enum Input {
    Flat(Circuit),
    Program(Version),
}
impl Input {
    pub fn classify(source: &str) -> Self {
        Self::select(source, true)
    }

    /// Flat circuit consumers such as PBC conversion use numeric operands.
    pub fn for_conversion(source: &str) -> Self {
        Self::select(source, false)
    }

    fn select(source: &str, preserve_registers: bool) -> Self {
        if qasm3::is_qasm3(source) {
            Self::Program(Version::Three)
        } else if preserve_registers && qasm::needs_classical_layout(source) {
            Self::Program(Version::Two)
        } else {
            match qasm::parse(source) {
                Ok(c) => Self::Flat(c),
                Err(_) => Self::Program(Version::Two),
            }
        }
    }
}

impl Version {
    pub fn number(self) -> u8 {
        match self {
            Self::Two => 2,
            Self::Three => 3,
        }
    }
    pub fn resolve_includes<'a>(
        self,
        source: &'a str,
        dirs: &[PathBuf],
    ) -> Result<Cow<'a, str>, String> {
        match self {
            Self::Two => qasm::resolve_includes(source, dirs),
            Self::Three => qasm3::resolve_includes(source, dirs),
        }
    }
    pub fn parse(self, source: &str, inline: bool) -> Result<Program<'_>, String> {
        match self {
            Self::Two => qasm::parse_program(source),
            Self::Three => qasm3::parse_with_options(source, inline),
        }
    }
}

/// A measurement is one source statement, even when it lowers to several
/// gates. Preserve the statement verbatim, including its result destination.
pub(crate) struct Readout {
    pub statement: usize,
    pub gates: Range<usize>,
}

pub(crate) struct Region {
    pub(crate) readouts: Vec<Readout>,
    pub(crate) legacy: Option<crate::qasm::Emission>,
    pub(crate) force: bool,
    pub(crate) angle_widths: std::collections::HashMap<String, u32>,
    pub(crate) circuit: Circuit,
    pub(crate) names: Vec<String>,
    pub(crate) spans: Vec<Range<usize>>,
    pub(crate) single: bool,
    pub(crate) builtins_only: bool,
    pub(crate) pi_shadowed: bool,
    pub(crate) shadowed: GateSet,
}

/// A parsed program borrowing its source. Use [Program::optimize] to run
/// the same pipeline independently on each eligible straight-line region.
pub struct Program<'a> {
    version: Version,
    pub(crate) source: &'a str,
    pub(crate) regions: Vec<Region>,
    pub(crate) num_qubits: usize,
    pub(crate) unresolved_widths: bool,
    pub(crate) fixed: Metrics,
    pub(crate) fixed_set: GateSet,
    pub(crate) v31: bool,
    pub(crate) observes_duration: bool,
    pub(crate) budget: usize,
    pub(crate) inline: bool,
    pub(crate) strict: bool,
    pub(crate) warnings: Vec<String>,
    pub(crate) overrides: Vec<(Range<usize>, String)>,
}

/// Output text and static metrics. Each executable region is counted once,
/// regardless of its runtime execution count.
pub struct Output {
    pub qasm: String,
    pub report: Report,
    pub gate_set: GateSet,
}

impl<'a> Program<'a> {
    pub(crate) fn new(source: &'a str, version: Version) -> Self {
        Self {
            version,
            source,
            regions: vec![],
            num_qubits: 0,
            unresolved_widths: false,
            fixed: Metrics::default(),
            fixed_set: GateSet::EMPTY,
            v31: false,
            observes_duration: false,
            budget: qasm::ParseLimits::default().expanded_gates,
            inline: false,
            strict: false,
            warnings: vec![],
            overrides: vec![],
        }
    }

    /// Diagnostics for definitions that would override internal gates.
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }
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
        let target = options.conversion()?;
        // A normal parse may leave custom calls or opaque gates in the source.
        // Rebind those calls for strict output, even for a library caller that
        // only decided on a target after inspecting the parsed program.
        let strict;
        let program = if target.is_some() {
            strict = match self.version {
                Version::Two => qasm::parse_program_mode(self.source, true),
                Version::Three => qasm3::parse_mode(self.source, self.inline, true),
            }
            .map_err(optimize::Error::Conversion)?;
            &strict
        } else {
            self
        };
        let output = program.transform(
            |region| {
                optimize::optimize_with(&region.circuit, options, observer)
                    .map(|(out, r)| (out, r.numerical))
                    .map_err(|e| match e {
                        optimize::Error::Conversion(msg) => optimize::Error::Conversion(format!(
                            "region starting at line {}: {msg}",
                            program.line(region.spans[0].start)
                        )),
                        other => other,
                    })
            },
            optimize::Error::Conversion,
        )?;
        if let Some(target) = target {
            target.check(output.gate_set)?;
            // Verify source left outside circuit regions, including unresolved
            // broadcasts, annotated statements and timing-protected blocks.
            match self.version {
                Version::Three => qasm3::check_basis(&output.qasm, target.basis(), self.v31)
                    .map_err(optimize::Error::Conversion)?,
                Version::Two => {
                    let emitted =
                        qasm::parse_program(&output.qasm).map_err(optimize::Error::Conversion)?;
                    target.check(emitted.gate_set())?;
                }
            }
        }
        Ok(output)
    }

    fn line(&self, offset: usize) -> usize {
        1 + self.source[..offset]
            .bytes()
            .filter(|&c| c == b'\n')
            .count()
    }

    /// Run an external circuit transformation (for example, the Lean backend)
    /// with the same lexical boundaries and scope checks as the native driver.
    /// The callback is responsible for equivalence and must keep wire labels.
    pub fn rewrite_regions(
        &self,
        mut rewrite: impl FnMut(&Circuit) -> Result<Circuit, String>,
    ) -> Result<Output, String> {
        let mut result = self.transform(
            |region| {
                let c = &region.circuit;
                let out = rewrite(c)?;
                if out.num_qubits != c.num_qubits
                    || out.num_cbits != c.num_cbits
                    || out
                        .gates()
                        .iter()
                        .filter(|g| matches!(g, Gate::measure { .. }))
                        .ne(c
                            .gates()
                            .iter()
                            .filter(|g| matches!(g, Gate::measure { .. })))
                    || out.gates().iter().any(|g| {
                        matches!(g, Gate::reset(_))
                            || crate::circuit::qubits_of(g)
                                .iter()
                                .any(|&q| q as usize >= c.num_qubits)
                    })
                {
                    return Err(String::from("invalid region returned by backend"));
                }
                Ok((out, NumericalReport::default()))
            },
            std::convert::identity,
        )?;
        result.report.numerical.certified_error_bound = None;
        Ok(result)
    }

    fn transform<E>(
        &self,
        mut rewrite: impl FnMut(&Region) -> Result<(Circuit, NumericalReport), E>,
        emission_error: fn(String) -> E,
    ) -> Result<Output, E> {
        let mut input = self.fixed;
        let mut output = self.fixed;
        let mut numerical = NumericalReport {
            certified_error_bound: Some(0.0),
            ..Default::default()
        };
        let mut gate_set = self.fixed_set;
        let mut text = String::with_capacity(self.source.len());
        let mut cursor = 0;
        let mut edits = self.overrides.iter().peekable();
        let mut write_edits = |end: usize, text: &mut String, cursor: &mut usize| {
            while let Some((span, replacement)) = edits.next_if(|(span, _)| span.end <= end) {
                text.push_str(&self.source[*cursor..span.start]);
                text.push_str(replacement);
                *cursor = span.end;
            }
        };
        for r in &self.regions {
            write_edits(r.spans[0].start, &mut text, &mut cursor);
            let (result, report) = rewrite(r)?;
            accumulate(&mut input, &r.circuit);
            // Commit a rewrite only if every new statement can be expressed
            // with the names and numeric literals available in this scope.
            let checkpoint = text.len();
            let result = if (!self.strict && !r.force && r.circuit.gates() == result.gates())
                || r.replace(self.source, &mut cursor, &result, &mut text)
                    .is_some()
            {
                merge(&mut numerical, report);
                &result
            } else {
                if self.strict {
                    return Err(emission_error(format!(
                        "line {}: cannot emit the requested gates in this scope",
                        self.line(r.spans[0].start)
                    )));
                }
                text.truncate(checkpoint);
                &r.circuit
            };
            accumulate(&mut output, result);
            gate_set = gate_set.union(result.gate_set());
        }
        write_edits(self.source.len(), &mut text, &mut cursor);
        text.push_str(&self.source[cursor..]);
        // A rewrite can remove the last 3.x marker from a headerless
        // program. Preserve the dialect on re-entry (notably 1/2 and ^).
        if self.version == Version::Three && cursor != 0 {
            qasm3::retain_dialect(self.source, &mut text, self.v31);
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
        // A pass may move gates across a measurement. Match the readouts in
        // order and edit only the gate spans between them. Commit the cursor
        // only after all checks succeed, so a failed edit rolls back cleanly.
        let mut pos = *cursor;
        let mut spans = &self.spans[..];
        let mut gates = c.gates();
        let mut start = 0;
        for r in &self.readouts {
            let (before, rest) = spans.split_at(r.statement - start);
            let count = gates
                .iter()
                .position(|g| matches!(g, Gate::measure { .. }))?;
            self.replace_run(source, &mut pos, before, &gates[..count], out)?;
            gates = gates[count..].strip_prefix(&self.circuit.gates()[r.gates.clone()])?;
            // Keep the measurement (and its comments) in the source gap.
            spans = &rest[1..];
            start = r.statement + 1;
        }
        if gates.iter().any(|g| matches!(g, Gate::measure { .. })) {
            return None;
        }
        self.replace_run(source, &mut pos, spans, gates, out)?;
        *cursor = pos;
        Some(())
    }

    fn replace_run(
        &self,
        source: &str,
        cursor: &mut usize,
        spans: &[Range<usize>],
        gates: &[Gate],
        out: &mut String,
    ) -> Option<()> {
        if spans.is_empty() {
            return gates.is_empty().then_some(());
        }
        let start = spans[0].start;
        out.push_str(&source[*cursor..start]);
        let wrap = self.single && gates.len() != 1;
        if wrap {
            out.push_str("{ ")
        }
        let mut prev = start;
        // Preserve comments, including comments inside a parameter or operand.
        for span in spans {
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
                    let end = tail.find("*/")? + 2;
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
        for (i, gate) in gates.iter().enumerate() {
            if i != 0 {
                out.push('\n');
                out.push_str(indent)
            }
            if let Some(legacy) = &self.legacy {
                legacy.emit(gate, &self.names, out, indent)?;
            } else {
                self.emit_three(gate, out)?;
            }
        }
        if wrap {
            out.push_str(" }")
        }
        *cursor = prev;
        Some(())
    }
}
