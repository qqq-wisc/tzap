//! Optional runs against unmodified OpenQASM release checkouts. The fixtures
//! test the grammar independently of declaration binding and type checking.
use super::*;
use std::{
    fs,
    path::{Path, PathBuf},
};

fn collect(dir: &Path, extension: &str, files: &mut Vec<PathBuf>) {
    for entry in fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            collect(&path, extension, files)
        } else if path.extension().is_some_and(|s| s == extension) {
            files.push(path)
        }
    }
}

fn fixtures(dir: &Path, extension: &str) -> Vec<PathBuf> {
    let mut files = vec![];
    collect(dir, extension, &mut files);
    files.sort();
    assert!(!files.is_empty(), "missing fixtures in {}", dir.display());
    files
}

fn check(root: &Path, v31: bool) {
    let grammar = root.join("source/grammar/tests");
    let mut failures = Vec::new();
    let mut checked = 0;
    for path in fixtures(&grammar.join("reference"), "yaml") {
        // Both releases store each test as a source block followed by
        // the reference parse tree. Fail if that fixture format changes.
        let file = fs::read_to_string(&path).unwrap();
        let (_, source) = file.split_once("source: |\n").unwrap();
        let (source, _) = source.split_once("\nreference:").unwrap();
        if let Err(e) = qasm::program(source, v31) {
            failures.push(format!("{}: {e}", path.display()))
        }
        checked += 1;
    }
    for path in fixtures(&grammar.join("invalid/statements"), "qasm") {
        let file = fs::read_to_string(&path).unwrap();
        for statement in file
            .lines()
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.starts_with("//"))
        {
            if qasm::program(statement, v31).is_ok() {
                failures.push(format!("{} accepted {statement}", path.display()))
            }
            checked += 1;
        }
    }
    for path in fixtures(&root.join("examples"), "qasm") {
        let file = fs::read_to_string(&path).unwrap();
        checked += 1;
        if let Err(e) = qasm::program(&file, v31) {
            failures.push(format!("{}: {e}", path.display()));
            continue;
        }
        // The upstream examples are syntax fixtures. Three examples
        // have binding errors independent of their syntax.
        let source = if file.contains("OPENQASM ") {
            file
        } else {
            format!("OPENQASM {};\n{file}", if v31 { "3.1" } else { "3.0" })
        };
        let diagnostic = match path.file_name().unwrap().to_str().unwrap() {
            "arrays.qasm" => Some("duplicate declaration 'first_dimension'"),
            "cphase.qasm" => Some("declaration 'cphase' conflicts with a standard gate"),
            "msd.qasm" => Some("index 3 out of bounds for 'scratch'"),
            _ => None,
        };
        match (parse(&source), diagnostic) {
            (Ok(p), None) => {
                let optimized = p
                    .optimize(&Options {
                        level: Level::O3,
                        ..Default::default()
                    })
                    .unwrap();
                if let Err(e) = parse(&optimized.qasm) {
                    failures.push(format!("{} after O3: {e}", path.display()))
                }
            }
            (Err(e), Some(expected)) if e.contains(expected) => {}
            (result, expected) => failures.push(format!(
                "{} expected {expected:?}, got {:?}",
                path.display(),
                result.err()
            )),
        }
    }
    eprintln!("Checked {checked} cases in {}", root.display());
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
#[ignore = "requires the spec/v3.0.0 checkout in TZAP_OPENQASM_30"]
fn upstream_30() {
    let Some(root) = std::env::var_os("TZAP_OPENQASM_30") else {
        eprintln!("Skipping upstream examples. Set TZAP_OPENQASM_30 to a release checkout.");
        return;
    };
    check(Path::new(&root), false);
}

#[test]
#[ignore = "requires the spec/v3.1.0 checkout in TZAP_OPENQASM_31"]
fn upstream_31() {
    let Some(root) = std::env::var_os("TZAP_OPENQASM_31") else {
        eprintln!("Skipping upstream examples. Set TZAP_OPENQASM_31 to a release checkout.");
        return;
    };
    check(Path::new(&root), true);
}
