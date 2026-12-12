use super::{Kind, qasm};
use std::{
    borrow::Cow,
    path::{Path, PathBuf},
};

pub(super) fn unresolved(name: &str) -> String {
    format!(
        "unresolved include '{name}': stdgates.inc is built in. Inline the definitions or supply an include path."
    )
}

/// Expand external OpenQASM includes in source order. An empty path list
/// disables file access. Enable it only for trusted programs. Absolute
/// names and parent-directory references are allowed. The bundled standard
/// library stays symbolic.
pub fn resolve_includes<'a>(
    source: &'a str,
    directories: &[PathBuf],
) -> Result<Cow<'a, str>, String> {
    if directories.is_empty() || !source.contains("include") {
        return Ok(Cow::Borrowed(source));
    }
    let v31 = !matches!(qasm::version(source, true), Ok("3" | "3.0"));
    let mut loader = Loader {
        dirs: directories,
        stack: vec![],
        remaining: 64 * 1024 * 1024,
        v31,
    };
    let mut expanded = loader.expand(source, None)?;
    if let Cow::Owned(text) = &mut expanded
        && qasm::version(source, v31).is_err()
        && !super::is_qasm3(text)
    {
        let bom = text.len() - text.trim_start_matches('\u{feff}').len();
        text.insert_str(bom, "OPENQASM 3.1;\n");
    }
    Ok(expanded)
}

struct Loader<'a> {
    dirs: &'a [PathBuf],
    stack: Vec<PathBuf>,
    remaining: u64,
    v31: bool,
}
impl Loader<'_> {
    fn expand<'a>(
        &mut self,
        source: &'a str,
        parent: Option<&Path>,
    ) -> Result<Cow<'a, str>, String> {
        let block = qasm::program(source, self.v31).map_err(|e| {
            format!(
                "line {}, column {}: expected {}",
                e.location.line, e.location.column, e.expected
            )
        })?;
        let mut out = String::new();
        let mut cursor = 0;
        for stmt in block {
            let Kind::Include(name) = stmt.kind else {
                continue;
            };
            if name == "stdgates.inc" {
                continue;
            }
            let file = self.read(name, parent).map_err(|e| {
                format!(
                    "line {}: {e}",
                    1 + source[..stmt.span.start].matches('\n').count()
                )
            })?;
            out.push_str(&source[cursor..stmt.span.start]);
            out.push('\n');
            out.push_str(&file);
            out.push('\n');
            cursor = stmt.span.end;
        }
        if cursor == 0 {
            return Ok(Cow::Borrowed(source));
        }
        out.push_str(&source[cursor..]);
        Ok(Cow::Owned(out))
    }

    fn read(&mut self, name: &str, parent: Option<&Path>) -> Result<String, String> {
        let path = parent
            .into_iter()
            .chain(self.dirs.iter().map(PathBuf::as_path))
            .map(|dir| dir.join(name))
            .find(|p| p.is_file())
            .ok_or_else(|| unresolved(name))?;
        let path = path
            .canonicalize()
            .map_err(|e| format!("include '{name}': {e}"))?;
        if self.stack.contains(&path) {
            return Err(format!("cyclic include '{}'", path.display()));
        }
        if self.stack.len() >= 32 {
            return Err(format!("include nesting limit exceeded at '{name}'"));
        }
        let size = path.metadata().map_err(|e| e.to_string())?.len();
        self.remaining = self
            .remaining
            .checked_sub(size.max(1024))
            .ok_or("include expansion limit exceeded")?;
        let text = std::fs::read_to_string(&path)
            .map_err(|e| format!("include '{}': {e}", path.display()))?;
        self.stack.push(path.clone());
        let result = self
            .expand(text.trim_start_matches('\u{feff}'), path.parent())
            .map_err(|e| format!("include '{}': {e}", path.display()))?
            .into_owned();
        self.stack.pop();
        Ok(result)
    }
}
