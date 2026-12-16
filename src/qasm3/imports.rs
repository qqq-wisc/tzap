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
    resolve(
        source,
        directories,
        crate::program::Version::Three,
        &mut |_| {},
    )
}

pub(crate) fn resolve<'a>(
    source: &'a str,
    directories: &[PathBuf],
    version: crate::program::Version,
    on_file: &mut dyn FnMut(&Path),
) -> Result<Cow<'a, str>, String> {
    if directories.is_empty() || !source.contains("include") {
        return Ok(Cow::Borrowed(source));
    }
    let v31 = (version == crate::program::Version::Three)
        .then(|| !matches!(qasm::version(source, true), Ok("3" | "3.0")));
    let mut loader = Loader {
        dirs: directories,
        on_file,
        stack: vec![],
        remaining: 64 * 1024 * 1024,
        v31,
    };
    let mut expanded = loader.expand(source, None)?;
    if let Some(v31) = v31
        && let Cow::Owned(text) = &mut expanded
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
    on_file: &'a mut dyn FnMut(&Path),
    stack: Vec<PathBuf>,
    remaining: u64,
    v31: Option<bool>,
}
impl Loader<'_> {
    fn expand<'a>(
        &mut self,
        source: &'a str,
        parent: Option<&Path>,
    ) -> Result<Cow<'a, str>, String> {
        let includes = if let Some(v31) = self.v31 {
            let block = qasm::program(source, v31).map_err(|e| {
                format!(
                    "line {}, column {}: expected {}",
                    e.location.line, e.location.column, e.expected
                )
            })?;
            block
                .into_iter()
                .filter_map(|stmt| match stmt.kind {
                    Kind::Include(name) if name != "stdgates.inc" => {
                        Some((stmt.span, name.to_owned()))
                    }
                    _ => None,
                })
                .collect()
        } else {
            crate::qasm::includes(source)?
        };
        let mut out = String::new();
        let mut cursor = 0;
        for (span, name) in includes {
            let file = self.read(&name, parent).map_err(|e| {
                format!(
                    "line {}: {e}",
                    1 + source[..span.start].matches('\n').count()
                )
            })?;
            out.push_str(&source[cursor..span.start]);
            out.push('\n');
            out.push_str(&file);
            out.push('\n');
            cursor = span.end;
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
            .ok_or_else(|| if self.v31.is_some(){ unresolved(name) } else {format!("unresolved include '{name}': qelib1.inc is built in. Inline the definitions or supply an include path.")})?;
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
        (self.on_file)(&path);
        self.stack.push(path.clone());
        let result = self
            .expand(text.trim_start_matches('\u{feff}'), path.parent())
            .map_err(|e| format!("include '{}': {e}", path.display()))?
            .into_owned();
        self.stack.pop();
        Ok(result)
    }
}
