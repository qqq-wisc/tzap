//! Immutable named quantum/classical storage over independent dense bit spaces.

use std::collections::HashMap;
use std::fmt;

/// The two independently numbered logical bit spaces.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RegisterKind {
    Quantum,
    Classical,
}

impl RegisterKind {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Quantum => "quantum",
            Self::Classical => "classical",
        }
    }
    pub const fn keyword(self) -> &'static str {
        match self {
            Self::Quantum => "qreg",
            Self::Classical => "creg",
        }
    }
}

/// A declaration to validate; offsets are computed from declaration order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RegisterSpec {
    pub kind: RegisterKind,
    pub name: String,
    pub size: usize,
}

impl RegisterSpec {
    pub fn quantum(name: impl Into<String>, size: usize) -> Self {
        Self {
            kind: RegisterKind::Quantum,
            name: name.into(),
            size,
        }
    }
    pub fn classical(name: impl Into<String>, size: usize) -> Self {
        Self {
            kind: RegisterKind::Classical,
            name: name.into(),
            size,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RegisterError {
    InvalidIdentifier { name: String },
    DuplicateName { name: String },
    CountOverflow { kind: RegisterKind },
    UnsupportedAddressRange { kind: RegisterKind, size: usize },
}

impl fmt::Display for RegisterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidIdentifier { name } => write!(f, "invalid register identifier '{name}'"),
            Self::DuplicateName { name } => write!(f, "duplicate register name '{name}'"),
            Self::CountOverflow { kind } => write!(f, "{} register count overflow", kind.name()),
            Self::UnsupportedAddressRange { kind, size } => write!(
                f,
                "{size} {} bits exceed the supported u32 count limit",
                kind.name()
            ),
        }
    }
}
impl std::error::Error for RegisterError {}

pub(crate) fn valid_name(name: &str) -> bool {
    let bytes = name.as_bytes();
    let valid = bytes.first().is_some_and(u8::is_ascii_lowercase)
        && bytes[1..]
            .iter()
            .all(|b| b.is_ascii_alphanumeric() || *b == b'_');
    let reserved = matches!(
        name,
        "qreg"
            | "creg"
            | "gate"
            | "opaque"
            | "barrier"
            | "measure"
            | "reset"
            | "if"
            | "include"
            | "pi"
            | "sin"
            | "cos"
            | "tan"
            | "exp"
            | "ln"
            | "sqrt"
    );
    valid && !reserved
}

/// Validated storage in one bit space, including declarations of width zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RegisterDecl {
    kind: RegisterKind,
    name: Box<str>,
    size: usize,
    offset: usize,
}

impl RegisterDecl {
    pub fn kind(&self) -> RegisterKind {
        self.kind
    }
    pub fn name(&self) -> &str {
        &self.name
    }
    pub fn size(&self) -> usize {
        self.size
    }
    pub fn offset(&self) -> usize {
        self.offset
    }
}

/// An address borrows its declaration and formats without allocating a string.
#[derive(Clone, Copy, Debug)]
pub struct RegisterAddress<'a> {
    pub declaration: &'a RegisterDecl,
    pub index: usize,
}
impl fmt::Display for RegisterAddress<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}[{}]", self.declaration.name(), self.index)
    }
}

/// Immutable ordered storage with O(declarations) reverse-lookup indexes.
/// Layout equality compares the declared interface, independently of the indexes.
#[derive(Clone, Debug, Default)]
pub struct RegisterLayout {
    declarations: Vec<RegisterDecl>,
    quantum_ranges: Vec<usize>,
    classical_ranges: Vec<usize>,
    num_qubits: usize,
    num_cbits: usize,
}

impl PartialEq for RegisterLayout {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self, other) || self.declarations == other.declarations
    }
}
impl Eq for RegisterLayout {}

/// Temporary name index for parsing and checked construction. Discarded
/// once the declarations are complete and operands have been resolved.
#[derive(Default)]
pub(crate) struct RegisterBuilder {
    layout: RegisterLayout,
    names: HashMap<String, usize>,
}

impl RegisterBuilder {
    pub(crate) fn index(&self, name: &str) -> Option<usize> {
        self.names.get(name).copied()
    }

    pub(crate) fn get(&self, name: &str) -> Option<&RegisterDecl> {
        Some(&self.layout.declarations[self.index(name)?])
    }

    pub(crate) fn layout(&self) -> &RegisterLayout {
        &self.layout
    }

    pub(crate) fn finish(self) -> RegisterLayout {
        self.layout
    }

    pub(crate) fn push(&mut self, spec: RegisterSpec) -> Result<(), RegisterError> {
        let RegisterSpec { name, kind, size } = spec;
        if !valid_name(&name) {
            return Err(RegisterError::InvalidIdentifier { name });
        }
        if self.names.contains_key(&name) {
            return Err(RegisterError::DuplicateName { name });
        }
        let (total, ranges) = match kind {
            RegisterKind::Quantum => (&mut self.layout.num_qubits, &mut self.layout.quantum_ranges),
            RegisterKind::Classical => (
                &mut self.layout.num_cbits,
                &mut self.layout.classical_ranges,
            ),
        };
        let offset = *total;
        let count = offset
            .checked_add(size)
            .ok_or(RegisterError::CountOverflow { kind })?;
        check_width(kind, count)?;
        *total = count;
        let index = self.layout.declarations.len();
        if size != 0 {
            ranges.push(index);
        }
        self.names.insert(name.clone(), index);
        self.layout.declarations.push(RegisterDecl {
            kind,
            name: name.into_boxed_str(),
            size,
            offset,
        });
        Ok(())
    }
}

fn check_width(kind: RegisterKind, size: usize) -> Result<(), RegisterError> {
    u32::try_from(size)
        .map(|_| ())
        .map_err(|_| RegisterError::UnsupportedAddressRange { kind, size })
}

impl RegisterLayout {
    /// Assign independent quantum and classical offsets in declaration order.
    pub fn from_specs(
        specs: impl IntoIterator<Item = RegisterSpec>,
    ) -> Result<Self, RegisterError> {
        let mut builder = RegisterBuilder::default();
        for spec in specs {
            builder.push(spec)?;
        }
        Ok(builder.finish())
    }

    /// Conventional q and optional c declarations, with checked widths.
    pub fn synthetic(num_qubits: usize, num_cbits: usize) -> Result<Self, RegisterError> {
        check_width(RegisterKind::Quantum, num_qubits)?;
        check_width(RegisterKind::Classical, num_cbits)?;
        Ok(Self::from_counts(num_qubits, num_cbits))
    }

    // Infallible legacy constructors allow oversized counts for metadata.
    // Keep those counts intact so checked export can diagnose them.
    pub(crate) fn from_counts(num_qubits: usize, num_cbits: usize) -> Self {
        let mut declarations = Vec::with_capacity(1 + usize::from(num_cbits > 0));
        declarations.push(RegisterDecl {
            kind: RegisterKind::Quantum,
            name: "q".into(),
            size: num_qubits,
            offset: 0,
        });
        if num_cbits != 0 {
            declarations.push(RegisterDecl {
                kind: RegisterKind::Classical,
                name: "c".into(),
                size: num_cbits,
                offset: 0,
            });
        }
        Self {
            declarations,
            quantum_ranges: if num_qubits == 0 { vec![] } else { vec![0] },
            classical_ranges: if num_cbits == 0 { vec![] } else { vec![1] },
            num_qubits,
            num_cbits,
        }
    }

    pub fn declarations(&self) -> &[RegisterDecl] {
        &self.declarations
    }
    pub fn num_qubits(&self) -> usize {
        self.num_qubits
    }
    pub fn num_cbits(&self) -> usize {
        self.num_cbits
    }
    pub fn quantum(&self, id: u32) -> Option<RegisterAddress<'_>> {
        self.resolve(id as usize, &self.quantum_ranges)
    }
    pub fn classical(&self, id: u32) -> Option<RegisterAddress<'_>> {
        self.resolve(id as usize, &self.classical_ranges)
    }

    fn resolve(&self, id: usize, ranges: &[usize]) -> Option<RegisterAddress<'_>> {
        let index = if let [index] = ranges {
            *index
        } else {
            let pos = ranges.partition_point(|&i| self.declarations[i].offset <= id);
            *ranges.get(pos.checked_sub(1)?)?
        };
        let declaration = &self.declarations[index];
        let local = id.checked_sub(declaration.offset)?;
        (local < declaration.size).then_some(RegisterAddress {
            declaration,
            index: local,
        })
    }
}

#[cfg(test)]
mod tests;
