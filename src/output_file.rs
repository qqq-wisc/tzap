//! Shared file output for the native CLI and the wheel.
use std::fs::{self, OpenOptions};
use std::io::{self, Write};
use std::path::Path;

/// Keep stream semantics for pipes and devices. For ordinary files, never
/// truncate the previous contents until a complete replacement is ready.
pub(crate) fn write(name: &str, contents: &str) -> io::Result<()> {
    let path = Path::new(name);
    #[cfg(unix)]
    if path.starts_with("/dev/fd")
        || path.starts_with("/proc/self/fd")
        || matches!(name, "/dev/stdout" | "/dev/stderr")
    {
        return fs::write(path, contents);
    }
    let existing = match fs::metadata(path) {
        Ok(meta) if !meta.is_file() => return fs::write(path, contents),
        Ok(meta) => Some(meta),
        Err(e) if e.kind() == io::ErrorKind::NotFound => None,
        Err(e) => return Err(e),
    };
    let resolved;
    let dest = if path.is_symlink() {
        resolved = path.canonicalize()?;
        resolved.as_path()
    } else {
        path
    };
    let parent = dest.parent().unwrap_or(Path::new("."));
    let mut builder = tempfile::Builder::new();
    builder.prefix(".tzap-");
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        builder.permissions(fs::Permissions::from_mode(0o666));
    }
    if let Some(meta) = &existing {
        // Replacement requires directory access. Also respect the original
        // file's write permissions and avoid exposing private inputs.
        OpenOptions::new().write(true).open(dest)?;
        builder.permissions(meta.permissions());
    }
    let mut temp = builder.tempfile_in(parent)?;
    temp.write_all(contents.as_bytes())?;
    temp.as_file().sync_all()?;
    temp.persist(dest).map_err(|e| e.error)?;
    Ok(())
}

// On macOS, stat on /dev/fd/N describes the device node. Opening the
// descriptor without truncation lets fstat identify the actual stream.
#[cfg(unix)]
fn destination_metadata(path: &Path) -> std::io::Result<std::fs::Metadata> {
    #[cfg(target_os = "macos")]
    if let Ok(fd) = path.canonicalize()
        && fd.parent() == Some(Path::new("/dev/fd"))
    {
        // realpath may replace the descriptor number with the target's
        // basename. Always open the original spelling.
        return std::fs::OpenOptions::new()
            .write(true)
            .open(path)
            .or_else(|_| std::fs::File::open(path))?
            .metadata();
    }
    path.metadata()
}

/// Compare a destination with a potentially redirected standard stream.
/// On Unix, inspecting metadata avoids opening a FIFO and waiting for a peer.
pub(crate) fn aliases_stream(path: &Path, stream: std::io::Result<same_file::Handle>) -> bool {
    let Ok(stream) = stream else {
        return false;
    };
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        destination_metadata(path).is_ok_and(|m| m.dev() == stream.dev() && m.ino() == stream.ino())
    }
    #[cfg(not(unix))]
    {
        path.is_file() && same_file::Handle::from_path(path).is_ok_and(|file| file == stream)
    }
}

pub(crate) fn same_destination(first: &Path, second: &Path) -> bool {
    // The files may not exist yet. Resolve symlinks and '..' in the parent
    // directory before comparing the two names.
    let destination = |path: &Path| {
        if let (Some(parent), Some(file)) = (path.parent(), path.file_name())
            && let Ok(dir) = std::fs::canonicalize(parent.join("."))
        {
            return dir.join(file);
        }
        path.to_owned()
    };
    if destination(first) == destination(second) {
        return true;
    }
    // On Unix neither a write-only descriptor nor a FIFO should be opened
    // for reading just to compare the two file identities.
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        matches!((destination_metadata(first), destination_metadata(second)), (Ok(a), Ok(b))
            if a.dev() == b.dev() && a.ino() == b.ino())
    }
    #[cfg(not(unix))]
    {
        first.is_file()
            && second.is_file()
            && same_file::is_same_file(first, second).unwrap_or(true)
    }
}

pub(crate) fn conflicts_with_library(name: &str, library: &Path) -> bool {
    if name == "-" {
        aliases_stream(library, same_file::Handle::stdout())
    } else {
        same_destination(library, Path::new(name))
    }
}
