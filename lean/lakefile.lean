import Lake
open Lake DSL

package «tzap-lean» where
  version := v!"0.1.0"

require "leanprover-community" / "mathlib" @ git "v4.33.1"

@[default_target]
lean_lib TzapLean where
  roots := #[`TzapLean]

-- Cargo tracks both the adapter and the shared OpenQASM parser sources.
target frontend pkg : Unit := Job.async do
  let root := pkg.dir / ".."
  let targetDir := root / "target"
  let name := "tzap-lean-frontend" ++ (if System.Platform.isWindows then ".exe" else "")
  proc { cmd := "cargo", args := #["build", "--release",
    "--manifest-path", (root / "Cargo.toml").toString, "--target-dir", targetDir.toString,
    "--example", "tzap-lean-frontend"] }
  IO.FS.createDirAll pkg.binDir
  let tmp := pkg.binDir / (name ++ ".tmp")
  copyFile (targetDir / "release" / "examples" / name) tmp
  unless System.Platform.isWindows do
    IO.setAccessRights tmp {
      user := { read := true, write := true, execution := true }
      group := { read := true, execution := true }
      other := { read := true, execution := true } }
  IO.FS.rename tmp (pkg.binDir / name)

@[default_target] lean_exe «tzap-lean» where
  root := `Main
  needs := #[frontend]
