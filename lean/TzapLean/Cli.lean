import TzapLean.ProgramIO

/-!
# Command-line Interface

A port of `src/cli.rs` and `src/main.rs`: flag parsing, `--help`, and the run banner. Flags
keep Rust's names and meanings so a command line transfers between the two.

What is absent, and says so when asked for: `--parallel` (deliberately not ported),
`--decompose-rz` / `--epsilon`, and the `DecomposeRz` / `CliffordResynth` pass names. Rather than
report those as unknown flags — which would read as a typo — each gets an error saying it is
not in this build.

`--seed` is accepted for command-line compatibility; randomized phase folding obtains fresh
entropy from the operating system and does not consume this value.
-/

namespace TzapLean

namespace Cli

/-- Parsed options: the paths the CLI owns, plus the optimizer configuration. -/
structure Opts where
  /-- Input QASM path. -/
  inputPath : String
  /-- Output QASM path, if requested. -/
  outputPath : Option String := none
  includePaths : Array String := #[]
  inlineCustomGates : Bool := false
  /-- What to run. -/
  options : Options := {}
deriving Inhabited

/-- Print `Error: {msg}` and exit 1 — the single entry point for every argument failure, so
all CLI errors share one prefix. -/
def argError {α : Type} (msg : String) : IO α := do
  IO.eprintln s!"Error: {msg}"
  IO.Process.exit 1

/-- Parse an argument that must be a positive integer. -/
def parseUsize (args : List String) (i : Nat) (flag : String) : IO Nat := do
  let some raw := args[i]? | argError s!"{flag} requires a positive integer"
  let some v := raw.toNat? | argError s!"{flag} requires a positive integer"
  if v == 0 then argError s!"{flag} requires a positive integer, got 0" else pure v

/-- Flags Rust has that this build does not, each with the reason. -/
def unsupportedFlag (flag : String) : Option String :=
  match flag with
  | "--parallel" =>
      some "--parallel is not implemented in this build"
  | "--decompose-rz" | "--epsilon" =>
      some s!"{flag} is not available in this build — Rz decomposition is not part of tzap-lean"
  | _ => none

/-- Pass names Rust has that this build does not. -/
def unsupportedPass (name : String) : Bool :=
  ["DecomposeRz", "CliffordResynth"].contains name

/-- Parse a comma-separated pass list. -/
def parsePassList (list : String) : IO (List PassName) := do
  let names := (list.splitOn ",").map (·.trimAscii.toString)
  if names.any String.isEmpty then
    argError "--passes requires at least one pass name (e.g. --passes CancelGates,SuperOpt)"
  names.mapM fun name =>
    match PassName.parse name with
    | some p => pure p
    | none =>
        if unsupportedPass name then
          argError s!"Pass '{name}' is not ported to this build. \
                      Available passes: {PassName.allNames}"
        else
          argError s!"Unknown pass '{name}'. Available passes: {PassName.allNames}"

/-- Whether a token continues a `--passes` list rather than starting a new flag. -/
def looksLikePassFragment (token : String) : Bool :=
  let parts := (token.splitOn ",").map (·.trimAscii.toString) |>.filter (· ≠ "")
  !parts.isEmpty && parts.all fun n => (PassName.parse n).isSome

/-- The `--help` text. -/
def printHelp : IO Unit := do
  IO.println ""
  IO.println "  \x1b[1m⚡️ tzap-lean\x1b[0m  —  verified quantum circuit optimizer"
  IO.println ""
  IO.println "  \x1b[1;33mUSAGE\x1b[0m"
  IO.println "    tzap-lean <input.qasm> [output.qasm] [options]"
  IO.println ""
  IO.println "  Deterministic passes carry unconditional machine-checked proofs."
  IO.println "  PhaseFoldRand has a proved failure bound for uniform 128-bit tags."
  IO.println ""
  IO.println "  \x1b[1;33mARGS\x1b[0m"
  IO.println "    \x1b[1m<input.qasm>\x1b[0m     Input OpenQASM 2 or 3 file"
  IO.println "    \x1b[1m[output.qasm]\x1b[0m    Output file (no output if omitted)"
  IO.println ""
  IO.println "  \x1b[1;33mOPTIONS\x1b[0m"
  IO.println "    \x1b[1m-o\x1b[0m <file>        Write output to <file>"
  IO.println "    -I, --include-path <dir>  Add a trusted include directory (repeatable)"
  IO.println "    --inline-custom-gates     Expand supported OpenQASM 3 gate calls"
  IO.println "    \x1b[1m--passes\x1b[0m <list>  Run these passes in order, overriding the default pipeline"
  IO.println "                     (see PASSES)"
  IO.println "    \x1b[1m--fixpoint\x1b[0m       Repeat the pipeline until gate count stops decreasing"
  IO.println "    \x1b[1m--decompose-ccx\x1b[0m   Decompose CCX and CCZ"
  IO.println "    \x1b[1m--decompose-cz\x1b[0m    Decompose CZ"
  IO.println "    \x1b[1m--superopt-gates\x1b[0m <auto|base|list>  Select the MURM synthesis basis"
  IO.println "    \x1b[1m--seed\x1b[0m <n>       Accepted for compatibility (OS entropy is used instead)"
  IO.println "    \x1b[1m--verbose\x1b[0m        Report detailed input and MURM-loading information"
  IO.println "    \x1b[1m-O1\x1b[0m              Fastest: phase folding + gate cancellation only"
  IO.println "    \x1b[1m-O2\x1b[0m              Adds a superoptimization pass to O1 (2 rounds)"
  IO.println "    \x1b[1m-O3\x1b[0m              Runs -O2 to a fixpoint (default)"
  IO.println "                     (slower first run: the MURM is built from scratch)"
  IO.println "    \x1b[1m-h, --help\x1b[0m       Print this help message"
  IO.println "    \x1b[1m-v, --version\x1b[0m    Print the version"
  IO.println ""
  IO.println "  \x1b[1;33mPASSES\x1b[0m (names for --passes)"
  for (name, p, desc) in PassName.all do
    let mark := if p.verified then "proved  " else "bounded "
    IO.println s!"    \x1b[1m{name}\x1b[0m{String.ofList (List.replicate (16 - name.length) ' ')}\x1b[2m{mark}\x1b[0m {desc}"
  IO.println ""
  IO.println "  \x1b[2mproved = output proved equivalent to input, unconditionally\x1b[0m"
  IO.println "  \x1b[2mbounded = failure probability proved under uniform OS-random tags\x1b[0m"
  IO.println ""

/-- Parse the command line. -/
partial def parseArgs (args : List String) : IO Opts := do
  let mut inputPath : Option String := none
  let mut outputPath : Option String := none
  let mut passes : Option (List PassName) := none
  let mut includePaths := #[]
  let mut inlineCustomGates := false
  let mut fixpoint := false
  let mut level : Option Level := none
  let mut seed : Option Nat := none
  let mut verbose := false
  let mut decomposeCcx := false
  let mut decomposeCz := false
  let mut superoptGates : SuperOptGates := .auto
  let mut basisGiven := false
  let mut soQubits : Option Nat := none
  let mut soWindow : Option Nat := none
  let mut soEntries : Option Nat := none
  let mut i := 0
  while h : i < args.length do
    let arg := args[i]
    match arg with
    | "--help" | "-h" => printHelp; IO.Process.exit 0
    | "--version" | "-v" => IO.println "tzap-lean 0.1.0"; IO.Process.exit 0
    | "--fixpoint" => fixpoint := true
    | "--inline-custom-gates" => inlineCustomGates := true
    | "-I" | "--include-path" =>
        i := i + 1
        let some path := args[i]? | argError s!"{arg} requires an include directory"
        if path.isEmpty || path.startsWith "-" then argError s!"{arg} requires an include directory"
        includePaths := includePaths.push path
    | "--verbose" => verbose := true
    | "--decompose-ccx" => decomposeCcx := true
    | "--decompose-cz" => decomposeCz := true
    | "--superopt-gates" =>
        i := i + 1
        if basisGiven then argError "--superopt-gates specified twice"
        basisGiven := true
        let some raw := args[i]? |
          argError "--superopt-gates requires auto, base, or a comma-separated gate list"
        superoptGates ← match SuperOptGates.parse raw with
          | .ok mode => pure mode
          | .error e => argError e
    | "--passes" =>
        i := i + 1
        let some first := args[i]? |
          argError "--passes requires a comma-separated list of pass names \
                    (e.g. --passes CancelGates,SuperOpt)"
        if passes.isSome then argError "--passes specified twice"
        let mut list := first
        -- Rust allows a space-separated continuation, so `--passes A, B` works.
        while (args[i + 1]?.map looksLikePassFragment).getD false do
          list := list ++ (if list.trimAscii.toString.endsWith "," then "" else ",") ++ args[i + 1]!
          i := i + 1
        passes := some (← parsePassList list)
    | "--seed" =>
        i := i + 1
        seed := some (← parseUsize args i "--seed")
    | "-O1" | "-O2" | "-O3" =>
        if level.isSome then
          argError "-O1, -O2 and -O3 cannot be combined — pick exactly one"
        level := some (match arg with
          | "-O1" => .O1 | "-O2" => .O2 | _ => .O3)
    | "-o" =>
        i := i + 1
        let some p := args[i]? | argError "-o requires an output file path"
        if p.isEmpty || p.startsWith "-" then argError "-o requires an output file path"
        if outputPath.isSome then argError "output specified twice"
        outputPath := some p
    -- Hidden: not listed in --help, for experimenting with SuperOpt's bounds.
    | "--superopt-qubits" =>
        i := i + 1
        soQubits := some (← parseUsize args i "--superopt-qubits")
    | "--superopt-window-gates" =>
        i := i + 1
        soWindow := some (← parseUsize args i "--superopt-window-gates")
    | "--superopt-murm-entries" | "--superopt-table-entries" =>
        i := i + 1
        soEntries := some (← parseUsize args i "--superopt-murm-entries")
    | _ =>
        if arg.startsWith "-I" && arg.length > 2 then
          includePaths := includePaths.push (arg.drop 2).toString
        else if let some reason := unsupportedFlag arg then
          argError reason
        else if arg.startsWith "-" then
          argError s!"unknown flag '{arg}'. Run `tzap-lean --help` for the list of valid options"
        else if inputPath.isNone then inputPath := some arg
        else if outputPath.isNone then
          if arg.isEmpty then argError "empty output path"
          if passes.isSome || basisGiven then
            argError "use -o for the output file after --passes or --superopt-gates"
          outputPath := some arg
        else
          argError s!"unexpected extra argument '{arg}' — tzap-lean takes at most \
                      <input.qasm> and [output.qasm]"
    i := i + 1
  let some inPath := inputPath |
    argError "missing required <input.qasm> argument\n\n  \
              Usage: tzap-lean <input.qasm> [-o output.qasm] [-O1|-O2|-O3] \
              [--passes <list>] [--fixpoint]\n  \
              Run `tzap-lean --help` for the full option list."
  if level.isSome && (passes.isSome || (fixpoint && level == some .O2)) then
    argError "-O2 cannot be combined with --fixpoint. All levels conflict with --passes"
  if passes.isSome && (decomposeCcx || decomposeCz) then
    argError "--passes cannot be combined with --decompose-ccx or --decompose-cz"
  return { inputPath := inPath, outputPath, includePaths, inlineCustomGates,
           options := { level := level.getD .O3, passes, fixpoint, seed, verbose,
                        superopt := ⟨soQubits, soWindow, soEntries⟩,
                        superoptGates, decomposeCcx, decomposeCz } }

/-! ## The run -/

/-- One row of the result banner. -/
def resultRow (label : String) (before after : Nat) : String :=
  let pad := String.ofList (List.replicate (8 - min 8 label.length) ' ')
  s!"    {label}{pad}  {fmtNum before} → {fmtNum after}  ({fmtPct before after}% reduction)"

/-- The entry point. -/
def main (argv : List String) : IO UInt32 := do
  let t0 ← IO.monoNanosNow
  let opts ← parseArgs argv
  if opts.options.verbose then IO.eprintln "\x1b[1m⚡️ tzap-lean\x1b[0m"
  let (_, report) ← try
      Program.optimizeFile opts.inputPath opts.includePaths opts.inlineCustomGates opts.options opts.outputPath
    catch e => argError s!"{opts.inputPath}: {e}"
  let t1 ← IO.monoNanosNow
  IO.eprintln s!"  \x1b[1mResult\x1b[0m  ({fmtSecs (t1 - t0)}s)"
  IO.eprintln (resultRow "Gates" report.baseline.gates report.output.gates)
  IO.eprintln (resultRow "2q gates" report.baseline.twoQubit report.output.twoQubit)
  IO.eprintln (resultRow "T/Tdg" report.baseline.t report.output.t)
  if report.baseline.rz > 0 || report.output.rz > 0 then
    IO.eprintln (resultRow "Rz" report.baseline.rz report.output.rz)
  IO.eprintln (resultRow "Depth" report.baseline.depth report.output.depth)
  IO.eprintln ""
  if let some p := opts.outputPath then IO.eprintln s!"  wrote {p}"
  return 0

end Cli

end TzapLean
