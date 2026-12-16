import TzapLean.ProgramPass
import TzapLean.RegionCodec

/-! The executable program driver. Each request is a straight-line quantum
region with compact qubit labels. Only the frontend sees names and scopes. -/
namespace TzapLean.Program
open Pauli

-- Retain at most one table between sites, even in programs with many branches.
abbrev Cache := IO.Ref (Option (MurmConfig × Murm))

private def table (cache : Cache) (n : Shape) (ops : List Op) (o : Options)
    (forbidden : GateSet) (names : List PassName) : IO (SuperOptConfig × Murm × Bool) := do
  let gs := ops.filterMap Op.asGate
  let c := RawCircuit.ofGates n.qubits n.bits gs
  let (cfg, key) := resolveBounds o c.gateSet forbidden
  if !names.contains .SuperOpt || key.basis.isEmpty then return (cfg, default, false)
  if let some (prev, m) ← cache.get then
    if prev == key then return (cfg, m, true)
  let (_, _, m) ← prepareMurm c o forbidden names
  cache.set (some (key, m))
  return (cfg, m, true)

private def deterministic (cfg : SuperOptConfig) (m : Murm) : PassName → Option RegionPass
  | .PhaseFoldPauli => some pauliPass
  | .PhaseFoldRand => none
  | .CancelGates => some (liftPass CancelGates)
  | .CnotMin => some (liftPass CnotMin)
  | .SuperOpt => some (liftPass (SuperOpt cfg m))
  | .DecomposeToffoli => some (liftPass DecomposeToffoli)
  | .DecomposeCz => some (liftPass DecomposeCz)

private def sampled (n : Shape) (ops : List Op) : IO (List Op) := do
  let pieces ← (split ops).mapM fun chunk => do
    match chunk with
    | .native gs =>
      -- A segment without any Z phases has no candidate for this pass.
      unless gs.any (fun g => (rotAngle g).isSome) do return chunk.ops
      let c := RawCircuit.ofGates n.qubits n.bits gs
      if hw : c.Wf then
        let result ← PhaseFoldRandExec.run (Circuit.of c hw)
        return result.raw.gates.map Op.gate
      else return chunk.ops
    | .other _ => return chunk.ops
  return pieces.flatten

private def rounds (cache : Cache) (n : Shape) (o : Options) (names : List PassName)
    (cfg : SuperOptConfig) (m : Murm) (forbidden : GateSet) : Nat → List Op → IO (List Op)
  | 0, ops => pure ops
  | fuel+1, ops => do
    let mut next := ops
    let mut excluded := forbidden
    for name in names do
      -- Explicit SuperOpt sees the gate set after preceding decompositions.
      let (cfg', m', enabled) ← if o.passes.isSome && name == .SuperOpt then
          table cache n next o excluded [name]
        else pure (cfg, m, true)
      excluded := afterLowering excluded name
      if !enabled then continue
      match deterministic cfg' m' name with
      | some p => next := p.run n next
      | none =>
        next ← sampled n next
        -- The nonlinear tag proof covers native gates. On mixed regions,
        -- use the exact symbolic rule for the remaining rotations.
        if !names.contains .PhaseFoldPauli && next.any (fun op =>
            match op with | .rotation .. => true | _ => false) then
          next := pauliPass.run n next
    if next.length < ops.length then rounds cache n o names cfg m excluded fuel next
    else return next

private def stage (cache : Cache) (n : Shape) (ops : List Op) (o : Options)
    (forbidden : GateSet) : IO (List Op) := do
  let names := o.passes.getD o.level.pipeline
  let fuel := if o.fixpoint then ops.length + 1
    else if o.passes.isSome || !o.level.usesSuperOpt then 1
    else o.level.maxRounds.getD (ops.length + 1)
  let (cfg, m, _) ← table cache n ops o forbidden (if o.passes.isSome then [] else names)
  if o.passes.isNone then
    if let [.native gs] := split ops then
      let result ← runConfigured cfg m (.ofGates n.qubits n.bits gs) o
      return result.gates.map Op.gate
  if !names.contains .PhaseFoldRand && !(o.passes.isSome && names.contains .SuperOpt) then
    return repeatSweep (names.filterMap (deterministic cfg m)) n fuel ops
  rounds cache n o names cfg m forbidden fuel ops

def optimizeRegion (cache : Cache) (n : Shape) (ops : List Op) (o : Options) : IO (List Op) := do
  let before ← stage cache n ops o GateSet.empty
  if o.passes.isSome || !(o.decomposeCcx || o.decomposeCz) then return before
  let mut after := before
  if o.decomposeCcx then after := (liftPass DecomposeToffoli).run n after
  if o.decomposeCz then after := (liftPass DecomposeCz).run n after
  if after == before then return before
  stage cache n after o o.decomposedGateSet

private def line (h : IO.FS.Handle) : IO String := do
  let row ← h.getLine
  if row.isEmpty then throw (IO.userError "OpenQASM frontend closed before completing the program")
  return row.trimAscii.toString

private def region (h : IO.FS.Handle) (n : Shape) : IO (List Op) := do
  let mut ops := #[]
  repeat
    let row ← line h
    if row == "." then break
    let some op := RegionCodec.decode row | throw (IO.userError s!"invalid operation: {row}")
    match op with
    | .gate g =>
      unless g.Wf ∧ g.InRange n.qubits n.bits do throw (IO.userError s!"invalid gate: {row}")
    | .rotation p _ =>
      unless ∀ g ∈ p.word, g.InRange n.qubits n.bits do throw (IO.userError s!"invalid rotation: {row}")
    | .fixed _ => pure ()
    ops := ops.push op
  return ops.toList

private def metrics (row : String) : Option Metrics := do
  let ["metrics", g, two, t, rz, d] := row.splitOn " " | none
  return ⟨← g.toNat?, ← two.toNat?, ← d.toNat?, ← t.toNat?, ← rz.toNat?⟩

private def process (src dst : IO.FS.Handle) (o : Options) : IO (String × Report) := do
  let cache ← IO.mkRef none
  let mut count := 0
  repeat
    let row ← line src
    if row == "error" then throw (IO.userError (← src.readToEnd).trimAscii.toString)
    if let some before := metrics row then
      let some after := metrics (← line src) | throw (IO.userError "missing output metrics")
      unless (← line src) == "done" do throw (IO.userError "missing program output")
      if o.verbose then IO.eprintln s!"  Optimized {count} static regions"
      return (← src.readToEnd, ⟨before, after⟩)
    let ["region", width, bits] := row.splitOn " " | throw (IO.userError "expected a gate region")
    let some qubits := width.toNat? | throw (IO.userError "invalid region width")
    let some cbits := bits.toNat? | throw (IO.userError "invalid classical width")
    let n : Shape := ⟨qubits, cbits⟩
    let ops ← region src n
    count := count + 1
    let out ← optimizeRegion cache n ops o
    if out == ops then dst.putStrLn "same"
    else
      let some rows := RegionCodec.checkedRewrite ops out |
        throw (IO.userError "region round-trip or measurement check failed")
      dst.putStrLn (String.intercalate "\n" (rows ++ ["."]))
    dst.flush
  throw (IO.userError "missing program output")

def optimizeFile (path : String) (dirs : Array String) (expand : Bool) (o : Options)
    (output : Option String := none) :
    IO (String × Report) := do
  let name := "tzap-lean-frontend" ++ (if System.Platform.isWindows then ".exe" else "")
  let child ← IO.Process.spawn {
    cmd := ((← IO.appDir) / name).toString
    args := #[path, if expand then "inline" else "keep", output.getD ""] ++ dirs
    stdin := .piped, stdout := .piped, stderr := .inherit }
  let result ← try process child.stdout child.stdin o
    catch e => do
      if (← child.tryWait).isNone then
        discard child.kill.toBaseIO
        discard child.wait
      throw e
  unless (← child.wait) == 0 do throw (IO.userError "OpenQASM frontend failed")
  return result

end TzapLean.Program
