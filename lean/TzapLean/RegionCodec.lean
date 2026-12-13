import TzapLean.PhaseFoldPauli

/-! The internal wire format has no user-supplied strings. A variable or
opaque operation is an index into the original region. Angle expressions
are postfix so decoding uses a single left-to-right scan. -/
namespace TzapLean.RegionCodec
open Pauli

private def fraction (n d : String) : Option ℚ := do
  let den ← d.toNat?
  guard (den > 0)
  return (← n.toInt?) / (den : ℚ)

private def push (stack : List Angle) (tok : String) : Option (List Angle) := do
  match tok.splitOn ":" with
  | ["p", n, d] => return .pi (← fraction n d) :: stack
  | ["r", n, d] => return .rad (← fraction n d) :: stack
  | ["v", i] =>
    guard i.toNat?.isSome
    return .param i :: stack
  | ["neg"] =>
    let a :: rest := stack | none
    return .neg a :: rest
  | ["add"] =>
    let b :: a :: rest := stack | none
    return .add a b :: rest
  | _ => none

def decode (row : String) : Option Op := do
  match row.splitOn " " with
  | ["fixed", i] => return .fixed (← i.toNat?)
  | ["rz", q, n, d] => return .gate (.rz (← fraction n d) (← q.toNat?))
  | "rot" :: axis :: wire :: tokens =>
    let [a] ← tokens.foldlM push [] | none
    let q ← wire.toNat?
    match axis with
    | "x" => return .rotation (.x q) a
    | "y" => return .rotation (.y q) a
    | "z" => return .rotation (.z q) a
    | _ => none
  | [name, i] =>
    let q ← i.toNat?
    return .gate (← match name with
      | "h" => some (.h q) | "x" => some (.x q) | "z" => some (.z q)
      | "s" => some (.s q) | "sdg" => some (.sdg q)
      | "t" => some (.t q) | "tdg" => some (.tdg q)
      | _ => none)
  | ["measure", q, c] => return .gate (.measure (← q.toNat?) (← c.toNat?))
  | ["cx", a, b] => return .gate (.cnot (← a.toNat?) (← b.toNat?))
  | ["cz", a, b] => return .gate (.cz (← a.toNat?) (← b.toNat?))
  | ["ccx", a, b, c] => return .gate (.ccx (← a.toNat?) (← b.toNat?) (← c.toNat?))
  | ["ccz", a, b, c] => return .gate (.ccz (← a.toNat?) (← b.toNat?) (← c.toNat?))
  | _ => none

private def tokens : Angle → List String → List String
  | .pi a, tail => s!"p:{a.num}:{a.den}" :: tail
  | .rad a, tail => s!"r:{a.num}:{a.den}" :: tail
  | .param i, tail => s!"v:{i}" :: tail
  | .neg a, tail => tokens a ("neg" :: tail)
  | .add a b, tail => tokens a (tokens b ("add" :: tail))

def encode : Op → String
  | .fixed i => s!"fixed {i}"
  | .gate (.rz a q) => s!"rz {q} {a.num} {a.den}"
  | .gate (.measure q c) => s!"measure {q} {c}"
  | .gate g => String.intercalate " " (g.kind.qasmName :: g.qubitsOf.map toString)
  | .rotation p a =>
    let axis := match p with
      | .x i => s!"x {i}" | .y i => s!"y {i}" | .z i => s!"z {i}"
    s!"rot {axis} {String.intercalate " " (tokens a [])}"

def checked (ops : List Op) : Option (List String) :=
  let rows := ops.map encode
  if rows.mapM decode = some ops then some rows else none

theorem checked_sound {ops rows} (h : checked ops = some rows) :
    rows.mapM decode = some ops := by
  unfold checked at h
  dsimp only at h
  split at h
  · cases h; assumption
  · contradiction

/-- The sequence includes overwritten destinations. Equality of the final
store alone would not ensure preservation of each intermediate readout. -/
def readouts (ops : List Op) : List (Qubit × CBit) :=
  ops.filterMap fun op => match op with
    | .gate (.measure q c) => some (q,c)
    | _ => none

def checkedRewrite (before after : List Op) : Option (List String) :=
  if readouts after = readouts before then checked after else none

theorem checkedRewrite_sound {before after rows}
    (h : checkedRewrite before after = some rows) :
    rows.mapM decode = some after ∧ readouts after = readouts before := by
  unfold checkedRewrite at h
  split at h
  · exact ⟨checked_sound h, by assumption⟩
  · contradiction

end TzapLean.RegionCodec
