import TzapLean.Program
import TzapLean.Optimize

/-! Lift existing native passes to programs. Partition again after every
pass because folding can expose a new native interval. -/
namespace TzapLean.Program
open Pauli

inductive Chunk where
  | native (gs : List Gate)
  | other (op : Op)
  deriving DecidableEq, Repr

def Chunk.ops : Chunk → List Op
  | .native gs => gs.map Op.gate
  | .other op => [op]

private def prepend : Op → List Chunk → List Chunk
  | .gate g, .native gs :: tail => .native (g :: gs) :: tail
  | .gate g, rest => .native [g] :: rest
  | op, rest => .other op :: rest

def split (ops : List Op) : List Chunk := ops.foldr prepend []

theorem rebuild (ops : List Op) : (split ops).flatMap Chunk.ops = ops := by
  induction ops with
  | nil => rfl
  | cons op ops ih =>
    change (prepend op (split ops)).flatMap Chunk.ops = op :: ops
    generalize split ops = xs at *
    cases xs with
    | nil => cases op <;> simp_all [prepend, Chunk.ops]
    | cons x xs => cases op <;> cases x <;> simp_all [prepend, Chunk.ops]

structure RegionPass where
  run : Shape → List Op → List Op
  correct : ∀ n ops, semantics n (run n ops) = semantics n ops

def pauliPass : RegionPass where
  run k := Pauli.fold k.qubits
  correct n ops := by funext v fx; exact fold_correct v fx ops

def onNative (p : Pass) (n : Shape) : Chunk → List Op
  | .native gs => (runPassRaw p (.ofGates n.qubits n.bits gs)).gates.map Op.gate
  | .other op => [op]

theorem onNative_correct (p : Pass) (n : Shape) (xs : List Chunk) :
    semantics n (xs.flatMap (onNative p n)) = semantics n (xs.flatMap Chunk.ops) := by
  funext v fx ρ
  induction xs generalizing ρ with
  | nil => rfl
  | cons x xs ih =>
    simp only [semantics, List.flatMap_cons, run_append] at *
    rw [ih]
    cases x with
    | other => rfl
    | native gs =>
      simp only [onNative, Chunk.ops, run_gates, runPassRaw]
      split
      · rename_i hw
        exact congrArg (run v fx (xs.flatMap Chunk.ops)) (p.correct (Circuit.of (.ofGates n.qubits n.bits gs) hw) ρ)
      · rfl

def liftPass (p : Pass) : RegionPass where
  run n ops := (split ops).flatMap (onNative p n)
  correct n ops := by rw [onNative_correct, rebuild]

def sweep (ps : List RegionPass) (n : Shape) (ops : List Op) : List Op :=
  ps.foldl (fun xs p => p.run n xs) ops

theorem sweep_correct (ps : List RegionPass) (n : Shape) (ops : List Op) :
    semantics n (sweep ps n ops) = semantics n ops := by
  induction ps generalizing ops with
  | nil => rfl
  | cons p ps ih => exact (ih (p.run n ops)).trans (p.correct n ops)

def repeatSweep (ps : List RegionPass) (n : Shape) : Nat → List Op → List Op
  | 0, ops => ops
  | fuel+1, ops =>
    let next := sweep ps n ops
    if next.length < ops.length then repeatSweep ps n fuel next else next

theorem repeat_correct (ps : List RegionPass) (n : Shape) (fuel : Nat) (ops : List Op) :
    semantics n (repeatSweep ps n fuel ops) = semantics n ops := by
  induction fuel generalizing ops with
  | zero => rfl
  | succ fuel ih =>
    simp only [repeatSweep]
    split
    · exact (ih _).trans (sweep_correct ps n ops)
    · exact sweep_correct ps n ops

theorem optimize_correct {ι : Type} {width : ι → Shape} (s : Stmt width n m)
    (code : ι → List Op) (ps : ι → List RegionPass) (rounds : ι → Nat) :
    execute (link width (fun i => repeatSweep (ps i) (width i) (rounds i) (code i))) s =
      execute (link width code) s := by
  apply replace_regions
  intro i v fx
  exact congrFun (congrFun (repeat_correct (ps i) (width i) (rounds i) (code i)) v) fx

/-- Use the existing sampled circuit pipeline at each static site. Any
joint source of seeds with the specified marginals suffices. The bound
covers all input states, parameter values and loop fuel at once. -/
theorem pipeline_error {ι : Type} [Fintype ι] {width : ι → Shape}
    (s : Stmt width n m) (p : ι → RandPass) (c : (i : ι) → Circuit (width i).qubits (width i).bits)
    (pre post : ι → List Op) {Ω : Type} (μ : PMF Ω)
    (draw : (i : ι) → Ω → (p i).Seed (c i))
    (marginal : ∀ i, μ.map (draw i) = (p i).dist (c i)) :
    μ.toOuterMeasure {ω |
      execute (link width fun i => pre i ++
        ((p i).run (c i) (draw i ω)).raw.gates.map Op.gate ++ post i) s ≠
      execute (link width fun i => pre i ++ (c i).raw.gates.map Op.gate ++ post i) s}
      ≤ ∑ i, (p i).error (c i) := by
  apply program_error s μ
  intro i
  have h := randomized_window (p i) (c i) (pre i) (post i) id
  rw [← marginal i, PMF.toOuterMeasure_map_apply] at h
  exact h

end TzapLean.Program
