import TzapLean.PhaseFoldPauli
import TzapLean.RandPass

/-! Programs with classical feedback. A source location is compiled once.
All invocations of a location, including loop iterations, share its code.
We compare the entire family of finite loop approximations. At cutoff,
discard the still-running branches, never pretend the loop has exited. -/
namespace TzapLean.Program

open Pauli
open scoped ENNReal
noncomputable section

abbrev State (n m : Nat) := CQState n m
abbrev Channel (n m : Nat) := State n m → State n m

/-- The dense quantum and classical registers of one basic block. -/
structure Shape where
  qubits : Nat
  bits : Nat

abbrev Kernel (k : Shape) :=
  Params → Effects k.qubits k.bits → Channel k.qubits k.bits

def semantics (k : Shape) (ops : List Op) : Kernel k :=
  fun v fx => run v fx ops

/-- A binding splits classical memory into the block's writable bits and
an unchanged remainder. Parameters can depend on the remainder. Reading
a written bit in a later expression therefore requires a new block.
Two independent spectator basis indices retain quantum coherence. -/
def applyLocal {σ : Type} (wires : List Qubit) (layout : Memory m ≃ Memory l × σ)
    (kernel : Kernel ⟨wires.length, l⟩) (params : σ → Params)
    (effects : σ → Effects wires.length l) : Channel n m := fun ρ w out inp =>
  let (written, rest) := layout w
  let localState : State wires.length l := fun u i j =>
    ρ (layout.symm (u, rest)) (extendB wires i out) (extendB wires j inp)
  kernel (params rest) (effects rest) localState written
    (restrict wires out) (restrict wires inp)

/-- Classical spectator bits cannot be overwritten by a block. Each output
block depends solely on inputs with the same spectator values. -/
theorem applyLocal_spectators {σ : Type} (wires : List Qubit)
    (layout : Memory m ≃ Memory l × σ) (kernel : Kernel ⟨wires.length, l⟩)
    (params : σ → Params) (effects : σ → Effects wires.length l)
    (ρ τ : State n m) (w : Memory m)
    (h : ∀ u, (layout u).2 = (layout w).2 → ρ u = τ u) :
    applyLocal wires layout kernel params effects ρ w =
      applyLocal wires layout kernel params effects τ w := by
  funext i j
  have eq : ∀ u : Memory l, ρ (layout.symm (u, (layout w).2)) =
      τ (layout.symm (u, (layout w).2)) := fun _ => h _ (by simp)
  simp only [applyLocal, eq]

/-- Give discarded outcomes private bits. Start those bits at zero and
sum their unnormalized output blocks to recover just the visible store. -/
def hideScratch (layout : Memory k ≃ Memory m × Memory l) (body : Channel n k) :
    Channel n m := fun ρ w =>
  let input : State n k := fun u =>
    if (layout u).2 = (fun _ => false) then ρ (layout u).1 else 0
  ∑ bits, body input (layout.symm (w, bits))

/-- Classical assignment pushes probability forward, summing overwritten values. -/
def assign (f : Memory m → Memory m) : Channel n m :=
  fun ρ w => ∑ u, if f u = w then ρ u else 0

theorem assign_comp (f g : Memory m → Memory m) (ρ : State n m) :
    assign g (assign f ρ) = assign (g ∘ f) ρ := by
  funext w
  have distribute (v : Memory m) :
      (if g v = w then ∑ u, if f u = v then ρ u else 0 else 0) =
      ∑ u, if f u = v then (if g v = w then ρ u else 0) else 0 := by
    by_cases h : g v = w <;> simp [h]
  simp only [assign, distribute]
  rw [Finset.sum_comm]
  simp

def selectMem (p : Memory m → Bool) (b : Bool) : Channel n m :=
  fun ρ w => if p w = b then ρ w else 0

def branch (p : Memory m → Bool) (yes no : Channel n m) : Channel n m :=
  fun ρ => yes (selectMem p true ρ) + no (selectMem p false ρ)

/-- The OpenQASM 2 equality test reads all bits, least significant first. -/
def equals (bits : List (Fin m)) (value : Nat) (w : Memory m) : Bool :=
  bits.foldr (fun i acc => (if w i then 1 else 0) + 2 * acc) 0 == value

structure Cont (n m : Nat) where
  next : Channel n m
  onBreak : Channel n m
  onContinue : Channel n m
  onReturn : Channel n m
  onEnd : Channel n m

abbrev Transformer (n m : Nat) := Cont n m → Channel n m

def whileApprox (test : Memory m → Bool) (body : Transformer n m) (k : Cont n m) :
    Nat → Channel n m
  | 0 => branch test (fun _ => 0) k.next
  | fuel+1 =>
    let rest := whileApprox test body k fuel
    branch test (body { k with next := rest, onBreak := k.next, onContinue := rest }) k.next

def forEach (body : Transformer n m) (k : Cont n m) :
    List (Memory m → Memory m) → Channel n m
  | [] => k.next
  | bind :: bs =>
    let rest := forEach body k bs
    body { k with next := rest, onBreak := k.next, onContinue := rest } ∘ assign bind

/-- Both fallthrough and continue enter the remaining iterations through
this channel. Rebinding the counter erases a write to its previous value
when the next binding overwrites it, for any incoming joint state. -/
theorem forEach_rebind (body : Transformer n m) (k : Cont n m)
    (bind update : Memory m → Memory m) (bs : List (Memory m → Memory m))
    (h : ∀ w, bind (update w) = bind w) (ρ : State n m) :
    forEach body k (bind :: bs) (assign update ρ) =
    forEach body k (bind :: bs) ρ := by
  have eq : bind ∘ update = bind := funext h
  simp only [forEach, Function.comp_apply, assign_comp, eq]

variable {ι : Type} {width : ι → Shape}

/-- A location's binding selects its qubits and actual parameter values.
It has access only to the local channel, never to the optimized syntax.
Use applyLocal for a concrete register binding. -/
inductive Stmt (width : ι → Shape) (n m : Nat) where
  | skip
  | barrier
  | region (i : ι) (bind : Kernel (width i) → Channel n m)
  | gate (g : Gate)
  | write (f : Memory m → Memory m)
  | external (effect : Channel n m)
  | seq (first second : Stmt width n m)
  | ite (test : Memory m → Bool) (yes no : Stmt width n m)
  | loop (test : Memory m → Bool) (body : Stmt width n m)
  | forIn (bindings : List (Memory m → Memory m)) (body : Stmt width n m)
  | call (body : Stmt width n m)
  | breakLoop | continueLoop | ret | halt

/-- A switch dispatches to its first matching group. As with an if,
the selector is read before the selected block can modify memory. -/
def Stmt.switch (selector : Memory m → Int)
    (cases : List (List Int × Stmt width n m)) (fallback : Stmt width n m) :
    Stmt width n m :=
  cases.foldr (fun pair rest =>
    .ite (fun w => pair.1.contains (selector w)) pair.2 rest) fallback

/-- In OpenQASM 2 a register guard applies to the whole operation. -/
def Stmt.guarded (bits : List (Fin m)) (value : Nat) (body : Stmt width n m) :
    Stmt width n m :=
  .ite (equals bits value) body .skip

abbrev Library (width : ι → Shape) := (i : ι) → Kernel (width i)

def interp (lib : Library width) (fuel : Nat) : Stmt width n m → Transformer n m
  | .skip | .barrier => fun k => k.next
  | .region i bind => fun k => k.next ∘ bind (lib i)
  | .gate g => fun k => k.next ∘ step g
  | .write f => fun k => k.next ∘ assign f
  | .external effect => fun k => k.next ∘ effect
  | .seq s t => fun k => interp lib fuel s { k with next := interp lib fuel t k }
  | .ite test s t => fun k => branch test (interp lib fuel s k) (interp lib fuel t k)
  | .loop test body => fun k => whileApprox test (interp lib fuel body) k fuel
  | .forIn bs body => fun k => forEach (interp lib fuel body) k bs
  | .call body => fun k => interp lib fuel body { k with onReturn := k.next }
  | .breakLoop => fun k => k.onBreak
  | .continueLoop => fun k => k.onContinue
  | .ret => fun k => k.onReturn
  | .halt => fun k => k.onEnd

def execute (lib : Library width) (s : Stmt width n m) (fuel : Nat) : Channel n m :=
  interp lib fuel s ⟨id, id, id, id, id⟩

def link (width : ι → Shape) (code : ι → List Op) : Library width :=
  fun i => semantics (width i) (code i)

/-- Substitution under arbitrary classical control, including nonterminating
loops. This implies equality after any common limit of the approximations. -/
theorem replace_regions (s : Stmt width n m) {before after : ι → List Op}
    (h : ∀ i v (fx : Effects (width i).qubits (width i).bits), run v fx (after i) = run v fx (before i)) :
    execute (link width after) s = execute (link width before) s := by
  have he : link width after = link width before := by
    funext i v fx
    exact h i v fx
  rw [he]

theorem phaseFoldPauli_correct (s : Stmt width n m) (code : ι → List Op) :
    execute (link width (fun i => fold (width i).qubits (code i))) s =
    execute (link width code) s :=
  replace_regions s (fun i v fx => fold_correct v fx (code i))

/-- Bridge from existing checked circuit passes to a subinterval of an
open region with arbitrary preceding and following parameterized operations. -/
theorem native_window {a b : Circuit k l} (h : a.Equivalent b) (pre post : List Op) :
    semantics ⟨k,l⟩ (pre ++ a.raw.gates.map Op.gate ++ post) =
    semantics ⟨k,l⟩ (pre ++ b.raw.gates.map Op.gate ++ post) := by
  funext v fx ρ
  simp only [semantics, run_append, run_gates, h _]

theorem pass_window (p : Pass) (c : Circuit k l) (pre post : List Op) :
    semantics ⟨k,l⟩ (pre ++ (p.run c).raw.gates.map Op.gate ++ post) =
    semantics ⟨k,l⟩ (pre ++ c.raw.gates.map Op.gate ++ post) :=
  native_window (p.correct c) pre post

/-- A sampled native rewrite can occur inside any enclosing semantics
that uses the channel, including a loop with unbounded visits. -/
theorem randomized_window {α : Type} (p : RandPass) (c : Circuit k l)
    (pre post : List Op) (context : Kernel ⟨k,l⟩ → α) :
    (p.dist c).toOuterMeasure {s |
      context (semantics ⟨k,l⟩ (pre ++ (p.run c s).raw.gates.map Op.gate ++ post)) ≠
      context (semantics ⟨k,l⟩ (pre ++ c.raw.gates.map Op.gate ++ post))} ≤ p.error c := by
  refine le_trans (MeasureTheory.measure_mono ?_) (p.correct c)
  intro s h he
  exact h (congrArg context (native_window he pre post))

/-- Union bound over static compilation sites. No independence between
sites is needed. Each site must satisfy its own marginal error bound. -/
theorem program_error [Fintype ι] (s : Stmt width n m) {Ω : Type} (μ : PMF Ω)
    (original : Library width) (compiled : Ω → Library width) (err : ι → ℝ≥0∞)
    (bound : ∀ i, μ.toOuterMeasure {ω | compiled ω i ≠ original i} ≤ err i) :
    μ.toOuterMeasure {ω | execute (compiled ω) s ≠ execute original s} ≤ ∑ i, err i := by
  calc
    _ ≤ μ.toOuterMeasure (⋃ i ∈ Finset.univ, {ω | compiled ω i ≠ original i}) := by
      apply MeasureTheory.measure_mono
      intro ω h
      by_contra hnone
      apply h
      have he : compiled ω = original := by
        funext i
        by_contra hne
        exact hnone (Set.mem_biUnion (Finset.mem_univ i) hne)
      rw [he]
    _ ≤ _ := le_trans (MeasureTheory.measure_biUnion_finset_le _ _)
      (Finset.sum_le_sum fun i _ => bound i)

end
end TzapLean.Program
