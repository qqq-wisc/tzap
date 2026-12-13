import TzapLean.PauliAlgebra
import TzapLean.Pass

/-! Verified Pauli folding. Search a bounded interval for a matching
generator. Only the exact signed intertwining check can authorize a fold. -/
namespace TzapLean.Pauli

inductive Op where
  | gate (g : Gate)
  | rotation (axis : Axis) (a : Angle)
  | fixed (id : Nat)
  deriving DecidableEq, Repr, Inhabited

abbrev Effects (n m : Nat) := Nat → CQState n m → CQState n m

noncomputable def act (v : Params) (fx : Effects n m) (op : Op) (ρ : CQState n m) :
    CQState n m :=
  match op with
  | .gate g => step g ρ
  | .rotation p a => fun w => conj (rot (p.mat n) (a.eval v)) (ρ w)
  | .fixed i => fx i ρ

noncomputable def run (v : Params) (fx : Effects n m) : List Op → CQState n m → CQState n m
  | [], ρ => ρ
  | op :: ops, ρ => run v fx ops (act v fx op ρ)

theorem run_append (v : Params) (fx : Effects n m) (xs ys : List Op) (ρ : CQState n m) :
    run v fx (xs ++ ys) ρ = run v fx ys (run v fx xs ρ) := by
  induction xs generalizing ρ <;> simp [run, *]

@[simp] theorem run_gates (v : Params) (fx : Effects n m) (gs : List Gate) (ρ : CQState n m) :
    run v fx (gs.map Op.gate) ρ = denote gs ρ := by
  induction gs generalizing ρ <;> simp [run, act, *]

def view (n : Nat) : Op → Option (Axis × Angle)
  | .gate g => do
    let (a,q) ← rotAngle g
    if q < n then some (.z q, .pi a) else none
  | .rotation p a => some (p,a)
  | .fixed _ => none

theorem view_sound (v : Params) (fx : Effects n m) {op p a}
    (h : view n op = some (p,a)) (ρ : CQState n m) :
    act v fx op ρ = act v fx (.rotation p a) ρ := by
  cases op with
  | fixed => contradiction
  | rotation => simp [view] at h; obtain ⟨rfl, rfl⟩ := h; rfl
  | gate g =>
    cases e : rotAngle g with
    | none => simp [view, e] at h
    | some pair =>
      obtain ⟨r, q⟩ := pair
      by_cases hq : q < n
      · simp [view, e, hq] at h
        obtain ⟨rfl, rfl⟩ := h
        have he := equivalent_rot_rz e ρ
        simpa [act, Angle.eval, rot_z n q r hq, step_of_isUnitary (g := .rz r q) rfl] using he
      · simp [view, e, hq] at h

/-- Reuse the verified exact Clifford+T emitter for rational Z phases. -/
def pack (n : Nat) (p : Axis) (a : Angle) : List Op :=
  if a = .pi 0 then [] else
    match p, a with
    | .z q, .pi r =>
      if q < n then
        let gs := emitRotation q r
        if gs.length ≤ 1 then gs.map Op.gate else [.gate (.rz r q)]
      else [.rotation p a]
    | _, _ => [.rotation p a]

theorem pack_sound (v : Params) (fx : Effects n m) (p : Axis) (a : Angle) (ρ : CQState n m) :
    run v fx (pack n p a) ρ = act v fx (.rotation p a) ρ := by
  unfold pack
  split
  · subst a; simp [run, act, Angle.eval, conj_one]
  · split
    · rename_i q r _
      split
      · rename_i hq
        have he := equivalent_emitRotation (g := .rz r q) (a := r) (q := q) rfl ρ
        dsimp only
        split
        · rw [run_gates, he]
          simp [act, Angle.eval, rot_z n q r hq, step_of_isUnitary (g := .rz r q) rfl]
        · simp [run, act, Angle.eval, rot_z n q r hq, step_of_isUnitary (g := .rz r q) rfl]
      · rfl
    · rfl

def pair (n : Nat) (p : Axis) (a : Angle) (mid : List Gate) (q : Axis) (b : Angle)
    (flip : Bool) : Option (List Op) :=
  if (∀ g ∈ mid, g.isUnitary = true) ∧
      check n (q.word ++ q.word) [] false ∧ check n (p.word ++ mid) (mid ++ q.word) flip then
    some (mid.map Op.gate ++ pack n q (b.combine (if flip then a.rev else a)))
  else none

theorem pair_sound (v : Params) (fx : Effects n m) {p a mid q b flip ops}
    (h : pair n p a mid q b flip = some ops) (ρ : CQState n m) :
    run v fx ops ρ = act v fx (.rotation q b)
      (denote mid (act v fx (.rotation p a) ρ)) := by
  unfold pair at h
  split at h
  · rename_i hc
    obtain ⟨hu, hq, ht⟩ := hc
    have sq : q.mat n * q.mat n = 1 := by
      simpa only [Axis.mat, unitary_append, unitary_nil, Bool.false_eq_true, ↓reduceIte]
        using check_sound hq
    have hop := check_sound ht
    rw [unitary_append, unitary_append] at hop
    have ht' := transport (p.mat n) (q.mat n) (unitary n mid) flip hop (a.eval v)
    have ev : (if flip then a.rev else a).eval v =
        if flip then -a.eval v else a.eval v := by cases flip <;> simp
    cases h
    rw [run_append, run_gates, pack_sound, denote_eq_conj_unitary mid hu,
      denote_eq_conj_unitary mid hu]
    simp only [act, Angle.eval_combine, ev, ← rot_add sq, ← conj_mul,
      ht', Matrix.mul_assoc]
  · contradiction

def attempt (n : Nat) (p : Axis) (a : Angle) (mid : List Gate) (next : Op) : Option (List Op) :=
  match view n next with
  | none => none
  | some (q,b) => match pair n p a mid q b false with
    | some xs => some xs
    | none => pair n p a mid q b true

theorem attempt_sound (v : Params) (fx : Effects n m) {p a mid next ops}
    (h : attempt n p a mid next = some ops) (ρ : CQState n m) :
    run v fx ops ρ = act v fx next (denote mid (act v fx (.rotation p a) ρ)) := by
  unfold attempt at h
  split at h
  · contradiction
  · rename_i q b hv
    rw [view_sound v fx hv]
    split at h
    · rename_i xs he; cases h; exact pair_sound v fx he ρ
    · exact pair_sound v fx h ρ

/-- A rotation can pass a second parameterized rotation if their
generators commute. Neither angle has to be known at compile time. -/
theorem rotations_commute (v : Params) (fx : Effects n m) (p q : Axis) (a b : Angle)
    (h : check n (p.word ++ q.word) (q.word ++ p.word) false) (ρ : CQState n m) :
    act v fx (.rotation q b) (act v fx (.rotation p a) ρ) =
    act v fx (.rotation p a) (act v fx (.rotation q b) ρ) := by
  have he : q.mat n * p.mat n = p.mat n * q.mat n := by
    simpa [Axis.mat, unitary_append] using check_sound h
  have hr : rot (q.mat n) (b.eval v) * p.mat n = p.mat n * rot (q.mat n) (b.eval v) := by
    simp [rot, Matrix.mul_add, Matrix.add_mul, he]
  have ht := transport (p.mat n) (p.mat n) (rot (q.mat n) (b.eval v)) false hr (a.eval v)
  funext w
  simp only [act, ← conj_mul, ht]
  rfl

/-- Spectral projectors of Z. Commuting with Z suffices for *both*
outcomes, including when the destination overwrites a live bit. -/
private theorem z_projector (q : Nat) (hq : q < n) (b : Bool) :
    proj n q b = (2⁻¹ : ℂ) • ((1 : Density n) +
      (if b then -(Axis.z q).mat n else (Axis.z q).mat n)) := by
  simp only [Axis.mat, Axis.word, unitary_cons, unitary_nil, Matrix.one_mul,
    gateUnitary, ep_one, embed1_diag2_eq_phaseMatrix _ _ q hq]
  funext i j
  by_cases h : i = j
  · subst i; cases b <;> cases hb : j.get q <;>
      norm_num [proj, phaseMatrix, Matrix.one_apply, hb]
  · cases b <;> simp [proj, phaseMatrix, h]

def crosses (n : Nat) (p : Axis) : Gate → Bool
  | .measure q _ => decide (q < n) &&
    check n (p.word ++ [.z q]) ([.z q] ++ p.word) false
  | _ => false

theorem crosses_sound (v : Params) (fx : Effects n m) (p : Axis) (a : Angle) (g : Gate)
    (h : crosses n p g) (ρ : CQState n m) :
    act v fx (.gate g) (act v fx (.rotation p a) ρ) =
    act v fx (.rotation p a) (act v fx (.gate g) ρ) := by
  cases g <;> try contradiction
  rename_i q c
  simp only [crosses, Bool.and_eq_true, decide_eq_true_eq] at h
  have hz : (Axis.z q).mat n * p.mat n = p.mat n * (Axis.z q).mat n := by
    simpa only [Axis.mat, Axis.word, unitary_append, Bool.false_eq_true, ↓reduceIte]
      using check_sound h.2
  have hc : ∀ b, proj n q b * rot (p.mat n) (a.eval v) =
      rot (p.mat n) (a.eval v) * proj n q b := by
    intro b
    have hp : proj n q b * p.mat n = p.mat n * proj n q b := by
      rw [z_projector q h.1]
      cases b <;> simp [Matrix.mul_add, Matrix.add_mul, hz]
    exact transport _ _ _ false hp _
  simp only [act]
  funext w
  by_cases hbit : c < m
  · rw [step_measure_of_lt _ _ hbit, step_measure_of_lt _ _ hbit]
    simp only [← conj_add, conj_comm (hc _)]
  · rw [step_measure_of_ge _ _ hbit, step_measure_of_ge _ _ hbit, conj_sum]
    exact Finset.sum_congr rfl fun b _ => conj_comm (hc b) _

/-- At a measurement the preceding unitary interval must return the
generator to the same axis. This includes gates on disjoint wires. -/
private def preservesAxis (n : Nat) (p : Axis) (mid : List Gate) : Bool :=
  mid.isEmpty || ((mid.all Gate.isUnitary) && check n (p.word ++ mid) (mid ++ p.word) false)

private theorem preservesAxis_sound (v : Params) (fx : Effects n m) (p : Axis) (a : Angle)
    (mid : List Gate) (h : preservesAxis n p mid) (ρ : CQState n m) :
    denote mid (act v fx (.rotation p a) ρ) =
    act v fx (.rotation p a) (denote mid ρ) := by
  simp only [preservesAxis, Bool.or_eq_true, Bool.and_eq_true, List.isEmpty_iff,
    List.all_eq_true] at h
  rcases h with rfl | ⟨hu, hc⟩
  · simp [denote_nil]
  have ht : unitary n mid * p.mat n = p.mat n * unitary n mid := by
    simpa [Axis.mat, unitary_append] using check_sound hc
  have hr := transport (p.mat n) (p.mat n) (unitary n mid) false ht (a.eval v)
  funext w
  simp only [denote_eq_conj_unitary mid hu, act, ← conj_mul, hr]
  rfl

def seek (n : Nat) (p : Axis) (a : Angle) (mid : List Gate) : Nat → List Op → Option (List Op)
  | 0, _ | _, [] => none
  | fuel+1, op :: rest =>
    match attempt n p a mid op with
    | some out => some (out ++ rest)
    | none => match op with
      | .gate g =>
        if g.isUnitary then seek n p a (mid ++ [g]) fuel rest
        else if crosses n p g ∧ preservesAxis n p mid then
          (seek n p a [] fuel rest).map (fun ys => mid.map Op.gate ++ op :: ys)
        else none
      | .rotation q _ =>
        if mid = [] ∧ check n (p.word ++ q.word) (q.word ++ p.word) false then
          (seek n p a [] fuel rest).map (op :: ·)
        else none
      | .fixed _ => none

theorem seek_sound (v : Params) (fx : Effects n m) {p a mid fuel ops out}
    (h : seek n p a mid fuel ops = some out) (ρ : CQState n m) :
    run v fx out ρ = run v fx ops (denote mid (act v fx (.rotation p a) ρ)) := by
  induction fuel generalizing mid ops out ρ with
  | zero => contradiction
  | succ fuel ih =>
    cases ops with
    | nil => contradiction
    | cons op ops =>
      cases he : attempt n p a mid op with
      | some xs =>
        have hout : xs ++ ops = out := by
          cases op <;> simpa [seek, he] using h
        subst out
        rw [run_append, attempt_sound v fx he, run]
      | none =>
        cases op with
        | gate g =>
          simp only [seek, he] at h
          split at h
          · simpa [denote_append, run, act] using ih h ρ
          · split at h
            · rename_i hc
              obtain ⟨ys, hys, rfl⟩ := Option.map_eq_some_iff.mp h
              rw [run_append, run_gates, preservesAxis_sound v fx p a mid hc.2]
              simp only [run, ih hys, denote_nil, crosses_sound v fx p a g hc.1]
            · contradiction
        | rotation q b =>
          simp only [seek, he] at h
          split at h
          · rename_i hc
            obtain ⟨rfl, hcheck⟩ := hc
            obtain ⟨ys, hys, rfl⟩ := Option.map_eq_some_iff.mp h
            simp only [run, ih hys, denote_nil, rotations_commute v fx p q a b hcheck]
          · contradiction
        | fixed => simp [seek, he] at h

def insert (n : Nat) (op : Op) (ops : List Op) : List Op :=
  match view n op with
  | none => op :: ops
  | some (p,a) => (seek n p a [] 8 ops).getD (op :: ops)

def fold (n : Nat) (ops : List Op) : List Op := ops.foldr (insert n) []

theorem fold_correct (v : Params) (fx : Effects n m) (ops : List Op) :
    run v fx (fold n ops) = run v fx ops := by
  induction ops with
  | nil => rfl
  | cons op ops ih =>
    funext ρ
    change run v fx (insert n op (fold n ops)) ρ = run v fx ops (act v fx op ρ)
    unfold insert
    split
    · rw [run, ih]
    · rename_i p a hv
      cases hs : seek n p a [] 8 (fold n ops) with
      | none => simp only [Option.getD_none, run, ih]
      | some xs =>
        rw [Option.getD_some, seek_sound v fx hs, denote_nil, ih, view_sound v fx hv]

end TzapLean.Pauli

namespace TzapLean

namespace Pauli

def Op.asGate : Op → Option Gate
  | .gate g => some g
  | _ => none

def native? (xs : List Op) : Option (List Gate) := xs.mapM Op.asGate

theorem native_spec {xs : List Op} {gs : List Gate} (h : native? xs = some gs) :
    gs.map Op.gate = xs := by
  unfold native? at h
  induction xs generalizing gs with
  | nil => simp at h; subst gs; rfl
  | cons op xs ih =>
    cases op with
    | gate g =>
      cases hy : xs.mapM Op.asGate with
      | none => simp [List.mapM_cons, Op.asGate, hy] at h
      | some ys =>
        simp [List.mapM_cons, Op.asGate, hy] at h
        subst gs
        simp [ih hy]
    | _ => simp [List.mapM_cons, Op.asGate] at h

def checked (c : Circuit n m) : Circuit n m :=
  match native? (fold n (c.raw.gates.map Op.gate)) with
  | none => c
  | some gs =>
    if hw : (c.raw.withGates gs).Wf ∧ (c.raw.withGates gs).WellFormed then
      ⟨c.raw.withGates gs, c.numQubits_eq, c.numCbits_eq, hw.1⟩
    else c

theorem checked_correct (c : Circuit n m) : (checked c).Equivalent c := by
  unfold checked
  split
  · exact Equivalent.refl _ _ _
  · rename_i gs hg
    split
    · intro ρ
      have he := congrFun (fold_correct (fun _ => 0) (fun _ => id)
        (c.raw.gates.map Op.gate)) ρ
      rw [← native_spec hg, run_gates, run_gates] at he
      exact he
    · exact Equivalent.refl _ _ _

theorem structural (c : Circuit n m) (h : c.raw.WellFormed) :
    (checked c).raw.WellFormed := by
  unfold checked
  split
  · exact h
  · split
    · rename_i hw; exact hw.2
    · exact h

theorem flags (c : Circuit n m) (h : c.raw.FlagsOk) : (checked c).raw.FlagsOk := by
  unfold checked
  split
  · exact h
  · split
    · exact RawCircuit.flagsOk_withGates _ _
    · exact h

end Pauli

def PhaseFoldPauli : Pass where
  name := "PhaseFoldPauli"
  run := Pauli.checked
  correct := Pauli.checked_correct

end TzapLean
