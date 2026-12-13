import TzapLean.SuperOptProof
import TzapLean.PhaseFoldProof

/-! Exact certificates for transporting rotations through a circuit.
The two coefficients of a rotation are complex scalars. The only matrix
identities the executable needs to decide involve the Pauli words, never
the angles. In particular a minus sign on the generator is observable. -/
namespace TzapLean.Pauli

open ExactMat

inductive Axis where
  | x (q : Qubit)
  | y (q : Qubit)
  | z (q : Qubit)
  deriving DecidableEq, Repr, Inhabited

def Axis.word : Axis → List Gate
  | .x q => [.x q]
  | .y q => [.sdg q, .x q, .s q]
  | .z q => [.z q]

noncomputable def Axis.mat (n : Nat) (p : Axis) := unitary n p.word

/-- The phase of the comparison must be +1 or -1. Limit the local
support and Hadamard count before building a matrix. -/
def check (n : Nat) (a b : List Gate) (flip : Bool) : Bool :=
  let s := ((a ++ b).flatMap Gate.qubitsOf).eraseDups
  if s.length ≤ 3 ∧ (a ++ b).countP (fun g => g.kind == .h) ≤ 10 ∧
      s.Nodup ∧ (∀ q ∈ s, q < n) ∧
      (∀ g ∈ a, ∀ q ∈ g.qubitsOf, q ∈ s) ∧ (∀ g ∈ b, ∀ q ∈ g.qubitsOf, q ∈ s) ∧
      (∀ g ∈ localizeGates s a, g.Wf) ∧ (∀ g ∈ localizeGates s b, g.Wf) then
    match matrixOf s.length (localizeGates s a), matrixOf s.length (localizeGates s b) with
    | some A, some B => phaseMatch B.normalize A.normalize == some (if flip then 4 else 0)
    | _, _ => false
  else false

theorem check_sound {n : Nat} {a b : List Gate} {flip : Bool} (h : check n a b flip) :
    unitary n a = if flip then -(unitary n b) else unitary n b := by
  unfold check at h
  dsimp only at h
  split at h
  · rename_i hs
    obtain ⟨_, _, nd, hr, ha, hb, wa, wb⟩ := hs
    split at h
    · rename_i A B hA hB
      have eq := phaseMatch_sound (beq_iff_eq.mp h)
      rw [interp_normalize, interp_normalize, matrixOf_sound wa hA, matrixOf_sound wb hB] at eq
      rw [unitary_pad nd hr a ha, unitary_pad nd hr b hb, eq, pad_smul]
      cases flip
      · simp
      · simp [omega_pow]
    · contradiction
  · contradiction

/-- Angles in radians, including arbitrary real input parameters. -/
inductive Angle where
  | pi (r : ℚ)
  | rad (r : ℚ)
  | param (name : String)
  | neg (a : Angle)
  | add (a b : Angle)
  deriving DecidableEq, Repr, Inhabited

abbrev Params := String → ℝ

noncomputable def Angle.eval (v : Params) : Angle → ℝ
  | .pi a => Real.pi * a
  | .rad a => a
  | .param x => v x
  | .neg a => -a.eval v
  | .add a b => a.eval v + b.eval v

def Angle.rev : Angle → Angle
  | .pi a => .pi (-a)
  | .rad a => .rad (-a)
  | .neg a => a
  | a => .neg a

@[simp] theorem Angle.eval_rev (v : Params) (a : Angle) : a.rev.eval v = -a.eval v := by
  cases a <;> simp [rev, eval]

def Angle.combine (a b : Angle) : Angle :=
  if a.rev = b then .pi 0 else
    match a, b with
    | .pi x, .pi y => .pi (x+y)
    | .rad x, .rad y => .rad (x+y)
    | x, y => .add x y

@[simp] theorem Angle.eval_combine (v : Params) (a b : Angle) :
    (a.combine b).eval v = a.eval v + b.eval v := by
  unfold combine
  split
  · subst b; rw [eval_rev]; simp [eval]
  · cases a <;> cases b <;> simp [eval, mul_add]

noncomputable section
open Complex

def half (a : ℝ) := Complex.exp ((a : ℂ) / 2 * Complex.I)
def evenPart (a : ℝ) := (half (-a) + half a) / 2
def oddPart (a : ℝ) := (half (-a) - half a) / 2

/-- exp(-i a P/2) in the span of I and the Hermitian Pauli P. -/
def rot {n : Nat} (P : Density n) (a : ℝ) : Density n :=
  evenPart a • (1 : Density n) + oddPart a • P

theorem half_add (a b : ℝ) : half (a+b) = half a * half b := by
  simp [half, add_div, add_mul, Complex.exp_add]

theorem rot_add {n : Nat} {P : Density n} (hp : P * P = 1) (a b : ℝ) :
    rot P a * rot P b = rot P (a+b) := by
  have he : evenPart (a+b) = evenPart a * evenPart b + oddPart a * oddPart b := by
    simp only [evenPart, oddPart, neg_add, half_add]; ring
  have ho : oddPart (a+b) = evenPart a * oddPart b + oddPart a * evenPart b := by
    simp only [evenPart, oddPart, neg_add, half_add]; ring
  simp only [rot, he, ho, add_smul, Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul,
    Matrix.mul_smul, Matrix.one_mul, Matrix.mul_one, hp, smul_add, smul_smul, mul_comm (evenPart b) (evenPart a),
    mul_comm (evenPart b) (oddPart a), mul_comm (oddPart b) (evenPart a),
    mul_comm (oddPart b) (oddPart a)]
  abel

@[simp] theorem rot_zero {n : Nat} (P : Density n) : rot P 0 = 1 := by
  simp [rot, evenPart, oddPart, half, show (1+1 : ℂ)/2 = 1 by norm_num]

theorem transport {n : Nat} (P Q B : Density n) (flip : Bool)
    (h : B * P = if flip then -(Q * B) else Q * B) (a : ℝ) :
    B * rot P a = rot Q (if flip then -a else a) * B := by
  cases flip <;> simp only [Bool.false_eq_true, ↓reduceIte] at h ⊢
  · simp [rot, Matrix.mul_add, Matrix.add_mul, h]
  · have he : evenPart (-a) = evenPart a := by simp [evenPart, add_comm]
    have ho : oddPart (-a) = -oddPart a := by simp [oddPart]; ring
    simp [rot, Matrix.mul_add, Matrix.add_mul, h, he, ho]

theorem rot_z (n : Nat) (q : Qubit) (r : ℚ) (hq : q < n) :
    rot ((Axis.z q).mat n) (Real.pi * r) = gateUnitary n (.rz r q) := by
  have h₁ : half (Real.pi * r) = ep (r/2) := by
    simp [half, ep]; congr 1; ring
  have h₂ : half (-(Real.pi * r)) = ep (-r/2) := by
    simp [half, ep]; congr 1; ring
  simp only [rot, Axis.mat, Axis.word, unitary_cons, unitary_nil, Matrix.one_mul,
    gateUnitary, evenPart, oddPart, h₁, h₂, ep_one]
  rw [embed1_diag2_eq_phaseMatrix _ _ q hq, embed1_diag2_eq_phaseMatrix _ _ q hq]
  funext o i
  by_cases h : o = i
  · subst o; cases hb : i.get q <;> simp [phaseMatrix, hb] <;> ring
  · simp [phaseMatrix, h]

end
end TzapLean.Pauli
