import TzapLean.ProgramIO

namespace TzapLean.ProgramTests
open Pauli Program

private def a : Angle := .param "1"
private def b : Angle := .param "2"
private def z : Op := .rotation (.z 0) a
private def x : Op := .rotation (.x 0) a
private def y : Op := .rotation (.y 0) a
private def invz : Op := .rotation (.z 0) a.rev
private def spectator : Op := .rotation (.y 1) b

-- Signs, axis changes and entangling gates.
#guard Pauli.fold 1 [z, .gate (.x 0), z] == [.gate (.x 0)]
#guard Pauli.fold 1 [z, .gate (.h 0), .rotation (.x 0) a.rev] == [.gate (.h 0)]
#guard Pauli.fold 1 [x, .gate (.s 0), .rotation (.y 0) a.rev] == [.gate (.s 0)]
#guard Pauli.fold 1 [y, .gate (.h 0), y] == [.gate (.h 0)]
#guard Pauli.fold 2 [z, spectator, invz] == [spectator]
#guard Pauli.fold 2 [z, x, invz] == [z, x, invz]
#guard Pauli.fold 2 [z, .gate (.cnot 0 1), invz] == [.gate (.cnot 0 1)]
#guard Pauli.fold 2 [z, .gate (.cnot 1 0), invz] == [z, .gate (.cnot 1 0), invz]
#guard Pauli.fold 1 [z, .fixed 9, invz] == [z, .fixed 9, invz]
#guard Pauli.fold 1 [z, .gate (.reset 0), invz] == [z, .gate (.reset 0), invz]
#guard Pauli.fold 1 [z, .gate (.measure 0 0), invz] == [.gate (.measure 0 0)]
#guard Pauli.fold 2 [z, .gate (.cnot 0 1), .gate (.measure 0 0), invz] ==
  [.gate (.cnot 0 1), .gate (.measure 0 0)]
#guard Pauli.fold 1 [z, .gate (.h 0), .gate (.measure 0 0), invz] ==
  [z, .gate (.h 0), .gate (.measure 0 0), invz]
#guard Pauli.fold 1 [x, .gate (.measure 0 0), x] == [x, .gate (.measure 0 0), x]
#guard Pauli.fold 2 [x, .gate (.measure 1 0), .rotation (.x 0) a.rev] ==
  [.gate (.measure 1 0)]
#guard Pauli.fold 1 [.gate (.rz (1/12) 0), .gate (.rz (1/6) 0)] == [.gate (.t 0)]
#guard Pauli.fold 1 [.rotation (.x 0) (.rad (1/10)), .rotation (.x 0) (.rad (-1/10))] == []
#guard repeatSweep [pauliPass, liftPass CancelGates] ⟨1,0⟩ 3
  [.gate (.h 0), z, invz, .gate (.h 0), .fixed 3, x] == [.fixed 3, x]

#guard (RegionCodec.checked [z, invz, x, y, .rotation (.z 0) (.add (.pi (-1/3)) (.neg b)),
    .gate (.measure 1 3), .gate (.rz (7/8) 1), .fixed 0, .gate (.ccz 0 1 2)]).isSome
#guard ["rz 1 3 0", "rot x 0 p:0:0", "rot y 0 v:0 v:1", "rot z 0 add",
    "rot z 0 v:x", "rot z 0 neg", "measure 0", "fixed -1", "cx 0"].all
    fun row => (RegionCodec.decode row).isNone

private def read0 : Op := .gate (.measure 0 0)
private def read1 : Op := .gate (.measure 0 1)
#guard (RegionCodec.checkedRewrite [z, read1, read0, read1, invz]
    [read1, read0, read1]).isSome
#guard (RegionCodec.checkedRewrite [read1, read0] [read0, read1]).isNone
#guard (RegionCodec.checkedRewrite [read1, read1] [read1]).isNone
#guard (RegionCodec.checkedRewrite [read1] [.gate (.measure 1 1)]).isNone

-- Classical bit 0 has weight 1, even when it is the last bit printed.
#guard equals [0,1,2] 5 (fun i : Fin 3 => i != 1)
#guard !equals [0,1,2] 1 (fun i : Fin 3 => i == 2)

noncomputable section
private abbrev Block := Stmt (fun _ : Unit => ⟨1,1⟩) 2 1
private def site : Block := .region () (fun k =>
  applyLocal [0] (Equiv.prodPUnit (Memory 1)).symm k (fun _ => fun _ => 0) (fun _ _ => id))
private def feedback : Block :=
  .seq (.gate (.measure 1 0))
    (.loop (· 0) (.ite (· 0) (.seq site (.gate (.reset 1))) .breakLoop))

example (code : Unit → List Op) :
    execute (link (fun _ => ⟨1,1⟩) (fun i => Pauli.fold 1 (code i))) feedback =
    execute (link (fun _ => ⟨1,1⟩) code) feedback :=
  phaseFoldPauli_correct feedback code

-- An assignment followed by continue must discard the rest of the
-- body and rebind the counter before the next iteration.
example (lib : Library (fun _ : Unit => ⟨1,1⟩)) (k : Cont 2 1)
    (next : Bool) (bs : List (Memory 1 → Memory 1)) (ρ : State 2 1) :
    let body := interp lib 0 (.seq (.write (Memory.flipAt 0)) (.seq .continueLoop site))
    let rest := forEach body k ((fun w => w.write 0 next) :: bs)
    body { k with onContinue := rest } ρ = rest ρ := by
  intro body rest
  change rest (assign (Memory.flipAt 0) ρ) = rest ρ
  exact forEach_rebind body k (fun w => w.write 0 next) (Memory.flipAt 0) bs
    (fun w => Memory.write_flipAt w 0 next) ρ

-- Running out of fuel is not a normal exit.
example (lib : Library (fun _ : Unit => ⟨1,1⟩)) (ρ : State 2 1) :
    execute lib (.loop (fun _ => true) .skip) 0 ρ = 0 := by
  funext w
  simp [execute, interp, whileApprox, branch, selectMem]

example (lib : Library (fun _ : Unit => ⟨1,1⟩)) (ρ : State 2 1) :
    execute lib (.loop (fun _ => true) .breakLoop) 1 ρ = ρ := by
  funext w
  simp [execute, interp, whileApprox, branch, selectMem]

end
end TzapLean.ProgramTests
