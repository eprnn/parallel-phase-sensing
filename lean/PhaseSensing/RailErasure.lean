import Mathlib.Data.Complex.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Ring

/-!
The dual-rail amplitude-damping identity, Eq. (1) of the paper. Boolean
indices denote computational basis states, with `false` denoting zero.
The spectator indices are arbitrary and are never summed over.
-/

namespace RailErasure

open scoped BigOperators

abbrev Rail := Bool × Bool

/-- The dual-rail encoding sends 0 to 10 and 1 to 01. -/
def encode (a : Bool) : Rail := (!a, a)

/-- The single-qubit amplitude-damping Kraus matrices, with a real entry
at row `r`, column `c`. The branch `j = true` denotes a jump. -/
noncomputable def damping (p : ℝ) (j r c : Bool) : ℝ :=
  match j, r, c with
  | false, false, false => 1
  | false, true, true => Real.sqrt (1 - p)
  | true, false, true => Real.sqrt p
  | _, _, _ => 0

/-- Entry of the two-qubit Kraus matrix composed with the dual-rail encoder. -/
noncomputable def encodedKraus (p : ℝ) (j r : Rail) (a : Bool) : ℝ :=
  damping p j.1 r.1 (encode a).1 * damping p j.2 r.2 (encode a).2

/-- Kraus term at a pair of physical indices, with the spectator indices fixed.
The Kraus entries are real, so taking the adjoint uses the same real entries
at the transposed positions. -/
noncomputable def krausTerm (p : ℝ) (j r s : Rail) (x : Bool → Bool → ℂ) : ℂ :=
  ∑ a : Bool, ∑ b : Bool, (encodedKraus p j r a : ℂ) * x a b *
    (encodedKraus p j s b : ℂ)

/-- Complete two-qubit Kraus sum, including the double-jump branch. -/
noncomputable def output {B : Type*} (p : ℝ)
    (X : (B × Bool) → (B × Bool) → ℂ) (i k : B) (r s : Rail) : ℂ :=
  ∑ j₁ : Bool, ∑ j₂ : Bool,
    krausTerm p (j₁, j₂) r s (fun a b => X (i, a) (k, b))

/-- Entry of the encoded operator at physical indices `r,s`. -/
def lift (x : Bool → Bool → ℂ) (r s : Rail) : ℂ :=
  if r = encode false then
    if s = encode false then x false false
    else if s = encode true then x false true else 0
  else if r = encode true then
    if s = encode false then x true false
    else if s = encode true then x true true else 0
  else 0

private theorem sandwich_sqrt (t : ℝ) (h : 0 ≤ t) (z : ℂ) :
    (Real.sqrt t : ℂ) * z * (Real.sqrt t : ℂ) = (t : ℂ) * z := by
  calc
    _ = ((Real.sqrt t * Real.sqrt t : ℝ) : ℂ) * z := by
      push_cast
      ring
    _ = _ := by rw [Real.mul_self_sqrt h]

/-- The output is `(1-p)` times the encoded input plus `p` times the
partial trace of the logical qubit supported on the flag `|00⟩⟨00|`.
The input is an arbitrary complex matrix on the spectator and logical qubit. -/
theorem dualRailErasure {B : Type*} (p : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (X : (B × Bool) → (B × Bool) → ℂ) (i k : B) (r s : Rail) :
    output p X i k r s =
      ((1 - p : ℝ) : ℂ) * lift (fun a b => X (i, a) (k, b)) r s +
      if r = (false, false) ∧ s = (false, false) then
        (p : ℂ) * (X (i, false) (k, false) + X (i, true) (k, true))
      else 0 := by
  have hη : 0 ≤ 1 - p := sub_nonneg.mpr hp'
  rcases r with ⟨r₁, r₂⟩
  rcases s with ⟨s₁, s₂⟩
  cases r₁ <;> cases r₂ <;> cases s₁ <;> cases s₂ <;>
    simp [output, krausTerm, encodedKraus, damping, encode, lift,
      sandwich_sqrt, hp, hη, mul_add]

#print axioms dualRailErasure

end RailErasure
