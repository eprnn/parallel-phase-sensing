import Mathlib.Data.Real.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic

open scoped BigOperators

namespace PairedPosterior

/-- The probability of observing `s` losses given `j` excitations. -/
noncomputable def likelihood (p eta : ℝ) (j s : ℕ) : ℝ :=
  (j.choose s : ℝ) * p ^ s * eta ^ (j - s)

theorem likelihood_succ (p eta : ℝ) (j s : ℕ) :
    ((j + 1 : ℕ) - (s : ℝ)) * likelihood p eta (j + 1) s =
      eta * (j + 1 : ℕ) * likelihood p eta j s := by
  by_cases hs : s ≤ j
  · have hs' : s ≤ j + 1 := by omega
    have hexp : j + 1 - s = j - s + 1 := by omega
    have hc : (j.choose s : ℝ) * (j + 1 : ℕ) =
        ((j + 1).choose s : ℝ) * ((j + 1 : ℕ) - (s : ℝ)) := by
      exact_mod_cast (show j.choose s * (j + 1) =
        (j + 1).choose s * (j + 1 - s) from Nat.choose_mul_succ_eq j s)
    simp only [likelihood, hexp, pow_succ]
    calc
      _ = (((j + 1).choose s : ℝ) * ((j + 1 : ℕ) - (s : ℝ))) *
          (p ^ s * eta ^ (j - s) * eta) := by ring
      _ = _ := by rw [← hc]; ring
  · rw [likelihood, likelihood, Nat.choose_eq_zero_of_lt (by omega : j < s)]
    by_cases he : s = j + 1
    · subst s
      simp
    · rw [Nat.choose_eq_zero_of_lt (by omega : j + 1 < s)]
      simp

/-- The joint mass of the excitation and loss counts. -/
noncomputable def joint (p eta : ℝ) (prior : ℕ → ℝ) (j s : ℕ) : ℝ :=
  prior j * likelihood p eta j s

/-- The adjacent-count identity after clearing the denominator of the prior ratio. -/
theorem joint_succ (p eta : ℝ) (prior : ℕ → ℝ) (j s : ℕ) :
    ((j + 1 : ℕ) - (s : ℝ)) * prior j * joint p eta prior (j + 1) s =
      eta * (j + 1 : ℕ) * prior (j + 1) * joint p eta prior j s := by
  simp only [joint]
  calc
    _ = prior j * prior (j + 1) *
        (((j + 1 : ℕ) - (s : ℝ)) * likelihood p eta (j + 1) s) := by ring
    _ = _ := by rw [likelihood_succ]; ring

/-- The prior ratio, with zero at the bottom of the support. -/
noncomputable def ratio (prior : ℕ → ℝ) : ℕ → ℝ
  | 0 => 0
  | j + 1 => prior j / prior (j + 1)

theorem weighted_joint_succ (p eta : ℝ) (prior : ℕ → ℝ) (j s : ℕ)
    (hprior : prior (j + 1) = 0 → prior j = 0) :
    ((j + 1 : ℕ) - (s : ℝ)) * ratio prior (j + 1) * joint p eta prior (j + 1) s =
      eta * (j + 1 : ℕ) * joint p eta prior j s := by
  by_cases h : prior (j + 1) = 0
  · simp [ratio, joint, h, hprior h]
  · have hrec := joint_succ p eta prior j s
    unfold ratio
    field_simp [h]
    linear_combination hrec

/-- Raw masses sum to the adjacent-count sum with its upper endpoint removed. -/
theorem weighted_joint_sum (p eta : ℝ) (prior : ℕ → ℝ) (s b : ℕ)
    (hprior : ∀ j < b, prior (j + 1) = 0 → prior j = 0) :
    (∑ j ∈ Finset.range (b + 1), ((j : ℝ) - s) * ratio prior j *
      joint p eta prior j s) =
      eta * (∑ j ∈ Finset.range b, ((j : ℝ) + 1) * joint p eta prior j s) := by
  induction b with
  | zero => simp [ratio]
  | succ b ih =>
    rw [Finset.sum_range_succ, ih (fun j hj => hprior j (by omega)),
      Finset.sum_range_succ, weighted_joint_succ p eta prior b s (hprior b (by omega))]
    push_cast
    ring

/-- The conditional score identity at every loss count with nonzero marginal mass.
The prior is padded with zeros below its support. The hypothesis on the prior
holds for any interval support ending at b. -/
theorem posterior_score (p eta : ℝ) (hpe : p + eta = 1) (prior : ℕ → ℝ) (s b : ℕ)
    (hprior : ∀ j < b, prior (j + 1) = 0 → prior j = 0)
    (hmass : (∑ j ∈ Finset.range (b + 1), joint p eta prior j s) ≠ 0) :
    let mass := ∑ j ∈ Finset.range (b + 1), joint p eta prior j s
    let posterior := fun j => joint p eta prior j s / mass
    (∑ j ∈ Finset.range (b + 1), (p * j - s) * posterior j) =
      eta + (∑ j ∈ Finset.range (b + 1), ((j : ℝ) - s) * (1 - ratio prior j) *
        posterior j) - eta * ((b : ℝ) + 1) * posterior b := by
  let J := fun j => joint p eta prior j s
  change (∑ j ∈ Finset.range (b + 1), (p * j - s) * (J j / ∑ k ∈ Finset.range (b + 1), J k)) = _
  dsimp only
  simp only [← mul_div_assoc, ← Finset.sum_div]
  have hsum : (∑ j ∈ Finset.range (b + 1), ((j : ℝ) - s) * ratio prior j * J j) =
      eta * (∑ j ∈ Finset.range (b + 1), ((j : ℝ) + 1) * J j) -
        eta * ((b : ℝ) + 1) * J b := by
    rw [weighted_joint_sum p eta prior s b hprior, Finset.sum_range_succ]
    ring
  have hsplit : (∑ j ∈ Finset.range (b + 1), (p * j - s) * J j) =
      (∑ j ∈ Finset.range (b + 1), eta * J j) +
      (∑ j ∈ Finset.range (b + 1), ((j : ℝ) - s) * (1 - ratio prior j) * J j) +
      (∑ j ∈ Finset.range (b + 1), ((j : ℝ) - s) * ratio prior j * J j) -
      (∑ j ∈ Finset.range (b + 1), eta * (((j : ℝ) + 1) * J j)) := by
    simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j _
    linear_combination ((j : ℝ) * J j) * hpe
  change (∑ j ∈ Finset.range (b + 1), (p * j - s) * J j) /
      (∑ k ∈ Finset.range (b + 1), J k) = _
  rw [hsplit, hsum, ← Finset.mul_sum, ← Finset.mul_sum]
  change (∑ j ∈ Finset.range (b + 1), J j) ≠ 0 at hmass
  change _ = eta +
    (∑ j ∈ Finset.range (b + 1), ((j : ℝ) - s) * (1 - ratio prior j) * J j) /
      (∑ k ∈ Finset.range (b + 1), J k) -
    eta * ((b : ℝ) + 1) * J b / (∑ k ∈ Finset.range (b + 1), J k)
  field_simp
  ring

#print axioms posterior_score

end PairedPosterior
