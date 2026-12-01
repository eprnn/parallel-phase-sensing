import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

/-! Algebraic comparison for the rate in the tilted-pair proposition in Section 4. -/

set_option autoImplicit false

namespace TiltedPair

theorem tilted_threshold (p : ℝ) (hp : 0 < p) (hp_one : p < 1) :
    (1 - p) / p < 2 * (Real.sqrt ((2 - p) / p) - 1)^2 ↔ p < 9 / 17 := by
  let x := Real.sqrt ((2 - p) / p)
  change (1 - p) / p < 2 * (x - 1)^2 ↔ p < 9 / 17
  have hx_nonneg : 0 ≤ x := Real.sqrt_nonneg _
  have hx_sq : x^2 = (2 - p) / p :=
    Real.sq_sqrt (div_nonneg (by linarith) hp.le)
  have hx_one : 1 < x := by
    have h : (1 : ℝ)^2 < x^2 := by
      rw [hx_sq, lt_div_iff₀ hp]
      linarith
    exact (sq_lt_sq₀ zero_le_one hx_nonneg).mp h
  have h_baseline : (1 - p) / p = (x^2 - 1) / 2 := by
    rw [hx_sq]
    field_simp
    ring
  have h_excess :
      2 * (x - 1)^2 - (1 - p) / p = (x - 1) * (3 * x - 5) / 2 := by
    rw [h_baseline]
    ring
  calc
    (1 - p) / p < 2 * (x - 1)^2 ↔ 0 < (x - 1) * (3 * x - 5) / 2 := by
      rw [← h_excess, sub_pos]
    _ ↔ 5 / 3 < x := by
      rw [div_pos_iff_of_pos_right (by norm_num : (0 : ℝ) < 2),
        mul_pos_iff_of_pos_left (sub_pos.mpr hx_one)]
      constructor <;> intro h <;> linarith
    _ ↔ p < 9 / 17 := by
      rw [← sq_lt_sq₀ (by norm_num : (0 : ℝ) ≤ 5 / 3) hx_nonneg, hx_sq,
        lt_div_iff₀ hp]
      constructor <;> intro h <;> linarith

theorem tilted_half_exact :
    2 * (Real.sqrt ((2 - (1 / 2 : ℝ)) / (1 / 2)) - 1)^2 =
      8 - 4 * Real.sqrt 3 := by
  have h_ratio : (2 - (1 / 2 : ℝ)) / (1 / 2) = 3 := by norm_num
  have h_sq : (Real.sqrt 3)^2 = 3 := Real.sq_sqrt (by norm_num)
  rw [h_ratio]
  nlinarith

theorem tilted_half_excess : (1 : ℝ) < 8 - 4 * Real.sqrt 3 := by
  have h := (tilted_threshold (1 / 2) (by norm_num) (by norm_num)).mpr
    (by norm_num)
  rw [tilted_half_exact] at h
  norm_num at h
  exact h

#print axioms tilted_threshold
#print axioms tilted_half_exact
#print axioms tilted_half_excess

end TiltedPair
