import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CountedReference

noncomputable def smaller (p : ℝ) : ℝ := (1 - p) / p
noncomputable def assisted (p : ℝ) : ℝ := 4 * (1 - p) / p
noncomputable def lower (p : ℝ) : ℝ := 4 * (1 - p) * (1 - 2 * p) / (p * (3 - 2 * p))
noncomputable def counted (q f R : ℝ) : ℝ := q * f * R / (R + 2)

theorem strict_interval (p : ℝ) (hp : 0 < p) (hhalf : p < 1 / 2) :
    smaller p < lower p ↔ p < 1 / 6 := by
  have h₁ : 0 < 1 - p := by linarith
  have h₃ : 0 < 3 - 2 * p := by linarith
  have hden := mul_pos hp h₃
  have hid : (1-p) / p * (p * (3-2*p)) = (1-p) * (3-2*p) := by
    field_simp [ne_of_gt hp]
  unfold smaller lower
  rw [lt_div_iff₀ hden, hid]
  constructor
  · intro h
    have hm : (1-p) * (3-2*p) < (1-p) * (4*(1-2*p)) := by
      convert h using 1; ring
    have hs := (mul_lt_mul_iff_right₀ h₁).mp hm
    linarith
  · intro h
    have hs : 3-2*p < 4*(1-2*p) := by linarith
    have hm := mul_lt_mul_of_pos_left hs h₁
    convert hm using 1; ring

theorem tenth : lower (1/10) = 72/7 ∧ smaller (1/10) = 9 ∧
    (9 : ℝ) < 72/7 ∧ assisted (1/10) = 36 := by
  norm_num [lower, smaller, assisted]

theorem fixed_rate :
    (3/4 : ℝ) < 1 - 2*(1/10) ∧ counted 1 (assisted (1/10)) (3/4) = 108/11 := by
  norm_num [counted, assisted]

theorem finite_slack (q f : ℝ) (hq : 99/100 ≤ q) (hf : 35 ≤ f) :
    smaller (1/10) + 9/20 ≤ counted q f (3/4) := by
  have hq₀ : 0 ≤ q := by linarith
  have hmul : (99/100 : ℝ) * 35 ≤ q * f :=
    mul_le_mul hq hf (by norm_num) hq₀
  unfold counted smaller
  norm_num
  apply (le_div_iff₀ (by norm_num : (0 : ℝ) < 11/4)).mpr
  linarith

#print axioms strict_interval
#print axioms tenth
#print axioms fixed_rate
#print axioms finite_slack
end CountedReference
