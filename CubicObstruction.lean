import Mathlib.Data.Int.ModEq
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Final integer obstruction for the cubic Glasby–Paseman case

Hanyong Wang. These lemmas concern the final arithmetic step in the proof for
exponent three in arXiv:2604.14639, Conjecture 1.1(c).
-/

namespace GlasbyPaseman

/-- The cubic tie residue transfers from `r` to the quadratic in `3 * Δ - a - 1`. -/
theorem cubic_residue_obstruction (a r Δ : ℤ) (hmod : Δ ≡ r [ZMOD a])
    (hd : a ^ 3 ∣ 3 * r ^ 2 - 3 * r + 1)
    (hsmall : (3 * Δ - a - 1) ^ 2 - (3 * Δ - a - 1) + 1 < a) : False := by
  obtain ⟨k, hk⟩ := Int.modEq_iff_dvd.mp hmod.symm
  obtain ⟨u, hu⟩ := hd
  let x := 3 * Δ - a - 1
  have hxd : a ∣ x ^ 2 - x + 1 := by
    refine ⟨3 * a ^ 2 * u + (3 * k - 1) * (6 * r - 3) + a * (3 * k - 1) ^ 2, ?_⟩
    have hΔ : Δ = r + a * k := by linarith only [hk]
    dsimp [x]
    rw [hΔ]
    linear_combination 3 * hu
  have hnonneg : 0 ≤ x * (x - 1) := by
    by_cases hx : x ≤ 0
    · exact mul_nonneg_of_nonpos_of_nonpos hx (by omega)
    · exact mul_nonneg (by omega) (by omega)
  have hpos : 0 < x ^ 2 - x + 1 := by nlinarith only [hnonneg]
  exact (not_le_of_gt hsmall) (Int.le_of_dvd hpos hxd)

/-- An integer bound that gives the requisite strict estimate at every weight
`a ≥ 13`, including the endpoint. -/
theorem cubic_quadratic_bound (a x : ℤ) (ha : 13 ≤ a) (hx : 25 * x ^ 2 ≤ 16 * a) :
    x ^ 2 - x + 1 < a := by
  by_cases hneg : x ≤ -3
  · have hnonneg : 0 ≤ x * (x + 3) := mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
    nlinarith only [hx, hneg, hnonneg]
  by_cases hpos : 3 ≤ x
  · have hnonneg : 0 ≤ x * (x - 3) := mul_nonneg (by omega) (by omega)
    nlinarith only [hx, hpos, hnonneg]
  have hlo : -2 ≤ x := by omega
  have hhi : x ≤ 2 := by omega
  interval_cases x <;> norm_num at ⊢ <;> omega

/-- Quantitative residue obstruction for all weights from thirteen upwards. -/
theorem cubic_quantitative_obstruction (a r Δ : ℤ) (ha : 13 ≤ a) (hmod : Δ ≡ r [ZMOD a])
    (hd : a ^ 3 ∣ 3 * r ^ 2 - 3 * r + 1) (hx : 25 * (3 * Δ - a - 1) ^ 2 ≤ 16 * a) : False :=
  cubic_residue_obstruction a r Δ hmod hd (cubic_quadratic_bound a (3 * Δ - a - 1) ha hx)

end GlasbyPaseman
