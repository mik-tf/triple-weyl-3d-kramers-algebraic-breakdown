import Mathlib

/-!
# Weighted Cauchy-Schwarz Inverse Jensen Bound for Anisotropic Tails

Proves the finite-dimensional inverse Cauchy-Schwarz lower bound and Rayleigh
quotient estimate used in the long-range L¹ ∩ L∞ breakdown construction.
-/

namespace TripleWeyl

theorem inverse_jensen_cs
    (n : ℕ) (a u ψ : Fin n → ℝ)
    (ha : ∀ i, 0 < a i) (hu : ∀ i, 0 < u i)
    (hψ : 0 < ∑ i : Fin n, ψ i ^ 2) :
    (∑ i : Fin n, ψ i ^ 2) ^ 2 ≤
      (∑ i : Fin n, ψ i ^ 2 / a i) * (∑ i : Fin n, a i * ψ i ^ 2) ∧
    (∀ u_min C_kin : ℝ, 0 < u_min → 0 < C_kin →
      (∀ i, u_min ≤ u i) →
      (∑ i : Fin n, a i * ψ i ^ 2 ≤ C_kin * ∑ i : Fin n, ψ i ^ 2) →
      u_min / C_kin ≤ (∑ i : Fin n, ψ i ^ 2 / a i) / (∑ i : Fin n, ψ i ^ 2 / u i)) := by
  have hcs : (∑ i : Fin n, ψ i ^ 2) ^ 2 ≤
      (∑ i : Fin n, ψ i ^ 2 / a i) * (∑ i : Fin n, a i * ψ i ^ 2) := by
    let f : Fin n → ℝ := fun i => ψ i / Real.sqrt (a i)
    let g : Fin n → ℝ := fun i => Real.sqrt (a i) * ψ i
    have h1 : ∑ i : Fin n, f i * g i = ∑ i : Fin n, ψ i ^ 2 := by
      refine Finset.sum_congr rfl ?_
      intro i _
      have hsq : Real.sqrt (a i) ≠ 0 := ne_of_gt (Real.sqrt_pos.2 (ha i))
      dsimp [f, g]
      field_simp [hsq]
    have h2 : ∑ i : Fin n, f i ^ 2 = ∑ i : Fin n, ψ i ^ 2 / a i := by
      refine Finset.sum_congr rfl ?_
      intro i _
      have hsq : Real.sqrt (a i) ^ 2 = a i := Real.sq_sqrt (le_of_lt (ha i))
      dsimp [f]
      rw [div_pow, hsq]
    have h3 : ∑ i : Fin n, g i ^ 2 = ∑ i : Fin n, a i * ψ i ^ 2 := by
      refine Finset.sum_congr rfl ?_
      intro i _
      have hsq : Real.sqrt (a i) ^ 2 = a i := Real.sq_sqrt (le_of_lt (ha i))
      dsimp [g]
      rw [mul_pow, hsq]
    rw [← h1, ← h2, ← h3]
    exact Finset.sum_mul_sq_le_sq_mul_sq Finset.univ f g
  refine ⟨hcs, ?_⟩
  intro u_min C_kin hu_min hC_kin hu_lb hkin
  have ha_sum_pos : 0 < ∑ i : Fin n, a i * ψ i ^ 2 := by
    have hne : ∃ i, ψ i ≠ 0 := by
      by_contra hall
      push Not at hall
      have hzero : ∑ i : Fin n, ψ i ^ 2 = 0 := Finset.sum_eq_zero (fun i _ => by simp [hall i])
      linarith
    rcases hne with ⟨i0, hi0⟩
    have hterm : 0 < a i0 * ψ i0 ^ 2 := mul_pos (ha i0) (sq_pos_of_ne_zero hi0)
    exact lt_of_lt_of_le hterm
      (Finset.single_le_sum (fun i _ => mul_nonneg (le_of_lt (ha i)) (sq_nonneg (ψ i)))
        (Finset.mem_univ i0))
  have hu_sum_pos : 0 < ∑ i : Fin n, ψ i ^ 2 / u i := by
    have hne : ∃ i, ψ i ≠ 0 := by
      by_contra hall
      push Not at hall
      have hzero : ∑ i : Fin n, ψ i ^ 2 = 0 := Finset.sum_eq_zero (fun i _ => by simp [hall i])
      linarith
    rcases hne with ⟨i0, hi0⟩
    have hterm : 0 < ψ i0 ^ 2 / u i0 := div_pos (sq_pos_of_ne_zero hi0) (hu i0)
    exact lt_of_lt_of_le hterm
      (Finset.single_le_sum (fun i _ => div_nonneg (sq_nonneg (ψ i)) (le_of_lt (hu i)))
        (Finset.mem_univ i0))
  have hdenom_ub : ∑ i : Fin n, ψ i ^ 2 / u i ≤ (∑ i : Fin n, ψ i ^ 2) / u_min := by
    rw [Finset.sum_div]
    refine Finset.sum_le_sum ?_
    intro i _
    exact div_le_div_of_nonneg_left (sq_nonneg (ψ i)) hu_min (hu_lb i)
  have hinv_a : (∑ i : Fin n, ψ i ^ 2) / C_kin ≤ ∑ i : Fin n, ψ i ^ 2 / a i := by
    have h_step1 : (∑ i : Fin n, ψ i ^ 2) ^ 2 / (∑ i : Fin n, a i * ψ i ^ 2) ≤
        ∑ i : Fin n, ψ i ^ 2 / a i := (div_le_iff₀ ha_sum_pos).2 hcs
    have h_step2 : (∑ i : Fin n, ψ i ^ 2) / C_kin ≤
        (∑ i : Fin n, ψ i ^ 2) ^ 2 / (∑ i : Fin n, a i * ψ i ^ 2) := by
      rw [div_le_div_iff₀ hC_kin ha_sum_pos]
      nlinarith
    exact le_trans h_step2 h_step1
  rw [le_div_iff₀ hu_sum_pos]
  calc (u_min / C_kin) * ∑ i : Fin n, ψ i ^ 2 / u i
      ≤ (u_min / C_kin) * ((∑ i : Fin n, ψ i ^ 2) / u_min) :=
        mul_le_mul_of_nonneg_left hdenom_ub (div_nonneg (le_of_lt hu_min) (le_of_lt hC_kin))
    _ = (∑ i : Fin n, ψ i ^ 2) / C_kin := by
        field_simp [ne_of_gt hu_min, ne_of_gt hC_kin]
    _ ≤ ∑ i : Fin n, ψ i ^ 2 / a i := hinv_a

end TripleWeyl
