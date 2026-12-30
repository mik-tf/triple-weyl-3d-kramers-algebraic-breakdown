import Mathlib

/-!
# Algebraic Sixth-Power Expansion in R[v]/(v^3)

Proves that `X₀ = 1 + b*v + (b^2 + A*c₁)*v^2` is the unique solution modulo `v^3`
to the Birman-Schwinger fixed-point equation `X = 1 + b*v*X + A*c₁*v^2*X^2` and
computes its sixth-power asymptotic expansion `(1 + 6*b*v + (21*b^2 + 6*A*c₁)*v^2) mod v^3`.
-/

namespace TripleWeyl

open Polynomial

private lemma mod_v3_eq_zero_iff (p : Polynomial ℝ) :
    p %ₘ (X ^ 3 : Polynomial ℝ) = 0 ↔
      p.coeff 0 = 0 ∧ p.coeff 1 = 0 ∧ p.coeff 2 = 0 := by
  have hmon : (X ^ 3 : Polynomial ℝ).Monic := monic_X_pow 3
  rw [modByMonic_eq_zero_iff_dvd hmon, X_pow_dvd_iff]
  constructor
  · intro h
    exact ⟨h 0 (by decide), h 1 (by decide), h 2 (by decide)⟩
  · rintro ⟨h0, h1, h2⟩ d hd
    interval_cases d <;> assumption

private lemma mod_v3_eq_iff (p q : Polynomial ℝ) :
    p %ₘ (X ^ 3 : Polynomial ℝ) = q %ₘ (X ^ 3 : Polynomial ℝ) ↔
      p.coeff 0 = q.coeff 0 ∧ p.coeff 1 = q.coeff 1 ∧ p.coeff 2 = q.coeff 2 := by
  have hsub : (p - q) %ₘ (X ^ 3 : Polynomial ℝ) =
      p %ₘ (X ^ 3 : Polynomial ℝ) - q %ₘ (X ^ 3 : Polynomial ℝ) :=
    sub_modByMonic p q (X ^ 3)
  rw [← sub_eq_zero, ← hsub, mod_v3_eq_zero_iff]
  simp [sub_eq_zero]

private lemma cubic_mod_v3_self (c0 c1 c2 : ℝ) :
    (C c0 + C c1 * X + C c2 * X ^ 2) %ₘ (X ^ 3 : Polynomial ℝ) =
      C c0 + C c1 * X + C c2 * X ^ 2 := by
  rw [modByMonic_eq_self_iff (monic_X_pow 3), degree_X_pow]
  have h0 : (C c0 : Polynomial ℝ).degree < (3 : ℕ) :=
    lt_of_le_of_lt degree_C_le (by decide)
  have h1 : (C c1 * X : Polynomial ℝ).degree < (3 : ℕ) :=
    lt_of_le_of_lt (degree_mul_le _ _) (lt_of_le_of_lt (add_le_add degree_C_le degree_X_le) (by decide))
  have h2 : (C c2 * X ^ 2 : Polynomial ℝ).degree < (3 : ℕ) := by
    have hx2 : (X ^ 2 : Polynomial ℝ).degree ≤ 2 := by rw [degree_X_pow]; norm_num
    exact lt_of_le_of_lt (degree_mul_le _ _) (lt_of_le_of_lt (add_le_add degree_C_le hx2) (by decide))
  exact lt_of_le_of_lt (degree_add_le _ _) (max_lt (lt_of_le_of_lt (degree_add_le _ _) (max_lt h0 h1)) h2)

private lemma coeff_X_mul_0 (p : Polynomial ℝ) : (X * p).coeff 0 = 0 := by simp
private lemma coeff_X_mul_1 (p : Polynomial ℝ) : (X * p).coeff 1 = p.coeff 0 := by simp
private lemma coeff_X_mul_2 (p : Polynomial ℝ) : (X * p).coeff 2 = p.coeff 1 := by simp

private lemma coeff_X2_mul_0 (p : Polynomial ℝ) : (X ^ 2 * p).coeff 0 = 0 := by
  rw [show X ^ 2 * p = X * (X * p) by ring, coeff_X_mul_0]

private lemma coeff_X2_mul_1 (p : Polynomial ℝ) : (X ^ 2 * p).coeff 1 = 0 := by
  rw [show X ^ 2 * p = X * (X * p) by ring, coeff_X_mul_1, coeff_X_mul_0]

private lemma coeff_X2_mul_2 (p : Polynomial ℝ) : (X ^ 2 * p).coeff 2 = p.coeff 0 := by
  rw [show X ^ 2 * p = X * (X * p) by ring, coeff_X_mul_2, coeff_X_mul_1]

private lemma cubic_coeffs (c0 c1 c2 : ℝ) :
    (C c0 + C c1 * X + C c2 * X ^ 2).coeff 0 = c0 ∧
    (C c0 + C c1 * X + C c2 * X ^ 2).coeff 1 = c1 ∧
    (C c0 + C c1 * X + C c2 * X ^ 2).coeff 2 = c2 := by
  refine ⟨?_, ?_, ?_⟩ <;> simp

noncomputable def sixthPowerSol (A b c₁ : ℝ) : Polynomial ℝ :=
  1 + C b * X + C (b ^ 2 + A * c₁) * X ^ 2

theorem triple_weyl_sixth_power (A b c₁ : ℝ) :
    (sixthPowerSol A b c₁ -
      (1 + C b * X * sixthPowerSol A b c₁ +
       C (A * c₁) * X ^ 2 * (sixthPowerSol A b c₁) ^ 2)) %ₘ (X ^ 3) = 0 ∧
    (∀ P : Polynomial ℝ,
      (P - (1 + C b * X * P + C (A * c₁) * X ^ 2 * P ^ 2)) %ₘ (X ^ 3) = 0 →
      P %ₘ (X ^ 3) = sixthPowerSol A b c₁) ∧
    ((sixthPowerSol A b c₁) ^ 6) %ₘ (X ^ 3) =
      1 + C (6 * b) * X + C (21 * b ^ 2 + 6 * A * c₁) * X ^ 2 := by
  have hX0 : sixthPowerSol A b c₁ = C 1 + C b * X + C (b ^ 2 + A * c₁) * X ^ 2 := by
    simp [sixthPowerSol]
  have hX0_self : sixthPowerSol A b c₁ %ₘ (X ^ 3) = sixthPowerSol A b c₁ := by
    rw [hX0]; exact cubic_mod_v3_self 1 b (b ^ 2 + A * c₁)
  refine ⟨?_, ?_, ?_⟩
  · rw [modByMonic_eq_zero_iff_dvd (monic_X_pow 3)]
    refine ⟨-(C (b ^ 3 + 3 * A * b * c₁) +
        C (A * c₁ * (3 * b ^ 2 + 2 * A * c₁)) * X +
        C (2 * A * b * c₁ * (b ^ 2 + A * c₁)) * X ^ 2 +
        C (A * c₁ * (b ^ 2 + A * c₁) ^ 2) * X ^ 3), ?_⟩
    simp only [sixthPowerSol, map_add, map_mul, map_pow, map_ofNat]
    ring
  · intro P hP
    rw [mod_v3_eq_zero_iff] at hP
    rcases hP with ⟨hp0, hp1, hp2⟩
    have hmul1 : C b * X * P = C b * (X * P) := by ring
    have hmul2 : C (A * c₁) * X ^ 2 * P ^ 2 = C (A * c₁) * (X ^ 2 * (P * P)) := by ring
    rw [hmul1, hmul2] at hp0 hp1 hp2
    have hc0 : P.coeff 0 = 1 := by
      simp only [coeff_sub, coeff_add, coeff_one, ite_true, coeff_C_mul,
        coeff_X_mul_0, coeff_X2_mul_0, mul_zero, add_zero] at hp0
      linarith
    have hc1 : P.coeff 1 = b := by
      simp only [coeff_sub, coeff_add, coeff_one, coeff_C_mul,
        coeff_X_mul_1, coeff_X2_mul_1, mul_zero, add_zero] at hp1
      norm_num at hp1
      rw [hc0] at hp1
      linarith
    have hc2 : P.coeff 2 = b ^ 2 + A * c₁ := by
      simp only [coeff_sub, coeff_add, coeff_one, coeff_C_mul,
        coeff_X_mul_2, coeff_X2_mul_2, mul_coeff_zero, hc0] at hp2
      norm_num at hp2
      rw [hc1] at hp2
      linarith
    rw [← hX0_self, hX0, mod_v3_eq_iff]
    rcases cubic_coeffs 1 b (b ^ 2 + A * c₁) with ⟨k0, k1, k2⟩
    exact ⟨by rw [hc0, k0], by rw [hc1, k1], by rw [hc2, k2]⟩
  · have hR : (1 + C (6 * b) * X + C (21 * b ^ 2 + 6 * A * c₁) * X ^ 2) %ₘ (X ^ 3) =
        1 + C (6 * b) * X + C (21 * b ^ 2 + 6 * A * c₁) * X ^ 2 := by
      have h1 : (1 : Polynomial ℝ) = C 1 := by simp
      rw [h1]; exact cubic_mod_v3_self 1 (6 * b) (21 * b ^ 2 + 6 * A * c₁)
    rw [← hR, ← sub_eq_zero, ← sub_modByMonic _ _ (X ^ 3),
        modByMonic_eq_zero_iff_dvd (monic_X_pow 3)]
    have hdiff : (sixthPowerSol A b c₁) ^ 6 -
        (1 + C (6 * b) * X + C (21 * b ^ 2 + 6 * A * c₁) * X ^ 2) =
        X ^ 3 * ((C b + C (b ^ 2 + A * c₁) * X) ^ 3 *
          (20 + 15 * (C b * X + C (b ^ 2 + A * c₁) * X ^ 2) +
           6 * (C b * X + C (b ^ 2 + A * c₁) * X ^ 2) ^ 2 +
           (C b * X + C (b ^ 2 + A * c₁) * X ^ 2) ^ 3) +
          C (6 * b * (b ^ 2 + A * c₁) * 5) +
          C (15 * (b ^ 2 + A * c₁) ^ 2) * X) := by
      simp only [sixthPowerSol, map_add, map_mul, map_pow, map_ofNat]
      ring
    exact ⟨_, hdiff⟩

end TripleWeyl
