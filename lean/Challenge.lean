import Mathlib

/-!
# Challenge Statements for the 3D Massive Triple-Weyl Edge

Compact, human-auditable statement-only boundary (`sorry` placeholders, zero hidden axioms)
checked against the compiled `TripleWeyl` library via `lean-challenge-check`.
-/

namespace TripleWeyl

open Polynomial

noncomputable def J2 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, 1; -1, 0]

noncomputable def tauXsigmaX : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, 1;
     0, 0, 1, 0;
     0, 1, 0, 0;
     1, 0, 0, 0]

noncomputable def tauXsigmaY : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, -Complex.I;
     0, 0, Complex.I, 0;
     0, -Complex.I, 0, 0;
     Complex.I, 0, 0, 0]

noncomputable def tauXsigmaZ : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 1, 0;
     0, 0, 0, -1;
     1, 0, 0, 0;
     0, -1, 0, 0]

noncomputable def tauZI2 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![1, 0, 0, 0;
     0, 1, 0, 0;
     0, 0, -1, 0;
     0, 0, 0, -1]

noncomputable def T4mat : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 1, 0, 0;
    -1, 0, 0, 0;
     0, 0, 0, 1;
     0, 0, -1, 0]

noncomputable def tripleWeylSymbol (kx ky kz D : ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  ((kx ^ 3 - 3 * kx * ky ^ 2 : ℝ) : ℂ) • tauXsigmaX +
    ((3 * kx ^ 2 * ky - ky ^ 3 : ℝ) : ℂ) • tauXsigmaY +
    (kz : ℂ) • tauXsigmaZ +
    (D : ℂ) • tauZI2

theorem kramers_scalar_2x2
    (H : Matrix (Fin 2) (Fin 2) ℂ)
    (hk : J2 * H.map star = H * J2)
    (hh : H.conjTranspose = H) :
    J2 * J2.map star = -(1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
    H = (Matrix.trace H / 2) • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  sorry

theorem triple_weyl_kramers_symbol (kx ky kz D : ℝ) :
    T4mat * T4mat.map star = -(1 : Matrix (Fin 4) (Fin 4) ℂ) ∧
    T4mat * (tripleWeylSymbol (-kx) (-ky) (-kz) D).map star =
      tripleWeylSymbol kx ky kz D * T4mat ∧
    tripleWeylSymbol kx ky kz D * tripleWeylSymbol kx ky kz D =
      ((((kx ^ 2 + ky ^ 2) ^ 3 + kz ^ 2 + D ^ 2 : ℝ) : ℂ)) •
        (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  sorry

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
  sorry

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
  sorry

end TripleWeyl
