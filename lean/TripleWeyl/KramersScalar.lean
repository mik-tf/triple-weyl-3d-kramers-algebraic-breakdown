import Mathlib

/-!
# Intrinsic Spin-1/2 Kramers Symmetry and Cubic Dirac Symbol

Proves that any complex Hermitian 2x2 matrix commuting with the antiunitary
time-reversal `J₂ * conj(H) = H * J₂` is a real scalar multiple of the identity,
and verifies both the cubic symbol time-reversal relation with `I₂ ⊗ J₂` and
the triple-Weyl dispersion `H₀(k)^2 = ((kx^2 + ky^2)^3 + kz^2 + D^2) I₄`.
-/

namespace TripleWeyl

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
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [J2, Matrix.mul_apply, Fin.sum_univ_two]
  · have h00 : star (H 0 0) = H 0 0 := by
      have := congr_fun (congr_fun hh 0) 0
      simpa [Matrix.conjTranspose_apply] using this
    have h01 : star (H 1 0) = H 0 1 := by
      have := congr_fun (congr_fun hh 0) 1
      simpa [Matrix.conjTranspose_apply] using this
    have h10 : star (H 0 1) = H 1 0 := by
      have := congr_fun (congr_fun hh 1) 0
      simpa [Matrix.conjTranspose_apply] using this
    have hk00 : star (H 1 0) = -H 0 1 := by
      have := congr_fun (congr_fun hk 0) 0
      simpa [J2, Matrix.mul_apply, Fin.sum_univ_two] using this
    have hk01 : star (H 1 1) = H 0 0 := by
      have := congr_fun (congr_fun hk 0) 1
      simpa [J2, Matrix.mul_apply, Fin.sum_univ_two] using this
    have hk10 : -star (H 0 0) = -H 1 1 := by
      have := congr_fun (congr_fun hk 1) 0
      simpa [J2, Matrix.mul_apply, Fin.sum_univ_two] using this
    have hb0 : H 0 1 = 0 := by
      have h2 : H 0 1 = -H 0 1 := calc
        H 0 1 = star (H 1 0) := h01.symm
        _ = -H 0 1 := hk00
      have hsum : H 0 1 + H 0 1 = 0 := by
        calc H 0 1 + H 0 1 = H 0 1 + (-H 0 1) := by nth_rw 2 [h2]
          _ = 0 := add_neg_cancel _
      linear_combination hsum / 2
    have hc0 : H 1 0 = 0 := by
      rw [← h10, hb0, star_zero]
    have hda : H 1 1 = H 0 0 := by
      have h1 : star (H 0 0) = H 1 1 := by
        linear_combination -hk10
      rw [← h1, h00]
    ext i j
    fin_cases i <;> fin_cases j
    all_goals simp [Matrix.trace, Matrix.diag, Fin.sum_univ_two, hda, hb0, hc0]

theorem triple_weyl_kramers_symbol (kx ky kz D : ℝ) :
    T4mat * T4mat.map star = -(1 : Matrix (Fin 4) (Fin 4) ℂ) ∧
    T4mat * (tripleWeylSymbol (-kx) (-ky) (-kz) D).map star =
      tripleWeylSymbol kx ky kz D * T4mat ∧
    tripleWeylSymbol kx ky kz D * tripleWeylSymbol kx ky kz D =
      ((((kx ^ 2 + ky ^ 2) ^ 3 + kz ^ 2 + D ^ 2 : ℝ) : ℂ)) •
        (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  refine ⟨?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [T4mat, Matrix.mul_apply, Fin.sum_univ_four]
  · ext i j
    fin_cases i <;> fin_cases j
    all_goals simp [T4mat, tripleWeylSymbol, tauXsigmaX, tauXsigmaY, tauXsigmaZ, tauZI2,
      Matrix.mul_apply, Fin.sum_univ_four, Complex.conj_I, map_ofNat]
    all_goals ring
  · ext i j
    fin_cases i <;> fin_cases j
    all_goals simp [tripleWeylSymbol, tauXsigmaX, tauXsigmaY, tauXsigmaZ, tauZI2,
      Matrix.mul_apply, Fin.sum_univ_four]
    all_goals ring_nf
    all_goals simp [Complex.I_sq]
    all_goals ring

end TripleWeyl
