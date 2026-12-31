# Kramers-Protected Algebraic Weak-Coupling Law, Next-Order Covariance Coefficient, and Long-Range Breakdown in a Three-Dimensional Massive Triple-Weyl Semimetal

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25822314.svg)](https://doi.org/10.5281/zenodo.25822314)

(DOI: [10.5281/zenodo.25822314](https://doi.org/10.5281/zenodo.25822314))

Spectral analysis, Lean 4 formalization, and pure-Python verification for the four-component three-dimensional massive triple-Weyl Hamiltonian `H(v) = (p_x^3 - 3 p_x p_y^2) tau_x sigma_x + (3 p_x^2 p_y - p_y^3) tau_x sigma_y + p_z tau_x sigma_z + D tau_z - v U(x,y,z) I_4` (`D > 0`, `v > 0`).

## Main results

- **Intrinsic Kramers degeneracy without spatial symmetry (Theorem 1.1):** The antiunitary operator `T = (I_tau kron i sigma_y) K` (`T^2 = -I_4`) commutes with `H(v)` for every real scalar `U in L^infinity`, forcing even multiplicity for every gap eigenvalue and zero spin-Gram splitting on the upper-orbital constant-ket subspace.
- **Two-state count and three-term expansion (Theorem 1.2):** For bounded nonzero `U >= 0` with `int (1 + |x|^4) U < infinity`, `(-D, 0]` is empty for `v ||U||_infinity < D`, exactly one Kramers doublet emerges below `+D` at small `v`, and `t = (D - E)^{1/6}` obeys `1/v = A/t + b + c_1 t + o(t)` with `b < 0` (`-1.4653430204` for `U(x) = exp(-|x|^2)`, `D = 1`) and covariance-plus-Schur coefficient `c_1` (`0.47538782` for Gaussian `U`).
- **Long-range breakdown under mere `L^1 intersect L^infinity` decay (Theorem 1.3):** With `rho(x) = max(|x_perp|, |z|^{1/3})`, `U(x) = (1 + rho(x))^{-beta}` (`5 < beta < 6`) lies in `L^1(R^3) intersect L^infinity(R^3)` (`||U||_{L^1} = 512 pi / 63` at `beta = 5.5`) yet binds infinitely many discrete states for every `v > 0`.

## Contents

- `triple-weyl-3d-kramers-algebraic-breakdown.pdf` and `paper.md`: the research paper.
- `intro/`: companion plain-language introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/make_intro_figure.py`).
- `figures/`: manuscript figures and `figures/make_figures.py`.
- `lean/`: Lean 4 formalization (`lean/TripleWeyl/`) and compact challenge boundary (`lean/Challenge.lean`).
- `code/`: pure-Python verification suite (`code/run_all.py`, `code/check_constants.py`, `code/check_kramers_3d.py`, `code/check_breakdown.py`) using `numpy`, `sympy`, and `mpmath` only.
- `results/`: archived verification logs (`results/check_constants.txt`, `results/check_kramers_3d.txt`, `results/check_breakdown.txt`, `results/boundary_scan.txt`, `results/lean_build.txt`) and `results/SHA256SUMS`.
- `PROVENANCE.md`: timeline, authorship, and unformalized-prose inventory.

## Verification

In Python 3 with `numpy`, `sympy`, and `mpmath`:

```bash
python3 -B code/run_all.py
cd lean && lake build && lake env lean AxiomsCheck.lean
lean-challenge-check Challenge.lean --json
lake env leanchecker TripleWeyl.KramersScalar TripleWeyl.SixthPower TripleWeyl.InverseJensen
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean files are under the MIT license (`LICENSE`).
