# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Grok (xAI), Qwen (Alibaba)
Priority auditor model family: ChatGPT (OpenAI)

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | `e978b8259` | Initial complete paper build: Theorems 1.1-1.3, Lean 4 formalization (`lean/`), Python checks (`code/`), figures (`figures/`, `intro/figures/`), manuscript (`paper.md`), companion intro (`intro/intro.md`), and provenance. |
| 2026-12-30 | Round 3 | Addressed Round 2 numerical-precision and reference refinements (`ChatGPT (OpenAI)`): matched both 2D Gauss-Legendre and analytic-$k_z$ Hermite/Laguerre Schur quadratures to 10 decimal places ($c_{1,\mathrm{Schur}} \approx 0.04646399$, $c_1 \approx 0.47538782$), aligned Figure 1 to the `(m=0,3)`-sector Ritz values and Table 1, refined Figure 2(a) continuum exclusion upper bound to $D/\|U\|_\infty < 0.8171$ (witness reciprocal $0.817045389$), computed local factored $C^3$ derivatives in `code/check_breakdown.py`, clarified Theorem 1.1 domain/projection scopes, added [AZ05a, AZ05b] exact ESI 1705/1706 titles/dates (3 October 2005) and passage locators. |

## Authorship

- Idea and mathematical direction: Michaël Perreault, ORCID 0009-0003-0017-7658 (with consent of all named authors).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, and `Qwen (Alibaba)`), checked by an independent cross-family referee (`MT-431`).

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Domain, $K$-invariance, and relative compactness of $U(H_0 - E)^{-1}$ (Section 2.1) | new (uses cited Kato-Rellich and Weyl theorems) | Unbounded $4\times 4$ Fourier multiplier domain and spatial-truncation compactness beyond current Mathlib scope | ChatGPT (OpenAI) |
| Theorem 1.1 (Intrinsic spin-1/2 Kramers symmetry $\mathcal{T} = (I_\tau \otimes i\sigma_y)K$, even multiplicity, and zero spin-Gram splitting) | new | Antiunitary inner-product orthogonality on $L^2(\mathbb{R}^3; \mathbb{C}^4)$ beyond current Mathlib scope (finite $2\times 2$ scalar matrix and $4\times 4$ cubic symbol identities formalized in `TripleWeyl.kramers_scalar_2x2` and `TripleWeyl.triple_weyl_kramers_symbol`) | ChatGPT (OpenAI) |
| Lemma 3.1 (Compactness, real analyticity, strict monotonicity on $(\ker W)^\perp$, and lower half-gap $(-D, 0]$ exclusion) | new | Hilbert-Schmidt frequency-cutoff operator norm limit and spectral projection positivity beyond current Mathlib scope; sampled on 3D asymmetric FFT grid in `code/check_kramers_3d.py` | ChatGPT (OpenAI) |
| Lemma 3.2 (Global $1/q$ integral, symmetrized regular operator $B$, and $O(t)$ norm convergence to $A t^{-1} P + B$) | new | Position-space $W(x)W(y)|x-y|^2$ Hilbert-Schmidt estimate under $\int (1+|x|^4)U < \infty$ beyond current Mathlib scope; global $1/(q+s)$ integral checked at $s = 1/7$ with 50 working digits and absolute tolerance $10^{-40}$ in `code/check_constants.py` (Schur and SVD checks in double precision) | ChatGPT (OpenAI) |
| Theorem 1.2 (Two-state count, higher entry couplings $v_{j+2} = (\mu_j(QBQ))^{-1} > 0$, $b < 0$, covariance-plus-Schur $c_1$, and algebraic expansion of $\varepsilon(v)$) | new (uses cited min-max principle) | Infinite-dimensional Schur-complement expansion and anisotropic $C^4$ Taylor shell remainder beyond current Mathlib scope (algebraic sixth-power fixed-point core formalized in `TripleWeyl.triple_weyl_sixth_power` and benchmarked in `code/check_constants.py`) | ChatGPT (OpenAI) |
| Theorem 1.3 (Long-range $L^1 \cap L^\infty$ infinite-binding breakdown on $m+N$ disjoint bumps across $(a, E_R)$ and divergence of $b$ for $U_\beta$, $5 < \beta < 6$) | new | Disjoint-annulus trial subspace in $L^2(\mathbb{R}^3)$, Tonelli kernel interchange, and layer-cake integrability beyond current Mathlib scope (finite real weighted Cauchy-Schwarz / inverse-Jensen core formalized in `TripleWeyl.inverse_jensen_cs` to model momentum variables alongside separate position-space potential bounds, and benchmarked with 5 separated $C^3$ bumps in `code/check_breakdown.py`) | ChatGPT (OpenAI) |

## Cross-Family Adversarial Priority Audit

Priority auditor model family: ChatGPT (OpenAI)
Audited works (theorem/page level and access levels):
- [FGDB12] Fang, Gilbert, Dai, Bernevig (arXiv:1111.7309, full PDF checked: classification Table I and $k\cdot p$ cubic Weyl Hamiltonians pp. 1-4): crystallographic point-group Weyl classification without massive gap weak-coupling asymptotics.
- [AMM17] Ahn, Mele, Min (arXiv:1609.08566, full PDF checked: unnumbered "Model" and "Optical conductivity" passages, pp. 1-2, eqs. (1) and (6)): massless multi-Weyl optical conductivity without bound-state expansions.
- [Hua16] Huang et al. (PubMed PMID 26787914, abstract checked): quadratic double-Weyl material realization.
- [Man24] Mandal (arXiv:2406.15350, full PDF checked: Section II-III BdG three-band triple-point Josephson Andreev states): three-band triple-point Andreev levels rather than monopole-3 scalar-well Birman-Schwinger asymptotics.
- [AZ05a], [AZ05b] Arazy, Zelenko (*Virtual Eigenvalues of the High Order Schrödinger Operator I & II*, ESI Preprints 1705 & 1706, 3 October 2005; full PDFs checked: Part I Section 5 Theorems 5.3 and 5.6 for bottom levels, Part II Theorems 3.3 and 4.2 for higher levels and odd-vs-even dimension distinction): scalar polyharmonic $(- \Delta)^m$ finite-rank extraction and power expansions when $2m > d$, without anisotropic $4\times 4$ Kramers spinor reduction, covariance-plus-Schur $c_1$, or integrable tail breakdown.
- [Zel15] Zelenko (arXiv:1505.07381, Theorems 4.1-4.2 full PDF checked): periodic Morse and Morse-Bott edges rather than massive triple-Weyl sixth-power law.
- [HHRV16] Hoang, Hundertmark, Richter, Vugalter (arXiv:1610.09891, Theorems 2.2-2.3 full PDF checked): scalar nonintegrable reciprocal and multi-zero multiplicity rather than spatial-tail accumulation at a single origin.
- [FHNS07] Frank, Hainzl, Naboko, Seiringer (arXiv:0704.3564, Section 3 full PDF checked), [HS08] Hainzl, Seiringer (arXiv:0808.3737, Theorems 1-2 full PDF checked), and [CM21] Cuenin, Merz (arXiv:2006.07110, Section 4 full PDF checked): codimension-one zero surfaces without 3D cubic point-edge covariance-Schur reduction.
- [Cue19] Cuenin (arXiv:1805.10648, Theorem 1.1 full PDF checked): bilayer graphene matrix eigenvalue bounds.
- [Sim76] Simon (doi:10.1016/0003-4916(76)90038-5, abstract checked; Birman-Schwinger reconstruction verified via [HS08] and [CM21]).
Scope note: Inspected theorem statements, proof bodies, and intermediate estimates across the specified works where full texts were accessible (and abstracts/secondary reconstructions for paywalled [Sim76] and [Hua16]); targeted literature comparison does not certify global priority across unsearched paywalled archives.
Verdict: CLEAR (scoped to the specified multi-Weyl, polyharmonic, and degenerate Birman-Schwinger literature above).
