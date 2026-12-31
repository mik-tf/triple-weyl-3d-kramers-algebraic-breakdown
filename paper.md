---
title: "Kramers-Protected Algebraic Weak-Coupling Law, Next-Order Covariance Coefficient, and Long-Range Breakdown in a Three-Dimensional Massive Triple-Weyl Semimetal"
author: "Michaël Perreault"
description: "For a 3D doubled cubic Dirac triple-Weyl Hamiltonian with real scalar well -vU, intrinsic spin-1/2 Kramers symmetry forces even multiplicity for gap eigenvalues without spatial symmetry, fourth-moment decay yields a sixth-power expansion with covariance-Schur coefficient c1, and L1 intersect L-infinity tails at beta in (5,6) bind infinitely many states."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Massive triple-Weyl algebraic weak-coupling law"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We study discrete gap eigenvalues of the four-component three-dimensional massive triple-Weyl operator $H(v) = (p_x^3 - 3 p_x p_y^2)\tau_x\sigma_x + (3 p_x^2 p_y - p_y^3)\tau_x\sigma_y + p_z\tau_x\sigma_z + D\tau_z - v U(x,y,z)I_4$ ($D > 0$, $v > 0$) on $L^2(\mathbb{R}^3;\mathbb{C}^4)$. First, intrinsic spin-$1/2$ time-reversal $\mathcal{T} = (I_\tau \otimes i\sigma_y)K$ ($\mathcal{T}^2 = -I_4$) commutes with $H(v)$ for every bounded real scalar $U$ without spatial symmetry, forcing even multiplicity for all gap eigenvalues and zero spin-Gram splitting on any $\mathcal{T}$-invariant $2\times 2$ block. Second, for bounded nonzero $U \ge 0$ with $\int_{\mathbb{R}^3}(1 + |x|^4)U < \infty$, $(-D,0]$ is empty for $v\|U\|_\infty < D$, exactly one Kramers pair emerges near $+D$ for small $v$ (with finite positive entry thresholds for higher indices), and $t = (D - E)^{1/6}$ satisfies $1/v = A t^{-1} + b + c_1 t + o(t)$, giving $\varepsilon(v) = A^6 v^6 [1 + 6bv + (21b^2 + 6Ac_1)v^2 + o(v^2)]$ with $b < 0$ and explicit covariance-plus-Schur coefficient $c_1$. Third, for $U(x) = (1 + \max(|x_\perp|,|z|^{1/3}))^{-\beta}$ with $5 < \beta < 6$, $U \in L^1(\mathbb{R}^3)\cap L^\infty(\mathbb{R}^3)$ yet $H(v)$ binds infinitely many levels for every $v > 0$. Three finite algebraic cores are formalized in Lean 4 alongside pure-Python symbolic, quadrature, and 3D FFT checks.

**Keywords.** triple-Weyl semimetal, Birman-Schwinger operator, Kramers degeneracy, weak-coupling bound states, anisotropic dispersion, Schur complement.

**MSC 2020.** 81Q10, 81Q15, 35P15, 47A10, 47B10.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822314](https://doi.org/10.5281/zenodo.25822314). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

Multi-Weyl semimetals generalize linear three-dimensional Weyl fermions by hosting anisotropic band touchings whose low-energy dispersion is nonlinear in the transverse plane $(p_x, p_y)$ and linear along the distinguished axis $p_z$ [FGDB12]. In the triple-Weyl case (monopole charge $\pm 3$), point-group symmetry stabilizes a cubic coupling $(p_x \pm i p_y)^3$ in the transverse plane paired with linear $p_z$ dispersion, producing a dramatically flattened $k_\perp^6 + k_z^2$ band structure near neutrality; optical conductivity and double-Weyl realizations have been investigated in [AMM17, Hua16], and Andreev bound states in triple-point junctions in [Man24]. When two opposite-chirality triple-Weyl nodes are coupled by a Dirac mass $D\tau_z$ ($D > 0$), the unperturbed four-component operator on $L^2(\mathbb{R}^3; \mathbb{C}^4)$ reads
$$H_0 := (p_x^3 - 3 p_x p_y^2)\tau_x\sigma_x + (3 p_x^2 p_y - p_y^3)\tau_x\sigma_y + p_z\tau_x\sigma_z + D\tau_z, \qquad H(v) := H_0 - v U(x) I_4, \tag{1.1}$$
where $p = -i\nabla$, $\tau_j$ and $\sigma_j$ are Pauli matrices acting on the orbital $\mathbb{C}^2_\tau$ and spin $\mathbb{C}^2_\sigma$ factors, and $U : \mathbb{R}^3 \to \mathbb{R}$ is a scalar potential well. Because $H_0(k)^2 = (|k_\perp|^6 + k_z^2 + D^2) I_4$ with $k_\perp = (k_x, k_y)$, the free spectrum is $(-\infty, -D] \cup [D, \infty)$, and the upper band edge $+D$ has inverse edge dispersion scaling like $(k_\perp^6 + k_z^2)^{-1}$: integrable at infinity in three dimensions yet non-integrable at the origin.

Threshold bound states in low-dimensional and degenerate-dispersion models have been studied via Birman-Schwinger reductions since Simon [Sim76], and extended to Fermi surfaces, degenerate hypersurfaces, periodic Morse-Bott edges, and scalar polyharmonic higher-order operators in [FHNS07, HS08, AZ05a, AZ05b, Zel15, HHRV16, Cue19, CM21]. Notably, the scalar higher-order Schrödinger expansions of Arazy and Zelenko [AZ05a, AZ05b] establish finite-rank reductions and odd-dimensional algebraic power asymptotics when $2m > d$, whereas the massive triple-Weyl Hamiltonian (1.1) combines an anisotropic three-dimensional $(k_\perp^6 + k_z^2)^{-1}$ four-component reduction whose $1/q$ Green singularity is globally ultraviolet-finite without a momentum cutoff, an exact antiunitary spin-$1/2$ time-reversal symmetry forcing scalar $2\times 2$ reductions for arbitrary bounded real scalar wells, an explicit transverse-covariance plus Schur coefficient $c_1$, and an explicit $L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$ tail counterexample.

A literature check conducted on 30 December 2026 across arXiv, Crossref, Zenodo, GitHub, Hexagon, and the local static Lean Zulip archive through 25 October 2026 (with OpenAlex returning HTTP 429 rate-limit errors during automated queries, and Google Scholar, MathSciNet, zbMATH, and live Zulip messages after 25 October 2026 not separately queried) found no prior proof of the Kramers-protected weak-coupling expansion, next-order covariance-plus-Schur coefficient, or anisotropic $L^1 \cap L^\infty$ infinite-binding counterexample for the operator (1.1).

Before stating the main theorems, we fix notation. Write $x = (x_\perp, z) \in \mathbb{R}^2 \times \mathbb{R}$, $k = (k_\perp, k_z) \in \mathbb{R}^2 \times \mathbb{R}$, $q(k) := |k_\perp|^6 + k_z^2$, and $d\nu(k) := (2\pi)^{-3}\,dk$. The unnormalized Fourier transform of an integrable function $f$ is $\widehat{f}(k) := \int_{\mathbb{R}^3} e^{-ik\cdot x} f(x)\,dx$. Whenever $U \ge 0$ is bounded with $0 < M := \int_{\mathbb{R}^3} U(x)\,dx < \infty$, set $W := \sqrt{U}$ and let $P$ be the rank-two orthogonal projection in $L^2(\mathbb{R}^3; \mathbb{C}^4)$ onto $\{ (W/\sqrt{M}) \otimes e_+ \otimes \chi : \chi \in \mathbb{C}^2 \}$, where $e_+ = (1, 0)^T$ spans the $+1$ eigenspace of $\tau_z$, and $Q := I - P$. On $(-D, D)$, write $\varepsilon := D - E \in (0, 2D)$, $t := \varepsilon^{1/6}$, and $s := D^2 - E^2 = \varepsilon(2D - \varepsilon)$.

```{=latex}
\begin{theorem}[Intrinsic Kramers degeneracy without spatial symmetry]\label{thm.kramers}
Let $D > 0$, $v \in \mathbb{R}$, and let $U \in L^\infty(\mathbb{R}^3; \mathbb{R})$ be any real-valued bounded potential, with no spatial symmetry assumed. Define the antiunitary operator $\mathcal{T} := (I_\tau \otimes i\sigma_y) K$ on $L^2(\mathbb{R}^3; \mathbb{C}^4)$, where $(Kf)(x) := \overline{f(x)}$. Then:
\begin{enumerate}[label=(\arabic*)]
\item $\mathcal{T}^2 = -I_4$ and $\mathcal{T} H(v) = H(v) \mathcal{T}$ on the self-adjoint domain $\mathcal{D}(H_0) = \{ \psi \in L^2(\mathbb{R}^3; \mathbb{C}^4) : (|k_\perp|^3 + |k_z|)\tilde{\psi}(k) \in L^2 \}$.
\item Every discrete eigenvalue $E \in (-D, D)$ of $H(v)$ has even multiplicity. Moreover, for every $\mathcal{T}$-invariant Hermitian $2 \times 2$ block $H_2$ satisfying $J \overline{H_2} = H_2 J$ with $J := i\sigma_y$, one has $H_2 = \frac{1}{2}(\mathrm{tr}\,H_2)I_2$; in particular, whenever $P$ (for $U \ge 0$, $0 < M < \infty$) and $B$ (under Theorem~\ref{thm.asymptotics}) are defined, their spin-Gram compressions on $\mathrm{ran}(P)$ are scalar at both leading and Schur order, and the isolated weak-coupling doublet of Theorem~\ref{thm.asymptotics} retains exact multiplicity two without spatial symmetry.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-kramers
label: PROVED
-->

The next theorem establishes the weak-coupling bound-state count and the three-term algebraic expansion under fourth-moment localization, identifying the exact next-order coefficient $c_1$ as the sum of an anisotropic transverse-covariance integral and a nonnegative Schur complement trace.

```{=latex}
\begin{theorem}[Localized two-state count and three-term algebraic expansion]\label{thm.asymptotics}
Suppose $D > 0$, $U \in L^\infty(\mathbb{R}^3)$ satisfies $U \ge 0$, $M = \int_{\mathbb{R}^3} U(x)\,dx > 0$, and $\int_{\mathbb{R}^3} (1 + |x|^4) U(x)\,dx < \infty$. Then:
\begin{enumerate}[label=(\arabic*)]
\item For $0 < v\|U\|_\infty < D$, the lower half-gap $(-D, 0]$ contains no spectrum of $H(v)$.
\item There exists $v_* > 0$ such that for every $v \in (0, v_*)$, $H(v)$ has a unique discrete eigenvalue $E(v) \in (-D, D)$, of exact multiplicity two (one Kramers pair), located near $+D$. Every higher ordered Birman-Schwinger threshold index $j \ge 3$ has a finite strictly positive entry coupling $v_j > 0$.
\item Setting $\varepsilon(v) := D - E(v)$ and $t := \varepsilon(v)^{1/6}$, as $v \to 0^+$ one has
\[\frac{1}{v} = \frac{A}{t} + b + c_1 t + o(t), \qquad \varepsilon(v) = A^6 v^6\Bigl[1 + 6bv + \bigl(21b^2 + 6 A c_1\bigr)v^2 + o(v^2)\Bigr], \tag{1.2}\]
where
\[A := (2D)^{5/6} M c_0, \quad c_0 := \frac{\Gamma(1/3)\Gamma(1/6)}{24\pi\sqrt{\pi}}, \quad b := \frac{2D}{M}\int_{\mathbb{R}^3}\frac{|\widehat{U}(k)|^2 - M^2}{q(k)}\,d\nu(k) < 0, \tag{1.3}\]
and, letting $\Sigma \in \mathbb{R}^{2\times 2}$ denote the transverse spatial covariance matrix of $U/M$, $\xi = (\xi_\perp, \xi_z)$, $q_\xi := |\xi_\perp|^6 + \xi_z^2$, and $B$ the subtracted regular Birman-Schwinger operator at $E = D$,
\[c_1 := 2 D M (2D)^{1/6}\int_{\mathbb{R}^3} \frac{\xi_\perp^T \Sigma \xi_\perp}{q_\xi(q_\xi + 1)}\,d\nu(\xi) + \frac{\mathrm{tr}_P(P B Q B P)}{2A}. \tag{1.4}\]
For the Gaussian benchmark $U(x) = e^{-|x|^2}$ with $D = 1$, $A \approx 1.10707666$, $b \approx -1.4653430204$, $c_{1,\mathrm{cov}} = \frac{2^{1/6}}{4}\Gamma(2/3)\Gamma(5/6) \approx 0.42892383$, and $c_{1,\mathrm{Schur}} \approx 0.04646399$, giving $c_1 \approx 0.47538782$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-asymptotics
label: PROVED
-->

Figure 1 illustrates Theorem 1.2 for the Gaussian potential $U(x) = e^{-|x|^2}$ at $D = 1$, comparing the subtracted scalar expectation $\langle f_0, K(E) f_0 \rangle - A t^{-1}$ and the $(m=0,3)$-sector Birman-Schwinger top eigenvalue $\lambda_1(E) - A t^{-1}$ against the linear slopes $c_{1,\mathrm{cov}}$ and $c_1$, together with the two-term and three-term normalized binding brackets.

![Three-term Birman-Schwinger asymptotics for Gaussian $U(x) = e^{-|x|^2}$ at $D = 1$. Panel (a) plots the subtracted scalar projection $\langle f_0, K(E) f_0 \rangle - A t^{-1}$ (blue circles, converging with covariance slope $c_{1,\mathrm{cov}} = 0.4289$ to $b = -1.4653$, dashed blue line) alongside the $(m=0,3)$-sector $4\times 4$ Birman-Schwinger eigenvalue $\lambda_1(E) - A t^{-1}$ (red squares, matching the combined covariance plus Schur slope $c_1 = 0.4754$, solid red line). Panel (b) compares the $(m=0,3)$-sector $4\times 4$ normalized binding energy $\varepsilon(v)/(A^6 v^6)$ (amber circles) against the leading $A^6 v^6$ constant (dotted gray), the two-term linear bracket $1 + 6bv$ (dashed blue), and the three-term quadratic bracket $1 + 6bv + (21b^2 + 6Ac_1)v^2$ (solid red).](figures/fig1_bs_asymptotics.pdf)

<!-- audio-description
Two-panel figure for Theorem 1.2 on Gaussian U = exp(-|x|^2) with D = 1. Panel (a) shows the subtracted Birman-Schwinger residual versus t = (D - E)^(1/6) from 0 to 0.34: blue circular scalar points follow the dashed blue line b + c1_cov * t with slope 0.4289 down to b = -1.4653 at t = 0, while red square (m=0,3)-sector eigenvalue points lie above it along the solid red line b + c1 * t with slope 0.4754. Panel (b) plots the normalized binding energy epsilon(v)/(A^6 v^6) against coupling v from 0 to 0.19: a dotted horizontal line at 1, a descending dashed blue two-term line 1 + 6*b*v, a parabolic solid red three-term curve 1 + 6*b*v + (21*b^2 + 6*A*c1)*v^2, and amber circles for the (m=0,3)-sector Birman-Schwinger values at v = 0.1036 and 0.1627.
-->

The fourth-moment localization hypothesis in Theorem 1.2 cannot be weakened to mere bounded integrability $U \in L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$, as the following tail counterexample demonstrates.

```{=latex}
\begin{theorem}[Long-range breakdown under mere $L^1 \cap L^\infty$ decay]\label{thm.breakdown}
Let $\rho(x) := \max(|x_\perp|, |z|^{1/3})$ be the anisotropic gauge on $\mathbb{R}^3$, and let $U_\beta(x) := (1 + \rho(x))^{-\beta}$ with $5 < \beta < 6$. Then:
\begin{enumerate}[label=(\arabic*)]
\item $U_\beta \in L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$, with $\|U_\beta\|_{L^\infty} = 1$ and exact norm $\|U_\beta\|_{L^1} = 10\pi\,\Gamma(5)\Gamma(\beta - 5)/\Gamma(\beta) < \infty$.
\item For every $v > 0$, $H(v) = H_0 - v U_\beta I_4$ possesses infinitely many discrete eigenvalues in $(0, D)$ accumulating at $+D$, and the finite-part integral defining $b$ in (1.3) diverges.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-breakdown
label: PROVED
-->

Figure 2 visualizes both the symmetry-free Kramers pairing of Theorem 1.1 on an asymmetric three-bump potential (at fixed gap energy $E = 0.999$) and the $R^{6-\beta}$ Rayleigh-quotient divergence driving Theorem 1.3.

![Kramers protection without spatial symmetry and anisotropic long-range breakdown. Panel (a) shows the top four fixed-energy grid crossing couplings $v_j(E=0.999) = 1/\lambda_j(E)$ computed on a $21^3$ 3D FFT grid for an asymmetric three-bump potential $U(x,y,z)$: exact Kramers pairs $v_1 = v_2 = 0.0529$ (blue) and $v_3 = v_4 = 2.3965$ (red, relative splitting below $10^{-13}$), separated by the fixed-energy grid window $v \in (v_1, v_3)$ (grid eigenvalues above $1/v$ at $E = 0.999$) and compared against the sufficient continuum lower-gap exclusion upper bound $D/\|U\|_\infty < 0.8171$ (dashed green, witness reciprocal $0.817045389$; discrete grid ratio $0.8379$). Panel (b) plots the quadrature lower-bound estimate $\mathrm{RQ}_{\mathrm{lb}}(R)$ for $U_{5.5} = (1+\rho)^{-5.5} \in L^1 \cap L^\infty$ at $s = R^{-6}$ (solid green), approaching on a log-log scale the exact $R^{6-\beta} = R^{+0.5}$ divergence slope (dashed gray).](figures/fig2_kramers_and_breakdown.pdf)

<!-- audio-description
Two-panel figure for Theorems 1.1 and 1.3. Panel (a) displays the first four fixed-energy (E = 0.999) 21^3 grid crossing couplings vj for an asymmetric three-bump well: blue paired dots at j = 1, 2 sit at v = 0.0529 and red paired dots at j = 3, 4 sit at v = 2.3965, with a dashed green horizontal line marking the sufficient continuum exclusion upper bound D/||U||_inf < 0.8171 and a vertical double-headed arrow marking the fixed-energy 2-state grid window v in (v1, v3) where exactly two grid eigenvalues exceed 1/v at E = 0.999. Panel (b) is a log-log plot of the quadrature Rayleigh quotient lower bound RQ_lb(R) versus anisotropic scale R from 2 to 128 for beta = 5.5, showing the solid green data curve approaching the dashed gray reference line of slope +0.5.
-->

The rest of the paper is organized as follows. Section 2 establishes self-adjointness, the intrinsic Kramers symmetry of Theorem 1.1, and the proof of Theorem 1.1(2). Section 3 develops the global $1/q$ Birman-Schwinger decomposition, proves lower-gap exclusion and finite-coupling counting, and derives the exact covariance and Schur coefficients in Theorem 1.2. Section 4 proves the anisotropic $L^1 \cap L^\infty$ breakdown of Theorem 1.3, and Section 5 summarizes the Lean 4 formalization and independent numerical verification suite.

# Intrinsic Kramers Symmetry and Spin Scalarity {#sec.kramers}

## Self-adjointness and cubic Dirac symbol {#sec.kramers.symbol}

In Fourier space, the unperturbed operator $H_0$ acts as multiplication by the $4 \times 4$ Hermitian matrix symbol
$$H_0(k) = a_1(k)\,\tau_x\sigma_x + a_2(k)\,\tau_x\sigma_y + k_z\,\tau_x\sigma_z + D\,\tau_z, \tag{2.1}$$
where $a_1(k) := k_x^3 - 3 k_x k_y^2 = \mathrm{Re}((k_x + i k_y)^3)$ and $a_2(k) := 3 k_x^2 k_y - k_y^3 = \mathrm{Im}((k_x + i k_y)^3)$. Writing $h_{\mathrm{kin}}(k) := a_1(k)\sigma_x + a_2(k)\sigma_y + k_z\sigma_z$, the Pauli anticommutation relations give
$$h_{\mathrm{kin}}(k)^2 = \bigl(a_1(k)^2 + a_2(k)^2 + k_z^2\bigr) I_2 = \bigl(|k_\perp|^6 + k_z^2\bigr) I_2 = q(k) I_2. \tag{2.2}$$
Since $\{\tau_x, \tau_z\} = 0$ and $\tau_x^2 = \tau_z^2 = I_2$, it follows that $H_0(k)^2 = (q(k) + D^2) I_4$. Consequently $H_0$ is self-adjoint on its maximal domain $\mathcal{D}(H_0) = \{ \psi \in L^2(\mathbb{R}^3; \mathbb{C}^4) : (1 + |k_\perp|^3 + |k_z|)\tilde{\psi} \in L^2 \}$, with purely essential spectrum $\sigma(H_0) = (-\infty, -D] \cup [D, \infty)$. For any real $U \in L^\infty(\mathbb{R}^3)$, $v U I_4$ is a bounded symmetric operator, so by the Kato-Rellich theorem $H(v) = H_0 - v U I_4$ is self-adjoint on $\mathcal{D}(H_0)$. Whenever $U \in L^2(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$ (or more generally when bounded $U(x) \to 0$ uniformly at infinity, by spatial truncation), $U(H_0 - E)^{-1}$ is compact as a norm limit of Hilbert-Schmidt frequency cutoffs, so Weyl's theorem preserves the essential spectrum $\sigma_{\mathrm{ess}}(H(v)) = (-\infty, -D] \cup [D, \infty)$.

## Proof of Theorem 1.1 {#sec.kramers.proof}

*Proof of Theorem \ref{thm.kramers}.* Let $J := i\sigma_y = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$ and $\mathcal{T} := (I_\tau \otimes J) K$. Because $J$ is real and orthogonal with $J^2 = -I_2$, we have $\mathcal{T}^2 = (I_\tau \otimes J)\overline{(I_\tau \otimes J)} K^2 = -I_4$, and $\mathcal{T}$ is antiunitary: $\langle \mathcal{T}u, \mathcal{T}v \rangle = \langle v, u \rangle$ for all $u, v \in L^2(\mathbb{R}^3; \mathbb{C}^4)$.

To verify $\mathcal{T} H(v) = H(v) \mathcal{T}$ on $\mathcal{D}(H_0)$, note first that $K$ preserves $\mathcal{D}(H_0)$ because $\widehat{K\psi}(k) = \overline{\widehat{\psi}(-k)}$ and changing variables $k \mapsto -k$ leaves the even weighted norm $\|(1 + |k_\perp|^3 + |k_z|)\widehat{\psi}\|_{L^2}$ invariant. Under $K$, each momentum component $p_j = -i\partial_j$ flips sign: $K p_j K = -p_j$. Since $a_1(p)$, $a_2(p)$, and $p_z$ are homogeneous odd polynomials in $(p_x, p_y, p_z)$, we have $K a_1(p) K = -a_1(p)$, $K a_2(p) K = -a_2(p)$, and $K p_z K = -p_z$. On the Pauli matrices, $\tau_x$ and $\tau_z$ are real and commute with $I_\tau$, while $J\overline{\sigma_j} J^{-1} = -\sigma_j$ for every $j \in \{x, y, z\}$ (since $\overline{\sigma_x} = \sigma_x$, $\overline{\sigma_y} = -\sigma_y$, $\overline{\sigma_z} = \sigma_z$, and $J \sigma_x (-J) = -\sigma_x$, $J(-\sigma_y)(-J) = -\sigma_y$, $J \sigma_z (-J) = -\sigma_z$). Multiplying the orbital, momentum, and spin signs yields
$$\mathcal{T} (a_1(p)\tau_x\sigma_x)\mathcal{T}^{-1} = (-a_1(p))\tau_x(-\sigma_x) = a_1(p)\tau_x\sigma_x,$$
and likewise for the $a_2(p)\tau_x\sigma_y$ and $p_z\tau_x\sigma_z$ terms, while $\mathcal{T}(D\tau_z)\mathcal{T}^{-1} = D\tau_z$. Finally, because $U$ is real-valued and scalar, $\mathcal{T}(-v U I_4)\mathcal{T}^{-1} = -v U I_4$ without any spatial symmetry hypothesis on $U$.

For any discrete eigenvalue $E \in (-D, D)$, the finite-dimensional eigenspace $\mathcal{E}_E := \ker(H(v) - E)$ is invariant under $\mathcal{T}$. If $\psi \in \mathcal{E}_E$ is nonzero, antiunitarity and $\mathcal{T}^2 = -I_4$ give
$$\langle \psi, \mathcal{T}\psi \rangle = \langle \mathcal{T}^2 \psi, \mathcal{T}\psi \rangle = -\langle \psi, \mathcal{T}\psi \rangle \implies \langle \psi, \mathcal{T}\psi \rangle = 0.$$
Restricting inductively to $\{\psi, \mathcal{T}\psi\}^\perp \cap \mathcal{E}_E$ (which remains $\mathcal{T}$-invariant) shows that $\dim_\mathbb{C}\mathcal{E}_E$ is even.

Finally, let $H_2 = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathbb{C}^{2\times 2}$ satisfy $H_2^* = H_2$ and $J\overline{H_2} = H_2 J$. Hermiticity implies $a, d \in \mathbb{R}$ and $c = \overline{b}$. Computing both sides of $J\overline{H_2} = H_2 J$ gives
$$J\overline{H_2} = \begin{pmatrix} \overline{c} & \overline{d} \\ -\overline{a} & -\overline{b} \end{pmatrix} = \begin{pmatrix} b & d \\ -a & -c \end{pmatrix}, \qquad H_2 J = \begin{pmatrix} -b & a \\ -d & c \end{pmatrix}.$$
Equating the $(0,0)$ and $(0,1)$ entries forces $b = -b$ and $d = a$, hence $b = c = 0$ and $H_2 = a I_2 = \frac{1}{2}(\mathrm{tr}\,H_2)I_2$. Whenever $P$ (for $U \ge 0$ with $0 < M < \infty$) and $B$ (under Theorem~\ref{thm.asymptotics}) are defined, $\mathcal{T}$ commutes with $H_0$, $W$, and $P$, so the compressions $P K(E) P$ and $P B Q B P$ (and the Hermitian Schur reduction whenever defined) on the two-dimensional spinor space $\mathrm{ran}(P)$ satisfy $J\overline{H_2} = H_2 J$. Thus the two components of the isolated weak pair satisfy the same scalar equation whenever this Schur reduction is defined. Note that the spin-Gram matrix $P B P$ itself need not vanish (indeed $P B P = b P \neq 0$); rather, its eigenvalue splitting is identically zero. This proves Theorem \ref{thm.kramers}. $\square$

# Global Birman-Schwinger Expansion and Covariance-Schur Coefficient {#sec.asymptotics}

## Compactness and lower-gap exclusion {#sec.asymptotics.gap}

For $U \in L^\infty(\mathbb{R}^3)$ with $U \ge 0$, $U \in L^1(\mathbb{R}^3)$, and $E \in (-D, D)$, define the bounded self-adjoint Birman-Schwinger operator on $L^2(\mathbb{R}^3; \mathbb{C}^4)$ by
$$K(E) := W (H_0 - E)^{-1} W, \qquad W := \sqrt{U}. \tag{3.1}$$
In momentum space, $(H_0(k) - E)^{-1} = (q(k) + s)^{-1}(H_0(k) + E I_4)$ with $s = D^2 - E^2 > 0$. By the standard Birman-Schwinger principle, $E \in (-D, D)$ is an eigenvalue of $H(v) = H_0 - v U I_4$ of multiplicity $m$ if and only if $1/v$ is an eigenvalue of $K(E)$ of multiplicity $m$.

```{=latex}
\begin{lemma}[Compactness, strict monotonicity, and lower-gap exclusion]\label{lem.gap}
Assume $U \in L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$ with $U \ge 0$ and $M = \int_{\mathbb{R}^3} U > 0$. Then:
\begin{enumerate}[label=(\arabic*)]
\item For every $E \in (-D, D)$, $K(E)$ is compact on $L^2(\mathbb{R}^3; \mathbb{C}^4)$ and depends norm-continuously and real-analytically on $E \in (-D, D)$, with $\partial_E K(E) = W(H_0 - E)^{-2} W > 0$ on $\ker(W)^\perp$.
\item If $0 < v \|U\|_\infty < D$, then $(-D, 0] \cap \sigma(H(v)) = \emptyset$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-gap
label: PROVED
-->

*Proof of Lemma \ref{lem.gap}.* (1) For any $R > 0$, let $\chi_R(p)$ be the Fourier multiplier projecting onto $\{|k| \le R\}$. Since $W \in L^2(\mathbb{R}^3)$ and $\chi_R \in L^2(\mathbb{R}^3)$ in momentum variables, the product $W\chi_R(p)$ is Hilbert-Schmidt, while $(H_0 - E)^{-1} W$ is bounded; hence $W\chi_R(p)(H_0 - E)^{-1} W$ is Hilbert-Schmidt. Writing $L(k) := \sqrt{q(k) + D^2}$, $(H_0(k) - E)^2$ has minimum eigenvalue $(L(k) - |E|)^2$, so the exact resolvent operator norm at momentum $k$ is $(L(k) - |E|)^{-1} = (L(k) + |E|)/(q(k) + s)$. The high-momentum remainder therefore satisfies
$$\|W(1 - \chi_R(p))(H_0 - E)^{-1} W\| \le \|U\|_\infty \sup_{|k| > R} \frac{\sqrt{q(k) + D^2} + |E|}{q(k) + s} \to 0 \quad (R \to \infty).$$
Thus $K(E)$ is a norm limit of Hilbert-Schmidt operators, hence compact. Analyticity in $E \in (-D, D)$ and $\partial_E K(E) = W(H_0 - E)^{-2} W$ follow directly from the resolvent identity, with $\langle \psi, W(H_0 - E)^{-2} W \psi \rangle = \|(H_0 - E)^{-1} W\psi\|^2 > 0$ whenever $W\psi \neq 0$. Moreover, for $E_1 < E_2$ and any $j \ge 1$ such that $\mu_j(K(E_1)) > 0$, restricting the integrated derivative $K(E_2) - K(E_1) = \int_{E_1}^{E_2} W(H_0 - E)^{-2} W\,dE$ to the finite-dimensional span of the first $j$ positive eigenvectors at $E_1$ (which lies inside $(\ker W)^\perp$ and has compact unit sphere) yields a uniform strictly positive lower bound, forcing $\mu_j(K(E_2)) > \mu_j(K(E_1))$ strictly.

(2) Let $\Pi_+$ and $\Pi_-$ denote the spectral projections of $H_0$ onto $[D, \infty)$ and $(-\infty, -D]$. For $E \in (-D, 0]$, on $\Pi_+$ one has $0 < (H_0 - E)^{-1} \le (D - E)^{-1} \le D^{-1}$, while on $\Pi_-$ one has $(-D - E)^{-1} I \le (H_0 - E)^{-1}|_{\Pi_-} \le 0$. Hence for every $\psi \in L^2(\mathbb{R}^3; \mathbb{C}^4)$,
$$\langle \psi, K(E)\psi \rangle \le \langle W\psi, (H_0 - E)^{-1}\Pi_+ W\psi \rangle \le \frac{1}{D}\|W\psi\|^2 \le \frac{\|U\|_\infty}{D}\|\psi\|^2.$$
Therefore $\sup \sigma(K(E)) \le \|U\|_\infty / D < 1/v$ whenever $v\|U\|_\infty < D$, excluding any eigenvalue in $(-D, 0]$. $\square$

## Global $1/q$ subtraction and fourth-moment remainder {#sec.asymptotics.decomp}

Unlike parabolic two-dimensional models where the inverse dispersion diverges at large momentum, for the massive triple-Weyl operator the inverse edge dispersion $1/q(k) = (|k_\perp|^6 + k_z^2)^{-1}$ is integrable at infinity in $\mathbb{R}^3$ (while the integrated band-edge volume scales as $\varepsilon^{5/6}$ and the density of states as $\varepsilon^{-1/6}$). Specifically, integrating over $k_z \in \mathbb{R}$ first gives globally for every $s > 0$:
$$\int_{\mathbb{R}^3}\frac{d\nu(k)}{q(k) + s} = \frac{1}{(2\pi)^2}\int_0^\infty k_\perp\,dk_\perp \int_{-\infty}^\infty \frac{dk_z}{k_\perp^6 + k_z^2 + s} = \frac{1}{4\pi}\int_0^\infty \frac{r\,dr}{\sqrt{r^6 + s}} = \frac{s^{-1/6}}{24\pi}\int_0^\infty u^{-2/3}(u + 1)^{-1/2}\,du = c_0 s^{-1/6}, \tag{3.2}$$
where $u = r^6/s$, $B(1/3, 1/6) = \Gamma(1/3)\Gamma(1/6)/\Gamma(1/2)$, and $c_0 = \frac{\Gamma(1/3)\Gamma(1/6)}{24\pi\sqrt{\pi}}$.

Because $1/q(k)$ diverges at $k = 0$, we subtract the constant-ket projection $P$ at positive $s > 0$ after symmetrizing under $k \mapsto -k$, before passing to $s \to 0^+$. Write $(H_0(k) - E)^{-1} = (q(k) + s)^{-1}\begin{pmatrix} (D+E)I_2 & h_{\mathrm{kin}}(k) \\ h_{\mathrm{kin}}(k) & (-D+E)I_2 \end{pmatrix}$. We define the bounded self-adjoint regular operator $B$ by its orbital blocks $\mathbb{C}^2_\tau = \mathrm{span}\{e_+\} \oplus \mathrm{span}\{e_-\}$. For $\varphi_+, \psi_+ \in L^2(\mathbb{R}^3; \mathbb{C}^2)$ in the upper orbital, set $F(k) := \overline{\widehat{W\varphi_+}(k)}\,\widehat{W\psi_+}(k)$ and $F_e(k) := \frac{1}{2}(F(k) + F(-k)) - F(0)$, so that in position variables $F_e(k)$ corresponds to the real even kernel $\cos(k\cdot(x - y)) - 1$; because $|1 - \cos(k\cdot(x-y))| \le \frac{1}{2}|k|^2 |x - y|^2$, the subtracted upper-upper form
$$\langle \varphi_+, B_{++}\psi_+ \rangle := 2D \int_{\mathbb{R}^3} \frac{\frac{1}{2}\bigl(\overline{\widehat{W\varphi_+}(k)}\,\widehat{W\psi_+}(k) + \overline{\widehat{W\varphi_+}(-k)}\,\widehat{W\psi_+}(-k)\bigr) - \overline{\widehat{W\varphi_+}(0)}\,\widehat{W\psi_+}(0)}{q(k)}\,d\nu(k) \tag{3.3}$$
converges absolutely for all $\varphi_+, \psi_+ \in L^2(\mathbb{R}^3; \mathbb{C}^2)$ (defining a bounded self-adjoint compact operator). For the kinetic off-diagonal blocks, define $B_{+-} = B_{-+}^*$ as the sum of the low-frequency ($|k| \le 1$) Hilbert-Schmidt integral kernel $W(x)\bigl(\int_{|k|\le 1} e^{ik\cdot(x-y)} h_{\mathrm{kin}}(k)/q(k)\,d\nu(k)\bigr)W(y)$ (convergent since $\int_{|k|\le 1} \|h_{\mathrm{kin}}(k)\|/q(k)\,d\nu(k) = \int_{|k|\le 1} q(k)^{-1/2}\,d\nu(k) < \infty$) and the high-frequency ($|k| > 1$) bounded multiplier sandwich $W (\chi_{>1} h_{\mathrm{kin}}/q)(p) W$, and set the lower-lower block $B_{--} := 0$ at $E = D$.

```{=latex}
\begin{lemma}[Global asymptotic expansion of $K(E)$]\label{lem.k_exp}
Under the hypotheses of Theorem~\ref{thm.asymptotics}, let $t = \varepsilon^{1/6} = (D - E)^{1/6}$. Then $B$ is a bounded self-adjoint compact operator on $L^2(\mathbb{R}^3; \mathbb{C}^4)$, and as $t \to 0^+$:
\[\Bigl\| K(E) - \frac{A}{t} P - B \Bigr\| = O(t), \qquad A = (2D)^{5/6} M c_0. \tag{3.4}\]
\end{lemma}
```

<!-- statement
id: lem-k-exp
label: PROVED
-->

*Proof of Lemma \ref{lem.k_exp}.* First split $K_{++}(E) - \frac{A}{t} P - B_{++}$. Using $s = 2D\varepsilon - \varepsilon^2 = 2D t^6(1 - t^6/(2D))$, we have $(D + E) c_0 s^{-1/6} = (2D - t^6) c_0 (2D)^{-1/6} t^{-1} (1 + O(t^6)) = (2D)^{5/6} c_0 t^{-1} + O(t^5)$. For any $\psi_+, \varphi_+ \in L^2(\mathbb{R}^3; \mathbb{C}^2)$, because $q(-k) = q(k)$ is even, $\langle \varphi_+, K_{++}(E)\psi_+ \rangle = (D + E)\int_{\mathbb{R}^3} \frac{\frac{1}{2}(F(k) + F(-k))}{q(k) + s}\,d\nu(k)$. Subtracting $\frac{D + E}{q(k) + s} F(0)$ isolates the rank-two singular piece $(D+E)M c_0 s^{-1/6} P = (A/t + O(t^5))P$. Because $\int F_e(k)/(q+s)\,d\nu = \int F_e(k)/q\,d\nu - \int F_e(k) s/(q(q+s))\,d\nu$, the difference between the regularized remainder and $B_{++}$ equals
$$\langle \varphi_+, (K_{++}(E) - (D+E)M c_0 s^{-1/6}P - B_{++})\psi_+ \rangle = -\int_{\mathbb{R}^3} F_e(k)\left(\frac{2Ds}{q(k)(q(k)+s)} + \frac{\varepsilon}{q(k)+s}\right)d\nu(k).$$
By (3.2) and $|F_e(k)| \le 2 \|W\|_2^2 \|\varphi_+\|_2 \|\psi_+\|_2$, the $\varepsilon/(q+s)$ summand has operator norm bounded globally by $O(\varepsilon s^{-1/6}) = O(t^5)$. For the $-2Ds/(q(q+s))$ summand in position variables, writing $f(x) = W(x)\psi_+(x)$ and $g(x) = W(x)\varphi_+(x)$ inserts $(\cos(k\cdot(x-y)) - 1)$, obeying $|1 - \cos(k\cdot(x - y))| \le \frac{1}{2}|k|^2 |x - y|^2$. Hence the low-momentum ball $\{|k| \le 1\}$ contributes a kernel bounded pointwise by
$$|K_\Delta(x, y; s)| \le D W(x) W(y) |x - y|^2 \int_{|k|\le 1} \frac{s\,|k|^2}{q(k)(q(k) + s)}\,d\nu(k).$$
Because $|x - y|^4 \le 8(|x|^4 + |y|^4)$ and $\int_{\mathbb{R}^3} (1 + |x|^4) U(x)\,dx < \infty$, the position kernel $W(x)W(y)|x - y|^2$ lies in $L^2(\mathbb{R}^3 \times \mathbb{R}^3)$ with Hilbert-Schmidt norm squared bounded by $16 M \int_{\mathbb{R}^3} |x|^4 U(x)\,dx < \infty$ (per spin component). To bound the low-momentum integral, enclose $\{|k| \le 1\} \subset \{r \le 1, k_z \in \mathbb{R}\}$ with $r = |k_\perp|$ and $|k|^2 = r^2 + k_z^2$; integrating over $k_z \in \mathbb{R}$ first gives
$$s\int_{r\le 1}\int_{-\infty}^\infty \frac{r^2 + k_z^2}{(r^6 + k_z^2)(r^6 + k_z^2 + s)}\,dk_z\,r\,dr \le \pi \int_0^1 r^3 \left(\frac{1}{r^3} - \frac{1}{\sqrt{r^6 + s}}\right)dr + \pi s \int_0^1 \frac{r\,dr}{\sqrt{r^6 + s}} = O(s^{1/6}) + O(s^{5/6}) = O(t),$$
since setting $r = s^{1/6} u$ in the first term yields $s^{1/6}\int_0^\infty (1 - u^3/\sqrt{u^6+1})\,du < \infty$. On $\{|k| > 1\}$, $\frac{s}{q(k)(q(k)+s)} \le \frac{s}{q(k)^2}$ is integrable against $d\nu(k)$ with norm $O(s) = O(t^6)$.

For the lower-lower block, $\|K_{--}(E)\| = \varepsilon \|W(q + s)^{-1} W\| = O(\varepsilon s^{-1/6}) = O(t^5)$. For the kinetic off-diagonal blocks $K_{+-}(E)$ and $K_{-+}(E)$, enclosing $\{|k| \le 1\} \subset \{|k_\perp| \le 1, k_z \in \mathbb{R}\}$ and integrating over $k_z$ with $\sqrt{q(k)}/(q(k)+s) \le q(k)^{-1/2}$ yields
$$s\int_{|k|\le 1}\frac{\sqrt{q(k)}}{q(k)(q(k) + s)}\,d\nu(k) \le C_2 s \int_0^1 r\,dr \int_{-\infty}^\infty \frac{dk_z}{\sqrt{r^6 + k_z^2}(r^6 + k_z^2 + s)} = O(s^{1/3}) = O(t^2),$$
controlling $\|K_{+-}(E) - B_{+-}\| \le \|U\|_{L^1} O(t^2) + \|U\|_{L^\infty} \sup_{|k|>1} \frac{s\sqrt{q}}{q(q+s)} = O(t^2)$. Boundedness and compactness of $B$ follow identically from the local Hilbert-Schmidt bound on $\{|k| \le 1\}$ and bounded multiplier decay on $\{|k| > 1\}$. $\square$

## Two-state count, higher thresholds, and covariance-Schur coefficient {#sec.asymptotics.c1}

We now complete the proof of Theorem \ref{thm.asymptotics}.

*Proof of Theorem \ref{thm.asymptotics}.* Part (1) is Lemma \ref{lem.gap}(2). For part (2), by Lemma \ref{lem.k_exp}, $K(E) = \frac{A}{t} P + B + R(E)$ with $\mathrm{rank}(P) = 2$ and $\|B\| + \|R(E)\| \le C_B$ uniformly for $E \in [E_0, D)$ near $+D$. Fix any $E_0 \in (0, D)$ with $A/(D - E_0)^{1/6} > C_B$. For $v < \min\bigl(D/\|U\|_\infty, (D - E_0)/\|U\|_\infty, 1/(2C_B)\bigr)$, Lemma \ref{lem.gap}(2) excludes $(-D, 0]$ and $\|K(E)\| \le \|U\|_\infty/(D - E_0) < 1/v$ excludes $[0, E_0]$. On $[E_0, D)$, the min-max principle gives $\mu_3(K(E)) \le \|Q K(E) Q\| \le C_B < 1/v$ for all $E \in [E_0, D)$, whereas $\mu_1(K(E)) = \mu_2(K(E)) = A/t + O(1) \to +\infty$ as $E \uparrow D$. By strict monotonicity of $K(E)$ (Lemma \ref{lem.gap}(1)) and Theorem \ref{thm.kramers}, $H(v)$ has a unique discrete eigenvalue $E(v)$ of exact multiplicity two for all sufficiently small $v$. Moreover, for each $j \ge 1$, Cauchy-Schwarz interlacing on $Q\mathcal{H}$ gives $\mu_{j+2}(K(E)) \le \mu_j(Q K(E) Q) \to \mu_j(Q B Q)$ as $E \uparrow D$. Conversely, letting $C := \|B\| + \sup_{[E_0, D)}\|R(E)\|$, writing $L_t := A/t - C$, and bounding the cross term $2\,\mathrm{Re}\langle u, K(E) w \rangle$ on $P\mathcal{H} \oplus \mathrm{span}(\text{first } j \text{ positive modes of } Q B Q)$ from below by $-\frac{L_t}{2}\|u\|^2 - \frac{2C^2}{L_t}\|w\|^2$ yields $\lim_{E \uparrow D} \mu_{j+2}(K(E)) = \mu_j(Q B Q)$. Because $K(0)$ restricted to the upper-orbital infinite-dimensional subspace $L^2(\{U > 0\})$ (modulo null sets) equals $W D (q + D^2)^{-1} W > 0$, monotonicity implies $\mu_{j+2}(K(E)) \ge \mu_{j+2}(K(0)) > 0$ for every $E \in (0, D)$, yielding finite positive entry couplings $v_{j+2} = (\mu_j(Q B Q))^{-1} > 0$ for all higher indices.

For part (3), project the eigenvalue equation $K(E)\psi = \lambda\psi$ ($\lambda = 1/v$) onto $\mathrm{ran}(P)$ and $\mathrm{ran}(Q)$ with $\psi = u + w$, $u = P\psi$, $w = Q\psi$:
$$\bigl(P K(E) P + P K(E) Q (\lambda - Q K(E) Q)^{-1} Q K(E) P\bigr) u = \lambda u. \tag{3.5}$$
On $\mathrm{ran}(P)$, writing $f_\chi := (W/\sqrt{M})\otimes e_+ \otimes \chi$ ($\|\chi\| = 1$) and $f_0 := f_{e_\uparrow}$, equation (3.3) yields
$$\langle f_\chi, P B P f_\chi \rangle = \frac{2D}{M}\int_{\mathbb{R}^3}\frac{|\widehat{U}(k)|^2 - M^2}{q(k)}\,d\nu(k) = b.$$
Since $|\widehat{U}(k)|^2 \le M^2$ with strict inequality on a set of positive measure (as $U \in L^1 \cap L^\infty$, $U \ge 0$, $M > 0$ implies $\widehat{U}(k) \to 0$ as $|k| \to \infty$), we have $b < 0$ strictly.

Next we extract the $O(t)$ term of $P K(E) P - \frac{A}{t} P - b P$. Because $s = 2D t^6 - t^{12}$ and $D + E = 2D - t^6$, the singular prefactor differs from $A/t$ only by $O(t^5)$, and the subtracted remainder in $P K(E) P$ equals
$$\frac{2D}{M}\int_{\mathbb{R}^3}\bigl(|\widehat{U}(k)|^2 - M^2\bigr)\left(\frac{1}{q(k)+s} - \frac{1}{q(k)}\right)\,d\nu(k) + O(t^5) = \frac{2D}{M}\int_{\mathbb{R}^3}\frac{M^2 - |\widehat{U}(k)|^2}{q(k)(q(k)+s)}\,s\,d\nu(k) + O(t^5).$$
Since $\int (1 + |x|^4) U < \infty$, $\widehat{U} \in C^4(\mathbb{R}^3)$ and $|\widehat{U}(k)|^2$ is even in $k$, so expanding around $k = 0$ gives
$$M^2 - |\widehat{U}(k)|^2 = M^2\bigl(k_\perp^T \Sigma k_\perp + 2 k_\perp^T \sigma_{\perp z} k_z + \sigma_{zz} k_z^2\bigr) + O(|k|^4),$$
where $\Sigma \in \mathbb{R}^{2\times 2}$ is the transverse covariance matrix of $U/M$. Under the anisotropic dilation $k = (s^{1/6}\xi_\perp, s^{1/2}\xi_z)$, one has $d\nu(k) = s^{5/6} d\nu(\xi)$, $q(k) = s q_\xi$, and $s \cdot k_\perp^T \Sigma k_\perp / (q(k)(q(k)+s))\,d\nu(k) = s^{1/6} \frac{\xi_\perp^T \Sigma \xi_\perp}{q_\xi(q_\xi + 1)}\,d\nu(\xi)$. Notice that the cross term $k_\perp^T \sigma_{\perp z} k_z$ integrates to zero by oddness in $k_z$, the $\sigma_{zz} k_z^2$ term satisfies $k_z^2 \le q(k)$ and contributes $O(s^{5/6}) = O(t^5)$, and the Taylor remainder error is controlled on $\{|k| \le 1\}$ by $|k|^4 \le 4 q(k)^{2/3}$, contributing $O(s^{1/2}) = O(t^3)$, while on $\{|k| > 1\}$ the exact integrand difference $M^2 - |\widehat{U}(k)|^2 - M^2(k_\perp^T \Sigma k_\perp + \sigma_{zz} k_z^2)$ has quadratic growth $O(1 + |k|^2)$ divided by $q(k)^2$, which is $L^1(\{|k| > 1\})$ and contributes $O(s) = O(t^6)$. Using $s^{1/6} = (2D)^{1/6} t + O(t^7)$, we obtain $P K(E) P = \bigl(A t^{-1} + b + c_{1,\mathrm{cov}}\,t + O(t^3)\bigr) P$, where
$$c_{1,\mathrm{cov}} := 2 D M (2D)^{1/6}\int_{\mathbb{R}^3}\frac{\xi_\perp^T \Sigma \xi_\perp}{q_\xi(q_\xi + 1)}\,d\nu(\xi). \tag{3.6}$$

For the Schur complement term in (3.5), note that $P (\frac{A}{t} P) Q = 0$, so by Lemma \ref{lem.k_exp}, $P K(E) Q = P B Q + O(t)$ and $Q K(E) P = Q B P + O(t)$, while on $\mathrm{ran}(Q)$, $\lambda = \frac{A}{t} + O(1)$ and $\|Q K(E) Q\| = O(1)$ imply $(\lambda - Q K(E) Q)^{-1} = \frac{t}{A} I_Q + O(t^2)$. Multiplying these gives
$$P K(E) Q (\lambda - Q K(E) Q)^{-1} Q K(E) P = \frac{t}{A}\,P B Q B P + O(t^2). \tag{3.7}$$
By Theorem \ref{thm.kramers}(2), the Hermitian $2\times 2$ matrix $P B Q B P$ on $\mathrm{ran}(P)$ commutes with $J K$ and hence equals $\frac{1}{2}\mathrm{tr}_P(P B Q B P) P$. Combining (3.5), (3.6), and (3.7) yields
$$\frac{1}{v} = \frac{A}{t} + b + c_1 t + o(t), \qquad c_1 = c_{1,\mathrm{cov}} + \frac{\mathrm{tr}_P(P B Q B P)}{2A}.$$
From $1/v = A/t + O(1)$, we obtain $t/v \to A$ and setting $X := t/(Av)$ yields $X = 1 + bvX + A c_1 v^2 X^2 + o(v^2)$. Iterating twice gives $X = 1 + bv + (b^2 + Ac_1)v^2 + o(v^2)$, and in $\mathbb{R}[v]/(v^3)$ expanding $X_0^6 \bmod v^3$ yields $\varepsilon(v) = t^6 = A^6 v^6 [1 + 6bv + (21b^2 + 6Ac_1)v^2 + o(v^2)]$.

For the Gaussian benchmark $U(x) = e^{-|x|^2}$ ($D = 1$), we have $M = \pi^{3/2}$, $\widehat{U}(k) = M e^{-|k|^2/4}$, $\Sigma = \frac{1}{2} I_2$, and integrating out $k_z$ in (1.3) via $\int_{-\infty}^\infty e^{-k_z^2/2}(r^6 + k_z^2)^{-1}\,dk_z = \pi r^{-3} e^{r^6/2}\mathrm{erfc}(r^3/\sqrt{2})$ gives
$$b = \frac{\sqrt{\pi}}{2}\int_0^\infty \frac{e^{(r^6 - r^2)/2}\mathrm{erfc}(r^3/\sqrt{2}) - 1}{r^2}\,dr \approx -1.4653430204,$$
while integrating $k_z$ in (1.4) yields $c_{1,\mathrm{cov}} = \frac{2^{1/6}}{4}\Gamma(2/3)\Gamma(5/6) \approx 0.42892383$, and direct $s = 0$ evaluation gives $c_{1,\mathrm{Schur}} = \|Q B f_0\|^2 / A \approx 0.04646399$, so $c_1 \approx 0.47538782$. $\square$

# Long-Range Breakdown Under Mere $L^1 \cap L^\infty$ Decay {#sec.breakdown}

We now prove Theorem \ref{thm.breakdown}, showing that $U \in L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$ is insufficient to preserve finite bound-state count or finiteness of $b$.

*Proof of Theorem \ref{thm.breakdown}.* (1) For the anisotropic gauge $\rho(x) = \max(|x_\perp|, |z|^{1/3})$, the sublevel set $\{\rho \le R\} = \{|x_\perp| \le R\} \times \{|z| \le R^3\}$ is a cylinder of volume $V(R) = (\pi R^2)(2 R^3) = 2\pi R^5$. By the layer-cake formula, for any $\beta > 5$,
$$\|U_\beta\|_{L^1(\mathbb{R}^3)} = \int_0^\infty (1 + R)^{-\beta}\,V'(R)\,dR = 10\pi \int_0^\infty \frac{R^4}{(1 + R)^\beta}\,dR = 10\pi\,\frac{\Gamma(5)\Gamma(\beta - 5)}{\Gamma(\beta)} < \infty,$$
while $\|U_\beta\|_{L^\infty} = U_\beta(0) = 1$.

(2) Fix any integer $N \ge 1$, any $v > 0$, and any lower energy level $a \in [0, D)$. Because $K(a)$ is compact (Lemma \ref{lem.gap}(1)), $m := \mathrm{rank}\,\mathbf{1}_{[1/v, \infty)}(K(a)) < \infty$ is finite. Fix $m + N$ smooth normalized bumps $\phi_{0,1}, \dots, \phi_{0,m+N} \in C_c^\infty(S_1)$ with pairwise disjoint supports in the unit anisotropic annulus $S_1 := \{ (x_\perp, z) : 1 \le |x_\perp| \le 3,\; 1 \le z \le 27 \}$. Every normalized linear combination $\phi = \sum_{j=1}^{m+N} c_j \phi_{0,j}$ ($\sum_{j=1}^{m+N} |c_j|^2 = 1$) satisfies $\|\phi\|_{L^2} = 1$ and $\langle \phi, q(p)\phi \rangle \le C_{m+N} := \sum_{j=1}^{m+N} \langle \phi_{0,j}, q(p)\phi_{0,j} \rangle$ uniformly in $(c_j)$ by Cauchy-Schwarz. For $R > \max(1, (D^2 - a^2)^{-1/6})$, define the anisotropic $R$-rescalings $\phi_{R,j}(x_\perp, z) := R^{-5/2}\phi_{0,j}(x_\perp/R, z/R^3)$ and $\phi_R = \sum_{j=1}^{m+N} c_j \phi_{R,j}$. Then $\|\phi_R\|_{L^2} = 1$ and $\langle \phi_R, q(p)\phi_R \rangle \le C_{m+N} R^{-6}$. On $\mathrm{supp}(\phi_R)$, one has $\rho(x) \le 3R$, so $U_\beta(x) \ge (1 + 3R)^{-\beta} \ge (4R)^{-\beta}$. Setting $f_R := W_\beta^{-1}\phi_R \otimes e_+ \otimes e_\uparrow$ with $W_\beta = \sqrt{U_\beta}$, disjointness of supports gives $\|f_R\|_{L^2}^2 = \sum_{j=1}^{m+N} |c_j|^2 \|W_\beta^{-1}\phi_{R,j}\|_{L^2}^2 \le (4R)^\beta$. At $s = R^{-6}$ (so $E_R := \sqrt{D^2 - R^{-6}} \in (a, D)$), we have $\langle f_R, K(E_R) f_R \rangle = (D + E_R)\langle \phi_R, (q(p) + s)^{-1}\phi_R \rangle$, and by the weighted Cauchy-Schwarz inequality $\langle \phi_R, (q(p) + s)^{-1}\phi_R \rangle \ge \|\phi_R\|_2^4 / \langle \phi_R, (q(p) + s)\phi_R \rangle$, every nonzero vector in the $(m+N)$-dimensional subspace $\mathrm{span}\{W_\beta^{-1}\phi_{R,1}\otimes e_+ \otimes e_\uparrow, \dots, W_\beta^{-1}\phi_{R,m+N}\otimes e_+ \otimes e_\uparrow\}$ obeys
$$\frac{\langle f_R, K(E_R) f_R \rangle}{\|f_R\|_{L^2}^2} \ge \frac{D}{(4R)^\beta (C_{m+N} + 1) R^{-6}} = \frac{D}{4^\beta (C_{m+N} + 1)}\,R^{6 - \beta}. \tag{4.1}$$
Because $5 < \beta < 6$, choosing $R$ sufficiently large makes $\mu_{m+N}(K(E_R)) \ge \frac{D}{4^\beta (C_{m+N} + 1)} R^{6-\beta} > 1/v$. By definition of $m$, $\mu_{m+N}(K(a)) < 1/v < \mu_{m+N}(K(E_R))$; hence continuity and strict monotonicity (Lemma \ref{lem.gap}(1)) force the branches $\mu_{m+1}(K(E)), \dots, \mu_{m+N}(K(E))$ each to cross $1/v$ at least once inside $(a, E_R) \subset (a, D)$. By the Birman-Schwinger principle, $H(v)$ binds at least $N$ eigenvalues in $(a, D)$ (counted with multiplicity); since every interior eigenvalue has finite multiplicity and $a \in [0, D)$ is arbitrary, infinitely many distinct discrete eigenvalues accumulate at $+D$.

Finally, in position space, writing $|\widehat{U}_\beta(k)|^2 - M^2 = \iint U_\beta(x) U_\beta(y)(\cos(k\cdot(x - y)) - 1)\,dx\,dy$ and interchanging the integrals by Tonelli's theorem (as $1 - \cos(k\cdot w) \ge 0$ and $U_\beta \ge 0$) gives
$$-b = \frac{2D}{M} \iint_{\mathbb{R}^3 \times \mathbb{R}^3} U_\beta(x)\,U_\beta(y)\,D_0(x - y)\,dx\,dy, \qquad D_0(w) := \int_{\mathbb{R}^3} \frac{1 - \cos(k\cdot w)}{q(k)}\,d\nu(k),$$
with $D_0(0) = 0$, $D_0(w) > 0$ for $w \neq 0$, and continuity of $D_0$ by dominated convergence from $1 - \cos(k\cdot w) \le C \min(|k|^2 |w|^2, 1)$. Under the anisotropic dilation $w = (R w_\perp, R^3 w_z)$ and $k = (R^{-1}\tilde k_\perp, R^{-3}\tilde k_z)$, one has $d\nu(k) = R^{-5}d\nu(\tilde k)$ and $q(k) = R^{-6}q(\tilde k)$, so $D_0(R w_\perp, R^3 w_z) = R\,D_0(w_\perp, w_z)$. By continuity and positivity of $D_0$ on the compact unit gauge sphere $\{\rho(w) = 1\}$, there exists $c_D > 0$ such that $D_0(w) \ge c_D\,\rho(w)$ for all $w \in \mathbb{R}^3$. Restricting $y$ to $\{\rho(y) \le 1\}$ (where $U_\beta(y) \ge 2^{-\beta}$) and $x$ to $\{\rho(x) \ge 2\}$ (where subadditivity of $|x_\perp - y_\perp| \ge |x_\perp| - |y_\perp|$ and $|z_x - z_y|^{1/3} \ge ||z_x| - |z_y||^{1/3}$ gives $\rho(x - y) \ge \rho(x) - \rho(y) \ge \frac{1}{2}\rho(x)$) yields $-b \ge c' \int_{\rho(x)\ge 2} \rho(x) U_\beta(x)\,dx = \infty$ whenever $5 < \beta \le 6$ (since $-b$ assumes $M < \infty$). $\square$

# Formalization and Numerical Verification {#sec.verify}

To establish both the finite algebraic cores and the concrete quantitative benchmarks independently, we accompany the analytic proofs with a Lean 4 formalization (`lean/`) and a pure-Python verification suite (`code/`).

1. **Lean 4 formalization (`lean/TripleWeyl/` and `lean/Challenge.lean`).** The compiled library builds against Lean `v4.36.0` and Mathlib with zero `sorry` placeholders in the proof modules, zero `native_decide`, and standard axioms `[propext, Classical.choice, Quot.sound]` verified by `leanchecker` (`lean/Challenge.lean` carries the four audited statement boundaries with `sorry` placeholders, matched by `lean-challenge-check`):
   - `kramers_scalar_2x2` and `triple_weyl_kramers_symbol` (`lean/TripleWeyl/KramersScalar.lean`): proves $J_2 \overline{J_2} = -I_2$ and $H = \frac{1}{2}(\mathrm{tr}\,H)I_2$ for every complex Hermitian $2\times 2$ matrix satisfying $J_2 \overline{H} = H J_2$, together with the $4\times 4$ cubic symbol commutation $T_4 \overline{H_0(-k)} = H_0(k) T_4$ and $H_0(k)^2 = ((k_x^2 + k_y^2)^3 + k_z^2 + D^2) I_4$.
   - `triple_weyl_sixth_power` (`lean/TripleWeyl/SixthPower.lean`): proves in $\mathbb{R}[v]/(v^3)$ that $X_0 = 1 + bv + (b^2 + Ac_1)v^2$ is the unique fixed point of $X = 1 + bvX + Ac_1 v^2 X^2 \bmod v^3$ and satisfies $X_0^6 \equiv 1 + 6bv + (21b^2 + 6Ac_1)v^2 \pmod{v^3}$.
   - `inverse_jensen_cs` (`lean/TripleWeyl/InverseJensen.lean`): proves the finite-dimensional weighted Cauchy-Schwarz inequality $(\sum \psi_i^2)^2 \le (\sum \psi_i^2/a_i)(\sum a_i \psi_i^2)$ and the Rayleigh lower bound $u_{\min}/C_{\mathrm{kin}} \le (\sum \psi_i^2/a_i)/(\sum \psi_i^2/u_i)$, which models the inverse inequality in momentum variables alongside position-space potential bounds.

2. **Pure-Python verification (`code/run_all.py`).** The Python suite runs 50-digit `mpmath` checks at $s=1/7$ and Gaussian $b, c_{1,\mathrm{cov}}$, 2D and analytic-$k_z$ Schur quadratures, $(m=0,3)$-sector SVD, 3D FFT samples, and $C^3$ annulus quadrature bounds.

Table 1 summarizes the checks run from `code/` and archived in `results/`.

```{=latex}
\Needspace{12\baselineskip}
```

| Verification script | Scope and method | Key measured outcome |
|:---|:---|:---|
| `code/check_constants.py` | SymPy, 50-digit `mpmath`, 2D + analytic-$k_z$ + SVD | $b = -1.4653430204$, $c_1 = 0.47538782$ |
| `code/check_kramers_3d.py` | 3D FFT block Lanczos on asymmetric $U$ ($E=0.999$) | Pair splitting $< 10^{-13}$ |
| `code/check_breakdown.py` | Exact $L^1$ norm and 5-bump $C^3$ form ($\beta = 5.5$) | $\|U\|_{L^1} = 25.5317$, $R^{+0.5}$ growth |

: Summary of symbolic, high-precision quadrature, and finite-grid numerical runs archived in `results/`.

All three scripts in `code/run_all.py` execute sequentially without `scipy` and exit with status zero against the archived outputs in `results/`.

# Concluding remarks {#sec.concluding}

We have established a three-part spectral theory for the massive four-component triple-Weyl Hamiltonian $H(v) = H_0 - v U I_4$ ($D > 0$). First, intrinsic spin-$1/2$ time-reversal $\mathcal{T} = (I_\tau \otimes i\sigma_y)K$ commutes with $H(v)$ for every bounded real scalar potential $U$, forcing exact even multiplicity for all gap eigenvalues and killing spin-Gram splitting on any $\mathcal{T}$-invariant Hermitian $2\times 2$ block without spatial symmetry. Second, under bounded nonnegative nonzero $U$ ($0 < M < \infty$) with finite fourth moment $\int_{\mathbb{R}^3}(1 + |x|^4)U < \infty$, global $1/q$ subtraction isolates a unique Kramers doublet near $+D$ for small $v > 0$ obeying the three-term algebraic law $\varepsilon(v) = A^6 v^6 [1 + 6bv + (21b^2 + 6Ac_1)v^2 + o(v^2)]$, where $b < 0$ and $c_1$ combines the transverse spatial covariance of $U/M$ with the rank-two Schur complement trace. Third, the anisotropic potential $(1 + \max(|x_\perp|, |z|^{1/3}))^{-\beta}$ ($5 < \beta < 6$) demonstrates that $U \in L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$ is insufficient to prevent infinite bound-state accumulation at arbitrarily small coupling or divergence of $b$.

Two scope boundaries apply to these results. Our weak-coupling expansion in Theorem 1.2 assumes fourth-moment decay $\int (1 + |x|^4)U < \infty$, whereas the long-range breakdown in Theorem 1.3 leaves open the bound-state count at the critical borderline $\beta = 6$ (where $-b$ already diverges logarithmically, while the sufficiency of weaker gauge moments between $\rho^1$ and $|x|^4$ stays outside the present hypotheses); likewise, the Lean 4 development certifies the finite matrix, polynomial-quotient, and Cauchy-Schwarz cores, while the operator compactness and momentum-space estimates are proved analytically in Sections 3 and 4.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/triple-weyl-3d-kramers-algebraic-breakdown (DOI: 10.5281/zenodo.25822314). Run without `scipy` and verify Lean via:

```bash
python3 -B code/run_all.py
cd lean && lake build
lake env lean AxiomsCheck.lean
lean-challenge-check Challenge.lean --json
for m in KramersScalar SixthPower InverseJensen; do
  lake env leanchecker TripleWeyl.$m
done
```

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Chen Fang, Matthew J. Gilbert, Xi Dai, and B. Andrei Bernevig, whose classification of multi-Weyl topological semimetals in *Multi-Weyl Topological Semimetals Stabilized by Point Group Symmetry* [FGDB12], together with Barry Simon's Birman-Schwinger threshold method in *The bound state of weakly coupled Schrödinger operators in one and two dimensions* [Sim76], is the starting point of the weak-coupling spectral analysis in this paper.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, Lean 4 formalization, code, figures, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

**[AMM17]** S. Ahn, E. J. Mele, and H. Min, *Optical conductivity of multi-Weyl semimetals*, Phys. Rev. B **95** (2017), 161112(R), doi:10.1103/PhysRevB.95.161112, arXiv:1609.08566.

**[AZ05a]** J. Arazy and L. Zelenko, *Virtual Eigenvalues of the High Order Schrödinger Operator I*, ESI Preprint 1705, 3 October 2005, https://www.esi.ac.at/preprints/esi1705.pdf.

**[AZ05b]** J. Arazy and L. Zelenko, *Virtual Eigenvalues of the High Order Schrödinger Operator II*, ESI Preprint 1706, 3 October 2005, https://www.esi.ac.at/preprints/esi1706.pdf.

**[CM21]** J.-C. Cuenin and K. Merz, *Weak coupling limit for Schrödinger-type operators with degenerate kinetic energy for a large class of potentials*, arXiv:2006.07110.

**[Cue19]** J.-C. Cuenin, *Eigenvalue estimates for bilayer graphene*, arXiv:1805.10648.

**[FGDB12]** C. Fang, M. J. Gilbert, X. Dai, and B. A. Bernevig, *Multi-Weyl Topological Semimetals Stabilized by Point Group Symmetry*, Phys. Rev. Lett. **108** (2012), 266802, doi:10.1103/PhysRevLett.108.266802, arXiv:1111.7309.

**[FHNS07]** R. L. Frank, C. Hainzl, S. Naboko, and R. Seiringer, *The critical temperature for the BCS equation at weak coupling*, J. Geom. Anal. **17** (2007), 559-567, arXiv:0704.3564.

**[HHRV16]** V. Hoang, D. Hundertmark, J. Richter, and S. Vugalter, *Quantitative bounds versus existence of weakly coupled bound states for Schrödinger type operators*, Ann. Henri Poincaré **24** (2023), arXiv:1610.09891.

**[HS08]** C. Hainzl and R. Seiringer, *Asymptotic behavior of eigenvalues of Schrödinger type operators with degenerate kinetic energy*, arXiv:0808.3737.

**[Hua16]** S.-M. Huang, S.-Y. Xu, I. Belopolski, C.-C. Lee, G. Chang, T.-R. Chang, B. Wang, N. Alidoust, G. Bian, M. Neupane, D. Sanchez, H. Zheng, H.-T. Jeng, A. Bansil, T. Neupert, H. Lin, and M. Z. Hasan, *New type of Weyl semimetal with quadratic double Weyl fermions*, Proc. Natl. Acad. Sci. U.S.A. **113** (2016), 1180-1185, doi:10.1073/pnas.1514581113.

**[Man24]** I. Mandal, *Nature of Andreev bound states in Josephson junctions of triple-point semimetals*, arXiv:2406.15350.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Physics **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.

**[Zel15]** L. Zelenko, *Virtual bound levels in a gap of the essential spectrum of the Schroedinger operator with a weakly perturbed periodic potential*, arXiv:1505.07381.
