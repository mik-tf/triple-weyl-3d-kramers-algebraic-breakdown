---
title: "Why Flat Cubic Electrons Trap Bound Pairs Even Without Symmetry"
author: "Michaël Perreault"
description: "A plain-English introduction to Kramers-protected algebraic bound-state formation, the covariance-plus-Schur correction, and the breakdown of fourth-moment localization in a massive triple-Weyl semimetal."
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
header_title: "Why flat cubic electrons trap bound pairs"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** In ordinary three-dimensional space, a shallow attractive dimple in a potential energy landscape fails to hold a quantum particle: a particle must experience a critical attraction strength before a bound state appears. In a massive triple-Weyl semimetal, however, electrons move linearly along one direction while flattening out cubically in the perpendicular plane, creating an energy gap whose upper floor is so flat that even an arbitrarily weak localized attraction pulls out a protected pair of states whose binding energy shrinks as the sixth power of the attraction strength, while an overly slow algebraic tail causes infinitely many states to pile up inside the gap. It accompanies the research paper *Kramers-Protected Algebraic Weak-Coupling Law, Next-Order Covariance Coefficient, and Long-Range Breakdown in a Three-Dimensional Massive Triple-Weyl Semimetal*.

**Keywords.** triple-Weyl semimetal, bound states, Kramers degeneracy, weak coupling, anisotropic dispersion.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822314](https://doi.org/10.5281/zenodo.25822314). Preprint. CC BY 4.0.*

# From linear Weyl cones to flat cubic floors {#sec.intro}

In a conventional three-dimensional crystal or in empty space, the kinetic energy of a massive particle rises quadratically in every momentum direction. That fast rise makes it hard for a weak impurity to trap an electron: the uncertainty principle pushes back harder than a tiny potential well can pull, so a bound state only forms once the attraction exceeds a positive threshold. In multi-Weyl semimetals, discovered and classified by Fang, Gilbert, Dai, and Bernevig [FGDB12], crystal symmetries force the low-energy dispersion to bend differently along different axes.

In a massive triple-Weyl semimetal, a particle moves linearly along the vertical $z$-axis ($k_z$) while moving cubically in the horizontal $(x, y)$-plane ($k_\perp^3$). Across a Dirac mass gap $(-D, D)$ of width $2D$, the upper conduction band starts at $+D$ with energy $\sqrt{k_\perp^6 + k_z^2 + D^2}$. Because $k_\perp^6$ hugs the horizontal band floor extraordinarily closely near $k_\perp = 0$, the effective density of available low-energy states blows up at the band edge even in three spatial dimensions. As a result, any arbitrarily weak attractive well $v U(x) \ge 0$ immediately captures a discrete bound state just below $+D$.

# Why the bound state always arrives as an unbreakable pair {#sec.kramers}

If you place an asymmetric three-bump impurity inside a crystal, you might expect every spatial degeneracy to split apart. Yet for the four-component doubled massive triple-Weyl Hamiltonian $H(v) = H_0 - v U(x) I_4$, every bound state inside the gap $(-D, D)$ stays locked in an exact two-fold degeneracy, no matter how lopsided the real scalar potential $U(x)$ is.

The protection comes from intrinsic spin-$1/2$ time-reversal symmetry $\mathcal{T} = (I_\tau \otimes i\sigma_y)K$, where $K$ denotes complex conjugation. Reversing time flips every momentum direction $(p_x, p_y, p_z) \mapsto (-p_x, -p_y, -p_z)$ and reverses spin via $i\sigma_y$, leaving the cubic spin-orbit blocks invariant while satisfying $\mathcal{T}^2 = -I_4$. Any spin-$1/2$ eigenstate $\psi$ is automatically orthogonal to its time-reversed partner $\mathcal{T}\psi$ at the exact same energy, and every $2\times 2$ effective matrix acting on the spin doublet must be proportional to the identity.

![Massive triple-Weyl band structure and weak-coupling algebraic binding. Panel (a) shows the anisotropic energy bands $\pm\sqrt{k_\perp^6 + D^2}$ in the transverse plane (solid red) and $\pm\sqrt{k_z^2 + D^2}$ along the $z$-axis (dashed blue) framing the gap $(-D, D)$ (shaded blue), together with an unsplit Kramers doublet $E_1 = E_2 < D$ (amber bar) pulled out below the flat $k_\perp^3$ band edge. Panel (b) compares the leading sixth-power law $A^6 v^6$ (dotted gray) with the three-term asymptotic expansion through $O(v^8)$ (solid green) for the Gaussian potential $U(x) = e^{-|x|^2}$ at $D = 1$.](figures/fig1_triple_weyl_intro.pdf)

<!-- audio-description
Two-panel introductory figure. Panel (a) plots energy E/D against momentum for the in-plane cubic band edge (solid red, nearly flat near k = 0) and the axial linear hyperbola (dashed blue) around the shaded blue spectral gap (-1, 1), showing a horizontal amber bar inside the gap representing the degenerate Kramers pair E1 = E2 < D. Panel (b) plots the rescaled binding energy 10^5 * (D - E(v)) against coupling v from 0 to 0.135, showing the dotted gray leading curve A^6 v^6 and the slightly lower solid green three-term curve corrected by negative b and positive c1.
-->

Figure 1 contrasts the flat cubic band edge with the sharp algebraic turn-on of the binding energy $\varepsilon(v) = D - E(v)$. Unlike two-dimensional Schrödinger wells (studied by Simon [Sim76]), where the binding energy is exponentially tiny ($\sim e^{-1/(cv)}$), here the $k_\perp^6 + k_z^2$ dispersion yields an algebraic sixth-power law.

# Sixth-power binding and when too-slow tails break the count {#sec.count}

When the attractive well $U \ge 0$ is localized with finite fourth moment $\int (1 + |x|^4) U(x)\,dx < \infty$, the lower half-gap $(-D, 0]$ remains completely empty for $v\|U\|_\infty < D$, and for sufficiently small $v > 0$ a single Kramers doublet emerges below $+D$ with binding energy
$$\varepsilon(v) = A^6 v^6 \Bigl[1 + 6 b v + \bigl(21b^2 + 6 A c_1\bigr)v^2 + o(v^2)\Bigr].$$
For a Gaussian well $U(x) = e^{-|x|^2}$ at $D = 1$, the negative constant $b \approx -1.4653$ softens the sixth-power binding, while the next-order coefficient $c_1 \approx 0.4754$ combines two distinct physical effects: the transverse spatial variance $\Sigma$ of the potential well ($c_{1,\mathrm{cov}} \approx 0.4289$) and virtual mixing with excited orbital and continuum-edge states via a Schur complement ($c_{1,\mathrm{Schur}} \approx 0.0465$).

Equally striking is what happens if we weaken the tail decay of $U$. Because the triple-Weyl kinetic energy scales differently along $x_\perp$ and $z$, the natural anisotropic distance is $\rho(x) = \max(|x_\perp|, |z|^{1/3})$, whose balls grow in volume like $R^5$. Consequently, a potential $U(x) = (1 + \rho(x))^{-\beta}$ with $5 < \beta < 6$ is both bounded and integrable over all of $\mathbb{R}^3$, yet stretching trial wavepackets along $(R, R, R^3)$ produces Rayleigh quotients growing like $R^{6-\beta} \to \infty$, forcing infinitely many discrete bound states into the gap for arbitrarily tiny $v > 0$.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Chen Fang, Matthew J. Gilbert, Xi Dai, and B. Andrei Bernevig, whose classification of multi-Weyl semimetals in *Multi-Weyl Topological Semimetals Stabilized by Point Group Symmetry*, together with Barry Simon's Birman-Schwinger threshold analysis in *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, led us to the weak-coupling spectral framework on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full argument, including every theorem, Lean 4 formalization, Python verification run, and reproducibility command, is given in the accompanying research paper *Kramers-Protected Algebraic Weak-Coupling Law, Next-Order Covariance Coefficient, and Long-Range Breakdown in a Three-Dimensional Massive Triple-Weyl Semimetal*.

# References {#sec.refs .unnumbered}

**[FGDB12]** C. Fang, M. J. Gilbert, X. Dai, and B. A. Bernevig, *Multi-Weyl Topological Semimetals Stabilized by Point Group Symmetry*, Phys. Rev. Lett. **108** (2012), 266802, doi:10.1103/PhysRevLett.108.266802, arXiv:1111.7309.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Physics **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.
