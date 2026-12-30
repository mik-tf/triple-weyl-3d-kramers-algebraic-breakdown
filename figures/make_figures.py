#!/usr/bin/env python3
"""Generate publication figures for the 3D massive triple-Weyl edge paper.
Pure NumPy + mpmath + Matplotlib (zero scipy dependency).
"""
import math
from pathlib import Path
import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
    "savefig.dpi": 300,
})


def make_fig1():
    mp.mp.dps = 30
    D = 1.0
    M_u = math.pi ** 1.5
    c0 = float(mp.gamma(mp.mpf(1) / 3) * mp.gamma(mp.mpf(1) / 6) / (24 * mp.pi * mp.sqrt(mp.pi)))
    A_ex = (2 * D) ** (5.0 / 6.0) * M_u * c0
    b_ex = -1.4653430204033657
    c1_cov = float((mp.mpf(2) ** (mp.mpf(1) / 6)) * mp.gamma(mp.mpf(2) / 3) * mp.gamma(mp.mpf(5) / 6) / 4)
    c1_tot = c1_cov + 0.04646398865

    # Panel (a) data: scalar <f0, K(E) f0> - A/t across t = eps^{1/6}
    eps_scalar = [10.0 ** (-k) for k in [3, 3.5, 4, 5, 6, 8, 10, 12, 16, 20]]
    t_scalar = []
    diff_scalar = []
    for ep in eps_scalar:
        ep_m = mp.mpf(str(ep))
        s_m = ep_m * (2 - ep_m)
        val = (
            (2 - ep_m)
            * mp.sqrt(mp.pi)
            / 4
            * mp.quad(
                lambda r: r
                * mp.exp((r**6 + s_m - r**2) / 2)
                * mp.erfc(mp.sqrt(r**6 + s_m) / mp.sqrt(2))
                / mp.sqrt(r**6 + s_m),
                [0, mp.mpf("1e-4"), mp.mpf("1e-2"), 1, 18],
            )
        )
        t_m = ep_m ** (mp.mpf(1) / 6)
        t_scalar.append(float(t_m))
        diff_scalar.append(float(val - mp.mpf(A_ex) / t_m))

    # Exact BS pairs (eps, v = 1/lam1) from refined (m=0,3)-sector SVD in check_constants.py
    eps_pts = np.array([1e-3, 1e-4, 1e-5, 1e-6])
    lam1_pts = np.array([2.1845964, 3.7750047, 6.1465583, 9.6528134])
    t_full = eps_pts ** (1.0 / 6.0)
    diff_full = lam1_pts - A_ex / t_full

    # Panel (b) data: ratio eps(v) / (A^6 v^6) vs coupling v
    v_grid = np.linspace(0.002, 0.095, 120)
    rat_1 = np.ones_like(v_grid)
    rat_2 = 1.0 + 6.0 * b_ex * v_grid
    rat_3 = 1.0 + 6.0 * b_ex * v_grid + (21.0 * b_ex**2 + 6.0 * A_ex * c1_tot) * v_grid**2

    # Exact BS pairs (eps, v = 1/lam1) derived directly from lam1_pts above
    v_pts = 1.0 / lam1_pts
    v_grid = np.linspace(0.002, 0.185, 140)
    rat_1 = np.ones_like(v_grid)
    rat_2 = 1.0 + 6.0 * b_ex * v_grid
    rat_3 = 1.0 + 6.0 * b_ex * v_grid + (21.0 * b_ex**2 + 6.0 * A_ex * c1_tot) * v_grid**2
    mask_pts = v_pts <= 0.18
    v_pts_plot = v_pts[mask_pts]
    rat_pts_plot = eps_pts[mask_pts] / ((A_ex * v_pts_plot) ** 6)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), constrained_layout=True)

    # Panel (a)
    t_line = np.linspace(0.0, 0.34, 100)
    ax1.plot(t_line, b_ex + c1_cov * t_line, "--", color="#1f5a8a", lw=1.4,
             label=rf"$b + c_{{1,\mathrm{{cov}}}} t$ ($c_{{1,\mathrm{{cov}}}}={c1_cov:.4f}$)")
    ax1.plot(t_line, b_ex + c1_tot * t_line, "-", color="#b4432c", lw=1.5,
             label=rf"$b + c_1 t$ ($c_1={c1_tot:.4f}$)")
    ax1.scatter(t_scalar, diff_scalar, s=36, color="#1f5a8a", edgecolor="white", linewidth=0.6, zorder=4,
                label=r"Scalar $\langle f_0, K(E) f_0\rangle - A t^{-1}$")
    ax1.scatter(t_full, diff_full, s=44, marker="s", color="#b4432c", edgecolor="white", linewidth=0.6, zorder=5,
                label=r"$(m=0,3)$-sector $\lambda_1(E) - A t^{-1}$")
    ax1.axhline(b_ex, color="#4a4a4a", ls=":", lw=1.0)
    ax1.annotate(rf"$b = {b_ex:.4f}$", xy=(0.0, b_ex), xytext=(0.055, b_ex - 0.022),
                 arrowprops=dict(arrowstyle="->", color="#4a4a4a", lw=0.9), fontsize=8.5, color="#333333")
    ax1.set_xlim(-0.01, 0.34)
    ax1.set_ylim(-1.495, -1.295)
    ax1.set_xlabel(r"$t = (D - E)^{1/6}$")
    ax1.set_ylabel(r"Subtracted Birman-Schwinger residual")
    ax1.set_title(r"(a) Convergence to $b$ and covariance + Schur slope $c_1$")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="#cccccc")

    # Panel (b)
    ax2.plot(v_grid, rat_1, ":", color="#666666", lw=1.3, label=r"Leading $1$ ($\varepsilon \sim A^6 v^6$)")
    ax2.plot(v_grid, rat_2, "--", color="#1f5a8a", lw=1.5, label=r"Two-term $1 + 6bv$")
    ax2.plot(v_grid, rat_3, "-", color="#b4432c", lw=1.7, label=r"Three-term $1 + 6bv + (21b^2 + 6Ac_1)v^2$")
    ax2.scatter(v_pts_plot, rat_pts_plot, s=48, marker="o", color="#111111", facecolor="#e69f00",
                linewidth=0.9, zorder=5, label=r"$(m=0,3)$-sector BS $\varepsilon(v)/(A^6 v^6)$")
    ax2.set_xlim(0.0, 0.19)
    ax2.set_ylim(-0.05, 1.12)
    ax2.set_xlabel(r"Coupling $v$")
    ax2.set_ylabel(r"Normalized binding energy $\varepsilon(v) / (A^6 v^6)$")
    ax2.set_title(r"(b) Algebraic weak-coupling bracket for $U(x) = e^{-|x|^2}$")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#cccccc")

    fig.savefig(OUT_DIR / "fig1_bs_asymptotics.pdf")
    fig.savefig(OUT_DIR / "fig1_bs_asymptotics.png")
    plt.close(fig)
    print("Wrote fig1_bs_asymptotics.pdf/.png")


def make_fig2():
    # Data matching code/check_kramers_3d.py and code/check_breakdown.py
    # Panel (a): Fixed-energy (E = 0.999) grid crossing couplings on asymmetric 3-bump U
    indices = np.array([1, 2, 3, 4])
    v_entries = np.array([0.052862, 0.052862, 2.396462, 2.396462])
    v_lower_gap_bound = 1.0 / 1.22392221212345  # witness reciprocal 0.817045389 < 0.8171

    # Panel (b): Long-range breakdown RQ_lb vs R for beta = 5.5 (exact C^3 bump via polyder)
    R_vals = np.array([2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0])
    D = 1.0
    beta = 5.5
    pr_poly = np.polymul(np.poly([1.0] * 4), np.poly([3.0] * 4))
    qz_poly = np.polymul(np.poly([1.0] * 4), np.poly([27.0] * 4))
    dlap_poly_eval = lambda r: np.polyval(np.polyder(pr_poly, 3), r) + np.polyval(np.polyder(pr_poly, 2), r) / r - np.polyval(np.polyder(pr_poly, 1), r) / (r**2)
    rg, rwg = np.polynomial.legendre.leggauss(40)
    r0 = 2.0 + 1.0 * rg; wr0 = 1.0 * rwg
    zg, zwg = np.polynomial.legendre.leggauss(48)
    z0 = 14.0 + 13.0 * zg; wz0 = 13.0 * zwg
    pr_v = np.polyval(pr_poly, r0); qz_v = np.polyval(qz_poly, z0)
    norm_r = float(np.sum(2.0 * math.pi * r0 * (pr_v**2) * wr0))
    norm_z = float(np.sum((qz_v**2) * wz0))
    kin_0 = float(np.sum(2.0 * math.pi * r0 * (dlap_poly_eval(r0)**2) * wr0)) / norm_r + float(np.sum((np.polyval(np.polyder(qz_poly, 1), z0)**2) * wz0)) / norm_z
    R0, Z0 = np.meshgrid(r0, z0, indexing="ij")
    w_cyl = (2.0 * math.pi * R0 * wr0[:, None]) * wz0[None, :]
    phi0 = np.outer(pr_v / math.sqrt(norm_r), qz_v / math.sqrt(norm_z))
    rho0 = np.maximum(R0, np.cbrt(Z0))
    rq_vals = []
    for R in R_vals:
        s = R ** (-6.0)
        E = math.sqrt(D**2 - s)
        f_norm2 = float(np.sum(w_cyl * ((1.0 + R * rho0) ** beta) * (phi0**2)))
        rq_vals.append((D + E) / (f_norm2 * (kin_0 * R ** (-6.0) + s)))
    rq_vals = np.array(rq_vals)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), constrained_layout=True)

    # Panel (a)
    ax1.axvspan(0.5, 2.5, color="#1f5a8a", alpha=0.12)
    ax1.axvspan(2.5, 4.5, color="#b4432c", alpha=0.10)
    ax1.hlines(v_entries[0], 0.8, 2.2, color="#1f5a8a", lw=2.2, label=r"Ground Kramers pair ($v_1 = v_2 = 0.0529$)")
    ax1.hlines(v_entries[2], 2.8, 4.2, color="#b4432c", lw=2.2, label=r"Excited Kramers pair ($v_3 = v_4 = 2.3965$)")
    ax1.scatter(indices, v_entries, s=55, color=["#1f5a8a", "#1f5a8a", "#b4432c", "#b4432c"], zorder=5)
    ax1.axhline(v_lower_gap_bound, color="#2a7b5c", ls="--", lw=1.3,
                label=r"Continuum bound $D/\|U\|_\infty < 0.8171$")
    ax1.annotate("", xy=(2.5, v_entries[2]), xytext=(2.5, v_entries[0]),
                 arrowprops=dict(arrowstyle="<->", color="#333333", lw=1.1))
    ax1.text(2.58, 1.05, "2-state grid window\n" + r"$v \in (v_1, v_3)$ at $E=0.999$", fontsize=8.3, va="center", color="#222222")
    ax1.set_xticks(indices)
    ax1.set_xticklabels([r"$j=1$", r"$j=2$", r"$j=3$", r"$j=4$"])
    ax1.set_xlim(0.5, 4.5)
    ax1.set_ylim(-0.1, 3.45)
    ax1.set_xlabel(r"Eigenvalue index $j$ (fixed $E = 0.999$, $21^3$ FFT)")
    ax1.set_ylabel(r"Fixed-energy grid crossing $v_j$")
    ax1.set_title(r"(a) Kramers pairing on asymmetric 3-bump $U$")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#cccccc")

    # Panel (b)
    ref_line = rq_vals[-1] * (R_vals / R_vals[-1]) ** 0.5
    ax2.loglog(R_vals, ref_line, "--", color="#4a4a4a", lw=1.3, label=r"Asymptotic slope $R^{6-\beta} = R^{+0.5}$")
    ax2.loglog(R_vals, rq_vals, "o-", color="#2a7b5c", lw=1.7, ms=6,
               label=r"Quadrature lower bound $\mathrm{RQ}_{\mathrm{lb}}(R)$")
    ax2.set_xlabel(r"Anisotropic annulus scale $R$ ($s = R^{-6}$)")
    ax2.set_ylabel(r"Lower bound $\mathrm{RQ}_{\mathrm{lb}}(R)$")
    ax2.set_title(r"(b) Breakdown under $U = (1+\rho)^{-5.5} \in L^1 \cap L^\infty$")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="#cccccc")

    fig.savefig(OUT_DIR / "fig2_kramers_and_breakdown.pdf")
    fig.savefig(OUT_DIR / "fig2_kramers_and_breakdown.png")
    plt.close(fig)
    print("Wrote fig2_kramers_and_breakdown.pdf/.png")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
