#!/usr/bin/env python3
"""Generate companion introduction figure for the 3D massive triple-Weyl edge paper."""
import math
from pathlib import Path
import numpy as np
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


def make_intro_fig():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.0), constrained_layout=True)

    # Panel (a): Anisotropic cubic (k_perp^3) vs linear (k_z) dispersion and gap (-D, D)
    k = np.linspace(-1.45, 1.45, 300)
    D = 1.0
    E_perp = np.sqrt(np.abs(k) ** 6 + D**2)
    E_z = np.sqrt(k**2 + D**2)
    ax1.axhspan(-D, D, color="#1f5a8a", alpha=0.10, label=r"Spectral gap $(-D, D)$")
    ax1.plot(k, E_perp, "-", color="#b4432c", lw=2.0, label=r"In-plane $E_+(k_\perp) = \sqrt{k_\perp^6 + D^2}$")
    ax1.plot(k, -E_perp, "-", color="#b4432c", lw=2.0)
    ax1.plot(k, E_z, "--", color="#1f5a8a", lw=1.6, label=r"Axial $E_+(k_z) = \sqrt{k_z^2 + D^2}$")
    ax1.plot(k, -E_z, "--", color="#1f5a8a", lw=1.6)
    ax1.hlines(0.82, -0.55, 0.55, color="#e69f00", lw=2.4, label=r"Kramers pair $E_1 = E_2 < D$")
    ax1.annotate(r"Flat $k_\perp^3$ band edge", xy=(0.45, 1.01), xytext=(0.48, 1.65),
                 arrowprops=dict(arrowstyle="->", color="#b4432c", lw=1.0), fontsize=8.5, color="#b4432c")
    ax1.set_xlim(-1.4, 1.4)
    ax1.set_ylim(-2.2, 2.2)
    ax1.set_xlabel(r"Momentum $k_\perp$ or $k_z$")
    ax1.set_ylabel(r"Energy $E / D$")
    ax1.set_title(r"(a) Massive triple-Weyl gap and Kramers pair")
    ax1.legend(loc="center", bbox_to_anchor=(0.5, 0.43), frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=8.0)

    # Panel (b): Weak-coupling algebraic binding epsilon ~ A^6 v^6 vs v
    v = np.linspace(0.0, 0.135, 200)
    A = 1.10707666
    b = -1.46534302
    c1 = 0.47538782
    eps_lead = (A * v) ** 6
    eps_3 = (A * v) ** 6 * np.maximum(0.0, 1.0 + 6.0 * b * v + (21.0 * b**2 + 6.0 * A * c1) * v**2)
    ax2.plot(v, eps_lead * 1e5, ":", color="#666666", lw=1.6, label=r"Leading $A^6 v^6$")
    ax2.plot(v, eps_3 * 1e5, "-", color="#2a7b5c", lw=2.0, label=r"Three-term expansion ($O(v^8)$)")
    ax2.set_xlim(0.0, 0.135)
    ax2.set_ylim(-0.02, 0.52)
    ax2.set_xlabel(r"Attraction strength $v$")
    ax2.set_ylabel(r"Binding energy $10^5 \times (D - E(v))$")
    ax2.set_title(r"(b) Sixth-power algebraic binding for $U = e^{-|x|^2}$")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, edgecolor="#cccccc")

    fig.savefig(OUT_DIR / "fig1_triple_weyl_intro.pdf")
    fig.savefig(OUT_DIR / "fig1_triple_weyl_intro.png")
    plt.close(fig)
    print("Wrote intro fig1_triple_weyl_intro.pdf/.png")


if __name__ == "__main__":
    make_intro_fig()
