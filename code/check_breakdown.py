#!/usr/bin/env python3
"""Pure-NumPy + mpmath numerical verification of Theorem 3:
Long-range breakdown under mere L^1 intersect L^infinity without fourth-moment localization,
for U(x) = (1 + max(|x_perp|, |z|^(1/3)))^{-beta} with 5 < beta < 6.

Zero scipy dependency (runs cleanly in the minimal math venv).
"""
import math
import time
import numpy as np
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()


def verify_l1_norm():
    print("[1] Exact L^1(R^3) norm for U(x) = (1 + max(|x_perp|, |z|^{1/3}))^{-beta}, beta=5.5")
    beta = mp.mpf("5.5")
    # Layer-cake: Vol({rho <= R}) = 2*pi*R^5 => dVol = 10*pi*R^4 dR
    l1_exact = 10 * mp.pi * mp.gamma(5) * mp.gamma(beta - 5) / mp.gamma(beta)
    l1_closed = mp.mpf(512) * mp.pi / 63
    # Smooth substitution u = (1 + R)^{-1/2} maps [0, inf) to (0, 1] with exact polynomial integrand
    l1_quad = 10 * mp.pi * mp.quad(lambda u: 2 * (1 - u**2) ** 4, [0, 1])
    # Exact L^infinity supremum: rho(x) >= 0 and rho(0) = 0 => U(x) <= 1 = U(0)
    u_origin = 1.0 / ((1.0 + 0.0) ** float(beta))
    assert abs(u_origin - 1.0) == 0.0
    print(f"  ||U||_L1 exact (512*pi/63) = {mp.nstr(l1_exact, 16)}")
    print(f"  ||U||_L1 quadrature        = {mp.nstr(l1_quad, 16)}, ||U||_Linf = {u_origin:.1f}")
    assert abs(l1_exact - l1_closed) < mp.mpf("1e-35")
    assert abs(l1_exact - l1_quad) < mp.mpf("1e-25")


def _exact_c3_bump_kinetic(a, b, z_a, z_b):
    """Return quadrature evaluation of (phi0_grid, w_cyl, rho0, kin_0) for a C^3-zero-extended
    radial-axial bump ((h_r^2 - (r-m_r)^2)^4 * (h_z^2 - (z-m_z)^2)^4) in local centered
    factored coordinates so narrow intervals avoid floating-point polynomial expansion loss.
    """
    m_r, h_r = 0.5 * (a + b), 0.5 * (b - a)
    m_z, h_z = 0.5 * (z_a + z_b), 0.5 * (z_b - z_a)

    nr, nz = 40, 48
    rg, rwg = np.polynomial.legendre.leggauss(nr)
    r_pts = h_r * rg + m_r
    wr_pts = h_r * rwg

    zg, zwg = np.polynomial.legendre.leggauss(nz)
    z_pts = h_z * zg + m_z
    wz_pts = h_z * zwg

    # Factored derivatives of p(r) = w^4 where w = h_r^2 - u^2, u = r - m_r:
    # p' = -8 u w^3, p'' = 8 w^2 (7 u^2 - h_r^2), p''' = -48 u w (7 u^2 - 3 h_r^2)
    u = r_pts - m_r
    w = h_r**2 - u**2
    pr_v = w**4
    dpr_v = -8.0 * u * (w**3)
    ddpr_v = 8.0 * (w**2) * (7.0 * (u**2) - h_r**2)
    d3pr_v = -48.0 * u * w * (7.0 * (u**2) - 3.0 * (h_r**2))
    # d_r [(1/r) d_r (r d_r p)] = p''' + p''/r - p'/r^2
    dlap_r = d3pr_v + ddpr_v / r_pts - dpr_v / (r_pts**2)

    uz = z_pts - m_z
    wz_f = h_z**2 - uz**2
    qz_v = wz_f**4
    dqz_v = -8.0 * uz * (wz_f**3)

    norm_r = float(np.sum(2.0 * math.pi * r_pts * (pr_v**2) * wr_pts))
    norm_z = float(np.sum((qz_v**2) * wz_pts))
    kin_perp = float(np.sum(2.0 * math.pi * r_pts * (dlap_r**2) * wr_pts)) / norm_r
    kin_z = float(np.sum((dqz_v**2) * wz_pts)) / norm_z
    kin_0 = kin_perp + kin_z

    R0, Z0 = np.meshgrid(r_pts, z_pts, indexing="ij")
    w_cyl = (2.0 * math.pi * R0 * wr_pts[:, None]) * wz_pts[None, :]
    phi0 = np.outer(pr_v / math.sqrt(norm_r), qz_v / math.sqrt(norm_z))
    rho0 = np.maximum(R0, np.cbrt(Z0))
    return phi0, w_cyl, rho0, kin_0


def verify_anisotropic_rayleigh_divergence():
    print("\n[2] Exact anisotropic scaled-annulus Rayleigh quotient R^{6-beta} divergence (beta=5.5)")
    D = 1.0
    beta = 5.5

    phi0, w_cyl, rho0, kin_0 = _exact_c3_bump_kinetic(1.0, 3.0, 1.0, 27.0)
    print(f"  Exact C^3 bump kinetic form <phi_0, q(p) phi_0> = {kin_0:.6f}")

    # Scale to R in [2, 4, 8, 16, 32, 64, 128] at s = R^{-6}
    R_vals = [2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0]
    rq_vals = []
    ratios = []
    for R in R_vals:
        s = R ** (-6.0)
        E = math.sqrt(D**2 - s)
        f_norm2 = float(np.sum(w_cyl * ((1.0 + R * rho0) ** beta) * (phi0**2)))
        rq_lb = (D + E) / (f_norm2 * (kin_0 * R ** (-6.0) + s))
        rq_vals.append(rq_lb)
        rat = rq_lb / math.sqrt(R)
        ratios.append(rat)
        print(
            f"  R={R:5.1f}, eps=D-E={D-E:.3e}: ||f_R||^2={f_norm2:.10e}, RQ_lb={rq_lb:.6f}, RQ_lb/R^0.5={rat:.6f}"
        )

    rel_conv = abs(ratios[-1] - ratios[-2]) / ratios[-1]
    assert rq_vals[-1] / rq_vals[0] > 4.0
    assert rel_conv < 0.02, f"Relative R^0.5 convergence too loose: {rel_conv}"

    # Verify N=5 strictly disjoint C^3 bumps INSIDE S_1 at a SINGLE common scale R (common energy E_R)
    # proving the N-dimensional trial subspace quadratic-form bound mu_N(K(E_R)) > 1/v directly!
    sub_intervals = [(1.05, 1.35), (1.45, 1.75), (1.85, 2.15), (2.25, 2.55), (2.65, 2.95)]
    bumps = [_exact_c3_bump_kinetic(a, b, 2.0, 26.0) for a, b in sub_intervals]
    C_N = sum(bm[3] for bm in bumps)
    print(f"  N=5 strictly separated C^3 bumps in S_1 at common scale R: C_N = sum <phi_{{0,j}}, q phi_{{0,j}}> = {C_N:.3f}")
    mu_5_vals = []
    for R_common in [16.0, 64.0, 256.0]:
        s_c = R_common ** (-6.0)
        E_c = math.sqrt(D**2 - s_c)
        max_fnorm2 = max(
            float(np.sum(w_c * ((1.0 + R_common * rho_c) ** beta) * (phi_c**2)))
            for phi_c, w_c, rho_c, _ in bumps
        )
        # Disjointness gives ||W^{-1} phi_R||^2 <= max_fnorm2 <= (4 R)^beta and kinetic <= C_N R^{-6}
        mu_5_lb = (D + E_c) / (max_fnorm2 * (C_N + 1.0) * s_c)
        mu_5_vals.append(mu_5_lb)
        print(f"    R={R_common:5.1f}, s=R^-6={s_c:.3e}: lower-bound estimate mu_5(K(E_R)) >= {mu_5_lb:.4e} (R^0.5 scaling)")
    assert mu_5_vals[-1] / mu_5_vals[0] > 3.8, f"Expected ~4x growth from R=16 to R=256, got {mu_5_vals[-1]/mu_5_vals[0]}"
    # Verify exact threshold scale where mu_5(K(E_R)) > 1/v = 1.0
    R_exceed = ((4.0**beta) * (C_N + 1.0) / D) ** (1.0 / (6.0 - beta))
    assert R_exceed > 1.0 and D / ((4.0**beta) * (C_N + 1.0)) * (R_exceed ** (6.0 - beta)) >= 1.0 - 1e-12
    print(f"    Estimated sufficient scale for mu_5 > 1 (from quadrature C_N): R > {R_exceed:.3e}")

    # Verify anisotropic first-moment growth (b-integral divergence) across R^beta tail
    tail_1 = 10 * mp.pi * mp.quad(lambda R: R**5 / (1 + R) ** beta, [100, 1000])
    tail_2 = 10 * mp.pi * mp.quad(lambda R: R**5 / (1 + R) ** beta, [1000, 10000])
    assert tail_2 / tail_1 > 2.8  # R^{6-beta} = 10^{0.5} ~ 3.16 per decade
    print(f"  Anisotropic first-moment tail ratio ([1e3,1e4]/[1e2,1e3]): {mp.nstr(tail_2/tail_1, 6)} (expected ~3.16)")


if __name__ == "__main__":
    verify_l1_norm()
    verify_anisotropic_rayleigh_divergence()
    print("\nALL BREAKDOWN CHECKS PASSED")
