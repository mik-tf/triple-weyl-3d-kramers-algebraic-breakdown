#!/usr/bin/env python3
"""Independent symbolic + 50-digit mpmath + pure-NumPy Birman-Schwinger verification
for Theorems 1 and 2 (3D massive triple-Weyl edge).

Zero scipy dependency (runs cleanly in the minimal math venv).
"""
import math
import time
import numpy as np
import sympy as sp
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()


def verify_symbolic():
    print("[1] Symbolic verification (SymPy exact zero-residual)")
    kx, ky, kz, D, s = sp.symbols("kx ky kz D s", real=True)
    A_s, b_s, c1_s, v_s = sp.symbols("A b c1 v")

    # Pauli matrices
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    I2 = sp.eye(2)
    J2 = sp.Matrix([[0, 1], [-1, 0]])

    def kron(M1, M2):
        return sp.kronecker_product(M1, M2)

    tx_sx = kron(sx, sx)
    tx_sy = kron(sx, sy)
    tx_sz = kron(sx, sz)
    tz_I2 = kron(sz, I2)
    T4 = kron(I2, J2)
    I4 = sp.eye(4)

    a1 = kx**3 - 3 * kx * ky**2
    a2 = 3 * kx**2 * ky - ky**3
    h_kin = a1 * sx + a2 * sy + kz * sz
    q = (kx**2 + ky**2) ** 3 + kz**2

    # 1a. Kinetic square and 4x4 Dirac square
    res_kin = sp.simplify(h_kin * h_kin - q * I2)
    assert res_kin == sp.zeros(2, 2), f"h_kin^2 mismatch: {res_kin}"

    H0 = a1 * tx_sx + a2 * tx_sy + kz * tx_sz + D * tz_I2
    res_H0_sq = sp.simplify(H0 * H0 - (q + D**2) * I4)
    assert res_H0_sq == sp.zeros(4, 4), f"H0^2 mismatch: {res_H0_sq}"

    # 1b. Kramers symmetry T4^2 = -I4 and T4 * conj(H0(-k)) = H0(k) * T4
    assert sp.simplify(T4 * T4.conjugate() + I4) == sp.zeros(4, 4)
    H0_neg = H0.subs({kx: -kx, ky: -ky, kz: -kz})
    res_kramers = sp.simplify(T4 * H0_neg.conjugate() - H0 * T4)
    assert res_kramers == sp.zeros(4, 4), f"Kramers mismatch: {res_kramers}"

    # 1c. General 2x2 Hermitian matrix commuting with J2 K is scalar
    h00, h11, hr, hi = sp.symbols("h00 h11 hr hi", real=True)
    H2 = sp.Matrix([[h00, hr + sp.I * hi], [hr - sp.I * hi, h11]])
    diff_J = sp.simplify(J2 * H2.conjugate() - H2 * J2)
    sol = sp.solve([diff_J[i, j] for i in range(2) for j in range(2)], [h11, hr, hi])
    assert sol[h11] == h00 and sol[hr] == 0 and sol[hi] == 0
    print("  Symbolic 2x2 Kramers scalar, 4x4 cubic symbol & dispersion: PASS (0 residual)")

    # 1d. Inversion of 1/v = A/t + b + c1*t -> eps = t^6 in R[v]/(v^3)
    X = 1 + b_s * v_s + (b_s**2 + A_s * c1_s) * v_s**2
    fp_res = sp.Poly(sp.expand(X - (1 + b_s * v_s * X + A_s * c1_s * v_s**2 * X**2)), v_s)
    for deg in range(3):
        assert sp.simplify(fp_res.coeff_monomial(v_s**deg)) == 0
    X6 = sp.Poly(sp.expand(X**6), v_s)
    assert sp.simplify(X6.coeff_monomial(1) - 1) == 0
    assert sp.simplify(X6.coeff_monomial(v_s) - 6 * b_s) == 0
    assert sp.simplify(X6.coeff_monomial(v_s**2) - (21 * b_s**2 + 6 * A_s * c1_s)) == 0
    print("  Symbolic sixth-power inversion X^6 mod v^3 = 1 + 6*b*v + (21*b^2 + 6*A*c1)*v^2: PASS")


def verify_mpmath_constants():
    print("\n[2] 50-digit mpmath verification for Gaussian U(x) = exp(-|x|^2), D = 1")
    D = mp.mpf(1)
    M_u = mp.pi ** mp.mpf("1.5")
    c0 = mp.gamma(mp.mpf(1) / 3) * mp.gamma(mp.mpf(1) / 6) / (24 * mp.pi * mp.sqrt(mp.pi))
    A_ex = (2 * D) ** (mp.mpf(5) / 6) * M_u * c0

    # Exact global 1/(q+s) integral check at s = 1/7
    s_test = mp.mpf(1) / 7
    int_global = (1 / (4 * mp.pi)) * mp.quad(
        lambda r: r / mp.sqrt(r**6 + s_test), [0, mp.mpf("0.1"), 1, 10, mp.inf]
    )
    assert abs(int_global - c0 * s_test ** (-mp.mpf(1) / 6)) < mp.mpf("1e-40")

    # Exact b integral via analytic k_z integration
    b_ex = (mp.sqrt(mp.pi) / 2) * mp.quad(
        lambda r: (mp.exp((r**6 - r**2) / 2) * mp.erfc(r**3 / mp.sqrt(2)) - 1) / (r**2),
        [mp.mpf("1e-22"), mp.mpf("1e-6"), mp.mpf("1e-2"), 1, 30],
    ) - (mp.sqrt(mp.pi) / 2) * (mp.mpf(1) / 30)

    # Exact c1 covariance coefficient (analytic Gamma form + numerical integral)
    c1_cov_gamma = (mp.mpf(2) ** (mp.mpf(1) / 6)) * mp.gamma(mp.mpf(2) / 3) * mp.gamma(mp.mpf(5) / 6) / 4
    c1_cov_quad = (
        2
        * M_u
        * (mp.mpf(2) ** (mp.mpf(1) / 6))
        * mp.mpf("0.5")
        / (4 * mp.pi**2)
        * mp.pi
        * mp.quad(
            lambda r: 1 / (mp.sqrt(r**6 + 1) * (mp.sqrt(r**6 + 1) + r**3)),
            [0, 1, 10, mp.inf],
        )
    )
    assert abs(c1_cov_gamma - c1_cov_quad) < mp.mpf("1e-35")

    print(f"  M       = {mp.nstr(M_u, 18)}")
    print(f"  c0      = {mp.nstr(c0, 18)}")
    print(f"  A       = {mp.nstr(A_ex, 18)}")
    print(f"  b       = {mp.nstr(b_ex, 18)}")
    print(f"  c1_cov  = {mp.nstr(c1_cov_gamma, 18)}")

    # Verify scalar projection <f0, K(E) f0> asymptotic convergence down to eps = 1e-24
    print("  Scalar ket <f0, K(E) f0> convergence:")
    for eps_str in ["1e-4", "1e-8", "1e-12", "1e-16", "1e-20", "1e-24"]:
        eps_mp = mp.mpf(eps_str)
        s_mp = eps_mp * (2 - eps_mp)
        val = (
            (2 - eps_mp)
            * mp.sqrt(mp.pi)
            / 4
            * mp.quad(
                lambda r: r
                * mp.exp((r**6 + s_mp - r**2) / 2)
                * mp.erfc(mp.sqrt(r**6 + s_mp) / mp.sqrt(2))
                / mp.sqrt(r**6 + s_mp),
                [0, mp.mpf("1e-4"), mp.mpf("1e-2"), 1, 20],
            )
        )
        t_mp = eps_mp ** (mp.mpf(1) / 6)
        b_est = val - A_ex / t_mp
        c1_est = (b_est - b_ex) / t_mp
        print(
            f"    eps={eps_str:5s}: diff-b={mp.nstr(b_est, 13)}, (diff-b-b_ex)/t={mp.nstr(c1_est, 10)}"
        )
    assert abs(b_est - b_ex) < mp.mpf("1e-3")
    assert abs(c1_est - c1_cov_gamma) < mp.mpf("1e-6")
    return float(A_ex), float(b_ex), float(c1_cov_gamma)


def _log_quad_pos(k_min, k_cut, k_max, n_log, n_lin):
    gx, gw = np.polynomial.legendre.leggauss(n_log)
    t = 0.5 * (np.log(k_cut) - np.log(k_min)) * gx + 0.5 * (np.log(k_cut) + np.log(k_min))
    k1 = np.exp(t)
    w1 = k1 * 0.5 * (np.log(k_cut) - np.log(k_min)) * gw
    g2x, g2w = np.polynomial.legendre.leggauss(n_lin)
    k2 = 0.5 * (k_max - k_cut) * g2x + 0.5 * (k_max + k_cut)
    w2 = 0.5 * (k_max - k_cut) * g2w
    return np.concatenate([k1, k2]), np.concatenate([w1, w2])


def _bessel_j_grid(order, kp_arr, r_arr):
    out = np.empty((len(kp_arr), len(r_arr)), dtype=np.float64)
    for i, kp in enumerate(kp_arr):
        for j, r in enumerate(r_arr):
            out[i, j] = float(mp.besselj(order, float(kp * r)))
    return out


def verify_schur_and_full_bs(A_ex, b_ex, c1_cov):
    print("\n[3] Direct s=0 Schur term c1_Schur and full 4x4 Birman-Schwinger spectrum (pure NumPy + mpmath)")
    M_u = math.pi ** 1.5
    D = 1.0

    # 3a. Direct s=0 calculation of ||Q B f0||^2 / A (high-order mesh + cancellation-free integrand)
    rg, rwg = np.polynomial.legendre.leggauss(56)
    r_g = 3.75 * (rg + 1.0)
    wr_g = 3.75 * rwg
    zg, zwg = np.polynomial.legendre.leggauss(56)
    z_g = 7.5 * zg
    wz_g = 7.5 * zwg

    kp_q, wkp_q = _log_quad_pos(1e-10, 0.4, 14.0, n_log=180, n_lin=56)
    kz_q, wkz_q = _log_quad_pos(1e-27, 0.4, 14.0, n_log=260, n_lin=56)

    # Vectorized Bessel evaluation: small-arg series for J0 - 1 when x < 1e-3 avoids cancellation
    J0 = _bessel_j_grid(0, kp_q, r_g)
    x_kr = kp_q[:, None] * r_g[None, :]
    x2 = x_kr * x_kr
    J0_m1 = np.where(x_kr < 1e-3, -0.25 * x2 + (1.0 / 64.0) * (x2 * x2), J0 - 1.0)
    J3 = _bessel_j_grid(3, kp_q, r_g)
    COS = np.cos(kz_q[:, None] * z_g[None, :])
    SIN = np.sin(kz_q[:, None] * z_g[None, :])

    KP, KZ = np.meshgrid(kp_q, kz_q, indexing="ij")
    q_k = KP**6 + KZ**2
    E_k = np.exp(-0.25 * (KP**2 + KZ**2))

    pref_p = 2.0 * math.sqrt(M_u) * (1.0 / (4.0 * math.pi**2)) * 2.0
    WkE = (kp_q * wkp_q)[:, None] * wkz_q[None, :] * E_k / q_k
    Iz_diff = np.sum(WkE[:, :, None] * (-2.0 * np.sin(0.5 * kz_q[:, None] * z_g[None, :]) ** 2)[None, :, :], axis=(0, 1))[None, :]
    I_diff = np.einsum("pq,pr,qz->rz", WkE, J0_m1, COS) + Iz_diff

    W_rz = np.exp(-0.5 * (r_g[:, None] ** 2 + z_g[None, :] ** 2))
    f0_rz = W_rz / math.sqrt(M_u)
    w_rz = (2.0 * math.pi * r_g * wr_g)[:, None] * wz_g[None, :]

    B_plus_raw = pref_p * W_rz * I_diff
    proj_f0 = np.sum(w_rz * f0_rz * B_plus_raw)
    B_plus_Q = B_plus_raw - proj_f0 * f0_rz
    norm2_Bp_Q = float(np.sum(w_rz * B_plus_Q**2))

    Wk_z = (kp_q * wkp_q)[:, None] * (kz_q * wkz_q)[None, :] / q_k
    Iz = np.einsum("pq,pq,pr,qz->rz", Wk_z, E_k, J0, SIN)
    B_dn_up = (math.sqrt(M_u) / (4.0 * math.pi**2)) * 2.0 * W_rz * Iz
    norm2_Bdu = float(np.sum(w_rz * B_dn_up**2))

    Wk_3 = ((kp_q**3) * kp_q * wkp_q)[:, None] * wkz_q[None, :] / q_k
    I3 = np.einsum("pq,pq,pr,qz->rz", Wk_3, E_k, J3, COS)
    B_dn_dn = (math.sqrt(M_u) / (4.0 * math.pi**2)) * 2.0 * W_rz * I3
    norm2_Bdd = float(np.sum(w_rz * B_dn_dn**2))

    norm2_QBf0 = norm2_Bp_Q + norm2_Bdu + norm2_Bdd
    c1_schur = norm2_QBf0 / A_ex
    c1_total = c1_cov + c1_schur

    # 3a-alt. Independent analytic k_z check via scaled erfc (H, G cosine/sine transforms)
    # Using Gauss-Laguerre (x = r^2) and Gauss-Hermite for position space (exact reference)
    n_lag, n_herm = 64, 64
    x_lag, w_lag = np.polynomial.laguerre.laggauss(n_lag)
    z_h, w_h = np.polynomial.hermite.hermgauss(n_herm)
    w_h = w_h / math.sqrt(math.pi)  # e^{-z^2}/sqrt(pi) measure -> sum w_h = 1
    r_lh = np.sqrt(x_lag)
    # Gauss-Legendre on [0, 14] with zero lower endpoint handles p -> 0 smoothly without cutoff truncation
    gp_x, gp_w = np.polynomial.legendre.leggauss(192)
    p_lg = 7.0 * (gp_x + 1.0)
    wp_lg = 7.0 * gp_w
    J0_lh = _bessel_j_grid(0, p_lg, r_lh)
    x_lh = p_lg[:, None] * r_lh[None, :]
    x2_lh = x_lh * x_lh
    J0_lh_m1 = np.where(x_lh < 1e-3, -0.25 * x2_lh + (1.0 / 64.0) * (x2_lh * x2_lh), J0_lh - 1.0)
    J3_lh = _bessel_j_grid(3, p_lg, r_lh)

    def _erfcx(u):
        return float(mp.exp(u * u) * mp.erfc(u))

    H_mat = np.empty((len(p_lg), len(z_h)), dtype=np.float64)
    G_mat = np.empty((len(p_lg), len(z_h)), dtype=np.float64)
    a_p = p_lg**3
    for ip, a in enumerate(a_p):
        for jz, zv in enumerate(z_h):
            u_plus = float(0.5 * a + zv)
            u_minus = float(0.5 * a - zv)
            ez2 = math.exp(-float(zv) ** 2)
            F_plus = ez2 * _erfcx(u_plus)
            F_minus = ez2 * _erfcx(u_minus)
            H_mat[ip, jz] = 0.5 * (F_plus + F_minus)
            G_mat[ip, jz] = 0.5 * (F_minus - F_plus)

    # Note: dL/a = (M_u / 4pi) * p^(-2) exp(-p^2/4) dp, and (H - 1) ~ -a |z| ~ p^3 near p=0,
    # while J0_lh_m1 ~ -p^2 r^2 / 4, so both integrands in (J0 - 1)*H + (H - 1) are O(p) and integrable at p=0!
    dL_over_a = (M_u / (4.0 * math.pi)) * np.exp(-0.25 * p_lg**2) * wp_lg / (p_lg**2)
    dL = dL_over_a * a_p
    H_m1 = H_mat - 1.0
    amp_up = 2.0 * (np.einsum("p,pr,pz->rz", dL_over_a, J0_lh_m1, H_mat) + np.einsum("p,pz->z", dL_over_a, H_m1)[None, :])
    amp_du = np.einsum("p,pr,pz->rz", dL, J0_lh, G_mat)
    amp_dd = np.einsum("p,pr,pz->rz", dL, J3_lh, H_mat)
    w_lh = w_lag[:, None] * w_h[None, :]
    mean_up = float(np.sum(w_lh * amp_up))
    alt_Bp = float(np.sum(w_lh * (amp_up - mean_up) ** 2))
    alt_Bdu = float(np.sum(w_lh * amp_du**2))
    alt_Bdd = float(np.sum(w_lh * amp_dd**2))
    alt_schur = (alt_Bp + alt_Bdu + alt_Bdd) / A_ex

    print(f"  ||(Q B f0)_+||^2 = {norm2_Bp_Q:.10f} (analytic-kz alt: {alt_Bp:.10f})")
    print(f"  ||(B f0)_-up||^2 = {norm2_Bdu:.10f} (analytic-kz alt: {alt_Bdu:.10f})")
    print(f"  ||(B f0)_-dn||^2 = {norm2_Bdd:.10f} (analytic-kz alt: {alt_Bdd:.10f})")
    print(f"  c1_schur         = {c1_schur:.10f} (analytic-kz alt: {alt_schur:.10f})")
    print(f"  c1_total         = {c1_total:.10f} (analytic-kz alt: {c1_cov + alt_schur:.10f})")
    assert abs(norm2_Bp_Q - alt_Bp) < 5e-9
    assert abs(c1_schur - alt_schur) < 5e-9
    assert round(c1_schur, 8) == 0.04646399 and round(alt_schur, 8) == 0.04646399
    assert round(c1_total, 8) == 0.47538782 and round(c1_cov + alt_schur, 8) == 0.47538782

    # 3b. Full 4x4 cylindrical Birman-Schwinger solver (pure NumPy + mpmath):
    #     (m=0, m=3) angular invariant sector for eps in {1e-3, 1e-4, 1e-5, 1e-6}
    kp_m, wkp_m = _log_quad_pos(1e-5, 0.4, 7.0, n_log=72, n_lin=24)
    kz_mp, wkz_mp = _log_quad_pos(1e-8, 0.4, 7.0, n_log=80, n_lin=24)
    kz_m = np.concatenate([-kz_mp[::-1], kz_mp])
    wkz_m = np.concatenate([wkz_mp[::-1], wkz_mp])
    KZ1, KZ2 = np.meshgrid(kz_m, kz_m, indexing="ij")
    Wz_m = (1.0 / math.sqrt(2.0 * math.pi)) * np.exp(-0.5 * (KZ1 - KZ2) ** 2)
    sz_w = np.sqrt(wkz_m)
    Wu_m, Ws_m, _ = np.linalg.svd((sz_w[:, None] * Wz_m) * sz_w[None, :])
    rk_z = int(np.sum(Ws_m > 1e-14))
    Uz_m = Wu_m[:, :rk_z]
    sz_m = Ws_m[:rk_z]

    def get_r_svd(L_ord):
        M_r = np.empty((len(kp_m), len(kp_m)), dtype=np.float64)
        for i in range(len(kp_m)):
            for j in range(i, len(kp_m)):
                x = float(kp_m[i] * kp_m[j])
                val = math.exp(-0.5 * (kp_m[i] - kp_m[j]) ** 2) * float(mp.exp(-x) * mp.besseli(L_ord, x))
                M_r[i, j] = M_r[j, i] = val
        sw = np.sqrt(kp_m * wkp_m)
        ur, sr, _ = np.linalg.svd((sw[:, None] * M_r) * sw[None, :])
        rk = int(np.sum(sr > 1e-14))
        return ur[:, :rk], sr[:rk]

    Ur0, sr0 = get_r_svd(0)
    Ur1, sr1 = get_r_svd(3)
    n0, n1 = len(sr0) * rk_z, len(sr1) * rk_z

    def top2_eigs_power(Kmat):
        # Pure-NumPy Lanczos (28 steps) to extract top 2 eigenvalues cleanly in <0.1s
        rng = np.random.default_rng(123)
        n_d = Kmat.shape[0]
        n_it = 28
        Q = np.zeros((n_it, n_d), dtype=np.float64)
        q = rng.standard_normal(n_d)
        q /= np.linalg.norm(q)
        Q[0] = q
        alphas = np.zeros(n_it)
        betas = np.zeros(n_it - 1)
        for j in range(n_it):
            w = Kmat @ Q[j]
            alphas[j] = float(np.dot(Q[j], w))
            w = w - alphas[j] * Q[j]
            if j > 0:
                w = w - betas[j - 1] * Q[j - 1]
            for _ in range(2):
                w = w - (Q[: j + 1] @ w) @ Q[: j + 1]
            if j + 1 < n_it:
                betas[j] = float(np.linalg.norm(w))
                Q[j + 1] = w / betas[j]
        T = np.diag(alphas)
        for j in range(n_it - 1):
            T[j, j + 1] = T[j + 1, j] = betas[j]
        ev = np.sort(np.linalg.eigvalsh(T))[::-1]
        return float(ev[0]), float(ev[1])

    for eps in [1e-3, 1e-4, 1e-5, 1e-6]:
        E = D - eps
        s = eps * (2 * D - eps)
        KP, KZ = np.meshgrid(kp_m, kz_m, indexing="ij")
        denom = KP**6 + KZ**2 + s
        ap = KP**3

        def proj(Ua, Ub, mult):
            Mz = np.einsum("ij,jp,jq->ipq", mult, Uz_m, Uz_m)
            return np.einsum("ia,ib,ipq->apbq", Ua, Ub, Mz).reshape(Ua.shape[1] * rk_z, Ub.shape[1] * rk_z)

        S0 = np.outer(sr0, sz_m).reshape(-1)
        S1 = np.outer(sr1, sz_m).reshape(-1)
        M_full = np.block(
            [
                [proj(Ur0, Ur0, (D + E) / denom), np.zeros((n0, n1)), proj(Ur0, Ur0, KZ / denom), proj(Ur0, Ur1, ap / denom)],
                [np.zeros((n1, n0)), proj(Ur1, Ur1, (D + E) / denom), proj(Ur1, Ur0, ap / denom), proj(Ur1, Ur1, -KZ / denom)],
                [proj(Ur0, Ur0, KZ / denom), proj(Ur0, Ur1, ap / denom), proj(Ur0, Ur0, (-D + E) / denom), np.zeros((n0, n1))],
                [proj(Ur1, Ur0, ap / denom), proj(Ur1, Ur1, -KZ / denom), np.zeros((n1, n0)), proj(Ur1, Ur1, (-D + E) / denom)],
            ]
        )
        Sv = np.concatenate([S0, S1, S0, S1])
        Km = (Sv[:, None] * M_full) * Sv[None, :]
        Km = 0.5 * (Km + Km.T)
        lam1, lam2_sec = top2_eigs_power(Km)
        t = eps ** (1.0 / 6.0)
        b_est = lam1 - A_ex / t
        c1_est = (b_est - b_ex) / t
        print(
            f"  (m=0,3)-sector SVD eps={eps:.0e}: lam1={lam1:13.7f}, b_est={b_est:+.7f}, c1_est={c1_est:+.6f}, v2_sector={1.0/lam2_sec:.6f}"
        )
        if eps == 1e-6:
            assert abs(c1_est - c1_total) < 0.002, f"c1 mismatch: {c1_est} vs {c1_total}"
            assert abs(b_est - b_ex - c1_total * t) < 0.0002

    # Also verify exact two-term and three-term epsilon(v) inversion at small v
    v_test = 0.002
    eps_3term = (A_ex * v_test) ** 6 * (1.0 + 6.0 * b_ex * v_test + (21.0 * b_ex**2 + 6.0 * A_ex * c1_total) * v_test**2)
    t_3 = eps_3term ** (1.0 / 6.0)
    lhs = 1.0 / v_test
    rhs = A_ex / t_3 + b_ex + c1_total * t_3
    print(f"  Three-term inversion check at v={v_test}: 1/v={lhs:.8f}, A/t+b+c1*t={rhs:.8f}, rel_err={abs(lhs-rhs)/lhs:.2e}")
    assert abs(lhs - rhs) / lhs < 1e-5


if __name__ == "__main__":
    verify_symbolic()
    A_ex, b_ex, c1_cov = verify_mpmath_constants()
    verify_schur_and_full_bs(A_ex, b_ex, c1_cov)
    print("\nALL CONSTANTS CHECKS PASSED")
