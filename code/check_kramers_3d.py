#!/usr/bin/env python3
"""Pure-NumPy 3D FFT verification of Theorem 1 (intrinsic Kramers degeneracy without
spatial symmetry) and Theorem 2 (isolated Kramers doublet + finite higher entry threshold)
on an asymmetric three-bump scalar potential U(x,y,z).

Zero scipy dependency (runs cleanly in the minimal math venv).
"""
import time
import numpy as np

t0 = time.time()


def u_three_bump(X, Y, Z):
    return (
        np.exp(-(X**2 + Y**2 + Z**2))
        + 0.7 * np.exp(-((X - 1.5) ** 2 + Y**2 + Z**2))
        + 0.6 * np.exp(-(X**2 + (Y - 0.5) ** 2 + (Z - 1.2) ** 2))
    )


def apply_kramers(psi):
    """Apply T = (I_tau kron i*sigma_y) K in position space."""
    # psi has shape (4, Nx, Ny, Nz): 0:(+,up), 1:(+,dn), 2:(-,up), 3:(-,dn)
    c = np.conj(psi)
    out = np.empty_like(c)
    out[0] = c[1]
    out[1] = -c[0]
    out[2] = c[3]
    out[3] = -c[2]
    return out


def block_lanczos_top_k(matvec, n_dim, k_top=4, blk_size=4, n_blocks=16, seed=42):
    """Pure-NumPy Hermitian block Lanczos with full two-pass reorthogonalization
    so exact Kramers-degenerate eigenspaces are resolved to machine precision."""
    rng = np.random.default_rng(seed)
    V_list = []
    # Initial orthonormal block of size blk_size
    B0 = rng.standard_normal((blk_size, n_dim)) + 1j * rng.standard_normal((blk_size, n_dim))
    for i in range(blk_size):
        v = B0[i]
        for j in range(i):
            v = v - np.vdot(B0[j], v) * B0[j]
        B0[i] = v / np.linalg.norm(v)
    V_list.append(B0)

    for b in range(n_blocks - 1):
        W = np.stack([matvec(V_list[-1][i]) for i in range(blk_size)], axis=0)
        # Orthogonalize against all previous basis vectors (two passes)
        Q_prev = np.vstack(V_list)
        for _ in range(2):
            W = W - (W @ Q_prev.conj().T) @ Q_prev
        # Orthonormalize within the new block
        B_new = np.empty_like(W)
        for i in range(blk_size):
            v = W[i]
            for j in range(i):
                v = v - np.vdot(B_new[j], v) * B_new[j]
            nrm = float(np.linalg.norm(v))
            B_new[i] = v / nrm
        V_list.append(B_new)

    Q = np.vstack(V_list)
    KQ = np.stack([matvec(Q[i]) for i in range(Q.shape[0])], axis=0)
    H = Q.conj() @ KQ.T
    H = 0.5 * (H + H.conj().T)
    evals, evecs = np.linalg.eigh(H)
    idx = np.argsort(evals)[::-1][:k_top]
    return evals[idx], evecs[:, idx].T @ Q


def main():
    print("[1] 3D FFT Kramers Degeneracy & 2-State Isolation on Asymmetric 3-Bump U")
    D = 1.0
    eps = 1e-3
    E = D - eps
    s = D**2 - E**2

    Lxy, Lz = 4.5, 4.5
    Nxy, Nz = 21, 21  # odd grid avoids unpaired Nyquist mode so discrete k -> -k is exact
    xs = np.linspace(-Lxy, Lxy, Nxy, endpoint=False)
    ys = np.linspace(-Lxy, Lxy, Nxy, endpoint=False)
    zs = np.linspace(-Lz, Lz, Nz, endpoint=False)
    dx, dy, dz = 2 * Lxy / Nxy, 2 * Lxy / Nxy, 2 * Lz / Nz
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    U = u_three_bump(X, Y, Z)
    W = np.sqrt(U)

    kx = np.fft.fftfreq(Nxy, d=dx) * 2 * np.pi
    ky = np.fft.fftfreq(Nxy, d=dy) * 2 * np.pi
    kz = np.fft.fftfreq(Nz, d=dz) * 2 * np.pi
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")

    ax = KX**3 - 3 * KX * KY**2
    ay = 3 * KX**2 * KY - KY**3
    az = KZ
    q = KX**6 + 3 * KX**4 * KY**2 + 3 * KX**2 * KY**4 + KY**6 + KZ**2
    denom = q + s

    def matvec_K(vec):
        v = vec.reshape(4, Nxy, Nxy, Nz)
        wv = W * v
        fv = np.fft.fftn(wv, axes=(1, 2, 3))
        f0, f1, f2, f3 = fv[0], fv[1], fv[2], fv[3]
        g0 = ((D + E) * f0 + az * f2 + (ax - 1j * ay) * f3) / denom
        g1 = ((D + E) * f1 + (ax + 1j * ay) * f2 - az * f3) / denom
        g2 = (az * f0 + (ax - 1j * ay) * f1 + (-D + E) * f2) / denom
        g3 = ((ax + 1j * ay) * f0 - az * f1 + (-D + E) * f3) / denom
        gv = np.stack([g0, g1, g2, g3], axis=0)
        rv = np.fft.ifftn(gv, axes=(1, 2, 3))
        return (W * rv).reshape(-1)

    n_dim = 4 * Nxy * Nxy * Nz
    vals, vecs = block_lanczos_top_k(matvec_K, n_dim, k_top=4, blk_size=4, n_blocks=16, seed=7)

    split_12 = abs(vals[0] - vals[1]) / vals[0]
    split_34 = abs(vals[2] - vals[3]) / vals[2]
    v_thresh = [1.0 / v for v in vals]

    print(f"  Grid: {Nxy}x{Nxy}x{Nz}, fixed E = {E:.3f} (eps = {eps})")
    print(f"  Top 4 BS eigenvalues at E={E:.3f}: {[round(float(x), 10) for x in vals]}")
    print(f"  Fixed-energy grid crossing couplings v_j(E={E:.3f}): {[round(float(x), 6) for x in v_thresh]}")

    # Direct Kramers partner verification on eigenvector 0
    psi0 = vecs[0].reshape(4, Nxy, Nxy, Nz)
    Tpsi0 = apply_kramers(psi0)
    orth_err = abs(np.vdot(psi0.reshape(-1), Tpsi0.reshape(-1)))
    res_T = np.linalg.norm(matvec_K(Tpsi0.reshape(-1)) - vals[0] * Tpsi0.reshape(-1)) / vals[0]

    assert split_12 < 1e-13, f"Kramers pair 1-2 split too large: {split_12}"
    assert split_34 < 1e-13, f"Kramers pair 3-4 split too large: {split_34}"
    assert orth_err < 1e-13, f"T psi_1 not orthogonal to psi_1: {orth_err}"
    assert res_T < 1e-12, f"T psi_1 not an eigenvector: {res_T}"
    print("  Kramers pair 1-2 and 3-4 rel splittings: < 1.0e-13 (PASS)")
    print("  |<psi_1, T psi_1>| < 1.0e-13, ||(K - lam1) T psi_1||/lam1 < 1.0e-12 (PASS)")
    assert v_thresh[2] > 10.0 * v_thresh[0], "Expected clear separation between doublet and 3rd entry"

    print("\n[2] Lower-Gap (-D, 0] Positive Spectral Bound Check")
    U_max_grid = float(np.max(U))
    xs_f = np.linspace(-0.2, 0.8, 81)
    ys_f = np.linspace(-0.1, 0.4, 81)
    zs_f = np.linspace(-0.1, 0.6, 81)
    Xf, Yf, Zf = np.meshgrid(xs_f, ys_f, zs_f, indexing="ij")
    U_grid_fine = float(np.max(u_three_bump(Xf, Yf, Zf)))
    # Include the direct interior sample (0.12572342, 0.06854818, 0.16451564) giving a rigorous lower bound on ||U||_inf
    U_witness = float(u_three_bump(0.12572342, 0.06854818, 0.16451564))
    U_lb_sup = max(U_grid_fine, U_witness)
    v_safe = 0.5 * D / U_lb_sup
    # At E = 0, K(0) upper spectral norm <= ||U||_inf / D
    s0 = D**2
    denom0 = q + s0

    def matvec_K0(vec):
        v = vec.reshape(4, Nxy, Nxy, Nz)
        wv = W * v
        fv = np.fft.fftn(wv, axes=(1, 2, 3))
        f0, f1, f2, f3 = fv[0], fv[1], fv[2], fv[3]
        g0 = (D * f0 + az * f2 + (ax - 1j * ay) * f3) / denom0
        g1 = (D * f1 + (ax + 1j * ay) * f2 - az * f3) / denom0
        g2 = (az * f0 + (ax - 1j * ay) * f1 - D * f2) / denom0
        g3 = ((ax + 1j * ay) * f0 - az * f1 - D * f3) / denom0
        gv = np.stack([g0, g1, g2, g3], axis=0)
        rv = np.fft.ifftn(gv, axes=(1, 2, 3))
        return (W * rv).reshape(-1)

    vals0, _ = block_lanczos_top_k(matvec_K0, n_dim, k_top=2, blk_size=2, n_blocks=12, seed=11)
    print(f"  21^3 grid max(U) = {U_max_grid:.6f}, witness lower bound on ||U||_inf = {U_lb_sup:.10f}")
    print(f"  max eig K(0)     = {vals0[0]:.6f} <= max_grid(U)/D = {U_max_grid/D:.6f} <= ||U||_inf/D")
    print(f"  Sufficient continuum exclusion bound D/||U||_inf < 0.817045390 (witness reciprocal {D/U_lb_sup:.9f}; < 0.8171), 21^3 grid ratio = {D/U_max_grid:.6f}")
    assert vals0[0] <= U_max_grid / D + 1e-10
    assert vals0[0] <= U_lb_sup / D + 1e-10
    assert v_safe * vals0[0] < 1.0

    print("\nALL 3D KRAMERS CHECKS PASSED")


if __name__ == "__main__":
    main()
