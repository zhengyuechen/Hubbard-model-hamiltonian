#!/usr/bin/env python3
"""ZR-1a, short pass: retention + ONE-BODY RDM distortion of the des-Cloizeaux downfold.

For the exact Cu4O12 ground state at HS params, on the fixed ZR one-band orbital, compare:
  - rho1_full_eff : the full multiband GS 1-RDM restricted to the 8 effective ZR spin-orbitals
                    (= Wspin^T G Wspin, G the full 32-mode 1-RDM).  Tr = <N_eff> (leaks below N).
  - rho1_P        : the 1-RDM of the NORMALIZED projected state P_W|GS>/sqrt(ret) in the 8-mode
                    effective space.  Tr = N exactly.
Report retention ret, the trace leakage <N_eff> vs N (the memo's particle-number point), and the
correlation-SHAPE distortion D_shape on trace-normalized RDMs (isolates shape from leakage).

Two-body rho2 and the big N=5 sector are the LONGER pass, deferred.
Run: PYTHONPATH=src python <this file>
"""
import itertools
import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models.clusters import build_cu4o12, make_basis, apply_cdag_c
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift


def _popcount64(x):
    """Vectorized SWAR popcount on a uint64 numpy array (for Jordan-Wigner parities)."""
    x = x.astype(np.uint64)
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


def full_1rdm(basis, v0, n_modes=32):
    """Full 32-mode one-body RDM G[m,n] = <v0| c_m^dag c_n |v0>, matching clusters' JW convention."""
    b = np.asarray(basis, dtype=np.uint64)
    order = np.argsort(b)
    sb = b[order]

    def row_of(x):
        pos = np.searchsorted(sb, x)
        return order[pos]

    G = np.zeros((n_modes, n_modes))
    for n in range(n_modes):
        biton = ((b >> np.uint64(n)) & np.uint64(1)).astype(bool)
        # diagonal: number operator
        G[n, n] = float(np.sum(v0[biton] ** 2))
        belown = np.uint64((1 << n) - 1)
        for m in range(n_modes):
            if m == n:
                continue
            s = b[biton]
            amp = v0[biton]
            s1 = s & ~np.uint64(1 << n)                       # after annihilating n
            okm = ((s1 >> np.uint64(m)) & np.uint64(1)) == 0  # create m needs m empty
            s, amp, s1 = s[okm], amp[okm], s1[okm]
            if s.size == 0:
                continue
            ns = s1 | np.uint64(1 << m)
            belowm = np.uint64((1 << m) - 1)
            sign1 = 1 - 2 * (_popcount64(s & belown) & np.uint64(1)).astype(np.int64)
            sign2 = 1 - 2 * (_popcount64(s1 & belowm) & np.uint64(1)).astype(np.int64)
            rows = row_of(ns)
            G[m, n] = float(np.sum(v0[rows] * amp * sign1 * sign2))
    return G


def projected_amps(basis, v0, Wspin, N):
    """GS amplitudes on each effective-orbital N-hole determinant: A0[i] = <det_i(W) | v0>."""
    keep = np.where(np.abs(v0) > 1e-9)[0]
    occ = np.array([[m for m in range(32) if (basis[i] >> m) & 1] for i in keep])  # (nkeep, N)
    amps = v0[keep]
    active = [list(c) for c in itertools.combinations(range(8), N)]
    A0 = np.empty(len(active))
    for i, acc in enumerate(active):
        sub = Wspin[np.ix_(range(32), acc)][occ]          # (nkeep, N, N)
        A0[i] = float(np.sum(np.linalg.det(sub) * amps))
    return A0


def rdm1_from_amps(psi, N):
    """One-body RDM on 8 effective spin-orbitals from a state psi in the make_basis(8,N) space."""
    basis8, index8 = make_basis(8, N)
    rho = np.zeros((8, 8))
    for a in range(8):
        for bmode in range(8):
            acc = 0.0
            for j, s in enumerate(basis8):
                ns, sg = apply_cdag_c(s, a, bmode)
                if ns is not None and ns in index8:
                    acc += psi[j] * sg * psi[index8[ns]]
            rho[a, bmode] = acc
    return rho


def run(N):
    """Retention + one-body RDM distortion for the Cu4O12 GS at sector N (ZR orbital, HS params)."""
    W, smin = zr_wannier(HS)
    Wspin = spin_lift(W)
    H, basis = build_cu4o12(N, HS)
    kk = min(6, H.shape[0] - 1)
    w, v = eigsh(H, k=kk, which="SA", maxiter=80000, tol=1e-10, ncv=min(40, H.shape[0] - 1))
    o = np.argsort(w); w, v = w[o], v[:, o]
    gap = float(w[1] - w[0])
    deg = int(np.sum(np.abs(w - w[0]) < 1e-6 * max(1.0, abs(w[0]))))
    v0 = v[:, 0]

    G = full_1rdm(basis, v0)
    trG = float(np.trace(G))                       # must equal N
    asym = float(np.linalg.norm(G - G.T))          # must be ~0
    rho_full = Wspin.T @ G @ Wspin                 # 8x8 effective 1-RDM
    n_eff = float(np.trace(rho_full))

    A0 = projected_amps(basis, v0, Wspin, N)
    ret = float(A0 @ A0)
    psiP = A0 / np.sqrt(ret)
    rho_P = rdm1_from_amps(psiP, N)                # Tr = N

    def norm(x):
        return x / np.trace(x)
    d_raw = float(np.linalg.norm(rho_full - rho_P) / np.linalg.norm(rho_full))
    d_shape = float(np.linalg.norm(norm(rho_full) - norm(rho_P)) / np.linalg.norm(norm(rho_full)))

    print(f"\n=== N={N} (Cu4O12, ZR orbital, HS)  dim={H.shape[0]} ===")
    print(f"  GS gap={gap:.4f}  ground degeneracy(eigsh)={deg}"
          + ("   [DEGENERATE -> single member's RDM is basis-dependent; Nagaoka caveat]" if deg > 1 else ""))
    print(f"  checks: Tr(G)={trG:.6f} (want {N})   ||G-G^T||={asym:.2e}   Tr(rho_P)={np.trace(rho_P):.6f} (want {N})")
    print(f"  retention ret={ret:.4f}   R1=1-ret={1-ret:.4f}")
    print(f"  trace leakage: <N_eff>={n_eff:.4f}  vs N={N}   (holes outside effective orbitals = {N-n_eff:.4f})")
    print(f"  D_raw(1-body)   = {d_raw*100:.2f}%   (mixes leakage + shape)")
    print(f"  D_shape(1-body) = {d_shape*100:.2f}%   (trace-normalized: pure correlation-shape distortion)")


if __name__ == "__main__":
    print("ZR-1a SHORT pass: retention + one-body RDM distortion (rho2 + N=5 deferred to long pass)")
    for N in (3, 4):
        run(N)
