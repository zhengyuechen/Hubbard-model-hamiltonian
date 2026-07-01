#!/usr/bin/env python3
"""Phase 2 — many-body downfolding conditioning gate: min-eig(M) before any decomposition.

The canonical (des Cloizeaux/Löwdin) H_eff matches the lowest C(8,N) exact states to the 4-site
one-band sector and needs M^{-1/2}, where M_ij = <Psi_i|P|Psi_j> is the C(8,N)xC(8,N) overlap of
the *projected* exact states. min-eig(M) — not the single-particle ZR overlap — controls whether
H_eff and every operator read off it are trustworthy. A small min-eig(M) (a weakly-retained matched
state, or two states projecting nearly parallel) is exactly where a spurious operator is
manufactured. Pre-committed gate: min-eig(M) >~ 0.05 to trust the full-C(8,N) decomposition; below
that, the operators (especially any survivor) are marginal and one must instead match a
gap-separated sub-manifold.

Run: PYTHONPATH=src python -m cuo_downfold.phase2_conditioning
"""

import itertools
from math import comb

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift


def conditioning(N, Wspin):
    """min-eig of the many-body projected-state overlap M for the lowest C(8,N) states."""
    Mdim = comb(8, N)
    H, basis = clusters.build_cu4o12(N, HS)
    ncv = min(2 * Mdim + 10, H.shape[0] - 1)
    w, v = eigsh(H, k=Mdim, which="SA", maxiter=80000, tol=1e-9, ncv=ncv)
    order = np.argsort(w)
    w, v = w[order], v[:, order]

    occ = np.array([[m for m in range(32) if (s >> m) & 1] for s in basis])  # (Ns, N)
    WO = Wspin[occ]                                                          # (Ns, N, 8)
    active = list(itertools.combinations(range(8), N))
    D = np.empty((len(basis), Mdim))
    for i, acc in enumerate(active):
        D[:, i] = np.linalg.det(WO[:, :, list(acc)])
    A = D.T @ v                       # (active, states) = (Mdim, Mdim)
    M = A.T @ A                        # projected-state overlap (states x states)
    eigM = np.linalg.eigvalsh(M)
    ret = np.diag(M)                  # per-matched-state retained weight
    gaps = np.diff(w)
    g_i = int(np.argmax(gaps))
    return dict(Mdim=Mdim, dim=H.shape[0], min_eigM=float(eigM.min()),
                ret_min=float(ret.min()), ret_mean=float(ret.mean()),
                top_gap=float(gaps[g_i]), top_gap_after=g_i + 1, e0=float(w[0]))


def main():
    """Report min-eig(M) for parent and doped, with the sub-manifold info if it's small."""
    W, smin = zr_wannier(HS)
    Wspin = spin_lift(W)
    L = []
    L.append("PHASE 2 — many-body downfolding conditioning: min-eig(M), Cu4O12 @ HS")
    L.append("=" * 76)
    L.append(f"(single-particle ZR overlap min-eig = {smin:.3f} — the model space; NOT the gate below)")
    L.append("Gate: min-eig(M) >~ 0.05 -> trust the full C(8,N) decomposition; smaller -> operators")
    L.append("marginal, match a gap-separated sub-manifold instead.\n")
    for N, label in ((4, "parent"), (5, "doped")):
        r = conditioning(N, Wspin)
        verdict = "OK -> decomposition trustworthy" if r["min_eigM"] > 0.05 else \
                  "SMALL -> operators marginal; use a gap-separated sub-manifold"
        L.append(f"N={N} ({label}): dim={r['dim']}, matched C(8,N)={r['Mdim']} states")
        L.append(f"   min-eig(M)        = {r['min_eigM']:.4f}   ->  {verdict}")
        L.append(f"   retained weight   : min {r['ret_min']:.3f}, mean {r['ret_mean']:.3f} over the matched states")
        L.append(f"   largest spectral gap inside the window: {r['top_gap']:.4f} after state "
                 f"{r['top_gap_after']}/{r['Mdim']}  (a clean sub-manifold boundary if min-eig(M) is small)")
    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
