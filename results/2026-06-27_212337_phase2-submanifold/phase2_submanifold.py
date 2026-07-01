#!/usr/bin/env python3
"""Phase 2 — does ANY sub-manifold de-singularize M? (retention vs energy)

The full-sector downfold is singular because low-retention charge-transfer states are interspersed
at low energy. Energy-below-the-gap and one-band-retention are DIFFERENT axes, so an energy-gap cut
may keep a zero-retention state and leave M singular. This run reports, per sector:
  - per-state one-band retention vs energy order,
  - min-eig(M) on the energy-gap sub-manifold (lowest n below the largest gap) AND the min retention
    inside it (if ~0, energy selection fails — as predicted),
  - min-eig(M) on a RETENTION-selected sub-manifold (retention > 0.5) and whether it is a contiguous
    low-energy block (non-contiguity is itself the finding: CT states interleave the one-band ones).

Run: PYTHONPATH=src python -m cuo_downfold.phase2_submanifold
"""

import itertools
from math import comb

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift

TAU = 0.5  # one-band retention threshold for the retention-selected sub-manifold


def analyze(N, Wspin):
    """Per-state retention and min-eig(M) on full / energy-gap / retention-selected sub-manifolds."""
    Mdim = comb(8, N)
    H, basis = clusters.build_cu4o12(N, HS)
    ncv = min(2 * Mdim + 10, H.shape[0] - 1)
    w, v = eigsh(H, k=Mdim, which="SA", maxiter=80000, tol=1e-9, ncv=ncv)
    o = np.argsort(w)
    w, v = w[o], v[:, o]
    occ = np.array([[m for m in range(32) if (s >> m) & 1] for s in basis])
    WO = Wspin[occ]
    active = list(itertools.combinations(range(8), N))
    D = np.empty((len(basis), Mdim))
    for i, acc in enumerate(active):
        D[:, i] = np.linalg.det(WO[:, :, list(acc)])
    A = D.T @ v
    M = A.T @ A
    ret = np.diag(M).copy()

    def mineig(idx):
        return float(np.linalg.eigvalsh(M[np.ix_(idx, idx)]).min()) if idx else float("nan")

    ng = int(np.argmax(np.diff(w))) + 1
    egap = list(range(ng))
    rsel = [j for j in range(Mdim) if ret[j] > TAU]
    contiguous = (rsel == list(range(len(rsel))))
    return dict(w=w, ret=ret, Mdim=Mdim, dim=H.shape[0],
                mineig_full=mineig(list(range(Mdim))),
                ng=ng, mineig_egap=mineig(egap), ret_min_below_gap=float(ret[:ng].min()),
                n_rsel=len(rsel), mineig_rsel=mineig(rsel), contiguous=contiguous,
                rsel_idx=rsel)


def main():
    """Report whether energy-gap or retention selection de-singularizes M, per sector."""
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    L = []
    L.append("PHASE 2 — sub-manifold conditioning: does any selection de-singularize M? (Cu4O12 @ HS)")
    L.append("=" * 80)
    for N, label in ((4, "parent"), (5, "doped")):
        r = analyze(N, Wspin)
        L.append(f"\nN={N} ({label}): dim={r['dim']}, full C(8,N)={r['Mdim']}, "
                 f"min-eig(M) full = {r['mineig_full']:.4f} (singular)")
        # retention vs energy: how many low-retention states sit in the low-energy window
        low_ret_positions = [j for j in range(r['Mdim']) if r['ret'][j] < 0.1]
        L.append(f"  per-state retention: {np.array2string(r['ret'][:min(r['Mdim'],24)], precision=2)}"
                 f"{' ...' if r['Mdim'] > 24 else ''}")
        L.append(f"  zero-retention states (<0.1) sit at energy positions: {low_ret_positions[:12]}"
                 f"{' ...' if len(low_ret_positions) > 12 else ''}")
        L.append(f"  [energy-gap sub-manifold] lowest {r['ng']} below the largest gap: "
                 f"min-eig(M)={r['mineig_egap']:.4f}, min retention inside={r['ret_min_below_gap']:.3f}"
                 f"  -> {'STILL SINGULAR (energy selection fails)' if r['mineig_egap'] < 0.05 else 'OK'}")
        L.append(f"  [retention sub-manifold] {r['n_rsel']} states with retention>{TAU}: "
                 f"min-eig(M)={r['mineig_rsel']:.4f}  -> "
                 f"{'usable' if r['mineig_rsel'] > 0.05 else 'still ill-conditioned'}")
        L.append(f"     contiguous low-energy block? {r['contiguous']}  "
                 f"(False => CT states interleave the one-band ones — itself the finding)")
        if not r['contiguous']:
            L.append(f"     retention-selected energy positions: {r['rsel_idx'][:20]}"
                     f"{' ...' if len(r['rsel_idx']) > 20 else ''}")
    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
