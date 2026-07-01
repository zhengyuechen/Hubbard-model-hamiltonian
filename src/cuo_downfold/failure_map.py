#!/usr/bin/env python3
"""Item 5 — the one-band validity (failure) map over the charge-transfer (ZSA) plane.

Sweeps the Cu4O12 plaquette across (Delta, U_d) and reports where the one-band ZR / extended-Hubbard
description holds. Per the frozen pre-registration (docs/2026-06-27-failure-map-preregistration.md):

  - R1(N) = 1 - weight of the exact N-hole ground state inside the 4-site ZR one-band space, with the
    ZR space REBUILT at each parameter point (adaptive one-band test). Primary 2-D map, N=4 and N=5.
    R1 is averaged over the (near-)degenerate ground manifold so it is well-defined where states cross.
  - A 1-D deep cut along Delta (at U_d=8.8) reporting the conditioning min-eig(M) and the operator
    residual R2, to show the deeper validity tracks the cheap R1.

Reuses the audited machinery: zr_wannier/spin_lift (phase2_hunt), op4/chi_block/decompose/OPS
(phase2_decompose), build_cu4o12 (models.clusters). Run:
    PYTHONPATH=src python -m cuo_downfold.failure_map
"""

import itertools
from datetime import datetime
from math import comb
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters
from cuo_downfold.models.clusters import make_basis
from cuo_downfold.phase2_hunt import zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import op4, chi_block, decompose, OPS

BASE = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)   # HS point
DELTAS = [1.0, 1.5, 2.0, 2.5, 3.0, 3.6, 4.0, 4.5, 5.0, 6.0, 7.0]
UDS = [3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 8.8, 10.0, 12.0]
CUT_DELTAS = [1.5, 2.5, 3.0, 3.6, 4.5, 6.0]
DEG_TOL = 1e-4   # energies within this of the GS count as the degenerate ground manifold


def occ_array(N):
    """Occupied-mode index array (dim x N) for the 32-mode N-hole basis, in build_cu4o12 order."""
    basis, _ = make_basis(32, N)
    return np.array([[m for m in range(32) if (s >> m) & 1] for s in basis])


def active_dets(N, Wspin, occ):
    """Determinant overlaps D (n_active x dim): det of the ZR-Wannier rows for each one-band config.

    Row a, column (basis state) j is <det of active config a | basis state j> in the ZR space, so
    D @ psi projects an exact state onto each one-band determinant. Depends on the ZR space (Delta),
    not on U_d, so it is reused across the U_d row of the grid.
    """
    WO = Wspin[occ]                                   # (dim, N, 8)
    rows = [np.linalg.det(WO[:, :, list(acc)]) for acc in itertools.combinations(range(8), N)]
    return np.array(rows)


def gs_retained(H, D, k=6):
    """Weight of the (degeneracy-averaged) ground manifold inside the one-band space spanned by D."""
    ncv = min(max(2 * k + 10, 20), H.shape[0] - 1)
    w, v = eigsh(H, k=k, which="SA", maxiter=80000, tol=1e-9, ncv=ncv)
    o = np.argsort(w)
    w, v = w[o], v[:, o]
    deg = np.where(np.abs(w - w[0]) < DEG_TOL)[0]
    proj = D @ v[:, deg]                              # (n_active, n_deg)
    return float((proj ** 2).sum() / len(deg))


def r1_grid(N):
    """2-D R1 map (rows=U_d, cols=Delta) for the N-hole sector; ZR space rebuilt at each Delta."""
    occ = occ_array(N)
    R1 = np.empty((len(UDS), len(DELTAS)))
    for cj, delta in enumerate(DELTAS):
        W, _ = zr_wannier({**BASE, "Delta": delta})
        D = active_dets(N, spin_lift(W), occ)
        for ri, ud in enumerate(UDS):
            H, _ = clusters.build_cu4o12(N, {**BASE, "Delta": delta, "U_d": ud})
            R1[ri, cj] = 1.0 - gs_retained(H, D)
    return R1


def project_at(N, Wspin, params):
    """Lowest C(8,N) exact states and projection A (active-det x states) at given params.

    Parameterized copy of phase2_decompose.project (which hardcodes HS) so the deep cut can vary Delta.
    """
    Mdim = comb(8, N)
    H, basis = clusters.build_cu4o12(N, params)
    ncv = min(2 * Mdim + 10, H.shape[0] - 1)
    w, v = eigsh(H, k=Mdim, which="SA", maxiter=80000, tol=1e-9, ncv=ncv)
    o = np.argsort(w)
    w, v = w[o], v[:, o]
    occ = np.array([[m for m in range(32) if (s >> m) & 1] for s in basis])
    WO = Wspin[occ]
    D = np.array([np.linalg.det(WO[:, :, list(acc)]) for acc in itertools.combinations(range(8), N)])
    return w, D @ v


def deep_cut(N):
    """Conditioning min-eig(M) and operator residual R2 along Delta at U_d=8.8, retained sub-manifold."""
    opmats = {k: op4(N, k) for k in OPS}             # one-band operators are parameter-independent
    rows = []
    for delta in CUT_DELTAS:
        params = {**BASE, "Delta": delta}
        W, _ = zr_wannier(params)
        w, A = project_at(N, spin_lift(W), params)
        ret = np.sum(A ** 2, axis=0)
        sel = [j for j in range(len(w)) if ret[j] > 0.5]
        if len(sel) < 2:
            rows.append((delta, len(sel), float("nan"), float("nan")))
            continue
        C, Em, meig = chi_block(w, A, sel)
        _, r2, _, _, _ = decompose(C, Em, opmats)
        rows.append((delta, len(sel), meig, r2))
    return rows


def figure(R1p, R1d, cut_d, path):
    """Two R1 heatmaps (parent, doped) over the ZSA plane + the doped deep-cut line plot."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    for a, R1, title in ((ax[0], R1p, "parent (N=4)"), (ax[1], R1d, "doped (N=5)")):
        pc = a.pcolormesh(DELTAS, UDS, R1, cmap="RdYlGn_r", vmin=0, vmax=1, shading="nearest")
        a.plot([min(DELTAS), max(DELTAS)], [min(DELTAS), max(DELTAS)], "k--", lw=1, alpha=0.6)
        a.plot(3.6, 8.8, "w*", ms=15, mec="k", mew=0.8)
        a.set_xlabel(r"$\Delta$ (charge-transfer energy)")
        a.set_ylabel(r"$U_d$ (Cu Hubbard)")
        a.set_title(f"one-band failure R1 — {title}")
        fig.colorbar(pc, ax=a, label="R1 = 1 - retained")
    deltas = [r[0] for r in cut_d]
    ax[2].plot(deltas, [1 - r[2] for r in cut_d], "o-", label="1 - min-eig(M)")
    ax[2].plot(deltas, [r[3] for r in cut_d], "s-", label="R2 (outside ext-Hubbard)")
    ax[2].axvline(3.6, color="gray", ls=":", lw=1)
    ax[2].set_xlabel(r"$\Delta$ (at $U_d=8.8$)")
    ax[2].set_title("doped deep metrics vs $\\Delta$")
    ax[2].set_ylim(0, 1)
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main():
    """Run the 2-D R1 maps + the deep cut, write results.txt, the arrays, and the figure."""
    stamp = datetime.now().strftime("%Y-%m-%d_%H%M%S")
    out = Path(__file__).resolve().parents[2] / "results" / f"{stamp}_failure-map-zsa-plane"
    out.mkdir(parents=True, exist_ok=True)

    R1p = r1_grid(4)
    R1d = r1_grid(5)
    cut_p = deep_cut(4)
    cut_d = deep_cut(5)

    L = []
    L.append("ITEM 5 — one-band validity (failure) map over the (Delta, U_d) ZSA plane")
    L.append("=" * 78)
    L.append("R1 = 1 - retained weight of the exact GS in the adaptive 4-site ZR one-band space.")
    L.append(f"Delta cols = {DELTAS}")
    L.append(f"U_d  rows = {UDS}")
    for name, R1 in (("parent N=4", R1p), ("doped N=5", R1d)):
        L.append(f"\nR1 — {name}  (rows U_d high->low, cols Delta low->high):")
        for ri in range(len(UDS) - 1, -1, -1):
            L.append(f"  U_d={UDS[ri]:4.1f} | " + " ".join(f"{R1[ri, cj]:4.2f}" for cj in range(len(DELTAS))))
    L.append("\nDeep cut at U_d=8.8 (Delta, #retained, min-eig(M), R2):")
    for name, cut in (("parent N=4", cut_p), ("doped N=5", cut_d)):
        L.append(f"  {name}:")
        for d, ns, me, r2 in cut:
            L.append(f"    Delta={d:4.1f}  retained={ns:2d}  min-eig(M)={me:6.3f}  R2={r2*100:6.2f}%")
    L.append("\nHS anchor (Delta=3.6, U_d=8.8): parent R1={:.3f}, doped R1={:.3f}".format(
        R1p[UDS.index(8.8), DELTAS.index(3.6)], R1d[UDS.index(8.8), DELTAS.index(3.6)]))
    text = "\n".join(L)
    print(text)

    (out / "results.txt").write_text(text, encoding="utf-8")
    np.savez(out / "failure_map.npz", deltas=DELTAS, uds=UDS, r1_parent=R1p, r1_doped=R1d,
             cut_parent=np.array(cut_p), cut_doped=np.array(cut_d))
    figure(R1p, R1d, cut_d, out / "failure_map.png")
    print(f"\n[saved] {out}")
    return text


if __name__ == "__main__":
    main()
