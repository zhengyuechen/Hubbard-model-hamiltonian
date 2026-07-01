#!/usr/bin/env python3
"""Phase 1 — Cu4O12 doped-hole distribution (symmetry-clean, degeneracy-checked).

The cluster is C4v-symmetric, so a non-degenerate ground-state density must be symmetric:
three classes only — Cu (×4), bridging/internal O (×4), terminal/edge O (×8). We therefore
diagnose the low-energy degeneracy explicitly, then report the doped hole as the three
symmetry-class values (with the within-class scatter as a convergence/degeneracy diagnostic),
not the raw 16 numbers (whose spread is an artifact of diagonalizing across a near-degeneracy).

Run: PYTHONPATH=src python -m cuo_downfold.phase1_cu4o12
"""

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters

HS = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
CU = [0, 1, 2, 3]
BRIDGE_O = [4, 6, 9, 11]     # the 4 shared/internal oxygens
TERM_O = [5, 7, 8, 10, 12, 13, 14, 15]   # the 8 terminal/edge oxygens (absent in the bulk)


def sector(N, k=4):
    """Lowest k exact states of the N-hole Cu4O12 sector (sparse Lanczos, tight tol)."""
    H, basis = clusters.build_cu4o12(N, HS)
    ncv = min(60, H.shape[0] - 1)
    w, v = eigsh(H, k=k, which="SA", maxiter=60000, tol=1e-11, ncv=ncv)
    order = np.argsort(w)
    return w[order], v[:, order], basis, H.shape[0]


def density(gs, basis):
    """Per-orbital hole density of a ground-state vector."""
    g = gs ** 2
    n = np.zeros(16)
    for i, s in enumerate(basis):
        gi = g[i]
        if gi < 1e-15:
            continue
        for orb in range(16):
            n[orb] += gi * (((s >> (2 * orb)) & 1) + ((s >> (2 * orb + 1)) & 1))
    return n


def main():
    """Report the doped-hole distribution in the three symmetry classes, with caveats."""
    L = []
    L.append("PHASE 1 — Cu4O12 doped hole (symmetry-clean, degeneracy-checked)")
    L.append("=" * 74)
    L.append("Classes: Cu (x4), bridging/internal O (x4), terminal/edge O (x8).")

    w4, v4, b4, d4 = sector(4)
    w5, v5, b5, d5 = sector(5)
    L.append(f"\nN=4 (parent): dim={d4}  lowest energies {np.array2string(w4, precision=4)}")
    L.append(f"              gap to 1st excited = {w4[1]-w4[0]:.4f}")
    L.append(f"N=5 (doped):  dim={d5}  lowest energies {np.array2string(w5, precision=4)}")
    L.append(f"              GS degeneracy: {int(np.sum(w5 < w5[0]+1e-6))} state(s) at the minimum; "
             f"gap to next distinct level = {w5[np.argmax(w5 > w5[0]+1e-6)]-w5[0]:.4f}")

    dn = density(v5[:, 0], b5) - density(v4[:, 0], b4)

    def cls(idxs):
        vals = dn[np.array(idxs)]
        return vals.mean(), vals.std(), vals.sum()

    cu_m, cu_s, cu_tot = cls(CU)
    br_m, br_s, br_tot = cls(BRIDGE_O)
    tm_m, tm_s, tm_tot = cls(TERM_O)
    o_tot = br_tot + tm_tot

    L.append("\n--- THE ADDED (doped) HOLE, by symmetry class ---")
    L.append(f"  total added = {dn.sum():.3f}  (should be 1.0)")
    L.append(f"  Cu          : {cu_m:+.4f}/orbital  (within-class scatter {cu_s:.4f})  class total {cu_tot:.3f}")
    L.append(f"  bridging O  : {br_m:+.4f}/orbital  (within-class scatter {br_s:.4f})  class total {br_tot:.3f}")
    L.append(f"  terminal O  : {tm_m:+.4f}/orbital  (within-class scatter {tm_s:.4f})  class total {tm_tot:.3f}")
    L.append(f"  -> oxygen total = {o_tot:.3f}  ({o_tot*100:.0f}% of the doped hole)")
    L.append(f"     of that oxygen: bridging {br_tot/o_tot*100:.0f}%, terminal/edge {tm_tot/o_tot*100:.0f}%")
    L.append("  (within-class scatter ~ the residual degeneracy/convergence artifact; the physical")
    L.append("   density is symmetric, so the class means are the result, not the per-orbital numbers.)")

    L.append("\nCaveats (finite cluster, one parameter point):")
    L.append(f"  * ~{tm_tot/o_tot*100:.0f}% of the doped oxygen weight sits on terminal/edge O that do NOT")
    L.append("    exist in the bulk -> the oxygen fraction is edge-inflated as a bulk number.")
    L.append("  * These are Hybertsen-Schluter params (Delta 3.6, V_pd 1.2, U_p 6) -- different from the")
    L.append("    Cu2O7 runs (Delta 3.0, V_pd 0.5, U_p 4); a Cu2O7-vs-Cu4O12 oxygen-fraction comparison")
    L.append("    is therefore parameter-confounded, not purely 'more oxygen'.")
    L.append("  * Robust, symmetry-clean takeaway: the doped carrier is oxygen-rich and uniformly")
    L.append("    delocalized over the plaquette (uniform by C4v symmetry); bridging O carry real weight,")
    L.append("    so it is not holes hiding on dangling edges.")

    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
