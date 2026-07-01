#!/usr/bin/env python3
"""Phase 2 operator hunt on Cu4O12 — gate R1 first (one-band adequacy).

Per the pre-registration, the decisive first quantity is R1: how well the 4-site one-band ZR
space holds the EXACT Cu4O12 low-energy ground states. R1 = 1 - retained weight. Pre-committed
threshold: retained >= 0.5 to proceed to the operator decomposition; retained < 0.5 => the
one-band space cannot hold the plaquette-delocalized carrier => "one-band inadequate -> plaquette
unit" (the result, recorded). R1 is about the model space, computed before any operator naming.

Run: PYTHONPATH=src python -m cuo_downfold.phase2_hunt
"""

import itertools

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters

HS = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)


def cu_o_map():
    """Per-Cu list of (oxygen index, hopping sign) for the Cu4O12 geometry."""
    cu_pos = {0: (0, 0), 1: (2, 0), 2: (0, 2), 3: (2, 2)}
    o_pos = [(1, 0), (-1, 0), (0, 1), (0, -1), (3, 0), (2, 1), (2, -1),
             (1, 2), (-1, 2), (0, 3), (3, 2), (2, 3)]
    o_idx = {p: 4 + i for i, p in enumerate(o_pos)}
    m = {c: [] for c in range(4)}
    for c, (cx, cy) in cu_pos.items():
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            p = (cx + dx, cy + dy)
            if p in o_idx:
                s = (1 if dx > 0 else -1) if dy == 0 else -(1 if dy > 0 else -1)
                m[c].append((o_idx[p], s))
    return m


def zr_wannier(params):
    """Per-Cu ZR orbital (Cu d + its 4 O, local one-hole GS), Löwdin-orthonormalized across the 4 Cu.

    Returns (W_spatial 16x4, min overlap eigenvalue). k=1 one-band model space (one ZR per Cu).
    """
    m = cu_o_map()
    cols = []
    for c in range(4):
        os = m[c]
        h = np.zeros((5, 5))
        h[0, 0] = params["eps_d"]
        for k, (o, s) in enumerate(os, 1):
            h[k, k] = params["Delta"]
            h[0, k] = h[k, 0] = s * params["t_pd"]
        w, v = np.linalg.eigh(h)
        g = v[:, 0]
        if g[0] < 0:
            g = -g
        vec = np.zeros(16)
        vec[c] = g[0]
        for k, (o, s) in enumerate(os, 1):
            vec[o] = g[k]
        cols.append(vec)
    C = np.column_stack(cols)
    S = C.T @ C
    ev, U = np.linalg.eigh(S)
    W = C @ (U @ np.diag(1.0 / np.sqrt(ev)) @ U.T)
    return W, float(ev.min())


def spin_lift(W):
    """16x4 spatial -> 32x8 spin-orbital ZR Wannier matrix (mode = 2*orb + spin)."""
    C = np.zeros((32, 8))
    for w in range(4):
        for s in (0, 1):
            for orb in range(16):
                C[2 * orb + s, 2 * w + s] = W[orb, w]
    return C


def retained_weight(N, Wspin):
    """R1 ingredient: weight of the exact N-hole ground state inside the 8-mode one-band space."""
    H, basis = clusters.build_cu4o12(N, HS)
    w, v = eigsh(H, k=1, which="SA", maxiter=60000, tol=1e-10, ncv=min(60, H.shape[0] - 1))
    psi = v[:, 0]
    keep = np.where(np.abs(psi) > 1e-7)[0]          # significant components only
    occ_list = [[m for m in range(32) if (basis[i] >> m) & 1] for i in keep]
    amps = psi[keep]
    active = [list(c) for c in itertools.combinations(range(8), N)]
    ret = 0.0
    for acc in active:
        s = 0.0
        for occ, a in zip(occ_list, amps):
            s += np.linalg.det(Wspin[np.ix_(occ, acc)]) * a
        ret += s * s
    return float(w[0]), ret, H.shape[0], len(keep)


def main():
    """Compute and report R1 (one-band adequacy) for parent and doped Cu4O12."""
    L = []
    L.append("PHASE 2 operator hunt — gate R1 (one-band adequacy), Cu4O12 @ HS")
    L.append("=" * 74)
    W, smin = zr_wannier(HS)
    Wspin = spin_lift(W)
    L.append(f"ZR Wannier (one per Cu) Löwdin conditioning: min overlap eig = {smin:.3f} "
             f"({'ok' if smin > 0.05 else 'ILL-CONDITIONED'})")
    L.append("R1 = 1 - retained weight of the exact GS in the 4-site one-band ZR space.")
    L.append("Pre-committed: retained >= 0.5 -> proceed to operator decomposition; < 0.5 -> one-band")
    L.append("inadequate -> plaquette unit (the result).\n")

    for N, label in ((4, "parent"), (5, "doped")):
        e, ret, dim, nkeep = retained_weight(N, Wspin)
        L.append(f"N={N} ({label}): dim={dim}, kept {nkeep} significant components, E0={e:.4f}")
        L.append(f"   retained weight in one-band = {ret:.3f}   ->  R1 = {1-ret:.3f}   "
                 f"({'one-band OK' if ret >= 0.5 else 'ONE-BAND INADEQUATE'})")

    L.append("\nNote: the ZR orbital includes each Cu's 4 oxygens (with tails), so terminal-O weight is")
    L.append("partly captured. R1 tells us whether the standard 4-site one-band downfolding is even")
    L.append("valid here before we read any operators off it.")
    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
