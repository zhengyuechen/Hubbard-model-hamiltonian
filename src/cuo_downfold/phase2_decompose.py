#!/usr/bin/env python3
"""Phase 2 — operator decomposition on the conditioning-clean sub-manifold (full V_known dictionary).

Per pre-reg v4, with the dictionary AUDITED to match the registered exhaustive V_known: adds the
previously-missing P' (diagonal pair hop), X' (correlated diagonal/NNN hop), and the standard 3-site
correlated hop to {const,eps,U,t,t',V,V',J,J',X,P}. (X is the bond-charge term; not duplicated.)

Reports, on the retained low-energy block (retention>0.5) of Cu4O12 at HS parameters:
  - per-sector couplings, R2 (weight outside V_known), identifiable rank, centered-R2;
  - the 16-vs-61 robustness cross-check at N=4;
  - a JOINT cross-sector fit: one shared physical coupling set across N=3,4,5 with per-sector
    constant (chemical-potential) gauges -- the clean test of filling-(in)dependence.

Run: PYTHONPATH=src python -m cuo_downfold.phase2_decompose
"""

import itertools
from math import comb

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters
from cuo_downfold.models.clusters import make_basis, apply_cdag_c, _create, _annihilate
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift

NN = [(0, 1), (0, 2), (1, 3), (2, 3)]
DIAG = [(0, 3), (1, 2)]
NN_ADJ = {0: [1, 2], 1: [0, 3], 2: [0, 3], 3: [1, 2]}
OPS = ["const", "eps", "U", "t", "tp", "V", "Vp", "J", "Jp", "X", "P", "Pp", "Xp", "t3"]
PHYS = ["U", "t", "tp", "V", "Vp", "J", "Jp", "X", "P", "Pp", "Xp", "t3"]   # non-gauge couplings


def _apply_ops(state, ops):
    s, sg = state, 1
    for typ, p in reversed(ops):
        s2, g = (_annihilate(s, p) if typ == "ann" else _create(s, p))
        if s2 is None:
            return None, 0
        s, sg = s2, sg * g
    return s, sg


def op4(N, kind):
    """4-site one-band operator matrix in the N-hole determinant basis (site i -> modes 2i, 2i+1)."""
    basis, index = make_basis(8, N)
    d = len(basis)
    M = np.zeros((d, d))

    def nocc(s, i):
        return ((s >> (2 * i)) & 1) + ((s >> (2 * i + 1)) & 1)

    def density_hop(s, col, bonds):
        for i, j in bonds:
            for spin in (0, 1):
                fac = ((s >> (2 * i + (1 - spin))) & 1) + ((s >> (2 * j + (1 - spin))) & 1)
                if fac:
                    for a, b in ((2 * i + spin, 2 * j + spin), (2 * j + spin, 2 * i + spin)):
                        ns, sg = apply_cdag_c(s, a, b)
                        if ns is not None and ns in index:
                            M[index[ns], col] += fac * sg

    def pairhop(s, col, bonds):
        for i, j in bonds:
            for ops in ([("cre", 2 * i), ("cre", 2 * i + 1), ("ann", 2 * j + 1), ("ann", 2 * j)],
                        [("cre", 2 * j), ("cre", 2 * j + 1), ("ann", 2 * i + 1), ("ann", 2 * i)]):
                ns, sg = _apply_ops(s, ops)
                if ns is not None and ns in index:
                    M[index[ns], col] += sg

    for col, s in enumerate(basis):
        if kind == "const":
            M[col, col] += 1.0
        elif kind == "eps":
            M[col, col] += bin(s).count("1")
        elif kind == "U":
            M[col, col] += sum(((s >> (2 * i)) & 1) * ((s >> (2 * i + 1)) & 1) for i in range(4))
        elif kind in ("V", "Vp"):
            for i, j in (NN if kind == "V" else DIAG):
                M[col, col] += nocc(s, i) * nocc(s, j)
        elif kind in ("t", "tp"):
            for i, j in (NN if kind == "t" else DIAG):
                for spin in (0, 1):
                    for a, b in ((2 * i + spin, 2 * j + spin), (2 * j + spin, 2 * i + spin)):
                        ns, sg = apply_cdag_c(s, a, b)
                        if ns is not None and ns in index:
                            M[index[ns], col] += sg
        elif kind in ("J", "Jp"):
            for i, j in (NN if kind == "J" else DIAG):
                szi = 0.5 * (((s >> (2 * i)) & 1) - ((s >> (2 * i + 1)) & 1))
                szj = 0.5 * (((s >> (2 * j)) & 1) - ((s >> (2 * j + 1)) & 1))
                M[col, col] += szi * szj
                for ops in ([("cre", 2 * i), ("ann", 2 * i + 1), ("cre", 2 * j + 1), ("ann", 2 * j)],
                            [("cre", 2 * i + 1), ("ann", 2 * i), ("cre", 2 * j), ("ann", 2 * j + 1)]):
                    ns, sg = _apply_ops(s, ops)
                    if ns is not None and ns in index:
                        M[index[ns], col] += 0.5 * sg
        elif kind == "X":
            density_hop(s, col, NN)
        elif kind == "Xp":
            density_hop(s, col, DIAG)
        elif kind == "P":
            pairhop(s, col, NN)
        elif kind == "Pp":
            pairhop(s, col, DIAG)
        elif kind == "t3":
            for j in range(4):
                for i in NN_ADJ[j]:
                    for k in NN_ADJ[j]:
                        if i == k:
                            continue
                        for spin in (0, 1):
                            fac = (s >> (2 * j + (1 - spin))) & 1
                            if fac:
                                ns, sg = apply_cdag_c(s, 2 * i + spin, 2 * k + spin)
                                if ns is not None and ns in index:
                                    M[index[ns], col] += fac * sg
        else:
            raise ValueError(kind)
    return 0.5 * (M + M.T)


def project(N, Wspin):
    """Lowest C(8,N) exact states of Cu4O12, energies, and projection A (active-det x states)."""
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
    return w, D.T @ v


def chi_block(w, A, sel):
    """Löwdin-orthonormalized projected states C (active x k) and matched energies E."""
    Am = A[:, sel]
    Em = w[sel]
    ev, U = np.linalg.eigh(Am.T @ Am)
    C = Am @ (U @ np.diag(1.0 / np.sqrt(np.clip(ev, 1e-12, None))) @ U.T)
    return C, Em, float(ev.min())


def decompose(C, Em, opmats):
    """Fit H_eff (diag(Em) in chi basis) to the dictionary; couplings, R2, centered-R2, rank."""
    Oc = {k: C.T @ O @ C for k, O in opmats.items()}
    target = np.diag(Em).ravel()
    Mmat = np.column_stack([Oc[k].ravel() for k in OPS])
    g, *_ = np.linalg.lstsq(Mmat, target, rcond=None)
    resid = float(np.linalg.norm(Mmat @ g - target) / np.linalg.norm(target))
    # centered-R2: residual relative to the *non-constant* part of H_eff (mean energy removed),
    # to show the result is not a constant-energy-offset artifact.
    tcen = np.diag(Em - Em.mean()).ravel()
    resid_c = float(np.linalg.norm(Mmat @ g - target) / (np.linalg.norm(tcen) + 1e-12))
    rank = int(np.linalg.matrix_rank(Mmat, tol=1e-9))
    return dict(zip(OPS, g)), resid, resid_c, rank, Oc


def main():
    """Per-sector + joint cross-sector decomposition on the retained sub-manifold."""
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    L = []
    L.append("PHASE 2 — operator decomposition, full V_known dictionary (Cu4O12 @ HS)")
    L.append("=" * 78)
    L.append("Dictionary: " + ", ".join(OPS))

    blocks = {}
    for N in (3, 4, 5):
        opmats = {k: op4(N, k) for k in OPS}
        w, A = project(N, Wspin)
        ret = np.sum(A ** 2, axis=0)
        sel = [j for j in range(len(w)) if ret[j] > 0.5]
        C, Em, meig = chi_block(w, A, sel)
        g, r2, r2c, rank, Oc = decompose(C, Em, opmats)
        blocks[N] = dict(C=C, Em=Em, opmats=opmats, sel=sel)
        tref = abs(g["t"]) if abs(g["t"]) > 1e-9 else 1.0
        L.append(f"\nN={N}: matched {len(sel)}/{comb(8,N)}, min-eig(M_sub)={meig:.3f}, rank {rank}/{len(OPS)}")
        L.append(f"   R2={r2*100:.2f}%  centered-R2={r2c*100:.2f}%  "
                 f"({'extended-Hubbard spans it' if r2 < 0.05 else 'NON-NEGLIGIBLE outside V_known'})")
        L.append("   /t: " + "  ".join(f"{k}={g[k]/tref:+.2f}" for k in PHYS))

    # N=4 robustness: gap-16 vs retained-61
    opm4 = blocks[4]["opmats"]
    w4, A4 = project(4, Wspin)
    C16, E16, _ = chi_block(w4, A4, list(range(16)))
    g16, _, _, _, _ = decompose(C16, E16, opm4)
    ret4 = np.sum(A4 ** 2, axis=0)
    sel61 = [j for j in range(len(w4)) if ret4[j] > 0.5]
    C61, E61, _ = chi_block(w4, A4, sel61)
    g61, _, _, _, _ = decompose(C61, E61, opm4)
    t16, t61 = abs(g16["t"]) or 1, abs(g61["t"]) or 1
    L.append(f"\n[N=4 robustness] gap-16 vs retained-{len(sel61)} (coupling/t):")
    for k in ("U", "V", "J"):
        L.append(f"   {k}: 16 {g16[k]/t16:+.2f}   {len(sel61)} {g61[k]/t61:+.2f}   "
                 f"({'agree' if abs(g16[k]/t16 - g61[k]/t61) < 0.15 else 'DIFFER (16 too small)'})")

    # JOINT cross-sector fit: shared physical couplings + per-sector constant gauge
    L.append("\n[joint cross-sector fit] shared couplings across N=3,4,5 + per-sector const gauge")
    cols, target = [], []
    for N in (3, 4, 5):
        C, Em, opm = blocks[N]["C"], blocks[N]["Em"], blocks[N]["opmats"]
        target.append(np.diag(Em).ravel())
    target = np.concatenate(target)
    # shared physical columns
    shared = {}
    for a in PHYS:
        shared[a] = np.concatenate([(blocks[N]["C"].T @ blocks[N]["opmats"][a] @ blocks[N]["C"]).ravel()
                                    for N in (3, 4, 5)])
    Msh = np.column_stack([shared[a] for a in PHYS])
    # per-sector constant gauge columns
    sizes = {N: blocks[N]["C"].shape[1] ** 2 for N in (3, 4, 5)}
    gauge_cols = []
    offset = 0
    order = (3, 4, 5)
    total = sum(sizes[N] for N in order)
    for N in order:
        c = np.zeros(total)
        I = np.eye(blocks[N]["C"].shape[1]).ravel()
        c[offset:offset + sizes[N]] = I
        gauge_cols.append(c)
        offset += sizes[N]
    Mjoint = np.column_stack([Msh] + gauge_cols)
    gj, *_ = np.linalg.lstsq(Mjoint, target, rcond=None)
    rj = float(np.linalg.norm(Mjoint @ gj - target) / np.linalg.norm(target))
    tref_j = abs(gj[PHYS.index("t")]) or 1.0
    L.append(f"   joint R2 = {rj*100:.2f}%  "
             f"({'one shared extended-Hubbard model fits all sectors -> filling-INDEPENDENT' if rj < 0.07 else 'shared model fails -> filling-dependence is real'})")
    L.append("   shared couplings /t: " + "  ".join(f"{a}={gj[i]/tref_j:+.2f}" for i, a in enumerate(PHYS)))

    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
