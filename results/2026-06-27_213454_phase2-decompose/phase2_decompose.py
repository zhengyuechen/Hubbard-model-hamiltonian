#!/usr/bin/env python3
"""Phase 2 — operator decomposition on the well-conditioned sub-manifold (the hunt's verdict).

Per pre-reg v4: match the retained low-energy block up to the CT boundary (retention>0.5: ~60 at
N=4, 32 at N=5), build the canonical H_eff on it, decompose in the V_known dictionary on the 4-site
one-band, and report (a) couplings per sector N=3,4,5 (the filling-dependence / configuration-adaptive
test), (b) the residual R2 outside V_known (a non-negligible R2 = candidate-novel signal), (c) the
16-vs-60 robustness cross-check at N=4, (d) gate-2(a) identifiability (rank of the design on the
sub-manifold). Null is weakened: it bounds only operators this sub-manifold can determine.

Run: PYTHONPATH=src python -m cuo_downfold.phase2_decompose
"""

import itertools
from math import comb

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters
from cuo_downfold.models.clusters import make_basis, apply_cdag_c, _create, _annihilate
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift

NN = [(0, 1), (0, 2), (1, 3), (2, 3)]      # square edges
DIAG = [(0, 3), (1, 2)]                      # diagonals
OPS = ["const", "eps", "U", "t", "tp", "V", "Vp", "J", "Jp", "X", "P"]


def _apply_ops(state, ops):
    s, sg = state, 1
    for typ, p in reversed(ops):
        s2, g = (_annihilate(s, p) if typ == "ann" else _create(s, p))
        if s2 is None:
            return None, 0
        s, sg = s2, sg * g
    return s, sg


def op4(N, kind):
    """4-site one-band operator matrix in the N-hole determinant basis (site i -> modes 2i,2i+1)."""
    basis, index = make_basis(8, N)
    d = len(basis)
    M = np.zeros((d, d))

    def nocc(s, i):
        return ((s >> (2 * i)) & 1) + ((s >> (2 * i + 1)) & 1)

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
                    p, q = 2 * i + spin, 2 * j + spin
                    for a, b in ((p, q), (q, p)):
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
            for i, j in NN:
                for spin in (0, 1):
                    fac = ((s >> (2 * i + (1 - spin))) & 1) + ((s >> (2 * j + (1 - spin))) & 1)
                    if fac:
                        p, q = 2 * i + spin, 2 * j + spin
                        for a, b in ((p, q), (q, p)):
                            ns, sg = apply_cdag_c(s, a, b)
                            if ns is not None and ns in index:
                                M[index[ns], col] += fac * sg
        elif kind == "P":
            for i, j in NN:
                for ops in ([("cre", 2 * i), ("cre", 2 * i + 1), ("ann", 2 * j + 1), ("ann", 2 * j)],
                            [("cre", 2 * j), ("cre", 2 * j + 1), ("ann", 2 * i + 1), ("ann", 2 * i)]):
                    ns, sg = _apply_ops(s, ops)
                    if ns is not None and ns in index:
                        M[index[ns], col] += sg
    return 0.5 * (M + M.T)


def project(N, Wspin):
    """Lowest C(8,N) exact states of Cu4O12, their energies, and projection A (active-det x states)."""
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
    return w, D.T @ v          # (Mdim_states,), (active x states)


def decompose(w, A, sel, opmats):
    """Canonical H_eff on the selected matched states -> couplings, R2 residual, identifiable rank."""
    Am = A[:, sel]
    Em = w[sel]
    Msub = Am.T @ Am
    ev, U = np.linalg.eigh(Msub)
    C = Am @ (U @ np.diag(1.0 / np.sqrt(np.clip(ev, 1e-12, None))) @ U.T)   # active x k, orthonormal
    target = np.diag(Em)                                                     # H_eff in chi basis
    cols = [(C.T @ O @ C).ravel() for O in opmats]
    Mmat = np.column_stack(cols)
    g, *_ = np.linalg.lstsq(Mmat, target.ravel(), rcond=None)
    resid = float(np.linalg.norm(Mmat @ g - target.ravel()) / np.linalg.norm(target.ravel()))
    rank = int(np.linalg.matrix_rank(Mmat, tol=1e-9))
    return dict(zip(OPS, g)), resid, rank, float(ev.min())


def main():
    """Run the sub-manifold decomposition per sector with the cross-checks; print the verdict."""
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    L = []
    L.append("PHASE 2 — operator decomposition on the retained sub-manifold (Cu4O12 @ HS)")
    L.append("=" * 78)
    counted = ["U", "t", "tp", "V", "Vp", "J", "Jp", "X", "P"]
    per_sector = {}
    for N in (3, 4, 5):
        opmats = {k: op4(N, k) for k in OPS}
        w, A = project(N, Wspin)
        ret = np.sum(A ** 2, axis=0)
        sel = [j for j in range(len(w)) if ret[j] > 0.5]
        g, r2, rank, meig = decompose(w, A, sel, [opmats[k] for k in OPS])
        per_sector[N] = g
        tref = abs(g["t"]) if abs(g["t"]) > 1e-9 else 1.0
        L.append(f"\nN={N}: matched {len(sel)}/{comb(8,N)} states (retention>0.5), min-eig(M_sub)={meig:.3f}, "
                 f"identifiable rank {rank}/{len(OPS)}")
        L.append(f"   R2 (weight outside V_known) = {r2*100:.2f}%  "
                 f"({'-> extended-Hubbard spans it (NULL-leaning)' if r2 < 0.05 else '-> NON-NEGLIGIBLE: candidate novel weight'})")
        L.append("   couplings /t : " + "  ".join(f"{k}={g[k]/tref:+.2f}" for k in counted))

    # N=4 robustness: gap-16 vs retained-60
    opmats4 = {k: op4(4, k) for k in OPS}
    w4, A4 = project(4, Wspin)
    g16, r16, rk16, _ = decompose(w4, A4, list(range(16)), [opmats4[k] for k in OPS])
    ret4 = np.sum(A4 ** 2, axis=0)
    sel60 = [j for j in range(len(w4)) if ret4[j] > 0.5]
    g60, _, _, _ = decompose(w4, A4, sel60, [opmats4[k] for k in OPS])
    L.append("\n[N=4 robustness] gap-16 vs retained-%d, big couplings /t:" % len(sel60))
    t16, t60 = abs(g16["t"]) or 1, abs(g60["t"]) or 1
    for k in ("U", "V", "J"):
        L.append(f"   {k}: 16-block {g16[k]/t16:+.2f}   {len(sel60)}-block {g60[k]/t60:+.2f}   "
                 f"({'agree' if abs(g16[k]/t16 - g60[k]/t60) < 0.15 else 'DIFFER'})")

    # filling-dependence (the configuration-adaptive test)
    L.append("\n[filling-dependence] coupling /t across sectors (robust difference = configuration-adaptive signal):")
    tN = {N: (abs(per_sector[N]["t"]) or 1) for N in (3, 4, 5)}
    for k in ("U", "V", "J", "X"):
        vals = {N: per_sector[N][k] / tN[N] for N in (3, 4, 5)}
        spread = max(vals.values()) - min(vals.values())
        L.append(f"   {k}/t: N3={vals[3]:+.2f} N4={vals[4]:+.2f} N5={vals[5]:+.2f}  "
                 f"spread={spread:.2f}  {'<- FILLING-DEPENDENT' if spread > 0.3 else ''}")

    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
