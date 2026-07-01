#!/usr/bin/env python3
"""Direction 1 — characterize the one-band-DARK states the conditioning gate found.

The conditioning gate (Phase 2) identified low-energy Cu4O12 states with ~zero one-band weight:
the charge-transfer states the one-band / t-J framework structurally deletes. Here we invert the
gate: split the low-energy manifold into one-band-RETAINED (proj > 0.5) vs DARK (proj < 0.1), and
compare their d-wave pairing, charge, and spin correlations (and oxygen character), per doping.

Breakthrough test: if the dark states carry pairing or charge-order correlations the retained
states do not, the one-band model is deleting real low-energy physics — and we can say which states
and what correlations. (Honest null: no difference => the dark states are not special for SC.)

Run: PYTHONPATH=src python -m cuo_downfold.dark_states
"""

import itertools
from math import comb

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift

CU = [0, 1, 2, 3]                              # Cu d spatial orbitals
NN = [(0, 1), (0, 2), (1, 3), (2, 3)]          # NN Cu-Cu bonds (square edges)
DWAVE = {(0, 1): +1, (2, 3): +1, (0, 2): -1, (1, 3): -1}   # x-bonds +, y-bonds -


def _popcount64(x):
    x = x.astype(np.uint64)
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0f0f0f0f0f0f0f0f)
    return ((x * np.uint64(0x0101010101010101)) >> np.uint64(56)).astype(np.int64)


def _expval(psi, basis, sorted_b, order, oplist):
    """<psi| (string of fermion ops) |psi>, vectorized over the basis. oplist rightmost acts first."""
    cur = basis.astype(np.int64).copy()
    sign = np.ones(len(cur))
    valid = np.ones(len(cur), bool)
    for typ, p in reversed(oplist):
        bit = ((cur >> p) & 1).astype(bool)
        valid &= (bit if typ == "ann" else ~bit)
        below = cur & ((np.int64(1) << np.int64(p)) - 1)
        par = (_popcount64(below) & 1).astype(bool)
        sign = np.where(par, -sign, sign)
        cur = (cur & ~(np.int64(1) << np.int64(p))) if typ == "ann" else (cur | (np.int64(1) << np.int64(p)))
    pos = np.clip(np.searchsorted(sorted_b, cur), 0, len(sorted_b) - 1)
    m = valid & (sorted_b[pos] == cur)
    oi = order[pos]
    return float(np.sum(sign[m] * psi[m] * psi[oi[m]]))


def retentions(builder, N, Wspin, k):
    """Lowest k exact states; energies, eigenvectors, and per-state one-band retained weight."""
    H, basis = builder(N)
    ncv = min(2 * k + 10, H.shape[0] - 1)
    w, v = eigsh(H, k=k, which="SA", maxiter=80000, tol=1e-9, ncv=ncv)
    o = np.argsort(w)
    w, v = w[o], v[:, o]
    occ = np.array([[m for m in range(32) if (s >> m) & 1] for s in basis])
    WO = Wspin[occ]
    active = list(itertools.combinations(range(8), N))
    D = np.empty((len(basis), len(active)))
    for i, acc in enumerate(active):
        D[:, i] = np.linalg.det(WO[:, :, list(acc)])
    A = D.T @ v
    ret = np.sum(A ** 2, axis=0)
    return w, v, np.asarray(basis), ret


def observables(psi, basis, sorted_b, order):
    """Oxygen fraction, NN-Cu spin/charge correlations, and d-wave pair correlation of one state."""
    p2 = psi ** 2
    ntot = sum((p2 * ((basis >> m) & 1)).sum() for m in range(32))

    def nd(i):  # Cu-d hole number on site i (both spins), per basis state (vector)
        return ((basis >> (2 * i)) & 1) + ((basis >> (2 * i + 1)) & 1)

    o_frac = sum((p2 * ((basis >> m) & 1)).sum() for m in range(8, 32)) / ntot

    # charge correlation: connected NN-Cu density-density
    chg = 0.0
    nbar = {i: (p2 * nd(i)).sum() for i in CU}
    for i, j in NN:
        chg += (p2 * nd(i) * nd(j)).sum() - nbar[i] * nbar[j]
    chg /= len(NN)

    # spin correlation: <Sz Sz> + 1/2(<S+S-> + <S-S+>) on NN Cu
    spin = 0.0
    for i, j in NN:
        szi = 0.5 * (((basis >> (2 * i)) & 1) - ((basis >> (2 * i + 1)) & 1))
        szj = 0.5 * (((basis >> (2 * j)) & 1) - ((basis >> (2 * j + 1)) & 1))
        spin += (p2 * szi * szj).sum()
        for (a, b) in (((2 * i, 2 * i + 1), (2 * j + 1, 2 * j)), ((2 * i + 1, 2 * i), (2 * j, 2 * j + 1))):
            spin += 0.5 * _expval(psi, basis, sorted_b, order,
                                  [("cre", a[0]), ("ann", a[1]), ("cre", b[0]), ("ann", b[1])])
    spin /= len(NN)

    # pair correlations, split into diagonal (pair DENSITY) and off-diagonal (pair COHERENCE),
    # the latter resolved into d-wave (signed) and s-wave (unsigned) channels.
    bonds = list(DWAVE.keys())
    pair_diag = pair_offd_d = pair_offd_s = 0.0
    for (i, j) in bonds:
        gb = DWAVE[(i, j)]
        for (k, l) in bonds:
            gc = DWAVE[(k, l)]
            vbb = 0.0
            for sa, (ca, cb) in ((+1, (2 * i, 2 * j + 1)), (-1, (2 * i + 1, 2 * j))):
                for sd, (al, ak) in ((+1, (2 * l + 1, 2 * k)), (-1, (2 * l, 2 * k + 1))):
                    vbb += sa * sd * _expval(psi, basis, sorted_b, order,
                                             [("cre", ca), ("cre", cb), ("ann", al), ("ann", ak)])
            if (i, j) == (k, l):
                pair_diag += vbb
            else:
                pair_offd_d += gb * gc * vbb
                pair_offd_s += vbb
    return dict(o_frac=o_frac, charge=chg, spin=spin,
                pair_diag=pair_diag, pair_d=pair_offd_d, pair_s=pair_offd_s)


def main():
    """Compare one-band-dark vs retained low-energy states of Cu4O12 (parent + doped)."""
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    builder = lambda N: clusters.build_cu4o12(N, HS)
    L = []
    L.append("DIRECTION 1 — one-band-dark vs retained states of Cu4O12 (HS)")
    L.append("=" * 74)
    for N, label in ((4, "parent"), (5, "doped")):
        k = comb(8, N)
        w, v, basis, ret = retentions(builder, N, Wspin, k)
        order = np.argsort(basis)
        sorted_b = basis[order]
        groups = {"retained (proj>0.5)": [j for j in range(k) if ret[j] > 0.5],
                  "dark (proj<0.1)": [j for j in range(k) if ret[j] < 0.1]}
        L.append(f"\nN={N} ({label}): {len(groups['retained (proj>0.5)'])} retained, "
                 f"{len(groups['dark (proj<0.1)'])} dark, of {k} low-energy states")
        for gname, idx in groups.items():
            if not idx:
                L.append(f"   {gname}: (none)")
                continue
            obs = [observables(v[:, j], basis, sorted_b, order) for j in idx]
            mean = {key: np.mean([o[key] for o in obs])
                    for key in ("o_frac", "charge", "spin", "pair_diag", "pair_d", "pair_s")}
            erng = (w[idx[0]] - w[0], w[idx[-1]] - w[0])
            L.append(f"   {gname:22s}: E-E0=[{erng[0]:.2f},{erng[1]:.2f}]  O-frac={mean['o_frac']:.2f}  "
                     f"spin={mean['spin']:+.3f}")
            L.append(f"   {'':22s}  pair: diag(density)={mean['pair_diag']:+.3f}  "
                     f"offdiag d-wave={mean['pair_d']:+.3f}  offdiag s-wave={mean['pair_s']:+.3f}")
    L.append("\nReading: the breakthrough signal is the OFF-DIAGONAL d-wave coherence (pair_d), not")
    L.append("the diagonal density. Real only if dark's pair_d exceeds retained's AND the d-wave")
    L.append("channel dominates s-wave. If the excess is only diagonal, it is trivial hole-count.")
    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
