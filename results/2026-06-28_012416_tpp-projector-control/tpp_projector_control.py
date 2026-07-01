#!/usr/bin/env python3
"""Projector control: is the t_pp=0.65 '2-body survives' a matched-stringency result or survivorship?

At t_pp=0.65 with the FIXED (t_pp=0) ZR projector, the retained manifold shrank 61->25 and the
2-body reach-fraction rose ~9%->30% (min-eig fell to 0.505) -- so R2(<=2)=0 is on an easier target.
This rebuilds the ZR orbital CONSISTENTLY with t_pp (O-O hopping inside each local Cu+4O block) and
asks: does the manifold come back toward 61/32 and reach toward ~9% with R2(<=2) still ~0?
  yes -> matched-stringency survival (paper-worthy);  no -> the null was survivorship (bounded).
"""
import sys, itertools
from math import comb
import numpy as np
from scipy.sparse.linalg import eigsh
sys.path.insert(0, "src")
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift, cu_o_map
from cuo_downfold.phase2_decompose import chi_block, decompose, op4, OPS
from cuo_downfold.phase2_complete_basis import kbody_ops, cumulative_R2
from cuo_downfold.models import clusters

def zr_consistent(params):
    """ZR orbital with O-O hopping inside the local Cu+4O block (t_pp-consistent projector)."""
    m = cu_o_map(); tpp = params.get("t_pp", 0.0)
    oo = [(1, 3), (1, 4), (2, 3), (2, 4)]   # local x-O {1,2} to y-O {3,4}, NN (dist^2=2), uniform sign
    cols = []
    for c in range(4):
        os = m[c]; h = np.zeros((5, 5)); h[0, 0] = params["eps_d"]
        for k, (o, s) in enumerate(os, 1):
            h[k, k] = params["Delta"]; h[0, k] = h[k, 0] = s * params["t_pd"]
        for a, b in oo:
            h[a, b] = h[b, a] = tpp
        w, v = np.linalg.eigh(h); g = v[:, 0]
        if g[0] < 0: g = -g
        vec = np.zeros(16); vec[c] = g[0]
        for k, (o, s) in enumerate(os, 1): vec[o] = g[k]
        cols.append(vec)
    C = np.column_stack(cols); ev, U = np.linalg.eigh(C.T @ C)
    return C @ (U @ np.diag(1.0 / np.sqrt(ev)) @ U.T), float(ev.min())

def eig_block(N):
    Mdim = comb(8, N)
    Hm, basis = clusters.build_cu4o12(N, HS)
    w, v = eigsh(Hm, k=Mdim, which="SA", maxiter=80000, tol=1e-9, ncv=min(2 * Mdim + 10, Hm.shape[0] - 1))
    o = np.argsort(w); w, v = w[o], v[:, o]
    occ = np.array([[mo for mo in range(32) if (s >> mo) & 1] for s in basis])
    return w, v, occ

def projA(N, v, occ, Wspin):
    Mdim = comb(8, N); WO = Wspin[occ]
    active = list(itertools.combinations(range(8), N))
    D = np.empty((occ.shape[0], Mdim))
    for i, acc in enumerate(active):
        D[:, i] = np.linalg.det(WO[:, :, list(acc)])
    return D.T @ v

opmats = {N: {k: op4(N, k) for k in OPS} for N in (4, 5)}
ops12 = {N: (kbody_ops(N, 1), kbody_ops(N, 2)) for N in (4, 5)}
L = []
def P(s): L.append(s); print(s, flush=True)

P("PROJECTOR CONTROL: t_pp=0.65 with FIXED vs CONSISTENT ZR projector (matched-stringency test)")
P("=" * 96)
P(f"{'config':36s} {'N':>2} {'manifold':>8} {'min-eig':>8} {'reach%':>7} {'R2(<=2)':>8} {'named-R2':>9}")
P("-" * 96)

def run(tag, N, w, v, occ, Wspin):
    A = projA(N, v, occ, Wspin)
    ret = (A ** 2).sum(0)
    sel = [j for j in range(len(w)) if ret[j] > 0.5]
    C, Em, meig = chi_block(w, A, sel)
    g, r2named, _, _, _ = decompose(C, Em, opmats[N])
    ops1, ops2 = ops12[N]
    cb = cumulative_R2(C, Em, [("1", ops1), ("2", ops2)])
    _, _, rk2, full2, r2_2, _ = cb[-1]
    reach = 100.0 * rk2 / full2
    P(f"{tag:36s} {N:>2} {len(sel):>8} {meig:>8.3f} {reach:>6.1f}% {r2_2*100:>7.2f}% {r2named*100:>8.2f}%")

# anchor: t_pp=0 (fixed == consistent, no O-O)
HS["t_pp"] = 0.0
Wfix0, _ = zr_wannier(HS); Wfix0 = spin_lift(Wfix0)
for N in (4, 5):
    w, v, occ = eig_block(N)
    run("A) t_pp=0  (paper anchor)", N, w, v, occ, Wfix0)
# t_pp=0.65: fixed projector vs consistent projector (same eigenstates)
HS["t_pp"] = 0.65
Wfix, _ = zr_wannier(HS); Wfix = spin_lift(Wfix)             # ignores t_pp -> fixed
Wcon, smin = zr_consistent(HS); Wcon = spin_lift(Wcon)       # O-O in local block -> consistent
P(f"   (consistent-projector Lowdin min-eig = {smin:.3f})")
for N in (4, 5):
    w, v, occ = eig_block(N)
    run("B) t_pp=0.65 FIXED projector", N, w, v, occ, Wfix)
    run("C) t_pp=0.65 CONSISTENT projector", N, w, v, occ, Wcon)

P("-" * 96)
P("Diagnostic: does C) pull manifold back toward 61/32 and reach toward ~9% with R2(<=2) still ~0?")
P("  yes -> matched-stringency survival (robust);  manifold small / R2(<=2) up -> survivorship (bounded).")
open("results/2026-06-28_012416_tpp-projector-control/results.txt", "w").write("\n".join(L))
