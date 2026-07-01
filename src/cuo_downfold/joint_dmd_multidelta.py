#!/usr/bin/env python3
"""Step 3: multi-Delta held-out test. Fit g(Delta) INDEPENDENTLY at Delta={3.0,3.6,4.2} (full
normalized observable set: spectrum + rho2 + charge trans + pair trans, both sectors, bounded), hold
out Delta=3.9, interpolate the training couplings to 3.9 and predict its observables.

Outcome 1 (smooth g(Delta), good held-out): drift was under-identification; a transferable model exists.
Outcome 2 (blocks demand different g / bad held-out): static extended-Hubbard is target-dependent.
Run: PYTHONPATH=src python <this file>
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import least_squares

from cuo_downfold.models.clusters import build_cu4o12, make_basis
from cuo_downfold.phase2_decompose import op4, PHYS, NN
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift

SECTORS = [(4, 2, 2), (5, 3, 2)]
DTRAIN, DTEST = [3.0, 3.6, 4.2], 3.9
KLOW, K2, NSTART = 6, 4, 16
DEGTOL = 1e-6
WATCH = ["U", "t", "V", "Vp", "X", "P", "Pp"]
lb = np.array([0.0] + [-3.0] * 11); ub = np.array([15.0] + [3.0] * 11)
center = np.array([5.5, 0.30, 0.30, -0.6, -0.9, 0.0, 0.0, 0.0, -2.0, 3.0, -0.1, 0.0])
pert = np.array([1.5, 0.20, 0.20, 0.5, 0.5, 0.3, 0.3, 0.25, 0.8, 0.8, 0.2, 0.2])


def popcount64(x):
    x = x.astype(np.uint64)
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


def ann_mat(p, bf, idx):
    bf = np.asarray(bf, dtype=np.uint64)
    cols = np.where(((bf >> np.uint64(p)) & np.uint64(1)) == 1)[0]; src = bf[cols]
    sign = 1 - 2 * (popcount64(src & np.uint64((1 << p) - 1)) & np.uint64(1)).astype(np.int64)
    rows = np.fromiter((idx[int(t)] for t in (src & ~np.uint64(1 << p))), dtype=np.int64, count=len(src))
    return sp.csr_matrix((sign, (rows, cols)), shape=(len(idx), len(bf)))


def tbg(psi, a1, a2, w=None):
    if w is None:
        n = len(a1); p1 = [a1[a] @ psi for a in range(n)]; xis = [a2[b] @ p1[a] for a in range(n) for b in range(n)]
    else:
        nm, ne = w.shape; c1 = [a1[m] @ psi for m in range(nm)]
        p1 = [sum(w[m, a] * c1[m] for m in range(nm)) for a in range(ne)]; xis = []
        for a in range(ne):
            c2 = [a2[m] @ p1[a] for m in range(nm)]; xis += [sum(w[m, b] * c2[m] for m in range(nm)) for b in range(ne)]
    Xi = np.column_stack([np.asarray(x).ravel() for x in xis]); return Xi.T @ Xi


def sz_idx(basis, nup, ndn, nm):
    even = 0
    for o in range(nm // 2):
        even |= (1 << (2 * o))
    return np.array([k for k, s in enumerate(basis)
                     if bin(s & even).count("1") == nup and bin(s).count("1") - bin(s & even).count("1") == ndn], dtype=int)


def deg(w, V):
    return [V[:, j] for j in range(len(w)) if abs(w[j] - w[0]) <= DEGTOL * max(1.0, abs(w[0]))]


def shp(x):
    return x / np.trace(x)


def ctrans(Vlow, a1, w):
    nmode = len(a1); CmV = [a1[m] @ Vlow for m in range(nmode)]; A = {}
    for ww in range(4):
        for s in range(2):
            A[(ww, s)] = CmV[2 * ww + s] if w is None else sum(w[m, 2 * ww + s] * CmV[m] for m in range(nmode))
    dens = [np.sort(np.linalg.eigvalsh(sum(A[(ww, s)].T @ A[(ww, s)] for s in range(2)))) for ww in range(4)]
    hop = []
    for (i, j) in NN:
        H = sum(A[(i, s)].T @ A[(j, s)] for s in range(2)); hop.append(np.sort(np.linalg.eigvalsh(H + H.T)))
    return np.concatenate(dens + hop)


def ptrans(VN, VN2, a1, a2, w):
    out = []
    for ww in range(4):
        up, dn = 2 * ww, 2 * ww + 1
        if w is None:
            d2 = a2[up] @ (a1[dn] @ VN)
        else:
            nm = w.shape[0]; d1 = sum(w[m, dn] * (a1[m] @ VN) for m in range(nm)); d2 = sum(w[m, up] * (a2[m] @ d1) for m in range(nm))
        out.append(np.sort(np.linalg.svd(VN2.T @ d2, compute_uv=False)))
    return np.concatenate(out)


# ---- Delta-independent machinery -----------------------------------------------------
W, _ = zr_wannier(HS); Wspin = spin_lift(W)
SEC = {}
for (Nn, nu, nd) in SECTORS:
    b, i0 = make_basis(32, Nn); ba, ia = make_basis(32, Nn - 1); bb, ib = make_basis(32, Nn - 2)
    b8, i8 = make_basis(8, Nn); b8a, i8a = make_basis(8, Nn - 1); b8b, i8b = make_basis(8, Nn - 2)
    SEC[Nn] = dict(b=b, bb=bb, szf=sz_idx(b, nu, nd, 32), szf2=sz_idx(bb, nu - 1, nd - 1, 32),
                   Cf1=[ann_mat(m, b, ia) for m in range(32)], Cf2=[ann_mat(m, ba, ib) for m in range(32)],
                   nb8=len(b8), s8=sz_idx(b8, nu, nd, 8), nb8b=len(b8b), s8b=sz_idx(b8b, nu - 1, nd - 1, 8),
                   op8=[op4(Nn, k)[np.ix_(sz_idx(b8, nu, nd, 8), sz_idx(b8, nu, nd, 8))] for k in PHYS],
                   op8b=[op4(Nn - 2, k)[np.ix_(sz_idx(b8b, nu - 1, nd - 1, 8), sz_idx(b8b, nu - 1, nd - 1, 8))] for k in PHYS],
                   Ce1=[ann_mat(a, b8, i8a) for a in range(8)], Ce2=[ann_mat(a, b8a, i8b) for a in range(8)])


def target_at(Delta):
    params = {**HS, "Delta": Delta}; tg = {}
    for Nn, nu, nd in SECTORS:
        S = SEC[Nn]
        w, Vs = eigsh(build_cu4o12(Nn, params)[0][np.ix_(S["szf"], S["szf"])], k=KLOW + 2, which="SA", maxiter=80000, tol=1e-11, ncv=40)
        o = np.argsort(w); w, Vs = w[o], Vs[:, o]
        Vlow = np.zeros((len(S["b"]), KLOW)); Vlow[S["szf"], :] = Vs[:, :KLOW]
        mem = [Vlow[:, j] for j in range(len(deg(w, Vs)))]
        w2, Vs2 = eigsh(build_cu4o12(Nn - 2, params)[0][np.ix_(S["szf2"], S["szf2"])], k=K2 + 2, which="SA", maxiter=80000, tol=1e-11, ncv=30)
        VN2 = np.zeros((len(S["bb"]), K2)); VN2[S["szf2"], :] = Vs2[:, np.argsort(w2)][:, :K2]
        E = w[:KLOW]; G = shp(np.mean([tbg(m, S["Cf1"], S["Cf2"], Wspin) for m in mem], axis=0))
        Tc = ctrans(Vlow, S["Cf1"], Wspin); Tp = ptrans(Vlow, VN2, S["Cf1"], S["Cf2"], Wspin)
        tg[Nn] = dict(E=E, G=G, Tc=Tc, Tp=Tp, nE=np.linalg.norm(E - E.mean()) or 1,
                      nG=np.linalg.norm(G) or 1, nTc=np.linalg.norm(Tc) or 1, nTp=np.linalg.norm(Tp) or 1)
    return tg


def model_obs(g, Nn):
    m = SEC[Nn]
    e, vv = np.linalg.eigh(sum(g[k] * m["op8"][k] for k in range(12)))
    VN = np.zeros((m["nb8"], KLOW)); VN[m["s8"], :] = vv[:, :KLOW]
    e2, vv2 = np.linalg.eigh(sum(g[k] * m["op8b"][k] for k in range(12)))
    VN2 = np.zeros((m["nb8b"], K2)); VN2[m["s8b"], :] = vv2[:, :K2]
    gs = [VN[:, j] for j in range(len([1 for jj in range(len(e)) if abs(e[jj] - e[0]) <= DEGTOL * max(1.0, abs(e[0]))]))]
    G = shp(np.mean([tbg(x, m["Ce1"], m["Ce2"]) for x in gs], axis=0))
    return e[:KLOW], G, ctrans(VN, m["Ce1"], None), ptrans(VN, VN2, m["Ce1"], m["Ce2"], None)


def resid(g, tg):
    r = []
    for Nn, _, _ in SECTORS:
        Em, Gm, Tcm, Tpm = model_obs(g, Nn); t = tg[Nn]
        r += list(((Em - Em.mean()) - (t["E"] - t["E"].mean())) / t["nE"])
        r += list((Gm - t["G"]).ravel() / t["nG"]); r += list((Tcm - t["Tc"]) / t["nTc"]); r += list((Tpm - t["Tp"]) / t["nTp"])
    return np.array(r)


def fit(tg):
    best = (np.inf, None)
    for seed in range(NSTART):
        rng = np.random.default_rng(9000 + seed)
        r = least_squares(lambda g: resid(g, tg), np.clip(center + rng.standard_normal(12) * pert, lb, ub),
                          method="trf", bounds=(lb, ub), max_nfev=5000)
        c = float(np.linalg.norm(resid(r.x, tg)))
        if c < best[0]:
            best = (c, r.x)
    return best


print("MULTI-DELTA held-out test: train Delta=", DTRAIN, " hold out Delta=", DTEST)
gtr = {}
for D in DTRAIN:
    c, g = fit(target_at(D)); gtr[D] = g
    print(f"  fit Delta={D}: resid={c:.4f}  " + "  ".join(f"{n}={g[PHYS.index(n)]:+.2f}" for n in WATCH))

print("\ncoupling vs Delta (is g_k(Delta) smooth?):")
for n in WATCH:
    k = PHYS.index(n); vals = [gtr[D][k] for D in DTRAIN]
    print(f"    {n:>4}: " + "  ".join(f"{D}:{v:+.2f}" for D, v in zip(DTRAIN, vals)))

# quadratic interpolation of each coupling to DTEST, then predict held-out
g_interp = np.array([np.polyval(np.polyfit(DTRAIN, [gtr[D][k] for D in DTRAIN], 2), DTEST) for k in range(12)])
g_interp = np.clip(g_interp, lb, ub)
tg_test = target_at(DTEST)
c_interp = float(np.linalg.norm(resid(g_interp, tg_test)))
c_refit, g_refit = fit(tg_test)
print(f"\nHELD-OUT Delta={DTEST}:")
print(f"    interpolated-g prediction residual = {c_interp:.4f}")
print(f"    best refit-at-heldout residual      = {c_refit:.4f}   (floor; model's best possible)")
print(f"    ratio interp/refit = {c_interp / c_refit:.2f}   ({'GOOD transfer (<~1.5)' if c_interp < 1.5 * c_refit else 'POOR transfer -> target-dependent'})")
print("    X across sweep: " + "  ".join(f"{D}:{gtr[D][PHYS.index('X')]:+.2f}" for D in DTRAIN) + f"  interp {DTEST}:{g_interp[PHYS.index('X')]:+.2f}  refit:{g_refit[PHYS.index('X')]:+.2f}")
