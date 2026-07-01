#!/usr/bin/env python3
"""Step 1 completion: add PAIR transitions + BLOCK NORMALIZATION to the joint N=4+N=5 DMD fit, then
run an X profile-likelihood / bounds-sensitivity test.

Observable blocks (each divided by its target norm so none dominates the Jacobian):
  E   : low spectrum (mean-subtracted, absolute scale -> fixes |g|)
  G   : GS two-body rho2 (shape)
  Tc  : charge/hopping transitions (eigenvalues of P_K n_w P_K and P_K h_ij P_K)
  Tp  : PAIR transitions -- singular values of <Psi^{N-2}_m | a_{w up} a_{w dn} | Psi^N_n> (P-sensitive)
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
KLOW, K2 = 8, 6
DEGTOL = 1e-6
IT, IX, IP, IPP = PHYS.index("t"), PHYS.index("X"), PHYS.index("P"), PHYS.index("Pp")
WATCH = ["U", "t", "V", "Vp", "X", "P", "Pp"]


def popcount64(x):
    x = x.astype(np.uint64)
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


def ann_mat(p, bf, index_to):
    bf = np.asarray(bf, dtype=np.uint64)
    cols = np.where(((bf >> np.uint64(p)) & np.uint64(1)) == 1)[0]
    src = bf[cols]
    sign = 1 - 2 * (popcount64(src & np.uint64((1 << p) - 1)) & np.uint64(1)).astype(np.int64)
    rows = np.fromiter((index_to[int(t)] for t in (src & ~np.uint64(1 << p))), dtype=np.int64, count=len(src))
    return sp.csr_matrix((sign, (rows, cols)), shape=(len(index_to), len(bf)))


def two_body_gram(psi, a1, a2, w=None):
    if w is None:
        n = len(a1); p1 = [a1[a] @ psi for a in range(n)]
        xis = [a2[b] @ p1[a] for a in range(n) for b in range(n)]
    else:
        nm, ne = w.shape; c1 = [a1[m] @ psi for m in range(nm)]
        p1 = [sum(w[m, a] * c1[m] for m in range(nm)) for a in range(ne)]
        xis = []
        for a in range(ne):
            c2 = [a2[m] @ p1[a] for m in range(nm)]
            xis += [sum(w[m, b] * c2[m] for m in range(nm)) for b in range(ne)]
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


def charge_trans(Vlow, a1, w):
    nmode = len(a1); CmV = [a1[m] @ Vlow for m in range(nmode)]
    A = {}
    for ww in range(4):
        for s in range(2):
            A[(ww, s)] = CmV[2 * ww + s] if w is None else sum(w[m, 2 * ww + s] * CmV[m] for m in range(nmode))
    dens = [np.sort(np.linalg.eigvalsh(sum(A[(ww, s)].T @ A[(ww, s)] for s in range(2)))) for ww in range(4)]
    hop = []
    for (i, j) in NN:
        H = sum(A[(i, s)].T @ A[(j, s)] for s in range(2)); hop.append(np.sort(np.linalg.eigvalsh(H + H.T)))
    return np.concatenate(dens + hop)


def pair_trans(VN, VN2, a1, a2, w):
    """Singular values of <Psi^{N-2}_m | a_{w,up} a_{w,dn} | Psi^N_n> for the 4 on-site pairs."""
    out = []
    for ww in range(4):
        up, dn = 2 * ww, 2 * ww + 1
        if w is None:
            d2 = a2[up] @ (a1[dn] @ VN)
        else:
            nm = w.shape[0]
            d1 = sum(w[m, dn] * (a1[m] @ VN) for m in range(nm))
            d2 = sum(w[m, up] * (a2[m] @ d1) for m in range(nm))
        M = VN2.T @ d2                                       # (K2 x KLOW)
        out.append(np.sort(np.linalg.svd(M, compute_uv=False)))
    return np.concatenate(out)


# ---- targets + machinery -------------------------------------------------------------
W, _ = zr_wannier(HS); Wspin = spin_lift(W)
target, mach = {}, {}
print("JOINT DMD + charge + PAIR transitions, block-normalized (Cu4O12, HS)")
for (Nn, nu, nd) in SECTORS:
    b, i0 = make_basis(32, Nn); ba, ia = make_basis(32, Nn - 1); bb, ib = make_basis(32, Nn - 2)
    Hf, _ = build_cu4o12(Nn, HS); szf = sz_idx(b, nu, nd, 32)
    w, Vs = eigsh(Hf[np.ix_(szf, szf)], k=KLOW + 2, which="SA", maxiter=80000, tol=1e-11, ncv=60)
    o = np.argsort(w); w, Vs = w[o], Vs[:, o]
    Cf1 = [ann_mat(m, b, ia) for m in range(32)]; Cf2 = [ann_mat(m, ba, ib) for m in range(32)]
    Vlow = np.zeros((len(b), KLOW)); Vlow[szf, :] = Vs[:, :KLOW]
    mem = [Vlow[:, j] for j in range(len(deg(w, Vs)))]
    # N-2 low states of the full cluster (same Sz -> remove a singlet pair keeps Sz)
    szf2 = sz_idx(bb, nu - 1, nd - 1, 32)
    HN2, _ = build_cu4o12(Nn - 2, HS)
    w2, Vs2 = eigsh(HN2[np.ix_(szf2, szf2)], k=K2 + 2, which="SA", maxiter=80000, tol=1e-11, ncv=40)
    o2 = np.argsort(w2); VN2 = np.zeros((len(bb), K2)); VN2[szf2, :] = Vs2[:, o2][:, :K2]
    Gt = shp(np.mean([two_body_gram(m, Cf1, Cf2, Wspin) for m in mem], axis=0))
    Tc = charge_trans(Vlow, Cf1, Wspin); Tp = pair_trans(Vlow, VN2, Cf1, Cf2, Wspin)
    E = w[:KLOW].copy()
    target[Nn] = dict(E=E, G=Gt, Tc=Tc, Tp=Tp,
                      nE=np.linalg.norm(E - E.mean()) or 1, nG=np.linalg.norm(Gt) or 1,
                      nTc=np.linalg.norm(Tc) or 1, nTp=np.linalg.norm(Tp) or 1)
    b8, i8 = make_basis(8, Nn); b8a, i8a = make_basis(8, Nn - 1); b8b, i8b = make_basis(8, Nn - 2)
    s8 = sz_idx(b8, nu, nd, 8); s8b = sz_idx(b8b, nu - 1, nd - 1, 8)
    mach[Nn] = dict(nb8=len(b8), s8=s8, nb8b=len(b8b), s8b=s8b,
                    op8=[op4(Nn, k)[np.ix_(s8, s8)] for k in PHYS],
                    op8b=[op4(Nn - 2, k)[np.ix_(s8b, s8b)] for k in PHYS],
                    Ce1=[ann_mat(a, b8, i8a) for a in range(8)], Ce2=[ann_mat(a, b8a, i8b) for a in range(8)])
    print(f"  N={Nn}: GS deg={len(mem)}, blocks E:{KLOW} G:{Gt.size} Tc:{Tc.size} Tp:{Tp.size}")


def model_obs(g, Nn):
    m = mach[Nn]
    HN = sum(g[k] * m["op8"][k] for k in range(len(PHYS))); e, vv = np.linalg.eigh(HN)
    VN = np.zeros((m["nb8"], KLOW)); VN[m["s8"], :] = vv[:, :KLOW]
    HB = sum(g[k] * m["op8b"][k] for k in range(len(PHYS))); e2, vv2 = np.linalg.eigh(HB)
    VN2 = np.zeros((m["nb8b"], K2)); VN2[m["s8b"], :] = vv2[:, :K2]
    gs = [VN[:, j] for j in range(len([1 for jj in range(len(e)) if abs(e[jj] - e[0]) <= DEGTOL * max(1.0, abs(e[0]))]))]
    G = shp(np.mean([two_body_gram(x, m["Ce1"], m["Ce2"]) for x in gs], axis=0))
    return e[:KLOW], G, charge_trans(VN, m["Ce1"], None), pair_trans(VN, VN2, m["Ce1"], m["Ce2"], None)


def resid(g):
    r = []
    for Nn, _, _ in SECTORS:
        Em, Gm, Tcm, Tpm = model_obs(g, Nn); t = target[Nn]
        r += list(((Em - Em.mean()) - (t["E"] - t["E"].mean())) / t["nE"])
        r += list((Gm - t["G"]).ravel() / t["nG"])
        r += list((Tcm - t["Tc"]) / t["nTc"])
        r += list((Tpm - t["Tp"]) / t["nTp"])
    return np.array(r)


lb = np.array([0.0] + [-3.0] * 11); ub = np.array([15.0] + [3.0] * 11)
center = np.array([5.5, 0.30, 0.30, -0.6, -0.9, 0.0, 0.0, 0.0, -2.0, 3.0, -0.1, 0.0])
pert = np.array([1.5, 0.20, 0.20, 0.5, 0.5, 0.3, 0.3, 0.25, 0.8, 0.8, 0.2, 0.2])
sols = []
for seed in range(32):
    rng = np.random.default_rng(3000 + seed)
    r = least_squares(resid, np.clip(center + rng.standard_normal(12) * pert, lb, ub), method="trf", bounds=(lb, ub), max_nfev=6000)
    sols.append((float(np.linalg.norm(resid(r.x))), r.x))
sols.sort(key=lambda z: z[0]); best_cost, best_g = sols[0]
good = np.array([g for c, g in sols if c <= 1.5 * best_cost]); gstd = good.std(0)
J = np.column_stack([(resid(best_g + 1e-5 * np.eye(12)[k]) - resid(best_g - 1e-5 * np.eye(12)[k])) / 2e-5 for k in range(12)])
sv = np.linalg.svd(J, compute_uv=False); rank = int(np.sum(sv > 1e-6 * sv[0]))

print(f"\nbest residual={best_cost:.4f}  [{len(good)}/32 near best]  rank J={rank}/12")
print("watched (value +/- restart-sd) -- bracket = charge-only-transitions run:")
prev = {"U": 0.71, "t": 0.11, "V": 0.45, "Vp": 0.67, "X": 0.08, "P": 0.68, "Pp": 0.86}
for name in WATCH:
    k = PHYS.index(name)
    print(f"    {name:>4} = {best_g[k]:+.3f} +/- {gstd[k]:.3f}   [was +/- {prev[name]:.2f}]")

# ---- X profile-likelihood ------------------------------------------------------------
print("\nX PROFILE-LIKELIHOOD (fix X, refit other 11; residual vs X):")
free = [k for k in range(12) if k != IX]


def resid_fixedX(gf, xval):
    g = np.empty(12); g[free] = gf; g[IX] = xval
    return resid(g)


prof = []
for xval in np.linspace(-0.4, 0.4, 17):
    best = np.inf
    for seed in range(8):
        rng = np.random.default_rng(7000 + seed)
        g0 = np.clip((center + rng.standard_normal(12) * pert)[free], lb[free], ub[free])
        r = least_squares(lambda gf: resid_fixedX(gf, xval), g0, method="trf", bounds=(lb[free], ub[free]), max_nfev=4000)
        best = min(best, float(np.linalg.norm(resid_fixedX(r.x, xval))))
    prof.append((xval, best))
p0 = min(c for _, c in prof)
thr = p0 * 1.10                                   # 10% residual bump ~ allowed interval
allowed = [x for x, c in prof if c <= thr]
print(f"  min residual {p0:.4f} at X={min(prof, key=lambda z: z[1])[0]:+.2f}; allowed |resid<1.1*min| X in "
      f"[{min(allowed):+.2f}, {max(allowed):+.2f}]")
for x, c in prof:
    bar = "#" * int(60 * p0 / c)
    print(f"    X={x:+.2f}  resid={c:.4f}  {bar}")
