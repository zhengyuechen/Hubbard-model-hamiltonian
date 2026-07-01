#!/usr/bin/env python3
"""Step 3 (sharpened): multi-Delta held-out with the stricter protocol.

KLOW=8, NSTART=32 (warm + broad-random), identical bounds/block-norm at every Delta. Separates
optimizer noise from physical non-transferability by:
  - reporting per-Delta best residual, restart spread, rank J;
  - judging smoothness of IDENTIFIABLE COMBINATIONS (projections onto the HS Jacobian's stable right
    singular vectors), not raw couplings;
  - profile intervals for t,X,V,Vp,P,Pp at HS;
  - two held-out tests at Delta=3.9: (1) interpolate stable combinations from independent fits;
    (2) LINEAR g_k(Delta) joint fit across all training Delta (over-constrained with 3 points -> a
    genuine smoothness test) then predict.
Run: PYTHONPATH=src ~/anaconda3/envs/ds100quarto/bin/python src/cuo_downfold/joint_dmd_multidelta_sharp.py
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
KLOW, K2, NSTART = 8, 4, 32
DEGTOL = 1e-6
WATCH = ["U", "t", "V", "Vp", "X", "P", "Pp"]
lb = np.array([0.0] + [-3.0] * 11); ub = np.array([15.0] + [3.0] * 11)
center = np.array([5.5, 0.30, 0.30, -0.6, -0.9, 0.0, 0.0, 0.0, -2.0, 3.0, -0.1, 0.0])
pert = np.array([1.5, 0.20, 0.20, 0.5, 0.5, 0.3, 0.3, 0.25, 0.8, 0.8, 0.2, 0.2])
bscale = np.array([4.0, 1.0, 1.0, 1.5, 1.5, 1.0, 1.0, 1.0, 1.5, 1.5, 1.0, 1.0])   # broad-random scale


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


W, _ = zr_wannier(HS); Wspin = spin_lift(W)
SEC = {}
for (Nn, nu, nd) in SECTORS:
    b, i0 = make_basis(32, Nn); ba, ia = make_basis(32, Nn - 1); bb, ib = make_basis(32, Nn - 2)
    b8, i8 = make_basis(8, Nn); b8a, i8a = make_basis(8, Nn - 1); b8b, i8b = make_basis(8, Nn - 2)
    s8 = sz_idx(b8, nu, nd, 8); s8b = sz_idx(b8b, nu - 1, nd - 1, 8)
    SEC[Nn] = dict(b=b, bb=bb, szf=sz_idx(b, nu, nd, 32), szf2=sz_idx(bb, nu - 1, nd - 1, 32),
                   Cf1=[ann_mat(m, b, ia) for m in range(32)], Cf2=[ann_mat(m, ba, ib) for m in range(32)],
                   nb8=len(b8), s8=s8, nb8b=len(b8b), s8b=s8b,
                   op8=[op4(Nn, k)[np.ix_(s8, s8)] for k in PHYS],
                   op8b=[op4(Nn - 2, k)[np.ix_(s8b, s8b)] for k in PHYS],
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


def fit(tg, nstart=NSTART):
    sols = []
    for seed in range(nstart):
        rng = np.random.default_rng(11000 + seed)
        g0 = np.clip(center + rng.standard_normal(12) * pert, lb, ub) if seed % 2 == 0 else np.clip(rng.standard_normal(12) * bscale + np.array([5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]), lb, ub)
        r = least_squares(lambda g: resid(g, tg), g0, method="trf", bounds=(lb, ub), max_nfev=6000)
        sols.append((float(np.linalg.norm(resid(r.x, tg))), r.x))
    sols.sort(key=lambda z: z[0])
    good = np.array([g for c, g in sols if c <= 1.3 * sols[0][0]])
    return sols[0][0], sols[0][1], good


def jac_svd(g, tg):
    J = np.column_stack([(resid(g + 1e-5 * np.eye(12)[k], tg) - resid(g - 1e-5 * np.eye(12)[k], tg)) / 2e-5 for k in range(12)])
    _, sv, Vt = np.linalg.svd(J, full_matrices=False)
    return sv, Vt


print("SHARPENED multi-Delta (KLOW=8, NSTART=32 warm+broad). train", DTRAIN, "holdout", DTEST)
tgt, gbest, gstd_d, rank_d, indep_resid = {}, {}, {}, {}, {}
for D in DTRAIN:
    tgt[D] = target_at(D)
    c, g, good = fit(tgt[D]); gbest[D] = g; gstd_d[D] = good.std(0); indep_resid[D] = c
    sv, Vt = jac_svd(g, tgt[D]); rank_d[D] = int(np.sum(sv > 1e-6 * sv[0]))
    print(f"  Delta={D}: resid={c:.4f}  [{len(good)}/{NSTART} near best]  rankJ={rank_d[D]}/12")
    print("     " + "  ".join(f"{n}={g[PHYS.index(n)]:+.2f}+-{gstd_d[D][PHYS.index(n)]:.2f}" for n in WATCH))

# identifiable-combination smoothness: project g(Delta) onto HS stable singular vectors
sv_hs, Vt_hs = jac_svd(gbest[3.6], tgt[3.6])
print("\nIDENTIFIABLE-COMBINATION smoothness (project g(Delta) onto HS singular vectors):")
print("  (top rows = stable/identifiable; bottom = flat/noisy)")
for i in list(range(4)) + list(range(9, 12)):
    proj = [float(Vt_hs[i] @ gbest[D]) for D in DTRAIN]
    tag = "STABLE" if sv_hs[i] > 0.1 * sv_hs[0] else "flat  "
    dom = PHYS[int(np.argmax(np.abs(Vt_hs[i])))]
    print(f"    dir{i} sv={sv_hs[i]/sv_hs[0]:.1e} [{tag}] (~{dom}): " + "  ".join(f"{D}:{p:+.2f}" for D, p in zip(DTRAIN, proj)))

# profile intervals at HS for the 6 watched couplings
print("\nPROFILE intervals at HS (fix coupling, refit rest; |resid<1.15*min| window):")
for name in ["t", "X", "V", "Vp", "P", "Pp"]:
    ik = PHYS.index(name); free = [k for k in range(12) if k != ik]
    grid = np.linspace(gbest[3.6][ik] - 1.5, gbest[3.6][ik] + 1.5, 9)
    prof = []
    for xv in grid:
        best = np.inf
        for seed in range(4):
            rng = np.random.default_rng(5 + seed)
            g0 = np.clip(center + rng.standard_normal(12) * pert, lb, ub)[free]
            r = least_squares(lambda gf, xv=xv: resid(np.insert(gf, ik, xv), tgt[3.6]), g0, method="trf", bounds=(lb[free], ub[free]), max_nfev=3000)
            best = min(best, float(np.linalg.norm(resid(np.insert(r.x, ik, xv), tgt[3.6]))))
        prof.append((xv, best))
    m0 = min(c for _, c in prof); allowed = [x for x, c in prof if c <= 1.15 * m0]
    print(f"    {name:>4}: best X={min(prof, key=lambda z: z[1])[0]:+.2f}  allowed [{min(allowed):+.2f}, {max(allowed):+.2f}]")

# held-out: (1) interpolate stable combinations; (2) linear joint fit
tg_test = target_at(DTEST); c_refit, g_refit, _ = fit(tg_test)
# (1) reconstruct g(3.9) from stable-combo interpolation + flat-combo held at HS value
coords = {D: Vt_hs @ gbest[D] for D in DTRAIN}
c_test = np.array([np.polyval(np.polyfit(DTRAIN, [coords[D][i] for D in DTRAIN], 1), DTEST)
                   if sv_hs[i] > 0.1 * sv_hs[0] else coords[3.6][i] for i in range(12)])
g_interp = np.clip(Vt_hs.T @ c_test, lb, ub)
c_interp = float(np.linalg.norm(resid(g_interp, tg_test)))
# (2) LINEAR joint fit g_k(Delta)=a_k+b_k*(Delta-3.6) across training Delta


def resid_lin(ab):
    a, bb = ab[:12], ab[12:]; r = []
    for D in DTRAIN:
        r += list(resid(np.clip(a + bb * (D - 3.6), lb, ub), tgt[D]))
    return np.array(r)


ab0 = np.concatenate([gbest[3.6], (gbest[4.2] - gbest[3.0]) / 1.2])
rl = least_squares(resid_lin, ab0, method="lm", max_nfev=8000)
lin_train = [float(np.linalg.norm(resid(np.clip(rl.x[:12] + rl.x[12:] * (D - 3.6), lb, ub), tgt[D]))) for D in DTRAIN]
g_lin_test = np.clip(rl.x[:12] + rl.x[12:] * (DTEST - 3.6), lb, ub)
c_lin = float(np.linalg.norm(resid(g_lin_test, tg_test)))

print(f"\nHELD-OUT Delta={DTEST}:  refit floor = {c_refit:.4f}")
print(f"  (1) stable-combo interpolation:  resid={c_interp:.4f}   ratio {c_interp/c_refit:.2f}")
print(f"  (2) linear g(Delta) joint fit:   train resid {['%.3f'%x for x in lin_train]}  (indep: {['%.3f'%indep_resid[D] for D in DTRAIN]})")
print(f"       held-out resid={c_lin:.4f}   ratio {c_lin/c_refit:.2f}")
print(f"  X: train " + " ".join(f"{D}:{gbest[D][PHYS.index('X')]:+.2f}" for D in DTRAIN) + f"  linear@3.9:{g_lin_test[PHYS.index('X')]:+.2f}  refit:{g_refit[PHYS.index('X')]:+.2f}")
print(f"\n  verdict: linear-joint train resid vs independent -> "
      f"{'SMOOTH MODEL FITS (transferable)' if max(lin_train) < 1.4 * max(indep_resid.values()) else 'smooth fit WORSE -> target-dependent'}")
