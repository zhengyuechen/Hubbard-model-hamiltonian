#!/usr/bin/env python3
"""Step 1: add charge/hopping TRANSITION matrix elements to the joint N=4+N=5 DMD fit (HS).

Transition observable = the basis-invariant EIGENVALUES of each probe operator projected into the
K-dim low-energy subspace, P_K O P_K (degeneracy-robust: uses the subspace, not individual states).
Probes: the 4 effective Cu site densities n_w (charge) and the 4 nn effective hoppings (hopping).
Adds the off-diagonal / excited-state structure the GS rho2 misses. Question: do U,V (and t,X) tighten?
(Pair probes for P,Pp need the two-body cross-sector route -- next.)
Run: PYTHONPATH=src python <this file>
"""
import itertools
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import least_squares

from cuo_downfold.models.clusters import build_cu4o12, make_basis
from cuo_downfold.phase2_decompose import op4, PHYS, NN
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift

SECTORS = [(4, 2, 2), (5, 3, 2)]
KLOW = 8
DEGTOL = 1e-6
W_E, W_G, W_T = 1.0, 2.0, 1.0
IT, IX = PHYS.index("t"), PHYS.index("X")
WATCH = ["U", "t", "V", "Vp", "X", "P", "Pp"]


def popcount64(x):
    x = x.astype(np.uint64)
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


def ann_mat(p, basis_from, index_to):
    bf = np.asarray(basis_from, dtype=np.uint64)
    has = ((bf >> np.uint64(p)) & np.uint64(1)) == 1
    cols = np.where(has)[0]
    src = bf[cols]
    tgt = src & ~np.uint64(1 << p)
    sign = 1 - 2 * (popcount64(src & np.uint64((1 << p) - 1)) & np.uint64(1)).astype(np.int64)
    rows = np.fromiter((index_to[int(t)] for t in tgt), dtype=np.int64, count=len(tgt))
    return sp.csr_matrix((sign, (rows, cols)), shape=(len(index_to), len(basis_from)))


def two_body_gram(psi, ann1, ann2, weights=None):
    if weights is None:
        n = len(ann1)
        psi1 = [ann1[a] @ psi for a in range(n)]
        xis = [ann2[b] @ psi1[a] for a in range(n) for b in range(n)]
    else:
        nm, ne = weights.shape
        c1 = [ann1[m] @ psi for m in range(nm)]
        psi1 = [sum(weights[m, a] * c1[m] for m in range(nm)) for a in range(ne)]
        xis = []
        for a in range(ne):
            c2 = [ann2[m] @ psi1[a] for m in range(nm)]
            for b in range(ne):
                xis.append(sum(weights[m, b] * c2[m] for m in range(nm)))
    Xi = np.column_stack([np.asarray(x).ravel() for x in xis])
    return Xi.T @ Xi


def sz_indices(basis, nup, ndn, n_modes):
    even = 0
    for o in range(n_modes // 2):
        even |= (1 << (2 * o))
    return np.array([k for k, s in enumerate(basis)
                     if bin(s & even).count("1") == nup and bin(s).count("1") - bin(s & even).count("1") == ndn], dtype=int)


def deg_members(w, V):
    return [V[:, j] for j in range(len(w)) if abs(w[j] - w[0]) <= DEGTOL * max(1.0, abs(w[0]))]


def shape(x):
    return x / np.trace(x)


def trans_obs(Vlow, ann1, weights):
    """Basis-invariant transition observable: eigenvalues of P_K n_w P_K (4 densities) and
    P_K h_ij P_K (4 nn hoppings), where Vlow is (dim x K) low eigenvectors. Reuses annihilation maps."""
    nmode = len(ann1)
    CmV = [ann1[m] @ Vlow for m in range(nmode)]                 # each (dim_{-1} x K)
    A = {}
    for w in range(4):
        for s in range(2):
            A[(w, s)] = CmV[2 * w + s] if weights is None else sum(weights[m, 2 * w + s] * CmV[m] for m in range(nmode))
    dens = [np.sort(np.linalg.eigvalsh(sum(A[(w, s)].T @ A[(w, s)] for s in range(2)))) for w in range(4)]
    hop = []
    for (i, j) in NN:
        Hij = sum(A[(i, s)].T @ A[(j, s)] for s in range(2))
        hop.append(np.sort(np.linalg.eigvalsh(Hij + Hij.T)))
    return np.concatenate(dens + hop)


# ---- targets + machinery -------------------------------------------------------------
W, _ = zr_wannier(HS)
Wspin = spin_lift(W)
target, mach = {}, {}
print("JOINT DMD + charge/hopping TRANSITIONS (Cu4O12, HS): N=4(Sz0)+N=5(Sz1/2), shared g")
for (Nn, nu, nd) in SECTORS:
    b32, i32 = make_basis(32, Nn)
    b32a, i32a = make_basis(32, Nn - 1)
    b32b, i32b = make_basis(32, Nn - 2)
    Hf, _ = build_cu4o12(Nn, HS)
    szf = sz_indices(b32, nu, nd, 32)
    Hs = Hf[np.ix_(szf, szf)]
    w, Vs = eigsh(Hs, k=KLOW + 2, which="SA", maxiter=80000, tol=1e-11, ncv=min(60, Hs.shape[0] - 1))
    o = np.argsort(w); w, Vs = w[o], Vs[:, o]
    Cf1 = [ann_mat(m, b32, i32a) for m in range(32)]
    Cf2 = [ann_mat(m, b32a, i32b) for m in range(32)]
    Vlow = np.zeros((len(b32), KLOW))                            # embed low eigenvectors to full basis
    Vlow[szf, :] = Vs[:, :KLOW]
    mem = [Vlow[:, j] for j in range(len(deg_members(w, Vs)))]   # GS ensemble
    Gt = shape(np.mean([two_body_gram(m, Cf1, Cf2, Wspin) for m in mem], axis=0))
    Tt = trans_obs(Vlow, Cf1, Wspin)
    target[Nn] = dict(E=w[:KLOW].copy(), G=Gt, T=Tt, deg=len(mem))
    b8, i8 = make_basis(8, Nn)
    b8a, i8a = make_basis(8, Nn - 1)
    b8b, i8b = make_basis(8, Nn - 2)
    s8 = sz_indices(b8, nu, nd, 8)
    mach[Nn] = dict(b8=b8, s8=s8, op8=[op4(Nn, k)[np.ix_(s8, s8)] for k in PHYS],
                    Ce1=[ann_mat(a, b8, i8a) for a in range(8)], Ce2=[ann_mat(a, b8a, i8b) for a in range(8)],
                    nb8=len(b8))
    print(f"  N={Nn} (Sz-block {Hs.shape[0]}): GS deg={len(mem)}, {len(Tt)} transition-eigenvalues added")


def model_obs(g, Nn):
    m = mach[Nn]
    Hm = sum(g[k] * m["op8"][k] for k in range(len(PHYS)))
    e, vv = np.linalg.eigh(Hm)
    Vlow = np.zeros((m["nb8"], KLOW)); Vlow[m["s8"], :] = vv[:, :KLOW]
    gs = [Vlow[:, j] for j in range(len([1 for jj in range(len(e)) if abs(e[jj] - e[0]) <= DEGTOL * max(1.0, abs(e[0]))]))]
    G = shape(np.mean([two_body_gram(x, m["Ce1"], m["Ce2"]) for x in gs], axis=0))
    T = trans_obs(Vlow, m["Ce1"], None)
    return e[:KLOW], G, T


def resid(g):
    r = []
    for Nn, _, _ in SECTORS:
        Em, Gm, Tm = model_obs(g, Nn)
        t = target[Nn]
        r.extend(W_E * ((Em - Em.mean()) - (t["E"] - t["E"].mean())))
        r.extend(W_G * (Gm - t["G"]).ravel())
        r.extend(W_T * (Tm - t["T"]))
    return np.array(r)


# ---- multistart (warm, bounded) ------------------------------------------------------
nstart = 32
lb = np.array([0.0] + [-3.0] * 11); ub = np.array([15.0] + [3.0] * 11)
center = np.array([5.5, 0.30, 0.30, -0.6, -0.9, 0.0, 0.0, 0.0, -2.0, 3.0, -0.1, 0.0])
pert = np.array([1.5, 0.20, 0.20, 0.5, 0.5, 0.3, 0.3, 0.25, 0.8, 0.8, 0.2, 0.2])
sols = []
for seed in range(nstart):
    rng = np.random.default_rng(2000 + seed)
    g0 = np.clip(center + rng.standard_normal(len(PHYS)) * pert, lb, ub)
    r = least_squares(resid, g0, method="trf", bounds=(lb, ub), max_nfev=6000)
    sols.append((float(np.linalg.norm(resid(r.x))), r.x))
sols.sort(key=lambda z: z[0])
best_cost, best_g = sols[0]
good = np.array([g for c, g in sols if c <= 1.5 * best_cost])
gstd = good.std(0)

J = np.column_stack([(resid(best_g + 1e-5 * np.eye(len(PHYS))[k]) - resid(best_g - 1e-5 * np.eye(len(PHYS))[k])) / 2e-5
                     for k in range(len(PHYS))])
_, sv, Vt = np.linalg.svd(J, full_matrices=False)
rank = int(np.sum(sv > 1e-6 * sv[0]))
JtX = J[:, [IT, IX]]; sv2 = np.linalg.svd(JtX, compute_uv=False)

print(f"\nbest residual = {best_cost:.4f}  [{len(good)}/{nstart} near best]   rank J = {rank}/12   "
      f"(joint-no-transitions was 11/12)")
print("singular values (rel): " + "  ".join(f"{s/sv[0]:.1e}" for s in sv))
print("\nwatched couplings (value +/- restart-sd)  -- vs joint-no-transitions sd in brackets:")
prev = {"U": 0.98, "t": 0.045, "V": 0.30, "Vp": 0.17, "X": 0.031, "P": 0.94, "Pp": 1.54}
for name in WATCH:
    i = PHYS.index(name)
    print(f"    {name:>4} = {best_g[i]:+.3f}  +/- {gstd[i]:.3f}   [was +/- {prev[name]:.2f}]")
print(f"\nt vs X: t={best_g[IT]:+.3f}(sd {gstd[IT]:.3f})  X={best_g[IX]:+.3f}(sd {gstd[IX]:.3f})  "
      f"(t,X) sub-block sv = {sv2[0]:.2e},{sv2[1]:.2e}")
print("flat/weak directions:")
for i in range(max(rank - 1, 8), 12):
    vec = Vt[i]; ordv = np.argsort(-np.abs(vec))
    print(f"    sv {sv[i]/sv[0]:.1e}: " + "  ".join(f"{PHYS[k]}={vec[k]:+.2f}" for k in ordv[:4]))
