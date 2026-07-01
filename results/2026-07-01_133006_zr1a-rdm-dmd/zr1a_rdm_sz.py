#!/usr/bin/env python3
"""ZR-1a DMD, Sz-resolved doped sector N=5 (N_up=3, N_down=2), full AND model in the SAME block.

Fixes the gap=0 degeneracy of the previous all-Sz run. If a residual (spatial/point-group) degeneracy
remains inside the Sz block, uses an equal-weight ENSEMBLE two-body RDM over the degenerate manifold
(both for the full state and for the model). Reports: is the Sz GS non-degenerate; per-Cu occupation/spin
(symmetry proxy comparing full vs model); D2_projection, D2_model, rank J, restart spread.
Run: PYTHONPATH=src python <this file>
"""
import itertools
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import least_squares

from cuo_downfold.models.clusters import build_cu4o12, make_basis
from cuo_downfold.phase2_decompose import op4, PHYS, _apply_ops
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift

N, NUP, NDN = 5, 3, 2
DEGTOL = 1e-6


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
    tgt = (src & ~np.uint64(1 << p))
    sign = 1 - 2 * (popcount64(src & np.uint64((1 << p) - 1)) & np.uint64(1)).astype(np.int64)
    rows = np.fromiter((index_to[int(t)] for t in tgt), dtype=np.int64, count=len(tgt))
    return sp.csr_matrix((sign, (rows, cols)), shape=(len(index_to), len(basis_from)))


def two_body_gram(psi, ann1, ann2, weights=None):
    if weights is None:
        n_eff = len(ann1)
        psi1 = [ann1[a] @ psi for a in range(n_eff)]
        xis = [ann2[b] @ psi1[a] for a in range(n_eff) for b in range(n_eff)]
    else:
        n_mode, n_eff = weights.shape
        c1 = [ann1[m] @ psi for m in range(n_mode)]
        psi1 = [sum(weights[m, a] * c1[m] for m in range(n_mode)) for a in range(n_eff)]
        xis = []
        for a in range(n_eff):
            c2 = [ann2[m] @ psi1[a] for m in range(n_mode)]
            for b in range(n_eff):
                xis.append(sum(weights[m, b] * c2[m] for m in range(n_mode)))
    Xi = np.column_stack([np.asarray(x).ravel() for x in xis])
    return Xi.T @ Xi


def one_body_gram(psi, ann1, weights=None):
    """rho1[a,b] = <a_a psi | a_b psi>."""
    if weights is None:
        psi1 = [ann1[a] @ psi for a in range(len(ann1))]
    else:
        n_mode, n_eff = weights.shape
        c1 = [ann1[m] @ psi for m in range(n_mode)]
        psi1 = [sum(weights[m, a] * c1[m] for m in range(n_mode)) for a in range(n_eff)]
    P = np.column_stack([np.asarray(x).ravel() for x in psi1])
    return P.T @ P


def two_body_direct(psi, basis8, index8, a, b, c, d):
    ops = [("cre", a), ("cre", b), ("ann", d), ("ann", c)]
    acc = 0.0
    for j, s in enumerate(basis8):
        ns, sg = _apply_ops(s, ops)
        if ns is not None and ns in index8:
            acc += psi[j] * sg * psi[index8[ns]]
    return acc


def sz_indices(basis, n_spatial2):
    """Row indices whose state has N_up=NUP, N_down=NDN (even mode=up, odd=down)."""
    even = 0
    for o in range(n_spatial2 // 2):
        even |= (1 << (2 * o))
    out = []
    for k, s in enumerate(basis):
        nu = bin(s & even).count("1")
        nd = bin(s).count("1") - nu
        if nu == NUP and nd == NDN:
            out.append(k)
    return np.array(out, dtype=int)


def deg_members(w, V, tol=DEGTOL):
    """Columns of V within `tol` (relative) of the lowest eigenvalue."""
    e0 = w[0]
    m = [V[:, j] for j in range(len(w)) if abs(w[j] - e0) <= tol * max(1.0, abs(e0))]
    return m


def shape(x):
    return x / np.trace(x)


def frob(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(a))


def percu(rho1):
    """Per-Cu hole occupation and Sz from an 8x8 effective 1-RDM (mode 2w+spin)."""
    occ = [rho1[2 * w, 2 * w] + rho1[2 * w + 1, 2 * w + 1] for w in range(4)]
    spn = [0.5 * (rho1[2 * w, 2 * w] - rho1[2 * w + 1, 2 * w + 1]) for w in range(4)]
    return np.array(occ), np.array(spn)


# ---- spaces --------------------------------------------------------------------------
W, _ = zr_wannier(HS)
Wspin = spin_lift(W)
b32N, i32N = make_basis(32, N)
b32a, i32a = make_basis(32, N - 1)
b32b, i32b = make_basis(32, N - 2)
b8N, i8N = make_basis(8, N)
b8a, i8a = make_basis(8, N - 1)
b8b, i8b = make_basis(8, N - 2)

Hfull, _ = build_cu4o12(N, HS)
szf = sz_indices(b32N, 32)
Hsub = Hfull[np.ix_(szf, szf)]
w, Vs = eigsh(Hsub, k=8, which="SA", maxiter=80000, tol=1e-11, ncv=min(40, Hsub.shape[0] - 1))
o = np.argsort(w); w, Vs = w[o], Vs[:, o]
gap = float(w[1] - w[0])
mem_sub = deg_members(w, Vs)
# embed each member into the full 32-mode N-hole basis
mem_full = []
for m in mem_sub:
    f = np.zeros(len(b32N)); f[szf] = m; mem_full.append(f)

print(f"ZR-1a DMD, Sz-resolved N=5 (N_up={NUP}, N_down={NDN})  Cu4O12, ZR, HS")
print(f"  Sz-block dim={Hsub.shape[0]}   E0={w[0]:.5f}   gap to next={gap:.2e}")
print(f"  (1) Sz-GS degeneracy = {len(mem_sub)}  "
      + ("NON-DEGENERATE" if len(mem_sub) == 1 else f"STILL DEGENERATE -> equal-weight ensemble over {len(mem_sub)}"))

# ann maps
Cf1 = [ann_mat(m, b32N, i32a) for m in range(32)]
Cf2 = [ann_mat(m, b32a, i32b) for m in range(32)]
Ce1 = [ann_mat(a, b8N, i8a) for a in range(8)]
Ce2 = [ann_mat(a, b8a, i8b) for a in range(8)]

# ensemble Gamma_full, rho1_full
G_full = np.mean([two_body_gram(m, Cf1, Cf2, Wspin) for m in mem_full], axis=0)
rho1_full = np.mean([one_body_gram(m, Cf1, Wspin) for m in mem_full], axis=0)

# projection -> Gamma_P (ensemble)
active = [list(c) for c in itertools.combinations(range(8), N)]
GP_list, retn = [], []
for m in mem_full:
    keep = np.where(np.abs(m) > 1e-9)[0]
    occ = np.array([[q for q in range(32) if (b32N[k] >> q) & 1] for k in keep])
    amps = m[keep]
    A0 = np.array([float(np.sum(np.linalg.det(Wspin[np.ix_(range(32), acc)][occ]) * amps)) for acc in active])
    r = float(A0 @ A0); retn.append(r)
    GP_list.append(two_body_gram(A0 / np.sqrt(r), Ce1, Ce2))
G_P = np.mean(GP_list, axis=0)
ret = float(np.mean(retn))

# ---- checks --------------------------------------------------------------------------
psiP0 = None  # spot-check on the first member's projected state
mspot = mem_full[0]
keep = np.where(np.abs(mspot) > 1e-9)[0]
occ = np.array([[q for q in range(32) if (b32N[k] >> q) & 1] for k in keep])
A0 = np.array([float(np.sum(np.linalg.det(Wspin[np.ix_(range(32), acc)][occ]) * mspot[keep])) for acc in active])
psiP0 = A0 / np.sqrt(A0 @ A0)
GP0 = two_body_gram(psiP0, Ce1, Ce2).reshape(8, 8, 8, 8)
mism = max(abs(GP0[a, b, c, d] - two_body_direct(psiP0, b8N, i8N, a, b, c, d))
           for (a, b, c, d) in [(0, 1, 0, 1), (0, 2, 1, 3), (4, 5, 4, 5), (0, 5, 4, 1)])
print(f"  CHECK Gram vs direct (Gamma_P spot) = {mism:.1e}   Tr(Gamma_P)={np.trace(G_P):.4f} (want {N*(N-1)})"
      f"   Tr(Gamma_full)={np.trace(G_full):.4f}")
print(f"  retention (ensemble mean) = {ret:.4f}")

# ---- model (Sz block of the 8-mode space) --------------------------------------------
op8 = [op4(N, k) for k in PHYS]
s8 = sz_indices(b8N, 8)
op8s = [M[np.ix_(s8, s8)] for M in op8]
n_op = len(PHYS)


def model_gamma_and_rho1(ghat):
    Hm = sum(gk * Mk for gk, Mk in zip(ghat, op8s))
    e, vv = np.linalg.eigh(Hm)
    gs = [vv[:, j] for j in range(len(e)) if abs(e[j] - e[0]) <= DEGTOL * max(1.0, abs(e[0]))]
    G, R = [], []
    for gm in gs:
        full = np.zeros(len(b8N)); full[s8] = gm
        G.append(two_body_gram(full, Ce1, Ce2))
        R.append(one_body_gram(full, Ce1))
    return np.mean(G, axis=0), np.mean(R, axis=0), len(gs)


target = shape(G_full)


def resid(g):
    n = np.linalg.norm(g)
    Gm, _, _ = model_gamma_and_rho1(g / (n if n > 1e-12 else 1.0))
    return (shape(Gm) - target).ravel()


D2_proj = frob(shape(G_full), shape(G_P))
D2_proj_raw = frob(G_full, G_P)

nstart = 48
sols = []
for seed in range(nstart):
    rng = np.random.default_rng(seed)
    g0 = rng.standard_normal(n_op); g0 /= np.linalg.norm(g0)
    r = least_squares(resid, g0, method="lm", max_nfev=4000)
    sols.append((float(np.linalg.norm(resid(r.x))), r.x / np.linalg.norm(r.x)))
sols.sort(key=lambda t: t[0])
best_cost, best_g = sols[0]
D2_model = best_cost / np.linalg.norm(target)
good = [(c, g if g @ best_g >= 0 else -g) for c, g in sols if c <= 1.5 * best_cost]
Gm_arr = np.array([g for _, g in good])
gstd = Gm_arr.std(0)

# (2) symmetry proxy: per-Cu occupation/spin, full vs best-fit model GS
_, rho1_model, mdeg = model_gamma_and_rho1(best_g)
occ_f, spn_f = percu(rho1_full)
occ_m, spn_m = percu(rho1_model)

print("\n  (2) spatial-symmetry proxy (per-Cu hole occupation; C4-symmetric => all four equal):")
print(f"      full  occ = [{', '.join(f'{x:.3f}' for x in occ_f)}]   spread={occ_f.max()-occ_f.min():.3f}")
print(f"      model occ = [{', '.join(f'{x:.3f}' for x in occ_m)}]   spread={occ_m.max()-occ_m.min():.3f}  (model GS deg={mdeg})")
print(f"      full  Sz  = [{', '.join(f'{x:+.3f}' for x in spn_f)}]")
print(f"      model Sz  = [{', '.join(f'{x:+.3f}' for x in spn_m)}]")

# ---- (3) the four quantities ---------------------------------------------------------
J = np.column_stack([(resid(best_g + 1e-5 * np.eye(n_op)[k]) - resid(best_g - 1e-5 * np.eye(n_op)[k])) / 2e-5
                     for k in range(n_op)])
_, sv, Vt = np.linalg.svd(J, full_matrices=False)
rank = int(np.sum(sv > 1e-6 * sv[0]))

print(f"\n  (3) THE FOUR QUANTITIES (Sz-resolved):")
print(f"      D2_projection (shape) = {D2_proj*100:.2f}%   (raw {D2_proj_raw*100:.2f}%)")
print(f"      D2_model      (shape) = {D2_model*100:.2f}%   [{len(good)}/{nstart} restarts near best]")
print(f"      rank J                = {rank}/{n_op}")
print(f"      restart spread max sd = {gstd.max():.3f}")
print(f"      singular values (rel): " + "  ".join(f"{s/sv[0]:.1e}" for s in sv))
for i in range(min(max(rank, 2), 4)):
    ordv = np.argsort(-np.abs(Vt[i]))
    print(f"        sens dir {i+1} (sv {sv[i]/sv[0]:.1e}): " + "  ".join(f"{PHYS[k]}={Vt[i][k]:+.2f}" for k in ordv[:5]))
