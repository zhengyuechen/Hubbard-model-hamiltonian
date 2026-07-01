#!/usr/bin/env python3
"""Identification-grade JOINT DMD fit: one shared extended-Hubbard g reproduces {low spectrum + GS rho2}
for BOTH N=4 (Sz=0) and N=5 (Sz=1/2) of Cu4O12 at HS. Core increment (transitions + multi-Delta held-out
deferred). Measures rank J, restart spread, and whether t and X separate.

Levers vs the single-sector GS-rho2 fit (rank 2-5/12):
  * joint N=4+N=5, shared g  -> X=(density)*hop is weighted differently at the two fillings than bare t
                                (the t-vs-X separator);
  * low spectrum (not just GS)-> breaks the |g| scale degeneracy (energies fix the magnitude of g).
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

SECTORS = [(4, 2, 2), (5, 3, 2)]          # (N, n_up, n_down)
KLOW = 8                                   # low-energy states used in the spectrum block
DEGTOL = 1e-6
W_E, W_G = 1.0, 2.0                        # weights: mean-subtracted energies vs rho2-shape entries
IT, IX = PHYS.index("t"), PHYS.index("X")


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


def two_body_direct(psi, basis8, index8, a, b, c, d):
    acc = 0.0
    for j, s in enumerate(basis8):
        ns, sg = _apply_ops(s, [("cre", a), ("cre", b), ("ann", d), ("ann", c)])
        if ns is not None and ns in index8:
            acc += psi[j] * sg * psi[index8[ns]]
    return acc


def sz_indices(basis, nup, ndn, n_modes):
    even = 0
    for o in range(n_modes // 2):
        even |= (1 << (2 * o))
    out = [k for k, s in enumerate(basis) if bin(s & even).count("1") == nup and bin(s).count("1") - bin(s & even).count("1") == ndn]
    return np.array(out, dtype=int)


def deg_members(w, V):
    return [V[:, j] for j in range(len(w)) if abs(w[j] - w[0]) <= DEGTOL * max(1.0, abs(w[0]))]


def shape(x):
    return x / np.trace(x)


# ---- targets: full cluster, per sector -----------------------------------------------
W, _ = zr_wannier(HS)
Wspin = spin_lift(W)
target = {}
mach = {}   # per-N machinery for the model
print("JOINT identification-grade DMD (Cu4O12, HS): N=4(Sz0)+N=5(Sz1/2), spectrum + GS rho2, shared g")
for (Nn, nu, nd) in SECTORS:
    b32, i32 = make_basis(32, Nn)
    b32a, i32a = make_basis(32, Nn - 1)
    b32b, i32b = make_basis(32, Nn - 2)
    Hf, _ = build_cu4o12(Nn, HS)
    szf = sz_indices(b32, nu, nd, 32)
    Hs = Hf[np.ix_(szf, szf)]
    w, Vs = eigsh(Hs, k=KLOW + 4, which="SA", maxiter=80000, tol=1e-11, ncv=min(60, Hs.shape[0] - 1))
    o = np.argsort(w); w, Vs = w[o], Vs[:, o]
    mem = [np.zeros(len(b32)) for _ in deg_members(w, Vs)]
    for f, m in zip(mem, deg_members(w, Vs)):
        f[szf] = m
    Cf1 = [ann_mat(m, b32, i32a) for m in range(32)]
    Cf2 = [ann_mat(m, b32a, i32b) for m in range(32)]
    Gt = shape(np.mean([two_body_gram(m, Cf1, Cf2, Wspin) for m in mem], axis=0))
    target[Nn] = dict(E=w[:KLOW].copy(), G=Gt, deg=len(mem))
    # model machinery on the 8-mode space
    b8, i8 = make_basis(8, Nn)
    b8a, i8a = make_basis(8, Nn - 1)
    b8b, i8b = make_basis(8, Nn - 2)
    s8 = sz_indices(b8, nu, nd, 8)
    op8 = [op4(Nn, k)[np.ix_(s8, s8)] for k in PHYS]
    Ce1 = [ann_mat(a, b8, i8a) for a in range(8)]
    Ce2 = [ann_mat(a, b8a, i8b) for a in range(8)]
    mach[Nn] = dict(b8=b8, i8=i8, s8=s8, op8=op8, Ce1=Ce1, Ce2=Ce2)
    print(f"  N={Nn} (Sz-block {Hs.shape[0]}): GS deg={len(mem)}, low E[0..2]={w[:3].round(4)}, "
          f"Tr(Gt)={np.trace(np.mean([two_body_gram(m, Cf1, Cf2, Wspin) for m in mem], axis=0)):.3f}")

# correctness gate: model GS rho2 Gram vs direct, one sector
mm = mach[4]
Hm = sum(0.2 * M for M in mm["op8"])
e, vv = np.linalg.eigh(Hm)
full = np.zeros(len(mm["b8"])); full[mm["s8"]] = vv[:, 0]
Gg = two_body_gram(full, mm["Ce1"], mm["Ce2"]).reshape(8, 8, 8, 8)
gate = max(abs(Gg[a, b, c, d] - two_body_direct(full, mm["b8"], mm["i8"], a, b, c, d))
           for (a, b, c, d) in [(0, 1, 0, 1), (0, 2, 1, 3), (4, 5, 4, 5)])
print(f"  CHECK model Gram vs direct = {gate:.1e}\n")


def model_obs(g, Nn):
    m = mach[Nn]
    Hm = sum(g[k] * m["op8"][k] for k in range(len(PHYS)))
    e, vv = np.linalg.eigh(Hm)
    gs = [vv[:, j] for j in range(len(e)) if abs(e[j] - e[0]) <= DEGTOL * max(1.0, abs(e[0]))]
    Gs = []
    for gm in gs:
        full = np.zeros(len(m["b8"])); full[m["s8"]] = gm
        Gs.append(two_body_gram(full, m["Ce1"], m["Ce2"]))
    return e[:KLOW], shape(np.mean(Gs, axis=0))


def resid(g):
    r = []
    for Nn, _, _ in SECTORS:
        Em, Gm = model_obs(g, Nn)
        Et, Gt = target[Nn]["E"], target[Nn]["G"]
        r.extend(W_E * ((Em - Em.mean()) - (Et - Et.mean())))
        r.extend(W_G * (Gm - Gt).ravel())
    return np.array(r)


# ---- multistart -----------------------------------------------------------------------
nstart = 32
lb = np.array([0.0] + [-3.0] * 11)     # physical: U>=0, others |g|<=3 (prevents the -80 blow-up)
ub = np.array([15.0] + [3.0] * 11)
# warm-started multistart: perturb a physical center so restarts land in the true basin (broad-random
# converged only 1/24 -- the landscape is rugged), then read the spread of the CONVERGED restarts.
center = np.array([5.5, 0.30, 0.30, -0.6, -0.9, 0.0, 0.0, 0.0, -2.0, 3.0, -0.1, 0.0])
pert = np.array([1.5, 0.20, 0.20, 0.5, 0.5, 0.3, 0.3, 0.25, 0.8, 0.8, 0.2, 0.2])
sols = []
for seed in range(nstart):
    rng = np.random.default_rng(1000 + seed)
    g0 = np.clip(center + rng.standard_normal(len(PHYS)) * pert, lb, ub)
    r = least_squares(resid, g0, method="trf", bounds=(lb, ub), max_nfev=6000)
    sols.append((float(np.linalg.norm(resid(r.x))), r.x))
sols.sort(key=lambda z: z[0])
best_cost, best_g = sols[0]
good = [g for c, g in sols if c <= 1.5 * best_cost]
G = np.array(good)
gstd = G.std(0)

# rank J at best fit
J = np.column_stack([(resid(best_g + 1e-5 * np.eye(len(PHYS))[k]) - resid(best_g - 1e-5 * np.eye(len(PHYS))[k])) / 2e-5
                     for k in range(len(PHYS))])
_, sv, Vt = np.linalg.svd(J, full_matrices=False)
rank = int(np.sum(sv > 1e-6 * sv[0]))

# residual breakdown at best
rb = resid(best_g)
print(f"best-fit total residual = {best_cost:.4f}   [{len(good)}/{nstart} restarts near best]")
print(f"fitted g (physical units):")
for i in np.argsort(-np.abs(best_g)):
    print(f"    {PHYS[i]:>4} = {best_g[i]:+.3f}  (restart-sd {gstd[i]:.3f})")

print(f"\nrank J = {rank}/{len(PHYS)}   (was 2/12 parent-GS, 5/12 doped-GS single-sector)")
print("singular values (rel): " + "  ".join(f"{s/sv[0]:.1e}" for s in sv))
print("flat directions (small-sv right singular vectors -- what stays unconstrained):")
for i in range(rank, len(PHYS)):
    vec = Vt[i]; ordv = np.argsort(-np.abs(vec))
    print(f"    null sv {sv[i]/sv[0]:.1e}: " + "  ".join(f"{PHYS[k]}={vec[k]:+.2f}" for k in ordv[:4]))

# t-X separation
tX = G[:, [IT, IX]]
if len(good) > 2:
    corr = float(np.corrcoef(tX[:, 0], tX[:, 1])[0, 1])
else:
    corr = float("nan")
JtX = J[:, [IT, IX]]
sv2 = np.linalg.svd(JtX, compute_uv=False)
print(f"\nt vs X separation:")
print(f"    fitted  t={best_g[IT]:+.3f} (sd {gstd[IT]:.3f})   X={best_g[IX]:+.3f} (sd {gstd[IX]:.3f})")
print(f"    restart corr(t,X) = {corr:+.2f}   ({'anti-correlated=confounded' if corr < -0.7 else 'independent' if abs(corr) < 0.5 else 'correlated'})")
print(f"    (t,X) Jacobian sub-block singular values = {sv2[0]:.2e}, {sv2[1]:.2e}  "
      f"ratio {sv2[1]/sv2[0]:.1e}  ({'BOTH constrained -> SEPARATE' if sv2[1] > 1e-3 * sv2[0] else 'one flat -> only t+X'})")
