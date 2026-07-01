#!/usr/bin/env python3
"""ZR-1a long pass, parent N=4: two-body RDM distortion + DMD multistart (identifiability).

Objects (all on the 8 effective ZR spin-orbitals):
  Gamma_full  : true two-body RDM of the full Cu4O12 GS (via effective two-hole-removal Gram).
  Gamma_P     : two-body RDM of the normalized projected state P_W|GS>/sqrt(ret).
  Gamma_model : two-body RDM of the GROUND STATE of a fitted extended-Hubbard model sum g_k O_k.
Outputs: D2_projection = ||Gamma_full-Gamma_P||/||Gamma_full||  (shape, trace-normalized),
         D2_model      = min over multistart of ||Gamma_full-Gamma_model||/||Gamma_full||,
         Var_restart(g_k) across restarts that reach a good fit (identifiability).

DMD note: the GS of sum g_k O_k depends only on the DIRECTION of g (H and lambda*H share a GS),
so g is fit on the unit sphere and reported sign-aligned; restart spread = identifiability.

Interpretation discipline:
  * D2_model ~ 0 means NO EVIDENCE for a missing operator in THIS (parent GS) two-body RDM. It does
    NOT prove the operator family is complete in general (other sectors/observables can still break it).
  * D2_model and D2_projection are two separate distances to Gamma_full; their difference is NOT an
    additive "operator-family error" -- the fitted model can be incidentally closer to Gamma_full than
    the projected state is. Report both; do not subtract them.
Run: PYTHONPATH=src python <this file>
"""
import itertools
import sys
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import least_squares

from cuo_downfold.models.clusters import build_cu4o12, make_basis
from cuo_downfold.phase2_decompose import op4, PHYS, _apply_ops
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift

N = int(sys.argv[1]) if len(sys.argv) > 1 else 4   # 4 = parent, 5 = doped


def popcount64(x):
    x = x.astype(np.uint64)
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


def ann_mat(p, basis_from, index_to):
    """Sparse c_p : span(basis_from, M holes) -> span(basis_to, M-1 holes). JW sign = parity below p."""
    bf = np.asarray(basis_from, dtype=np.uint64)
    has = ((bf >> np.uint64(p)) & np.uint64(1)) == 1
    cols = np.where(has)[0]
    src = bf[cols]
    tgt = (src & ~np.uint64(1 << p))
    sign = 1 - 2 * (popcount64(src & np.uint64((1 << p) - 1)) & np.uint64(1)).astype(np.int64)
    rows = np.fromiter((index_to[int(t)] for t in tgt), dtype=np.int64, count=len(tgt))
    return sp.csr_matrix((sign, (rows, cols)), shape=(len(index_to), len(basis_from)))


def two_body_gram(psi_or_mat, ann1, ann2, weights=None):
    """Gamma[ (a*n+b),(c*n+d) ] = <xi_ab|xi_cd>, xi_ab = A_b A_a |psi>.

    ann1[k], ann2[k] are the elementary annihilation maps at the two levels. If `weights` (n_modes x n_eff)
    is given, effective mode a = sum_m weights[m,a] * elementary m (the ZR orbital); else identity (a=k).
    """
    if weights is None:
        n_eff = len(ann1)
        psi1 = [ann1[a] @ psi_or_mat for a in range(n_eff)]
        xis = []
        for a in range(n_eff):
            for b in range(n_eff):
                xis.append(ann2[b] @ psi1[a])
    else:
        n_mode, n_eff = weights.shape
        c1 = [ann1[m] @ psi_or_mat for m in range(n_mode)]          # c_m |Psi>
        psi1 = [sum(weights[m, a] * c1[m] for m in range(n_mode)) for a in range(n_eff)]  # a_a|Psi>
        xis = []
        for a in range(n_eff):
            c2 = [ann2[m] @ psi1[a] for m in range(n_mode)]
            for b in range(n_eff):
                xis.append(sum(weights[m, b] * c2[m] for m in range(n_mode)))
    Xi = np.column_stack([np.asarray(x).ravel() for x in xis])       # (dim_{-2}, n_eff^2)
    return Xi.T @ Xi


def two_body_direct(psi, basis8, index8, a, b, c, d):
    """<psi| a_a^dag a_b^dag a_d a_c |psi> by direct fermion-string application (validation only)."""
    ops = [("cre", a), ("cre", b), ("ann", d), ("ann", c)]
    acc = 0.0
    for j, s in enumerate(basis8):
        ns, sg = _apply_ops(s, ops)
        if ns is not None and ns in index8:
            acc += psi[j] * sg * psi[index8[ns]]
    return acc


def one_body_from_two(G2, n_eff, Npart):
    """Contract the two-body RDM to the one-body RDM: rho1[b,d] = 1/(N-1) sum_a G2[ab,ad]."""
    G = G2.reshape(n_eff, n_eff, n_eff, n_eff)
    return np.einsum("abad->bd", G) / (Npart - 1)


def shape(x):
    return x / np.trace(x) if np.ndim(x) == 2 else x / x.reshape(int(x.shape[0]**0.5), -1).trace()


def frob(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(a))


# ---- build spaces & the fixed objects -------------------------------------------------
W, smin = zr_wannier(HS)
Wspin = spin_lift(W)                                   # 32 x 8
b32N, i32N = make_basis(32, N)
b32a, i32a = make_basis(32, N - 1)
b32b, i32b = make_basis(32, N - 2)
b8N, i8N = make_basis(8, N)
b8a, i8a = make_basis(8, N - 1)
b8b, i8b = make_basis(8, N - 2)

H, _ = build_cu4o12(N, HS)
w, v = eigsh(H, k=6, which="SA", maxiter=80000, tol=1e-10, ncv=min(40, H.shape[0] - 1))
o = np.argsort(w); w, v = w[o], v[:, o]
Psi = v[:, 0]
gap = float(w[1] - w[0])

# annihilation maps
Cfull1 = [ann_mat(m, b32N, i32b if False else i32a) for m in range(32)]   # 32-space: N -> N-1
Cfull2 = [ann_mat(m, b32a, i32b) for m in range(32)]                      # 32-space: N-1 -> N-2
Ceff1 = [ann_mat(a, b8N, i8a) for a in range(8)]                          # 8-space: N -> N-1
Ceff2 = [ann_mat(a, b8a, i8b) for a in range(8)]                          # 8-space: N-1 -> N-2

# Gamma_full (true correlations among the 8 effective orbitals)
G_full = two_body_gram(Psi, Cfull1, Cfull2, weights=Wspin)

# projected state amplitudes -> Gamma_P
keep = np.where(np.abs(Psi) > 1e-9)[0]
occ = np.array([[m for m in range(32) if (b32N[k] >> m) & 1] for k in keep])
amps = Psi[keep]
active = [list(c) for c in itertools.combinations(range(8), N)]
A0 = np.array([float(np.sum(np.linalg.det(Wspin[np.ix_(range(32), acc)][occ]) * amps)) for acc in active])
ret = float(A0 @ A0)
psiP = A0 / np.sqrt(ret)                                # in b8N ordering (== active ordering)
G_P = two_body_gram(psiP, Ceff1, Ceff2)

# ---- correctness gates ----------------------------------------------------------------
print(f"ZR-1a DMD pass, N={N} ({'parent' if N == 4 else 'doped' if N == 5 else 'sector'}) "
      f"(Cu4O12, ZR orbital, HS)")
print(f"  GS gap={gap:.4f} (non-degenerate)   retention={ret:.4f}")
trP = float(np.trace(G_P)); trF = float(np.trace(G_full))
print(f"  CHECK Tr(Gamma_P)={trP:.5f} (want N(N-1)={N*(N-1)})   Tr(Gamma_full)={trF:.5f} (<= that; leakage)")
# direct spot-checks of the small-space two-body Gram vs explicit fermion strings
G_P_t = G_P.reshape(8, 8, 8, 8)
mism = max(abs(G_P_t[a, b, c, d] - two_body_direct(psiP, b8N, i8N, a, b, c, d))
           for (a, b, c, d) in [(0, 1, 0, 1), (0, 2, 1, 3), (2, 3, 2, 3), (0, 5, 4, 1)])
print(f"  CHECK max |Gram - direct| (Gamma_P spot) = {mism:.2e}")
rho1_fromG = one_body_from_two(G_P, 8, N)
print(f"  CHECK ||contract(Gamma_P)->rho1||: Tr={np.trace(rho1_fromG):.5f} (want N={N})")
asymF = float(np.linalg.norm(G_full - G_full.T))
print(f"  CHECK ||Gamma_full - Gamma_full^T|| = {asymF:.2e}")

# ---- distortion (projection) ----------------------------------------------------------
D2_proj_shape = frob(shape(G_full), shape(G_P))
D2_proj_raw = frob(G_full, G_P)
print(f"\n  D2_projection (shape) = {D2_proj_shape*100:.2f}%    (raw {D2_proj_raw*100:.2f}%)")

# ---- DMD multistart -------------------------------------------------------------------
opmats = [op4(N, k) for k in PHYS]                      # 8-space operator matrices
n_op = len(PHYS)
target_hat = shape(G_full)


def model_gamma(ghat):
    Hm = sum(gk * Mk for gk, Mk in zip(ghat, opmats))
    e, vv = np.linalg.eigh(Hm)
    gs = vv[:, 0]
    return two_body_gram(gs, Ceff1, Ceff2)


def resid(g):
    n = np.linalg.norm(g)
    ghat = g / (n if n > 1e-12 else 1.0)
    Gm = model_gamma(ghat)
    return (shape(Gm) - target_hat).ravel()


nstart = 48
sols = []
for seed in range(nstart):
    rng = np.random.default_rng(seed)
    g0 = rng.standard_normal(n_op)
    g0 /= np.linalg.norm(g0)
    r = least_squares(resid, g0, method="lm", max_nfev=4000)
    ghat = r.x / np.linalg.norm(r.x)
    cost = float(np.linalg.norm(resid(r.x)))
    sols.append((cost, ghat))

sols.sort(key=lambda t: t[0])
best_cost, best_g = sols[0]
D2_model = best_cost / np.linalg.norm(target_hat)
# keep restarts within 1.5x of best cost; sign-align to best
good = [(c, g if (g @ best_g) >= 0 else -g) for c, g in sols if c <= 1.5 * best_cost]
G = np.array([g for _, g in good])
gmean, gstd = G.mean(0), G.std(0)

print(f"\n  D2_model (shape, best of {nstart} starts) = {D2_model*100:.2f}%   "
      f"[{len(good)}/{nstart} restarts converged near best]")
print(f"  (D2_model and D2_projection are separate distances to Gamma_full; not additive -- the fitted")
print(f"   model can be incidentally closer than the projected state. Reporting both, not their diff.)")
print("\n  fitted couplings (unit-norm direction; mean +/- restart-std; |mean| sorted):")
order = np.argsort(-np.abs(gmean))
for idx in order:
    flag = "  <-- UNSTABLE" if gstd[idx] > 0.15 * max(np.abs(gmean).max(), 1e-9) else ""
    print(f"    {PHYS[idx]:>4}: {gmean[idx]:+.3f} +/- {gstd[idx]:.3f}{flag}")
print(f"\n  max restart-std over couplings = {gstd.max():.3f}  "
      f"({'IDENTIFIABLE' if gstd.max() < 0.05 else 'NON-IDENTIFIABLE directions present'})")

# principled identifiability: SVD of the sensitivity Jacobian dResid/dg at the best fit.
# Rank = how many coupling directions the two-body RDM constrains; the top RIGHT singular vectors
# name WHICH coupling combinations are the sensitive ones.
eps = 1e-5
J = np.column_stack([(resid(best_g + eps * np.eye(n_op)[k]) - resid(best_g - eps * np.eye(n_op)[k])) / (2 * eps)
                     for k in range(n_op)])
_, sv, Vt = np.linalg.svd(J, full_matrices=False)
rank = int(np.sum(sv > 1e-6 * sv[0]))
print(f"  Jacobian d(Gamma_model)/dg at best fit: numerical rank = {rank}/{n_op}  "
      f"(=> {n_op - rank} coupling direction(s) unconstrained by the two-body RDM)")
print(f"    singular values (relative): " + "  ".join(f"{s/sv[0]:.1e}" for s in sv))
print("  sensitive coupling directions (right singular vectors; which couplings the RDM actually sees):")
for i in range(max(rank, 2)):
    vec = Vt[i]
    ordv = np.argsort(-np.abs(vec))
    top = "  ".join(f"{PHYS[k]}={vec[k]:+.2f}" for k in ordv[:5])
    print(f"    dir {i+1} (rel sv {sv[i]/sv[0]:.1e}):  {top}")
