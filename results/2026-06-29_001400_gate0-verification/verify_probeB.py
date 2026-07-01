"""Probe B -- selection rule vs construction bug at N=4 (M~1e-27 with full-rank bubble).

Reuses the audited gate0 module functions. Decomposes the dark-mediated vertex
M(z) = sum_d (w_d^2/(z-eps_d)) * u_d u_d^T  with u_d = P^T A_d, and inspects each u_d
to decide whether the dark states are genuinely orthogonal to the bond-pair channel
(real selection rule) or whether P / the overlaps are wrong by construction.
"""
import numpy as np

from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold.gate0_pairvertex import (
    BONDS, G_D, G_S, split_manifold, nm2_reference, pair_states, pair_sandwich,
    w_second_order, w_cross, classify,
)

np.set_printoptions(precision=4, suppress=False, linewidth=160)

N = 4
print(f"=== PROBE B at N={N} (numpy {np.__version__}) ===\n")

# --- engine state (exactly as gate0 builds it) ---
W, _ = zr_wannier(HS)
w, A = project(N, spin_lift(W))
s = split_manifold(w, A)
ref, nm2_w = nm2_reference(N)
P = pair_states(N, ref)

print(f"A shape (active-det x states) = {A.shape}")
print(f"split_manifold: n_retained={len(s['retained'])}, n_dark={len(s['dark'])}, "
      f"n_unassigned={len(s['unassigned'])}, ret_top={s['ret_top']:.4f}, gap={s['gap']:.4f}")
print(f"nm2 (N-2 ref) one-band weight = {nm2_w:.4f}\n")

# ===================================================================
# STEP 1 -- pair states real & nonzero?
# ===================================================================
print("--- STEP 1: pair states P (columns = Delta_b^dag |ref>) ---")
col_norms = np.linalg.norm(P, axis=0)
rankP = np.linalg.matrix_rank(P, tol=1e-9)
print(f"P shape = {P.shape}   (model-space dim x 4 bonds)")
for b, (bond, nrm) in enumerate(zip(BONDS, col_norms)):
    print(f"  bond {bond}: ||P[:,{b}]|| = {nrm:.6e}")
print(f"rank(P) = {rankP}")
chi0 = P.T @ P
print(f"chi0 = P^T P eigenvalues = {np.linalg.eigvalsh(chi0)}")
print(f"chi0 min eig = {np.linalg.eigvalsh(chi0).min():.6e}, rank(chi0) = {np.linalg.matrix_rank(chi0, tol=1e-9)}")
print(f"g_d . chi0 . g_d = {float(G_D @ chi0 @ G_D):.6e}")
print(f"g_s . chi0 . g_s = {float(G_S @ chi0 @ G_S):.6e}\n")

# ===================================================================
# STEP 2 -- dark set genuine low-one-band-weight CT states?
# ===================================================================
print("--- STEP 2: dark set (split_manifold) ---")
ret_all = (A ** 2).sum(0)
E0 = float(w[0])
print(f"dark indices = {s['dark']}")
for d in s['dark']:
    print(f"  state {d:3d}: one-band weight ret={ret_all[d]:.4e}  eps=E-E0={w[d]-E0:+.4f}")
print(f"sum of dark one-band weights = {sum(ret_all[d] for d in s['dark']):.4e}")
print(f"(for reference, retained weights: "
      f"{[round(float(ret_all[j]),3) for j in s['retained']][:8]}{'...' if len(s['retained'])>8 else ''})\n")

# ===================================================================
# STEP 3 -- decompose vertex into per-dark-state contributions
#   M(z) = sum_d (w_d^2/(z-eps_d)) u_d u_d^T,  u_d = P^T A_d (4-vector)
# ===================================================================
print("--- STEP 3: per-dark-state overlaps u_d = P^T A_d ---")
normP = np.linalg.norm(P)
print(f"||P||_F = {normP:.6e}")
u_norms = []
max_u = 0.0
for d in s['dark']:
    Ad = A[:, d]
    u_d = P.T @ Ad                      # 4-vector
    nu = np.linalg.norm(u_d)
    nAd = np.linalg.norm(Ad)
    u_norms.append(nu)
    max_u = max(max_u, nu)
    print(f"  dark {d:3d}: ||A_d||={nAd:.4e}  ||u_d=P^T A_d||={nu:.4e}  "
          f"rel(||u_d||/(||P||*||A_d||))={nu/(normP*nAd+1e-300):.4e}")
    print(f"            u_d = {u_d}")
print(f"\nmax ||u_d|| over dark states = {max_u:.6e}")

# Build M(z) from the decomposition at a representative z (below dark onset) and compare to gate0's w_second_order.
ztest = 0.5 * s['ret_top'] if s['ret_top'] > 0 else 0.0
M_engine, chi0_e = pair_sandwich(w_second_order(w, A, s['dark'], ztest), P)
M_decomp = np.zeros((4, 4))
for d in s['dark']:
    Ad = A[:, d]
    u_d = P.T @ Ad
    M_decomp += (w[d] ** 2) / (ztest - (w[d] - E0)) * np.outer(u_d, u_d)
M_decomp = 0.5 * (M_decomp + M_decomp.T)
print(f"\nAt z={ztest:.4f}:")
print(f"  ||M_engine (P^T w_second_order P)||_F = {np.linalg.norm(M_engine):.6e}")
print(f"  ||M_decomp (sum_d u_d u_d^T)||_F     = {np.linalg.norm(M_decomp):.6e}")
print(f"  ||M_engine - M_decomp||_F            = {np.linalg.norm(M_engine - M_decomp):.6e}  (should be ~0: same algebra)")
print(f"  M_engine =\n{M_engine}")

# ===================================================================
# STEP 4 -- Lowdin cross-check (w_cross)
# ===================================================================
print("\n--- STEP 4: Lowdin-orthogonalized cross-check (w_cross) ---")
M_cross, _ = pair_sandwich(w_cross(w, A, s['retained'], s['dark'], ztest), P)
print(f"  ||M_cross||_F = {np.linalg.norm(M_cross):.6e}")
print(f"  M_cross =\n{M_cross}")

# ===================================================================
# WHY zero? Diagnose: is A_d identically ~0 on the determinants P populates?
#   P[:,b] is supported on the C(8,N) active determinants populated by Delta_b^dag|ref>.
#   A_d is the dark exact state's coefficients on those SAME active determinants.
#   u_d = P^T A_d sums A_d over P's support. Check the support overlap directly.
# ===================================================================
print("\n--- WHY: support analysis (A_d on P's active determinants) ---")
supp_P = np.where(np.linalg.norm(P, axis=1) > 1e-9)[0]   # active dets touched by ANY bond-pair state
print(f"# active determinants populated by P (any bond) = {len(supp_P)} of {A.shape[0]}")
# For each dark state, how much of A_d lives on supp_P, and is it sign-cancelling vs structurally zero?
for d in s['dark'][:6]:
    Ad = A[:, d]
    on = Ad[supp_P]
    print(f"  dark {d:3d}: ||A_d on supp(P)||={np.linalg.norm(on):.4e}  "
          f"max|A_d on supp(P)|={np.max(np.abs(on)) if len(on) else 0:.4e}  "
          f"(full ||A_d||={np.linalg.norm(Ad):.4e})")

# Decisive: is u_d zero because A_d vanishes on supp(P) (structural orthogonality of the
# (N-2)->N determinants P populates), or because P itself is degenerate/zero?
print("\n--- DECISIVE per-bond breakdown of one dark state ---")
d0 = s['dark'][int(np.argmax(u_norms))] if u_norms else s['dark'][0]
Ad0 = A[:, d0]
print(f"using dark state {d0} (largest ||u_d||={max(u_norms) if u_norms else 0:.4e})")
for b, bond in enumerate(BONDS):
    pb = P[:, b]
    ov = float(pb @ Ad0)
    print(f"  <P_bond{bond} | A_dark{d0}> = {ov:+.6e}   (||P_bond||={np.linalg.norm(pb):.4e})")
