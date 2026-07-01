"""Probe B, part 2 -- pin down WHY u_d is tiny: is it inherited from ||A_d||~0
(dark states are projection-of-out-of-space => vertex is a deleted-channel zero),
or an extra selection-rule suppression on top of that?

Also: confirm the construction is sound by showing the dark states ARE genuine
high-energy CT eigenvectors (real, normalized in the FULL Hilbert space) whose
ONE-BAND projection A_d is ~0 -- i.e. M~0 is the *intended* 'dark' content, the
thing Gate 0 is supposed to restore, and it restores ~nothing here.
"""
import itertools
import numpy as np
from math import comb

from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold.models import clusters
from cuo_downfold.gate0_pairvertex import (
    BONDS, G_D, split_manifold, nm2_reference, pair_states,
)

np.set_printoptions(precision=4, suppress=False, linewidth=160)
N = 4
print(f"=== PROBE B part 2 at N={N} (numpy {np.__version__}) ===\n")

W, _ = zr_wannier(HS)
Wspin = spin_lift(W)
w, A = project(N, Wspin)
s = split_manifold(w, A)

# Re-run the SAME diagonalization project() used, but keep the full eigenvectors v,
# so we can confirm the dark states are genuine normalized eigenvectors whose
# ONE-BAND projection (=A column) is ~0.
from scipy.sparse.linalg import eigsh
Mdim = comb(8, N)
H, basis = clusters.build_cu4o12(N, HS)
ncv = min(2 * Mdim + 10, H.shape[0] - 1)
wv, v = eigsh(H, k=Mdim, which="SA", maxiter=80000, tol=1e-9, ncv=ncv)
o = np.argsort(wv); wv, v = wv[o], v[:, o]
print(f"H dim = {H.shape[0]} (full N={N} Hilbert space); kept {Mdim} lowest exact states")
print(f"eigvec norms (should all be 1): min={np.linalg.norm(v,axis=0).min():.6f} "
      f"max={np.linalg.norm(v,axis=0).max():.6f}")

# Compare retained vs dark: full-space norm =1 for BOTH, but one-band projection differs.
print("\nstate |  E-E0   | ||v||_full | one-band ||A_col|| | retained?")
E0 = wv[0]
for j in list(s['retained'][:3]) + s['dark']:
    tag = "RET" if j in s['retained'] else "DARK"
    print(f" {j:4d} | {wv[j]-E0:+7.4f} |  {np.linalg.norm(v[:,j]):.4f}    |   "
          f"{np.linalg.norm(A[:,j]):.4e}    | {tag}")

print("""
INTERPRETATION KEY:
  A[:,j] = D^T v[:,j]  where D columns are the one-band ZR Slater determinants.
  ||A[:,j]|| is the overlap-weight of exact state j with the 8-mode one-band space.
  For DARK states ||A_d|| ~ 1e-12..1e-15  =>  these exact eigenvectors live almost
  ENTIRELY outside the one-band model space (they are explicit-oxygen CT excitations).
  Hence u_d = P^T A_d is tiny because A_d itself ~ 0, NOT because of an extra
  bond-pair selection rule.
""")

# Quantify: is u_d suppressed BEYOND the ||A_d|| smallness?
# Compare ||u_d||/||A_d|| (the 'directional' overlap with the pair channel, scale-free)
# against the same ratio for a RANDOM 4-pair-projection of a unit vector on supp(P).
P = pair_states(N, *(nm2_reference(N)[:1]))  # P[:,b]
ref, _ = nm2_reference(N)
P = pair_states(N, ref)
Pn = P / np.linalg.norm(P, axis=0)  # unit bond-pair directions
print("Scale-free directional overlap of each dark state with the pair channel:")
print("  cos_d = ||Pn^T (A_d/||A_d||)||  (1=fully in pair channel, 0=orthogonal)")
cosvals = []
for d in s['dark']:
    Ad = A[:, d]
    ad = Ad / (np.linalg.norm(Ad) + 1e-300)
    cos_d = np.linalg.norm(Pn.T @ ad)
    cosvals.append(cos_d)
    print(f"  dark {d:3d}: cos_d = {cos_d:.4f}")
print(f"\nmean cos_d (dark) = {np.mean(cosvals):.4f}")

# Baseline: random unit vectors supported on the SAME active-det space, same projection.
rng = np.random.default_rng(0)
randcos = []
for _ in range(2000):
    r = rng.standard_normal(A.shape[0]); r /= np.linalg.norm(r)
    randcos.append(np.linalg.norm(Pn.T @ r))
print(f"random-vector baseline cos: mean={np.mean(randcos):.4f}  "
      f"5-95 pct=[{np.percentile(randcos,5):.4f},{np.percentile(randcos,95):.4f}]")
print("""
=> If mean cos_d is COMPARABLE to the random baseline, the dark states are NOT
   anomalously orthogonal to the pair channel: their directional overlap is generic.
   The vertex M~1e-27 is then driven ENTIRELY by ||A_d||~0 (deleted/out-of-space
   content), i.e. a genuine 'the dark block carries ~no one-band pair weight' result,
   NOT a construction bug and NOT a special d-channel selection rule.
""")
