"""Probe E final positive control (INDEPENDENT cross-check of the sandwich machinery).

We found: even with a LARGE dark footprint (Delta=-2 -> raw ||W||~11), the pair sandwich P^T W P ~1e-16.
That implies range(P) (the 4 bond-pair states) is ~orthogonal to where the dark weight lives. To prove
the sandwich code itself is NOT dead, replace P with (a) random vectors in the same N-particle model
space, and (b) a basis built from W's own leading eigenvectors. If P^T W P is O(||W||) for those but
~0 for the physical bond-pair P, the zero is a property of the PHYSICAL pair channel, not a code bug.

This intentionally departs from the audited spec (it is the explicit independent cross-check the brief
permits), so it does NOT reuse pair_states for the control vectors.
"""
import numpy as np
import cuo_downfold.phase2_hunt as ph
import cuo_downfold.phase2_decompose as pdc
from cuo_downfold.phase2_hunt import zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold.gate0_pairvertex import (
    split_manifold, pair_states, nm2_reference, w_second_order,
)

assert ph.HS is pdc.HS
BASE = dict(ph.HS)
rng = np.random.default_rng(0)


def control(Delta):
    """Compare physical bond-pair sandwich vs random/eigen sandwiches of the SAME W at given Delta."""
    ph.HS.clear(); ph.HS.update(BASE); ph.HS.update(Delta=Delta)
    N = 4
    W, _ = zr_wannier(ph.HS)
    w, A = project(N, spin_lift(W))
    s = split_manifold(w, A)
    ref, _ = nm2_reference(N)
    P = pair_states(N, ref)                       # physical bond-pair states (audited)
    Mdim = A.shape[0]
    onset = min((s["eps"][d] for d in s["dark"]), default=float("inf"))
    z = min(0.5 * s["ret_top"], onset - 0.5) if onset < s["ret_top"] else 0.5 * s["ret_top"]
    Wz = w_second_order(w, A, s["dark"], z)
    rawnorm = float(np.linalg.norm(Wz, 2))

    # control 1: 4 random orthonormal vectors in the model space
    R = rng.standard_normal((Mdim, 4)); R, _ = np.linalg.qr(R)
    M_rand = float(np.linalg.norm(R.T @ Wz @ R, 2))
    # control 2: top-4 eigenvectors of W (the directions W actually lives in)
    ev, U = np.linalg.eigh(Wz)
    top = U[:, np.argsort(np.abs(ev))[-4:]]
    M_eig = float(np.linalg.norm(top.T @ Wz @ top, 2))
    # physical bond-pair sandwich
    M_phys = float(np.linalg.norm(P.T @ Wz @ P, 2))
    # how much of W's top eigenvector lives in range(P)?
    Pn, _ = np.linalg.qr(P)
    v1 = U[:, int(np.argmax(np.abs(ev)))]
    frac_in_P = float(np.linalg.norm(Pn @ (Pn.T @ v1)))   # ||proj_P v1|| (v1 unit)

    print(f"Delta={Delta:+.1f}: raw||W||={rawnorm:.3e}  dark_foot={sum(float((A[:,d]**2).sum()) for d in s['dark']):.3e}")
    print(f"   ||P_phys^T W P_phys|| = {M_phys:.3e}   (physical bond-pair channel)")
    print(f"   ||R_rand^T W R_rand|| = {M_rand:.3e}   (random 4-dim sandwich, same W)")
    print(f"   ||V_top^T W V_top||   = {M_eig:.3e}   (W's own top-4 eigvecs)")
    print(f"   ||proj_range(P) of W's top eigenvector|| = {frac_in_P:.3e}  (1=in channel, 0=orthogonal)\n")


print(f"numpy {np.__version__}\n" + "=" * 90)
for D in (3.6, -2.0, -3.0):
    control(D)
ph.HS.clear(); ph.HS.update(BASE)
print("HS restored ->", ph.HS)
