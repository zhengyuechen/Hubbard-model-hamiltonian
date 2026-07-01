"""Probe E sanity: at Delta=-2 the raw ||W|| ~ 11 but |M|=||P^T W P|| ~ 1e-15. Where does W go?

Decompose: is the large dark footprint living in a subspace orthogonal to the pair-projector P, or is
the resolvent denominator (z - eps_d) crossing a pole on the grid and cancelling? Evaluate at a SINGLE
pole-free z below the dark onset and report ||W||, ||P^T W P||, and the projection of the dark footprint
onto range(P). This tells us whether the sandwich (not the footprint) is the bottleneck.
"""
import numpy as np
import cuo_downfold.phase2_hunt as ph
import cuo_downfold.phase2_decompose as pdc
from cuo_downfold.phase2_hunt import zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold.gate0_pairvertex import (
    split_manifold, pair_states, nm2_reference, w_second_order, pair_sandwich, classify,
)

assert ph.HS is pdc.HS
BASE = dict(ph.HS)


def probe(Delta):
    """At given Delta: report raw ||W||, sandwiched ||P^T W P||, and how much of W's range P captures."""
    ph.HS.clear(); ph.HS.update(BASE); ph.HS.update(Delta=Delta)
    N = 4
    W, _ = zr_wannier(ph.HS)
    w, A = project(N, spin_lift(W))
    s = split_manifold(w, A)
    ref, nm2_w = nm2_reference(N)
    P = pair_states(N, ref)
    E0 = float(w[0])
    dark_eps = sorted(s["eps"][d] for d in s["dark"])
    onset = dark_eps[0] if dark_eps else float("inf")
    # pole-free z strictly below the lowest dark eps (resolvent 1/(z-eps_d) finite, eps_d-E0>0 here since
    # dark states are above E0; pick z just below ret_top but clear of onset if onset<ret_top)
    z = min(0.5 * s["ret_top"], onset - 0.5) if onset < s["ret_top"] else 0.5 * s["ret_top"]
    Wz = w_second_order(w, A, s["dark"], z)
    Mmat, chi0 = pair_sandwich(Wz, P)
    # fraction of W's action captured by P: ||P^T W P|| / (||W|| * ||P||^2-ish). Use normalized projector.
    Pn, _ = np.linalg.qr(P)                       # orthonormal basis of range(P)
    Wproj = Pn.T @ Wz @ Pn
    rawnorm = float(np.linalg.norm(Wz, 2))
    print(f"Delta={Delta:+.1f}: dark_onset(eps)={onset:.3f} ret_top={s['ret_top']:.3f} z={z:.3f}")
    print(f"   dark_foot=sum||A_d||^2={sum(float((A[:,d]**2).sum()) for d in s['dark']):.3e}")
    print(f"   raw ||W(z)||_2 = {rawnorm:.3e}")
    print(f"   ||P^T W P||_2 (pair sandwich, raw P) = {float(np.linalg.norm(Mmat,2)):.3e}")
    print(f"   ||Pn^T W Pn||_2 (orthonormal range(P)) = {float(np.linalg.norm(Wproj,2)):.3e}")
    print(f"   => fraction of ||W|| seen in range(P): {float(np.linalg.norm(Wproj,2))/rawnorm if rawnorm>0 else 0:.3e}")
    c = classify(Mmat, chi0)
    print(f"   classify: |lam_lead|={abs(c['lam_lead']):.3e} d_ov={c['d_overlap']:.3f} "
          f"s_ov={c['s_overlap']:.3f} sym={c['symmetry']}\n")


print(f"numpy {np.__version__}\n" + "=" * 90)
for D in (3.6, 0.0, -2.0, -3.0):
    probe(D)
ph.HS.clear(); ph.HS.update(BASE)
print("HS restored ->", ph.HS)
