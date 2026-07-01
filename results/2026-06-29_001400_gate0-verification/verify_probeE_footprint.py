"""Probe E follow-up: WHY does |M| stay ~0? Inspect the dark-state one-band footprints directly.

w_second_order builds W = sum_d E_d^2 |A_d><A_d| / (z - eps_d). Each A_d is the one-band projection
of dark state d; 'dark' means (A_d**2).sum() < ret_lo=0.1. If the dark footprints are ~0, the whole W
is ~0 in the one-band space no matter the energies. Here we measure max|A_d|, ||A_d||^2 for the dark
set, and the resulting raw ||W(z)||, across perturbations -- including aggressive U_p / V_pd / U_d
changes that should mix CT character into the low band.
"""
import numpy as np
import cuo_downfold.phase2_hunt as ph
import cuo_downfold.phase2_decompose as pdc
from cuo_downfold.phase2_hunt import zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold.gate0_pairvertex import split_manifold, w_second_order

assert ph.HS is pdc.HS
BASE = dict(ph.HS)


def footprint_report(tag):
    """Report dark-set one-band footprint magnitudes and the resulting raw ||W|| at mid-z for N=4."""
    N = 4
    W, _ = zr_wannier(ph.HS)
    w, A = project(N, spin_lift(W))
    s = split_manifold(w, A)
    ret = (A ** 2).sum(0)
    dark = s["dark"]
    foot = [float((A[:, d] ** 2).sum()) for d in dark]          # one-band weight of each dark state
    maxabs = [float(np.abs(A[:, d]).max()) for d in dark]
    z = 0.5 * s["ret_top"]
    Wz = w_second_order(w, A, dark, z)
    # also: max one-band weight among the UNASSIGNED band (the 0.1..0.5 grey zone), if any
    una = s["unassigned"]
    una_w = [float((A[:, j] ** 2).sum()) for j in una]
    print(f"[{tag}] HS={ph.HS}")
    print(f"   n_dark={len(dark)}  max dark footprint ||A_d||^2 = {max(foot) if foot else 0:.3e}  "
          f"sum dark footprint = {sum(foot):.3e}  max|A_d entry| = {max(maxabs) if maxabs else 0:.3e}")
    print(f"   n_unassigned={len(una)}  unassigned footprints (0.1-0.5 band) = "
          f"{np.array2string(np.array(una_w), precision=3) if una_w else '[]'}")
    print(f"   raw ||W(z=ret_top/2)||_2 = {np.linalg.norm(Wz,2):.3e}   ret_top={s['ret_top']:.3f}")
    print(f"   retained band size={len(s['retained'])}  ret_top(eps)={s['ret_top']:.3f}  "
          f"dark onset eps={min((s['eps'][j] for j in dark), default=float('inf')):.3f}")
    return max(foot) if foot else 0.0


def set_HS(**kw):
    ph.HS.clear(); ph.HS.update(BASE); ph.HS.update(kw)


print(f"numpy {np.__version__}\n" + "=" * 100)
# 1) baseline
set_HS(); footprint_report("baseline")
print("-" * 100)
# 2) extreme Delta-shrink + t_pd-grow
set_HS(Delta=0.6, t_pd=3.0); footprint_report("Delta=0.6,t_pd=3.0")
print("-" * 100)
# 3) Delta NEGATIVE (oxygen below Cu -> 'self-doped', CT states must come down)
set_HS(Delta=-2.0, t_pd=1.3); footprint_report("Delta=-2.0")
print("-" * 100)
# 4) kill U_p and V_pd (remove the interactions that push CT states up)
set_HS(Delta=1.0, t_pd=2.0, U_p=0.0, V_pd=0.0); footprint_report("Delta=1,t_pd=2,U_p=0,V_pd=0")
print("-" * 100)
# 5) kill U_d too (closest to non-interacting -> band picture, CT mixes strongly)
set_HS(Delta=0.5, t_pd=2.0, U_d=0.0, U_p=0.0, V_pd=0.0); footprint_report("Delta=0.5,t_pd=2,all U=0")
print("-" * 100)
# 6) very large t_pd, modest gap
set_HS(Delta=2.0, t_pd=5.0); footprint_report("Delta=2,t_pd=5.0")

ph.HS.clear(); ph.HS.update(BASE)
print("\nHS restored ->", ph.HS)
