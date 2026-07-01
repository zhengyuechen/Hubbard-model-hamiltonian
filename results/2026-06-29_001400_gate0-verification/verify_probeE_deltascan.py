"""Probe E positive control: scan Delta from physical (+3.6) through 0 to negative (band-inverted).

As Delta -> negative, oxygen drops below Cu; the 'dark' CT states acquire genuine one-band footprint
and SHOULD make |M| grow nonzero. This is the sensitivity proof: if |M| turns on smoothly exactly
when dark states acquire one-band weight, the physical-regime M~0 is a genuine decoupling null, not a
dead instrument or a hard structural zero. Full audited classify() pipeline on N=4.
"""
import numpy as np
import cuo_downfold.phase2_hunt as ph
import cuo_downfold.phase2_decompose as pdc
from cuo_downfold.phase2_hunt import zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold.gate0_pairvertex import (
    split_manifold, pair_states, nm2_reference, w_second_order,
    pair_sandwich, classify, G_D, G_S,
)

assert ph.HS is pdc.HS
BASE = dict(ph.HS)


def read_N4(n_z=21):
    """Full audited N=4 read on current HS; return peak |M| (gen-eig & raw norm), |Dt|, overlaps, footprint."""
    N = 4
    W, _ = zr_wannier(ph.HS)
    w, A = project(N, spin_lift(W))
    s = split_manifold(w, A)
    ref, nm2_w = nm2_reference(N)
    P = pair_states(N, ref)
    dark_foot = sum(float((A[:, d] ** 2).sum()) for d in s["dark"])
    zgrid = np.linspace(0.0, s["ret_top"], n_z)
    best = dict(lam=0.0, norm=0.0, Dt=0.0, d=0.0, sderp=0.0, sym="-", z=0.0)
    for z in zgrid:
        Wz = w_second_order(w, A, s["dark"], z)
        Mmat, chi0 = pair_sandwich(Wz, P)
        c = classify(Mmat, chi0)
        if abs(c["lam_lead"]) > abs(best["lam"]):
            best = dict(lam=c["lam_lead"], norm=float(np.linalg.norm(Mmat, 2)),
                        Dt=c["Dtilde"], d=c["d_overlap"], sderp=c["s_overlap"],
                        sym=c["symmetry"], z=float(z))
    return s, dark_foot, nm2_w, best


def set_HS(**kw):
    ph.HS.clear(); ph.HS.update(BASE); ph.HS.update(kw)


deltas = [3.6, 2.0, 1.0, 0.0, -1.0, -2.0, -3.0]
print(f"numpy {np.__version__}   (t_pd fixed at base 1.3)\n" + "=" * 120)
print(f"{'Delta':>6} {'n_dark':>6} {'dark_foot':>11} {'gap':>7} {'|M|_genеig_pk':>14} "
      f"{'|M|_norm_pk':>12} {'|Dt|_pk':>8} {'d_ov':>6} {'s_ov':>6} {'sym':>6}")
print("-" * 120)
for D in deltas:
    set_HS(Delta=D)
    s, foot, nm2_w, b = read_N4()
    print(f"{D:>6.1f} {len(s['dark']):>6d} {foot:>11.3e} {s['gap']:>7.3f} "
          f"{abs(b['lam']):>14.3e} {b['norm']:>12.3e} {abs(b['Dt']):>8.3f} "
          f"{b['d']:>6.3f} {b['sderp']:>6.3f} {b['sym']:>6}")
print("=" * 120)
print("\nReading: |M| should sit at machine-zero while dark_foot ~1e-25 (Delta>~0), then turn on")
print("smoothly as dark_foot grows (Delta crossing toward/below 0). That is the positive control.")

ph.HS.clear(); ph.HS.update(BASE)
print("\nHS restored ->", ph.HS)
