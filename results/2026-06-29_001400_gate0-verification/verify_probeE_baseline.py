"""Probe E preflight: confirm HS dict identity across modules, numpy version, and reproduce baseline."""
import numpy as np
import cuo_downfold.phase2_hunt as ph
import cuo_downfold.phase2_decompose as pd
from cuo_downfold.gate0_pairvertex import gate0

print("numpy version:", np.__version__)
print("phase2_hunt.HS is phase2_decompose.HS ->", ph.HS is pd.HS)
print("HS =", ph.HS)

for N, lab in ((4, "parent"), (5, "doped")):
    r = gate0(N)
    print(f"\nN={N} ({lab}): verdict={r['verdict']}")
    print(f"  chi0_eigvals = {np.array2string(r['chi0_eigvals'], precision=4)}")
    print(f"  min_eig_chi0 = {r['min_eig_chi0']:.3e}")
    print(f"  gd_norm (g_d.chi0.g_d) = {r['gd_norm']:.3e}   gs_norm = {r['gs_norm']:.3e}")
    print(f"  n_retained={r['n_retained']} n_dark={r['n_dark']} n_unassigned={r['n_unassigned']}")
    print(f"  ret_top={r['ret_top']:.4f} gap={r['gap']:.4f} nm2_weight={r['nm2_weight']:.4f}")
    # leading |eigenvalue| of M = P^T W P over the z-grid: recompute at a representative z
