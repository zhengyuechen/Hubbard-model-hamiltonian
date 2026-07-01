"""Gate 0 driver: one gate0(N) call per filling, full per-z trajectory + bubble diagnostics."""
import numpy as np
np.set_printoptions(precision=4, suppress=True)
from cuo_downfold import gate0_pairvertex as g0

L = ["GATE 0 — dark-mediated dynamical d-wave pairing read (Cu4O12 @ HS), GS-weighted sandwich, z in [0,ret_top]",
     "=" * 100]
for N, lab in ((4, "parent"), (5, "doped")):
    r = g0.gate0(N)
    L += [
        f"\n--- N={N} ({lab}): #ret={r['n_retained']} #dark={r['n_dark']} #unassigned={r['n_unassigned']} ---",
        f"ret_top={r['ret_top']:.4f}  gap={r['gap']:.4f}  dropped_wt={r['dropped_weight']:.4f}  nm2_wt={r['nm2_weight']:.4f}",
        f"min_eig(chi0)={r['min_eig_chi0']:.4e}  gram_min_eig={r['gram_min_eig']:.4e}",
        f"chi0 eigvals = {r['chi0_eigvals']}   g_d.chi0.g_d = {r['gd_norm']:.4f}   g_s.chi0.g_s = {r['gs_norm']:.4f}",
        f"{'z':>9} {'sym':>6} {'Dtilde':>10} {'gf_agree':>9}",
    ]
    for i in range(len(r['zgrid'])):
        L.append(f"{r['zgrid'][i]:9.4f} {r['symmetry'][i]:>6} {r['Dtilde'][i]:+10.4f} {str(r['gf_agree'][i]):>9}")
    L.append(f"VERDICT (bubble metric) = {r['verdict']}   |   identity-metric would say = {r['verdict_identity']}")
text = "\n".join(L)
print(text)
