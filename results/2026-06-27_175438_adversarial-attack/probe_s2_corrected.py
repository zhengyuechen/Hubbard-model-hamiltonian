"""Corrected <S^2>: use S^2 = ||S_-|psi>||^2 + Sz^2 - Sz  (since S_+S_- = S^2 - Sz^2 + Sz)."""
import sys
import numpy as np
sys.path.insert(0, "src")
from cuo_downfold.models import clusters
from cuo_downfold.analysis import orbital_diagnostic as od

CU = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3, "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}
DL = dict(ed=0.0, eL=3.0, tpd=1.3, tLL=0.55, tdL_inter=0.35, Ud=8.0, UL=4.0, VdL=1.2)


def s2_of_gs(builder, N, n_spin):
    e0, n_up, psi, gap = od.ground_state_fixed_sz(builder, N, n_spin)
    nsp = n_spin // 2
    Sz = 0.5 * (n_up - (N - n_up))
    out = {}
    for s, amp in psi.items():
        if abs(amp) < 1e-15:
            continue
        for p in range(nsp):
            up, dn = 2 * p, 2 * p + 1
            if not ((s >> up) & 1):
                continue
            sgn_a = -1 if (int(s & ((1 << up) - 1)).bit_count() % 2) else 1
            s_a = s & ~(1 << up)
            if (s_a >> dn) & 1:
                continue
            sgn_c = -1 if (int(s_a & ((1 << dn) - 1)).bit_count() % 2) else 1
            s_new = s_a | (1 << dn)
            out[s_new] = out.get(s_new, 0.0) + amp * sgn_a * sgn_c
    norm_Sm = sum(v * v for v in out.values())
    s2 = norm_Sm + Sz * Sz - Sz           # corrected sign
    return s2, Sz, e0, gap


MODELS = {
    "Cu2O7 explicit-O": (lambda N: clusters.build_cu2o7(N, CU), 18),
    "d+L lumped": (lambda N: clusters.build_cuo4_dl_two_plaquette(N, DL), 8),
}
for name, (b, ns) in MODELS.items():
    for N in (1, 2, 3):
        s2, Sz, e0, gap = s2_of_gs(b, N, ns)
        S = (-1 + np.sqrt(1 + 4 * max(s2, 0))) / 2
        print(f"  {name:18s} N={N}: <S^2>={s2:.4f} -> S={S:.3f}  (Sz={Sz:+.1f}, gap={gap:.4f})")
