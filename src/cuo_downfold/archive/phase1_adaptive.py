#!/usr/bin/env python3
"""Phase 1 — adaptive cell-RDM retention on Cu₂O₇ (the load-bearing pre-registered step).

Answers the decisive first question: does the many-body cell-RDM retain an oxygen/ligand
local state in the doped (2-hole) block? If yes, k≥2 is substantive and adaptive can differ
from fixed; if no, adaptive ≡ fixed and Cu₂O₇ is confirmed a wiring check. Also reports the
d_loc(w_min) plateau behavior, the d_loc(k) plateau, projection-lost weight, and the
Wannier conditioning.

Run: PYTHONPATH=src python -m cuo_downfold.phase1_adaptive
"""

import numpy as np

from cuo_downfold.models import clusters
from cuo_downfold.archive.analysis import fixed_orbital as fo
from cuo_downfold.archive.analysis import adaptive as ad

HS = {"Delta": 3.6, "t_pd": 1.3, "t_pp": 0.65, "U_d": 8.8, "U_p": 6.0, "V_pd": 1.2}
M_N = {1: 4, 2: 6, 3: 4}
W_GRID = [0.005, 0.01, 0.02, 0.05, 0.10]


def main():
    """Validate k=1 ≡ fixed, then report cell-RDM retention vs (w_min, k) on Cu₂O₇."""
    L = []
    L.append("PHASE 1 — adaptive cell-RDM retention, Cu₂O₇ @ Hybertsen-Schluter")
    L.append("=" * 74)
    builder = lambda N: clusters.build_cu2o7(N, HS)

    # --- validation: adaptive k=1 Wannier == fixed ZR orbital ---
    W1, _ = ad.zr_complement_wannier(HS, 1)
    Csp = fo.cu2o7_local_orbitals(HS)
    match = np.allclose(np.abs(W1), np.abs(Csp), atol=1e-10)
    L.append(f"\n[validate] adaptive k=1 Wannier == fixed ZR orbital: {match}")

    # --- retention vs k ---
    for k in (1, 2, 3):
        Wsp, min_norm = ad.zr_complement_wannier(HS, k)
        Wspin = ad.spin_lift(Wsp, k)
        sector_data, lost_all = [], []
        for N in (1, 2, 3):
            active, A, lost = ad.project_states(builder, Wspin, N, M_N[N])
            sector_data.append((active, A))
            lost_all.extend(lost.tolist())
        rho0 = ad.site0_rdm(sector_data, k)
        nat = ad.natural_states_by_occupancy(rho0, k)

        cond = "ok" if min_norm > 0.05 else f"ILL-CONDITIONED (min_norm={min_norm:.3f})"
        L.append(f"\n[k={k}]  Wannier orbitals/site={k}  conditioning: {cond}")
        L.append(f"       mean projection-lost weight = {np.mean(lost_all):.3f} "
                 f"(part of accuracy ledger)")
        # d_loc(w_min): retained natural states across all occupancy blocks
        all_occ = np.concatenate([nat[o][0] for o in nat])
        for wm in W_GRID:
            dloc = int(np.sum(all_occ >= wm))
            L.append(f"       w_min={wm:<5} -> d_loc(total natural states retained) = {dloc}")
        # the doped (2-hole) block: is a ligand state retained?
        if 2 in nat:
            evals, _, ligwt = nat[2]
            L.append(f"       2-hole block natural-state occupations: "
                     f"{np.array2string(evals[:4], precision=3)}")
            L.append(f"       2-hole block ligand weights:           "
                     f"{np.array2string(ligwt[:4], precision=3)}")
            if k >= 2:
                # is there a retained (occ>=0.01) state with majority ligand character?
                lig_states = [(evals[i], ligwt[i]) for i in range(len(evals))
                              if evals[i] >= 0.01 and ligwt[i] > 0.5]
                verdict = (f"YES — {len(lig_states)} retained ligand-majority 2-hole state(s) "
                           if lig_states else "NO retained ligand-majority 2-hole state ")
                L.append(f"       -> ligand state retained in doped block? {verdict}")

    L.append("\nReading: if the 2-hole block retains a ligand-majority natural state at usable")
    L.append("w_min, the adaptive freedom is real on Cu₂O₇ (k≥2 substantive) and the operator")
    L.append("Pareto comparison is warranted; if not, adaptive ≡ fixed (wiring check confirmed).")

    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
