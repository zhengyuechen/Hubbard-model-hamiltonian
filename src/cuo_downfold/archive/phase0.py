#!/usr/bin/env python3
"""Phase 0 — consolidated, self-contained reproduction (no code1/2/3).

Runs the full Phase-0 result set from the ``cuo_downfold`` package alone:
  [A] fixed one-band projection drop (the prototype's original headline)
  [B] circularity check on that drop (re-optimise the doped orbital)
  [C] extended-fit identifiability (is the fitted pair-hopping P a discovery?)
  [D] clean Dyson-orbital diagnostic (the corrected headline)

Run from the package root:
    PYTHONPATH=src python -m cuo_downfold.phase0
"""

import numpy as np

from cuo_downfold.archive.analysis import fixed_orbital, identifiability, orbital_diagnostic as od

DL_PARAMS = dict(ed=0.0, eL=3.0, tpd=1.3, tLL=0.55, tdL_inter=0.35, Ud=8.0, UL=4.0, VdL=1.2)
CU2O7_PARAMS = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3, "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}


def main():
    """Compute and print the consolidated Phase-0 result, returning the text."""
    L = []
    L.append("PHASE 0 -- self-contained reproduction (package cuo_downfold; no code1/2/3)")
    L.append("=" * 74)

    # [A] fixed one-band projection
    L.append("\n[A] Fixed one-band projection of the exact ground state (GS), per hole number")
    L.append("    1.0 = GS fully inside the fixed one-band subspace; lower = it leaks out.")
    dl_proj = fixed_orbital.dl_projections(DL_PARAMS)
    cu_proj = fixed_orbital.cu2o7_projections(CU2O7_PARAMS)
    L.append(f"    d+L (lumped ligand):     N=1 {dl_proj[1][0]:.3f}   N=2 {dl_proj[2][0]:.3f}   N=3 {dl_proj[3][0]:.3f}  (doped)")
    L.append(f"    Cu2O7 (explicit oxygen): N=1 {cu_proj[1][0]:.3f}   N=2 {cu_proj[2][0]:.3f}   N=3 {cu_proj[3][0]:.3f}  (doped)")

    # [B] circularity
    L.append("\n[B] Circularity check: the fixed orbital above was built from N=1.")
    p_n1, p_best, theta = fixed_orbital.dl_circularity(DL_PARAMS)
    L.append(f"    d+L doped (N=3) projection with the N=1 orbital  = {p_n1:.3f}")
    L.append(f"    d+L doped (N=3) projection with the BEST orbital = {p_best:.3f}  (re-optimised)")
    L.append(f"    -> ~{p_best - p_n1:.2f} of the 'drop' was just a sub-optimal orbital choice, not physics.")

    # [C] identifiability
    L.append("\n[C] Extended-fit identifiability (Cu2O7): fit eps,t,U,V,X,P to the spectrum")
    L.append("    from 40 random starts; report the spread among fits that match the spectrum.")
    n_good, spread = identifiability.scan(CU2O7_PARAMS, n_starts=40)
    L.append(f"    near-perfect fits: {n_good}/40")
    for k in ("eps", "t", "U", "V", "X", "P"):
        mn, mx, mean, std = spread[k]
        verdict = "pinned (identifiable)" if std < 1e-2 else \
                  ("NOT identifiable" if std > 0.3 else "barely identifiable")
        L.append(f"      {k:>3}: min={mn:+.3f}  max={mx:+.3f}  std={std:.3f}   {verdict}")

    # [D] clean Dyson diagnostic
    L.append("\n[D] Clean Dyson-orbital diagnostic (corrected headline; phase- & filling-immune)")
    L.append("    O-weight = oxygen fraction of the best orbital the added hole enters;")
    L.append("    S_local  = local-orbital overlap across doping (1 = unchanged); A = 1-fidelity.")
    for name, m in od.MODELS.items():
        builder, n_spin, ligand, cells = m["builder"], m["n_spin"], m["ligand_spatials"], m["cells"]
        gs = {N: od.ground_state_fixed_sz(builder, N, n_spin) for N in (1, 2, 3)}
        steps = {}
        for N in (1, 2):
            _, nupN, psiN, _ = gs[N]
            _, nupN1, psiN1, _ = gs[N + 1]
            steps[N] = od.dyson_step(psiN, nupN, psiN1, nupN1, n_spin, ligand)
        S_local = od.local_overlap(steps[1]["u"], steps[2]["u"], cells[0])
        L.append(f"    {name}:")
        L.append(f"        O-weight  undoped(1->2) {steps[1]['w_ligand']:.3f}  ->  doped(2->3) {steps[2]['w_ligand']:.3f}")
        L.append(f"        A=1-F     undoped {steps[1]['A']:.3f}  ->  doped {steps[2]['A']:.3f}        S_local = {S_local:.3f}")

    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
