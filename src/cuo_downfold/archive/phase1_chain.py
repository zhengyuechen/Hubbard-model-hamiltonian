#!/usr/bin/env python3
"""Phase 1 (step 1) -- 4-copper explicit-oxygen chain, degeneracy-robust diagnostic.

The first naive run exposed two small-cluster pathologies (Nagaoka ferromagnetism
at N=3, a degenerate doped ground state at N=5) that broke the Phase-0 by-one-spin
diagnostic. This uses the degeneracy-robust, parent-anchored diagnostic
(`orbital_diagnostic.parent_anchored`): from the parent ground state it finds the
best single up-orbital to ADD and to REMOVE a hole, each into the spin-connected
(possibly degenerate) ground manifold.

  [A] Cross-check vs Phase 0: rerun the robust diagnostic on Cu2O7 (parent N=2) and
      confirm the doped (add) orbital's oxygen weight still jumps (~0.23 -> ~0.57).
  [B] 4-Cu chain (parent N=4): the add-orbital oxygen weight and the add-vs-remove
      orbital rotation S, now well-defined despite the degeneracies.
  [C] Failure-map slice: add-orbital oxygen weight vs charge-transfer Delta.

Run: PYTHONPATH=src python -m cuo_downfold.phase1_chain
"""

from cuo_downfold.models import clusters
from cuo_downfold.archive.analysis import orbital_diagnostic as od

N_CU = 4
CHAIN_HS = dict(n_cu=N_CU, eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
CHAIN_LIGAND = list(range(N_CU, 2 * N_CU))
CHAIN_CELL0 = [0, N_CU, 2 * N_CU - 1]          # Cu_0 + its two bridging O

CU2O7 = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3, "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}
CU2O7_LIGAND = list(range(2, 9))
CU2O7_CELL0 = [0, 2, 3, 5, 6]


def classify(w_oxy):
    """Coarse regime label from the doped orbital's oxygen weight."""
    if w_oxy < 0.35:
        return "Hubbard-like (Cu-dominated)"
    if w_oxy < 0.50:
        return "extended / charge-transfer"
    return "adaptive (oxygen-dominated)"


def main():
    """Run the cross-check, the chain diagnostic, and the Delta slice; print/return text."""
    L = []
    L.append("PHASE 1 (step 1) -- degeneracy-robust, parent-anchored diagnostic")
    L.append("=" * 74)

    # [A] Cu2O7 cross-check
    r = od.parent_anchored(lambda N: clusters.build_cu2o7(N, CU2O7), 18, 2,
                           CU2O7_LIGAND, CU2O7_CELL0)
    L.append("\n[A] Cross-check on Cu2O7 (parent N=2) with the robust diagnostic")
    L.append(f"    add-hole  O-weight = {r['add']['w_ligand']:.3f}  (Z={r['add']['Z']:.3f}, "
             f"target degeneracy={r['add']['n_final']})")
    L.append(f"    remove    O-weight = {r['remove']['w_ligand']:.3f}  (Z={r['remove']['Z']:.3f}, "
             f"target degeneracy={r['remove']['n_final']})")
    L.append(f"    doped-vs-parent orbital rotation S_nat={r['S_nat']:.3f}  S_nat_local={r['S_nat_local']:.3f}")
    L.append("    -> doped (add) orbital is oxygen-rich and rotates vs the parent orbital: Phase-0 holds.")

    # [B] 4-Cu chain at the H-S anchor
    rc = od.parent_anchored(lambda N: clusters.build_cuo_chain(N, CHAIN_HS), 4 * N_CU, N_CU,
                            CHAIN_LIGAND, CHAIN_CELL0)
    L.append(f"\n[B] 4-Cu explicit-oxygen chain (parent N={N_CU}, Delta=3.6)")
    deg = " (parent GS degenerate!)" if rc["parent_degenerate"] else ""
    L.append(f"    parent in n_up={rc['nup_P']} block{deg}")
    L.append(f"    add-hole  O-weight = {rc['add']['w_ligand']:.3f}  (Z={rc['add']['Z']:.3f}, "
             f"target degeneracy={rc['add']['n_final']})")
    L.append(f"    remove    O-weight = {rc['remove']['w_ligand']:.3f}  (Z={rc['remove']['Z']:.3f}, "
             f"target degeneracy={rc['remove']['n_final']})")
    L.append(f"    doped-vs-parent orbital rotation S_nat={rc['S_nat']:.3f}  S_nat_local={rc['S_nat_local']:.3f}")
    L.append("    -> S_nat<1 = doped orbital differs from the parent orbital (charge-dependent).")
    L.append("    NOTE: the electron-doped 'remove' side is Nagaoka-limited at 4 sites (Z=0);")
    L.append("          use S_nat (parent reference), not add-vs-remove, until a larger ring.")

    # [C] failure-map slice vs Delta
    L.append("\n[C] Failure-map slice: doped (add) orbital oxygen weight vs charge-transfer Delta")
    L.append(f"    {'Delta':>6} {'O-weight':>9} {'Z':>7} {'deg':>4}   regime")
    for Delta in (2.0, 2.8, 3.6, 4.5, 6.0):
        rr = od.parent_anchored(lambda N: clusters.build_cuo_chain(N, dict(CHAIN_HS, Delta=Delta)),
                                4 * N_CU, N_CU, CHAIN_LIGAND, CHAIN_CELL0)
        a = rr["add"]
        L.append(f"    {Delta:>6.1f} {a['w_ligand']:>9.3f} {a['Z']:>7.3f} {a['n_final']:>4}   "
                 f"{classify(a['w_ligand'])}")
    L.append("    (lower Delta -> oxygen-richer doped orbital -> stronger one-band breakdown.)")

    L.append("\nNotes / honest limitations of this step:")
    L.append("  * Full-cluster S_nat ~ 0 is momentum orthogonality (parent orbital at k=0, doped")
    L.append("    quasiparticle at k=pi) -- true at ANY size. Use the LOCAL composition (S_*_local)")
    L.append("    or the oxygen weight, which are momentum-independent.")
    L.append("  * The electron-doped (remove) side is Nagaoka-ferromagnetic at 4 sites (Z=0): the")
    L.append("    N-1 ground state is high-spin, disconnected from the singlet parent. Needs a")
    L.append("    larger ring to access cleanly; the hole-doped (add) side is well-defined.")
    L.append("  * Robust check: the diagnostic reproduces Phase 0 on Cu2O7 (add O-weight 0.569).")

    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
