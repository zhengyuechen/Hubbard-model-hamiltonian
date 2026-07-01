#!/usr/bin/env python3
"""Complete Phase-1 test, in plain language.

Re-runs every piece built in Phase 1 and checks it still gives the expected answer. Each
test prints, in simple terms: what it checks, what it found, and PASS/FAIL. Self-contained
(adds src/ and tests/ to the path), so it runs with a bare `python test_phase1.py`.

What "Phase 1" covered:
  - the exact-diagonalization engine + the production cluster Hamiltonians,
  - projection ("canonical") downfolding that made the effective couplings trustworthy,
  - the clean Dyson-orbital diagnostic (doped carrier goes onto oxygen),
  - the bigger 4-Cu chain,
  - the adaptive (charge-dependent) per-site basis and the compactness test on Cu2O7.
"""

import os
import sys

import numpy as np

HUB = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(HUB, "src"))
sys.path.insert(0, os.path.join(HUB, "tests"))

from cuo_downfold.models import clusters
from cuo_downfold.analysis import fixed_orbital as fo
from cuo_downfold.analysis import downfold, identifiability, adaptive
from cuo_downfold.analysis import orbital_diagnostic as od

# parameter sets used in Phase 1
GEN = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3, "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}   # generic (clean diagnostic)
HS = {"Delta": 3.6, "t_pd": 1.3, "t_pp": 0.65, "U_d": 8.8, "U_p": 6.0, "V_pd": 1.2}   # Hybertsen-Schluter
CHAIN = dict(n_cu=4, eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
CU2O7_LIG = list(range(2, 9))
CU2O7_CELL0 = [0, 2, 3, 5, 6]

results = []   # (name, passed)


def check(name, passed, lines):
    """Record and print one test block in plain language."""
    results.append((name, passed))
    tag = "PASS" if passed else "FAIL"
    print(f"\n[{tag}] {name}")
    for ln in lines:
        print(f"      {ln}")


# ---------------------------------------------------------------------------
print("=" * 78)
print("PHASE 1 — COMPLETE TEST (plain language)")
print("=" * 78)
print("Each test re-runs a piece of Phase 1 and checks the answer is what we reported.")

# 1. The engine and the production Hamiltonians are correct
try:
    import test_fermion as tf
    tf.test_anticommutation_creation_annihilation()
    tf.test_single_site_hubbard_spectrum()
    tf.test_two_site_hubbard_half_filling_ground_state()
    tf.test_clusters_match_fermion_engine()
    tf.test_cu2o7_hermitian_and_conserves_number()
    check("1. The maths engine is correct",
          True,
          ["Plain: do our Hamiltonians obey the rules of physics, and does a second,",
           "independent rebuild agree with the production code?",
           "Checked: fermion anticommutation; 1- and 2-site Hubbard against the textbook",
           "formula; the production Cu-O Hamiltonian rebuilt from the audited engine agrees",
           "to ~1e-10; Cu2O7 is Hermitian and conserves particle number. All 5 pass."])
except Exception as e:
    check("1. The maths engine is correct", False, [f"a sub-check failed: {e}"])

# 2. Projection downfolding reproduces the exact answer (not a fit)
try:
    Cspin = fo._cu2o7_spin_matrix(fo.cu2o7_local_orbitals(HS))
    blocks = downfold.canonical_blocks(lambda N: clusters.build_cu2o7(N, HS), Cspin, (1, 2, 3))
    worst = max(float(np.max(np.abs(np.sort(np.linalg.eigvalsh(H)) - np.sort(w))))
                for (H, w, _) in blocks.values())
    check("2. The effective model reproduces the exact energies",
          worst < 1e-9,
          ["Plain: the simplified (one-band) model we build by projection should reproduce",
           "the exact cluster energies, because it is built from them — not fitted.",
           f"Largest energy mismatch across charge sectors = {worst:.1e} (essentially zero)."])
except Exception as e:
    check("2. The effective model reproduces the exact energies", False, [f"error: {e}"])

# 3. The 'extra terms' are now trustworthy (identifiable) — the key Phase-1 fix
try:
    g, _, _ = downfold.extract_couplings(blocks, ["const", "eps", "t", "U", "V", "X", "P", "J"])
    P_proj = g["P"]
    _, spread = identifiability.scan(HS, n_starts=20)
    pmn, pmx, _, pstd = spread["P"]
    ok = (pstd > 1.0) and (abs(P_proj) < 0.2)
    check("3. The beyond-Hubbard term values are now trustworthy",
          ok,
          ["Plain: the OLD way (fitting energies) could not pin down the pair-hopping term P;",
           "the NEW way (reading it straight off the projected Hamiltonian) gives one number.",
           f"OLD (energy fit): P ranges {pmn:+.2f} .. {pmx:+.2f}  (spread {pstd:.2f}) -> not trustworthy",
           f"NEW (projection): P = {P_proj:+.3f}  (a single determined value) -> trustworthy"])
except Exception as e:
    check("3. The beyond-Hubbard term values are now trustworthy", False, [f"error: {e}"])

# 4. The dominant beyond-Hubbard term is the INTER-site V (the plaquette clue)
try:
    t = abs(g["t"])
    dominant = max(("V", abs(g["V"])), ("X", abs(g["X"])), ("P", abs(g["P"])), ("J", abs(g["J"])),
                   key=lambda kv: kv[1])
    ok = dominant[0] == "V"
    check("4. The biggest correction term is the inter-site repulsion V",
          ok,
          ["Plain: of the correction terms, which is largest? If it is V (repulsion between",
           "neighbouring coppers), the important physics lives BETWEEN sites, not on one site.",
           f"|V|/t={abs(g['V'])/t:.2f}, |X|/t={abs(g['X'])/t:.2f}, |P|/t={abs(g['P'])/t:.2f}, "
           f"|J|/t={abs(g['J'])/t:.2f}  -> largest is {dominant[0]}"])
except Exception as e:
    check("4. The biggest correction term is the inter-site repulsion V", False, [f"error: {e}"])

# 5. Clean diagnostic: the doped carrier goes onto oxygen
try:
    r = od.parent_anchored(lambda N: clusters.build_cu2o7(N, GEN), 18, 2, CU2O7_LIG, CU2O7_CELL0)
    add_o, rem_o = r["add"]["w_ligand"], r["remove"]["w_ligand"]
    ok = (add_o > 0.5) and (add_o > rem_o)
    check("5. The doped carrier sits mostly on oxygen",
          ok,
          ["Plain: when we add a hole (dope), does it go onto the copper or the oxygen?",
           f"Added-hole orbital: {add_o*100:.0f}% oxygen.  Removed-hole orbital: {rem_o*100:.0f}% oxygen.",
           "The doped carrier is oxygen-rich (this is the known Zhang-Rice physics)."])
except Exception as e:
    check("5. The doped carrier sits mostly on oxygen", False, [f"error: {e}"])

# 6. The bigger 4-Cu chain shows the same oxygen-rich doped carrier
try:
    nspin = 4 * CHAIN["n_cu"]
    rc = od.parent_anchored(lambda N: clusters.build_cuo_chain(N, CHAIN), nspin, CHAIN["n_cu"],
                            list(range(CHAIN["n_cu"], 2 * CHAIN["n_cu"])), [0, CHAIN["n_cu"], 2 * CHAIN["n_cu"] - 1])
    add_o = rc["add"]["w_ligand"]
    check("6. The bigger 4-copper chain agrees",
          add_o > 0.4,
          ["Plain: repeat the doped-carrier check on a larger 4-copper cluster.",
           f"Added-hole orbital: {add_o*100:.0f}% oxygen -> same oxygen-rich result as the small cluster."])
except Exception as e:
    check("6. The bigger 4-copper chain agrees", False, [f"error: {e}"])

# 7. Adaptive k=1 basis equals the fixed basis (sanity that the constructions line up)
try:
    W1, _ = adaptive.zr_complement_wannier(HS, 1)
    Csp = fo.cu2o7_local_orbitals(HS)
    ok = np.allclose(np.abs(W1), np.abs(Csp), atol=1e-10)
    check("7. The adaptive basis reduces to the fixed basis at k=1",
          ok,
          ["Plain: the simplest adaptive choice (one orbital per copper) must be exactly the",
           "fixed one-band orbital, or the comparison is unfair.",
           f"They match to 1e-10: {ok}."])
except Exception as e:
    check("7. The adaptive basis reduces to the fixed basis at k=1", False, [f"error: {e}"])

# 8. Adaptive per-site basis offers nothing on Cu2O7 (d_loc=4 robustly) — the Phase-1 verdict
try:
    dloc_all, lig_occ_all = [], []
    for k in (1, 2, 3):
        Wsp, _ = adaptive.zr_complement_wannier(HS, k)
        Wspin = adaptive.spin_lift(Wsp, k)
        sec = []
        for N, M in ((1, 4), (2, 6), (3, 4)):
            active, A, _ = adaptive.project_states(lambda NN: clusters.build_cu2o7(NN, HS), Wspin, N, M)
            sec.append((active, A))
        nat = adaptive.natural_states_by_occupancy(adaptive.site0_rdm(sec, k), k)
        occ = np.concatenate([nat[o][0] for o in nat])
        for wm in (0.005, 0.01, 0.02, 0.05, 0.10):
            dloc_all.append(int(np.sum(occ >= wm)))
        if 2 in nat and k >= 2:
            evs, _, lig = nat[2]
            lig_occ_all.extend([evs[i] for i in range(len(evs)) if lig[i] > 0.5])
    d_fixed_everywhere = all(d == 4 for d in dloc_all)
    no_extra_ligand = (max(lig_occ_all) < 0.01) if lig_occ_all else True
    check("8. The per-site adaptive basis gives NO simplification on Cu2O7",
          d_fixed_everywhere and no_extra_ligand,
          ["Plain: does letting the local orbital adapt to charge actually buy a simpler model?",
           f"Retained local states d_loc = 4 in EVERY case (k=1,2,3 x all thresholds): {d_fixed_everywhere}.",
           f"The oxygen-heavy on-site 2-hole states are essentially never occupied "
           f"(max {max(lig_occ_all) if lig_occ_all else 0:.4f} < 0.01).",
           "Meaning: the adaptive per-site basis collapses to the fixed one -> no gain (MARGINAL).",
           "Why: the oxygen physics is BETWEEN sites (see test 4), not on a single site -> the",
           "natural unit is the plaquette, not the site. This is the main Phase-1 conclusion."])
except Exception as e:
    check("8. The per-site adaptive basis gives NO simplification on Cu2O7", False, [f"error: {e}"])

# ---------------------------------------------------------------------------
npass = sum(1 for _, p in results if p)
print("\n" + "=" * 78)
print(f"SUMMARY: {npass}/{len(results)} tests passed.")
for name, p in results:
    print(f"  [{'PASS' if p else 'FAIL'}] {name}")
print("=" * 78)
sys.exit(0 if npass == len(results) else 1)
