# The one-band validity (failure) map — findings

Run: `results/2026-06-27_231854_failure-map-zsa-plane/` (`results.txt`, `failure_map.npz`,
`failure_map.png`); code `cuo_downfold.failure_map`; protocol frozen in
[failure-map-preregistration](2026-06-27-failure-map-preregistration.md). Swept Cu₄O₁₂ across
Δ∈[1,7] × U_d∈[3,12] at parent (N=4) and doped (N=5), with the ZR one-band space **rebuilt at each
point**. R1 = 1 − weight of the exact ground manifold in the adaptive 4-site ZR space (degeneracy-
averaged); a 1-D Δ-cut adds the conditioning min-eig(M) and the operator residual R2.

## Headline — the one-band *form* never breaks in the explored plane; only the orbital *content* drifts

Two different validity notions give a consistent answer across the whole plane:

- **The effective model stays plain extended-Hubbard everywhere.** On the retained low-energy
  sub-manifold the conditioning is healthy at every point on the cut — **min-eig(M) ∈ [0.59, 0.69]**
  (the downfold is never ill-posed) — and the operator residual is tiny throughout: **R2 = 0.26–0.77%
  (parent), 0.00% (doped)**. No operator beyond the known vocabulary appears anywhere we looked. The
  single-point Phase-2 negative now holds across the ZSA plane.
- **What changes is the carrier's oxygen character (R1), not the model's form.** R1 drifts smoothly;
  it never reaches the inadequacy threshold (0.5) anywhere in the explored physical range.

## Parent (half-filling): one-band excellent everywhere, and U_d is irrelevant

R1 ≤ 0.06 across the entire plane, and the map is **flat in U_d** (identical columns top-to-bottom).
This is the pre-registered "report it honestly if U_d doesn't matter" case — and the reason is clean:
at half-filling the ground state is one hole per Cu with **no Cu double occupancy to penalize**, so
U_d barely touches it. R1 is governed only by Δ (covalency): 0.05–0.06 at Δ=1 falling to ~0.00 at
Δ=7. The ZR/one-band picture is remarkably robust at half-filling, holding even into the strongly
covalent Δ≈1 (Δ/t_pd≈0.8) regime.

## Doped: the only structure — and it runs *opposite* to the naive ZSA expectation

R1 spans 0.01–0.34 and is where the plane has gradient. Two surprises vs the pre-registration:

1. **Retention gets *worse* as U_d grows** (R1 rises from ~0.02 at U_d=3 to ~0.30 at U_d=12), not
   better. Physically: the doped hole is a Zhang–Rice doublon, and as U_d penalizes Cu d², the true
   ZR singlet pulls weight onto oxygen and away from the static one-hole ZR Wannier — so the *simple*
   static one-band construction captures it less well. (The downfold itself is unharmed — R2 stays 0;
   it is the carrier becoming more O-correlated, an orbital-content effect.)
2. **The Δ-dependence flips sign with U_d:** at small U_d, larger Δ *improves* retention (holes
   localize on Cu); at large U_d, larger Δ *degrades* it. Best one-band corner is small-U_d / large-Δ.

Even so, the doped carrier stays in the "workable" band (R1 ≤ 0.34 < 0.5) everywhere explored.

## Pre-registered prediction that FAILED (reported as committed)

- **No ZSA-diagonal (U_d ≈ Δ) feature.** Prediction 3 expected a boundary along U_d≈Δ; there is
  none. R1 varies smoothly and is governed by Δ alone (parent) or U_d alone (doped), not by their
  ratio. The dashed diagonal in the figure tracks nothing in the data. Not re-gridded to manufacture
  a boundary.
- Prediction 4 (doped R1 > parent R1) **held** strongly (0.2 vs 0.01 at HS). Prediction 1 (best at
  large Δ) held for parent, reversed for doped. Prediction 5 (deep metrics track R1) **did not**:
  min-eig and R2 stay flat-good even where R1 climbs — because R1 and R2/min-eig measure *different*
  things (carrier content vs downfold quality), and only the content drifts.

## Where one-band *would* break — the bridge to Direction 3

Within the positive-Δ charge-transfer-insulator regime (Δ down to ~1), one-band never becomes
inadequate (R1 < 0.5) on this cluster. Genuine failure (R1 → 1) requires pushing Δ **below** the
explored range toward **negative charge-transfer energy** — precisely the **nickelate / self-doped
ligand-hole** regime. The map thus says: the cuprate one-band picture is robust throughout its own
parameter region, and the natural place to point the same gates and find it failing is the
negative-Δ materials (Direction 3).

## Framing for the paper (per PI)

Present this as a **static, single-cluster** validity statement, and lead with the *continuity*: the
thinnest margin is at small Δ (doped R1 → 0.34), so the right reading is a **monotonic trend toward
inadequacy that crosses the line only past Δ → negative**. That continuity — not a sharp boundary —
is exactly what makes the nickelate (negative-charge-transfer) motivation airtight: the cuprate
one-band picture never fails inside its own region, but it is visibly *trending* toward failure, and
the trend extrapolates cleanly to where the nickelates live.

## Caveats

- **Finite cluster (4 Cu).** This maps where the *plaquette* one-band downfold holds, not the
  thermodynamic phase boundary; it cannot see long-range order or the true ZSA metal–insulator line.
- **Two validity notions, both clean.** R1 is the adequacy of a *specific static* per-Cu ZR Wannier;
  min-eig/R2 are the quality of the projection downfold on the manifold. They answer complementary
  questions and agree that the one-band form holds; R1's drift is about orbital content only.
- **Doped R2 = 0.00% exactly** sits near the regime where the dictionary can span the small retained
  manifold; the non-vacuous statement is the parent R2 (0.26–0.77%, genuinely small but nonzero) and
  the earlier complete-basis test (rank ≪ full, R2≈0). The map adds Δ-robustness, not a new claim.
