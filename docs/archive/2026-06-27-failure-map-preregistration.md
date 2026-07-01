# Pre-registration — the one-band validity (failure) map

**Status: FROZEN (2026-06-27).** Metric definitions, grid, thresholds, and predictions are committed
*before* the run. A descriptive map, not a discovery test — but frozen anyway so the boundary cannot
be tuned post-hoc (the project's standing rule: gate nulls and descriptions as hard as discoveries).

## Question

The paper reports a *single-point* result: at the physical cuprate parameters the low-energy physics
of the Cu₄O₁₂ plaquette is well-described by one-band extended-Hubbard / t–J. **Where in parameter
space does that stop being true?** This closes the planned "validity map" gap and answers the
field-useful question "where is Hubbard valid" in the charge-transfer (Zaanen–Sawatzky–Allen) plane.

## Metrics (frozen definitions)

All on the Cu₄O₁₂ cluster, ZR one-band space **rebuilt at each parameter point** (`zr_wannier(params)`),
so the test is of the *adaptive* one-band description, not a fixed orbital.

1. **R1(N) = 1 − (weight of the exact N-hole ground state inside the 4-site ZR one-band space).**
   The primary, cheap metric (needs only the ground state). R1≈0 ⇒ one-band holds the carrier; R1→1
   ⇒ the low-energy state has left the one-band space. Computed for **N=4 (parent, half-filling)** and
   **N=5 (one doped hole)**.
2. **Deep cut** (1-D, along Δ at U_d=8.8, both fillings, expensive — needs the full low-energy manifold):
   - **min-eig(M)** — conditioning of the retained (retention>0.5) low-energy sub-manifold; ≈0 ⇒ the
     downfold itself is ill-posed (the gate from Phase 2).
   - **R2** — weight of H_eff outside the extended-Hubbard dictionary; ≈0 ⇒ no operator beyond the
     known vocabulary is needed. Shows whether the *deeper* validity tracks the cheap R1.

## Grid (frozen)

- **Δ (charge-transfer energy):** `[1.0, 1.5, 2.0, 2.5, 3.0, 3.6, 4.0, 4.5, 5.0, 6.0, 7.0]` (11; incl. HS 3.6).
- **U_d (Cu Hubbard):** `[3, 4, 5, 6, 7, 8, 8.8, 10, 12]` (9; incl. HS 8.8).
- Held at HS: `t_pd=1.3, U_p=6.0, V_pd=1.2, eps_d=0`.
- **Deep cut Δ values:** `[1.5, 2.5, 3.0, 3.6, 4.5, 6.0]` at U_d=8.8.

## Validity bands (pre-committed, for shading — not pass/fail)

R1 < 0.1 one-band excellent · 0.1–0.3 workable · 0.3–0.5 degrading · > 0.5 one-band inadequate
(the Phase-2 proceed gate was retained ≥ 0.5, i.e. R1 ≤ 0.5).

## Predictions (ZSA picture — what we expect, so a surprise is visible)

1. R1 smallest (one-band best) in the **large-Δ, large-U_d** corner — the ionic charge-transfer
   insulator, where the real cuprates sit.
2. R1 grows toward **small Δ** (charge-transfer gap closes; oxygen states descend into the low-energy
   window — the mechanism the Phase-2 conditioning gate already caught at the manifold level).
3. R1 grows toward **small U_d** (Mott scale below the CT scale; double occupancy on Cu allowed →
   the carrier is no longer a clean ZR singlet). A feature near the **ZSA diagonal U_d ≈ Δ**.
4. **Doped R1 > parent R1** everywhere (the doped hole is more oxygen-mixed than the half-filled
   background). Anchor (already measured at HS): parent R1≈0.01, doped R1≈0.21.
5. The deep metrics should **track R1**: min-eig(M) collapses and R2 rises where R1 rises.

## Honest-reporting commitments

- If U_d turns out not to matter (R1 set by Δ alone in the CT regime), **report that** — it is itself
  a clean result ("one-band validity here is governed by the charge-transfer energy, not the Cu U").
- If the boundary does **not** track the ZSA diagonal, report it; do not re-grid to manufacture one.
- The map is a **finite-cluster** statement (4 Cu); it bounds where the *plaquette* one-band downfold
  holds, not the thermodynamic phase boundary. State this with the figure.
