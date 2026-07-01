# Phase 2 operator hunt — gate R1 (one-band adequacy on Cu4O12)

First gate of the operator hunt ([pre-registration v2](2026-06-27-phase2-operator-hunt-preregistration.md)),
run before any operator decomposition. R1 asks whether the 4-site one-band ZR model space can even
hold the exact Cu4O12 low-energy ground states. Run: `results/2026-06-27_201034_phase2-hunt-R1/`;
code `cuo_downfold.phase2_hunt`. Parameters: Hybertsen–Schlüter.

## Result

- **ZR construction is well-conditioned:** one ZR orbital per Cu (Cu d + its 4 O, Löwdin across the
  four Cu) has overlap min-eigenvalue 0.892 — no singularity (unlike the Cu₂O₇ atomic-cell stack).
- **Retained weight of the exact GS in the 4-site one-band space:**
  - N=4 (parent): **0.986** → R1 = 0.014.
  - N=5 (doped):  **0.787** → R1 = 0.213.

Both are above the pre-committed retained ≥ 0.5 threshold → **the one-band downfolding is valid;
proceed to the operator decomposition** (the plaquette-inadequacy branch is *not* triggered).

## Interpretation (it reconciles the Phase-1 picture)

The carrier is a plaquette/oxygen object **and** one-band-representable — no contradiction: the ZR
orbital *is* that plaquette object compressed to one band (it carries the oxygen by construction, via
its b1g tails over the Cu's four oxygens). So:

- Phase 1's "per-site fails" was **never** about the one-band ZR being an inadequate *model space*
  (R1 shows it is adequate). It was that (a) *forcing* a fixed one-band generates beyond-Hubbard
  operators, and (b) a per-site *adaptive* basis gains nothing because no extra local state is needed
  (`d_loc=4`) — consistent with R1: the single ZR orbital already holds 79% of the doped state.
- The 21% not retained (R1=0.21 doped) is the genuine beyond-one-band leakage — moderate, not
  invalidating, and it is exactly what the effective beyond-Hubbard operators encode.

## Next (the rest of the hunt)

With R1 passed, run the operator decomposition: canonical/Löwdin `H_eff` on the 4-site one-band over
the matched low-energy manifolds, decompose in the complete dictionary (`V_known` exhaustive +
`V_novel`), apply gates 1–2 (identifiability, independence/completeness), and report the minimal
operator set against the pre-committed null (⊆ `V_known` = "extended-Hubbard confirmed"; a survivor
outside it, passing the gates and the gate-3 literature check = the real result).
