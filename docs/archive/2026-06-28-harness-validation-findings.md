# Honest harness — validation findings (2026-06-28)

Build + calibration outcome for `src/cuo_downfold/harness.py` against the frozen pre-registration
[honest-harness-calibration-preregistration (v5)](2026-06-28-honest-harness-calibration-preregistration.md).
Tests: `tests/test_harness.py`. Body-order diagnostic run:
`results/2026-06-28_031825_harness-bodyorder-diagnostic/`.

## Verdict: VALIDATED

All four frozen calibration cases pass. The harness measures couplings as projection matrix elements
(not spectral fits), gates on both conditioning numbers, and is proven able to recover a known
beyond-2-body operator *and* confirm the known null — so a future null is informative, not blindness.

| Case | What it proves | Result |
|---|---|---|
| 1 — known null (Cu₄O₁₂ @ HS, N=3,4,5) | won't manufacture a positive | **CLEAN**; reproduces Phase-2 centered-R2 **0.60/0.76/0.00%** and R2(≤2) **0.30/0.41/0.00%** to **≤0.05%** — no solver-sensitivity delta; golden master frozen |
| 2 — 3-body known positive | the headline R2(≤2) metric detects ≥3-body content | detected (R2(≤2) > 0.10), coefficient recovered < 10% |
| 2b — 4-body known positive (N=4) | "no ring/plaquette" directly calibrated | detected + recovered at N=4 |
| 3 — downfold stress (3a/3b/3c) | manifold finder + conditioning gate | relative-tolerance (scales with \|E\|), ghost/convergence guard, and the `min_eig_M` 0.49/0.51 boundary all behave |
| 4 — end-to-end generate→detect | a downfold-*generated* operator is caught through the full chain | **PASS, no fallback**: CLEAN (`min_eig_M≈0.99`), detected, recovered within next-order ‖w‖/G |

## Body-order finding (carry to the manuscript)

Independent operators by body order on the Cu₄O₁₂ one-band sectors (cumulative rank):

| N | ≤1 | ≤2 | ≤3 | ≤4 | genuine 4-body? |
|---|---|---|---|---|---|
| 3 | 20 | 178 | 620 | 620 | **No** (4-body ≡ 0 by particle count) |
| 4 | 20 | 178 | 620 | **940** | **Yes** (Δ=320) |
| 5 | 20 | 178 | 620 | 620 | **No** (collapses into ≤3-body) |

So "the one-band H_eff is provably 2-body — no 3-site/ring/plaquette term" is calibrated as follows:
the ≥3-body **metric** is validated at all N (Case 2, by linearity); a genuine **4-body** (ring/plaquette)
operator exists, and is therefore *directly* tested, **only at N=4** (Case 2b). At N=3 and N=5 the
"no 4-body" statement is **vacuous on these finite sectors** — no independent 4-body operator exists to
detect. The manuscript's "no ring/plaquette" claim must carry this finite-size caveat rather than imply
4-body absence was tested at every filling.

## Bugs the calibration caught during build (the discipline working)

- **`op_extra4` confused "outside ≤2-body" with "genuinely 4-body."** A 4-body operator at N=5 is outside
  the ≤2-body span (so it passed `wellposed`) yet collapses into ≤3-body — Case 2b's vacuity check failed,
  exposing it. Fixed to test augmentation against the **≤3-body** span (`_genuine_beyond(..., order=3)`).
- (Pre-build, in review) the v1 zero/​in-span injection, the v3 place-not-generate Case 4, the malformed
  `‖W‖²/G` bound, and the unanchored Case-1 threshold — all caught before any compute.

## Next

The instrument is done and honestly calibrated. The open question was never the harness — it is *what to
measure with it*. Per the standing decision, this is the **last harness round**; the next step is the
application: **Step 2** (the multi-orbital two-e_g + Hund nickelate, with `t_pp`, run through this validated
harness), framed *compute-don't-extrapolate*. A frozen calibration case is reopened only if it is *wrong*,
never for a tighter variant.
