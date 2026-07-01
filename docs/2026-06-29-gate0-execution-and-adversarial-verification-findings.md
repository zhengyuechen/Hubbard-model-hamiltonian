# Gate 0 — execution + adversarial verification findings

**Date:** 2026-06-29 · **Kind:** findings (closes the Direction-2 / Gate-0 pre-registration)
**Pre-reg:** [docs/archive/2026-06-28-direction2-gate0-pair-susceptibility-preregistration.md](archive/2026-06-28-direction2-gate0-pair-susceptibility-preregistration.md) (FROZEN v5)
**Plan:** [docs/archive/plans/2026-06-28-gate0-dynamical-pairvertex-implementation-plan.md](archive/plans/2026-06-28-gate0-dynamical-pairvertex-implementation-plan.md)
**Code:** `src/cuo_downfold/gate0_pairvertex.py` (12-test suite green) · runs in `results/2026-06-2*_gate0-pairvertex/`

## Question

Restore the frequency axis the static one-band downfold deletes, and ask whether the *deleted CT (dark) states*, as retarded virtual mediators, grow a **d-wave-symmetric attractive pairing vertex** that the static extended-Hubbard model misses — read on Cu4O12 by the GS-weighted bond-pair sandwich `M φ = λ χ₀ φ`.

## Raw result

| filling | reference | χ₀ | d-channel | vertex M(z) | verdict |
|---|---|---|---|---|---|
| N=4 (parent) | S=0 singlet, non-degenerate | full-rank PD | supported (g_d·χ₀·g_d=6.49) | ≈10⁻²⁷ (machine 0) at all z | NULL |
| N=5 (doped, SC-relevant) | 4-fold degenerate | rank-3 | **annihilated** (g_d·χ₀·g_d = 0 exactly) | ≈0 | MARGINAL |

**No POSITIVE at either filling.** The dark-mediated vertex is ≈0 in every supported channel, and the doped d-channel is structurally absent.

## Adversarial verification (5 independent probes + an independent S² re-check)

The two failure modes that have produced false verdicts in this program — (1) `M≈0` being a trivial-overlap/construction bug, and (2) the result being an artifact of `nm2_reference` picking one arbitrary member (`A2[:,0]`) of a degenerate manifold — were attacked by five independent probes (degeneracy-robustness, selection-rule-vs-bug, independent-resolvent, Nagaoka-character, positive-control). All 5 ran, reproduced across **four** numpy/scipy stacks. Both concerns **resolved**:

- **Concern 1 (bug?) — NO.** Four independent paths agree on ≈0: a hand decomposition `M=Σ_d (w_d²/(z−ε_d)) u_d u_dᵀ` matching the engine to 1e-42; a fully independent spectral-sum path bypassing `pair_sandwich`/`w_second_order` agreeing to <1e-41; the Löwdin recompute (`w_cross`); and a **live-instrument control** — the *same* dark-block `W` (raw norm 11.4 when Δ is pushed negative) gives 1.13 under random sandwiching and 11.4 under its own eigenvectors, but **1.7e-16 under the physical bond-pair projector** `PᵀWP`. The pipeline is provably alive; the zero is a property of the physical pair channel.
- **Concern 2 (degeneracy artifact?) — NO.** N=4's reference is non-degenerate; N=5's is 4-fold degenerate, but the d-annihilation and M≈0 are bit-invariant across all 11 references tested (each member, 5 random manifold rotations, the ensemble/density-matrix reference, the fully-polarized state). The N=5 χ₀ is the exact rational matrix giving `g_d·χ₀·g_d = 2 − 2 = 0` by construction (BLAS/version-independent).

## The mechanism is layered (the important finding)

- **N=4 (parent) — GENUINE dynamical decoupling null.** The dark CT states the gate restores carry essentially **zero one-band footprint** (Σ‖A_d‖² ≈ 8e-25; the one-band-weight spectrum is cleanly bimodal with an empty intermediate band, 61 retained / 0 / 9 dark). So the dark-mediated second-order vertex is machine-zero *even though the d-channel is fully supported*. The restored CT channel is empty — a real, strictly-stronger-than-static negative for the parent.
- **N=5 (doped) — FINITE-CLUSTER ILL-POSEDNESS, not physics.** The (N−2)=3-particle reference that feeds the doped read is a **pure S=3/2 fully-polarized Nagaoka ferromagnet** (one hole on the 4-site plaquette). Verified two independent ways: Probe D, and an independent main-agent recompute of S² in the one-band determinant space — the 3-particle ground manifold has S² = 3.75 for all four members (vs S=0 for the parent reference and S=1/2 for the N=5 ground manifold). A maximal-spin reference *structurally cannot host an inter-site spin singlet*, which is exactly why `χ₀·g_d = 0` exactly. The doped d-wave absence is therefore an artifact of the tiny cluster's high-spin ground state, not a statement about d-wave pairing.

## Bottom line

Gate 0 returns no positive, and the result is **real and reproducible** — not a bug, not a degeneracy-pick artifact. But it reads as a **finite-cluster wall**: the channel that matters for superconductivity (doped, d-wave) is decided by the 4-site cluster's Nagaoka high-spin ground state, which a lattice or larger cluster would not exhibit. **This does NOT license the expensive lattice / Paper-2 solver pipeline.** The honest next step before any pairing claim is to *escape the Nagaoka regime* — a larger cluster (e.g. a 2×2 plaquette block at a filling whose (N−2) reference is a low-spin singlet) or a properly constructed doped-singlet reference.

**For the PI's "non-recallable / AI-proposes-everything" bar:** Gate 0 is the rigorous, calibrated next step on the chosen path, and the parent-filling decoupling null is a genuine dynamical-frontier result. But the deliverable here is a *diagnosis of a finite-cluster obstruction*, methods-framed — it is **not** itself the non-recallable example. That example, if it exists, lives past a larger-cluster Gate-0 POSITIVE, or in a different target (the SQUID/YbZnGaO real-data track).

## Caveats

- Cosmetic: the engine prints N=4 as NULL and N=5 as MARGINAL (the latter because `min_eig(χ₀)=−3e-17` trips the healthiness gate), not "both MARGINAL". Non-load-bearing; all underlying numbers verified.
- The genuine-null (N=4) vs ill-posed (N=5) split, and whether the N=4 decoupling survives at the lattice level, cannot be settled from one 4-site cluster — only a larger reference resolves it.
