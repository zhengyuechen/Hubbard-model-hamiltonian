# In-hand analyses on the Emery ladders (2×2/2×3/2×4) — spin gap, chemistry, pairing structure

**Date:** 2026-07-01 · No larger clusters run. **Records:** `records/2026-07-01_125657_pair-binding/` (Tier 0, from saved data) and `records/2026-07-01_132528_observables/` (Tier 1). **Code:** `dmrg_observables.py`.
**block2 operators validated against exact ED** before use: density (1pdm), `S_i·S_j` (singlet consistency + block2 ⟨S²⟩=0), singlet bond-pair correlation (matched a 4-spin-orbital ED to 6 digits).

## Tier 0 — free, from data already computed

**Spin gap (parent, singlet–triplet):** 0.0704 (L=2) → 0.0574 (L=3) → 0.0503 (L=4). Finite and *flattening* (decrements −0.013, −0.007) ⇒ a finite ladder spin gap, the rung-singlet/RVB regime — the textbook **precursor to hole pairing** (Dagotto–Rice).

**Chemical potentials:** μ₁=E(N+1)−E(N), μ₂=E(N+2)−E(N+1) ≈ 3.4–4.3 ≈ the charge-transfer scale Δ=3.6 ⇒ these are **charge-transfer** insulators. Note μ₂−μ₁ ≡ E_b (the pair-binding energy) — Tier 0b is not independent of the binding result, it re-expresses it: positive compressibility gap ⇒ no pairing instability yet.

## Tier 1 — cheap observables on the in-hand ladders

| cluster | Cu | ⟨S·S⟩ₙₙ (parent) | doped→O | doped→Cu | pair density /bond | **d-wave off-diag /pair** | s-wave off-diag /pair |
|---|---|---|---|---|---|---|---|
| 2×2 | 4 | −0.386 | +1.51 | +0.49 | 0.305 | **0.0182** | −0.0045 |
| 2×3 | 6 | −0.332 | +1.55 | +0.45 | 0.340 | **0.0080** | +0.0021 |
| 2×4 | 8 | −0.311 | +1.47 | +0.53 | 0.316 | **0.0022** | +0.0021 |

**1. Doped holes go onto oxygen (Zhang-Rice).** Of the 2 added holes, ~1.5 (≈75%) land on O, ~0.5 on Cu — consistent across all three ladders. The doped carriers form O/ligand (ZR-singlet) states, not Cu d⁸: the three-band model is behaving as cuprate physics requires. Robust local quantity, trustworthy at this size.

**2. Antiferromagnetic parent.** NN Cu–Cu ⟨S·S⟩ ≈ −0.31 to −0.39, weakening monotonically with length — the spin-gapped AFM ladder, consistent with Tier 0's finite spin gap.

**3. Off-diagonal pair coherence — UNDERPOWERED / UNRESOLVED (see Correction below).** Splitting the pair correlation into diagonal (density) and off-diagonal (coherence) as Direction 1 did: the pair *density* per bond stays ~constant (0.30–0.34). The **per-pair** off-diagonal d-wave coherence reads 0.0182 → 0.0080 → 0.0022, but that "collapse" is an artifact of a quadratically-growing denominator (`n_bonds·(n_bonds−1)` = 12 → 42 → 90): the **raw** off-diagonal d-wave is 0.219 → 0.337 → **0.201 — non-monotonic**, so the data support no monotone size trend at all. More fundamentally, a single lumped scalar cannot distinguish quasi-condensed power-law d-wave pairing from exponential no-pairing on a quasi-1D ladder — that requires `P(r)` vs `r` and an exponent/ξ, which were **not** computed. This measurement does **not** establish decaying coherence.

## The coherent picture

Doped holes correctly form O/ZR states and the parent is AFM with a finite rung-singlet spin gap. The **pairing channel is unresolved** by this data (see Correction). The honest statement is symmetric: **consistent with no d-wave pairing, but equally consistent with quasi-condensed power-law d-wave pairing that three doping-confounded clusters and one lumped scalar cannot resolve.** This does **not** extend Direction-1's null into the pairing channel — it fails to measure the discriminating quantity.

## Honest boundary

The **local** claims stand (hole location, spin gap, near-neighbor spin correlation — quantities that converge before finite size bites). The **pairing** claim does not: what is solid is only that there is **no large, growing coherent d-wave signal** and that **two holes do not bind at these sizes — which for short open-boundary clusters is what a *pairing* system also shows** (edge-localization of the single-hole reference biases E_b positive). Resolving the tie needs `P(r)`-vs-`r` with the d-form factor (power-law vs exponential) against a single-band ladder control — the `P(r)` and M-convergence parts are computable in-hand on 2×4; only the control needs a new run.

## Correction (2026-07-01, adversarial review)

This writeup originally claimed "genuine pairing coherence collapses with size… no emergent d-wave coherence… extends the disciplined negative into the pairing channel." That **overstated** the evidence and contradicted its own upstream source (`2026-07-01_dmrg-pair-binding-first-results.md`, which calls E_b "unresolved"). The specific failures: (1) the "collapse" was manufactured by a quadratically-growing per-pair denominator — the raw off-diagonal d-wave is non-monotonic (0.219→0.337→0.201); (2) a lumped scalar cannot distinguish power-law from exponential `P(r)` on a quasi-1D ladder, and `P(r)` vs `r` / a single-band control were never computed; (3) the three clusters span a 2× doping sweep (δ = 50→33→25%), confounding "size" with "doping"; (4) the binding half is *unresolved*, not negative, and OBC biases E_b positive so E_b>0 is consistent with binding; (5) correlation tails were not M-converged (measurement MPS M=1500) even where energy is 10⁻¹⁰; (6) 2×2 is a degenerate 4-site plaquette, leaving two real points. The corrected verdict is **unresolved**, matching the binding doc. The local claims (ZR hole location, AFM correlations) are unaffected.

## Artifacts
- `records/2026-07-01_132528_observables/observables.json` + `observables_summary.csv` — full per-site densities, per-bond spin/pair correlations
- `records/2026-07-01_132528_observables/observables_summary.png` — coherence collapse + oxygen-doping panels
- `dmrg_observables.py` — validated-operator measurement script
