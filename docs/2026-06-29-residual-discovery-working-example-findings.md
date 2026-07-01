# Working upgrade example: residual-targeted operator discovery (AI-led, item 2)

**Date:** 2026-06-29
**Code:** [`cuprate_config_adaptive_check/discover_operators.py`](../cuprate_config_adaptive_check/discover_operators.py)
**Run log:** [`cuprate_config_adaptive_check/results/2026-06-29_operator-discovery/run.txt`](../cuprate_config_adaptive_check/results/2026-06-29_operator-discovery/run.txt)
**Engines reused (audited):** `cuo_engine.py` (`cuocu_H`, `oneband_H`), validated by `exp1`/`exp3`.

## What this is

The first **positive** demonstration of the AI-led-discovery half of the program: an autonomous loop
that takes a *naive model + reference data + an operator library* and decides **which beyond-Hubbard
operators are warranted** — by **out-of-sample generalization**, not in-sample fit. This is item 2 of
the methodology map (residual-targeted / symbolic-regression-style operator discovery), realized
algorithmically. Every prior methodology result was either human-pointed (diagnostic) or a negative;
this is a loop that reaches a known answer on its own.

## Setup

- **Reference ("data"):** exact low-energy spectrum of the Cu–O–Cu (`cuocu`) cluster, per hole sector,
  `K = {1:4, 2:6, 3:4}` (same convention as `exp1`/`exp3`).
- **Naive arm:** pure one-band Hubbard `{t,U}`.
- **Library:** real candidates `{V (nn density), X (density-assisted hop), P (pair hop)}` **plus 3 decoys**
  — equal-spin nn density, a spurious 3-body density term, and a fixed-seed random number-conserving
  Hermitian operator. Decoys have free parameters that *can* lower in-sample residual but are not physics.
- **Gate:** fit undoped sectors `N∈{1,2}`, score on the **held-out doped sector `N=3`**. Promote an operator
  only if it improves the held-out score by both a relative and an absolute margin; stop below a noise floor.

This gate is the operationalized **anti-fit-artifact** rule — the exact guard the config-adaptive negative
needed and the chat lacked.

## Headline result (canonical cuprate point, Δ=3) — PASS

The loop **discovers `V` and rejects `X`, `P`, and all three decoys**, reaching the program's audited
conclusion (`X`,`P` are overfitting artifacts for these clusters) without being told. The audit makes the
mechanism explicit:

| operator added to {t,U,V} | in-sample (fit N12) | held-out (predict N3) |
|---|---|---|
| `+X` | 0.0088 → 0.0038 (better) | 0.2735 → **0.5205 (WORSE = overfit)** |
| `+P` | 0.0088 → 0.0041 (better) | 0.2735 → **0.2766 (WORSE = overfit)** |

`V` improves held-out by 0.62; the best decoy by 0.006 — a **~100× margin**, so the verdict is robust to the
gate thresholds, not knife-edge. In the **Hubbard limit (Δ=100)** the loop correctly discovers **nothing**
(the noise-floor stop prevents chasing sub-noise structure). Both canonical points PASS against ground truth.

## What the regime sweep honestly shows (Δ = 0.5 → 100)

The clean `['V']` holds at the physical cuprate point (Δ≈3–4); elsewhere the picture is regime-dependent and,
importantly, the engine **tracks real physics** rather than failing:

- **Pure decoys are NEVER promoted, at any Δ.** The engine is never fooled by a null operator — its
  discrimination of physical-vs-spurious is robust.
- **Δ=2:** `V`+`P` discovered. `P` (pair-hopping) passes with a *large* margin (0.75→0.53), not threshold
  noise — pair-hopping genuinely turns on as charge fluctuations grow toward strong charge-transfer. The
  rigid "V-only everywhere" label was too strong; the true ground truth is regime-dependent.
- **Δ≤1 (strong CT):** even `V` worsens held-out — the one-band downfolding itself is breaking down (O not
  separable from Cu), and the loop correctly promotes **nothing** instead of manufacturing a fake fix.
- **Δ≥6 → Hubbard limit:** `{t,U}` increasingly suffices; nothing warranted.
- **`|X|` is nonzero throughout** (a joint fit would "find" it), yet the gate **never** warrants `X`:
  *large fitted magnitude ≠ real operator.* Discovery tracks generalization, not fit quality.

## Methodological insight: the gate must be physical

Generic **leave-one-sector-out cross-validation was tested and is worse** — it promotes decoys
(`decoy_rand` at Δ=0.5, `decoy_uu` at Δ=3, `X`+`decoy_rand` at Δ=10) because it averages over physically
different extrapolation directions. The **predict-doped-from-undoped** gate is the only one that rejects
every decoy at every Δ. The discrimination power comes from respecting the physics (doping transfer is what
a downfolded model must get right), not from a generic ML recipe.

## What is and isn't demonstrated (scope, honest)

- **Demonstrated (the hard, verifiable half — selection/discrimination):** an autonomous loop can take a
  model + data + a library *containing operators it is not told are wrong* and correctly separate warranted
  operators from overfitting artifacts via a physical out-of-sample gate — independently reproducing the
  program's audited negative and avoiding the fit-then-extrapolate trap by construction. This is a concrete
  **quality delta over the naive arm**: a naive joint fit "finds" `X`,`P` helpful; the gated loop rejects them.
- **Not yet (the generation half):** the library is still human-supplied (now including known-wrong decoys).
  True open-vocabulary discovery — an LLM/symbolic generator proposing operators nobody named — is the next
  layer (item 1). The selection engine here is the prerequisite that makes such generation trustworthy.

## Bottom line

A working, ground-truth-anchored example of AI-led operator discovery that gets the canonical case right,
rejects all null decoys, tracks genuine regime physics, and — most usefully — **demonstrates the
discrimination needed to avoid the exact mistake (fit-then-extrapolate) that the PI flagged.** The honest
limitation is regime-dependence and that the engine currently *selects* from a supplied library rather than
*generating* it.
