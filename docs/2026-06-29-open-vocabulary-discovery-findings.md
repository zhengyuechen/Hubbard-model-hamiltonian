# Generation half (item 1): open-vocabulary operator discovery — findings

**Date:** 2026-06-29
**Code:** [`cuprate_config_adaptive_check/discover_generative.py`](../cuprate_config_adaptive_check/discover_generative.py)
**Run log:** [`results/2026-06-29_operator-discovery/generative_run.txt`](../cuprate_config_adaptive_check/results/2026-06-29_operator-discovery/generative_run.txt)
**Builds on:** the selection half, [2026-06-29-residual-discovery-working-example-findings.md](2026-06-29-residual-discovery-working-example-findings.md)

## Goal

Remove the human-supplied operator library: have the machine **generate** the candidate operators from a
grammar, then select with the same out-of-sample doping gate. This is the step where "rediscovery could
become discovery." Two new pieces were needed beyond the selection half:

1. **A generator** — enumerate operators from a grammar (Hermitized, number-conserving products of hops
   and densities on the 2-site space, degree ≤ 2), de-duplicated to an independent basis, with the naive
   `{t,U}` + chemical-potential directions removed.
2. **A null-calibrated gate** — 200 random meaningless number-conserving operators run through the same
   exam; a real candidate is promoted only if its held-out improvement beats the best random one. This is
   the defense against the look-elsewhere effect (with many candidates, the best beats the exam by chance).

## The central finding: the operator basis is itself a hidden assumption

**Naive open vocabulary fails.** A generator that imposes only spin-flip (Z₂) symmetry splits the physical
`V = n_i·n_j` across two spin-channel density operators. Individually neither generalizes (one *helps* the
held-out exam by +0.003, the other *hurts* by −0.003), so greedy one-at-a-time selection promotes
**nothing** at Δ=3. Even a joint fit of the split pieces generalizes worse (held-out 0.47) than the single
physical V (0.27): the symmetry that locks the two spin channels to equal weight is a
**generalization-helping constraint** that the finer basis throws away. More freedom → worse transfer.

**The fix is to encode the reference's true symmetry.** The Cu–O reference is SU(2) spin-rotation
invariant. Building the vocabulary from SU(2) scalars `{n_i, n_j, hop, S_i·S_j}` makes `V = n_i·n_j` a
single operator. Then at Δ=3 the null-calibrated greedy gate **discovers exactly V** (`ni*nj`,
held-out 0.89 → 0.27), and the null floor correctly **rises** from 0.012 to 0.196 after promoting V —
because random junk can now overfit the smaller residual — so every further candidate (including the real
`(S_i·S_j)²`) is vetoed. 200 random nulls and 5 other structured operators are all rejected. Hubbard limit
(Δ=100) → discovers nothing.

**The recursive point:** the method built to find hidden assumptions in a Hamiltonian *itself* has a hidden
assumption — the operator basis / symmetry of its candidate generator. Get it wrong (under-symmetrize) and
the engine silently fails to find physics that is plainly there. This is a genuine, slightly uncomfortable
result about automated discovery, not a bug.

## Honest limitations (regime sweep, SU(2), null-calibrated)

| Δ | discovered | note |
|---|---|---|
| 1 | nothing | one-band downfold breaking down (O not separable) |
| 2 | V, (S_i·S_j)² | V + a real-but-marginal extra operator |
| 3 | **V** | clean |
| 4 | **V** | clean |
| 6 | density-assisted hop | not V; a marginal operator clears the floor |
| 100 | nothing | Hubbard limit |

The clean "V only" result holds **only at the canonical cuprate point (Δ=3–4)**. Elsewhere the gate
surfaces additional operators that *do* beat the random-null floor — these are real operators of genuinely
ambiguous physical status (real-but-marginal, exactly like `P` in the item-2 sweep), **not** random decoys
fooling the gate. So even null-calibrated open-vocabulary discovery stays **regime-dependent**; it is not
clean everywhere.

## What is and isn't demonstrated

- **Demonstrated:** the machine can generate its own candidate vocabulary and the null-calibrated gate can
  recover the one warranted operator (V) at the physical operating point while rejecting 200 random nulls
  and the structured alternatives — *provided the generator encodes the reference's symmetry*. The
  multiple-comparisons discipline (null floor rising after each promotion) is real and visible.
- **Not (and this is the headline caveat):** open-vocabulary discovery is **not** a robust black box. It is
  sensitive to the candidate basis (a hidden assumption), and away from the canonical point its promotions
  become physically ambiguous. "Rediscovery → discovery" is reachable but conditional, not automatic.

## Bottom line

A working open-vocabulary discovery that recovers V from a machine-generated vocabulary at the canonical
cuprate point — and, more valuably, a clear demonstration that the discovery engine's own operator basis is
a hidden assumption that can make it silently fail. The honest scientific deliverable here is the *caveat*
as much as the success: trustworthy automated discovery requires symmetry-aware generation and stays
regime-dependent.
