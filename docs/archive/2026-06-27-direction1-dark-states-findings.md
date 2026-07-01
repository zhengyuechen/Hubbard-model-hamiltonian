# Direction 1 — do the one-band-dark states carry hidden pairing? (no, on Cu4O12)

Inverts the Phase-2 conditioning gate: instead of discarding the one-band-dark charge-transfer (CT)
states (those with ~zero one-band weight that made `M` singular), characterize them. On the Cu4O12
eigenstates already in hand (HS set), split the low-energy manifold into one-band-**retained**
(proj > 0.5) vs **dark** (proj < 0.1) and compare d-wave pairing, charge, spin, and oxygen character.
Runs: `results/2026-06-27_225156_direction1-dark-states/` and `…_225736_…-pairsplit/`; code
`cuo_downfold.dark_states`.

## Result — the apparent pairing signal is a density artifact

A first pass looked promising: the lumped d-wave pair correlation is larger in the dark states
(N=5 doped: 2.38 vs 1.41). But splitting it into the diagonal pair *density* and the off-diagonal
pair *coherence* (the real pairing measure), and resolving d-wave vs s-wave, removes it:

| sector | group | diag (density) | **off-diag d-wave** | off-diag s-wave | spin (NN Cu) |
|---|---|---|---|---|---|
| N=4 | retained | +0.88 | **+0.009** | −0.026 | −0.001 |
| N=4 | dark | +1.72 | **−0.235** | +0.281 | −0.138 |
| N=5 | retained | +1.41 | **+0.005** | −0.005 | +0.002 |
| N=5 | dark | +2.38 | **−0.015** | +0.029 | −0.146 |

- The dark states' larger lumped pairing is **entirely the diagonal density** (CT states carry more
  Cu hole-pair density) — trivial hole-count, not pairing.
- The **off-diagonal d-wave coherence** (genuine pairing) is **~0 in both groups, and negative in the
  dark states**; the small off-diagonal that exists is **s-wave**, not d-wave. No hidden d-wave
  pairing is being deleted by the one-band model.
- The only robust difference: dark states are **oxygen-rich and more antiferromagnetic** (spin −0.15
  vs ~0) — expected CT/localized character, not a superconducting signal.

## Verdict and caveat

**No breakthrough.** The "deleted states superconduct" scenario does not hold on Cu4O12 — the apparent
signal was a pair-*density* red herring, caught by the diagonal/off-diagonal and d/s split (the same
skepticism that killed the runaway `P`, the ligand-"ZRS", the singular downfold, and the `V/t` drift —
a fifth would-be false positive).

**Bounded, not clean:** the off-diagonal coherence is ~0 in the *retained* states too — 4 coppers is
too small to host pairing off-diagonal long-range order in either group. So this does not *refute*
hidden pairing; it shows the in-hand static data cannot resolve it. The dark states' possible role in
superconductivity, if any, would be **dynamical** (mediating the retarded interaction — Direction 2)
and would need a **larger** cluster to see pairing coherence at all.

## Implication for the program

Direction 1 was the cheapest, highest-in-hand-upside bet; it returned a null. That leaves: (2) the
**dynamical** effective interaction (`U(ω)`, `χ(ω)`) — the one place "beyond-Hubbard" could still
matter for SC, but it needs new computation *and* a larger system for pairing; or (3) turn the proven
identifiability/conditioning gates on the field's active claims (e.g. nickelate downfolds) — highest
probability of *a* new positive. Otherwise the disciplined negative program is complete and the paper
is the deliverable.
