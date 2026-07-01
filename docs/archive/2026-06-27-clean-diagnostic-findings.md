# Clean breakdown diagnostic — findings (2026-06-27)

Follow-up to `2026-06-27-pi-prototype-progress-assessment.md`. The prototype headline
("fixed one-band projection drops 0.99→0.70 when doped") was shown to be partly circular
(the fixed orbital is built from N=1) and partly finite-size saturation. This replaces it
with single-particle quantities that are immune to both: the **Dyson (optimal-addition)
orbital** and its weight, computed from the exact fixed-(N,Sz) ground states.

Code: `src/cuo_downfold/analysis/orbital_diagnostic.py` (run via the `phase0.py` runner:
`PYTHONPATH=src python -m cuo_downfold.phase0`). Output: `results/2026-06-27_171535_clean-diagnostic/`
(original) and `results/2026-06-27_173201_phase0-selfcontained/` (self-contained reproduction).

## Definitions (per doping step N→N+1)

- `Z` — quasiparticle weight of the optimal single-hole addition.
- `F = Z / ||a_u†|Ψ_N⟩||²` — single-addition fidelity; `F=1` ⇔ the doped state is exactly
  one extra hole in orbital `u`. `A = 1−F` = configuration-adaptation index.
- `S` (full) vs `S_local` — orbital rotation between steps. Full `S` mixes real rotation
  with the 2-site bonding→antibonding k-filling; `S_local` removes the inter-cell phase.
- Dyson-orbital **ligand (oxygen) weight** — phase- and filling-independent.

## Results

| Model | step | Z | A=1−F | Dyson O-weight | S (full) | S_local |
|---|---|---|---|---|---|---|
| code3 (lumped d+L) | 1→2 | 0.65 | 0.35 | 0.20 | — | — |
| code3 | 2→3 (doping) | 0.43 | 0.34 | 0.17 | 0.00 | **0.998** |
| code1 (Cu₂O₇, explicit O) | 1→2 | 0.62 | 0.38 | 0.23 | — | — |
| code1 | 2→3 (doping) | 0.54 | 0.22 | **0.57** | 0.00 | **0.69** |

## What this changes

1. **The naive projection drop overstated the effect.** Full-cluster `S=0` is almost
   entirely 2-site bonding→antibonding k-filling, not local reorganization: `S_local`
   shows the local orbital is essentially **fixed** in the minimal model (0.998).
2. **The real signal is in the explicit-oxygen cluster, and it is the ligand weight.**
   In code1 the doped hole's optimal one-band orbital jumps to **57% oxygen** (from 23%),
   and the local orbital genuinely rotates (`S_local=0.69`). The minimal lumped-ligand
   model (code3) **misses** this — its local orbital barely moves.
3. **`A`/`F` is not monotonic in doping** — the single-particle quasiparticle is imperfect
   (~0.6–0.8) in *all* sectors. So "fixed one-band fails *specifically when doped*" is not
   cleanly supported by fidelity alone; the doping signature lives in the **Dyson oxygen
   weight** and **`S_local`**, not in `F`.

## Implications

- **The thesis survives, in refined form:** the doped-hole one-band orbital acquires
  majority-oxygen character and rotates locally — but this is real only with explicit
  oxygen structure, and is ~half the size the projection drop implied.
- **Basis (plan Q1):** the *too-minimal* lumped-ligand model hides the effect; the
  explicit-oxygen three-band (code1 / Hybertsen–Schlüter) is the right floor — consistent
  with the parameter anchor we chose. (Earlier worry was "full basis rigs it"; the data
  says the opposite risk — over-minimal basis hides it.)
- **Finite size is now the binding limitation, not fitting.** Two cells cannot separate
  local rotation from k-filling cleanly (hence the `S_local` workaround). A ≥4-cell cluster
  is needed to make `S`/`A` vs doping a clean, publishable curve.

## Next

- Re-anchor on Hybertsen–Schlüter parameters and sweep Δ_pd, reporting `A`, Dyson
  O-weight, and `S_local` vs charge-transfer character.
- Build a larger cluster (4 cells) to remove the finite-size confound on `S`.
- Then (and only then) the principled downfolding for term extraction.
