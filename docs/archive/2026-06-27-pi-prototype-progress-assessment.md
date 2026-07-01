# PI Prototype Progress — Assessment (2026-06-27)

Assessment of the three exact-diagonalization prototypes the PI generated with ChatGPT
(`code1.py`, `code2.py`, `code3.py`), reproduced by running each locally. These prototypes
are now archived under `pre-code/` and their results have since been reproduced by the
self-contained `src/cuo_downfold/` package (`results/2026-06-27_173201_phase0-selfcontained/`).
Companion to the project plan: `plans/2026-06-27-configuration-adaptive-downfolding-plan.md`.

## What was built

Three small fermionic exact-diagonalization codes (hole representation), each testing the
same hypothesis — *a fixed one-band orbital fails to describe the doped sector* — from a
different model:

| File | Model | Role |
|---|---|---|
| `code2.py` | 2 sites, each = compact + expanded orbital with pair-conversion c²↔e² | Atomic radial-relaxation layer (Hirsch dynamic-Hubbard style) |
| `code3.py` | 2 plaquettes, each = Cu d + ligand L orbital | Minimal charge-transfer Cu–O model |
| `code1.py` | Cu₂O₇: 2 Cu d + 7 O p (18 spin-orbitals) | Fuller three-band-like cluster |

Each: builds the full model, exact-diagonalizes in hole sectors N=1,2,3, projects onto a
fixed one-band orbital, fits a standard Hubbard model to undoped sectors, then tests whether
adding V, density-assisted hopping X, and pair hopping P rescues the doped sector.

## Reproduced results

| Model | Fixed-band projection undoped (N=1, N=2) | doped (N=3) | Hubbard fit → N=3 RMSE | +(V,X,P) → N=3 RMSE |
|---|---|---|---|---|
| `code2` orbital-relaxation toy | 1.00, 0.99 | 0.23 / 0.12 | 3.81 | ~3e-6 |
| `code3` minimal Cu–O (d+L) | 0.99, 0.98 | 0.52 / 0.38 | 0.46 | 0.026 |
| `code1` Cu₂O₇ three-band | 0.999, 0.998 | 0.70 | 1.55 | ~1e-13 |

**Robust qualitative finding (consistent across all three):** the fixed one-band orbital
captures undoped states well but breaks down in the doped sector; a Hubbard model fitted to
undoped sectors fails to predict the doped sector. This clears the plan's "Decision Gate 0"
(falsification test) — positively.

## Strong vs fragile

**Strong (fit-free):** the projection drop (0.99 → 0.70/0.52/0.23). A direct geometric
statement that the exact doped ground state leaves the fixed one-band subspace. This is the
clean headline result.

**Fragile (the attackable parts):**
1. **Eigenvalue-fitting is ill-posed — CONFIRMED quantitatively.** Matching a few eigenvalues
   (not eigenvectors or operator matrix elements) admits many parameter sets.
   Identifiability check (`results/2026-06-27_170000_fit-identifiability-check/`): 40 random
   starts, 39 reach near-perfect spectrum match (cost < 1e-6). Among those equally-good fits:
   - eps, t, U, V are pinned (std ≈ 0) — identifiable.
   - density-assisted hopping X ranges 0.023 → 0.178 (std ≈ its mean) — barely identifiable.
   - pair hopping P ranges **-2.93 → +2.98 (std 1.53)** — NOT identifiable, even sign-
     indeterminate. The dramatic P = -2.93 from the PI's single run is a starting-point
     artifact, not a discovery.
   - Physical reason: in a 2-site cluster, P mostly connects high-energy doubly-occupied
     configurations projected out of the low spectrum, so low eigenvalues barely constrain it.
   - Also U jumps 4.55 → 2.97 between the Hubbard and extended fits — parameters unstable to
     model choice, the signature of an ill-posed inverse problem.
   - **Fix:** fit eigenvectors / operator matrix elements, or use a projection-based
     Schrieffer–Wolff downfolding, instead of eigenvalues alone.
2. **Not apples-to-apples.** Extended model has 6 parameters vs 3; more knobs fit better by
   construction. Necessity (vs sufficiency-given-freedom) needs the pre-registered complexity
   metric and a principled downfolding.
3. **Inconsistent protocols / ad-hoc parameters.** The three scripts fit different sectors and
   states; none uses the locked Hybertsen–Schlüter parameters.
4. **Finite-size caveat at N=3.** In these 2-site/2-plaquette clusters the active space is
   nearly full at N=3; confirm the projection drop is not partly a small-cluster artifact.

## Implication for the plan

Phase 0 (premise falsification) is effectively done and positive. The real contribution now
shifts to **methodological hardening**:
- Replace eigenvalue-fitting with a principled downfolding (match operators / eigenvectors).
- Apply the complexity metric so the "terms are necessary" claim is fair.
- Diagnose and fix the runaway-P pathology (constrain / regularize the fit).
- Re-anchor parameters on Hybertsen–Schlüter.
- Use an independent, test-driven exact-diagonalization engine to reproduce and stress-test
  these three results rather than trust a single optimizer run.
