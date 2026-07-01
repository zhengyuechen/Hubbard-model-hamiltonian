# Phase 0 Report — Does a "fixed one-band orbital" exist for cuprates?

**Date:** 2026-06-27
**Phase:** 0 (falsification test — the cheap go/no-go before committing to the program)
**Verdict:** **Qualified GO.** The one result that survives the project's own corrections —
*the doped hole's effective orbital becomes majority-oxygen* — is correct and reproduces, but it
is textbook charge-transfer / Zhang–Rice physics (Zaanen–Sawatzky–Allen 1985; Zhang–Rice 1988):
the prior art the plan set out to go *beyond*. The program's actual novelty — that forcing a
fixed one-band basis generates the beyond-Hubbard terms as a *compression residue*, judged by the
frozen complexity metric — was **not** probed in Phase 0 and is the real gate. So Phase 0 confirms
the known *precondition*, not the new claim.

> *Revised 2026-06-27 after the adversarial review `2026-06-27-phase0-adversarial-attack-assessment.md`,
> whose findings I verified and largely accept. Two prototype headlines (the projection "collapse"
> and the pair-hopping "discovery") were already retracted in §4; the §4–§5 overstatements it
> flagged are corrected below.*

---

## 1. The big picture, in plain terms

High-temperature superconductors (cuprates) are built from copper–oxygen layers. The real
physics involves copper *d* orbitals and oxygen *p* orbitals all mixing together — too
complicated to simulate for large systems. So for 30+ years people have used a drastic
simplification: pretend each copper site has **one effective orbital** that can hold 0, 1,
or 2 electrons (the "one-band Hubbard model"). Almost all large-scale cuprate theory rests
on this shortcut.

The shortcut hides an assumption that is rarely stated out loud:

> **There exists one fixed "effective orbital" that works no matter how many electrons are
> on the site** — empty, half-full, or full all use the *same* orbital.

This project asks a sharp question: **is that assumption actually true?** If the best
effective orbital secretly *changes* when you add or remove electrons (i.e. when you "dope"
the material), then forcing a single fixed orbital is wrong — and the price you pay shows up
as a mess of extra correction terms in the model.

An analogy: describing a simple circular motion is easy in the right coordinates, but if you
insist on the wrong coordinates you get a tangle of extra terms. The claim is that the
famous "beyond-Hubbard" correction terms might be exactly that kind of artifact — the cost
of using a fixed orbital that doesn't fit.

**Phase 0's job** was the cheapest possible reality check: before building anything big, just
find out whether the effective orbital really changes with doping. If it doesn't, the whole
premise collapses and we stop.

---

## 2. What was actually done

Three small "toy" copper–oxygen systems were built and solved *exactly* (no approximations),
each looking at the same question from a different angle:

| Model | What it captures |
|---|---|
| **d+L plaquettes** | Each copper lumped into one copper orbital + one combined oxygen orbital (the most stripped-down version) |
| **Cu2O7** | Two coppers with all **seven** individual oxygens kept explicit (closest to the real three-orbital picture) |
| **orbital-relaxation toy** | A separate effect — the copper orbital itself breathing in/out — set aside for later |

For each, we computed the exact quantum states for the undoped case and the doped case, then
tested how well a fixed one-band picture describes them. Work was done on a laptop in seconds.

Three successive tests were run, each more careful than the last:

1. **Projection test (the prototype's original).** Build the effective orbital from the
   undoped system, then measure how much of the doped state still "fits" it.
2. **Identifiability test (a stress test we added).** The prototypes claimed to *fit* the
   extra correction terms. We checked whether those fitted numbers are trustworthy.
3. **Clean orbital test (the proper diagnostic we built).** Measure directly whether the
   *best* effective orbital changes with doping, using quantities that can't be fooled by
   the artifacts that contaminate test 1.

---

## 3. What we found

**Finding A — the dramatic "drop" was partly an illusion.**
The prototype reported that the fixed-orbital description, near-perfect when undoped (~0.99),
"collapses" when doped (down to ~0.52–0.70). Impressive-looking — but largely an artifact:
- The fixed orbital was *built from the undoped case*, so of course the doped case looks bad.
  When we re-pick the best orbital for the doped case, the score recovers a big chunk
  (0.52 → 0.72). About a third of the "collapse" was just an unfair comparison.
- The rest was mostly a small-system effect (with only two coppers, the extra hole is forced
  into the "other" combination — a counting artifact, not deep physics).

**Finding B — the claim of "discovering new terms" does not hold up.**
The prototypes fit beyond-Hubbard correction terms (notably a "pair-hopping" term *P*) and
reported specific, dramatic values. We re-ran the fit from 40 random starting points: 39 of
them matched the data essentially perfectly, yet the pair-hopping term came out **anywhere
from −2.9 to +3.0** — it couldn't even agree on the sign. In other words, **the data does not
pin down that term at all**; the headline value was an accident of one optimizer run, not a
discovery. (The simple terms — energies, repulsion — *were* pinned down and are trustworthy.)

**Finding C — but the real effect IS there, once measured correctly.**
Our clean test asks directly: when you dope, what is the *best* orbital the new hole goes
into, and how much oxygen is in it? Result, in the realistic explicit-oxygen model:

> The doped hole's best orbital is **57% oxygen** — up from **23%** in the undoped case.

That is a real, large, artifact-free reorganization: the doped charge lives mostly on oxygen,
not copper (this is the famous "Zhang–Rice" physics). Crucially, the **over-simplified**
lumped-oxygen model *misses this entirely* — you need the explicit oxygens to see it.

---

## 4. Why this matters

- **The premise's *precondition* is confirmed.** A fixed one-band orbital is an imperfect
  description, and the imperfection is concentrated in how the doped charge spreads onto oxygen.
  But this *is* charge-transfer / Zhang–Rice physics — known since the 1980s — so it is a green
  light to *run the real test* (next bullet), not yet evidence for the program's novelty.
- **The novel claim is still untested.** Phase 0 never computed the frozen complexity metric or
  the fixed-vs-adaptive *compactness* comparison — the program's actual thesis (that the
  beyond-Hubbard terms are the residue of forcing a fixed basis). The plan scopes that to Phase 1,
  so this is by design; but it means "GO" currently rests on known physics, and the compactness
  test is the load-bearing gate.
- **But honesty changed two headlines.** "The fixed picture collapses when doped" was
  overstated, and "we discovered new terms" was not real. Reporting these plainly is what
  keeps the eventual paper credible — a referee would have found both immediately.
- **It tells us which model to use.** The stripped-down lumped-ligand model hides the effect; the
  explicit-oxygen model shows it — so explicit oxygens are required. *(Caveat: the Cu₂O₇ run used
  generic parameters, not the locked Hybertsen–Schlüter values; the HS run is still owed. The
  earlier wording — "confirms the decision to anchor on HS" — overstated this and is retracted.)*
- **It re-pointed the bottleneck.** The original worry was "our fits aren't rigorous." That's
  now diagnosed. The real remaining limitation is **system size**: two coppers are too few to
  cleanly separate genuine orbital change from small-system counting effects.

---

## 5. What is solid vs. what still needs work

**Solid:**
- The exact-diagonalization *physics* is correct: `clusters.py` reproduces independently (an
  independent `fermion.py` rebuild agrees to 1e-14), all Hamiltonians conserve N and Sz, and the
  N=2 ground state is a true singlet (⟨S²⟩ = 0.0000 — the ZRS-like spin-0 check the plan asked
  for, now reported). *Process gap (flagged by the review):* the formal test suite
  (`tests/test_fermion.py`) is broken (imports a non-existent `model`), the advertised `fermion.py`
  engine is unused by the pipeline, and `clusters.py` has no unit tests. The physics is verified;
  the *automated* verification is not.
- The clean diagnostic (oxygen-weight of the doped orbital) — artifact-free and decisive.
- The negative result on term-fitting (pair-hopping is not determined by the data).

**Still open (carried into Phase 1):**
- **The actual thesis.** Compute the frozen complexity metric and the fixed-vs-adaptive
  compactness comparison — the novel claim, untested so far.
- **Bigger cluster + error bars.** ≥4 coppers to turn the two-point, near-degenerate,
  parameter-sensitive estimate into a converged curve with a robustness band.
- **Locked parameters.** Re-run on the Hybertsen–Schlüter set and sweep Δ_pd for the failure map.
- **Tests.** Fix or delete `tests/`; put `clusters.py` under test (or wire in `fermion.py`).
- **Skipped sanity ladder.** Add the single-CuO₄ cluster + dense cross-check the plan specified.
- **Proper term extraction.** Replace fragile fitting with a principled projection downfolding.

---

## 6. Where the work lives

- **Code (self-contained package `src/cuo_downfold/`):** `models/clusters.py` (cluster
  Hamiltonians), `models/effective.py` (the one-band models people fit),
  `analysis/fixed_orbital.py` (projection test + circularity check),
  `analysis/identifiability.py` (fit-trustworthiness test), and
  `analysis/orbital_diagnostic.py` (the clean Dyson diagnostic). One runner,
  `phase0.py`, reproduces every Phase-0 number: `PYTHONPATH=src python -m cuo_downfold.phase0`.
  The original exploratory prototypes are archived in `pre-code/` and are not used.
- **Detailed technical notes:** `2026-06-27-pi-prototype-progress-assessment.md` (prototype
  assessment + the identifiability result) and `2026-06-27-clean-diagnostic-findings.md`
  (the clean diagnostic, with numbers).
- **Reproducible run records:** `results/2026-06-27_173201_phase0-selfcontained/` (the canonical
  self-contained run), plus the earlier `results/2026-06-27_170707_independent-verification/` and
  `results/2026-06-27_171535_clean-diagnostic/`.

**Bottom line:** the exact-diagonalization is correct and we have a clean, artifact-free way to
measure the *known* part (the doped hole's oxygen character). What Phase 0 has **not** done is
test the program's novelty — the fixed-vs-adaptive compactness / complexity-metric claim — which
remains the load-bearing gate. Proceed to Phase 1 with that as the priority: compute the
complexity metric on the locked Hybertsen–Schlüter parameters, with a tested `clusters.py`, ≥4 Cu
and a robustness band — not merely "a bigger cluster + parameter map."
