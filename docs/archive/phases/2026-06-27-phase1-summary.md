# Phase 1 Summary — Testing the actual novelty (the "compactness" claim)

**Date:** 2026-06-27
**Phase:** 1 (mechanism + the program's first real novelty test)
**Verdict:** **The per-site version of the new idea does not pay off — but it failed in a
very informative way that points at the right answer (the plaquette). The methodology built
along the way is solid and reusable.**

---

## 1. What Phase 1 was for (plain terms)

Phase 0 confirmed one thing: when you dope a cuprate, the added charge sits mostly on oxygen.
True — but that is **textbook physics** (Zhang–Rice, 1988). It is not the program's new idea.

The program's actual new idea is a **compactness claim**: the famous "beyond-Hubbard" correction
terms exist only because we force a *single fixed* orbital per copper; if we instead let the local
orbital **adapt** to how much charge is present, the model should get *simpler* (fewer correction
terms). Phase 1's job was to test that — honestly enough that it could fail.

## 2. What we actually did

1. **Fixed a measurement flaw first.** The old way of reading off the correction terms (fitting
   energies) turned out to be unreliable — the pair-hopping term could come out as *anything* from
   −3.6 to +3.8 and still "fit." We replaced it with **projection downfolding**, which reads each
   term straight off the exact Hamiltonian as a definite number.
2. **Built clean diagnostics** (the "Dyson orbital" tools) that measure the doped carrier's oxygen
   content without the circular-reasoning and small-cluster pitfalls Phase 0 had.
3. **Went to a bigger cluster** (a 4-copper chain) to check the small-cluster result wasn't an
   artifact.
4. **Pre-registered the compactness test** — froze the rules, the cutoffs, and the win/lose
   criteria *before* running, through **five rounds of adversarial review**, so a positive result
   couldn't be an artifact of choosing the rules after seeing the answer.
5. **Ran the compactness test** on the Cu₂O₇ cluster: build the fixed model and the adaptive model
   the same way and ask whether the adaptive one is genuinely simpler.

## 3. What we found

- **The terms are now trustworthy.** Projection downfolding gives the pair-hopping term as a single
  number (+0.033), versus the old fit's −3.6…+3.8. The "runaway" value was an artifact, not physics.
- **The biggest correction term is *between* coppers, not on one copper.** It's the
  nearest-neighbour repulsion V (about 1.7× the hopping). The pair-hopping and exchange corrections
  are tiny.
- **The doped carrier is ~57% oxygen** (clean, reproduced on both the small cluster and the 4-copper
  chain) — the real Zhang–Rice reorganization.
- **The adaptive per-site model gives *no* simplification.** Letting the orbital adapt to charge
  changes nothing: the model keeps exactly the same 4 local states, robustly, no matter how we set
  the knobs. The reason is direct: the oxygen physics lives **between** coppers (the V term, the
  Zhang–Rice singlet), and a *per-site* adaptation simply can't absorb something that lives between
  sites.
- **Three independent per-site constructions all broke on the shared "bridge" oxygen** (first a
  circular projection, then a singular orthogonalization, now zero simplification). They all say the
  same thing: the natural local object in the cuprates is the **plaquette** (a copper plus its ring
  of oxygens), **not the single site**.

A complete, plain-language re-check of all of the above lives in
`results/2026-06-27_192330_phase1-complete-test/` (8/8 checks pass).

## 4. Why it matters

- **The per-site version of the novelty is, honestly, spent.** On Cu₂O₇ it reduces to known
  extended-Hubbard / Zhang–Rice physics — exactly the "extended-Hubbard restated" null the
  pre-registration warned about. We reached that conclusion *through the frozen metric*, not by
  asserting it, which is the credible way to reach a null.
- **But the failure is a finding, not a dead end.** Every diagnostic now points the same direction:
  the right unit is the plaquette. That redirects the whole program rather than killing it.
- **The methodology is a genuine, standalone contribution.** "Don't extract effective-model terms by
  fitting energies — it's ill-posed; use projection" is a real lesson (many published downfoldings
  fit energies), and the diagnostics + the pre-registration discipline carry forward.

## 5. Solid vs. still open

**Solid:**
- The exact-diagonalization engine and the production Hamiltonians (independently cross-checked).
- Projection downfolding and the identifiability fix (trustworthy term values).
- The clean oxygen-content diagnostics (reproduced across clusters).
- The Cu₂O₇ compactness result (robust across every knob).

**Open:**
- **The real gate has not been run yet:** the **2×2 copper plaquette**, the smallest cluster where
  genuinely new (ring/plaquette) operators *can* exist. Cu₂O₇ was always only a wiring check.
- **The plaquette-as-unit construction** is not built yet — the natural next object given everything
  above.

## 6. Where the work lives

- **Code:** `src/cuo_downfold/` — `analysis/downfold.py` (projection downfolding),
  `analysis/orbital_diagnostic.py` (Dyson diagnostics), `analysis/adaptive.py` (adaptive basis),
  phase runners `phase1_compactness.py`, `phase1_chain.py`, `phase1_adaptive.py`.
- **Pre-registration:** `docs/2026-06-27-phase1-compactness-preregistration.md` (frozen, with the
  amendment banner) and the run findings `docs/2026-06-27-phase1-adaptive-cu2o7-findings.md`.
- **Runs (immutable):** `results/2026-06-27_181310_phase1-projection-downfold/`,
  `…_191256_phase1-adaptive-cu2o7/`, `…_192330_phase1-complete-test/`.

## 7. Bottom line and next step

**Phase 1 tested the program's actual new idea for the first time. The per-site form of it does not
win on Cu₂O₇ — it collapses to known physics — but it fails by pointing, consistently and three
different ways, at the plaquette as the right object.** The methodology fixes (trustworthy terms,
clean diagnostics, pre-registration) stand on their own.

**Next (a genuine fork):** (1) run the 2×2 plaquette with the per-site construction first, to close
the per-site case cleanly where ring operators *can* appear; or (2) pivot straight to a
plaquette-unit adaptive construction, which the accumulated evidence already favours. Either way,
the 2×2 plaquette is the next cluster.
