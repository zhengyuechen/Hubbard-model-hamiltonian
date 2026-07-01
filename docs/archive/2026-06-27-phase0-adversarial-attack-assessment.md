# Phase 0 — Adversarial attack (2026-06-27)

A deliberately hostile re-read of everything under `research-agents/Hubbard-model-hamiltonian`:
the plan, the three narrative `.md`s, and the `src/cuo_downfold/` package. Every claim below
was code-adjudicated. Reproductions and probes:
`results/2026-06-27_175438_adversarial-attack/` (`results.txt`, `probe_crosscheck_zrs_distribution.py`,
`probe_s2_corrected.py`). Env: `ds100quarto` (numpy 2.4.5 / scipy 1.17.1).

## Verdict

The **exact-diagonalization physics is correct and reproducible** — I rebuilt the Cu2O7
Hamiltonian with the package's own `fermion.py` engine and it agrees with the pipeline's
`clusters.py` to 1e-14 in every sector. The self-criticism in the existing reports (the
projection drop is partly circular; the fitted pair-hopping P is not a discovery) is sound and
reproduces. **But the Phase-0 "GO" is oversold**: the only signal that survives the project's
own corrections is textbook charge-transfer / Zhang–Rice physics — exactly the prior art the
plan promised to distinguish itself from — and the program's actual thesis (the complexity
metric) was never tested. Plus the test suite is dead and the one tested module is unused.

Severity-ranked findings:

---

### 1. (HIGH) The test suite cannot even be collected, and the only tested module is dead code

`tests/test_fermion.py` begins `from cuo_downfold import fermion, model`. There is **no
`model` module** (only a `models/` package), and `fermion.py` exports only
`creation/annihilation/number` — **not** `fixed_n_states` or `restrict`, which two of the three
tests call. So the module fails at import:

```
ImportError: cannot import name 'model' from 'cuo_downfold'
```

→ *zero* tests run. `.pytest_cache/v/cache/lastfailed` is `{}` (looks clean) only because nothing
was collected; `nodeids` lists a single test that can no longer import.

Worse: `fermion.py` — advertised in the package docstring as "a small, auditable fermionic
exact-diagonalization engine" — **is imported by nothing in the pipeline** (`grep` finds no
importer). The Phase-0 numbers come entirely from `clusters.py`, which has its *own* operators
and **no tests at all**. So the only tested module is unused, and the module that produces every
result is untested.

This directly contradicts `2026-06-27-phase0-report.md` §5, which lists *"The
exact-diagonalization machinery (independently re-derived and re-run; results reproduce)"* under
**Solid**. The machinery happens to be correct (finding below), but the project never had a
passing test establishing that — the verification was asserted, not run. (The
independent-verification `results.txt` item 5 honestly flags the engine is incomplete; that
caveat did not propagate to the headline report.)

### 2. (HIGH) The surviving "clean" signal is textbook Zhang–Rice / charge-transfer physics

After the project correctly retracts the projection drop and the P "discovery," the lone
positive Phase-0 result is: *the doped hole acquires majority-oxygen character* (Dyson O-weight
0.23 → 0.57). Computed fit-free, with no orbital choice at all (full ground state, hole count on
Cu vs O), it is even starker:

```
added hole N=1->2 (toward half-filling):  18% on O, 82% on Cu
added hole N=2->3 (doping past half):     86% on O, 14% on Cu
```

That contrast — the first hole below half-filling enters the Cu lower-Hubbard band, the doped
hole above half-filling enters the oxygen (charge-transfer) band — **is** the definition of a
charge-transfer insulator (Zaanen–Sawatzky–Allen 1985) and the Zhang–Rice singlet (1988). The
plan's own "novelty firewall" lists ZRS as prior art *to confront head-on*. Phase 0's GO evidence
does not distinguish the new framing from ZRS; it rediscovers it. Nothing here yet earns the
stated novelty ("does a charge-configuration-independent one-band local Hilbert space exist?")
beyond what ZSA/ZR already established 40 years ago.

### 3. (HIGH) The actual program thesis was not tested in Phase 0

The plan names the **complexity metric C** the "methodological keystone," to be *"frozen in
Phase 0 and reused unchanged."* It is never computed — not for the fixed model, not for the
adaptive model, not for anything. The fixed-vs-adaptive comparison (the entire "more compact at
equal accuracy" claim) is deferred to Phase 1. So the GO gate is passed on a *weaker, known*
result (oxygen character of the doped hole) than the program's real hypothesis, which remains
completely untested.

### 4. (MED) The sharpened claim — "fixed one-band fails *specifically when doped*" — is unsupported

The cleanest single-particle quantity, the single-addition fidelity F (= how well the doped
state is one coherent extra hole), is ~0.6–0.8 in **all** sectors. The adaptation index A = 1−F
is actually *lower* when doped (0.218) than "undoped" (0.385). The reports concede A/F is
non-monotonic — but that concession guts the headline mechanism: the only thing special about
the doping step is oxygen character (finding 2), i.e. ZRS, not a failure of the one-band picture
per se.

Also note the "undoped" label is loose: step 1→2 is *adding a hole to a nearly empty cluster to
reach half-filling*, not "the undoped insulator." There is no doping-free addition step on a
2-site cluster, so "undoped vs doped" is really "below vs above half-filling."

### 5. (MED) Two-Cu cluster: 3 doping points, near-degenerate ground state, no error bars

- The "doping axis" is exactly three points {0.5, 1.0, 1.5} holes/Cu. The headline 0.23→0.57 is a
  **two-point estimate**, which the reports admit ("need ≥4 Cu for a clean curve").
- The half-filled (N=2) ground state sits only **0.044** above a triplet of near-degenerate
  states; N=1 and N=3 are exact spin doublets. The whole diagnostic rides on one
  near-degenerate eigenvector.
- The numbers drift with parameters: at t_pp = 0.6 the doped O-weight moves 0.57→0.63 and
  S_local 0.69→0.59. Single parameter point, no robustness band.

### 6. (MED) Parameters are not the locked set, yet an HS-anchoring conclusion is drawn

Plan Q2 locks the **Hybertsen–Schlüter (La₂CuO₄)** set. The Cu2O7 run uses generic values
(Δ=3, t_pd=1, U_d=8, U_p=4, V_pd=0.5, in units of t_pd) — *not* HS. The assessment flags this,
but `2026-06-27-phase0-report.md` §4 nonetheless states the result *"confirms the earlier decision
to anchor on … Hybertsen–Schlüter parameters"* — a conclusion about HS drawn from a non-HS point.

### 7. (LOW) Promised Phase-0 deliverables partially unmet (and partly fine)

- Plan deliverable 1 asks to **verify the N=2 ground state is a ZRS-like spin-0 state** and to
  **cross-check CuO4 against brute-force dense diagonalization**. The singlet check actually
  *passes* (I computed ⟨S²⟩ = 0.0000 at N=2 for both clusters; doublets at N=1,3) — but it was
  never reported, and there is **no single-CuO4 cluster** in `clusters.py` at all, so the "CuO4
  sanity → Cu2O7" ladder and its dense cross-check were skipped.
- The identifiability demonstration is correct but easy: the 2-site effective spectrum is highly
  degenerate (N=1, N=3 have only 2 distinct eigenvalues each), so fitting 6 parameters to ~7
  independent numbers is nearly underdetermined — P being flat is somewhat baked in. The
  conclusion (eigenvalue-only fitting is ill-posed) still holds.

---

## What holds up (credit where due)

- **ED is correct**: `clusters.py` vs an independent `fermion.py` rebuild agree to 1e-14; all
  Hamiltonians are Hermitian and conserve N, Sz; N=2 is a true singlet.
- **The two retractions are real and reproduce**: projection drop is ~⅓ circular (0.52→0.72 on
  re-optimization); pair-hopping P spans −2.9…+3.0 across equally-good fits (not identifiable).
- **Honesty of the existing reports** is mostly good — they self-flag the circularity, the
  non-identifiability, the finite-size limit, and (in the verification log) the broken engine.
  The overstatements are concentrated in the consolidated `phase0_report.md` §4–§5.

## Bottom line for the PI

Phase 0 establishes one defensible fact — *the doped-hole effective orbital gains majority-oxygen
character on a 2-Cu cluster* — which is correct but is textbook charge-transfer/ZRS physics, not
yet the program's novelty. Before "GO" is load-bearing: (a) fix or delete the test suite and put
`clusters.py` under test (or wire in `fermion.py`); (b) compute the frozen complexity metric C on
*something* so the central thesis is actually probed; (c) re-run on the locked HS parameters; and
(d) get to ≥4 Cu so the one signal that survives is a curve with error bars rather than a
two-point, near-degenerate, parameter-sensitive estimate. The framing's value still rests on the
fixed-vs-adaptive *compactness* claim, which Phase 0 has not tested.
