# Hubbard-model-hamiltonian

Configuration-adaptive downfolding of copper–oxide Hamiltonians — testing whether a fixed
one-band (Hubbard) description of the cuprates is valid, and diagnosing **where and why it
fails**, as the groundwork for an AI-assisted discovery of the minimal beyond-Hubbard model.

## Status (2026-06-27)

- **Phase 0 (falsification) — Qualified GO.** The *precondition* of the idea holds and
  reproduces: the doped carrier's effective orbital becomes majority-oxygen and rotates
  relative to the parent. But that is **known charge-transfer / Zhang–Rice physics**
  (Zaanen–Sawatzky–Allen 1985; Zhang–Rice 1988) — the prior art the project must go *beyond*.
- **Eigenvalue-fitting shown ill-posed.** The prototype "discoveries" (projection collapse,
  pair-hopping value) were retracted: pair hopping is unidentifiable from eigenvalues. Replaced
  by **Dyson-orbital diagnostics** (oxygen weight, quasiparticle weight Z, adaptation index).
- **Phase 1 compactness test — pre-registered, frozen, and run on Cu₂O₇.** Construction corrected
  during the run (v6: ZR + orthogonal complement; k=1≡fixed verified). **Cu₂O₇ verdict: MARGINAL** —
  the per-site adaptive basis collapses to the fixed one (`d_loc=4` robust across `k` and `w_min`);
  the doped carrier's oxygen character is inter-site, not on-site, so a per-site basis offers no
  compactness gain. Three independent per-site constructions have now broken on the bridge oxygen →
  **strong signal that the adaptive unit is the plaquette.** Confirmed directly on the full **Cu₄O₁₂**
  plaquette (sparse Lanczos, 201k-state doped sector, symmetry-clean): the doped hole is oxygen-rich
  (81%, *edge-inflated* — 63% on terminal O absent in the bulk) and **uniformly delocalized over the
  plaquette by symmetry** (not d-wave) — a plaquette object, not site-local.
- **Phase 2 (operator hunt) — done: "extended-Hubbard confirmed."** On Cu₄O₁₂, after gating out an
  ill-posed full-sector downfold and matching the conditioning-clean low-energy sub-manifold, the known
  extended-Hubbard / t–J vocabulary **fully spans** the effective model (weight outside it ≈0): **no
  detectable novel operator.** Leading `t`, `U≈9–10t` are pinned and cuprate-typical; finer couplings
  only weakly determinable; an apparent doping-dependence **failed** the robustness check (truncation
  artifact, not the configuration-adaptive signal). Three guards each stopped a false claim — no
  manufactured discovery. *Weakened null:* a clean sub-manifold can't rule out operators acting outside
  the low-energy block (needs a larger, better-conditioned calculation). **Verdict frozen** after a
  dictionary audit (full pre-registered `V_known` incl. `P′`, `X′`, 3-site — all ≈0, R2 still ~0) and a
  **joint cross-sector fit**: one shared extended-Hubbard model + per-sector chemical potential fits
  N=3,4,5 to **0.8%** → **filling-INDEPENDENT**, the configuration-adaptive hypothesis cleanly
  disconfirmed.
- **Program decision (2026-06-27): pause and consolidate into a paper.** The novelty premise came back
  negative at three coherent checkpoints (ZRS → inter-site V → extended-Hubbard), so Phases 3–4
  (operator-structured solver; high-Tc) are **dropped/rescoped** — their payoff premise is spent. The
  deliverable is reframed to a **methods + gated-negative paper** (identifiability: projection vs
  eigenvalue-fit; the `min-eig(M)` conditioning gate; the bounded "extended-Hubbard confirmed" result +
  validity map). See [paper plan](docs/2026-06-27-paper-plan-methods-and-negative-result.md).
- **Direction 3 / Phase A reopened (2026-06-28): nickelate negative-Δ extension — frozen, not yet run.**
  Extends the failure-map Δ-axis through zero into negative charge-transfer (the RNiO₃ regime the map
  points to); same cluster and gates, only `Delta` changes. The hunt for a *positive* (one-band genuinely
  required). See [nickelate pre-registration](docs/2026-06-28-nickelate-negative-delta-preregistration.md).
- **Path 2 pivot (2026-06-28): honest harness first, then multi-orbital nickelate.** Adversarial review
  showed the single-orbital negative-Δ design was structurally biased (tautological measurable arm;
  operator arm not implementable as "reused gates"; conditioning arbiters discarded). Building a
  calibrated measurement harness (validated on a known-null + a synthetic known-positive) before
  applying it to a two-e_g + Hund nickelate. See
  [harness pre-registration](docs/2026-06-28-honest-harness-calibration-preregistration.md).
- **Harness built and VALIDATED (2026-06-28).** `src/cuo_downfold/harness.py` + `tests/test_harness.py`
  — 11 tests green: known-null reproduces Phase-2 to ≤0.05%, 3- and 4-body known-positives detected and
  recovered, downfold-stress and end-to-end generate→detect pass (no fallback). Body-order finding:
  genuine 4-body exists only at N=4, so "no ring/plaquette" is vacuous at N=3,5 (manuscript caveat). The
  instrument is done; next is **Step 2** — the multi-orbital nickelate, run through it,
  *compute-don't-extrapolate*. See [harness-validation-findings](docs/2026-06-28-harness-validation-findings.md).
- **Multi-band bets both closed on measured reasons (2026-06-28); ship the cuprate paper.** Two
  new-result attempts hit the *same* finite-cluster wall: the nickelate is feasibility-capped (2-Ni
  bond-only, no plaquette) and the CT-reframe is vacuity-capped (measured retained k=64 < the ~107 the
  complete-≤2-body non-vacuity needs). A multi-band *operator-content* verdict needs k≳107, beyond 4-site
  ED → a larger-method (DMRG/DMET/HPC) program. This boundary is now named in the paper's discussion
  ("the multi-band frontier"). The cuprate paper (one-band bounded null + identifiability/conditioning
  methods + validated harness + finite-size caveats) is the rigorous, complete result this toolkit
  supports — **finalize and ship.**
- **Two cheap toolkit results added to the paper (2026-06-28).** (1) *U_d-anomaly resolved:* the doped
  R1-rises-with-U_d "surprise" survives a construction-independent **U-dependent** ZR orbital (R1
  0.08→0.57; orbital oxygen weight 0.30→0.66) → it is **physics, not a static-orbital artifact**,
  mechanistically the inter-site (shared-oxygen) reorganization — now an explained robust finding, not an
  unexplained caveat (`results/…_ud-anomaly-adaptive-orbital/`). (2) *Nickelate touch:* a 2-Ni e_g
  Hund–Kanamori bond shows d⁸ **needs the second e_g band** (R1=1, Hund-locked S=1), the structural
  opposite of cuprate d⁹ — a descriptive outlook contrast (`results/…_nickelate-d8-eg-diagnostic/`).

## Layout

| Path | Contents |
|---|---|
| `src/cuo_downfold/` | Package. **Live:** the validated `harness.py`, the reusable core (`phase2_hunt`, `phase2_decompose`, `phase2_complete_basis`, `failure_map`), current drivers (`nickelate`, `dark_states`, `item6_breathing`), the `fermion.py` engine, and `models/clusters.py`. **`archive/`:** closed-phase code (Phases 0–1, the two one-shot Phase-2 drivers, `analysis/`, `effective.py`) — imported by nothing live. |
| `tests/` | pytest suite — analytic limits (single/two-site Hubbard) + independent cross-checks of the production Hamiltonians |
| `results/<YYYY-MM-DD>_<HHMMSS>_<desc>/` | **Immutable** run artifacts: the script plus its `results.txt`, one folder per run |
| `docs/` | Durable dated narratives (see index below); `docs/plans/` holds the research plan; `docs/phases/` holds the plain-language per-phase summaries |
| `pre-code/` | Archived exploratory prototypes (`code1/2/3.py`), superseded by the package |

## Setup & running

```bash
conda activate ds100quarto
python -m pytest                                   # tests (conftest.py sets the path)
PYTHONPATH=src python -m cuo_downfold.archive.phase0       # Phase-0 clean diagnostic (archived)
PYTHONPATH=src python -m cuo_downfold.archive.phase1_chain # Phase-1 chain diagnostic (archived)
```

## Documentation index

Durable narratives, split into **Current** (the live frontier, the validated instrument, and the deliverable) and **Archive** (closed phases and superseded directions — kept in place per the convention below, not deleted). **Add new docs to the Current section; move a line down to Archive when its direction closes or is superseded.**

### Current / active

| Document | What it is |
|---|---|
| [source-idea-chat](docs/2026-06-27-source-idea-chat.md) | Origin conversation (PI ↔ ChatGPT) that proposed the idea. Raw input, not a result — the foundational framing the methodology traces to. |
| [program-retrospective](docs/2026-06-27-program-retrospective.md) | **Plan vs. outcome scorecard.** The central bet (config-adaptive Hilbert space) failed; the methodology won. Phase-by-phase scoring, what the plan got right (cheap falsification gate, pre-authorized fallbacks, prior-art firewall that named the cause of death) vs. wrong (over-billed AI, mis-calibrated Phase-0 gate, over-provisioned compute), and lessons for the next program. |
| [paper-plan-methods-and-negative-result](docs/2026-06-27-paper-plan-methods-and-negative-result.md) | **The consolidation / deliverable:** reframe to a methods + gated-negative paper (identifiability; conditioning gate; bounded "extended-Hubbard confirmed" + validity map). Figure table maps each claim to its run. Phases 3–4 dropped. |
| [failure-map-findings](docs/2026-06-27-failure-map-findings.md) | **The validity map (item 5):** across Δ∈[1,7]×U_d∈[3,12], parent & doped, the one-band *form* never breaks (R2≈0, min-eig≈0.6 everywhere) — only the carrier's oxygen content (R1) drifts. Parent flat in U_d; doped retention *worsens* with U_d (counter-ZSA). No ZSA-diagonal feature (pre-registered prediction that failed). Genuine failure needs negative Δ → bridge to nickelates (Direction 3). The boundary result the live frontier builds on. |
| [honest-harness-calibration-preregistration](docs/2026-06-28-honest-harness-calibration-preregistration.md) | **Path 2 / Step 1 (frozen v5):** the honest, calibrated downfolding harness — every gate (identifiability, both conditioning numbers, complete-≤2-body headline metric, independence, ε-sweep, dual t_ref, 16-vs-retained) as callable code, validated on a known-null + known-positives (3- and 4-body) + downfold-stress + end-to-end before use. 4 review rounds. Supersedes the nickelate negative-Δ pre-reg. |
| [harness-validation-findings](docs/2026-06-28-harness-validation-findings.md) | **Harness VALIDATED.** All four calibration cases pass (`src/cuo_downfold/harness.py`, `tests/test_harness.py`): null reproduces Phase-2 to ≤0.05%; 3- and 4-body positives detected+recovered; end-to-end generate→detect passes (no fallback). Body-order finding: genuine 4-body exists only at N=4 → "no ring/plaquette" is vacuous at N=3,5 (manuscript caveat). |
| [nqs-at-scale-literature-review](docs/2026-06-29-nqs-at-scale-literature-review.md) | **NQS-at-scale lit review (2026-06-29).** Can neural quantum states act as a finite-size *firewall* for the downfold? Verified findings: NQS reaches 16×16 single-band 2D Hubbard with cuprate stripe physics (beats DMRG m=40k on a cylinder), but **no NQS work treats three-band/Emery Cu-O** (deferred to future work everywhere); doped 2D Hubbard is a hard ~10⁻² regime for *all* variational methods → a three-band-vs-one-band NQS firewall is novel but delicate (ansatz error can swamp the signal). `deep-research`-sourced; synthesis stub recovered from 22 verified claims. |
| [NQS demo & findings](NQS/FINDINGS.md) | **NQS hands-on demo (2026-06-29): a plain-RBM NQS is unsound for 2D Hubbard.** Controlled 2×3 head-to-head (NetKet, env `NQS/`) vs exact ED: RBM+SR **diverges**, and its MC energy *lies* — reads below the true ⟨ψ\|H\|ψ⟩, even below the exact GS (a confirmed −7.27 vs true +0.80 vs exact −2.31); RBM+Adam is stable but **~49% above exact**, and training is seed-fragile. Hands-on confirmation of the lit review; a trustworthy NQS needs a fermion-aware ansatz + exact-var validation (research-scale), not a one-file demo. Code/findings in `NQS/`. |
| [direction2-gate0-findings](docs/2026-06-29-direction2-gate0-findings.md) | **Direction 2 / Gate 0 — RUN & verified (2026-06-29): structurally VACUOUS null on Cu₄O₁₂.** The dark-mediated dynamical pair vertex `M(z)` is machine-zero at both fillings because the one-band-"dark" CT states carry ~zero one-band weight (≈10⁻²⁴) — they don't couple to the model space, so the second-order downfold has nothing to mediate (the dynamical analog of item-6's "buried into a renormalized U"). The doped d-wave pair state is additionally annihilated by C₄ symmetry (reference-robust). Does **not** license Stage 1–2; the dynamical question is well-posed only with a bath/embedding (DMFT/DCA) or a larger cluster. Adversarially verified (4 probes + adjudicator). Code: `src/cuo_downfold/gate0_pairvertex.py` (+ 12-test calibration suite). |
| [hidden-assumption-method-honest-claim](docs/2026-06-28-hidden-assumption-method-honest-claim.md) | **The method's honest claim (frozen).** The four-slot promotion procedure is a *discipline that turns AI assumption-analysis into an auditable battery of provenance-grounded, falsifiable tests* — not a discovery engine. Coverage-delta ≈ 0 (two blind ablations); certified value is precision-via-confirmed-test. Gated-open layer mandatory (the slots are un-closeable). Worked examples: Hubbard, spin–phonon, nickelate (live). |
| [hidden-assumption-nickelate-worked-example-findings](docs/2026-06-28-hidden-assumption-nickelate-worked-example-findings.md) | **Method's first live confirmed-test-fire.** Slot (a)'s e_g test fired on real ED (atomic-Hund-limit-calibrated): R1=1.0 → nickelate d⁸ needs the 2nd e_g, recovering the known multi-band verdict. Physics: one-band inadequacy has *two oppositely-Δ-trending causes* (Δ-flat e_g multiplet vs Δ-decreasing charge-transfer). Certified / fresh / unrun honestly separated. |

### Archive — closed phases & superseded directions

| Document | What it is |
|---|---|
| [configuration-adaptive-downfolding-plan](docs/plans/2026-06-27-configuration-adaptive-downfolding-plan.md) | The staged 2–3 paper research program: premise → mechanism/failure-map → solver → phase diagram. Decision gates + the complexity-metric keystone. (Superseded by the pivot — see program-retrospective.) |
| [pi-prototype-progress-assessment](docs/2026-06-27-pi-prototype-progress-assessment.md) | Assessment of the PI's three prototypes (`code1/2/3`): what they show, and the identifiability flaw (pair hopping unidentifiable). |
| [phase0-report](docs/phases/2026-06-27-phase0-report.md) | Phase-0 falsification verdict: Qualified GO — confirms the known precondition (Zhang–Rice), not the new claim. |
| [clean-diagnostic-findings](docs/2026-06-27-clean-diagnostic-findings.md) | Replaces the partly-circular projection with Dyson-orbital quantities immune to the orbital-choice and saturation confounds. |
| [phase0-adversarial-attack-assessment](docs/2026-06-27-phase0-adversarial-attack-assessment.md) | Hostile, code-adjudicated re-read; exact-diagonalization verified correct to 1e-14; overstated claims corrected. |
| [phase1-compactness-preregistration](docs/2026-06-27-phase1-compactness-preregistration.md) | Frozen pre-registration of the fixed-vs-adaptive compactness test (5 review rounds). Carries a one-line amendment banner pointing to the run findings. |
| [phase1-adaptive-cu2o7-findings](docs/2026-06-27-phase1-adaptive-cu2o7-findings.md) | The adaptive run on Cu₂O₇: construction correction (v6) + result. Per-site adaptive ≡ fixed (`d_loc=4`); MARGINAL; inter-site/plaquette signal → the 2×2 plaquette is the gate. |
| [cu4o12-doped-hole-findings](docs/2026-06-27-cu4o12-doped-hole-findings.md) | The doped hole on the full Cu₄O₁₂ plaquette (sparse Lanczos, symmetry-clean): ~81% oxygen (edge-inflated), uniformly delocalized over the plaquette — the carrier is a plaquette object. |
| [phases/phase1-summary](docs/phases/2026-06-27-phase1-summary.md) | **Plain-language Phase-1 summary** — what was done, what was found, why it matters, and the next step. Start here for the phase overview. |
| [phase2-operator-hunt-preregistration](docs/2026-06-27-phase2-operator-hunt-preregistration.md) | Frozen pre-registration (v2) of the operator hunt: project Cu₄O₁₂ → 4-site one-band, complete dictionary, gates first (R1 plaquette-trigger vs R2 candidate-operator split; exhaustive `V_known` + literature check), pre-committed null. The only direct test of novelty. |
| [phase2-hunt-R1-findings](docs/2026-06-27-phase2-hunt-R1-findings.md) | Gate R1: the 4-site one-band ZR model space **holds the ground state** on Cu₄O₁₂ (retains 0.99 parent / 0.79 doped; ZR well-conditioned) → proceed past the plaquette branch. |
| [phase2-conditioning-findings](docs/2026-06-27-phase2-conditioning-findings.md) | Conditioning gate: the many-body `min-eig(M)` is **≈0 (singular)** — the full-sector one-band downfold is **ill-posed** (low-lying excited states aren't one-band). Full-sector operator read-off is blocked; the path is a gap-separated sub-manifold. The gate stopped a spurious "discovery." |
| [phase2-submanifold-findings](docs/2026-06-27-phase2-submanifold-findings.md) | The CT states sit **above** a clean gap, so the well-retained low-energy block (lowest 16/32) is well-conditioned (min-eig(M) 0.985/0.618). A clean one-band downfold exists **on the sub-manifold** — decompose there, with gate-2(a) re-run and a *weakened null*. Quantified one-band-limitation result. |
| [phase2-decomposition-findings](docs/2026-06-27-phase2-decomposition-findings.md) | **The hunt's verdict:** R2≈0 → known extended-Hubbard vocabulary fully spans `H_eff` (**no novel operator**); `t`, `U≈9–10t` pinned; finer couplings weakly determined; apparent doping-dependence fails robustness (artifact). No false discovery. |
| [phases/phase2-summary](docs/phases/2026-06-27-phase2-summary.md) | **Plain-language Phase-2 summary** — the operator hunt, what it found ("extended-Hubbard confirmed," no new term, charge-adaptive hypothesis not confirmed), and the decision point. |
| [direction1-dark-states-findings](docs/2026-06-27-direction1-dark-states-findings.md) | Inverted the conditioning gate to characterize the one-band-dark CT states. **Null:** their apparent extra pairing is diagonal *density* (hole-count); off-diagonal d-wave coherence ~0 in dark and retained alike (4-Cu too small). A fifth caught would-be-artifact; no hidden SC. *(The lineage of the Direction-2 / Gate-0 work in Current — which asks the vertex, not the correlation.)* |
| [failure-map-preregistration](docs/2026-06-27-failure-map-preregistration.md) | Frozen protocol for the one-band validity map over the (Δ, U_d) ZSA plane: metric R1 + the deep min-eig/R2 cut, grid, validity bands, ZSA predictions — committed before the run. (Findings in Current.) |
| [item6-breathing-preregistration](docs/2026-06-27-item6-breathing-preregistration.md) | Frozen protocol for the breathing/Hirsch-enriched downfold (Layer-1): Emery Cu₄O₁₂ + one expanded d′ per Cu (a >2-body source by construction), one knob λ, λ=0 anchor + WIN/NULL thresholds committed. The sharpest hunt — first model with a genuine beyond-2-body source. |
| [item6-breathing-findings](docs/2026-06-28-item6-breathing-findings.md) | **The sharpest hunt's verdict (item 6): clean NULL.** Even with an occupation-dependent U injected by construction, R2(≤2) never rises (0.00% N=5 / 0.41% N=4, all λ, all ω₀ incl. resonance) — the >2-body source is absorbed into a tiny (~0.5%) renormalized U, not carried to the one-band model. Closes Layer-1; strongest form of the negative (we put a beyond-Hubbard term in, downfolding buried it). |
| [nickelate-negative-delta-preregistration](docs/2026-06-28-nickelate-negative-delta-preregistration.md) | **Direction 3 / Phase A — SUPERSEDED** (see the harness pre-registration in Current). Extend the failure-map Δ-axis through zero into negative Δ (the nickelate / RNiO₃ regime the map points to), unchanged pipeline — only `Delta` changes. Single-orbital; two-e_g / La₃Ni₂O₇ = Phase B. |
| [step2-nickelate-multiorbital-preregistration](docs/2026-06-28-step2-nickelate-multiorbital-preregistration.md) | **Step 2 spec — SHELVED** in favor of the CT reframe (below). Review round 1 found it a fresh multi-orbital program (full operator-arm rebuild + Kanamori dictionary + re-calibration + d_z2-active anchor), 2-Ni bond-level only (no plaquette), modest-null EV. Hold for HPC / when contested-material citability is specifically wanted. |
| [ct-reframe-multiband-preregistration](docs/2026-06-28-ct-reframe-multiband-preregistration.md) | **CLOSED (vacuity, measured k=64<107) — not built.** Minimal two-band (ZR + CT) reframe on the Cu₄O₁₂ already in hand — downfold the one-band-dark CT states the one-band model provably deletes. Keeps the plaquette (ring/plaquette testable); no new material/builder. Owns the operator-arm rebuild + re-calibration on the 16-mode space + a CT-active anchor. WIN = an inter-band/ring/plaquette term; likely a sharp two-band null. |
| [direction2-gate0-pair-susceptibility-preregistration](docs/archive/2026-06-28-direction2-gate0-pair-susceptibility-preregistration.md) | **FROZEN v5, RUN 2026-06-29 → vacuous null (findings in Current).** The cheap in-hand go/no-go on the dark-mediated **dynamical d-wave pairing vertex** (z-restored `embedded_block`) on Cu₄O₁₂, read by leading-eigenvector *symmetry* of `V_{bb'}(z)` + the normalized d−s differential. Four adversarial review rounds. Reuses the existing ED + Direction-1 machinery. Outcome: the construction is structurally vacuous on this cluster (dark block one-band-orthogonal) → §Current findings. |

## Maintaining these docs (the convention)

Mirrors the other `research-agents/` projects (`validate-agents`, `local-distortion`,
`co-scientist-reproduce`): a `README.md` entry point + a `docs/` folder of dated narratives.

1. **Naming.** `docs/YYYY-MM-DD-<slug>-<kind>.md` (hyphens, date first). Plans go in `docs/plans/`.
   Kinds in use: `design`, `plan`, `report`, `assessment`, `findings`, `preregistration`,
   `spec`, `verdict`, `notes`.
2. **A new finding is a NEW dated file, not an edit of an old one.** The sibling projects'
   `docs/` accrete one file per iteration — the history is the record of how understanding
   evolved. Don't overwrite yesterday's report to reflect today's view.
3. **Edit-in-place only for living documents:** this README's index, the research plan, and a
   pre-registration *before* it is frozen. (Once a pre-registration says FROZEN, it's immutable —
   a changed protocol becomes a new dated file.)
4. **Superseding, not deleting.** If a later doc overturns an earlier one, add a one-line banner
   to the top of the old file — `> Superseded by [<newer doc>](...)` — and leave it in place.
5. **Runs are immutable.** Each computation writes one `results/<date>_<time>_<desc>/` folder
   (script + `results.txt`). The doc that interprets a run links to its folder; never edit a
   past run's outputs.
6. **Update the index above** every time you add or supersede a doc: add the line to the **Current**
   section, and move a line down to **Archive** when its direction closes or is superseded (the
   filename date still orders within each section). Files are never moved on disk — only the index
   classifies them (this mirrors the `src/cuo_downfold/archive/` split for the code).
