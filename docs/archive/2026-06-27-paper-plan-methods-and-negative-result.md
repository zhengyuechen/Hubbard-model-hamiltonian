# Paper plan — disciplined downfolding of the cuprate plaquette: a methods contribution + a gated negative

**Decision (2026-06-27):** the program's novelty premise ("AI-discovered beyond-Hubbard operators →
new solver → recomputed high-Tc") has come back **negative at three coherent checkpoints**. We pause
the program and consolidate the work — which is strong — into one paper, reframed from the (failed)
"we discovered new physics" to the (succeeded, and more useful) **methodological + negative result**.
Phases 3–4 (operator-structured solver; high-Tc phase diagram) are **dropped/rescoped**: the
discovered-operator premise that made them the payoff is spent. A solver can exist later as a separate,
lower-priority effort, but it is *not* where this work pays off (no edge in the crowded 2D-Hubbard arena).

**Update (2026-06-28):** the validity map (item 5) is finalized and folded into Contribution 3; the
believable-negative methodology is added as **Contribution 4**, now reinforced by two further adversarial
reviews that each caught a fatal flaw *before any compute* (a tautological measurable arm; a frozen
calibration whose injected "novel" operator was zero-on-cluster or already in the dictionary). The
negative-Δ nickelate hunt is included as honest **Outlook**, not a result — a calibrated measurement
harness is being built and validated before it is pointed at a multi-orbital model.

## One-line thesis

> Disciplined, projection-based downfolding of Cu–O clusters finds **no beyond-Hubbard operator beyond
> the known extended-Hubbard / t–J set** on the conditioning-clean low-energy sub-manifold of the
> cuprate plaquette; the "new" terms that **eigenvalue-fitting** produces (runaway, sign-indeterminate
> pair hopping) are **identifiability artifacts**, not physics.

## Contributions (in order of strength)

1. **Identifiability (the centerpiece).** Effective beyond-Hubbard couplings must be extracted as
   **matrix elements of a projected Hamiltonian**, not by fitting the spectrum. Eigenvalue-fitting is
   ill-posed: pair hopping `P` spans **−3.6 … +3.8** across equally-good fits; projection gives a single
   determined value. *A field that publishes "newly downfolded terms" needs this — some are fit artifacts.*
2. **Many-body conditioning gate.** Before trusting any downfold, check `min-eig(M)` of the projected
   low-energy states. The full-sector one-band downfold of the real plaquette is **singular** —
   low-energy charge-transfer states are one-band-dark — so a valid one-band model exists **only on a
   sub-manifold below a clean spectral gap.** A reusable gate that catches ill-posed downfolds.
3. **Bounded physical negative + validity map.** On that conditioning-clean sub-manifold the cuprate
   plaquette's effective model is **spanned by known extended-Hubbard / t–J terms** (`t`, `U≈9–10t`
   pinned); **no detectable novel or configuration-adaptive operator**; the apparent doping-dependence is
   a truncation artifact — a single **filling-independent** extended-Hubbard model + per-sector chemical
   potential fits N=3,4,5 to **0.8%**. The **validity map** (Cu₄O₁₂ swept across the Δ×U_d ZSA plane, the
   ZR space rebuilt at each point) shows the one-band *form* never breaks anywhere in the explored
   positive-Δ region — `min-eig(M) ∈ [0.59, 0.69]`, R2≈0 throughout; only the carrier's **oxygen content**
   (R1) drifts, and *counter* to the naive ZSA expectation (no U_d≈Δ diagonal; doped retention *worsens*
   with U_d). Genuine one-band failure (R1→1) requires pushing Δ **below** the explored range toward
   **negative charge-transfer** — the nickelate regime (→ Outlook). Coherent with charge-transfer/ZRS
   physics (Cu₂O₇ and Cu₄O₁₂) and with the dominant beyond-Hubbard term being the **inter-site V** (Phase 1).

4. **A believable-negative methodology (the most transferable contribution).** Pre-registration +
   code-adjudication + *calibration before claiming* — gate a null as hard as a discovery. The discipline
   caught **five** would-be discoveries that were artifacts (runaway pair hopping; a ligand "ZRS" overread;
   the singular full-sector downfold; a V/t truncation drift; dark-state pair *density* mistaken for
   pairing), and — while designing the next phase — **two further specification holes before any compute**
   (a tautological measurable arm; a frozen calibration whose injected "novel" operator was zero-on-cluster
   or already in the dictionary). The concrete instrument: a downfolding harness that reports **both**
   conditioning numbers, extracts couplings as projected matrix elements with rank/identifiability gates,
   and is **validated on a known-null and a synthetic known-positive before use**, so a null is provably
   informative (you can distinguish "no new operator" from "the method is blind"). *This is the part most
   reusable by the wider downfolding community.*

## Proposed figures (each backed by an existing run — the audit trail)

| Fig | Content | Receipt |
|---|---|---|
| 1 (centerpiece) | `P`: eigenvalue-fit spread −3.6…+3.8 (39/40 fits) **vs** projection single value +0.033 | `results/…_170707_independent-verification/`, `…_181310_phase1-projection-downfold/` |
| 2 | `min-eig(M)`: full-sector singular vs sub-manifold clean; retention-vs-energy, CT states above the gap | `…_211650_phase2-conditioning-M/`, `…_212337_phase2-submanifold/` |
| 3 | The coherent negative across scales: doped-hole oxygen weight (ZRS), inter-site V dominant, R2≈0 (extended-Hubbard spans) | `…_191256/…_195414` (Cu4O12), `…_181310` (couplings), `…_213454` (R2) |
| 4 | Validity map over the Δ×U_d ZSA plane: one-band *form* holds everywhere (R2≈0, `min-eig(M)∈[0.59,0.69]`); only R1 (oxygen content) drifts; counter-ZSA doped trend; failure only past Δ→negative (nickelate bridge) | `…_231854_failure-map-zsa-plane/` |
| 5 (methods) | The believable-negative recipe: the artifact ledger (5 caught in-program + 2 caught pre-compute) and the calibrated-harness schema (known-null + synthetic known-positive gating) | the pre-registrations + review/findings docs (no new run) |

## Claims, stated precisely (do not inflate, do not deflate)

- **State:** "No novel operator has detectable weight in what the conditioning-clean low-energy
  sub-manifold of these clusters can determine; `t`, `U≈9–10t` are pinned; finer couplings are weakly
  determinable." **Do not** upgrade to "no novel operator exists." **Do not** downgrade to
  "inconclusive" — it is a real, caveated negative.
- The **identifiability** and **conditioning** results are unconditional (they are about method, not a
  parameter point).
- **Weakened-null caveat (must appear):** rank 9/11 and a sub-manifold smaller than the full sector mean
  operators acting mainly outside the low-energy block are invisible; settling them needs a larger,
  better-conditioned calculation.

## Referee pre-emption

- *"This is just extended Hubbard."* — Yes, and stated as such; the contribution is (i) showing the
  "discovered" terms in the eigenvalue-fit literature are artifacts, and (ii) the conditioning gate and
  validity bound. The negative is the point, gated as hard as a discovery would be.
- *"Finite cluster / one parameter point."* — Conceded; the identifiability and conditioning claims are
  method-level; the physical negative is explicitly bounded.
- *"You missed the novel operator."* — The weakened-null caveat states exactly this limit.

## Prior-art positioning

JSW / Hybertsen–Schlüter three-band→one-band downfolding (we add identifiability + conditioning);
Zaanen–Sawatzky–Allen and Zhang–Rice (the known physics our negative is coherent with); Hirsch
dynamic-Hubbard (the orbital-relaxation idea we tested and did not need). Negative-charge-transfer
nickelates (Mizokawa–Khomskii–Sawatzky 2000; Johnston 2014; Bisogni 2016; Been 2021) frame the Outlook.
The believable-negative methodology (Contribution 4) is the transferable methods contribution beyond the
cuprate-specific result — there is no standard "is this downfold trustworthy?" recipe in the literature.

## Outlook — the negative-Δ nickelate hunt (ongoing; not a result in this paper)

The validity map says the cuprate one-band picture is robust throughout its own region but *trends* toward
failure as Δ→negative — i.e. the perovskite nickelates RNiO₃ (effective Δ≈−1 eV; self-doped d⁸L̲). Pointing
the same gates there is the natural continuation and the program's remaining shot at a *positive*. Framed
honestly: the doped-R1 trend at physical U does **not** extrapolate to a crossover at the nickelate Δ
(flat ~0.20 across Δ=1→7; and bare≠effective Δ blocks extrapolation), so this is a **computation, not a
prediction** — a MARGINAL/null routes onward (t_pp≠0, a larger cluster, or the single-orbital "Path 1").
A first single-orbital negative-Δ extension was **withdrawn before running** after review: its measurable
arm is tautological (Δ is the oxygen site energy, so driving it negative dumps the hole on oxygen by fiat)
and its operator arm was not implementable as registered. The live plan is to build and **calibrate** the
honest harness (Contribution 4), then apply it to a **two-e_g + Hund** nickelate cluster (with t_pp), where
a beyond-Hubbard / inter-orbital operator would *not* be reducible to "moved the hole to oxygen." This is
Outlook — explicitly not claimed as a result here.

## What we are NOT claiming / dropping

- No new operator; no configuration-adaptive Hamiltonian; no high-Tc recomputation.
- Phases 3 (operator-structured solver) and 4 (SC phase diagram) are dropped as the *payoff* — their
  premise is spent. A standalone solver remains possible but un-differentiated and lower priority.

## Status / next (updated 2026-06-28)

Receipts for Contributions 1–3 complete (Phases 0–2 + the ZSA-plane validity map `…_231854…`); this is a
write-up, not more computation. Contribution 4 is documented in the pre-registrations + review/findings
records (no new compute). Backbone = **1–2 (methods) + 4 (methodology)**; **3 (bounded negative + map)**
rides along; the **nickelate hunt is Outlook**, not claimed. Next concrete step: draft the methods +
results sections from the figure table. The honest-harness build (Path 2, Step 1) proceeds in parallel as
the Outlook instrument and as the working artifact behind Contribution 4 — it does not gate the write-up.
