# Pre-registration — extending the one-band validity axis into negative Δ (nickelate regime)

> **SUPERSEDED (2026-06-28)** by [honest-harness-calibration-preregistration](2026-06-28-honest-harness-calibration-preregistration.md).
> An adversarial code review found this protocol unrunnable as registered: its WIN(ii) operator arm
> referenced identifiability/independence/firewall/ε-sweep gates that do **not** exist as callable code
> (they were inline human steps in `phase2_decompose.main`), it discarded both conditioning arbiters
> (`zr_wannier` Löwdin ev.min and `min-eig(M)`) and the rank/coupling outputs, and its measurable
> WIN(i) (R1→1 at very negative Δ) is near-tautological for a single d+pσ model (Δ is the O site energy;
> pushing it negative dumps the hole on oxygen by fiat). Path 2 replaces this with an honest, calibrated
> harness applied to the multi-orbital model. Kept for the record.

**Status: FROZEN (2026-06-28).** Metrics, grid, thresholds, predictions, and the WIN/NULL reads are
committed *before* the run. This is the program's standing rule: gate nulls and descriptions as hard as
discoveries, so the negative-Δ boundary cannot be tuned post-hoc.

This pre-registration **does not introduce a new model or a new method.** It extends the Δ-axis of the
frozen failure map ([2026-06-27-failure-map-preregistration](2026-06-27-failure-map-preregistration.md),
findings in [2026-06-27-failure-map-findings](2026-06-27-failure-map-findings.md)) **through Δ = 0 into
negative Δ**, and re-points the already-frozen Phase-2 gates
([2026-06-27-phase2-operator-hunt-preregistration](2026-06-27-phase2-operator-hunt-preregistration.md))
at the new region. Same `build_cu4o12` cluster, same ZR/one-band projection downfold, same
conditioning and operator-hunt gates — **only `params["Delta"]` changes** (and the grid bounds).

## Question

The failure map's own conclusion: on the Cu₄O₁₂ plaquette the one-band *form* never breaks at positive
Δ down to ~1.0; "genuine failure (R1 → 1) requires pushing Δ **below** the explored range toward
**negative charge-transfer energy**." Negative charge-transfer is exactly where the perovskite
rare-earth nickelates RNiO₃ live (self-doped d⁸L̲ ground state). **Does the same pipeline that stayed
silent for cuprates fire once Δ goes negative?** Concretely: as Δ → negative, does the one-band
description become *inadequate* (R1 crosses the threshold), and/or does a beyond-extended-Hubbard
operator acquire determined, conditioning-clean weight?

The positive (if it comes) is the strongest possible contrast to the cuprate result, because both live
on **one continuous Δ axis** produced by **one unchanged pipeline**.

## Scope — Phase A (this doc) vs Phase B (escalation)

- **Phase A (this pre-registration):** the **single-orbital** negative-Δ Emery cluster — one
  d_{x²−y²} + O p_σ per site (the existing `build_cu4o12`, reinterpreted as a Ni–O cluster; the metal
  relabeling is interpretive, the Hamiltonian is identical). Cheap, laptop-scale, a direct test of the
  failure-map prediction.
- **Phase B (only if Phase A fires, or if Phase A nulls — see NULL read):** the faithful **two-e_g**
  nickelate (d_{x²−y²} **and** d_{3z²−r²}, Hund J), and the bilayer La₃Ni₂O₇ geometry. This is a new
  builder and is **out of scope here**; it is pre-committed as the decisive multi-orbital test, mirroring
  the project's minimal→full layering.

**Honesty up front.** A single d_{x²−y²} + O p_σ cluster captures the negative-Δ *energetics* (the
ligand-hole carrier) but **not** the orbital multiplicity (the e_g doublet) that is arguably the
defining feature of real nickelates. Phase A is therefore **asymmetric in what it can conclude**: a
positive is strong, a null is weak (see Predictions / NULL).

## Bare vs. effective Δ (read before placing any material on the axis)

The model's `Delta` is the **bare** oxygen on-site energy in the hole representation (≈ ε_p − ε_d). The
spectroscopic "effective Δ" quoted for real materials is **renormalized** by hybridization and
multiplet physics the single-orbital model does not contain. Consequently:

- RNiO₃ is *effectively* negative-charge-transfer (d⁸L̲ ground state) at a *bare* Δ ≈ 0…+1 eV. The
  single-orbital model reaches that effective regime **only by pushing its bare Δ negative**, because it
  lacks the renormalization that makes RNiO₃ effectively-negative at small positive bare Δ.
- Therefore the model's negative-bare-Δ axis is a **proxy** for the effective-negative-charge-transfer
  regime, not a literal bare-parameter match. This proxy character is itself a reason Phase B exists
  (multi-orbital + Hund supplies the renormalization at realistic bare parameters).

Material flags below are placed by **effective** Δ and labeled as such; the model axis is **bare** Δ.

## Metrics (frozen — inherited verbatim)

All on the Cu₄O₁₂ cluster, ZR one-band space **rebuilt at each parameter point** (`zr_wannier(params)`)
— the test is of the *adaptive* one-band description, not a fixed orbital. Definitions are inherited
unchanged from the failure-map and Phase-2 pre-registrations:

1. **R1(N) = 1 − (weight of the exact N-hole ground state inside the 4-site ZR one-band space).** The
   cheap primary metric. Computed for **N=4 (parent)** and **N=5 (one doped hole)**.
2. **min-eig(M)** — the conditioning gate: smallest eigenvalue of the projected-state overlap matrix on
   the retained sub-manifold; ≈ 0 ⇒ the downfold itself is ill-posed.
3. **R2** — weight of `H_eff` outside the **named, exhaustive** extended-Hubbard dictionary `V_known`,
   read off only on a conditioning-clean sub-manifold; a non-zero R2 names a **candidate operator**.

**Sub-manifold rule (inherited verbatim from Phase-2 v4).** The decomposition runs on the **full
retained block up to the CT boundary** (retention > 0.5), with `min-eig(M)` re-verified there; with the
**robustness cross-check** that the large couplings (t, U, V) agree across the gap-separated block and
the full retained block. **No post-hoc manifold picking** — the rule is fixed here.

## Grid (frozen)

**Centerpiece — extend the failure-map Δ axis at fixed cuprate HS parameters** (the purest "one
continuous axis": only Δ moves).

- **Positive Δ (reused from the 2026-06-27 failure-map run, not recomputed):**
  `[1.0, 1.5, 2.0, 2.5, 3.0, 3.6, 4.0, 4.5, 5.0, 6.0, 7.0]`.
- **New negative extension (this run):** `Δ ∈ [0.5, 0.0, −0.5, −1.0, −1.5, −2.0]`.
- **Continuity anchors (recomputed):** Δ = 3.6 and 1.5 are re-run with the new code path to confirm
  code-version consistency against the reused points (must reproduce the failure-map R1 within tol).
- Held at HS: `t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2, eps_d=0`.
- **Deep cut (min-eig(M), R2)** at `U_d=8.8`, over the new negative points
  `[0.0, −0.5, −1.0, −1.5, −2.0]` plus anchor `3.6`.

**Robustness variant — nickelate on-site interactions** (confirms any break is not an artifact of
holding cuprate U's). Johnston et al. PRL **112**, 106404 (2014): `U_d ≈ 7, U_p ≈ 5`.

- `U_d=7.0, U_p=5.0, V_pd=1.2`, **`t_pd` held at the cuprate effective 1.3** — *not* raised to a
  nickelate value: the literature's larger nickelate hopping (Slater–Koster (pdσ) ≈ −1.8) is a **bare**
  integral, not comparable to the **effective** downfolded t_pd, so it is **not** substituted here.
- Δ ∈ `[0.0, −1.0, −2.0]` (the flag region), R1 + deep cut.

## Material flags on the axis (effective Δ; sign robust, magnitude soft)

Annotations, not separate model runs. The **sign** is the robust claim; eV magnitudes are
model/cluster-dependent (≈ ±1 eV).

- **NdNiO₃ (perovskite RNiO₃) — effective Δ ≈ −1 eV (NEGATIVE).** The genuine negative-charge-transfer
  anchor; d⁸L̲ ground state. Bisogni et al., *Nat. Commun.* **7**, 13017 (2016) [XAS/RIXS, sign];
  Johnston et al., *PRL* **112**, 106404 (2014) [multiband model, d⁸L̲ weight β²≈0.56]; Mizokawa,
  Khomskii, Sawatzky, *PRB* **61**, 11263 (2000) [foundational negative-Δ picture].
- **La₃Ni₂O₇ (bilayer) — effective Δ ≈ +3.5 eV (small-positive, strong d⁸L̲ admixture).** Lands near
  the cuprate value; *not* negative. Takegami et al. (2025) HAXPES cluster fit for the Nd₃Ni₂O₇ analog
  (Δ_dp ≈ 3.5 eV, d⁸ ~70%, U ≈ 6, J ≈ 0.95).
- **NdNiO₂ (infinite-layer) — effective Δ large/positive, ≳ +4 eV, Mott-Hubbard (ANTI-anchor).** *Not*
  negative-charge-transfer; included to show the nickelate family spans the whole axis. Been et al.,
  *PRX* **11**, 011050 (2021) (Δ ∼ U, Mott-Hubbard side).

**Frozen commitment:** the **La→Lu rare-earth series is a *bandwidth* (W ∝ t_pd) axis, not a Δ axis** —
the negative-Δ / d⁸L̲ character is shared across RNiO₃; what changes across the series is the Ni–O–Ni
bond angle. The series will **not** be drawn or interpreted as a Δ gradient. The single negative-Δ
material point is NdNiO₃.

## Validity bands (pre-committed, for shading — not pass/fail)

Inherited from the failure map: R1 < 0.1 one-band excellent · 0.1–0.3 workable · 0.3–0.5 degrading ·
**> 0.5 one-band inadequate** (the Phase-2 proceed gate, retained ≥ 0.5).

## Predictions (so a surprise is visible)

1. **Positive-Δ reproduction:** the reused/anchor points reproduce the failure map — R1 small, one-band
   adequate, effective model plain extended-Hubbard. (A failure here is a code-consistency bug, not
   physics.)
2. **Monotonic rise toward negative Δ:** R1 grows as Δ → negative and **crosses 0.5** somewhere in
   Δ ∈ [0, −2], the **doped (N=5) sector first**, then the parent (N=4) — oxygen states descend into
   the low-energy window, the carrier leaves the one-band space.
3. **Conditioning collapses earlier:** the full-sector `min-eig(M)` goes singular at less-negative Δ
   than in the cuprate case (CT states crowd lower); the retained sub-manifold shrinks. The operator
   read-off is trustworthy only where the retained-block `min-eig(M)` stays healthy.
4. **If a novel operator appears,** it appears on the conditioning-clean sub-manifold near the crossover
   and is most plausibly a ligand-character / O-mediated term (density-assisted hop `X`, or 3-site
   correlated hop) — reported as a *candidate*, subject to gates 1–3.
5. **Robustness variant** (U_d=7, U_p=5) shifts the crossover Δ but does **not** qualitatively change
   the trend; the large couplings (t, U, V) agree across the manifold-size cross-check.

## Decision reads (pre-committed)

**WIN — "beyond-Hubbard is *required* here" (the positive the cuprates lacked).** As Δ → negative,
**either or both** of:

- **(i) One-band inadequacy:** R1 crosses 0.5 for the parent and/or doped ground state (genuine — see
  the conditioning caveat below), with the crossover Δ reported; **and/or**
- **(ii) A determined novel operator:** on a conditioning-clean sub-manifold (retained block,
  `min-eig(M)` healthy), an operator **outside the exhaustive `V_known`** acquires weight that
  (a) is **identifiable** (projection matrix element, never an eigenvalue fit — gate 1), (b) is
  **independent** of `V_known`, not a relabeling (gate 2a), (c) clears the literature firewall (gate 3),
  and (d) has `|g|/t_ref > ε` **stable across `ε ∈ {0.02,0.05,0.10,0.20}` and both `t_ref`** (bare and
  interacting). Report the minimal set, its symmetry character, and its Δ-trend.

**NULL — weakened by construction; routes to Phase B (does NOT claim robustness).** If R1 never crosses
0.5 down to Δ = −2 and no novel operator survives the gates, the pre-committed reading is:

> *"Negative-Δ energetics **alone**, in a single d_{x²−y²} + O p_σ cluster, do not break one-band. The
> break, if it exists in real nickelates, lives in the **orbital multiplicity** (the e_g doublet / Hund
> physics) absent from this model. Phase B (two-e_g, and La₃Ni₂O₇) is therefore the **decisive** test,
> not optional."*

This is the same standing rule as Phase 2's sub-manifold null ("no novel operator *among those this
model can determine*"). It is explicitly **not** licensed to claim "one-band is robust for nickelates."

**MARGINAL → caution (inherited).** Verdict flips with `ε` or `t_ref`; or the crossover sits on an
**ill-conditioned** manifold (`min-eig(M)` ≈ 0) so the downfold is ill-posed there → report as
inconclusive, do **not** read off operators, and do **not** count R1's rise as genuine inadequacy until
the conditioning gate is satisfied.

## Caveats (kept with the result)

- **Single-orbital ≠ literal nickelate.** No e_g doublet (d_{3z²−r²}), no Hund J, no bilayer interlayer
  coupling. Phase A bounds the **single-band negative-Δ** question only; nickelate-specific claims need
  Phase B.
- **ZR construction outside its design domain at negative Δ.** The ZR orbital is built for a metal-hole
  + O-hole singlet; at negative Δ the carrier is ligand-dominated, so the adaptive ZR orbital may sit
  outside the construction's intended domain. **R1's rise can mean genuine inadequacy *or* the
  construction reaching outside its domain — `min-eig(M)` arbitrates** (which is exactly why the
  conditioning gate stays in, and why a crossover on a singular manifold is MARGINAL, not WIN).
- **Bare vs. effective Δ** (see the dedicated section): the model axis is bare Δ; material flags are
  effective Δ; the negative-bare-Δ sweep is a proxy for the effective-negative regime.
- **Finite cluster, one parameter sweep, `t_pp = 0`** (matching the established convention). The map
  bounds where the *plaquette* one-band downfold holds, not the thermodynamic phase boundary.

## What is new code vs. reused

- **Reused unchanged:** `build_cu4o12`, `zr_wannier`/projection downfold, `conditioning` (`min-eig(M)`),
  the Phase-2 operator dictionary + gates, R1/R2 definitions, the failure-map sweep harness.
- **New (small):** the extended Δ grid including Δ ≤ 0.5; the negative-Δ axis plumbing/plot; the
  robustness-variant param block. No change to any builder or gate.

**Status: ready for review.** Frozen before running, per the program's standing rule.
