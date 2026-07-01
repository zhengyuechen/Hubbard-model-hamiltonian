# Phase 1 — Pre-registration of the fixed-vs-adaptive compactness test (v5, FINAL — ready to run)

> **Amended & run (2026-06-27):** the adaptive construction was corrected during implementation
> (v6: "ZR orbital + orthogonal complement"; the v5 "wide window" was self-defeating; k=1≡fixed
> verified) and Cu₂O₇ was run — see
> [phase1-adaptive-cu2o7-findings](2026-06-27-phase1-adaptive-cu2o7-findings.md). **Cu₂O₇ verdict:
> MARGINAL** — the per-site adaptive basis collapses to the fixed one (`d_loc=4` robustly), with a
> strong inter-site/plaquette signal; the WIN-capable gate is the 2×2 plaquette.

> **STATUS: FROZEN BEFORE RUNNING. No adaptive-basis result has been computed.**
> v4 is the product of three rounds of adversarial review. It fixes the metric, cutoffs, shared
> scale, accuracy definition, the per-site Wannier construction (bridge-oxygen-safe), the operator
> extraction, and the decision rule — all before the run.
>
> **Baseline (fixed side, projection downfolding, Cu₂O₇ @ HS):** t = 0.2523, U = 3.803, V = 0.440,
> X = −0.048, P = +0.033, J = +0.010 (eV); operator residual 0.94%. Adaptive side **not** computed.

## Review trail (what each round fixed)

- **v1→v2:** single shared `t_ref`; complete dictionary incl. inter-site `T^{ab,cd}`; matched-`M_N`
  accuracy; symmetric local-state/operator ledger; null tightened to "beyond known extended-Hubbard,"
  not just t–J; weighted-`C` restored; Cu₂O₇ scoped as small.
- **v2→v3:** atomic-cell Löwdin is *singular* for multi-orbital cells (duplicated bridge-O column,
  `eig(CᵀC)=[0,…]`) → replaced by **per-site Wannier** (verified non-singular); `k` introduced;
  Frobenius-on-`M_N` operator extraction.
- **v3→v4 (this round):**
  (a) the single-particle non-redundancy floor is **window-gameable** (k=2 `λ_min` FAILs at W≤6,
  PASSes at W≥7 — verified) → demoted to a *well-definedness certificate* at a pinned wide window;
  **retention moved to the many-body cell-RDM**;
  (b) **"Cu₂O₇ provably can't differentiate" is retracted** — the ligand weight is correlation-induced
  (doped 2-hole state is 57% oxygen), so whether k=2 is substantive is decided by the cell-RDM, not
  assertable from single-particle structure;
  (c) **k-robustness failure mode explicit** (<2 well-conditioned `k` ⟹ marginal, not a free pass);
  (d) **scalar `C` replaced by a 2-D `(local, beyond-{t,U} operator)` Pareto-dominance rule** — kills
  the unjustified 1:1 local↔operator exchange rate and the `U`-domination of weighted-`C`;
  (e) **Frobenius independence/completeness failure logged as plaquette-fork evidence**;
  (f) **run order corrected:** Cu₂O₇ = real small test + construction validation; the WIN-capable gate
  is the **2×2 Cu plaquette** (ring/plaquette operators can exist), not the Nagaoka-contaminated,
  ring-free 4-Cu chain.
- **v4→v5 (this round):** (A) the operator coordinate counts **all** H_eff parameters symmetrically
  (diagonal energies ε, U, E_a *and* inter-site couplings) — dropping {t,U} let the adaptive side hide
  on-site repulsion as a local-state energy; counting everything makes "relabel U" register as a
  tradeoff; novelty enters only as the second WIN condition, never as a complexity axis. (B) cell-RDM
  retention is decided by the **swept `w_min`** with the verdict required robust over the full
  `(ε, w_min)` surface — "ill-defined" is now emergent (plateau vs drift), and `k` is converged by the
  `d_loc(k)` plateau. (C) the Frobenius completeness threshold is pinned to `ε_min·t_ref`. (D)
  projection-lost weight is in the accuracy ledger.

---

## Locked decisions

### 1. Shared scale `t_ref` (bare-scale primary)
- **Primary:** `t_ref` = the **non-interacting** (U=0) projection-downfolded NN one-band hopping at
  the same HS Δ, t_pd, t_pp — input-defined, method-neutral.
- **Robustness:** repeat with `t_ref = |t_fixed|` (the interacting fixed-model hopping). Flip ⇒ marginal.

### 2. One complete dictionary — known + candidate-novel, enumerated, both sides
Couplings are matrix elements of `H_eff` (projection; no fitting freedom), decomposed in a **complete**
symmetry-adapted basis.
- **Known vocabulary** `V_known = {const, ε, t, U, J, V, X, standard 3-site}` — textbook
  (extended-)Hubbard / t–J terms, including those in Hybertsen–Schlüter's own downfolding.
- **Candidate-novel** `V_novel` (must be in the dictionary so a survivor is *detectable*): pair-hopping
  P, spin-conditioned hopping (S_i·S_j)c†c, occupancy/pair-conditioned correlated hopping,
  ring/plaquette, ligand-configuration-conditioned exchange. *3-site/ring/plaquette require ≥3–4 sites*
  and are identically zero on a single bond — on Cu₂O₇ the only `V_novel` present is P (and bond
  spin-conditioned hopping). Same dictionary + symmetry grouping, both sides, no class omitted.

### 3. Equal accuracy = matched retained states + a pinned error metric
- **Matched retained states:** both models reproduce the same lowest `M_N` exact states per sector,
  **M₁=4, M₂=6, M₃=4**. If the adaptive product space ⊋ `M_N`, it is restricted to those `M_N` targets
  (downfold onto them only); the larger space shows up as higher projection fidelity, never as more
  reproduced states.
- **Observables:** (i) the `M_N` eigenvalues per sector; (ii) ⟨S_i·S_j⟩_NN, ⟨n_i n_j⟩_NN, per-orbital
  ⟨n⟩. (O-weight excluded — it is what the cell-RDM construction targets; including it self-couples.)
- **Error metric:** eigenvalue errors normalized to the per-sector `M_N` bandwidth; correlator errors
  absolute; total = RMS over the union. The comparison is reported as a Pareto curve over
  `ε ∈ {0.02, 0.05, 0.10, 0.20}`.

### 4. Complexity as a 2-D pair, NOT a scalar
For each side report the **pair**:
  **(i)** `#retained local states per site` — the local-Hilbert-space cost;
  **(ii)** `#independent H_eff parameters with |g|/t_ref > ε` — counting **all** symmetry-inequivalent
  matrix-element classes: diagonal/local energies (ε, U, the adaptive `E_a`) **and** inter-site
  couplings (t, V, X, P, J, `T^{ab,cd}`, …). Nothing is excluded.
The two coordinates are **not summed** (no justified local↔operator exchange rate). Counting *all*
parameters — not "beyond-{t,U}" — is essential: `U` is an operator on the fixed side but folds into a
local-state energy `E_a` on the adaptive side, so excluding it would hand the adaptive side its on-site
repulsion for free. Counting everything makes "relabel `U` as a local energy" appear correctly as a
**tradeoff** (more local states, fewer operators ⇒ Pareto-incomparable ⇒ NULL). It is a *count*, so
`U` cannot dominate. The weighted `Σ|g|/t_ref` is kept only as a **secondary robustness view**, never a
dominance coordinate. Symmetric ledger: extra adaptive local states paid on (i); extra fixed operators
on (ii).

### 5. Decision rule — Pareto-dominance, tightened null, k-robustness
The headline is the **irreducible remainder**: the beyond-`{t,U}` operators surviving the best adaptive
basis above `ε`.
- **WIN (→ proceed to the 2×2 plaquette gate):** at matched accuracy, the adaptive `(local, operator)`
  pair **Pareto-dominates** the fixed pair — ≤ in both coordinates and < in at least one — robustly
  across the full `(ε, w_min)` grid and both `t_ref`, stable across the converged `k`; **and** (a second,
  independent condition) the surviving remainder contains ≥1
  non-negligible operator **outside `V_known`**.
- **NULL / "extended-Hubbard restated" (→ pivot/reframe):** the pairs are **Pareto-incomparable**
  (adaptive trades fewer operators for more local states — an honest tradeoff, not a win), **or** the
  surviving remainder ⊆ `V_known` even if it dominates. Absorbing V/X into a local state is the
  textbook extended-Hubbard / t–J / Zhang–Rice reduction — known physics.
- **MARGINAL (→ escalate before any claim):** pairs equal/incomparable within noise; or the verdict
  flips with `t_ref` or `ε`; or `d_loc(w_min)` drifts rather than plateaus (no clean retention); or
  `d_loc(k)` has not plateaued within `k∈{1,2,3}` (k unconverged); or the Frobenius completeness check
  fails against the `ε_min·t_ref` threshold (also logged as plaquette-fork evidence).

---

## Adaptive-basis construction v5 (per-site Wannier; retention by swept cell-RDM)

**Fork resolved to per-site Wannier** (atomic cells are singular; plaquette is a data-driven escalation).

1. **Single-particle Wannier at a pinned wide window.** Diagonalize the non-interacting (U=0) cluster
   single-particle Hamiltonian. Project Cu-centered trial functions (per Cu: Cu `d_{x²-y²}`; for `k≥2`
   the b1g oxygen-ligand combination) onto a **fixed wide window — all single-particle states (no
   single-particle truncation)** — and Löwdin-orthonormalize the full `2k` set. Wide-window pinning
   removes the `W`-gameability (trial `λ_min` flips FAIL→PASS between W=6 and W=7 — verified), so
   `W=2k` is *not* used. Shared O enters as symmetric orbital tails (verified), not duplicated columns;
   the set is orthonormal site-to-site and the `{E_a, T^{ab,cd}}` algebra is well-defined.
2. **Single-particle floor = well-definedness certificate only.** The `λ_min ≥ 0.05` check (at the
   pinned wide `W`) only certifies the Wannier orbitals are numerically defined; it does **not** decide
   `k` or `d_loc`. (The v3 error: a window-fragile single-particle quantity must not set the metric.)
3. **Retention by the swept cell-RDM `w_min` (load-bearing).** In the orthonormal `2k`-Wannier basis,
   form each site's reduced density matrix from the `M_N` exact states **projected into that
   4k-spin-orbital space** — the projection-lost weight is part of the accuracy ledger, so a too-small
   `k` that truncates the ZRS tail registers as accuracy loss, not a false-clean gap. Diagonalize per
   on-site hole number and retain natural states with weight ≥ `w_min`, `d_loc = d_loc(w_min)`. Rather
   than a binary gap-gate, **sweep `w_min`** and require the verdict robust over the full `(ε, w_min)`
   surface: a clean retention plateau appears as a wide flat in `d_loc(w_min)` (stable verdict), a smooth
   correlation-induced tail as `d_loc` drifting with `w_min` (⇒ marginal). The ligand weight is
   correlation-induced (57% oxygen), so the 2-hole block is expected to retain a ligand-Wannier natural
   state though it is single-particle-unoccupied — decided here, not asserted.
4. **`k` converged by the `d_loc(k)` plateau.** Increase `k` over {1,2,3} until adding a Wannier orbital
   no longer adds a retained local state. `k=1` ≡ the fixed basis (null comparison: {0,↑,↓,↑↓}). This
   closes an ordering trap — the cell-RDM can only *retain* the ligand orbital if `k` is large enough to
   *contain* it, so a too-small `k` would show a false-clean `d_loc=4` and miss the ZRS. **No plateau
   within `k∈{1,2,3}` ⇒ unconverged ⇒ marginal**, never vacuously passed.
5. **Gauge-tight operator extraction.** Build *every* dictionary operator as a matrix on the `M_N` model
   space and decompose `H_eff` by Frobenius (Hilbert–Schmidt) projection. **Completeness is pinned to a
   frozen scale:** the un-representable residual `||H_eff − P_dict(H_eff)||_F` must be below
   `ε_min·t_ref` (the smallest coupling the metric would ever count, `ε_min = 0.02`); above it ⇒
   incomplete (automatic-pass for fixed where product = model space; not for adaptive). A failure is **reported and logged as evidence toward the
   plaquette escalation** (the per-site `X_i^{ab}` cannot faithfully represent `H_eff` ⇒ the natural
   object isn't per-site) — not engineered around.
6. **Construction-validation gates** (independent of the compactness verdict): (a) non-singular, (b)
   symmetric under Cu0↔Cu1, (c) the *identical* procedure that runs at the next cluster size. Failing
   any blocks the build before the cluster grows.

**Data-driven plaquette escalation.** If the per-site irreducible remainder is a plaquette/ring operator
that per-site cannot host compactly — or the Frobenius check fails — switch the adaptive unit to the
plaquette. Recorded as a result, not a pre-choice.

## Scope & run order

- **Cu₂O₇ is a real (small) k=2 test, not plumbing.** It carries the correlation-induced ligand weight
  (57% oxygen) for the cell-RDM to retain, so it can produce a genuine result — most likely a
  Pareto-incomparable tradeoff (NULL, "extended-Hubbard restated," reached *via the metric*, not
  asserted), possibly a surviving novel operator. It simultaneously validates the construction
  (non-singular, Cu0↔Cu1-symmetric, identical to the larger-cluster procedure).
- **The WIN-capable gate is the 2×2 Cu plaquette** — the smallest cluster where ring/plaquette `V_novel`
  operators can exist — **not** the 4-Cu chain (Nagaoka-contaminated, ring-free).

## Pre-registration statement (the one paragraph)

> On Cu₂O₇ at the Hybertsen–Schlüter parameters we build the fixed one-band and the configuration-
> adaptive effective Hamiltonians by the *same* canonical projection downfolding, both reproducing the
> same lowest `M_N=(4,6,4)` exact states. The adaptive local basis uses per-site maximally-localized
> Wannier orbitals at a pinned wide projection window (shared O as tails); the single-particle floor
> only certifies well-definedness, and **retention is set by the many-body cell-RDM gap**, with `k`
> swept over {1,2,3}. Couplings are extracted by Frobenius decomposition on the `M_N` model space (with
> an explicit independence/completeness check), in one complete dictionary spanning `V_known` and
> `V_novel`. Complexity is the **2-D pair `(#local states, beyond-{t,U} operator complexity)`** — never
> summed — in binary and weighted forms, with bare-scale `t_ref` (robustness to interacting t) over the
> `ε` grid. We run **once**. **WIN** only if the adaptive pair Pareto-dominates the fixed pair at
> matched accuracy across the entire grid, both `t_ref`, and both forms, **and** a surviving operator
> lies outside `V_known`. If the pairs are Pareto-incomparable or the remainder ⊆ `V_known`, we record
> **"extended-Hubbard restated"** and pivot. If the verdict is `t_ref`/form/cutoff-sensitive, <2 `k`
> are well-conditioned, the cell-RDM gap is unclean, or the Frobenius check fails, we declare it
> **marginal** and escalate to the 2×2 plaquette.

---

**Status: FINAL — A–D pinned, building and running.** Per the PI's last pass ("you don't need my bless
again — you need the data"), the adaptive side is now implemented and Cu₂O₇ is run once against these
frozen thresholds, followed by the 2×2 plaquette gate. Results recorded under `results/`.
