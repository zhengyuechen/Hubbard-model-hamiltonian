# Pre-registration — the honest, calibrated downfolding harness (Path 2, Step 1)

**Status: FROZEN v5 (2026-06-28).** Gates, calibration cases, and pass/fail thresholds are committed
*before* the harness is built, so it cannot be tuned to pass. Supersedes the nickelate negative-Δ
pre-registration (protocol unrunnable as registered).

> **v5 changelog (review round 4, during build — code/spec reconciliation + a verified finding):**
> 1. **`O_extra` refinement owned.** The build uses the **first deterministically-enumerated wellposed
>    ≥3-body operator** as `O_extra` (not the named spin-conditioned hop). Sanctioned: the rank gate is
>    v4's operational definition of validity, the enumeration is deterministic (un-gameable), and
>    `R2(≤2)` registers *any* ≥3-body content by linearity, so a 3-body injection is the lowest-order
>    (most stringent) test of the **headline metric**. Code and spec now agree.
> 2. **Direct 4-body calibration added (Case 2b), with a finite-size finding.** A body-order rank
>    diagnostic (`results/.../bodyorder`) shows independent 4-body operators exist **only at N=4**
>    (rank ≤4 = 940 > ≤3 = 620); at N=3 they vanish by particle count and at N=5 they collapse into
>    ≤3-body (Δ=0). So: Case 2b **injects a genuine 4-body operator at N=4** to directly calibrate "no
>    ring/plaquette," and the findings must state that the "no 4-body" claim is **vacuous at N=3,5** (no
>    independent 4-body operator exists on those finite sectors). This removes the over-claim that a
>    3-body injection "represents the ring/plaquette class."
>
> **v4 changelog (review round 3, before any build):**
> 1. **Case 4 redesigned to generate-not-place.** v3's Case 4 hand-placed the ring in the low block, so the
>    downfold merely returned it (Case 2 embedded, not chain validation — false closure). v4: `H_low` is
>    plain ≤2-body; the beyond-2-body operator is *generated* by the 2nd-order downfold `−|w⟩⟨w|/G` of a
>    single high state, and the harness must detect/recover it end-to-end. The `min_eig_M`-stress is dropped
>    (conditioning is Case 3c's job; Case 4 runs clean at large `G`); the malformed bound `‖W‖²/G ≤ 0.02|c|`
>    is replaced by the next-order accuracy condition `‖w‖/G ≲ 0.1`.
> 2. **Case 1 is now an explicit golden-master regression.** Keep the hardcoded Phase-2 numbers (recomputing
>    would move the reference *with* shared-code drift and mask it); tolerance tightened to Lanczos noise
>    (≤0.05%); a mismatch triggers a documented re-baseline, never a silent tolerance loosen.
>
> **v3 changelog (review round 2, before any build):**
> 1. **Headline arm now calibrated.** The paper's load-bearing claim is the *complete by-body-order*
>    residual `R2(≤2)` (`phase2_complete_basis`: `kbody_ops`/`cumulative_R2`), a **different routine** from
>    `decompose`/`OPS`. v2 calibrated only the named-`OPS` arm. v3 runs the well-posedness gate **and** the
>    detection/recovery test against the **complete ≤2-body basis**, with the built-in **non-vacuity** rank
>    check (`rank(≤2-body) < full Hermitian-operator dim` on the manifold). Detectability against `OPS` does
>    *not* imply detectability against the complete basis, which can absorb a 4-body projection as a matrix.
> 2. **Case 3 hardened** to actually fire the A3/C3 fixes: a relative-vs-absolute-tolerance misclassification
>    sub-case, a **mocked** unconverged/ghost eigensolver return (a small exact matrix never ghosts), and a
>    `min-eig(M)≈0.5` boundary — all with `g_known`/`min-eig(M)` set **analytically** (no circularity).
> 3. **Case 1 anchored to the real Phase-2 numbers** (centered-R2 0.60/0.76/0.00%; `R2(≤2)` 0.30/0.41/0.00%),
>    not a fresh `<1%` — the N=4 margin is only 0.24%.
> 4. **End-to-end chain addressed (Case 4).** v1/v2 never calibrated "a many-body H whose downfold *produces*
>    a known beyond-2-body operator → harness detects it" — exactly what Step 2 relies on. v3 adds a
>    Löwdin-embedded-block Case 4 with an analytically-known downfold output, and a committed scope-limit
>    fallback if its perturbative window is too narrow.
> 5. Q1 pin: the rank gate runs on the **same** N-hole one-band C(8,N) basis the calibration `decompose`/
>    `cumulative_R2` use.

## Why this exists

The program's measurement machinery, not its choice of material, was the failure. Past "gates" were inline
human steps; the drivers discarded couplings, rank, and both conditioning numbers. **A null from that
pipeline is uninformative — you cannot tell "no new operator" from "the method is blind."** Step 1 builds
one measurement implementing every gate as code, *proven* on a known-null, a known-positive (against the
headline basis), a downfold-stress case, and an end-to-end case before it is trusted on any new model.
Step 2 (multi-orbital nickelate) is a separate later pre-reg consuming this harness.

## Scope

- **In scope:** `src/cuo_downfold/harness.py` + its calibration suite. Model-agnostic; `t_pp` does not enter
  Step 1.
- **Out of scope (Step-2 pre-reg):** the two-e_g + Hund nickelate builder, cluster size/geometry
  (dimension-feasibility gate), the `t_pp` model decision (below), the registered WIN/NULL.

## The harness — every gate as callable code

`assess(builder, params, N) -> verdict`:

1. **Retained manifold (A3/C3).** `low_states`: grow `k` until a real spectral gap is captured (no fixed
   `k=6`); degeneracy by a **relative** tolerance scaled to local level spacing (not absolute 1e-4);
   **convergence guard** — catch `ArpackNoConvergence`, verify `‖Hv−wv‖` per pair, re-solve with larger
   `ncv`/`k` or dense-fallback. Return the gap-separated block and the retained (weight > 0.5) block.
2. **Two conditioning numbers, both gated (B2/B3).** `zr_cond` = `zr_wannier` Löwdin ev.min; `min_eig_M` =
   `chi_block` overlap ev.min. `CLEAN` iff `zr_cond ≥ 0.05` **and** `min_eig_M ≥ 0.5`; else `MARGINAL`,
   no coupling/R2 interpreted.
3. **Operator arm, full (A1/A2/B1) — two metrics.** Keep `decompose`'s couplings, rank, R2, centered-R2.
   **(headline)** the **complete by-body-order** residual `R2(≤2)` via `cumulative_R2`/`kbody_ops`, with its
   non-vacuity rank check; **(secondary)** the named-`OPS` centered-R2. Add as code: identifiability
   (coupling determined only if outside the design matrix's null space — rank + leave-one-out stability);
   independence (a candidate cuts the relevant residual by `> 0.05` **and** is not a linear combination of
   the basis — evaluated only on a `CLEAN` manifold); the 16-vs-retained coupling cross-check; the ε-sweep
   `{0.02,0.05,0.10,0.20}`; dual `t_ref`.

## Calibration — frozen acceptance (harness VALIDATED only if ALL pass)

All operate on the same N-hole one-band C(8,N) basis.

### Case 1 — Known-NULL: cuprate Cu₄O₁₂ @ HS
`build_cu4o12` @ `{eps_d=0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2}`, N=3,4,5.
**Pass iff:** manifold `CLEAN`; named-`OPS` centered-R2 reproduces Phase-2 **0.60%/0.76%/0.00%** and
complete-basis **`R2(≤2)` reproduces 0.30%/0.41%/0.00%**, each within **≤0.05% abs** (Lanczos/floating-point
noise), with `rank(≤2-body) < full` (non-vacuous); reproduces `t`, `U≈9–11 t` within the 16-vs-retained
tolerance.
**Golden-master rule (frozen):** these reference numbers are **hardcoded**, not recomputed in-harness —
recomputing would move the reference together with any drift in the shared
`build_cu4o12`/`decompose`/`cumulative_R2` code and *mask* it. A Case-1 mismatch triggers
**investigate → consciously re-baseline with a documented reason**, never a silent tolerance loosen.
(Proves it won't manufacture a positive on the headline arm, and detects shared-code drift.)

### Case 2 — Known-POSITIVE: 4-site ring-exchange injection (against the headline basis)
`O_extra` = four-site cyclic ring exchange on the plaquette cycle 0→1→3→2→0 (two particles, spin-summed,
Hermitized), built as `op_ring(N)`. **Frozen well-posedness gate (runs before the test, on the C(8,N)
basis):** `rank([OPS, O_extra]) == rank(OPS)+1` **and** `rank([≤2-body, O_extra]) == rank(≤2-body)+1`
**and** `rank(≤2-body) < full Hermitian-operator dim`. Any failure ⇒ reject and rebuild (fallback:
spin-conditioned hop `(Sᵢ·Sⱼ)c†_{kσ}c_{lσ}`). *(The rank gate subsumes both v1 failure modes: a zero
operator adds no rank; an in-span operator does not augment.)*
Construct `H_target = Σ_{O∈≤2-body} g_O·O + c·O_extra` directly on the one-band space (cuprate-like
`g={t=0.25,U=2.5,V=0.4}`); **`c` set by construction** from `O_extra`'s Frobenius component orthogonal to
`span(≤2-body)` so the injected **complete-basis `R2(≤2)` = 0.15 ± 0.02**. Diagonalize → perfectly
conditioned `(w,A)`; run the operator arm.
**Pass iff (all):** (a) **detection** — complete-basis `R2(≤2) > 0.10` **and** named-`OPS` centered-R2
`> 0.10`; (b) **recovery** — adding `O_extra` to **both** dictionaries gives `|ĉ−c|/c < 0.10` and both
residuals `< 1%`; (c) **naming** — `O_extra` reported as the determined out-of-basis operator, stable
across the ε-sweep and both `t_ref`. (Proves it sees/names a real beyond-2-body operator *on the metric
that carries the paper*.)

### Case 2b — Direct 4-body (ring/plaquette) injection [N=4 only]
Because `R2(≤2)` catches ≥3-body content by linearity, Case 2 (3-body) already calibrates the headline
*metric*. Case 2b additionally injects a **genuine 4-body operator** so the specific "no ring/plaquette"
statement is calibrated directly. Per the body-order diagnostic, independent 4-body operators exist **only
at N=4** (rank ≤4 = 940 > ≤3 = 620; at N=3 they are identically zero, at N=5 they collapse into ≤3-body).
**Pass iff:** at N=4, `op_extra4` (the first wellposed 4-body operator) passes the dual rank gate; injected
at complete `R2(≤2) ≈ 0.15` it is detected (`R2(≤2) > 0.10`) and recovered (`|ĉ−c|/c < 0.10`).
**Finding to record (frozen):** at N=3 and N=5 no independent 4-body operator exists on the cluster, so the
"no ring/plaquette" claim is **vacuous there** — the findings must say so rather than imply 4-body absence
was tested at every filling.

### Case 3 — Known downfold-stress (calibrates the new manifold/conditioning code)
Synthetic, with all references (`g_known`, `min_eig_M`) set **analytically**, independent of the code
under test:
- **3a relative tolerance:** (i) a near-degenerate manifold with natural splitting **below** absolute
  1e-4 (the old absolute tol over-merges) and (ii) a wide manifold where absolute 1e-4 **under-merges**;
  the relative tolerance must return `g_known` correctly in both.
- **3b convergence/ghost guard:** feed `low_states` a **mocked** eigensolver result that is unconverged /
  contains a ghost pair (large `‖Hv−wv‖`); the guard must detect it and re-solve/reject, never silently
  accept. (A small exact matrix won't ghost, so the failure is injected.)
- **3c conditioning boundary:** an analytically constructed projected block with `min_eig_M = 0.49`
  (→ `MARGINAL`, no couplings read) and `0.51` (→ `CLEAN`).
**Pass iff** every sub-case behaves exactly as specified.

### Case 4 — End-to-end downfold→**generate**→detect (Löwdin-embedded block)
Tests that the *full chain* detects a beyond-2-body operator **produced by the downfold itself**, not one
placed by hand. Build `H = [[H_low, W],[Wᵀ, H_high]]` with **`H_low` a plain ≤2-body** extended-Hubbard
target on the one-band space (Case-2 couplings, **no ring placed**); a single high state
`H_high = G\,|h⟩⟨h|` a gap `G` above; and `W = |w⟩⟨h|` (`|w⟩` in the one-band space). The 2nd-order Löwdin
downfold onto the low block **generates** `H_eff = H_low − |w⟩⟨w|/G + \text{(next order)}`; the component of
`−|w⟩⟨w|/G` orthogonal to `span(≤2-body)` is an **analytically known, nonzero beyond-2-body operator**
`O_gen`.
**Construction (frozen):** choose `|w⟩`, `G` so that (i) `O_gen` passes the well-posedness rank gate
(`rank([≤2-body, O_gen]) == rank(≤2-body)+1` on the same C(8,N) basis — reject and re-pick `|w⟩` otherwise;
`−|w⟩⟨w|` is sign-definite, so `O_gen` is a known beyond-2-body operator, not necessarily ring exchange);
(ii) its magnitude gives injected complete-basis `R2(≤2) ≈ 0.15` (detectable); (iii) the next-order accuracy
ratio `‖w‖/G ≲ 0.1`, so the analytic output is good to ~10% — which makes `min_eig_M ≈ 0.99` automatically
(**clean — no conditioning stress here; that is Case 3c**).
Run the **full chain** (`low_states` → conditioning gate → `chi_block` → complete-basis decompose) on the
exact eigenstates of the full block `H`.
**Pass iff:** the chain reports `CLEAN`; detects `R2(≤2) > 0.10`; and recovers `O_gen`'s coefficient within
**10%** (tolerance set by `‖w‖/G`). This calibrates "an actual downfold **produces** a known beyond-2-body
operator → the harness detects it end-to-end" — closing the residual v3 left open.
**Committed fallback:** generation at large `G` decouples accuracy from conditioning, so this is achievable;
but if in build no `|w⟩` yields both a rank-augmenting `O_gen` and `R2(≤2)≈0.15` at `‖w‖/G ≲ 0.1`, **drop
Case 4** and state in the findings that the downfold→produce→detect chain is **uncalibrated**, that **Step 2
is the first end-to-end test**, and that a Step-2 null therefore carries blind-chain-vs-real-null ambiguity.
(Silence is not an option.)

**Validation rule (frozen):** harness `VALIDATED` for new models **iff Cases 1–3 pass and (Case 4 passes
OR its scope-limit fallback is stated).** A known-positive / downfold-stress / end-to-end failure means the
method is blind/fragile — **fix the harness, not the thresholds.**

## Program-level decisions kept with the spec

- **`t_pp` scope — conscious call.** `build_cu4o12` has no `t_pp`; O–O hopping is a *source* of the
  3-site/ring terms hunted. Harness is `t_pp`-agnostic (Step 1 unaffected); the **Step-2 model should
  include `t_pp`** — flagged for the Step-2 pre-reg.
- **Step-2 motivation — compute, don't extrapolate.** The doped-R1 trend at physical U does not extrapolate
  to a crossover at nickelate Δ (flat ~0.20; bare≠effective Δ). Step 2 *computes*; a `MARGINAL`/null routes
  onward (`t_pp≠0`, larger cluster, Path 1). A `MARGINAL` at negative Δ is an expected, reportable outcome.

## Caveats kept with the result

- Cases 2–3 isolate the measurement/conditioning arms; Case 4 (or its stated limit) covers the chain.
- `zr_wannier` ignores `U_d/U_p`; the ZR orbital basis is U-independent.
- Finite cluster; static; `t_pp=0` baseline (see the conscious call).

## New code vs reused

- **Reused unchanged:** `build_cu4o12`, `zr_wannier`, `spin_lift`, `op4`, `chi_block`, `decompose`, `OPS`,
  `kbody_ops`, `cumulative_R2`.
- **New:** `harness.py` (`low_states`; two-conditioning gate; full operator arm incl. the complete-basis
  headline metric, identifiability/independence/ε-sweep/dual-`t_ref`/16-vs-retained; `assess`); `op_ring`
  (+ the dual rank-augmentation well-posedness gate, fallback spin-conditioned hop); `synthetic_target`;
  `stress_target` (3a/3b/3c); `embedded_block` (Case 4); the four-case calibration suite in
  `tests/test_harness.py`.

**Status: ready for re-review (v3).** Frozen before building.
