# Pre-registration — Step 2: the two-e_g + Hund nickelate through the validated harness

**Status: NOT READY — review round 1 found the build materially undercounted (see corrections); a
strategic decision precedes any freeze.**

## Review round 1 — material corrections (verified; own them before any freeze)

1. **"Reuse the entire validated harness" is FALSE.** Confirmed in source: `op4`/`kbody_ops` build on
   `make_basis(8,N)` (single-orbital, 4-site), `OPS` is the single-band 14-op list, `NN/DIAG/NN_ADJ` are
   the 4-site single-orbital lattice. A two-$e_g$ model is a **different Fock space**. So the operator arm
   — complete-≤2-body basis, `OPS` dictionary, `wellposed`, `op_extra`/`op_ring` — must be **rebuilt** for
   the multi-orbital space, and `V_known` must become the full **Hubbard–Kanamori** set (intra-$U$,
   inter-orbital $U'=U-2J_H$, Hund $J_H$ spin-flip + pair-hopping). Reusing single-band `OPS` would flag
   ordinary Kanamori terms as "novel" — the $t_{pp}$ dictionary-incompleteness trap, escalated.
   **The VALIDATED stamp does NOT transfer:** all four calibration cases ran on the single-orbital space,
   so Step 2 must **re-run the full calibration suite on the multi-orbital space** (including an
   inter-orbital known-positive) before any verdict. The v1 "new code = `build_nio_2eg` + two-orbital ZR"
   undercounts by the entire operator arm.
2. **Honest expected value:** a MARGINAL "one band insufficient → two bands" verdict largely **restates
   field consensus** (nickelates-are-multi-band is the bilayer debate's premise); the "quantified
   inadequacy" novelty is thin. The real novelty rides on the two-band operator hunt, whose base rate
   (every downfold so far = extended-Hubbard) points to **another bounded null** ("two-band
   Hubbard–Kanamori suffices") — citable in a contested area, but the *same kind* of result as the
   cuprate program, on a new material. Bar cleared, payoff modest.
3. **Feasibility caps at 2-Ni = bond-level, not a plaquette.** 4-Ni × 2-$e_g$ ≈ 40 spin-orbitals → ED
   hopeless; 2-Ni (~18–22 modes) is feasible but is the Cu₂O₇-analog — **no plaquette, no ring/cyclic
   terms.** So the ring/plaquette *nickelate* question is infeasible by ED (needs DMRG/DMET/HPC); even the
   inter-orbital hunt is bond-restricted. State this consequence, don't just gate on it.
4. **The λ=0 anchor validates the channel that is off.** A single-orbital ($d_{x^2-y^2}$) limit reproducing
   the cuprate harness checks only the channel whose physics is already validated; the $d_{z^2}$ +
   inter-orbital Wannier mixing (the whole point) is inactive there. A **second anchor with $d_{z^2}$
   active and a known answer** is required — and is hard.

**Cheaper sibling (same operator-machinery cost, no new material/builder/feasibility wall):** the minimal
multi-band **CT reframe on the Cu₄O₁₂ already in hand** — include the one-band-dark charge-transfer states
the conditioning gate deletes, build the 2-state-per-site effective model, and ask whether *it* needs
beyond-Hubbard terms. It keeps the **4-site plaquette** (so ring/plaquette IS testable, unlike 2-Ni),
reuses the existing ED, and asks a sharper question (the one-band model *provably* deletes those states).
Nickelate's only edge over it: contested material → a null is more citable, and it tests Hund (a genuinely
new interaction). Both still need the multi-band operator-arm rebuild.

---

**(v1 spec below, retained for the record — superseded by the corrections above on the "reuse" claim,
the new-code count, the feasibility consequence, and the anchor.)**

**Status: READY FOR REVIEW (v1).** Not yet frozen — expects the same adversarial review rounds the
harness pre-reg went through. No build until frozen + reviewed.

## The one-sentence justification (the bar)

> Whether the **two-e_g + Hund** structure nickelates force — absent from the single-orbital failure
> map's model — requires a beyond-Hubbard **inter-orbital** operator, or whether one band even suffices,
> is a question the failure map could **not pose** (its model has one orbital); so any outcome (a
> surviving inter-orbital term, *or* a quantified one-band-inadequacy verdict for nickelates) is new and
> not precluded.

**Why not precluded:** the failure map established that the *single-orbital* one-band form holds across
the cuprate positive-Δ plane; it is silent on a second orbital. The nickelate's defining feature — the
$d_{z^2}$ orbital + Hund $J_H$ — is a genuine *source* of inter-orbital structure the cuprate study never
contained. This also speaks to the live experimental debate on whether infinite-layer / bilayer
nickelates are one-band or multi-band.

**Honest prior:** given the program's track record (everything cuprate folds into extended-Hubbard), the
*likely* outcome is that the one-band downfold is **ill-conditioned** (the second $e_g$ is low-energy, not
an integrable-out high-energy state) → the honest effective model is **two-band**, and the question
becomes whether *that* needs an inter-orbital beyond-Hubbard term. That is exactly what the harness's
conditioning gate is built to detect. Framed **compute-don't-extrapolate**: a NULL (folds into multi-band
extended-Hubbard) is a clean, new nickelate statement; a WIN (a determined inter-orbital operator) is the
sought new physics; a MARGINAL one-band → two-band reframe is the expected, reportable middle.

## Scope — Phase A (this doc) vs Phase B

- **Phase A:** the **minimal** two-$e_g$ Hund Ni–O cluster — each Ni carries $d_{x^2-y^2}$ **and**
  $d_{z^2}$, bridging O $p$, on-site $U$, Hund $J_H$, and inter-orbital $U'=U-2J_H$; **$t_{pp}$ included**
  (the harness pre-reg's conscious call: O–O hopping is a source of the hunted 3-site/ring terms). Smallest
  cluster where inter-orbital/Hund physics exists. Isolates the new degree of freedom from bilayer
  geometry, mirroring the cuprate minimal→full layering.
- **Phase B (deferred):** the bilayer **La₃Ni₂O₇** geometry (interlayer $d_{z^2}$ coupling, $d^{7.5}$) —
  the current high-$T_c$ nickelate — only if Phase A is informative and feasible.

## Pre-flight gate — dimension feasibility (decide the cluster BEFORE freezing)

A two-$e_g$ model doubles the d-orbital count and (for $d^7$–$d^8$) raises the hole count, so sector
dimensions can explode. **Before freezing, compute** the fixed-$(N,S_z)$ sector dimensions for candidate
clusters (1-Ni reference; 2-Ni minimal; 2-Ni+more O) and commit to the **largest that runs by sparse
Lanczos on the workstation** (target: ground + low manifold in minutes, as Cu₄O₁₂ did). If even the 2-Ni
minimal exceeds it, record that and either (a) truncate the O basis (σ-only) or (b) flag HPC. *No cluster
is frozen until this number is in hand* — the lesson from the cuprate Cu₂O₇→Cu₄O₁₂ escalation.

## Method — run through the VALIDATED harness, with one extension

Reuse `assess` unchanged for the conditioning + operator arm; the **one new piece** is a two-orbital ZR /
Wannier construction (the one-band model space is no longer a single $d_{x^2-y^2}$ orbital). Concretely:

1. Build the two-$e_g$ Ni–O cluster (new builder `build_nio_2eg`, cross-checked against `fermion.py` like
   `build_cu4o12` was).
2. Attempt the **one-band** downfold (per-Ni $d_{x^2-y^2}$-ZR orbital) through `assess`; read both
   conditioning numbers.
3. If the one-band downfold is **MARGINAL/singular** (expected), build the **two-band** model space
   (per-Ni $d_{x^2-y^2}$ + $d_{z^2}$ ZR orbitals) and re-run the operator arm there — the harness's
   complete-by-body-order metric and gates transfer unchanged to the larger one-band-per-orbital space.

## Registered reads (pre-committed)

- **WIN:** on a CLEAN (one- or two-band) sub-manifold, a determined **inter-orbital / Hund-induced**
  operator outside (multi-band) extended-Hubbard survives all harness gates (identifiability, dual rank
  well-posedness, ε-sweep, dual $t_{ref}$, complete-basis non-vacuity). Report it, its symmetry, its
  $J_H$-dependence. *(The new physics.)*
- **NULL:** the effective model is spanned by (multi-band) extended-Hubbard with no surviving novel
  operator → a clean "nickelates need no beyond-Hubbard term beyond multi-band extended-Hubbard on this
  cluster" — new, since the cuprate study could not address multi-orbital.
- **MARGINAL → reframe:** one-band ill-conditioned (the $d_{z^2}$ is low-energy) → report the
  one-band-inadequacy verdict (itself the answer to "is one band enough for nickelates?") and proceed to
  the two-band operator hunt. Expected outcome.
- All subject to the standing rule: a frozen case reopens only if it is *wrong*, never for a tighter variant.

## Parameters (anchor; confirm at freeze)

Anchor to a real nickelate set rather than guessing: e.g. bilayer La₃Ni₂O₇ cluster fits (Δ_dp ≈ 3.5 eV,
$U\approx6$, $J_H\approx0.95$, $d^8\sim70\%$; Takegami et al. analog) for the small-positive-Δ, strong
$d^8\underline L$ regime; or infinite-layer values (Been et al. 2021) for the Mott-Hubbard side. The exact
table is confirmed at freeze (don't inherit cuprate $U$'s); $U'=U-2J_H$, $J_H$ as the key new knob.

## Caveats kept with the result

- Finite cluster; static; the one-band-vs-two-band verdict is a cluster statement, not a thermodynamic
  phase boundary.
- The harness is validated for the measurement + conditioning + end-to-end chain (cuprate-calibrated); the
  two-orbital ZR construction is **new code** and must itself be cross-checked (a λ=0 / single-orbital
  limit reproducing the cuprate harness is the natural anchor).
- Bilayer/$d^{7.5}$ physics (Phase B) is out of scope here.

## New code vs reused

- **Reused:** the entire validated harness (`assess`, `operator_arm`, conditioning, well-posedness gate,
  complete-basis metric, Case-style calibration).
- **New:** `build_nio_2eg` (two-$e_g$ + Hund + $t_{pp}$ Ni–O cluster, cross-checked); the two-orbital ZR /
  Wannier model-space construction; the dimension-feasibility pre-flight script.

**Status: ready for review (v1).** The bar sentence is met; the cluster is not frozen until the
feasibility number is in hand.
