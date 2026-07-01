# Pre-registration — the minimal multi-band CT reframe on Cu₄O₁₂

> **CLOSED (2026-06-28) — vacuity confirmed on a measured number; not built.** The terminal k-check
> (`results/2026-06-28_041832_ct-reframe-k-check/`) measured the two-band (ZR + antibonding $b_{1g}$)
> retained manifold at **k = 64** (N=4), far below the **k > ~107** the complete-≤2-body non-vacuity
> requires (the 16-mode ≤2-body dictionary, ~2896 ops, would otherwise span the manifold's entire
> Hermitian space → R2(≤2)≡0, no teeth). So only the weaker named-dictionary version was ever available;
> per the freeze criterion that is a **pause**. Streaming feasibility itself was fine (45–82 s, ~336 MB);
> the wall is manifold *smallness*, not compute. Combined with the nickelate's feasibility cap, this is
> the recurring finite-cluster boundary now named in the paper's discussion (the "multi-band frontier"
> paragraph). **Disposition: ship the cuprate paper; the multi-band-with-teeth question is a
> larger-method (DMRG/DMET/HPC) program.**

**Status: FROZEN v2 (2026-06-28) → CLOSED (vacuity).** Three seams fixed and converged; feasibility
pre-flight + terminal k-check done; closed without build per the measured vacuity.

> **v2 changelog (review round 1):**
> - **Seam 2 (decisive) fixed.** v1 defined the CT band *from the dark states it must span* — the Phase-1
>   circular-projection trap, and v1 wrongly touted it as a virtue ("not a guessed orbital"). v2 uses a
>   **construction-independent local CT Wannier** (a different eigenvector — the antibonding $b_{1g}$ — of
>   the *same* per-Cu 5×5 block `zr_wannier` already diagonalizes), so the "CLEAN on the larger manifold"
>   self-check becomes a **real test that can fail** (→ MARGINAL → genuine finding).
> - **Seam 1 fixed.** The CT-active anchor is now a synthetic cluster with an analytically-known two-band
>   downfold run through the **full projection chain** (validates the projection step), not a model-space
>   injection that bypassed it.
> - **Seam 3 fixed.** The NULL is reframed honestly: "two bands suffice" ≈ known JSW/HS downfolding +
>   restates our own conditioning finding (modest); the new content is the operator-content verdict +
>   the discipline. Dropped "New, sharp."
> - Kept as-is (correct): Finding-1 ownership (full 16-mode operator-arm rebuild + two-band `V_known` +
>   re-calibration, no validation transfer) and the operator-basis feasibility pre-flight.

Carries the Step-2 review's lessons forward (the operator arm is *not* reusable as-is — owned below).

## The bar — what new result, not precluded

> The cuprate one-band program **provably deletes** a set of low-energy charge-transfer (CT) states — the
> conditioning gate found them one-band-*dark* (zero one-band weight) above a clean spectral gap. "What do
> the deleted states require — does a **two-band** (ZR + CT) effective model fold into two-band
> extended-Hubbard, or need a beyond-Hubbard **inter-band / ring / plaquette** term?" is well-posed and
> **cannot be answered by a model that deleted them.** It is the *minimal* multi-band question, on the
> plaquette already in hand.

**Why this beats the nickelate as the multi-band bet:** same operator-arm rebuild cost, but **no new
material, no new builder** (the Cu₄O₁₂ ED for N=3,4,5 is computed), and it **keeps the 4-site plaquette**
— so ring/plaquette inter-band terms *are* testable (the 2-Ni nickelate cluster can't reach them). The
question is also sharper: the deleted states are an explicit, identified object, not a hoped-for effect.

**Honest EV (same discipline):** base rate (every downfold so far = extended-Hubbard) says the likely
outcome is a **bounded null** — "two-band extended-Hubbard suffices; the second band carries no
beyond-Hubbard inter-band term." That null is **modest** — close to known three-band→two-band downfolding
and partly a restatement of this program's conditioning finding (see Registered Reads); its new content is
the operator-content verdict + the discipline, *not* "two bands needed." A **positive** (an
inter-band/ring/plaquette term required) would be the actual new physics, and is base-rate-unlikely.
Compute-don't-extrapolate.

## What is reused vs genuinely new (own the rebuild — Step-2 Finding 1)

- **Reused:** the existing Cu₄O₁₂ ED (N=3,4,5 spectra), the identified CT (one-band-dark) states above the
  gap, `chi_block` / conditioning, the harness's gate *logic* (identifiability, dual rank well-posedness,
  ε-sweep, dual `t_ref`, complete-basis non-vacuity).
- **NEW (the bulk of the work):** the **two-band model space** is 4 sites × 2 local states × 2 spin = **16
  spin-orbitals** — a different Fock space. So `op4`/`kbody_ops`/`OPS`/`wellposed`/`op_extra` must be
  **rebuilt** on it, and `V_known` becomes a **two-band extended-Hubbard** dictionary (intra-band $U$,
  inter-band $U'$, inter-band hybridization/hopping, inter-band exchange, plus the one-band beyond-Hubbard
  set per band). **The VALIDATED stamp does not transfer** — the full calibration suite (Cases 1–4,
  including an **inter-band** known-positive) must be **re-run on the 16-mode two-band space** before any
  verdict.

## The second local state — construction-INDEPENDENT (seam 2 fix)

The per-site CT state is a **local, construction-independent CT Wannier**: a *different eigenvector of the
same per-Cu 5×5 Cu+4O block `zr_wannier` already diagonalizes* — the **antibonding $b_{1g}$** combination
(`v[:,4]`, the $d$–O antibonding / ligand-hole partner of the bonding ZR ground state `v[:,0]`), with the
non-bonding O combinations as the alternative. It comes from local atomic symmetry, **not** from the global
dark states — exactly as the ZR orbital is built (a local diagonalization, not the global ground state).

*Why this is load-bearing:* deriving the band from the dark states it must span (v1) makes "the two-band
space captures the deleted states" true by construction and the CLEAN self-check **tautological** — the
Phase-1 trap. With a construction-independent band the self-check **can fail**: the independent ZR+CT space
might *not* capture the dark states → MARGINAL → a genuine finding (the dark states need a more-delocalized
second band, or three bands). The version that can't fail learns nothing; this one can.

## Anchors (seam 1 fix — validate the PROJECTION, with the CT band active)

- **λ=0 (decouple):** with the CT band's coupling to the ZR band off, the two-band chain reproduces the
  validated **one-band** harness exactly (energy + R2 to the one-band golden master).
- **CT-active anchor (required, projection-level):** a **synthetic cluster with an analytically-known
  two-band downfold**, run through the **full projection chain** (`low_states` → project onto the
  construction-independent ZR+CT Wannier space → `chi_block` → two-band operator arm) — the
  Case-1-golden-master analog with the **CT band on**. This validates the genuinely-new, uncertain step —
  projecting the exact spectrum *including the dark block* onto the independent two-band space — *not* a
  model-space injection (which bypasses the projection: the v1 error). Must use the construction-independent
  band above, or it anchors a circular construction.

## Method

1. Build the two-band model space (ZR + CT local states per Cu) on Cu₄O₁₂; project the exact low-energy
   spectrum (now **including** the previously-deleted CT block) onto it.
2. `chi_block` → both conditioning numbers. With the **construction-independent** CT band, "CLEAN on the
   larger manifold" is a **genuine test that can fail**: if the independent ZR+CT space does not capture the
   dark states, the manifold stays MARGINAL → a real finding (a more-delocalized second band, or three
   bands, is needed) — not a tautology.
3. Two-band operator arm: complete-by-body-order residual `R2(≤2)` against the **two-band** dictionary,
   with the non-vacuity rank check; identifiability + dual rank well-posedness + ε-sweep + dual `t_ref`.

## Registered reads (pre-committed)

- **WIN:** a determined **inter-band / ring / plaquette** operator outside two-band extended-Hubbard
  survives all gates on a CLEAN manifold. Report it, symmetry, magnitude. *(New physics.)*
- **NULL (frame honestly — seam 3):** two-band extended-Hubbard spans `H_eff`; no surviving novel operator.
  "Two bands suffice" is close to known three-band→two-band downfolding (Hybertsen–Schlüter, JSW) and
  partly restates this program's own conditioning finding, so the NULL is **modest**. The genuinely-new
  content is (i) the **operator-content verdict** — no inter-band/ring/plaquette term beyond two-band
  extended-Hubbard, *on a plaquette where ring/plaquette can exist* — and (ii) the
  identifiable/conditioned/complete-basis discipline. Present it as **completing the cuprate paper's
  conditioning finding by exhibiting the minimal adequate model** (it grows that paper), not as "two bands
  needed." The WIN is the actual new physics, and base-rate-unlikely.
- **MARGINAL:** even two bands leave a dark/ill-conditioned residual → report it (points toward three-band)
  and do not read operators there.
- Standing rule: reopen a frozen case only if it is *wrong*, never for a tighter variant.

## Feasibility (pre-flight — DONE; `results/2026-06-28_035414_ct-reframe-feasibility/`)

ED in hand; model-space sectors small: $\binom{16}{N}=560/1820/4368$ (N=3/4/5). The complete-≤2-body
two-band dictionary is **~2896 operators** (Sz-conserving, Hermitian-deduped). The fit is cheap (each
enters as $C^\dagger O C$, $k\times k$, $k\sim$ tens), but **holding all 2896 dense is 77–442 GB** —
infeasible. **Build requirement (folded into the plan):** the two-band operator arm must **stream** —
build each operator (sparse) → project to $k\times k$ → discard — *not* return a list as the one-band
`kbody_ops` does. With streaming/sparse construction the complete-basis arm runs on the workstation; the
**named two-band Hubbard–Kanamori dictionary** (dozens of ops) is the trivially-feasible baseline, with
the streamed complete basis as the non-vacuity check. No HPC.

## Caveats

- Finite cluster; static; a two-band-sufficiency statement is a cluster statement, not a phase boundary.
- The two-band operator arm is **new, uncalibrated code** until its calibration suite is green on the
  16-mode space (the CT-active anchor is the load-bearing check).
- "Minimal multi-band" = ZR + one CT state per site; if MARGINAL persists, the honest next step is the full
  three-band target, not more two-band variants.

**Status: FROZEN v2 (2026-06-28).** Bar cleared; the operator-arm rebuild + re-calibration owned; the
feasibility number is in hand (streaming/sparse arm required, no HPC). Next: writing-plans → build.
