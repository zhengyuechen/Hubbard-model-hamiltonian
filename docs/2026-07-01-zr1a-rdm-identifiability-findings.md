# ZR-1a: full-vs-projected-vs-model two-body RDMs — representability strong, identifiability poor

**Date:** 2026-07-01 · **Cluster:** Cu4O12, HS params (Δ=3.6, U_d=8.8, t_pd=1.3) · **Orbital:** fixed ZR Wannier (one per Cu), *not* W\*-optimized · **Status:** computed, reviewed.
**Code:** [`src/cuo_downfold/zr1a_rdm.py`](../src/cuo_downfold/zr1a_rdm.py) (parent), [`src/cuo_downfold/zr1a_rdm_sz.py`](../src/cuo_downfold/zr1a_rdm_sz.py) (Sz-resolved doped), [`cuprate_config_adaptive_check/discover_operators.py`](../cuprate_config_adaptive_check/discover_operators.py) (fixed) · **Raw output:** `results/2026-07-01_133006_zr1a-rdm-dmd/`

---

## TL;DR

Testing the "extended-Hubbard confirmed" null against the strongest available target — the **full two-body reduced density matrix** (not just the des-Cloizeaux energy matrix the prior operator hunt used), with a **density-matrix-downfolding (DMD)** fit and **multistart identifiability** analysis.

1. **Representability — strong null.** The fixed ZR one-band + extended-Hubbard operator family reproduces the exact two-body RDM to **0.07% (parent N=4)** and **4.3% (doped N=5, degeneracy-resolved)**. No evidence for a missing operator in either sector.
2. **Projection stress — rises sharply with doping.** The distortion from projecting onto the ZR space grows from **0.08% (parent) → 5.95% (doped)**; the doped carrier carries real oxygen weight (per-Cu occupation 1.19 vs the one-band 1.25).
3. **Identifiability — poor per single sector, largely lifted by joint fitting.** A single-sector GS two-body RDM constrains only **2/12 coupling directions at the parent, 5/12 doped**. **Single-sector fits constrain mainly `t+X`, but a joint `N=4+N=5` fit separates `t` and `X` (rank → 11/12; only the benign `U+V+Vp` density gauge stays flat). `X` remains small and weakly pinned, while the remaining weak directions lie mainly in the density/pair sector.** (See the joint-fit update section.)
4. **Discovery engine — now reproducible, but data insufficient for a positive.** `discover_operators.py` was fixed (multistart → global minimum + a stability margin). It is now deterministic and reproducible, reliably rejects all decoys, but under a conservative bar (k=2) warrants **no operator**: V is the leading candidate yet under-identified (~1.7σ).

**One-line verdict:** *Fixed ZR + extended-Hubbard is representationally sufficient for the parent and doped two-body correlations. Single-cluster single-sector fits are badly under-identified (t and X confounded into t+X), but a joint N=4+N=5 fit separates t and X (t determined, X small); the residual weak directions are the density/pair sector, and no operator is yet robustly warranted under the identification protocol.*

---

## What was computed

For the exact Cu4O12 ground state, on the fixed ZR one-band orbital, three two-body RDMs on the 8 effective spin-orbitals were compared:

- **Γ_full** — the true two-body RDM of the full multiband GS restricted to the effective orbitals (via the two-hole-removal Gram construction).
- **Γ_P** — the RDM of the normalized *projected* state `P_W|GS⟩/√ret` (the des-Cloizeaux/Löwdin one-band representation).
- **Γ_model** — the RDM of the ground state of a fitted extended-Hubbard model `Σ g_k O_k` (12-operator PHYS dictionary), fit by DMD to reproduce Γ_full.

Metrics (shape = trace-normalized, isolating correlation structure from the ~1–9% particle-number leakage):
`D²_projection = ‖Γ_full − Γ_P‖`, `D²_model = ‖Γ_full − Γ_model‖`, `rank J` (numerical rank of ∂Γ_model/∂g — how many couplings the RDM constrains), and the multistart coupling spread.

**Degeneracy control (mandatory).** The parent (N=4) GS is non-degenerate. The doped (N=5) GS is degenerate; restricting to the definite-Sz block (N↑=3, N↓=2) leaves a **residual 2-fold spatial degeneracy**, handled with an **equal-weight ensemble** RDM. Full and model ensembles are both C4-symmetric (per-Cu occupations equal to 3 decimals), confirming they compare like-for-like.

---

## Results

| quantity | parent N=4 | doped N=5 (Sz-resolved, ensemble) |
|---|---|---|
| GS | non-degenerate (gap 0.051) | 2-fold degenerate → equal-weight ensemble |
| retention `ret` | 0.986 | 0.787 (reproduces the failure-map value) |
| **D²_projection** (shape) | **0.08%** (raw 0.78%) | **5.95%** (raw 13.1%) |
| **D²_model** (shape) | **0.07%** | **4.28%** |
| **rank J** | **2/12** | **5/12** |
| dominant sensitive direction | `t+X` | `t+X` |
| restart spread (max σ) | 0.23 | 0.25 |

*(The un-resolved all-Sz doped run gave D²_model = 32% and rank 11/12 — both artifacts of the ground-state degeneracy, dissolved by the ensemble. The 32% is not a physical operator-insufficiency signal.)*

---

## Interpretation

**Representability.** D²_model ≈ D²_projection in both sectors (and the fitted model is marginally *closer* to Γ_full than the projection is), so the extended-Hubbard family spans the true two-body correlations. This hardens the program's "extended-Hubbard confirmed" negative: it now survives the full-RDM target, not only the des-Cloizeaux energy matrix. *Caveat (do not overstate):* this is "no evidence for a missing operator in this cluster/sector," not proof of general completeness.

**Projection stress.** The one-band ZR space holds the parent almost exactly but is genuinely strained at doping (≈6% correlation distortion; oxygen weight on the carrier). The operators absorb this into effective couplings, but the representation itself is no longer near-exact once doped.

**Identifiability (the core finding).** The single-cluster two-body RDM is severely under-determined: rank 2/12 at the parent (the GS is charge-quiet, so only the effective-hopping combination `t+X` moves the RDM; U and J are flat), rising to only 5/12 when doping unfreezes charge. Crucially **X remains confounded with t** in both sectors — the density-assisted hopping cannot be separated from bare hopping. This is the mechanism behind the audit's Cu2O7 P-sign flips and the discovery engine's fragility: the fits are flat in most coupling directions.

**Discovery engine.** The fix (multistart to the global minimum; promote only if the held-out improvement exceeds k=2 × its restart spread) makes `discover_operators.py` deterministic and reproducible, and reliably rejects all decoys (improvement ≤ 0). Under this honest bar no operator is warranted: V's held-out improvement (+0.6, cleanly above every decoy) is only ~1.7σ of its restart spread. The earlier single-start "PASS: V only" was non-reproducible; lowering k until V passes would reintroduce threshold-shopping.

---

## Update: joint N=4+N=5 identification-grade fit

Fitting **one shared** coupling set `g` to `{low spectrum + GS ρ²}` of **both** N=4 (Sz=0) and N=5 (Sz=½) (code `src/cuo_downfold/joint_dmd.py`):

- **Rank J jumps 2/12 (parent) or 5/12 (doped) → 11/12.** The sole exactly-flat direction is `U≈V≈Vp` — the total density-density combination, physically a constant on a fixed-filling manifold (a benign gauge), **not** t–X.
- **t–X confounding is broken.** The (t,X) Jacobian sub-block is rank-2 (both stiff): `t ≈ 0.19–0.28`, `X ≈ 0 (±0.03)`. X separates from t but is *bounded small*, not precisely pinned (its restart spread ≈ its magnitude). Why it works: X = (density)×hop, so the two fillings weight it differently from bare t, and the low spectrum breaks the |g| scale degeneracy.
- **Residual limitations:** rugged landscape (few restarts reach the best min); the density/pair couplings `U, P, Pp` stay weakly constrained (restart spread ~1); **physical bounds were required** to stop `U,V,Vp` blowing up — the low-energy observables genuinely under-constrain the charge sector.

## Update: transitions + X profile-likelihood (step 1–2)

Adding **charge/hopping** then **pair** transition observables (each block divided by its target norm so none dominates), code `src/cuo_downfold/joint_dmd_trans.py`, `joint_dmd_pair.py`:

- **Charge/hopping transitions** regularized the landscape (restarts reaching the best min 2/32 → 22/32, so the intervals became trustworthy): `t` determined (~0.4), `X` bounded small.
- **Pair transitions** (singular values of `⟨Ψ^{N−2}|a↑a↓|Ψ^N⟩`) tightened the pair sector ~2×: **P (±0.68→±0.26), Pp (±0.86→±0.40)**. P, P′ are identifiable *only after pair-sensitive data are added*.
- **X profile-likelihood:** X is small and **sign-unstable** (main fit −0.16 vs profile minimum +0.05), consistent with zero; `|X| ≲ 0.15`.
- **Coupling drift:** the fitted couplings shift with the observable set (`t`: 0.28 → 0.38 → 0.52; `U`: 4.6 → 7.0), and the joint fit leaves a ~11% aggregate residual — so a *single, observable-independent coupling vector does not fit all targets perfectly*. The robust conclusions are qualitative (X small; P,Pp O(1–2); t O(0.3–0.5); V,Vp still loose), not precise values.

**Key interpretation:** *The operator family remains adequate, but a single, observable-independent coupling vector does not fit all targets perfectly. X is small and sign-unstable; P,P′ become identifiable only after pair-sensitive data are added.*

## Update: multi-Δ transferability (sharpened — step 3)

Stricter protocol (KLOW=8, 32 warm+broad starts, block-normalized, identical bounds; `src/cuo_downfold/joint_dmd_multidelta_sharp.py`). A tentative coarse run (KLOW=6, 16 starts) had *suggested* target-dependence; **the sharpened run reverses it — the scatter was optimizer noise.**

- **A transferable smooth model exists (outcome 1).** A **linear** `g_k(Δ)` fit across Δ∈{3.0,3.6,4.2} reaches training residuals (0.325, 0.314, 0.299) *as good as* the independent per-Δ fits (0.344, 0.323, 0.311), and predicts the held-out **Δ=3.9 at the refit floor** (0.304 vs 0.301, **ratio 1.01**). With 3 training points a linear model is over-constrained, so this is a genuine smoothness test.
- **X ≈ 0 across the whole regime.** Well-converged X = −0.01, −0.04, +0.05 at Δ = 3.0, 3.6, 4.2 (the coarse run's "X = −1.1 at Δ=3.0" was a bad local minimum). **Density-assisted hopping is not important in this parameter regime.**
- **The identifiable object is the smooth g(Δ) family + the observables, not every raw coefficient.** HS profile intervals: t∈[0.33,0.71], X∈[−0.79,−0.04] (best ≈0), V≈−1.5, Vp≈−2, P∈[−2.9,−0.7], Pp∈[2.1,4.4]. The density/pair couplings keep loose *individual* bounds but move together as a smooth transferable family.

**Corrected conclusion:** *observable transfer is excellent AND a smooth, transferable coupling model exists; the earlier apparent target-dependence was optimizer noise. X is negligible across the regime.* (Do not over-read the loose per-coupling intervals — judge on identifiable combinations / the smooth family, which transfer.)

## Validation

- Two-body Gram construction matches direct fermion-string evaluation **exactly** (parent 0e0, doped 3.5e-18).
- `Tr Γ_P = N(N−1)` exactly; the ρ⁽¹⁾ contraction `Σ_α Γ[αβ,αδ]/(N−1)` has `Tr = N` exactly; Γ_full Hermitian to machine zero.
- Retention reproduces the independent failure-map value (0.787 doped), cross-checking the projection machinery.
- `discover_operators.py` output is bit-identical across repeated runs.

## Caveats / scope

- Single parameter point (HS) and the **fixed ZR orbital only** — no W\* orbital optimization (which can only lower the projection stress, not the identifiability floor).
- Single cluster (Cu4O12); no cross-cluster transfer.
- DMD couplings are directions on the unit sphere (the GS depends only on the direction of g); "rank J" counts constrained directions, not absolute couplings.

---

## Next step (not lowering the bar)

The joint N=4+N=5 fit already lifted rank 2/5 → 11/12 and separated t from X; the residual weak directions are the density/pair sector (`U, P, Pp`) and X's precise value. Continue adding independent constraints, in order (Hamiltonian-preserving levers first):

1. **Transition matrix elements at HS** — add charge- and pair-sensitive transitions between low states; test whether `U, V, P, Pp` become better constrained. Cleanest next lever (the Hamiltonian is unchanged).
2. **Bounds-sensitivity / profile-likelihood on X** — the t–X separation currently depends on physical bounds; vary the bounds and profile X (expect: t stable, X near zero with a finite allowed interval).
3. **Multi-Δ held-out** — ✅ done (sharpened): a linear `g(Δ)` transfers to the held-out Δ at the refit floor (ratio 1.01); X ≈ 0 across the regime. A smooth transferable model exists. See the multi-Δ update section.
4. **Cu2O7 → Cu4O12 transfer** — *next*. Now warranted (the coupling set is smooth/stable within Cu4O12); tests whether the identified terms are cluster-independent.
