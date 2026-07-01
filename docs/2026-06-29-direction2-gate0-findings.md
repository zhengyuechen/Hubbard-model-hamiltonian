# Direction 2 / Gate 0 — findings: the dynamical pair vertex is **structurally vacuous** on Cu₄O₁₂

**Date 2026-06-29.** Executes the FROZEN v5 pre-registration
([direction2-gate0-pair-susceptibility-preregistration](archive/2026-06-28-direction2-gate0-pair-susceptibility-preregistration.md))
via its implementation plan. Code: `src/cuo_downfold/gate0_pairvertex.py` (+ `tests/test_gate0.py`, 12 tests green).
Run: `results/2026-06-29_000128_gate0-pairvertex/`. The verdict below was **adversarially verified** before
writing (4 independent probes + a skeptic adjudicator, cross-checking the result through a second code path and
against the degenerate-reference artifact — see §Verification).

## Headline

Gate 0 returns a **structurally vacuous null** at both fillings — **not** an informative dynamical null, and
**not** a positive. The dark-mediated dynamical pair vertex `M(z) = Pᵀ W(z) P` is **machine-zero**
(`|M| ~ 10⁻²⁵–10⁻²⁷`, `D̃ = 0`) for **every** `z` at **both** parent (N=4) and doped (N=5), because the states
the manifold split labels "dark" carry **essentially zero one-band weight** (`~10⁻²⁴`) and therefore do not
couple to the one-band model space at all. **The vertex Gate 0 is built to read has nothing to act on.** This is
a **finite-cluster / construction limitation**, not a physics statement about pairing.

Verdict per the pre-reg's trichotomy: **MARGINAL** at both fillings — but a *specific kind* of MARGINAL the
pre-reg's conditioning gates correctly flag (`min_eig(χ₀)` at N=5; the dark one-band-weight collapse at both).
It does **not** license the Stage 1–2 pipeline, and it does **not** cleanly upgrade the static null to a
dynamical one (the read is vacuous, not negative).

## The load-bearing diagnostic: the dark block has no one-band shadow

The one-band weight `ret_j = ‖A[:,j]‖²` of the low exact states is **bimodal with an enormous empty gap**:

| filling | retained (ret > 0.5) | "dark" (ret < 0.1) | states in between |
|---|---|---|---|
| N=4 parent | 61 states, min ret ≈ **0.62** | 9 states, ret ∈ **[2.4×10⁻³⁰, 1.6×10⁻²⁴]** | **none** |
| N=5 doped | 32 states, min ret high | 24 states, ret ∈ **[4.8×10⁻³¹, 1.4×10⁻²³]** | **none** |

The "dark" charge-transfer states are **numerically orthogonal** to the 8-mode one-band (ZR) space — `‖A_d‖ ~ 10⁻¹²–10⁻¹⁵`. Since the second-order interaction is

```
W(z) = Σ_{d∈dark} E_d² |A_d⟩⟨A_d| / (z − ε_d)   ∝   ‖A_d‖²  ~ 10⁻²²,
```

`W(z)` is **machine-zero on the model space** (`‖W‖_F ~ 10⁻²²–10⁻²⁵`) at every `z`, independent of the (large,
clean) dark gaps. Hence `M(z) = Pᵀ W(z) P ~ 10⁻²⁵` and `D̃ = 0` everywhere. **M≈0 is forced by the dark block,
not by any property of the pair basis P** — `P` is well-formed (lives in `colspace(A)` to `10⁻¹⁵`, normalized,
overlaps the *retained* states at ~0.5).

This is the same physics as the program's earlier results, now in the dynamical channel: **on a finite ED
cluster the beyond-one-band (super-exchange) pairing is already absorbed into the *retained* block's
renormalized energies; the strictly one-band-orthogonal "dark" complement carries nothing** — the dynamical
analog of item-6's "downfolding buries the >2-body source into a renormalized U." A second-order downfold of a
sector that is orthogonal to the model space is empty by construction.

## Parent vs doped — kept separate (they fail for partly different reasons)

- **N=4 parent — purely W≈0, with a healthy bubble.** The (N−2)=2 reference is **unique** (ground degeneracy 1),
  `χ₀` is positive-definite (`eig = [1, 1, 1.36, 1.62]`, `g_d·χ₀·g_d = 6.49` — the d-wave pair state is fully
  supported, `‖P g_d‖ = 2.55`). So nothing about the reference or the d-channel is degenerate here — and yet
  `M(z)` is still machine-zero (`−2.3×10⁻²⁷` at z=0 → `−3.7×10⁻²⁵` at z=ret_top). This **isolates the vacuity as
  a property of the dark block**, not of the reference or the symmetry.

- **N=5 doped — W≈0 *plus* an independent, reference-robust d-wave annihilation.** `χ₀` is **rank-3**
  (`eig = [0, 0.5, 0.5, 1]`, `min_eig ≈ 10⁻¹⁶`); the **null eigenvector is exactly the d-wave channel**
  (`χ₀·g_d = 0`, `‖P g_d‖ ~ 10⁻¹³`), while s-wave is fully supported (`g_s·χ₀·g_s = 4.0`). The d-wave bond-pair
  **state itself is the null vector**: the two x-bonds tile the 4 Cu disjointly, as do the two y-bonds, so each
  x-bond shares exactly one Cu with every y-bond; Cauchy–Schwarz then saturates and
  `(Δ_{01}+Δ_{23})†|ref⟩ ≡ (Δ_{02}+Δ_{13})†|ref⟩`, making their difference `Σ_b g_d[b] Δ_b†|ref⟩ = 0`. This is a
  genuine **C₄-symmetry property of the doped ground manifold** — but it is **redundant** here, since `W≈0`
  already forces `M≈0`.

## The degeneracy artifact was checked and ruled out

The doped (N−2)=3 reference is **4-fold (Nagaoka-style) degenerate** (`E = −4.4256 ×4`), and `nm2_reference`
uses one arbitrary member `A2[:,0]`. This is exactly the "Nagaoka-degenerate reference structurally annihilates
the d-wave channel" concern. **It is not an artifact:**

- The d-wave annihilation (`g_d·χ₀·g_d ≈ 10⁻¹⁶`, rank-3 `χ₀`) and `M≈0` reproduce **identically for all 4
  degenerate members and 5 random unit combinations within the degenerate subspace**; `g_s·χ₀·g_s = 4.000` is
  invariant. So it is a property of the **whole** symmetric ground manifold (the operator identity above), not of
  the arbitrary pick.
- It is **specific** to that manifold, not a vacuous always-true identity: **generic** random N=3 references give
  `g_d·χ₀·g_d = 1.8–3.2` (d fully supported), and even the **first-excited** N=3 manifold gives 3.26.
- The parent (N−2)=2 reference is **unique**, so there is no member ambiguity there at all.

→ **No symmetry-projected / degeneracy-averaged reference is needed.** The limitation is the *cluster*, not the
reference choice.

## What this does (and does not) mean

- **It is not "Gate 0 found no/weak dark-mediated d-wave attraction."** It found that, on Cu₄O₁₂ at HS, **no
  low-lying dark CT state has a finite one-band shadow**, so the dynamical pair vertex is structurally
  unreadable. The read is **inconclusive/vacuous**, not negative.
- **It does not license Stage 1–2** (no positive). Compute-don't-extrapolate holds.
- **It is a sixth caught would-be-false-result.** Had the symmetry labels on the `~10⁻²⁶` vertex been read
  naively, the per-z trajectory prints "d" at N=4 and "s" at N=5 — pure numerical noise on a null operator. The
  pre-reg's gates (`min_eig(χ₀)`, the eigenvector-symmetry-vs-magnitude discipline) and this verification stopped
  it from being reported as a d-vs-s preference. (Joins the runaway `P`, the ligand-"ZRS", the singular downfold,
  the `V/t` drift, and Direction-1's pair-density red herring.)

## The real lesson — and the redirect

The dynamical-vertex route, **as operationalized by a second-order downfold of a finite cluster's exact
eigenstates**, is *structurally bound* to be vacuous: the "dark" sector defined by one-band-orthogonality cannot,
by definition, couple to the model space through the eigenstate-projection coupling `⟨m|H|ψ_d⟩ = E_d A_d`. The
pairing glue physicists mean (a retarded interaction mediated by a high-energy *bath* that genuinely hybridizes
with the low-energy orbital) needs a construction where the integrated-out sector **has finite model-space
coupling** — i.e. a **DMFT/DCA-type embedding (a bath), not a finite cluster's eigenstates**, or a larger cluster
where finite-one-band-weight CT states exist to be downfolded. That is the precise, evidence-based redirect:
**the dynamical d-wave question is well-posed only with a bath/embedding; it cannot be answered in-hand on
Cu₄O₁₂.**

## Verification (adversarial, pre-writeup)

4 independent probes (each re-deriving on the cluster from the repo code) + a skeptic adjudicator; transcript:
`subagents/workflows/wf_1aa56018-074`.

- **z=0 anchor (calibration #1, independent path).** An independent `harness.embedded_block` Schur-complement
  construction reproduces gate0's `M(0)` to relative `~10⁻¹⁶` (4×4 matrices bit-for-bit, `‖diff‖ ~ 10⁻⁴¹`) at
  both fillings, and is **also** machine-zero → `w_second_order` is bug-free; the vacuity is real, not a coding
  error.
- **Mechanism.** Dark one-band weights `10⁻²⁴–10⁻³⁰` vs retained `>0.62` confirmed directly; the spin-sector
  "selection-rule" hypothesis was **refuted** (`Δ_b` conserves `S_z`) — the cause is the one-band-weight collapse.
- **Degeneracy robustness.** d-annihilation + `M≈0` invariant across all 4 degenerate members + random combos;
  absent for generic/excited refs (the discriminating control).
- **Adjudication:** *sound, reproducible, robust to the degenerate-reference choice; the verdict is a vacuous
  null, to be framed as a cluster/construction limitation, not a measured pairing result.*

## Status

Direction 2 / Gate 0: **executed, verified, closed as a vacuous-null / inconclusive on Cu₄O₁₂.** The cheap
in-hand dynamical test is spent; it does not license the expensive pipeline and does not upgrade the static null.
The honest deliverable contribution is methodological: a precise diagnosis of **why** the in-hand dynamical route
is blocked (the deleted CT states are one-band-orthogonal on a finite cluster) and the **named** condition under
which the question becomes well-posed (a bath/embedding, or a larger cluster). Folds into the cuprate paper's
"multi-band / dynamical frontier" discussion.
