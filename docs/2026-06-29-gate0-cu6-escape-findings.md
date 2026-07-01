# Gate 0 on a larger cluster — escaping the Cu4O12 Nagaoka wall

**Date:** 2026-06-29 · **Kind:** findings (follow-up to the Gate-0 verification)
**Code:** `src/cuo_downfold/models/clusters_multi.py` (general explicit-O grid builder), `gate0_cu6_diagnostic.py` (Nagaoka diagnostic), `gate0_multi.py` (generalized gate, calibrated)
**Prior:** [2026-06-29-gate0-execution-and-adversarial-verification-findings.md](2026-06-29-gate0-execution-and-adversarial-verification-findings.md) — Gate 0's doped read on Cu4O12 was ill-posed because the (N-2) reference is a fully-polarized S=3/2 Nagaoka ferromagnet (verified, reproduces across 4 stacks).

## Question

The adversarial verification concluded the doped Gate-0 null was a *finite-cluster wall*, not physics: the 2×2 plaquette's doped reference is a high-spin Nagaoka state that structurally annihilates the d-wave singlet pair channel. **Does a larger cluster escape it?**

## Method (all cheap; the expensive vertex is deferred)

1. **General explicit-oxygen builder** `build_cu_grid(cu_pos, ...)` over any Cu layout — **validated to reproduce the audited `build_cu4o12` spectrum exactly**.
2. **Nagaoka diagnostic:** compute the total spin S² of the doped reference (the (n_cu−1)-hole ground manifold) per geometry. Needs only the ground manifold → cheap even for 6 Cu.
3. **Generalized gate** `gate0_multi.py`: the GS-weighted pair bubble χ₀ and whether the d-channel is supported (`g_d·χ₀·g_d > 0`) vs annihilated. Needs only the (N−2) reference (a small sector) → feasible for 6 Cu. **Calibrated against `gate0_pairvertex` on Cu4.**

## Results

**Calibration (Cu4O12) — reproduces the verified wall:**
- Doped reference spin = **S=3/2** (S²=3.75). · Gate: parent `g_d·χ₀·g_d = 6.49` (supported); doped `= 0.0000`, `min_eig(χ₀)=7.6e-17` (annihilated). Matches `gate0_pairvertex` exactly.

**Cu6 2×3 — escapes the wall:**

| quantity | Cu4 2×2 (wall) | Cu6 2×3 |
|---|---|---|
| doped reference spin | S=3/2 (Nagaoka) | **S=1/2** (bridging-O *and* full-17-O both give S²=0.75) |
| doped `g_d·χ₀·g_d` | 0.0000 (annihilated) | **6.92** |
| doped `min_eig(χ₀)` | 7.6e-17 (rank-deficient) | **0.50** (full-rank PD) |
| doped d-channel | annihilated | **SUPPORTED** |

The 1×6 chain also escapes (S=1/2, as required by Lieb–Mattis). The escape is **geometry-driven** (2×3 vs 2×2), confirmed robust to oxygen richness (the full 17-oxygen 2×3, dim 1.37M, gives the same S=1/2 doped reference as the minimal Cu6O7).

## Conclusion

The Cu4O12 doped Gate-0 obstruction is a **2×2-specific finite-cluster artifact**. On a 2×3 cluster the doped reference is a low-spin S=1/2 doublet, the d-wave singlet pair channel is fully supported (`g_d·χ₀·g_d ≈ 6.9`, full-rank bubble), and **the Gate-0 question is now well-posed at the superconducting-relevant filling** (~1 hole / 6 sites ≈ optimal doping).

## Honest boundary (escape ≠ positive)

This shows the question is now *answerable*, not that the answer is yes. The actual physics — whether the dark/CT states grow an *attractive d-wave* vertex — requires the **full dark-mediated vertex** at the doped filling, which needs ~`C(2 n_cu, N) = C(12,7) = 792` low-lying states of the `C(26,7)=657,800`-dim doped Hamiltonian. That is **HPC-scale** (eigsh for ~800 states needs ~10 GB+; beyond a typical PC). `gate0_multi.project_multi` is written to run it given the memory; the next step is a workstation/cluster run (parent N=6 first — `C(26,6)=230k`, lighter — then doped N=7).

**Bottom line:** the larger-cluster approach works — the wall is escaped and the gate is calibrated and ready. The physics verdict now hinges on one HPC run, not on a finite-size artifact.

## Update — full-vertex run, Cu6O7 parent (N=6): MARGINAL by conditioning, a new (oxygen-poverty) wall

Ran the full dark-mediated vertex on the **bridging-O Cu6O7** at the parent filling (N=6, ~924 states, 57 min, calibrated: `gate0_full` reproduces the audited `gate0` on Cu4). Result `results/2026-06-29_020348_gate0-cu6-N6/`:

- Bubble healthy / escape intact: `g_d·χ₀·g_d = 6.12`, `min_eig(χ₀) = 0.55`, `nm2_weight = 0.985`.
- **Verdict MARGINAL** — tripped by the manifold-split conditioning gate, **not** by a small vertex. Split: retained=355, dark=302, **unassigned=267**, **dropped_weight = 78**, **gap = −0.84 (bands overlap)**, dark one-band weight = **12.9** (vs ~1e-25 on Cu4O12).

**Interpretation:** Cu4O12's clean *bimodal* one-band-weight spectrum (bright / empty-middle / dark) is what made the dark/retained split — and hence the dark-mediated vertex — well-defined. The oxygen-poor bridging-O Cu6O7 (7 O for 6 Cu) does **not** have a separate charge-transfer band: CT and one-band states are energetically intermingled (negative gap), ~17% of one-band weight is un-assignable, and the gate's conditioning discipline correctly refuses a verdict. So the *feasible* Cu6 cluster is too oxygen-poor for a clean read, while the *faithful* full-17-O Cu6 (which would have the clean separation) is infeasible for the full vertex (~800 states of a multi-million-dim doped Hamiltonian).

**Consequence for the doped run:** the doped HPC run must use the **full-oxygen** Cu6, not bridging-O (bridging-O would be conditioning-walled too). That makes it heavier still — symmetry blocking (Sz + point group) and/or a correction-vector vertex (a few linear solves per z, avoiding the ~800-state manifold) become necessary, not optional.

**Pattern to weigh before HPC investment:** the dark-mediated d-wave vertex has now failed to yield a clean POSITIVE on three clusters for three *different* reasons — Cu4 parent (genuine empty-CT null), Cu4 doped (Nagaoka ill-posed), Cu6O7 parent (oxygen-poor ill-conditioned split). Each wall is real and diagnosed; none is a code bug (calibrations pass). This is the honest state: a clean small-cluster ED demonstration of the effect remains elusive.
