# Phase 2 — many-body downfolding conditioning: the full-sector downfold is ill-posed

The conditioning gate of the operator hunt
([pre-registration v2](2026-06-27-phase2-operator-hunt-preregistration.md)), run **before** any
operator decomposition because a near-singular downfolding manufactures spurious operators (the
pair-hopping −3.6…+3.8 lesson, one level up). Run: `results/2026-06-27_211650_phase2-conditioning-M/`;
code `cuo_downfold.phase2_conditioning`.

## The number that gates everything

Canonical (des Cloizeaux/Löwdin) `H_eff` matches the lowest C(8,N) exact states to the 4-site
one-band sector and needs `M^{-1/2}`, where `M_ij = <Ψ_i|P|Ψ_j>` is the overlap of the *projected*
exact states. `min-eig(M)` — **not** the single-particle ZR overlap (0.892) — is what controls trust.

| sector | matched C(8,N) | **min-eig(M)** | retention min / mean | clean spectral gap |
|---|---|---|---|---|
| N=4 (parent) | 70 | **≈ 0 (singular)** | 0.00 / 0.68 | after state 16/70 (gap 3.10) |
| N=5 (doped)  | 56 | **≈ 0 (singular)** | 0.00 / 0.41 | after state 32/56 (gap 1.07) |

`M` is **singular**: some of the lowest C(8,N) exact states have **zero** one-band character
(min retention 0.00). The full-sector canonical downfolding is therefore **ill-posed** — operators
read from it (and any "novel" survivor) would be artifacts. The gate did its job: it stopped a
spurious discovery before it could be claimed.

## Why this does not contradict R1

- **R1 (ground-state retention 0.79 doped / 0.99 parent) is true** — the *ground* state is one-band-like.
- **M is singular anyway** — because filling the full C(8,N) sector needs *excited* states, and many
  low-lying excited states are **not** one-band (oxygen / charge-transfer states interspersed at low
  energy; mean retention falls to 0.41 at the doped N=5).
- So "the GS fits the one-band" and "the lowest C(8,N) states fit the one-band" are different claims;
  the first holds, the second fails. The standard assumption that the lowest C(8,N) exact states *are*
  the one-band states is **invalid** on Cu₄O₁₂ at these parameters.

## Consequence and next step (pre-committed sub-manifold branch)

You cannot read a trustworthy minimal operator set from the full-sector downfolding. Per the
pre-registration's marginal branch, the fix is to downfold onto a **gap-separated sub-manifold** — the
well-retained low-energy states below a clean spectral gap (the lowest ~16 at N=4, ~32 at N=5) —
accepting that one can then determine only the operators that sub-space supports. Designing that
sub-manifold downfold (and re-checking `min-eig(M)` on it) is the next build; it is a methodology step
to do carefully, not rush.

**Status of the hunt:** R1 passed (one-band model space holds the GS); the full-sector operator
decomposition is **blocked** as ill-posed (this result); the trustworthy path is the sub-manifold
decomposition. No operator — known or novel — has been read off yet, by design.
