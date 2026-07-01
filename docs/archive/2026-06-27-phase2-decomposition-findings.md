# Phase 2 — operator hunt verdict: extended-Hubbard confirmed, operator content weakly determinable

The final step of the operator hunt ([pre-reg v4](2026-06-27-phase2-operator-hunt-preregistration.md)):
canonical `H_eff` on the conditioning-clean retained sub-manifold of Cu₄O₁₂, decomposed in the
exhaustive `V_known` dictionary, per sector, with the robustness and filling-dependence checks. Run:
`results/2026-06-27_213454_phase2-decompose/`; code `cuo_downfold.phase2_decompose`. HS parameters.

## Result

| sector | matched (retention>0.5) | min-eig(M_sub) | identifiable rank | **R2 (weight outside V_known)** |
|---|---|---|---|---|
| N=3 | 52/56 | 0.60 | 9/11 | **0.43%** |
| N=4 | 61/70 | 0.62 | 9/11 | **0.51%** |
| N=5 | 32/56 | 0.62 | 9/11 | **0.00%** |

- **R2 ≈ 0 in every sector** → the known extended-Hubbard vocabulary **fully spans** `H_eff` on the
  sub-manifold. **No operator outside `V_known` is needed or detectable.**
- **Couplings are only weakly determined:** identifiable rank 9/11 (two operators unidentifiable on the
  sub-manifold); the effective `V` comes out unphysically negative; only the leading `t` and
  `U ≈ 9–10 t` (cuprate-like; N=3,4,5 give 9.3 / 10.3 / 8.6) are stable. The sub-leading `V, V′, J, X, P`
  are not.
- **16-vs-60 robustness check (N=4):** the gap-16 block gives `U=−0.02`, the 61-block `U=+10.27` — they
  **disagree**, which *confirms* the gap-16 cut was too small (underdetermined) and validates matching at
  the retention boundary. It also shows the sub-leading couplings are not robust to manifold size.
- **Filling-dependence (the founding test):** `V/t` drifts −4.5 → −3.8 → −2.3 across N=3,4,5, but because
  the sub-leading couplings **fail** the 16-vs-60 robustness check, this is a **truncation artifact, not
  the configuration-adaptive signal**. Per the pre-committed rule, it is **not** claimed.

## Verdict

**Extended-Hubbard confirmed (NULL), with the operator content only weakly determinable.** On the
conditioning-clean low-energy sub-manifold of the real cuprate plaquette:
- the effective model is **spanned by the known extended-Hubbard / t–J vocabulary** — **no novel
  operator** (R2 ≈ 0);
- the **leading scales `t` and `U≈9–10t` are determined and physical** (cuprate-like);
- the **sub-leading beyond-Hubbard couplings are not robustly determined** (manifold-size-unstable,
  rank 9/11, unphysical signs);
- **no configuration-adaptive (filling-dependent) signal survives** the robustness check.

This is the **quantified one-band-limitation outcome** anticipated as the live hypothesis: the plaquette's
one-band operator content is real but only weakly determinable, with no evidence — within what a
conditioning-clean sub-manifold can see — for operators beyond the known vocabulary.

## Weakened-null caveat (binding)

The NULL bounds only what this sub-manifold can determine. The sub-manifold is smaller than the full
one-band sector (rank 9/11; N=5 only 32/56), so higher-order / conditioned operators (ring, plaquette,
spin-conditioned) that act mainly *outside* the retained low-energy block could be invisible here. A
clean NULL on the sub-manifold therefore **cannot rule them out** — it states there is no detectable
novel operator, not that none exists. Pushing further would require a larger trustworthy manifold
(bigger cluster / better-conditioned downfold), i.e. the solver-phase scale.

## No false discovery

The value of this result is as much in what it did *not* claim. Three guards fired correctly: the
many-body conditioning gate (full-sector downfold was singular — blocked), the 16-vs-60 robustness
check (sub-leading couplings unstable — not trusted), and the filling-dependence robustness rule (drift
is a truncation artifact — not claimed as configuration-adaptive). The hunt returns a defensible
"extended-Hubbard confirmed," not a manufactured operator.

## Update — dictionary audit + joint cross-sector fit (verdict frozen)

Run: `results/2026-06-27_215642_phase2-decompose-fulldict/`. The first decomposition used 11 operators;
the pre-registered exhaustive `V_known` also includes `P'`, the correlated diagonal/NNN hop `X'`, and a
standard 3-site term. Re-run with the **full dictionary** {const,ε,U,t,t′,V,V′,J,J′,X,P,P′,X′,3-site}
(X = the bond-charge term, not duplicated):

- **R2 unchanged and tiny** — N=3 0.37%, N=4 0.47%, N=5 0.00%; **centered-R2** (mean-energy removed)
  0.60 / 0.76 / 0.00% → not a constant-offset artifact. The **added operators are negligible**
  (`P′, X′, 3-site ≈ ±0.02 t`). The known vocabulary spans `H_eff`; the audit did not change the story.
- **Joint cross-sector fit (the clean filling-(in)dependence test):** one **shared** physical coupling
  set across N=3,4,5 with **per-sector constant (chemical-potential) gauges** fits to **joint R2 = 0.80%**.
  A single extended-Hubbard model reproduces all three sectors → couplings are **filling-INDEPENDENT**;
  the per-sector wobble seen with three independent fits was gauge/truncation, **not** a
  configuration-adaptive signal. The founding hypothesis is thus **cleanly disconfirmed**, not merely
  "unconfirmed."
- **Identifiability caveat preserved/sharpened:** rank 11–12 of 14; sub-leading couplings are not
  individually determined on the small manifolds — at N=5 the fit splits `P=+2.73 / P′=−2.59` (a
  null-space artifact). Trust the **span** (R2≈0) and the **shared-model fit** (0.8%), not the individual
  sub-leading values. The 16-block remains pathological (confirms the retention-boundary choice).

**Frozen verdict:** on the conditioning-clean low-energy sub-manifold of Cu₄O₁₂, the effective model is a
**single, filling-independent, ordinary extended-Hubbard / t–J Hamiltonian** (leading `t`, `U≈9–11 t`);
**no operator outside the known vocabulary is needed or detectable**; sub-leading couplings only weakly
determinable. Bounded by the weakened-null caveat. Receipts complete — next step is writing, not computing.

## Housekeeping

`conftest.py` now sets `collect_ignore_glob = ["results/*", "pre-code/*"]` so a top-level `pytest` does
not trip over the standalone `results/.../test_phase1.py` (which calls `sys.exit`). (Verify on an env
with pytest; `ds100quarto` here lacks it, but `python tests/test_fermion.py` passes 5/5.)
