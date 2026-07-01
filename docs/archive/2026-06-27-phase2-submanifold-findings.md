# Phase 2 — a clean one-band sub-manifold exists (energy selection works)

Resolves the open question from the conditioning finding ([phase2-conditioning-findings](2026-06-27-phase2-conditioning-findings.md)):
the full-sector downfold is singular, but is there a sub-manifold on which `M` is well-conditioned —
and does selecting by energy (vs by retention) succeed? Run:
`results/2026-06-27_212337_phase2-submanifold/`; code `cuo_downfold.phase2_submanifold`.

## Result — energy selection works (the worst case did not occur)

The concern was that zero-retention charge-transfer states are *interspersed below* the gap, so an
energy cut would keep them and `M` would stay singular. They are not — they sit **above** the gap:

| sector | full min-eig(M) | zero-retention CT states at | sub-manifold (below gap) | min-eig(M) | contiguous? |
|---|---|---|---|---|---|
| N=4 (parent) | ≈0 (singular) | positions 61–69 (top of 70) | lowest **16** | **0.985** | yes |
| N=5 (doped)  | ≈0 (singular) | positions 32–43+ (top of 56) | lowest **32** | **0.618** | yes |

So the well-retained one-band states form a **contiguous low-energy block** below a clean spectral
gap, and the energy-selected sub-manifold coincides with the retention-selected one (retention > 0.5).
The sub-manifold downfold is therefore **well-conditioned** — a trustworthy operator decomposition is
possible on it.

## Quantified statement (a result in its own right)

The one-band ZR model **cleanly downfolds the low-energy block** (16/32 states) but **not the full
sector**: the charge-transfer states sit just above a spectral gap (3.10 eV at N=4, 1.07 eV at N=5)
and are one-band-dark. So the one-band picture is *complete for the low-energy block, incomplete for
the full spectrum* — the operator-level version of "the cuprate one-band description is incomplete for
the spectrum, not merely an imperfect basis."

## Consequences for the decomposition (pre-committed, see pre-reg v3)

- **Run on the sub-manifold** (16 at N=4, 32 at N=5), `min-eig(M) ≥ 0.05` re-checked there.
- **Underdetermined** — the sub-manifold is smaller than the one-band sector, so **gate-2(a)
  (independence) is re-run on it**; operators independent on the full sector may be unidentifiable here,
  and a survivor counts only if identifiable on the sub-manifold.
- **Weakened null** — a NULL means "no novel operator the sub-manifold can determine," not "no novel
  operator"; the higher-order/conditioned operators most likely to be novel are the ones a small
  manifold is least able to see.

## Next

Run the operator decomposition on the sub-manifold: canonical `H_eff`, complete dictionary, gates
1–2 (with 2(a) re-run on the sub-manifold) + gate-3 literature check, minimal set vs the weakened
null. **Live hypothesis to hold:** the answer may be the quantified one-band-limitation statement
above rather than a new operator.
