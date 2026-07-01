# Cuprate configuration-adaptive downfolding — exact small-cluster check

Tests whether the **one-band Hubbard model misses a configuration-adaptive (beyond-Hubbard)
upgrade for cuprates** — the "second paper" idea from the ChatGPT design chat
(`docs/archive/2026-06-27-source-idea-chat.md` and its successors). The thesis: the one-band
quasiparticle orbital is charge-sector dependent, so forcing a fixed orbital should dump that
dependence into large density-assisted hopping `X`, pair hopping `P`, etc.

**Verdict: negative for cuprates.** See
`../docs/2026-06-28-configuration-adaptive-cuprate-exact-cluster-verdict.md`.
On every cluster solvable exactly (Cu–O–Cu, CuO4, Cu2O7), extended Hubbard `{t,U,V}` reproduces
the low-energy Cu–O spectra across doping sectors to ~2%, and `X,P` are negligible (≤0.03 t) at
cuprate `Δ`. The dramatic "doped-sector failure" in the chat is an **extrapolation artifact**
(fit the parent sector, predict the doped sector) — the same model fit *jointly* to all sectors
is exact (RMSE 1e-4).

## Files

- `cuo_engine.py` — dense ED for the minimal Cu–O–Cu cluster + the 2-site one-band effective
  model `{eps,t,U,V,X,P}` and its spectra. Reused by every experiment.
- `emery_ed.py` — sparse Emery (three-band) ED over an arbitrary Cu–O geometry (hole rep,
  `t_pp=0` so all `t_pd` signs are gauge-removable). Builds CuO4, Cu–O–Cu, Cu2O7.
- `config_adaptive_index.py` — the **orbital-reorganization index** `A_orb` (Dyson orbital of
  the 1st vs 2nd hole) on the minimal d+ligand unit, **calibrated to vanish in the Mott limit**.
- `exp1_absorb_correlation.py` — `X_fixed(Δ)` vs `A_orb(Δ)`: tests whether the beyond-Hubbard
  term is the operator-image of orbital reorganization. (Correlation ≈ 0 → it is not, on this cluster.)
- `exp2_cu2o7.py` — calibration (ZRS singlet, Emery-vs-dense, AF parent) + fixed one-band fit
  on Cu–O–Cu vs Cu2O7. Shows the one-band model gets **better** on the more realistic cluster.
- `exp3_protocol_and_sweep.py` — the decisive one: joint-fit vs predict-N3 (the protocol artifact)
  and the `X(Δ)` sweep into the small-Δ Mott / nickelate-like regime.

## Run

```bash
conda run -n ds100quarto python exp3_protocol_and_sweep.py   # the decisive result
```

All outputs are captured in `results/`.

## Known glitch

`exp2_cu2o7.py` part (3), the CuO4 `A_orb` rows at `Δ=4,6`, show `A_orb≈0.99` — a numerical
degeneracy artifact in selecting the 1-hole Dyson orbital (a near-degenerate non-bonding O state
is picked). The trustworthy `A_orb` values are modest (~0.1–0.18 at cuprate `Δ`); do **not** rely
on the `Δ=4,6` rows. The verdict does not depend on them (it rests on the spectrum fit).
