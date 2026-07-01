# LaTeX source — *Disciplined downfolding of the cuprate plaquette*

Publication-grade write-up of the project (methods contribution + gated negative result),
following `docs/2026-06-27-paper-plan-methods-and-negative-result.md`.

## Files
- `cuprate-downfolding.tex` — the complete, self-contained paper. **All figures are drawn in
  TikZ/pgfplots**; there are no external image files, and the bibliography is inline
  (`thebibliography`), so no `bibtex`/`biber` pass is needed.

## Build
```
pdflatex cuprate-downfolding
pdflatex cuprate-downfolding      # 2nd pass resolves cross-references / hyperlinks
```
Requires a standard TeX distribution (TeX Live or MiKTeX) with `tikz`, `pgfplots`, `siunitx`,
`booktabs`, `hyperref`. No engine was available on the authoring machine, so the source has
**not** been compile-verified here — it was written to standard `article` conventions and
self-reviewed for the usual pitfalls (pgfplots `symbolic x coords`, `figure*` width,
`decorations.pathreplacing`, the canonical-downfolding formula). If a figure misbehaves,
those four are the first places to look.

## Provenance of the numbers (audit trail)
Every quantitative value traces to a recorded run under `../results/`:
- Identifiability spread (Fig. 3 / Table II) — `..._170707_independent-verification/`.
- Projected couplings, `V = 1.74 t` (Fig. 5b) — `..._181310_phase1-projection-downfold/`.
- `min-eig(M)` conditioning (Fig. 4) — `..._phase2-conditioning` / `..._phase2-submanifold`.
- Doped-hole oxygen weight (Fig. 5a) — `..._173201` (Cu₂O₇), `..._phase1-cu4o12-symmetrized`.
- `R₂` outside the known vocabulary (Fig. 5c) — `..._phase2-decomposition`.

## To do before submission
- Replace the placeholder author/affiliation (top of the `.tex`).
- Regenerate Fig. 4(b) from the per-state retention output if exact values are wanted (it is
  currently a schematic level diagram anchored on the measured CT positions and `min-eig(M)`).
- Optionally port to `revtex4-2` for the PRB house style (the content is class-agnostic).
