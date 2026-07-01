# Cu4O12 (full 2×2 cuprate plaquette) — where the doped hole goes

Runs the decisive, fit-free observable on the real cuprate plaquette: the exact ground-state
hole density of the parent (N=4, one hole per Cu) vs the hole-doped cluster (N=5), and reads off
how the added hole distributes. Cluster: 4 Cu (each with its full 4-oxygen square) + 12 O = 32
spin-orbitals; solved by sparse Lanczos (no dense diagonalization). Run artifact:
`results/2026-06-27_193914_phase1-cu4o12/`. Code: `clusters.build_cu4o12`, runner
`cuo_downfold.phase1_cu4o12`. Parameters: Hybertsen–Schlüter-style (Δ=3.6, t_pd=1.3, U_d=8.8,
U_p=6.0, V_pd=1.2; t_pp=0).

> Corrected run: `results/2026-06-27_195414_phase1-cu4o12-symmetrized/` (the first run,
> `…_193914_phase1-cu4o12`, used `eigsh(k=1)` with no degeneracy check and reported per-orbital
> numbers whose spread is a degeneracy artifact — superseded by this symmetry-clean version).

## Result (symmetry-clean)

The cluster is C4v-symmetric, so a non-degenerate ground-state density has **only three classes**:
Cu (×4), bridging/internal O (×4), terminal/edge O (×8). The N=5 ground state is near-degenerate
(next level only 0.043 above), so the raw 16 per-orbital numbers carry a degeneracy artifact —
**the class means are the result, not the per-orbital values** (do not read d-wave / per-Cu
structure into them; C4v forbids it for a non-degenerate state).

**The added (doped) hole, by symmetry class:**

| class | per-orbital | within-class scatter (artifact) | class total |
|---|---|---|---|
| Cu (×4) | +0.047 | 0.013 | 0.188 |
| bridging O (×4) | +0.074 | **0.0001** (clean) | 0.297 |
| terminal/edge O (×8) | +0.064 | 0.015 | 0.515 |

- **19% copper, 81% oxygen.** Of the oxygen weight: **bridging 37%, terminal/edge 63%.**
- **Uniformly delocalized over the plaquette by symmetry** (not d-wave structure). Bridging O carry
  real, symmetry-clean weight (scatter 0.0001), so the oxygen-richness is *not* holes hiding on
  dangling edges.

Feasibility note: the N=5 sector (201,376 states) built in ~5 s and converged in seconds with
`eigsh`. "Cu4O12 needs HPC" applied only to half-filling; at the physical low hole filling it is a
laptop calculation.

## What it means

On the **real** cuprate plaquette, the doped carrier is an **oxygen-dominated (81%), plaquette-
delocalized object** — a Zhang–Rice-like plaquette state, not a single-site object. This is the
direct, on-the-real-cluster confirmation of the signal that ran through all of Phase 1:

- Cu₂O₇ per-site adaptive test gained **nothing** (`d_loc=4`) — because the reorganization isn't
  on-site;
- the dominant beyond-Hubbard term is the **inter-site** V;
- three per-site constructions broke on the shared oxygen.

All four now agree: **the natural local unit in the cuprates is the plaquette, not the site.**

## Caveats (important — keep these with the numbers)

- **"81% oxygen" is edge-inflated.** ~63% of the doped oxygen weight sits on the 8 terminal/edge O
  that do **not** exist in the bulk. A bulk-relevant number would weight the bridging O (37% of the
  O weight) far more; treat 81% as a finite-cluster value, not a bulk figure.
- **The Cu₂O₇ (57%) → Cu₄O₁₂ (81%) jump is parameter-confounded.** This run used Hybertsen–Schlüter
  parameters (Δ=3.6, V_pd=1.2, U_p=6) whereas the Cu₂O₇ runs used Δ=3.0, V_pd=0.5, U_p=4. The jump
  is **not** purely "more oxygen" — it mixes cluster size with the parameter change. Do not quote it
  as a clean size effect.
- **No d-wave / per-site structure.** C4v symmetry forbids it for the non-degenerate GS; the
  per-orbital asymmetry in the first run was a degeneracy artifact (the N=5 GS is near-degenerate).
- Fit-free density observable (robust as a *class-averaged* quantity); `t_pp = 0` (O–O hopping
  omitted, sign convention deferred); one cluster, one parameter point.

## Next — not a plaquette-unit rebuild, but the operator hunt

Re-running compactness with a *plaquette unit* would mostly restate Zhang–Rice ("the plaquette ZRS
singlet is the right local object" *is* the t–J reduction): high effort, likely-known result. The
question that actually distinguishes this program from textbook is the **operator content**, and
Cu₄O₁₂ is the first cluster where 3-site / ring / plaquette / conditioned operators *can* exist. So
the next build is the **Phase-2 operator hunt** (see its pre-registration): project Cu₄O₁₂ → a 4-site
one-band `H_eff`, decompose in a complete dictionary including the candidate-novel operators, run the
identifiability + Frobenius-independence gates first, and report the minimal set against the
pre-committed null (⊆ `{t,U,J,V,X,3-site}` = "extended-Hubbard confirmed", a survivor outside it =
the real result). The plaquette-unit build is worth doing **only if** the hunt surfaces an operator
worth structuring a solver ansatz around.
