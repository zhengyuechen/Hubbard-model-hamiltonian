# Pre-registration — item 6: the breathing/Hirsch-enriched downfold (Layer-1 test)

**Status: FROZEN (2026-06-27).** Model, parameters, metric, the λ=0 anchor, and the WIN/NULL
thresholds are committed before running. This is the **sharpest hunt in the project**: every prior
null was "no operator beyond 2-body survives," but the Emery model has **no >2-body source**. The
Hirsch/breathing channel makes the on-site repulsion occupation-dependent (`U → U(n)`), which is a
3-body operator **by construction** — so for the first time the *source* contains the physics we have
been hunting. Downfolding either carries it to the low-energy model (WIN) or buries it in the
integrated-out high-energy sector as a renormalized 2-body U (NULL). Both outcomes are publishable.

## Model — Emery Cu₄O₁₂ + one expanded d′ per Cu (generalizes `pre-code/code2.py` to the plaquette)

Base: the audited `build_cu4o12` d–O system at HS (`eps_d=0, Δ=3.6, t_pd=1.3, U_d=8.8, U_p=6.0,
V_pd=1.2`), 16 spatial orbitals. **Add** one expanded orbital d′ per Cu (spatial 16–19), 20 spatial /
40 spin-orbitals. d′ is a **pure on-site relaxation channel**:

- on-site energy **ω₀** above d: `eps_{d′} = ω₀`;
- doublon conversion `d↑d↓ ↔ d′↑d′↓` with amplitude **g** (the only d↔d′ coupling);
- reduced expanded repulsion `U_{d′d′} = U_d − ΔU`;
- cross-repulsion `U_{d d′} = Uce` between a d-hole and a d′-hole on the same Cu;
- **no d′ hopping, no d′–O hybridization** (isolates Layer-1 from "just adding a second band").

Because the only way to populate d′ is the pair-conversion g from a d-doublon, **at λ=0 (g=0) d′ fully
decouples and the model is identical to Emery Cu₄O₁₂.**

## Parameters and the single knob λ (eV)

One dimensionless knob **λ ∈ {0, 0.25, 0.5, 0.75, 1.0}** scales the breathing strength, so the result
is reported *as a function of how strong the relaxation is* (the honest deliverable; absolute Hirsch
couplings are uncertain).

| parameter | meaning | value |
|---|---|---|
| ω₀ | d′ offset (relaxation energy) | **2.5** — robustness band {1.5, 4.0} |
| ΔU(λ) | U-reduction on double occ. | `λ · 3.0` (U_{d′d′}: 8.8 → 5.8 at λ=1) |
| g(λ) | d²↔d′² conversion amplitude | `λ · 1.5` |
| **Uce** | d–d′ cross-repulsion **(not in the PI table; my choice)** | **6.0**, fixed (= U_p ≈ code2's 5.5/8.0 ratio) |

`Uce` is a high-energy spectator (the d¹d′² configs it touches are far above the low-energy manifold);
the λ=0 anchor is independent of it, and it is held fixed across the sweep. Overwrite ω₀/ΔU_max/g_max
with ab-initio values if available — the λ-sweep is what makes the conclusion honest regardless.

## Metric (frozen)

On the retention>0.5 low-energy sub-manifold (the same conditioning-clean block as Phase 2),
downfolded onto the **same ZR one-band space** (d+O; d′ carries zero ZR weight — it is integrated out):

1. **R2(≤2-body)** — residual of H_eff against the *complete* set of ≤2-body one-band operators
   (`phase2_complete_basis`). **The headline curve: R2(≤2) vs λ.** A rise means a >2-body operator
   survives downfolding.
2. **R2(≤3-body)** — to confirm a *rise* in (1) is specifically captured by 3-body operators (the
   occupation-dependent U), distinguishing a real 3-body term from generic residual. Vacuity flag
   reported honestly.
3. **Effective U/t** from the named 14-op fit (`phase2_decompose`) vs λ — the NULL discriminator:
   does breathing simply *renormalize the 2-body U downward*?

Run at **N=5 (doped — the doublon sector, headline)** and **N=4 (parent)**.

## λ=0 consistency anchor (hard stop)

At λ=0 the enriched model MUST reproduce Emery exactly:
- enriched ground-state energy == `build_cu4o12` ground energy to 1e-9;
- R2(≤2): N=5 ≈ 0.00%, N=4 ≈ 0.41% (the Phase-2 complete-basis values); #retained(N=5)=32.

If either fails, the enriched builder is wrong (likely the d–O geometry/sign replication) — **stop and
fix; do not interpret the sweep.**

## Pre-committed reads (frozen WIN/NULL)

- **WIN (Layer-1 is real — the operator the project has hunted):** R2(≤2) rises **monotonically above
  5%** (the project's standing R2 gate) as λ→1, **AND** R2(≤3) drops back toward ~0 (the residual is
  specifically 3-body), **AND** the surviving structure passes conditioning (min-eig(M) healthy, not a
  near-singular artifact). Then radial relaxation generates the occupation-dependent / correlated term
  pure Emery lacked.
- **NULL (Layer-1 is absorbed):** R2(≤2) stays **< ~1%** across all λ, **AND** the fitted effective
  U/t **decreases** with λ — the relaxation only shifts the doublon energy and folds into a
  renormalized 2-body U. This completes the negative across *both* layers.
- **Ambiguous:** R2(≤2) rises but R2(≤3) does not drop, or the rise tracks a conditioning collapse →
  treat as artifact pending the real-vs-renormalization judgment (do not claim a WIN).

## Honest-reporting commitments

- Report the ω₀ band (1.5, 4.0) bracketing the headline curve; if the band is wide, say so.
- Report all vacuity flags; if N=5 ≤2-body is vacuous (operators span the small manifold), lean on N=4.
- Finite-cluster (4 Cu), static statement, as with item 5.
- Report **as a function of λ** (breathing strength); make no claim about the physical λ of any
  material — that needs the ab-initio couplings, deferred.
