# Item 6 — breathing/Hirsch-enriched downfold: findings (clean NULL, Layer-1 closed)

Run: `results/2026-06-28_000128_item6-breathing-sweep/` (`results.txt`, `item6.npz`,
`item6_breathing.png`); code `cuo_downfold.item6_breathing`; protocol frozen in
[item6-breathing-preregistration](2026-06-27-item6-breathing-preregistration.md). Emery Cu₄O₁₂ + one
expanded d′ per Cu (pure on-site relaxation: d²↔d′² conversion g, reduced repulsion U_{d′d′}=U_d−ΔU,
cross-repulsion Uce=6.0, no d′ hopping/hybridization). One knob λ∈{0,…,1} scales the breathing;
ω₀∈{1.5, 2.5, 4.0}; N=5 (doped, the doublon sector) headline, N=4 (parent) secondary.

## Why this was the sharpest hunt in the project

Every prior null was "no operator *beyond 2-body* survives" — but pure Emery has **no >2-body source**.
The Hirsch breathing makes the on-site repulsion occupation-dependent (`U→U(n)`), a 3-body operator
**by construction**. So for the first time the *source* contained the physics we were hunting; the
question was whether the canonical downfold **carries it to the low-energy model (WIN)** or **buries it
in the integrated-out high-energy sector as a renormalized 2-body U (NULL)**.

## Result — NULL, across the board (incl. the resonant band edge)

| | R2(≤2) | R2(≤3) | U/t (λ=0→1) | min-eig(M) | E₀ (λ=0→1) |
|---|---|---|---|---|---|
| N=5, ω₀=2.5 | **0.00%** all λ | 0.00% | 6.55 → 6.52 | 0.618 → 0.627 | −2.674 → −2.717 |
| N=5, ω₀=1.5 (resonant) | **0.00%** all λ | 0.00% | 6.55 → 6.52 | 0.618 → 0.629 | −2.674 → −2.729 |
| N=5, ω₀=4.0 | **0.00%** all λ | 0.00% | 6.55 → 6.53 | 0.618 → 0.625 | −2.674 → −2.707 |
| N=4, ω₀=2.5 | 0.41% all λ | 0.01% | 10.3 → 10.2 | 0.62 → 0.63 | −5.199 → −5.201 |

- **R2(≤2) never rises** — it is 0.00% (N=5) / 0.41% (N=4) at every λ and every ω₀, far below the 5%
  WIN line, and **non-vacuous** (no `[vac2]` flag: the ≤2-body operators do not trivially span the
  manifold, so the null has teeth). R2(≤3) sits at the 10⁻¹² level (numerically zero).
- **The breathing is active but absorbed:** E₀ drops with λ (most at the resonant ω₀=1.5), so the
  relaxation channel does engage — yet its only one-band footprint is a **tiny, monotonic decrease of
  the effective U** (≈0.5% in U/t; the figure's middle panel is zoomed). No new operator.

This is exactly the pre-registered **NULL**: `R2(≤2) < 1% across all λ` **and** `effective U/t
decreases with λ`. Not WIN (no rise), not ambiguous.

## λ=0 anchor (the correctness gate) — passed

Enriched E₀(N=5, λ=0) = −2.674304 = Emery E₀ to **5×10⁻¹⁴**; R2(≤2): N=5=0.00%, retained=32 — all
reproduce Phase-2. (One wart: the N=4 λ=0 point flagged `NOT CAPTURED` and gave 0.35%/retained=57 — a
Lanczos-window buffer artifact where a d′-spectator interleaved at the boundary; the smoke test and all
N=4 λ>0 points give the correct 0.41%/retained=61. It does not touch the headline N=5 sector or the
verdict.)

## Why the >2-body source is absorbed

1. **Charge-transfer starves the channel.** In the cuprate regime the doped hole sits on oxygen
   (Zhang–Rice), so the Cu d² weight in the low-energy manifold is small — there is little for an
   on-Cu breathing channel to act on. Hence even at resonance (2ω₀−ΔU=0, ω₀=1.5) the effect is tiny.
2. **The deeper reason — projection kills the occupation-dependence.** The breathing makes the *d-orbital*
   doublon energy occupation-dependent. But the one-band doublon is the **ZR singlet**, and the
   relaxation only shifts its energy by a (nearly) uniform amount → a renormalized constant + a sliver
   of renormalized U. The occupation-*dependent* (3-body) structure does not survive the projection
   onto the ZR space, because at the one-band level the doublon sees only a shifted scalar energy.

## Significance — the strongest form of the negative

The earlier nulls could be dismissed as "you never put a beyond-Hubbard operator in." Item 6 **puts
one in by construction** (occupation-dependent U) and shows the canonical downfold **still** returns
plain extended-Hubbard: the >2-body content is integrated out into a renormalized U, not carried to the
low-energy model. Layer 1 (breathing) now joins Layer 2 (pure Emery operator hunt) as a clean negative.

## Bounds and caveats

- Finite cluster (4 Cu), static, single-point ZR construction — as in items 1 and 5.
- Reported **as a function of λ** (breathing strength); the chosen Hirsch couplings (ω₀=2.5, ΔU≤3,
  g≤1.5, with ω₀ band 1.5–4.0) are defensible but not ab-initio. Within this sweep it is null;
  much larger g or a Mott-Hubbard (small-Δ) host — where Cu d² weight is large — is untested and is
  where the breathing *would* matter most. That is consistent with the failure map and again points
  away from cuprates, toward other regimes.
- The U-renormalization is small (~0.5%) and mostly a constant energy shift — the breathing barely
  engages the low-energy cuprate physics at all, reinforcing point 1.

This closes item 6. Combined with item 5 (validity map) and Direction 1 (dark states), the cuprate
one-band picture is now negative across operator content, the ZSA plane, the deleted states, **and** an
explicit >2-body enrichment — which is the empirical basis for moving the *positive* hunt to the
negative-charge-transfer nickelates.
