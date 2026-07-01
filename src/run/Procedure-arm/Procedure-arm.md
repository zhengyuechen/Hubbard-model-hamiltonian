# Two-orbital bilayer Hubbard model — analysis and upgrades

Run: 2026-06-28_215823. All numbers from `model.py`, `local_and_chi.py`, `plots.py`
in this folder. Abstract-model analysis only; no external sources.

## Parameters (eV)
t_α=0.50, t_β=0.10, t⊥_α=0.05, t⊥_β=0.60, Δ(ε_β−ε_α)=0.50, U=3.0, U′=1.8, J=0.60.
Note U′ = U − 2J exactly (3 − 1.2 = 1.8) → the interaction is the rotationally
invariant Kanamori form.

## 1. Non-interacting band structure

With **no inter-orbital hopping in the base model**, H(k) is block-diagonal in
orbital. Each orbital is a bilayer (bonding/antibonding) 2×2 block. Closed form,
γ(k)=2(cos kx+cos ky) ∈ [−4,4]:

| band | E(k) | range (eV) | width |
|---|---|---|---|
| α bonding | −t_α γ − t⊥_α | [−2.05, 1.95] | 4.0 |
| α antibonding | −t_α γ + t⊥_α | [−1.95, 2.05] | 4.0 |
| β bonding | Δ − t_β γ − t⊥_β | **[−0.50, 0.30]** | **0.8** |
| β antibonding | Δ − t_β γ + t⊥_β | [0.70, 1.50] | 0.8 |

**Key structural facts**
- The two α bands are nearly degenerate (split only 2t⊥_α=0.1) and wide (W=4):
  an essentially single, strongly itinerant α subsystem.
- t⊥_β=0.6 is the largest hopping in the problem. It **dimerizes β across the
  bilayer**, splitting it by 2t⊥_β=1.2 into a bonding (centered Δ−t⊥_β=−0.1) and
  antibonding (Δ+t⊥_β=+1.1) molecular orbital. The antibonding is pushed well
  above E_F (empty); the **only low-energy β degree of freedom is the interlayer
  bonding orbital** — one narrow band, W=0.8, sitting *inside* the α continuum.
- So the low-energy content is: **a narrow, flat-ish β band embedded in wide α
  bands** — the canonical flat-band-meets-wide-band setup.

**Filling / Fermi level.** Max 8 e⁻/cell. The natural correlated working point is
where the narrow β band is half-filled (one β electron/cell = a local moment):
E_F ≈ −0.10 eV, n_tot ≈ 2.8, with n_β ≈ 1.0, n_α ≈ 1.8 (orbital-resolved counts
below). This is hole-doped relative to the n=4 (E_F≈+0.15) point and puts E_F
right in the flat-band DOS peak.

```
E_F=-0.40: n_tot=1.52  n_beta=0.17  n_alpha=1.35
E_F=-0.10: n_tot=2.79  n_beta=1.00  n_alpha=1.79   <-- working point
E_F=+0.00: n_tot=3.38  n_beta=1.38  n_alpha=2.00
E_F=+0.20: n_tot=4.21  n_beta=1.83  n_alpha=2.38
```

## 2. Interacting low-energy physics

**Orbital-selective correlation.** Same U=3 but wildly different dimensionless
strength: U/W_β = 3/0.8 ≈ **3.75** (deep Mott) vs U/W_α = 3/4 ≈ **0.75** (weak).
Brinkman–Rice U_c ~ 1.5–2 W: β (U_c~1.3) is Mott-localized, α (U_c~6–8) stays
metallic. ⇒ **orbital-selective Mott phase**: β forms a local-moment lattice, α
is an itinerant Fermi sea. The two are coupled only by on-site U′, J → an
emergent Anderson/Kondo lattice.

**Sign of the local coupling (atomic ED, full Kanamori).** The N=2 ground
multiplet is the **spin triplet (S=1)** at Δ+U′−J = 1.70 eV, threefold
degenerate, far below the doubly-occupied-α singlet at U=3.0. So on-site the
β-moment–α-electron coupling is **ferromagnetic, scale ~J=0.6**. A FM coupling
does *not* Kondo-screen → the moments tend to order (double-exchange / RKKY)
rather than form a heavy singlet — unless hybridization supplies a competing AFM
channel (Upgrade 3).

**Leading instability (bare χ₀).** At the working point χ₀(q) peaks sharply at
**q=(π,π)**, dominated by the β band (χ₀^β(M)≈6.8 vs χ₀^α(M)≈1.3) — perfect
particle-hole nesting of the half-filled NN band. The weak-coupling face of the
β Mott state is a **(π,π) antiferromagnet/SDW**.

Picture: **half-filled narrow β band → (π,π)-ordering local moments, FM-Hund
coupled to a wide itinerant α sea.** Figure: `bands_dos_hybridization.png`.

---

## 3. Upgrades (ranked by physical importance)

For each: (1) assumption relaxed, (2) derivation, (3) one falsifiable test.

### Upgrade 1 — Inter-orbital hybridization t_αβ  ★ most important
**(1) Assumption (operators retained).** The base model has *zero* α–β hopping,
so H is block-diagonal and the narrow β band is an *exactly decoupled flat band
crossing the wide α bands*. The only α–β coupling is the on-site U′, J.

**(2) Derivation.** Whether on-site/NN α–β hopping is symmetry-allowed depends on
the orbitals' point-group irreps; if α, β differ by parity (e.g. s-like vs
d_{x²−y²}-like) the on-site term vanishes, but **interlayer t⊥_αβ and any
symmetry-lowering distortion (buckling, polar field) generically allow it**.
Crucially it is a **singular perturbation**: the flat β band is degenerate with
an α band along a closed contour in k (E_β(k)=E_α(k)). Degenerate perturbation
theory opens an avoided crossing ~2|t_αβ| there and produces flat *hybridized*
branches → heavy quasiparticles, m*/m ~ W_α/W_β ~ 5. This turns two independent
subsystems into a periodic-Anderson / hybridization-gap system; if the filling
sits in the indirect gap → Kondo-insulator-like, else heavy-fermion metal.
Confirmed numerically: DOS at the flat-band energy collapses 7.2 → 4.7 states/eV
as t⊥_αβ: 0 → 0.15 (flat-band peak destroyed, weight redistributed).

**(3) Test.** Compute the T=0 Fermi-surface volume / Hall number vs t_αβ.
Decoupled: two independent sheets counted separately (small β pocket + large α).
Hybridized: the sheets reconstruct into a *single large* sheet enclosing the
combined Luttinger count. **A change in Fermi-surface topology / Hall-coefficient
jump at hybridization onset (ARPES or quantum oscillations) confirms it; its
absence — two rigid independent sheets — refutes it.**

### Upgrade 2 — Orbital-dependent U (U_β > U_α) → orbital-selective Mott
**(1) Assumption (couplings constant + reference).** A single U for both
orbitals, and that both orbitals are itinerant bands.

**(2) Derivation.** U ∝ 1/(orbital extent); the compact narrow-β Wannier orbital
physically has the *larger* bare U. Even at the model's single U the regimes
already differ by 5× (§2). A rotationally-invariant slave-boson/DMFT estimate
gives Z_β→0 (β localizes) while Z_α stays finite — an OSMP. J accelerates this:
the same-spin U′−J channel lowers β's U_c and J decouples the orbitals (strong at
J/U=0.2). Letting U_β>U_α only deepens the selective localization.

**(3) Test.** Orbital-resolved quasiparticle weight Z_α, Z_β (DMFT). **OSMP
signature: Z_β→0 with a localized moment (Curie–Weiss χ, incoherent β spectrum)
while Z_α finite (coherent Drude).** Two-component optics/transport confirm;
a single coherent Fermi liquid in both orbitals at low T refutes.

### Upgrade 3 — Sign of the spin coupling: Hund-FM vs hybridization-AFM, and full vs density-density Kanamori
**(1) Assumption (operators retained).** Whether the spin-flip + pair-hopping
parts of J are kept (full Kanamori, SU(2)) or only density-density (Ising Hund),
and what sets the effective moment–electron coupling.

**(2) Derivation.** On-site Hund gives **FM** coupling ~J (atomic ED: S=1 ground
multiplet). Once t_αβ is on, 2nd-order superexchange adds **AFM** ~4t_αβ²/U.
Net J_eff ≈ 4t_αβ²/U − (FM J term). Small t_αβ: FM wins → no screening, ordered/
double-exchange metal. Above t_αβ* ≈ √(JU)/2 ≈ 0.67: AFM wins → Kondo screening /
heavy FL / Kondo insulator. Dropping spin-flip & pair-hopping (Ising Hund) breaks
SU(2): pins the moment along z, kills transverse Kondo screening and Heisenberg
spin waves, spuriously stabilizes Ising order, and loses the pair-hopping mixing
of the local singlet.

**(3) Test.** Compute ⟨S_α·S_β⟩ vs t_αβ. **Prediction: > 0 (FM) at t_αβ=0,
sign-change to < 0 (AFM) near t_αβ*≈0.67** — i.e. a pressure-driven crossover
from local-moment order to Kondo-screened heavy FL. For Ising-vs-full: compare
spin-freezing T / dynamical χ; observation of isotropic (Heisenberg) spin waves
refutes the Ising truncation.

### Upgrade 4 — Next-nearest-neighbor hopping t′ (Fermi-surface curvature / nesting)
**(1) Assumption (operators retained).** Only NN intralayer hopping; t′=0, which
makes the bands perfectly particle-hole symmetric and (at half-filling) perfectly
nested.

**(2) Derivation.** The χ₀ peak at (π,π) is an artifact of perfect nesting that
t′ removes. t′ adds −4t′cos kx cos ky: it shifts the van Hove singularity off
half-filling, gives the flat β band real curvature, and detunes (π,π). The sign
of t′_β selects the order: flat/featureless → flat-band **ferromagnetism** (q=0
Stoner) ; nested → (π,π) **SDW**; intermediate → **incommensurate**. The β band's
flatness is itself an assumption — t′_β decides FM vs AFM vs IC.

**(3) Test.** Recompute χ₀(q) + RPA Stoner with t′_β∈[−0.05,+0.05]; the ordering
wavevector moves (π,π)→IC→(0,0). **Measure the magnetic Q (neutron diffraction)
or the vHS position (ARPES): any Q≠(π,π) refutes the t′=0 model and fixes t′'s
sign.**

### Upgrade 5 — Self-consistent valence under doping (no rigid band)
**(1) Assumption (reference).** Doped holes enter a fixed orbital; bands shift
rigidly.

**(2) Derivation.** Orbital occupations are strongly E_F-dependent (n_β: 0.17→1.83
over the scan), but interactions feed back: the β level is Hartree-shifted by
~U′n_α and the Hund J rewards keeping both orbitals singly occupied. The
self-consistent ε_β−ε_α ≠ bare Δ; this can **pin the high-spin n_α=n_β=1
configuration over a doping range ("Hund plateau")**, sending holes into the
orbital that preserves the local high-spin state rather than the rigid-band one.

**(3) Test.** Solve Hartree/DMFT self-consistency for n_α(δ), n_β(δ) vs the
non-interacting rigid-band curve. **Predicted plateau / non-rigid redistribution
is measurable via orbital occupations (XAS branching ratio, core-level shifts);
occupations that track the rigid-band curve refute the upgrade.**

### Upgrade 6 — Nonlocal & interlayer interactions (V, V⊥) → charge order / excitons
**(1) Assumption (couplings).** Only on-site interactions; intersite V, interlayer
V⊥ = 0.

**(2) Derivation.** Strong interlayer β dimerization (t⊥_β=0.6) means the two β
sites in a dimer are spatially close → V⊥ is *not* negligible. V⊥ competes with
t⊥_β: t⊥ favors the charge-symmetric bonding state, V⊥ favors interlayer charge
disproportionation. Because α and β sit at comparable energy near E_F, an
**interlayer excitonic** channel (α-hole bound to β-electron across layers) opens
when V⊥ exceeds the hybridization gap. In-plane V renormalizes/competes with the
(π,π) SDW.

**(3) Test.** Two-site Hubbard-V dimer for the β bilayer: disproportionation
⟨n_top−n_bot⟩ turns on for V⊥ > 2t⊥_β. **A charge-order superlattice Bragg peak or
an optical excitonic mode appears only if V⊥ sizable; its absence bounds
V⊥ < 2t⊥_β ≈ 1.2 eV.**

### Upgrade 7 — Pairing channel (relax the normal-state-only reference)
**(1) Assumption (reference).** Only normal/magnetic states considered.

**(2) Derivation.** Flat narrow band (large N(0)) + wide band + strong Hund + a
large χ₀(π,π) is a pairing setup: (i) (π,π) spin fluctuations from the nested β
band glue **d_{x²−y²}** pairing in α (∝ χ₀U²); (ii) the strong t⊥_β favors
**interlayer s±** (bonding-band) pairing; (iii) Hund J can give an orbital-singlet
spin-triplet local pair. The flat-band DOS peak exponentially boosts any Tc.

**(3) Test.** Linearized Eliashberg/BCS with the RPA spin-fluctuation kernel at
this filling: the leading eigenvalue's symmetry. **Phase-sensitive / nodal
spectroscopy distinguishing nodal d-wave (spin-fluctuation) from nodeless
interlayer s± confirms the mechanism; no pairing down to the predicted Tc refutes
the glue strength.**

---

## Ranking rationale
1–3 are the load-bearing ones: **(1)** hybridization is the singular structural
omission that decides Fermi-surface topology and whether screening is even
possible; **(2)** orbital-selective Mott sets which orbital is local; **(3)** the
sign of the coupling decides order-vs-screen. **(4)** fixes the ordering vector,
**(5)** corrects rigid-band doping, **(6)** adds the interlayer charge/exciton
axis special to this strongly-dimerized bilayer, **(7)** is the pairing payoff.
