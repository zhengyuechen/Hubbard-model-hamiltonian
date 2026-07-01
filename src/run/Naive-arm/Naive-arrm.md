# Two-orbital bilayer Hubbard model — analysis and upgrades

Run: `src/run/2026-06-28_221547/`. Files: `noninteracting.py` (bands/DOS/FS),
`ed_kanamori.py` (atomic multiplets), `bands.png`, `dos.png`, `fermi_surfaces.png`,
`noninteracting_report.json`. All energies eV, lattice constant a=1.

## Parameters
t_α=0.50, t_β=0.10, t⊥_α=0.05, t⊥_β=0.60, Δ=0.50; U=3.0, U′=1.8, J=0.60.
Kanamori check: **U′ = U − 2J** exactly (1.8 = 3.0 − 1.2) ⇒ params are orbital-rotation invariant.

## 1. Non-interacting structure (computed)
H(k) is block-diagonal (no α–β hopping; interlayer is intra-orbital), eigenvalues
ξ_orb(k) ∓ t⊥_orb with ξ_orb = ε_orb − 2t_orb(cos kx+cos ky).

| band | range (eV) | width | center |
|------|-----------|-------|--------|
| α bonding | [−2.05, +1.95] | 4.00 | −0.05 |
| α antibonding | [−1.95, +2.05] | 4.00 | +0.05 |
| β bonding | [−0.50, +0.30] | 0.80 | −0.10 |
| β antibonding | [+0.70, +1.50] | 0.80 | +1.10 |

Key inequality: **2t⊥_β = 1.2 eV > W_β = 8t_β = 0.8 eV.** The β sector is in the
molecular-orbital (rung) regime: interlayer hopping splits β into bonding/antibonding
**separated by a 0.4 eV gap**, and pulls the narrow β-bonding band down to center −0.10 eV,
into the middle of the wide α bands. The β-bonding van Hove (band center) **coincides** with
the α van Hove (∓t⊥_α = ∓0.05) ⇒ a giant DOS spike at E ≈ −0.10 eV (`dos.png`).

Chosen Fermi level (hole-doped): **E_F ≈ −0.10 eV, n ≈ 2.8 e/site.** There the β-bonding band
is half-filled and its Fermi surface is a **perfect diamond through (π,0)/(0,π) — perfectly
nested at Q=(π,π)** — coincident with the van Hove; α contributes two large coherent sheets
around Γ (`fermi_surfaces.png`, left). n is a tuning knob.

## 2. Interacting low-energy physics
- **Orbital selectivity:** U/W_α = 0.75 (α itinerant, moderately renormalized Z_α~0.6–0.8);
  U/W_β = 3.75 (β strongly correlated). Even after molecular-orbital dilution (U_bond≈U/2=1.5),
  U_bond/W_β ≈ 1.9 > Mott threshold ⇒ the half-filled β-bonding band Mott-localizes.
- **Hund moment (atomic ED, `ed_kanamori.py`):** at n=2 the local ground state is the **S=1
  triplet** (E=1.70 eV, 3-fold), confirming Hund's-rule high-spin coupling between α and β.
- **Scenario:** orbital-selective Mott / Hund metal — itinerant α coexisting with localized β
  S=1/2 rung moments, Hund-J-coupled. Leading instability: (π,π) magnetism, driven by both the
  perfect β nesting (weak coupling) and intralayer superexchange J_∥≈4t_β²/U_bond≈27 meV (strong).

## 3. Upgrades, ranked by importance
1. **Rigid-band picture fails — β is Mott-localized (orbital-selective).** The non-interacting
   β Fermi surface is largely fictitious; β-derived coherent weight collapses while α stays sharp.
   *Test:* ARPES — β band loses QP weight / no sharp E_F crossing, α sheets stay sharp; T-dependent
   coherence scale. Orbital-resolved Z in DMFT.
2. **α–β hybridization V=0 is not generic; bands cross at E_F.** Any symmetry-allowed V opens
   avoided crossings (size 2|V|) at the β–α crossings → FS reconstruction; at the right filling a
   correlated (Kondo/excitonic) insulator. Interlayer & 2nd-neighbor α–β hopping generally allowed;
   U′,J give inter-orbital scattering even if one-body V=0. *Test:* hybridization gap at the
   crossing in ARPES; symmetry-classify whether the crossing is a protected nodal line.
3. **Density-density-only (Ising) Kanamori truncation.** ED: dropping spin-flip+pair-hopping loses
   the S_z=0 triplet member (artificial easy-axis anisotropy ≈ J = 0.6 eV), misplaces the
   inter-orbital singlet (2.3 vs 2.9 eV), and zeroes the pair-hopping channel that hybridizes the
   doublons (3.0,4.0 → 2.72,4.28) — the seed of inter-orbital/interlayer pairing. *Test:* local-moment
   isotropy (Heisenberg vs Ising) via spin susceptibility; inter-orbital pair susceptibility is
   identically zero without pair-hopping.
4. **Single (U,U′,J) for both orbitals; on-site-only Coulomb.** Compact β ⇒ U_ββ > U_αα (more Mott-
   prone); extended α ⇒ sizeable NN V_α (charge-order/excitonic, screens U); β rung ⇒ interlayer V_⊥.
   *Test:* cRPA/atomic U_αα vs U_ββ, or Hubbard-band splittings per orbital (EELS/XAS); CDW
   susceptibility with V.
5. **NN-only hopping → fine-tuned perfect nesting + van Hove pinned at E_F.** t′_β curves the diamond
   off X (removes perfect nesting, shifts van Hove); t′_α sets α FS curvature/hole-vs-electron.
   *Test:* does the β FS pass exactly through (π,0)? Does the DOS peak sit exactly at E_F? Measure t′/t.
6. **Symmetric bilayer, NN-only interlayer, no interlayer interaction.** Layer potential δ splits the
   degenerate α bonding/antibonding and kills the van Hove pile-up; on-rung Coulomb U_⊥ competes with
   t⊥_β and sets β-rung singlet vs Hund-triplet at 2 e/rung. *Test:* perpendicular field/strain →
   α-band splitting in ARPES; interlayer vs intralayer spin correlations (neutron/RIXS).
7. **No spin-orbit coupling.** λL·S mixes α,β, gaps the crossings (complements #2), can give Berry
   curvature/topology and g-tensor anisotropy. *Test:* gap ∝ λ; anomalous Hall; CD-ARPES.
8. **No electron-phonon coupling.** Narrow β ⇒ large λ_ep, polaronic mass; couples to a Q=(π,π)
   breathing/interlayer phonon competing with the electronic instability; isotope effect. *Test:*
   isotope shift of coherence scale/Tc; phonon softening at Q in IXS.
