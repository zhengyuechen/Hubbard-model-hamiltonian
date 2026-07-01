# Configuration-adaptive cuprate Hamiltonian — exact small-cluster verdict

**Date:** 2026-06-28 · **Kind:** verdict
**Code + raw outputs:** [`cuprate_config_adaptive_check/`](../cuprate_config_adaptive_check/) (engine, 4 experiments, `results/*.txt`).
**Question (the "second paper" idea, from the ChatGPT design chat):** Does the standard one-band
Hubbard model miss a *configuration-adaptive / beyond-Hubbard* upgrade for cuprates — i.e., is the
one-band quasiparticle orbital charge-sector dependent, so that forcing a fixed orbital generates
large density-assisted hopping `X`, pair hopping `P`, etc.? If so, "it changes how the community
studies high-Tc."

## Verdict: NEGATIVE for cuprates. The upgrade is negligible on every exactly-solvable cluster, and the chat's evidence for it was a protocol artifact.

This reproduces the project's *original* cuprate result ("negative, no new operator needed") and
the mainstream view that one-band / extended-Hubbard is a good cuprate effective model.

## What was computed (all calibrations passed)

Exact diagonalization of Emery (three-band) Cu–O clusters in the hole representation
(`t_pp=0`, so all `t_pd` signs are gauge-removable), reduced to a 2-site one-band effective model
`{eps, t, U, V, X, P}` by jointly fitting the low-energy spectra at hole numbers `N_h = 1, 2, 3`
(under-/parent/over-doped) with a free O-background offset `a + b·N_h`.

**Calibration checks (all PASS):**
- CuO4 two-hole ground state is a spin singlet, ⟨S²⟩ = −0.000 → Zhang-Rice singlet.
- Emery engine reproduces the independent dense Cu–O–Cu spectra to 1e-6.
- Cu2O7 parent (`N_h=2`) is an AF singlet, ⟨S_L·S_R⟩ = −0.484.
- Orbital-reorganization index `A_orb → 0.000` in the Mott limit (Δ→∞), as required.

## The three decisive results

**1. The chat's "fixed basis fails in the doped sector" is an extrapolation artifact.**
On Cu2O7 (Δ=3), the extended one-band model fit to `N_h=1,2` and then **extrapolated** to `N_h=3`
gives RMSE **1.26** (matching ChatGPT's reported ~1.5). The **same model class fit jointly** to all
three sectors gives RMSE **0.0001** — essentially exact. The model was never inadequate;
extrapolating a parameter set across a doping sector is what failed.

| protocol (Cu2O7, Δ=3, full `{t,U,V,X,P}`) | RMSE |
|---|---|
| fit `N_h=1,2,3` jointly | **0.0001** |
| fit `N_h=1,2`, predict `N_h=3` | **1.26** |

**2. For cuprates the configuration-adaptive terms are negligible, and they get *smaller* on the more realistic cluster.**

| cluster (Δ=3) | RMSE `{t,U}` | RMSE `{t,U,V}` | `\|X\|` | `\|P\|` |
|---|---|---|---|---|
| Cu–O–Cu (1 bridge O) | 0.216 | 0.031 | 0.037 | 0.029 |
| **Cu2O7 (4 O per Cu, real ZRS)** | **0.040** | **0.024** | **0.026** | **0.033** |

Going from the minimal bond to the realistic Cu2O7, the pure-Hubbard error *drops* 0.22 → 0.04 and
`X` stays ~0.03. The size trend runs the **wrong way** for "the effect grows on a real lattice."

**3. The orbital genuinely reorganizes — but the cost is absorbed into renormalized `{t,U,V}`, not new operators.**
`A_orb` (occupation-dependence of the one-band orbital) is real and calibrated (→0 in the Mott
limit, peaks in the charge-transfer regime), and the 2nd hole demonstrably leaks onto oxygen more
than the 1st (Zhang-Rice). But `X(Δ)` does **not** track `A_orb(Δ)` (Pearson ≈ +0.17 ≈ null): the
reorganization is efficiently re-absorbed into standard extended-Hubbard parameters. "The basis is
not fixed" is true but, at the operator level, inconsequential for these clusters.

## Where the thesis has any remaining legs (and why it still doesn't get to "field-changing")

The beyond-Hubbard terms are largest in the **small-Δ Mott-Hubbard (nickelate-like) regime**:
`|X| ≈ 0.20` at Δ=0–1 vs `0.03` at cuprate Δ=3. But (i) ~0.2 t is still modest, and (ii) the upgrade
the nickelate community actually uses is the **second e_g (d_z²) orbital** — a different,
already-published, multi-orbital upgrade, not the single-orbital configuration-adaptive one.
A faithful nickelate test needs an e_g-resolved engine (out of scope here).

## Bottom line

The cuprate "configuration-adaptive Hamiltonian" does not survive contact with exact clusters:
extended Hubbard `{t,U,V}` is essentially exact across doping when fit honestly, and the headline
failures were extrapolation artifacts. **Do not build the second paper on cuprate
configuration-adaptive downfolding.** The one defensible by-product is methodological — a clean
demonstration that *joint-sector fitting vs single-sector extrapolation* is what separates a real
model inadequacy from an apparent one — plus the calibrated `A_orb` diagnostic. The genuinely open
(and non-recallable) discovery headroom remains in the **real-data SQUID / YbZnGaO** track, not in
the cuprate model audit.
