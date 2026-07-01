# Two-hole pair-binding on Emery Cu–O ladders — first DMRG results (2×2 / 2×3 / 2×4)

**Date:** 2026-07-01 · **Records:** `records/2026-07-01_125657_pair-binding/` · **Script:** `dmrg_pair_binding.py`
**Env:** `block2-0.5.3` installed into `ds100quarto` (arm64 wheel; smoke-tested — 2-site Hubbard dimer → exact −0.828427). Run stopped after 2×4 on request; 3×3 not run.

## What was computed

Two-hole binding energy `E_b = E(N+2) + E(N) − 2E(N+1)` at parent + 2 hole-doped fillings, ground state taken over a 2-sector spin scan per filling. `E_b < 0` ⟹ two doped holes bind (pairing tendency).

| cluster | Cu | E(N) | E(N+1) | E(N+2) | 2Sz (N/N+1/N+2) | **E_b** | err | verdict |
|---|---|---|---|---|---|---|---|---|
| 2×2 | 4 | −2.661796 | +1.319716 | +5.624889 | 0/1/0 | **+0.323662** | 1×10⁻¹⁵ | unbound |
| 2×3 | 6 | −4.555834 | −0.977323 | +2.855990 | 0/1/0 | **+0.254801** | 5×10⁻⁸ | unbound |
| 2×4 | 8 | −6.448423 | −3.012117 | +0.580097 | 0/1/0 | **+0.155908** | 9×10⁻⁹ | unbound |

Parent energies reproduce the certified benchmark to the digit; all energies converged (errors 10⁻⁸–10⁻¹⁵), so the binding numbers are real, not noise. All ground states are minimal-spin (singlet/doublet/singlet) — the spin scan *confirmed* this, no Nagaoka high-spin state.

## Read — honest and bounded

**No two-hole binding on any 2-leg ladder up to L=4.** `E_b > 0` everywhere: the two doped holes do *not* lower their energy by pairing on these clusters. This is consistent with the earlier static dark-state null (Direction 1) — small Cu–O clusters do not show pairing.

**But `E_b` falls monotonically with ladder length, and the drop is accelerating:** +0.324 (L=2) → +0.255 (L=3) → +0.156 (L=4), decrements −0.069 then −0.099. These three clusters are all **2-leg ladders (width 2, length L)** — i.e. a clean length sweep. Two competing readings, and 3 points cannot separate them:

1. **Confinement, heading to 0⁺ (no binding):** two holes on a short ladder are squeezed together at cost; as L grows they dilute (doping δ = 2/N_Cu = 0.50 → 0.33 → 0.25) and stop interacting, so `E_b → 0` from above without ever binding.
2. **Approach to a bound pair (E_b < 0):** the same downward slope could overshoot zero at larger L, giving a finite negative pair-binding energy — the signature of a bound hole pair on the ladder (the Jiang–Scalapino–White scenario).

**The sign of the L→∞ asymptote is the answer, and it is unresolved here.** A 3-point positive-and-decreasing trend does not license either claim.

## Next step (machinery ready)

Extend the same script to **longer 2-leg ladders (2×6, 2×8, 2×10, …)** and plot `E_b` vs L (and vs 1/L) to see whether it crosses zero or asymptotes positive. `dmrg_pair_binding.py` already does this — just add the clusters to `CLUSTERS`; cost grows only linearly in L (the certified-cheap regime). If `E_b` stays positive to long L, that is a clean three-band *no-pairing* statement; if it crosses, it is the first positive pairing signal in this program.

## Artifacts
- `records/2026-07-01_125657_pair-binding/binding_summary.{csv,json}` + per-(filling,spin) `convergence_*.csv`
- `records/2026-07-01_125657_pair-binding/pair_binding_vs_length.png` — E_b vs L
