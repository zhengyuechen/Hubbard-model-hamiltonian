# Certifying 2×4 and 3×3 DMRG — the convergence analog of the 2×2/2×3 ED gate

**Date:** 2026-07-01 · **Source run:** `records/2026-06-29_132005/` (Emery Cu–O, bridging-O, parent filling, Sz=min, 16 threads, Fiedler reorder, staged M)
**Analysis:** `analyze_convergence.py` → `records/2026-06-29_132005/analysis/`

## Task

Put 2×4 and 3×3 on the same trust footing as 2×2 and 2×3. 2×2/2×3 were certified by an **external oracle** — DMRG matched exact diagonalization to ~4×10⁻¹³. 2×4 and 3×3 have **no tractable ED** (30 M and 446 M basis states; the benchmark's `ED_MAX_DIM = 1e6` skips both, and this machine has no `block2`/ED env), so they are certified **internally**: the ground-state energy is variational (a monotone-decreasing upper bound in the bond dimension M), so the tail of E(M) bounds the residual distance to the exact ground state. 4×4 is **deliberately excluded** — it did not converge, so this extrapolation is invalid for it (see below).

## Verdict

Both 2×4 and 3×3 are **converged to ~10⁻¹⁰**, i.e. as trustworthy as the ED-validated ladders — despite having no exact reference.

| cluster | E_DMRG | E/hole | M_max | stop | monotonic? | validation | error / residual |
|---|---|---|---|---|---|---|---|
| 2×2 | −2.661796 | −0.6654 | 500 | converged | ✓ | **ED gate** | 4.1×10⁻¹³ (vs ED) |
| 2×3 | −4.555834 | −0.7593 | 500 | converged | ✓ | **ED gate** | 3.7×10⁻¹³ (vs ED) |
| **2×4** | **−6.448423** | −0.8061 | 1000 | converged | ✓ | **convergence** | **2.3×10⁻¹¹** (extrap. residual) |
| **3×3** | **−7.647894** | −0.8498 | 4000 | converged | ✓ | **convergence** | **1.0×10⁻¹⁰** (extrap. residual) |

The residual for 2×4/3×3 is the geometric-tail estimate `R = ΔE_last · r/(1−r)`, with `r` the last stage-to-stage decrement ratio. It is the DMRG analog of the "diff vs ED" column: an estimate of how far the reported energy still sits above the exact ground state. Both are 10⁻¹⁰–10⁻¹¹ — three-to-four orders below the run's own convergence tolerance (10⁻⁷).

## Why this certification is sound here

**Variational monotonicity holds.** Every stage's energy is ≤ the previous one to numerical precision (worst upward move ≤ 1.5×10⁻¹⁵, pure float noise on the already-converged 2×2). So E(M) is a clean upper bound and the tail is a genuine error bar.

**The tail is geometric.** `ΔE` per M-doubling contracts by a near-constant ratio in the convergent regime — a straight downward line on the log–log `ΔE`-vs-M plot:

- **2×4:** ΔE 6.4×10⁻⁷ (M=500) → 3.8×10⁻⁹ (M=1000), ratio r ≈ 0.006. Residual ≈ 2.3×10⁻¹¹. E∞ ≈ −6.44842336.
- **3×3:** ΔE 1.3×10⁻³ → 3.7×10⁻⁵ → 8.7×10⁻⁷ → 9.4×10⁻⁹ (M=250→4000), ratios ≈ {0.029, 0.023, 0.011}. Residual ≈ 1.0×10⁻¹⁰. E∞ ≈ −7.64789423.

Because r ≪ 1, the entire remaining tail is smaller than the last computed decrement — the reported energies are effectively exact for any downstream physics.

**Energy-per-hole is on-trend.** −0.6654 (2×2) → −0.7593 (2×3) → −0.8061 (2×4) → −0.8498 (3×3): monotonically deeper with size/coordination, with the ED-validated → convergence-certified hand-off falling smoothly on the same curve (no discontinuity that would signal a bad energy).

## Why 4×4 is excluded (not an oversight)

Same extrapolation applied to 4×4 fails its own test: ΔE 0.29 → 0.038 → 0.0035 (M=500→2000), ratio r ≈ 0.09–0.13 from a *large* dE, still 3.5×10⁻³ at M=2000 and stopped on time budget, not convergence. Geometric tail residual ≈ 3.5×10⁻³·0.1/(0.9) ≈ **4×10⁻⁴** — six orders larger than 2×4/3×3, and the ratio isn't small enough to trust the geometric form anyway. So 4×4's −15.068937 stays a **variational upper bound**, correctly *not* certified.

## Caveats

- **Residual is an estimate, not a rigorous bound.** It assumes the ΔE tail stays geometric with the observed ratio. Given the clean log-linear tails for 2×4/3×3 this is well-supported, but it is not a proof the way the ED match is.
- **No discarded-weight extrapolation.** The `discarded` column in the convergence CSVs is empty, so the textbook E-vs-truncation-error linear fit isn't available; the ΔE-vs-M geometric tail is the substitute. If you want the stronger certification, a rerun capturing discarded weight per sweep would let us extrapolate E→(dw=0) directly.
- **Extrapolation convention.** I used `r` = the *last* consecutive ratio (tail-representative). Using the geometric mean of all ratios changes the residuals only marginally (2×4: r 0.006→0.028; 3×3: 0.011→0.019) and keeps both < 10⁻⁹. Easy to switch in `estimate_residual()` if you prefer a different convention.

## Artifacts

- `records/2026-06-29_132005/analysis/convergence_analysis.{csv,json}` — per-cluster table (energies, residuals, ratios, monotonicity, certified flag)
- `records/2026-06-29_132005/analysis/convergence_dE_vs_M.png` — ΔE-vs-M log–log (the geometric-tail evidence)
- `records/2026-06-29_132005/analysis/energy_per_hole.png` — E/hole trend with ED-validated vs certified markers
- `analyze_convergence.py` — reproduces all of the above from the saved CSVs (numpy + matplotlib only; no block2)
