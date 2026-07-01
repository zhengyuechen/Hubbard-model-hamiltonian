# NQS-vs-ED demo — debugging findings (2026-06-29)

**Verdict:** the plain-complex-RBM NQS demo is **fundamentally unreliable** for the 2D Fermi-Hubbard
model — not a tuning bug. The visible NaN was a symptom; the disease is that (a) a plain RBM cannot
represent the Hubbard ground state, and (b) Stochastic-Reconfiguration VMC drives it to **fool its own
Monte-Carlo energy estimator**, so the reported energies are over-optimistic and untrustworthy. A
trustworthy NQS here is a research-scale build, not a one-file demo.

## What broke (the original symptom)

The original scan (RBM + Sgd + SR) gave `E_NQS` that went **below the exact ground state** (2×3:
−14.7 < −2.31, impossible for a variational energy) and then **NaN** at 2×4, 3×4. A variational energy
cannot beat the true ground state → the estimate itself was broken.

## Root cause (decisively isolated)

The key measurement: compare a state's **MC energy** to its **exact** variational energy
`⟨ψ|H|ψ⟩/⟨ψ|ψ⟩` (computed by dense enumeration on the small clusters).

| state | MC energy | exact variational energy | gap |
|---|---|---|---|
| **fixed, untrained** RBM | +8.20 ± 0.18 | +8.40 | ~0.2 (≈ MC noise) — **agree** |
| **trained** RBM (SR, transient*) | **−2.13** | **+0.19** | **2.3 — MC lies** |
| trained RBM (SR, 65k samples, transient*) | −1.13 | −0.55 | 0.58 (bias shrinks with samples) |
| trained RBM (Adam) | −1.35 | −1.17 | 0.18 (Adam barely fools it) |

> **\*Robustness caveat (corrected 2026-06-29):** the two SR rows are **pre-divergence transient
> snapshots**, not stable converged states. Re-run robustly (best of 3 seeds, divergence-guarded), SR
> does not settle into a clean "lie" — it **overflows** (|E| → 1e236) on *every* seed. So the honest
> statement is: SR on a plain RBM here is **numerically unstable**, and the MC under-report is the
> mechanism by which it diverges (the optimizer chases states whose sampled energy lies below the truth
> until it blows up). Only the **Adam** row is a stable, reproducible result. Don't cite the −2.13/+0.19
> pair as a steady-state number.

- At a **typical** state the sampler and the energy estimate are **sound** (MC ≈ exact). So it is not a
  broken sampler or a bad Hamiltonian (Lanczos GS = −2.31083 matches the dense diagonalization).
- During **SR optimization** the RBM is pushed toward structured states where rare high-local-energy
  configurations (near the ansatz's nodes — the fermion sign structure) are **under-sampled**, so the
  finite-sample MC energy reads below the true value. The optimizer is *rewarded for fooling its own
  estimator* → over-optimistic energies, sub-ground-state values, and ultimately **divergence/NaN**
  (the transient under-report does not stabilize — it runs away to overflow). The under-report shrinks
  with more samples and is much smaller under Adam (no SR), confirming the mechanism.

## The ansatz is also inadequate

Even with the MC bias removed (Adam, exact-var validated), the RBM's **true** energy plateaus at
~**49%** error on 6 sites (and ~76–108% under other settings). A plain complex RBM simply does not
represent the 2D Hubbard ground state. `nk.models.Slater2nd` (the fermion-aware backbone) **did not
train** in this setup (stuck near the random-state energy, ~300–480% error) under either Adam or SR —
a NetKet-specific setup issue, not pursued further.

## What the script is now

A first patch turned the original size-scan into an Adam scan, but that scan was **size-fragile**: with
a fixed recipe it converges at 2×3 yet stalls at positive energy on 2×2/2×4 and **overflows to E ~ −1e13
at 3×4** (no ED to catch it). A scan that prints garbage rows is the wrong artifact. So `hubbard_nqs_vs_ed.py`
is now a **controlled, fully-validated head-to-head at a single reliable size (2×3, 6 sites)**:
- it contrasts **RBM+SR vs RBM+Adam** against exact Lanczos ED, **best of 3 seeds**, with a divergence
  guard (rejects overflowed runs so a huge-but-finite 1e236 can't be selected as "best");
- it reports the **exact variational energy** `⟨ψ|H|ψ⟩` beside every MC number (`err(MC)` vs `err(true)`),
  so MC over-optimism is on the page;
- the printed conclusion states the honest read: **Adam** is the one stable/reproducible row (honest
  MC≈true, ~50% off exact); **SR diverges** on every seed (the "lie" is its pre-divergence transient);
  and **no >6-site number is reported** because there is no ED to validate it.

## Implication for the program

"NQS as a fresh tool to reach beyond 4-site ED" **does not work naively**. A trustworthy NQS for 2D
Hubbard requires a fermion-aware ansatz (Slater–Jastrow / neural backflow), careful optimization, and
**energy validation against exact diagonalization on the small cases** (the MC value cannot be trusted
on its own). That is a research-scale effort. The NaN was the cheap warning that the whole approach,
as built, was unsound.
