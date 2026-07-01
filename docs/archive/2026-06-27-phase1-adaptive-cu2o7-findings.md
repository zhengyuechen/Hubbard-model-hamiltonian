# Phase 1 — adaptive cell-RDM run on Cu₂O₇: construction correction + result

Implements and runs the adaptive side of the frozen compactness test
([pre-registration](2026-06-27-phase1-compactness-preregistration.md)) on Cu₂O₇ at the
Hybertsen–Schlüter parameters. Run artifact:
`results/2026-06-27_191256_phase1-adaptive-cu2o7/`. Code: `src/cuo_downfold/analysis/adaptive.py`,
runner `cuo_downfold.phase1_adaptive`.

## Construction correction found during implementation (v6)

The pre-registration's v5 "wide window = all single-particle states" was **self-defeating**:
projecting trial orbitals onto the full space is the identity, returning the *bare* Cu-d
orbitals with no oxygen tail — so adaptive-k=1 would not equal the fixed oxygen-tailed
Zhang–Rice one-band orbital, breaking the pre-reg's own "k=1 ≡ fixed" requirement. The window
that *does* give oxygen-tailed Wanniers reintroduces the conditioning the wide-window was meant
to remove.

**Fix (v6): "ZR orbital + orthogonal complement."** The k=1 per-site orbital *is* the fixed
side's ZR orbital (`cu2o7_local_orbitals`); each higher-k orbital is a ligand trial
Gram-Schmidt'd against all existing orbitals. This guarantees k=1 ≡ fixed, is well-conditioned
by construction, and needs no window knob. **Validated:** `|W₁| == |Csp|` to 1e-10. Construction
gates: non-singular ✓, Cu0↔Cu1-symmetric by build ✓.

(This is a protocol change to a frozen pre-registration; per the docs convention it is recorded
here as a new dated file, and the pre-reg carries a one-line amendment banner.)

## Result — Cu₂O₇ (cell-RDM retention)

Across **all** `k ∈ {1,2,3}` and the full `w_min ∈ {0.005, 0.01, 0.02, 0.05, 0.10}` grid:

| quantity | k=1 | k=2 | k=3 |
|---|---|---|---|
| `d_loc` (retained local states) | **4** | **4** | **4** (flat across all w_min) |
| projection-lost weight (accuracy ledger) | 0.191 | 0.105 | 0.089 |
| 2-hole block: dominant natural-state occupation | 0.149 | 0.178 | 0.175 |
| 2-hole block: its ligand weight | 0.00 | 0.25 | 0.25 |
| 2-hole block: ligand-*majority* states' occupation | — | ~0.000 | ~0.001 |

**The per-site local Hilbert space is fixed: `d_loc = 4` robustly (no growth with `k` or `w_min`).**
The on-site 2-hole block is rare (occupation ~0.18, U-penalized) and its dominant state is
d²-like (only ~25% ligand); the ligand-*majority* on-site 2-hole states carry ≈0 weight. So no
extra ligand local state is ever retained — the adaptive basis **collapses to the fixed one**.

## Verdict (against the frozen rule): MARGINAL → escalate; strong plaquette signal

Because the adaptive local basis is identical to the fixed one (`d_loc=4`), the two effective
Hamiltonians coincide and the `(d_loc, #operators)` pair is an exact **tie** — by the
pre-registered rule that is **MARGINAL (no compactness gain) → escalate to the 2×2 plaquette**,
exactly the outcome the pre-reg anticipated for the Cu₂O₇ *wiring check*.

But the *reason* is the informative part, and it is consistent across every diagnostic so far:

- The doped carrier's oxygen character (57%, validated) is **not** an on-site reorganization. It
  lives in (a) the oxygen **tail of the single k=1 ZR orbital** (already in the fixed one-band
  basis) and (b) **inter-site ZRS correlation** — which is exactly why the dominant beyond-Hubbard
  coupling is the *inter-site* `V = 1.74 t` and why the single-addition fidelity is < 1.
- A **per-site** adaptive basis structurally cannot absorb inter-site physics, so it offers no
  compactness gain — independent of `k`, `w_min`, cluster parameters.

**This is direct evidence toward the plaquette fork.** The bridge oxygen has now broken three
per-site constructions (projection circularity, Löwdin singularity, and now zero compactness
gain), each saying the same thing: the natural adaptive unit in the cuprates is the **plaquette**,
not the site.

## Next

- **Do not** read Cu₂O₇ as deciding the program (it can't, by its own scope). The WIN-capable gate
  remains the **2×2 Cu plaquette** — and the per-site NULL here sharpens the question: run the 2×2
  with the per-site construction (expected NULL again, confirming the per-site framing is spent),
  then pivot to a **plaquette-unit** adaptive construction, which the accumulated evidence now
  favors as the actual object.
- The operator-Pareto machinery (Frobenius extraction on `M_N`) was not needed here: with
  `d_loc=4` the adaptive and fixed `H_eff` are identical, so the operator count is a tie by
  construction. It will be needed at the 2×2 / plaquette stage.
