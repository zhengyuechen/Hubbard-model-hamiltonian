# Honest calibrated downfolding harness — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: superpowers:executing-plans (inline, this session), TDD.
> Steps use checkbox (`- [ ]`). Frozen spec: `docs/2026-06-28-honest-harness-calibration-preregistration.md` (v4).

**Goal:** Build `src/cuo_downfold/harness.py` — one trustworthy `assess()` measurement implementing every gate as code — and prove it on the four frozen calibration cases.

**Architecture:** Reuse the audited engine unchanged (`build_cu4o12`, `zr_wannier`, `spin_lift`, `chi_block`, `decompose`, `op4`, `OPS`, `kbody_ops`, `cumulative_R2`). New code adds: a robust low-energy manifold finder, the two-number conditioning gate, the operator arm with the **complete-≤2-body headline metric**, `op_ring` + a dual rank well-posedness gate, and the synthetic/stress/embedded calibration targets. No reused function is modified.

**Tech Stack:** Python, NumPy, SciPy sparse `eigsh`, pytest.

## Global Constraints

- Implement v4 verbatim; do not retune any frozen threshold. Reopen a calibration case only if it is *wrong*, never for a tighter variant (standing rule).
- No reused builder/gate is edited. No git; commits replaced by run-checkpoints (CLAUDE.md).
- All calibration operates on the C(8,N) one-band basis (`make_basis(8,N)`), the same basis `decompose`/`cumulative_R2` use.
- Determinism: ED at fixed `tol`/`ncv`; Case-1 tolerance is Lanczos noise (≤0.05% abs).

## File structure

| File | Responsibility |
|---|---|
| `src/cuo_downfold/harness.py` | `low_states`, `conditioning` (two numbers + CLEAN/MARGINAL), `operator_arm` (named-OPS + complete-≤2-body + identifiability/independence/ε-sweep/dual-t_ref/16-vs-retained), `op_ring`, `wellposed` (dual rank gate), `synthetic_target`, `stress_target`, `embedded_block`, `assess` |
| `tests/test_harness.py` | The four frozen calibration cases (1 null, 2 known-positive, 3 stress 3a/3b/3c, 4 end-to-end) + unit checks |

---

### Task 1: Robust manifold finder + conditioning gate (calibrates Case 3)

**Files:** Create `src/cuo_downfold/harness.py`; Test `tests/test_harness.py`.
**Produces:** `low_states(H, k0=8, rtol=1e-3) -> dict(energies, vecs, gap_block_size, retained_idx, converged)`; `conditioning(zr_cond, min_eig_M) -> "CLEAN"|"MARGINAL"`; `stress_target(kind) -> synthetic (H or mocked eig result)`.

- [ ] **Step 1 (RED): write Case 3 tests.**
```python
import numpy as np, pytest
from cuo_downfold import harness

def test_3a_relative_tolerance_both_directions():
    # (i) splitting below absolute 1e-4: a TRUE triplet at spacing 1e-6 must be ONE manifold of 3.
    w = np.array([0.0, 1e-6, 2e-6, 0.5, 0.9])
    assert harness.degeneracy_count(w, rtol=1e-3) == 3
    # (ii) wide manifold: spacings 0.2 are SEPARATE (absolute 1e-4 would also separate, but rtol must too)
    w2 = np.array([0.0, 0.2, 0.4])
    assert harness.degeneracy_count(w2, rtol=1e-3) == 1

def test_3b_convergence_guard_catches_ghost():
    # a mocked eigensolver pair with large residual must be rejected, not accepted
    H = np.diag([0.0, 1.0, 2.0]).astype(float)
    good = (np.array([0.0]), np.array([[1.0],[0,],[0,]]))
    ghost = (np.array([0.0]), np.array([[0.0],[1.0],[0.0]]))  # not an eigenvector of H at w=0
    assert harness.residual_ok(H, good[0], good[1]) is True
    assert harness.residual_ok(H, ghost[0], ghost[1]) is False

def test_3c_conditioning_boundary():
    assert harness.conditioning(zr_cond=0.9, min_eig_M=0.51) == "CLEAN"
    assert harness.conditioning(zr_cond=0.9, min_eig_M=0.49) == "MARGINAL"
    assert harness.conditioning(zr_cond=0.04, min_eig_M=0.9) == "MARGINAL"
```
- [ ] **Step 2 (RED-run):** `python -m pytest tests/test_harness.py -q` → fails (module/functions missing).
- [ ] **Step 3 (GREEN): implement** `degeneracy_count(w, rtol)` (group while consecutive gap < rtol*max(1,|w|) local scale), `residual_ok(H, w, v)` (‖Hv−wv‖/‖v‖ < 1e-6), `conditioning(zr_cond, min_eig_M)` (CLEAN iff zr_cond≥0.05 and min_eig_M≥0.5), and `low_states` (grow `k` until a gap ≥ 10×median intra-gap is found; verify each pair with `residual_ok`, re-solve with larger `ncv`/`k` or dense-fallback for dim<2000; return retained idx by weight>0.5 — weight filled by Task 2's projector, so Task 1 returns the gap block and energies/vecs).
- [ ] **Step 4 (GREEN-run):** tests pass. **Step 5:** run-checkpoint.

### Task 2: Operator arm with the complete-≤2-body headline metric

**Files:** Modify `harness.py`; Test `tests/test_harness.py`.
**Produces:** `operator_arm(C, Em, N) -> dict(ops_r2, ops_centered_r2, complete_r2_le2, complete_rank, complete_full, vacuous, couplings, rank, identifiable)`; uses `decompose`/`op4`/`OPS` (named) and `kbody_ops`/`cumulative_R2` (complete).
- [ ] **Step 1 (RED):** test that, on a synthetic pure-2-body target (`H_eff=diag(Em)` reconstructed from a random ≤2-body combination), `complete_r2_le2 < 1e-6` **and** `vacuous is False` (rank<full); and that on a target with an injected >2-body piece, `complete_r2_le2 > 0.1`.
- [ ] **Step 2 (RED-run).** **Step 3 (GREEN):** implement `operator_arm` wrapping the reused routines; `vacuous` from `cumulative_R2`'s flag; `identifiable` couplings via rank + leave-one-out stability. **Step 4 (GREEN-run). Step 5: checkpoint.**

### Task 3: `op_ring` + dual rank well-posedness gate + Case 2 (known-positive)

**Files:** Modify `harness.py`; Test `tests/test_harness.py`.
**Produces:** `op_ring(N)`; `wellposed(O_extra, N) -> bool` (`rank([OPS,O])==rank(OPS)+1` AND `rank([≤2body,O])==rank(≤2body)+1` AND `rank(≤2body)<full`); `synthetic_target(N, c, O_extra) -> (w, A)`.
- [ ] **Step 1 (RED): Case 2 test** — `wellposed(op_ring(N), N)` is True for N∈{3,4,5}; a zero op and an in-`OPS` op (e.g. `op4(N,'t3')`) are False. Build `synthetic_target` with `c` set so injected complete `R2(≤2)≈0.15`; assert detection (`complete_r2_le2>0.10`), recovery (add `op_ring` to the basis → `|ĉ−c|/c<0.10`, residual<1%), naming, stable across ε∈{0.02,0.05,0.10,0.20}.
- [ ] **Step 2 (RED-run). Step 3 (GREEN):** implement `op_ring` (cyclic 0→1→3→2 two-particle, spin-summed, Hermitized), `wellposed`, `synthetic_target`; fallback to a spin-conditioned hop if `wellposed` fails. **Step 4 (GREEN-run). Step 5: checkpoint.**

### Task 4: Case 1 — golden-master known-null (cuprate Cu₄O₁₂ @ HS)

**Files:** Modify `harness.py`; Test `tests/test_harness.py`.
**Build-time refinement (ii):** the reference is the **harness's own solver run** on Cu₄O₁₂@HS, frozen here; cross-check against Phase-2 0.60/0.76/0.00 (named centered-R2) and 0.30/0.41/0.00 (`R2(≤2)`). A >0.05% disagreement is a **solver-sensitivity finding** — record it; do not loosen.
- [ ] **Step 1 (RED): Case 1 test** — `assess(build_cu4o12, HS, N)` for N∈{3,4,5} returns `CLEAN`; `complete_r2_le2` ≤ {0.30,0.41,0.00}%+0.05% and not vacuous; named centered-R2 ≤ {0.60,0.76,0.00}%+0.05%; verdict "extended-Hubbard / pure-2-body".
- [ ] **Step 2 (RED-run). Step 3 (GREEN):** wire `assess` end-to-end (zr_wannier→low_states→conditioning→operator_arm); run once, compare to Phase-2; if within 0.05% freeze as golden master, else document the solver-sensitivity delta. **Step 4 (GREEN-run). Step 5: checkpoint.**

### Task 5: `embedded_block` + Case 4 (generate→detect end-to-end)

**Files:** Modify `harness.py`; Test `tests/test_harness.py`.
**Produces:** `embedded_block(H_low_2body, w_vec, G) -> H_full`; Case-4 construction picks `G` by **decouple-then-raise** (fix `‖w‖²/G` for `R2(≤2)≈0.15`, raise `G` until `‖w‖/G≤0.1`); rank-gate re-picks a degenerate `|w⟩`.
- [ ] **Step 1 (RED): Case 4 test** — build a plain ≤2-body `H_low`, a random `|w⟩` whose `O_gen` (>2-body part of `−|w⟩⟨w|/G`) passes `wellposed`; embed; run the **full chain** on the exact eigenstates of `H_full`; assert `CLEAN`, detection `complete_r2_le2>0.10`, recovery of `O_gen` within 10%, `min_eig_M≈0.99`.
- [ ] **Step 2 (RED-run). Step 3 (GREEN):** implement `embedded_block` (single high state, `W=|w⟩⟨h|`) and the G-recipe; if no `|w⟩` satisfies all three at `‖w‖/G≤0.1`, set a `case4_fallback=True` flag and have `assess`/the findings state the scope limit. **Step 4 (GREEN-run). Step 5: checkpoint.**

### Task 6: `assess` integration + validation summary + findings

**Files:** Modify `harness.py`; Create `docs/2026-06-28-harness-validation-findings.md`; Modify `README.md`.
- [ ] **Step 1:** run the full suite `python -m pytest tests/test_harness.py -q` — all four cases green.
- [ ] **Step 2:** write `assess`'s top-level verdict object (CLEAN/MARGINAL, both conditioning numbers, both R2 metrics, couplings+identifiability, the four-case VALIDATED flag).
- [ ] **Step 3:** write the dated findings doc: the four cases' results, the Case-1 golden-master numbers (and any solver-sensitivity delta), whether Case 4 passed or invoked its fallback (→ scope statement), and the VALIDATED verdict. Link the run folder.
- [ ] **Step 4:** add the findings doc to the README index. Run-checkpoint.

---

## Self-Review

- **Spec coverage:** Case 1→Task 4; Case 2→Task 3; Case 3a/b/c→Task 1; Case 4→Task 5; complete-≤2-body headline metric→Task 2; both conditioning numbers→Task 1; dual rank gate→Task 3; assess+VALIDATED→Task 6. ✓
- **Placeholders:** none — each task has concrete RED tests with real assertions and named functions. ✓
- **Type consistency:** `low_states`→dict; `conditioning`→str; `operator_arm`→dict (keys reused in Tasks 4/5/6); `wellposed`→bool; `op_ring`/`synthetic_target`/`embedded_block` signatures fixed and consistent. ✓
- **Commits:** replaced by run-checkpoints (no git). ✓
