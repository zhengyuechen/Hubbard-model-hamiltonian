"""Calibration suite for the honest downfolding harness (cuo_downfold.harness).

Frozen spec: docs/2026-06-28-honest-harness-calibration-preregistration.md (v4).
Built test-first; Cases 1-4 are the frozen calibration acceptance.
"""
import numpy as np
import pytest

from cuo_downfold import harness


# ---- Case 3: downfold-stress (manifold finder + conditioning gate) ----

def test_3a_relative_tolerance_scaled_to_energy():
    """Degeneracy detection is relative, not absolute 1e-4: it must scale with |E|."""
    # true ground doublet at large |E|, splitting 5e-3: relative groups (2); absolute 1e-4 would split (1).
    assert harness.degeneracy_count(np.array([-50.0, -50.0 + 5e-3, -49.0]), rtol=1e-3) == 2
    # genuinely separate low levels are not over-merged
    assert harness.degeneracy_count(np.array([0.0, 0.5, 1.0]), rtol=1e-3) == 1
    # near-zero true triplet is grouped
    assert harness.degeneracy_count(np.array([0.0, 1e-6, 2e-6, 0.5]), rtol=1e-3) == 3


def test_3b_convergence_guard_catches_ghost():
    """A returned (w, v) whose residual ||Hv - wv|| is large must be rejected, not accepted."""
    H = np.diag([0.0, 1.0, 2.0]).astype(float)
    good_v = np.array([[1.0], [0.0], [0.0]])
    ghost_v = np.array([[0.0], [1.0], [0.0]])   # not an eigenvector of H at w=0
    assert harness.residual_ok(H, np.array([0.0]), good_v) is True
    assert harness.residual_ok(H, np.array([0.0]), ghost_v) is False


def test_3c_conditioning_boundary():
    """CLEAN iff zr_cond >= 0.05 AND min_eig_M >= 0.5; the boundary is at 0.5."""
    assert harness.conditioning(0.9, 0.51) == "CLEAN"
    assert harness.conditioning(0.9, 0.49) == "MARGINAL"
    assert harness.conditioning(0.04, 0.9) == "MARGINAL"


# ---- Task 2: operator arm, complete-<=2-body headline metric ----

from cuo_downfold.phase2_complete_basis import kbody_ops


def test_operator_arm_pure_2body_vs_injected():
    """The headline complete-<=2-body residual is ~0 for a pure 2-body target, large with a 3-body term."""
    N = 3
    ops2 = kbody_ops(N, 2)
    rng = np.random.default_rng(0)
    g = rng.standard_normal(len(ops2))
    H2 = sum(gi * Oi for gi, Oi in zip(g, ops2))
    E, V = np.linalg.eigh(H2)
    res = harness.operator_arm(V, E, N)
    assert res["complete_r2_le2"] < 1e-6
    assert res["vacuous"] is False

    ops3 = kbody_ops(N, 3)
    O3 = ops3[0]
    alpha = np.linalg.norm(H2) / np.linalg.norm(O3)      # comparable-norm 3-body admixture
    E3, V3 = np.linalg.eigh(H2 + alpha * O3)
    res3 = harness.operator_arm(V3, E3, N)
    assert res3["complete_r2_le2"] > 0.05


# ---- Task 3: well-posedness gate + Case 2 (known-positive injection) ----

from cuo_downfold.phase2_decompose import op4


def test_wellposed_gate():
    """The dual rank gate augments for a genuine beyond-2-body op, rejects zero and in-OPS ops."""
    N = 3
    O = harness.op_extra(N)
    assert harness.wellposed(O, N) is True            # rank-gate-selected 3-body op augments
    dim = O.shape[0]
    assert harness.wellposed(np.zeros((dim, dim)), N) is False     # zero adds no rank
    assert harness.wellposed(op4(N, "t3"), N) is False            # already in OPS -> no augmentation


def test_case2_known_positive_detect_and_recover():
    """A known beyond-2-body operator injected at R2(<=2)~0.15 is detected and its coefficient recovered."""
    N = 3
    O = harness.op_extra(N)
    V, E, c = harness.synthetic_target(N, O, target_r2=0.15)
    res = harness.operator_arm(V, E, N)
    assert res["complete_r2_le2"] > 0.10                          # detection
    c_hat, resid = harness.recover(N, V, E, O)
    assert abs(c_hat - c) / abs(c) < 0.10                         # recovery
    assert resid < 0.01


def test_case2b_4body_injection_N4():
    """Direct 4-body calibration: at N=4 (where independent 4-body ops exist) a ring/plaquette-class
    operator is detected and recovered; at N=3,5 none exists (vacuous), which op_extra4 reports by raising."""
    O4 = harness.op_extra4(4)
    assert harness.wellposed(O4, 4) is True
    V, E, c = harness.synthetic_target(4, O4, target_r2=0.15)
    assert harness.operator_arm(V, E, 4)["complete_r2_le2"] > 0.10     # detection
    c_hat, resid = harness.recover(4, V, E, O4)
    assert abs(c_hat - c) / abs(c) < 0.10                              # recovery
    assert resid < 0.01
    for Nvac in (3, 5):                                                # 4-body vacuous at N=3,5
        with pytest.raises(RuntimeError):
            harness.op_extra4(Nvac)


# ---- Case 1: golden-master known-null (Cu4O12 @ HS) ----

HS = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
PHASE2_CENTERED_R2 = {3: 0.0060, 4: 0.0076, 5: 0.0000}   # named-OPS centered-R2, Phase-2 run
PHASE2_R2_LE2 = {3: 0.0030, 4: 0.0041, 5: 0.0000}        # complete <=2-body residual, Phase-2 run


@pytest.mark.parametrize("N", [3, 4, 5])
def test_case1_known_null_golden_master(N):
    """The real Cu4O12@HS downfold is CLEAN and reproduces Phase-2's R2 to <=0.05% (golden master)."""
    r = harness.assess(HS, N)
    assert r["verdict"] == "CLEAN"
    assert abs(r["ops_centered_r2"] - PHASE2_CENTERED_R2[N]) < 5e-4
    assert abs(r["complete_r2_le2"] - PHASE2_R2_LE2[N]) < 5e-4


# ---- Case 4: end-to-end downfold -> generate -> detect (Loewdin-embedded block) ----

from math import comb


def test_case4_end_to_end_generate_detect():
    """A beyond-2-body operator GENERATED by an actual downfold is detected and recovered end-to-end."""
    N = 3
    dim = comb(8, N)
    H_low = 0.25 * op4(N, "t") + 2.5 * op4(N, "U") + 0.4 * op4(N, "V")   # plain <=2-body
    rng = np.random.default_rng(0)
    for _ in range(50):
        w0 = rng.standard_normal(dim)
        w0 /= np.linalg.norm(w0)
        if harness._genuine_beyond(-np.outer(w0, w0), N, order=2):       # -|w><w| carries >2-body content
            break

    def run(s):
        g = 10.0 * s                                                     # ||w||/g = 0.1 (accurate)
        wv = s * w0
        E, V = np.linalg.eigh(harness.embedded_block(H_low, wv, g))
        A = V[:dim, :dim]                                                # low states projected onto one-band
        return harness.assess_states(E[:dim], A, N), wv, g

    s = 1.5 * np.linalg.norm(H_low)
    for _ in range(5):                                                   # calibrate scale for R2(<=2)~0.15
        res, wv, g = run(s)
        r2 = res["complete_r2_le2"]
        if 0.12 <= r2 <= 0.18:
            break
        s *= 0.15 / max(r2, 1e-9)

    assert res["verdict"] == "CLEAN"
    assert res["min_eig_M"] > 0.95                                       # clean by large-G construction
    assert res["complete_r2_le2"] > 0.10                                 # detection of the generated operator
    O_gen = harness._beyond2_part(-np.outer(wv, wv) / g, N)             # analytic 2nd-order generated op
    c_true = np.linalg.norm(O_gen)
    c_hat, resid = harness.recover(N, res["chi"], res["energies"], O_gen / c_true)
    assert abs(c_hat - c_true) / c_true < 0.15                           # recovery within next-order ||w||/g
    assert resid < 0.02
