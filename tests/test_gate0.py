"""Calibration suite for Gate 0 — dark-mediated dynamical d-wave pairing read (FROZEN v5 spec).

The instrument is untrusted until this suite is green (house rule). The load-bearing tests are the
metric-flip (Task 5) and the planted-d-wave end-to-end (Task 7): they prove the read recovers a known
leading symmetry and that the WRONG (identity/HS) metric would flip the verdict.
"""
import numpy as np
import pytest
from math import comb

from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold.harness import embedded_block  # noqa: F401  (z=0 anchor concept)
from cuo_downfold import gate0_pairvertex as g0


@pytest.fixture(scope="module")
def proj5():
    W, _ = zr_wannier(HS)
    w, A = project(5, spin_lift(W))
    return w, A


# --- Task 1: manifold split -------------------------------------------------
def test_split_clean_gap_and_dropped(proj5):
    w, A = proj5
    s = g0.split_manifold(w, A)
    assert s["retained"] and s["dark"] and s["gap"] > 0
    assert min(s["eps"][j] for j in s["dark"]) > s["ret_top"]
    assert s["dropped_weight"] >= 0.0


# --- Task 2: second-order W(z), z=0 analytic anchor -------------------------
def test_w_second_order_z0_matches_embedded():
    rng = np.random.default_rng(0)
    M = 6
    A_d = rng.standard_normal(M)
    E0, E_d = -3.7, -1.2
    w = np.array([E0, E_d])
    A = np.column_stack([rng.standard_normal(M), A_d])
    Wz0 = g0.w_second_order(w, A, [1], 0.0)
    assert np.allclose(Wz0, -np.outer(E_d * A_d, E_d * A_d) / (E_d - E0), atol=1e-10)


# --- Task 3: bond pair operators, pair states, (N-2) reference --------------
def test_pair_states_and_annihilate():
    N = 5
    M2 = comb(8, N - 2)
    ref = np.zeros(M2)
    ref[0] = 1.0
    P = g0.pair_states(N, ref)
    assert P.shape == (comb(8, N), 4)
    assert np.allclose(P[:, 0], g0.bond_pair_annihilate(N, g0.BONDS[0]).T @ ref)


def test_nm2_reference_is_physical(proj5):
    ref, wt = g0.nm2_reference(5)
    assert ref.shape == (comb(8, 3),) and abs(np.linalg.norm(ref) - 1.0) < 1e-9 and wt > 0.1


# --- Task 4: direct sandwich M(z), bubble metric chi0 ----------------------
def test_pair_sandwich_shapes_and_psd():
    N = 5
    M2 = comb(8, N - 2)
    ref = np.zeros(M2)
    ref[0] = 1.0
    P = g0.pair_states(N, ref)
    Wz = np.eye(comb(8, N))
    Mmat, chi0 = g0.pair_sandwich(Wz, P)
    assert Mmat.shape == (4, 4) and chi0.shape == (4, 4)
    assert np.allclose(chi0, chi0.T) and np.linalg.eigvalsh(chi0).min() > -1e-9


# --- Task 5: metric-correct classifier + metric-choice (flip) calibration ---
def test_classify_metric_flips_verdict():
    gd, gs = g0.G_D, g0.G_S
    Pd = np.outer(gd, gd) / (gd @ gd)
    Ps = np.outer(gs, gs) / (gs @ gs)
    chi0 = np.eye(4) + (0.1 - 1) * Pd + (3.0 - 1) * Ps        # bubble: d light, s heavy
    def oS(g):
        return np.outer(chi0 @ g, chi0 @ g) / (g @ chi0 @ g)
    M = -2.0 * oS(gd) - 0.3 * oS(gs)
    assert g0.classify(M, chi0)["symmetry"] == "d" and g0.classify(M, chi0)["min_eig_chi0"] > 0
    assert g0.classify(M, np.eye(4))["symmetry"] == "s"      # identity/HS metric flips the verdict


def test_classify_handles_dwave_annihilated_bubble():
    # The exact doped-Cu4O12 bubble: rank-3, with chi0 @ g_d = 0 (d-wave pair state structurally
    # annihilated by the (N-2) GS reference). classify must NOT crash and must read d as unsupported.
    chi0 = np.array([[0.5, 0.0, 0.25, 0.25],
                     [0.0, 0.5, 0.25, 0.25],
                     [0.25, 0.25, 0.5, 0.0],
                     [0.25, 0.25, 0.0, 0.5]])
    assert abs(chi0 @ g0.G_D).max() < 1e-12                  # d-channel is in the null space
    ps = g0.G_S
    M = -2.0 * np.outer(chi0 @ ps, chi0 @ ps) / (ps @ chi0 @ ps)   # an attractive s-channel
    c = g0.classify(M, chi0)
    assert c["min_eig_chi0"] < 1e-9                          # singular bubble flagged for the gate
    assert c["d_overlap"] == 0.0 and c["symmetry"] in {"s", "mixed"}


# --- Task 6: w_cross (Lowdin) + W-1 gate + F-A agree + W-2 disagree + neg-semidef ---
def test_w_cross_agrees_small_overlap():
    rng = np.random.default_rng(4)
    M = 12
    Ar = rng.standard_normal((M, 2))
    Pr = Ar @ np.linalg.pinv(Ar.T @ Ar) @ Ar.T
    Ad = (np.eye(M) - Pr) @ rng.standard_normal((M, 2)) + 1e-3 * (Ar @ rng.standard_normal((2, 2)))
    A = np.column_stack([Ar, Ad])
    w = np.array([-5.0, -4.7, -2.0, -1.6])
    Wso = g0.w_second_order(w, A, [2, 3], 0.3)
    Wc = g0.w_cross(w, A, [0, 1], [2, 3], 0.3)
    assert np.linalg.norm(Wc - Wso) / np.linalg.norm(Wso) < 0.05       # F-A clean-limit anchor


def test_w_cross_flags_disagreement_when_stripping_flips():
    N = 4
    ref, _ = g0.nm2_reference(N)            # physical (N-2) GS -> full-rank pair bubble
    P = g0.pair_states(N, ref)
    ps = P @ g0.G_S
    pd = P @ g0.G_D
    A_r = ps / np.linalg.norm(ps)
    A_d = 0.05 * pd / np.linalg.norm(pd) + 1.0 * A_r       # full A_d s-dominated; stripped ~ d
    A = np.column_stack([A_r, A_d])
    w = np.array([-5.0, -2.0])
    _, chi0 = g0.pair_sandwich(g0.w_second_order(w, A, [1], 0.3), P)
    Mso, _ = g0.pair_sandwich(g0.w_second_order(w, A, [1], 0.3), P)
    Mcr, _ = g0.pair_sandwich(g0.w_cross(w, A, [0], [1], 0.3), P)
    assert not g0.symmetry_agrees(Mso, Mcr, chi0)          # cross-check CAN disagree (W-2)


def test_w_negative_semidefinite_below_onset(proj5):
    w, A = proj5
    s = g0.split_manifold(w, A)
    assert np.linalg.eigvalsh(g0.w_second_order(w, A, s["dark"], 0.5 * s["ret_top"])).max() < 1e-8


# --- Task 7: end-to-end planted-d-wave calibration --------------------------
def test_endtoend_planted_dwave():
    N = 4
    ref, _ = g0.nm2_reference(N)            # physical (N-2) GS -> full-rank pair bubble
    P = g0.pair_states(N, ref)
    pd = P @ g0.G_D
    A_d = np.sqrt(0.06) * pd / np.linalg.norm(pd)          # ret=0.06<0.1 -> split labels it dark
    MN = comb(8, N)
    Ar = np.zeros((MN, 2))
    Ar[1, 0] = 0.9
    Ar[2, 1] = 0.9                                          # ret=0.81>0.5 retained
    A = np.column_stack([Ar, A_d])
    w = np.array([-5.0, -4.8, -2.0])
    s = g0.split_manifold(w, A)
    assert s["dark"] == [2]
    z = 0.5 * s["ret_top"] if s["ret_top"] > 0 else 0.4
    Mmat, chi0 = g0.pair_sandwich(g0.w_second_order(w, A, s["dark"], z), P)
    c = g0.classify(Mmat, chi0)
    assert c["symmetry"] == "d" and c["min_eig_chi0"] > 0


# --- Task 8: driver ---------------------------------------------------------
def test_gate0_runs_and_verdicts(proj5):
    out = g0.gate0(5, n_z=11)
    assert out["verdict"] in {"POSITIVE", "NULL", "MARGINAL"}
    assert out["zgrid"][0] == 0.0 and out["zgrid"][-1] <= out["ret_top"] + 1e-12
    assert "verdict_identity" in out
