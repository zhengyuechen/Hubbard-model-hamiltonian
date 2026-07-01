"""Correctness gates for the nickelate negative-Δ extension (cuo_downfold.nickelate)."""
from pathlib import Path

import numpy as np
import pytest

from cuo_downfold import nickelate
from cuo_downfold.models import clusters

FAILURE_MAP_NPZ = (
    Path(__file__).resolve().parents[1]
    / "results" / "2026-06-27_231854_failure-map-zsa-plane" / "failure_map.npz"
)


def test_build_cu4o12_negative_delta_hermitian_and_number_conserving():
    """The cluster builder is sign-agnostic: at Δ=-1.5 it stays Hermitian and number-conserving."""
    params = dict(eps_d=0.0, Delta=-1.5, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
    H, basis = clusters.build_cu4o12(2, params)   # N=2: small, fast
    A = H.toarray() if hasattr(H, "toarray") else np.asarray(H)
    np.testing.assert_allclose(A, A.T, atol=1e-12)
    assert all(bin(s).count("1") == 2 for s in basis)


def test_continuity_anchor_reproduces_failure_map():
    """Recomputing parent R1 at the anchor Δ via the new code path matches the failure-map run."""
    if not FAILURE_MAP_NPZ.exists():
        pytest.skip("failure-map reference run not present")
    ref = np.load(FAILURE_MAP_NPZ)
    deltas, uds, r1_parent = list(ref["deltas"]), list(ref["uds"]), ref["r1_parent"]
    row = uds.index(8.8)
    expected = np.array([r1_parent[row, deltas.index(3.6)], r1_parent[row, deltas.index(1.5)]])
    got = nickelate.r1_vs_delta(4, [3.6, 1.5], nickelate.BASE_HS)
    np.testing.assert_allclose(got, expected, atol=1e-3)


def test_deep_cut_anchor_matches_failure_map():
    """The deep cut at the HS anchor Δ=3.6 (parent) reproduces the failure-map cut (min-eig, R2)."""
    if not FAILURE_MAP_NPZ.exists():
        pytest.skip("failure-map reference run not present")
    ref = np.load(FAILURE_MAP_NPZ)
    cut_parent = ref["cut_parent"]              # rows: (delta, n_retained, min_eig, R2)
    ref_row = cut_parent[np.argmin(np.abs(cut_parent[:, 0] - 3.6))]
    got = nickelate.deep_cut_vs_delta(4, [3.6], nickelate.BASE_HS)[0]
    assert got[0] == 3.6
    np.testing.assert_allclose(got[2], ref_row[2], atol=5e-3)   # min-eig(M)
    np.testing.assert_allclose(got[3], ref_row[3], atol=5e-3)   # R2


def test_run_writes_outputs(tmp_path):
    """run() on a 1-point negative grid writes results.txt + nickelate.npz and returns the data."""
    data = nickelate.run(neg_deltas=[-1.0], cut_deltas=[-1.0], robust_deltas=[], out_dir=tmp_path)
    assert (tmp_path / "results.txt").exists()
    assert (tmp_path / "nickelate.npz").exists()
    assert "r1_parent_neg" in data and "r1_doped_neg" in data
    assert len(data["neg_deltas"]) == 1


def test_figure_renders(tmp_path):
    """figure() writes a PNG from synthetic arrays without invoking any eigensolver."""
    pytest.importorskip("matplotlib")
    n = 4
    data = {
        "anchored_deltas": [3.6, 1.5, 0.0, -1.0],
        "r1_parent_neg": np.linspace(0.02, 0.6, n),
        "r1_doped_neg": np.linspace(0.2, 0.9, n),
        "pos_deltas": [1.0, 3.6, 7.0],
        "pos_r1_parent": np.array([0.05, 0.02, 0.0]),
        "pos_r1_doped": np.array([0.3, 0.2, 0.05]),
    }
    out = tmp_path / "fig.png"
    nickelate.figure(data, out)
    assert out.exists() and out.stat().st_size > 0


def test_material_flags_are_effective_delta():
    """The flags carry the frozen effective-Δ values; NdNiO3 is the negative anchor."""
    flags = dict((label, ed) for label, ed, _role in nickelate.material_flags())
    assert flags["NdNiO₃"] < 0
    assert flags["NdNiO₂"] >= 4.0
    assert 3.0 <= flags["La₃Ni₂O₇"] <= 4.0
