# Nickelate negative-Δ extension — Implementation Plan

> **SUPERSEDED (2026-06-28)** by the Path-2 work (see
> [honest-harness-calibration-preregistration](../2026-06-28-honest-harness-calibration-preregistration.md)).
> The implemented `src/cuo_downfold/nickelate.py` + `tests/test_nickelate.py` from this plan are retained,
> but the plan's scientific design was invalidated by adversarial review (tautological measurable arm;
> operator arm not implementable as "reused gates"; conditioning arbiters discarded). Do not execute
> `cuo_downfold.nickelate.main` as a headline result. Kept for the record.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans (inline, this session) to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Extend the one-band failure map's Δ-axis through zero into negative charge-transfer (the nickelate regime) with the unchanged pipeline, to test whether the gates that stayed silent for cuprates fire at negative Δ.

**Architecture:** A single new driver module `src/cuo_downfold/nickelate.py` that *reuses* the audited failure-map and Phase-2 machinery (`zr_wannier`, `spin_lift`, `occ_array`, `active_dets`, `gs_retained`, `project_at`, `op4`, `chi_block`, `decompose`, `OPS`, `build_cu4o12`) and only supplies a negative-Δ grid, a fixed-U_d 1-D sweep, the robustness param block, a continuity-anchor consistency check, and a dual-axis figure. No builder and no gate is modified.

**Tech Stack:** Python, NumPy, SciPy sparse Lanczos (`eigsh`), matplotlib (figure only, guarded). pytest for the correctness gates.

## Global Constraints

- **Frozen spec:** `docs/2026-06-28-nickelate-negative-delta-preregistration.md`. The protocol (metrics, grid, gates, decision reads) is frozen — implement it verbatim; do not retune thresholds.
- **Only `params["Delta"]` (and the grid bounds / robustness param block) changes.** No edit to any builder (`build_cu4o12`) or any gate (`zr_wannier`, `chi_block`, `decompose`, `op4`). If a task seems to need editing one, stop — the plan is wrong.
- **Inherited definitions (verbatim):** R1 = 1 − retained weight of the degeneracy-averaged exact ground manifold in the rebuilt 4-site ZR space; min-eig(M) = conditioning of the projected states; R2 = weight of `H_eff` outside the named extended-Hubbard dictionary `OPS`; sub-manifold = retained > 0.5.
- **Sectors:** N=4 (parent), N=5 (one doped hole). 32 spin-orbitals.
- **Centerpiece grid (frozen):** new negative `Δ ∈ [0.5, 0.0, −0.5, −1.0, −1.5, −2.0]` at HS `U_d=8.8`; continuity anchors `Δ ∈ [3.6, 1.5]` recomputed; deep cut (min-eig, R2) at `Δ ∈ [0.0, −0.5, −1.0, −1.5, −2.0, 3.6]`. Held: `t_pd=1.3, U_p=6.0, V_pd=1.2, eps_d=0`.
- **Robustness variant (frozen):** `U_d=7.0, U_p=5.0, V_pd=1.2`, `t_pd` held at 1.3, `Δ ∈ [0.0, −1.0, −2.0]`, R1 + deep cut.
- **Reused positive-Δ data (not recomputed):** the 2026-06-27 failure-map run `results/2026-06-27_231854_failure-map-zsa-plane/failure_map.npz` (keys: `deltas, uds, r1_parent, r1_doped, cut_parent, cut_doped`). U_d=8.8 is row index 6; Δ=3.6 is col index 5; Δ=1.5 is col index 1.
- **No git in this project.** CLAUDE.md: never commit unless asked. Replace the usual "commit" step with a run-checkpoint; do not run `git`.
- **Results layout:** one immutable folder `results/<YYYY-MM-DD>_<HHMMSS>_nickelate-negative-delta/` holding `results.txt`, `nickelate.npz`, `nickelate_axis.png`.
- **Run in this session** (Mac, base anaconda3 python; `python -m pytest` uses `conftest.py`; module runs via `PYTHONPATH=src python -m cuo_downfold.nickelate`).

---

## File structure

| File | Responsibility |
|---|---|
| `src/cuo_downfold/nickelate.py` | New driver: constants, `r1_vs_delta`, `deep_cut_vs_delta`, `material_flags`, `figure`, `run`, `main`. Imports all machinery; defines no new physics. |
| `tests/test_nickelate.py` | Correctness gates: negative-Δ Hermiticity/number-conservation; continuity-anchor reproduction; deep-cut anchor sanity; `run()` writes outputs; `figure()` renders. |
| `docs/2026-06-28-nickelate-negative-delta-findings.md` | (Task 5) the dated findings doc interpreting the run under the frozen decision reads. |
| `README.md` | (Task 5) add the findings doc to the index. |

---

### Task 1: Core R1 sweep + negative-Δ correctness gate

**Files:**
- Create: `src/cuo_downfold/nickelate.py`
- Test: `tests/test_nickelate.py`

**Interfaces:**
- Consumes: `cuo_downfold.phase2_hunt.zr_wannier(params)->(W, _)`, `spin_lift(W)->Wspin`; `cuo_downfold.failure_map.occ_array(N)->ndarray`, `active_dets(N, Wspin, occ)->D`, `gs_retained(H, D, k=6)->float`; `cuo_downfold.models.clusters.build_cu4o12(N, params)->(H, basis)`.
- Produces: `BASE_HS`, `NEG_DELTAS`, `ANCHOR_DELTAS`, `ROBUST`, `ROBUST_DELTAS` (module constants); `r1_vs_delta(N, deltas, base)->np.ndarray` (R1 per delta, ZR space rebuilt at each delta, U_d/U_p taken from `base`).

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_nickelate.py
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
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cd <project> && python -m pytest tests/test_nickelate.py -q`
Expected: FAIL at import — `ModuleNotFoundError: No module named 'cuo_downfold.nickelate'`.

- [ ] **Step 3: Write the minimal implementation**

```python
# src/cuo_downfold/nickelate.py
#!/usr/bin/env python3
"""Direction 3 / Phase A — extend the one-band failure-map Δ-axis into negative charge-transfer.

Reuses the audited failure-map + Phase-2 machinery unchanged; supplies only the negative-Δ grid,
the fixed-U_d 1-D sweep, the robustness param block, the continuity-anchor check, and a dual-axis
figure. Frozen protocol: docs/2026-06-28-nickelate-negative-delta-preregistration.md.

Run: PYTHONPATH=src python -m cuo_downfold.nickelate
"""
import numpy as np

from cuo_downfold.failure_map import occ_array, active_dets, gs_retained, project_at
from cuo_downfold.phase2_hunt import zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import op4, chi_block, decompose, OPS
from cuo_downfold.models import clusters

BASE_HS = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
NEG_DELTAS = [0.5, 0.0, -0.5, -1.0, -1.5, -2.0]
ANCHOR_DELTAS = [3.6, 1.5]
CUT_DELTAS = [3.6, 0.0, -0.5, -1.0, -1.5, -2.0]
ROBUST = dict(eps_d=0.0, t_pd=1.3, U_d=7.0, U_p=5.0, V_pd=1.2)
ROBUST_DELTAS = [0.0, -1.0, -2.0]


def r1_vs_delta(N, deltas, base):
    """R1 vs Δ at fixed U_d/U_p (taken from `base`); ZR space rebuilt at each Δ."""
    occ = occ_array(N)
    out = np.empty(len(deltas))
    for i, delta in enumerate(deltas):
        params = {**base, "Delta": delta}
        W, _ = zr_wannier(params)
        D = active_dets(N, spin_lift(W), occ)
        H, _ = clusters.build_cu4o12(N, params)
        out[i] = 1.0 - gs_retained(H, D)
    return out
```

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cd <project> && python -m pytest tests/test_nickelate.py -q`
Expected: both PASS. (`test_continuity_anchor` runs two N=4 Lanczos solves — a few seconds.)

- [ ] **Step 5: Run-checkpoint** (no git; pause for review of Task 1)

---

### Task 2: Deep cut (conditioning min-eig + R2) and the robustness variant

**Files:**
- Modify: `src/cuo_downfold/nickelate.py`
- Test: `tests/test_nickelate.py`

**Interfaces:**
- Consumes: `cuo_downfold.failure_map.project_at(N, Wspin, params)->(w, A)`; `cuo_downfold.phase2_decompose.op4(N, k)`, `chi_block(w, A, sel)->(C, Em, meig)`, `decompose(C, Em, opmats)->(_, r2, _, _, _)`, `OPS`.
- Produces: `deep_cut_vs_delta(N, deltas, base)->list[tuple[float, int, float, float]]` as `(delta, n_retained, min_eig_M, R2)`.

- [ ] **Step 1: Write the failing test**

```python
# add to tests/test_nickelate.py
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
```

- [ ] **Step 2: Run to verify it fails**

Run: `cd <project> && python -m pytest tests/test_nickelate.py::test_deep_cut_anchor_matches_failure_map -q`
Expected: FAIL — `AttributeError: module 'cuo_downfold.nickelate' has no attribute 'deep_cut_vs_delta'`.

- [ ] **Step 3: Implement `deep_cut_vs_delta`**

```python
# add to src/cuo_downfold/nickelate.py
def deep_cut_vs_delta(N, deltas, base):
    """min-eig(M) and R2 along Δ on the retained (>0.5) sub-manifold; gates reused unchanged."""
    opmats = {k: op4(N, k) for k in OPS}        # one-band operators are parameter-independent
    rows = []
    for delta in deltas:
        params = {**base, "Delta": delta}
        W, _ = zr_wannier(params)
        w, A = project_at(N, spin_lift(W), params)
        ret = np.sum(A ** 2, axis=0)
        sel = [j for j in range(len(w)) if ret[j] > 0.5]
        if len(sel) < 2:
            rows.append((delta, len(sel), float("nan"), float("nan")))
            continue
        C, Em, meig = chi_block(w, A, sel)
        _, r2, _, _, _ = decompose(C, Em, opmats)
        rows.append((delta, len(sel), meig, r2))
    return rows
```

- [ ] **Step 4: Run to verify it passes**

Run: `cd <project> && python -m pytest tests/test_nickelate.py::test_deep_cut_anchor_matches_failure_map -q`
Expected: PASS (one N=4 deep-cut at Δ=3.6, ~seconds).

- [ ] **Step 5: Run-checkpoint** (no git; pause for review of Task 2)

---

### Task 3: Run harness — assemble the frozen grid and write results

**Files:**
- Modify: `src/cuo_downfold/nickelate.py`
- Test: `tests/test_nickelate.py`

**Interfaces:**
- Consumes: `r1_vs_delta`, `deep_cut_vs_delta`, the module constants; `numpy.savez`.
- Produces: `run(neg_deltas=NEG_DELTAS, cut_deltas=CUT_DELTAS, out_dir=None)->dict` (computes parent+doped R1 over `ANCHOR_DELTAS + neg_deltas` at HS, the robustness R1 over `ROBUST_DELTAS`, parent+doped deep cuts over `cut_deltas`, loads the positive-Δ side from the failure-map npz when present; writes `results.txt` + `nickelate.npz` into `out_dir`; returns the assembled dict). `main()` calls `run()` with the frozen grid into a timestamped results folder.

- [ ] **Step 1: Write the failing test**

```python
# add to tests/test_nickelate.py
def test_run_writes_outputs(tmp_path):
    """run() on a 1-point negative grid writes results.txt + nickelate.npz and returns the data."""
    data = nickelate.run(neg_deltas=[-1.0], cut_deltas=[-1.0], out_dir=tmp_path)
    assert (tmp_path / "results.txt").exists()
    assert (tmp_path / "nickelate.npz").exists()
    assert "r1_parent_neg" in data and "r1_doped_neg" in data
    assert len(data["neg_deltas"]) == 1
```

- [ ] **Step 2: Run to verify it fails**

Run: `cd <project> && python -m pytest tests/test_nickelate.py::test_run_writes_outputs -q`
Expected: FAIL — `AttributeError: ... has no attribute 'run'`.

- [ ] **Step 3: Implement `run` and `main`**

```python
# add to src/cuo_downfold/nickelate.py
from datetime import datetime
from pathlib import Path


def _load_positive_side():
    """Reused positive-Δ R1 at U_d=8.8 from the 2026-06-27 failure-map run, or None if absent."""
    p = (Path(__file__).resolve().parents[2] / "results"
         / "2026-06-27_231854_failure-map-zsa-plane" / "failure_map.npz")
    if not p.exists():
        return None
    ref = np.load(p)
    deltas, uds = list(ref["deltas"]), list(ref["uds"])
    row = uds.index(8.8)
    return {"deltas": deltas, "r1_parent": ref["r1_parent"][row], "r1_doped": ref["r1_doped"][row]}


def run(neg_deltas=NEG_DELTAS, cut_deltas=CUT_DELTAS, out_dir=None):
    """Execute the frozen nickelate grid; write results.txt + nickelate.npz; return the data dict."""
    anchored = ANCHOR_DELTAS + list(neg_deltas)
    data = {
        "neg_deltas": list(neg_deltas),
        "anchored_deltas": anchored,
        "r1_parent_neg": r1_vs_delta(4, anchored, BASE_HS),
        "r1_doped_neg": r1_vs_delta(5, anchored, BASE_HS),
        "cut_parent": np.array(deep_cut_vs_delta(4, cut_deltas, BASE_HS)),
        "cut_doped": np.array(deep_cut_vs_delta(5, cut_deltas, BASE_HS)),
        "robust_deltas": ROBUST_DELTAS,
        "r1_parent_robust": r1_vs_delta(4, ROBUST_DELTAS, ROBUST),
        "r1_doped_robust": r1_vs_delta(5, ROBUST_DELTAS, ROBUST),
        "cut_doped_robust": np.array(deep_cut_vs_delta(5, ROBUST_DELTAS, ROBUST)),
    }
    pos = _load_positive_side()
    if pos is not None:
        data["pos_deltas"] = pos["deltas"]
        data["pos_r1_parent"] = pos["r1_parent"]
        data["pos_r1_doped"] = pos["r1_doped"]

    lines = ["DIRECTION 3 / PHASE A — nickelate negative-Δ extension (frozen pre-reg 2026-06-28)",
             "=" * 78,
             "R1 = 1 - retained weight of exact GS in the rebuilt 4-site ZR one-band space.",
             f"HS base, U_d=8.8.  Δ (anchors + negative) = {anchored}", "",
             "R1 vs Δ (HS, U_d=8.8):", f"  {'Δ':>6} {'parent':>8} {'doped':>8}"]
    for i, d in enumerate(anchored):
        lines.append(f"  {d:6.2f} {data['r1_parent_neg'][i]:8.3f} {data['r1_doped_neg'][i]:8.3f}")
    lines += ["", "Deep cut (Δ, #retained, min-eig(M), R2%):"]
    for name, cut in (("parent", data["cut_parent"]), ("doped", data["cut_doped"])):
        lines.append(f"  {name}:")
        for d, ns, me, r2 in cut:
            lines.append(f"    Δ={d:6.2f}  retained={int(ns):2d}  min-eig(M)={me:6.3f}  R2={r2*100:6.2f}%")
    lines += ["", "Robustness variant (U_d=7, U_p=5):", f"  {'Δ':>6} {'parent':>8} {'doped':>8}"]
    for i, d in enumerate(ROBUST_DELTAS):
        lines.append(f"  {d:6.2f} {data['r1_parent_robust'][i]:8.3f} {data['r1_doped_robust'][i]:8.3f}")
    text = "\n".join(lines)

    if out_dir is not None:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "results.txt").write_text(text, encoding="utf-8")
        np.savez(out / "nickelate.npz", **{k: np.asarray(v) for k, v in data.items()
                                           if not isinstance(v, list) or k.endswith("deltas")})
    data["_text"] = text
    return data


def main():
    """Run the frozen grid into a timestamped results folder and render the figure."""
    stamp = datetime.now().strftime("%Y-%m-%d_%H%M%S")
    out = Path(__file__).resolve().parents[2] / "results" / f"{stamp}_nickelate-negative-delta"
    data = run(out_dir=out)
    print(data["_text"])
    try:
        figure(data, out / "nickelate_axis.png")
    except Exception as exc:                      # plotting is best-effort; results.txt/npz are the record
        print(f"[warn] figure skipped: {exc}")
    print(f"\n[saved] {out}")
    return data


if __name__ == "__main__":
    main()
```

- [ ] **Step 4: Run to verify it passes**

Run: `cd <project> && python -m pytest tests/test_nickelate.py::test_run_writes_outputs -q`
Expected: PASS (one negative-Δ point, parent+doped R1 + deep cut + robustness — ~1–2 min on N=5).
Note: `figure` is referenced by `main` but defined in Task 4; the test calls `run` (not `main`), so it passes now.

- [ ] **Step 5: Run-checkpoint** (no git; pause for review of Task 3)

---

### Task 4: Dual-axis figure (bare-Δ R1 curve + effective-Δ material flags)

**Files:**
- Modify: `src/cuo_downfold/nickelate.py`
- Test: `tests/test_nickelate.py`

**Interfaces:**
- Consumes: the `data` dict from `run`.
- Produces: `material_flags()->list[tuple[str, float, str]]` as `(label, effective_delta, role)`; `figure(data, path)->None` writing a PNG. Material flags are drawn on a **separate effective-Δ annotation track**, explicitly labeled "effective Δ (proxy)", never as points on the bare-Δ model curve.

- [ ] **Step 1: Write the failing test**

```python
# add to tests/test_nickelate.py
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
```

- [ ] **Step 2: Run to verify it fails**

Run: `cd <project> && python -m pytest tests/test_nickelate.py::test_figure_renders tests/test_nickelate.py::test_material_flags_are_effective_delta -q`
Expected: FAIL — `AttributeError: ... has no attribute 'figure'` / `material_flags`.

- [ ] **Step 3: Implement `material_flags` and `figure`**

```python
# add to src/cuo_downfold/nickelate.py
def material_flags():
    """Frozen effective-Δ material annotations (sign robust, magnitude soft ≈±1 eV)."""
    return [
        ("NdNiO₃", -1.0, "negative-CT anchor"),
        ("La₃Ni₂O₇", 3.5, "small-positive"),
        ("NdNiO₂", 4.0, "Mott-Hubbard anti-anchor"),
    ]


def figure(data, path):
    """R1 vs bare Δ (parent+doped, positive reused + negative new) with a separate effective-Δ track."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9, 5))
    # validity bands (inherited thresholds)
    for lo, hi, c in ((0.0, 0.1, "#e8f5e9"), (0.1, 0.3, "#fffde7"),
                      (0.3, 0.5, "#fff3e0"), (0.5, 1.0, "#ffebee")):
        ax.axhspan(lo, hi, color=c, zorder=0)
    ax.axhline(0.5, color="#c62828", lw=1, ls="--", zorder=1, label="one-band inadequate (R1=0.5)")

    nd = data["anchored_deltas"]
    ax.plot(nd, data["r1_parent_neg"], "o-", color="#1565c0", label="parent N=4 (this run)")
    ax.plot(nd, data["r1_doped_neg"], "s-", color="#ad1457", label="doped N=5 (this run)")
    if "pos_deltas" in data:
        ax.plot(data["pos_deltas"], data["pos_r1_parent"], "o:", color="#1565c0", alpha=0.5,
                label="parent (failure-map, reused)")
        ax.plot(data["pos_deltas"], data["pos_r1_doped"], "s:", color="#ad1457", alpha=0.5,
                label="doped (failure-map, reused)")
    ax.axvline(0.0, color="gray", lw=0.8, ls=":")
    ax.set_xlabel(r"bare model $\Delta$ (eV)")
    ax.set_ylabel("R1 = 1 − one-band retention")
    ax.set_ylim(0, 1)
    ax.invert_xaxis()                            # negative-Δ (nickelate) on the right
    ax.legend(fontsize=8, loc="upper left")

    # separate effective-Δ material track along the top (NOT bare-Δ model points)
    top = ax.secondary_xaxis("top")
    flags = material_flags()
    top.set_xticks([ed for _l, ed, _r in flags])
    top.set_xticklabels([f"{l}\n(~{ed:+.0f})" for l, ed, _r in flags], fontsize=7)
    top.set_xlabel("material effective Δ (proxy — NOT bare model Δ)", fontsize=8)
    for _l, ed, _r in flags:
        ax.axvline(ed, color="#6a1b9a", lw=1, ls="-.", alpha=0.5, zorder=1)

    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
```

- [ ] **Step 4: Run to verify it passes**

Run: `cd <project> && python -m pytest tests/test_nickelate.py -q`
Expected: all tests PASS.

- [ ] **Step 5: Run-checkpoint** (no git; pause for review of Task 4)

---

### Task 5: Execute the full run and write the dated findings

**Files:**
- Run: `src/cuo_downfold/nickelate.py` (full frozen grid)
- Create: `docs/2026-06-28-nickelate-negative-delta-findings.md`
- Modify: `README.md` (documentation index)

- [ ] **Step 1: Execute the full frozen run in this session**

Run: `cd <project> && PYTHONPATH=src python -m cuo_downfold.nickelate`
Expected: prints the R1-vs-Δ table, the deep cut, and the robustness block; writes `results/<stamp>_nickelate-negative-delta/` with `results.txt`, `nickelate.npz`, `nickelate_axis.png`. Estimated few minutes (dominated by N=5, C(32,5)=201376, Lanczos).

- [ ] **Step 2: Verify the continuity anchors reproduced**

Confirm in `results.txt` that parent/doped R1 at Δ=3.6 and 1.5 match the failure-map values (parent ≈0.0–0.06, doped ≈0.2 at Δ=3.6). If they do not, STOP — it is a code-path regression, not physics (per the frozen prediction 1); do not interpret the negative-Δ points.

- [ ] **Step 3: Apply the frozen decision reads honestly**

Read off, per the pre-registration §"Decision reads":
- **WIN** if R1 crosses 0.5 (genuine — only where min-eig(M) is healthy) and/or a determined operator outside `OPS` survives the gates.
- **NULL** (weakened) if R1 never crosses 0.5 down to Δ=−2 and no operator survives → routes to Phase B (does NOT claim one-band robustness).
- **MARGINAL** if the crossover sits on a singular manifold (min-eig(M)≈0) → inconclusive; do not read operators.

- [ ] **Step 4: Write the findings doc**

Create `docs/2026-06-28-nickelate-negative-delta-findings.md` (project convention: dated narrative; link the immutable `results/<stamp>_nickelate-negative-delta/` folder). State the verdict (WIN/NULL/MARGINAL) verbatim against the frozen reads, the crossover Δ if any, the conditioning status at the crossover, the robustness-variant agreement, and the bare-vs-effective-Δ caveat. Carry the §Caveats forward.

- [ ] **Step 5: Update the README index**

Add one row to the README "Documentation index" table linking `docs/2026-06-28-nickelate-negative-delta-findings.md` with a one-line verdict. Run-checkpoint.

---

## Self-Review

**1. Spec coverage** (against `docs/2026-06-28-nickelate-negative-delta-preregistration.md`):
- Centerpiece negative grid at HS, U_d=8.8 → Task 1/3 (`NEG_DELTAS`, `r1_vs_delta`, `run`). ✓
- Continuity anchors recomputed & checked → Task 1 test + Task 5 Step 2. ✓
- Deep cut (min-eig, R2) at negative points + anchor → Task 2/3 (`deep_cut_vs_delta`, `CUT_DELTAS`). ✓
- Robustness variant (U_d=7, U_p=5) → Task 3 (`ROBUST`, `ROBUST_DELTAS`). ✓
- Reused positive-Δ side, not recomputed → Task 3 (`_load_positive_side`). ✓
- Material flags by effective Δ on a separate track → Task 4 (`material_flags`, `figure` secondary axis). ✓
- Gates reused unchanged (identifiability via projection, conditioning, R2) → reused imports, no gate edited. ✓
- Decision reads (WIN/NULL→Phase B/MARGINAL) applied → Task 5 Step 3. ✓

**2. Placeholder scan:** no TBD/TODO; every code step shows complete code; every run step gives the exact command and expected output. ✓

**3. Type consistency:** `r1_vs_delta(N, deltas, base)->ndarray`, `deep_cut_vs_delta(N, deltas, base)->list[tuple]`, `run(...)->dict` with keys used by `figure`, `material_flags()->list[tuple[str,float,str]]` — names and shapes consistent across tasks and matched to the reused `failure_map`/`phase2_decompose` signatures verified in source. ✓

**Note on commits:** the writing-plans template's commit steps are intentionally replaced by run-checkpoints — this project has no git and commits only on request (CLAUDE.md).
