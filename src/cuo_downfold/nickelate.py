#!/usr/bin/env python3
"""Direction 3 / Phase A — extend the one-band failure-map Δ-axis into negative charge-transfer.

Reuses the audited failure-map + Phase-2 machinery unchanged; supplies only the negative-Δ grid,
the fixed-U_d 1-D sweep, the robustness param block, the continuity-anchor check, and a dual-axis
figure. Frozen protocol: docs/2026-06-28-nickelate-negative-delta-preregistration.md.

Run: PYTHONPATH=src python -m cuo_downfold.nickelate
"""
from datetime import datetime
from pathlib import Path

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


def run(neg_deltas=NEG_DELTAS, cut_deltas=CUT_DELTAS, robust_deltas=ROBUST_DELTAS, out_dir=None):
    """Execute the frozen nickelate grid; write results.txt + nickelate.npz; return the data dict."""
    anchored = ANCHOR_DELTAS + list(neg_deltas)
    data = {
        "neg_deltas": list(neg_deltas),
        "anchored_deltas": anchored,
        "r1_parent_neg": r1_vs_delta(4, anchored, BASE_HS),
        "r1_doped_neg": r1_vs_delta(5, anchored, BASE_HS),
        "cut_parent": np.array(deep_cut_vs_delta(4, cut_deltas, BASE_HS)),
        "cut_doped": np.array(deep_cut_vs_delta(5, cut_deltas, BASE_HS)),
        "robust_deltas": list(robust_deltas),
    }
    if robust_deltas:
        data["r1_parent_robust"] = r1_vs_delta(4, robust_deltas, ROBUST)
        data["r1_doped_robust"] = r1_vs_delta(5, robust_deltas, ROBUST)
        data["cut_doped_robust"] = np.array(deep_cut_vs_delta(5, robust_deltas, ROBUST))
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
    if robust_deltas:
        lines += ["", "Robustness variant (U_d=7, U_p=5):", f"  {'Δ':>6} {'parent':>8} {'doped':>8}"]
        for i, d in enumerate(robust_deltas):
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
