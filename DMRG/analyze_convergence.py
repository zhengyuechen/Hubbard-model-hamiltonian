"""Certify the ED-infeasible DMRG clusters (2x4, 3x3) the way 2x2/2x3 were certified by ED.

2x2 and 2x3 were validated by an *external* oracle: DMRG matched exact diagonalization to
~4e-13 (see summary.txt in the records dir). 2x4 (30M-state Hilbert space) and 3x3 (446M) have
no tractable ED, so they must be certified *internally* from the variational convergence curve:
the ground-state energy is a monotone-decreasing upper bound in the bond dimension M, so the tail
of E(M) bounds the remaining distance to the exact ground state.

For each cluster this script:
  1. checks variational monotonicity (E must be non-increasing in M, up to float noise),
  2. tabulates dE per M-doubling and the stage-to-stage ratio r,
  3. estimates the residual error to the exact GS as a geometric-tail sum -- the DMRG analog of
     the "diff vs ED" that 2x2/2x3 report,
  4. reports energy-per-hole for the cross-cluster trend.

Reads the convergence_*.csv records; writes an analysis table (csv/json) and two focused figures
into <records>/analysis/. Pure post-processing of saved data -- needs only numpy + matplotlib,
NOT block2 (this machine has no DMRG env).

Run: python DMRG/analyze_convergence.py
"""
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REC_DIR = HERE / "records" / "2026-06-29_132005"
OUT_DIR = REC_DIR / "analysis"

# n_holes per cluster (= n_Cu), for energy-per-hole; from the benchmark summary.
N_HOLES = {"2x2": 4, "2x3": 6, "2x4": 8, "3x3": 9, "4x4": 16}
ED_DIM = {"2x2": 1_820, "2x3": 230_230, "2x4": 30_260_340, "3x3": 445_891_810}
ED_DIFF = {"2x2": 4.06e-13, "2x3": 3.69e-13}   # external ED gate, from summary.txt
CONV_TOL = 1e-7                                  # the run's convergence threshold

# Clusters to certify here. 2x2/2x3 are shown as the ED-validated reference; 2x4/3x3 are the
# targets. 4x4 is excluded on purpose -- it did not converge, so the geometric extrapolation
# below is not valid for it (its tail shrinks only ~10x/doubling from a large dE).
TARGETS = ["2x2", "2x3", "2x4", "3x3"]


def load_convergence(label):
    """Read one convergence_<label>.csv into parallel arrays (M, energy) plus the stop reason."""
    rows = []
    with open(REC_DIR / f"convergence_{label}.csv") as f:
        for row in csv.DictReader(f):
            rows.append(row)
    Ms = np.array([int(r["M"]) for r in rows])
    Es = np.array([float(r["energy"]) for r in rows])
    stop = rows[-1]["stop"] or "schedule_end"
    return Ms, Es, stop


def estimate_residual(Es):
    """Estimate the residual energy to the exact ground state from the E(M) tail.

    The variational energy decreases monotonically in M; assume the per-stage decrements dE_k form
    a geometric sequence with ratio r (the observed behavior when DMRG is in its convergent regime).
    The remaining decrease past the last computed stage is then the geometric tail

        R = dE_last * r / (1 - r),

    and the exact GS is estimated at E_final - R. `r` is taken as the last observed consecutive
    ratio (representative of the tail); we also return the geometric mean of all ratios as a cross-
    check. Returns None if there are too few stages or the ratios are not contracting (r >= 1),
    i.e. the geometric assumption -- and therefore this certification -- does not hold.
    """
    dEs = np.abs(np.diff(Es))
    dEs = dEs[dEs > 0]                      # drop any float-noise zero decrements
    if len(dEs) < 2:
        return None
    ratios = dEs[1:] / dEs[:-1]
    r_tail = float(ratios[-1])
    if r_tail >= 1.0:                       # not contracting -> geometric tail diverges
        return None
    dE_last = float(dEs[-1])
    R = dE_last * r_tail / (1.0 - r_tail)
    return dict(
        dE_last=dE_last,
        r_tail=r_tail,
        r_geomean=float(np.exp(np.mean(np.log(ratios)))),
        residual=R,
        E_extrap=float(Es[-1] - R),
        ratios=[round(float(x), 5) for x in ratios],
    )


def monotonicity(Es):
    """Largest violation of variational monotonicity (max positive E_k - E_{k-1}); ~0 up to noise."""
    d = np.diff(Es)
    worst = float(d.max())                  # >0 means energy went UP at some stage
    return worst


def analyze():
    """Run the full certification and write table + figures. Returns the list of per-cluster dicts."""
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results = []
    for label in TARGETS:
        Ms, Es, stop = load_convergence(label)
        e_final = float(Es[-1])
        nh = N_HOLES[label]
        ed_validated = label in ED_DIFF
        res = estimate_residual(Es)
        results.append(dict(
            cluster=label, n_holes=nh, ed_dim=ED_DIM[label],
            ed_validated=ed_validated, ed_diff=ED_DIFF.get(label),
            M_max=int(Ms[-1]), n_stages=len(Ms), stop=stop,
            E_dmrg=e_final, E_per_hole=e_final / nh,
            mono_worst=monotonicity(Es),
            residual=(res["residual"] if res else None),
            E_extrap=(res["E_extrap"] if res else None),
            r_tail=(res["r_tail"] if res else None),
            r_geomean=(res["r_geomean"] if res else None),
            certified=bool(res and res["residual"] < CONV_TOL),
        ))

    _write_table(results)
    _plot_convergence(results)
    _plot_per_hole(results)
    return results


def _write_table(results):
    """Persist the per-cluster analysis as json + csv next to the source records."""
    (OUT_DIR / "convergence_analysis.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    with open(OUT_DIR / "convergence_analysis.csv", "w", newline="", encoding="utf-8") as f:
        wtr = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        wtr.writeheader()
        wtr.writerows(results)


def _plot_convergence(results):
    """dE-per-stage vs M on log axes: a straight downward line == geometric convergence."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.5, 5))
    for label in TARGETS:
        Ms, Es, _ = load_convergence(label)
        dEs = np.abs(np.diff(Es))
        mark = "o-" if label in ("2x4", "3x3") else "s--"
        ax.plot(Ms[1:], np.where(dEs > 0, dEs, np.nan), mark, label=label)
    ax.axhline(CONV_TOL, color="k", ls=":", lw=1, label=f"conv tol {CONV_TOL:g}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("bond dimension M"); ax.set_ylabel(r"$|\Delta E|$ per M-stage")
    ax.set_title("Internal convergence: energy decrement vs M")
    ax.legend(); ax.grid(alpha=0.3, which="both")
    fig.tight_layout(); fig.savefig(OUT_DIR / "convergence_dE_vs_M.png", dpi=140)
    plt.close(fig)


def _plot_per_hole(results):
    """Energy per hole vs cluster: the physical trend the certified energies feed."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.5, 5))
    labels = [r["cluster"] for r in results]
    eph = [r["E_per_hole"] for r in results]
    val = [r["ed_validated"] for r in results]
    x = np.arange(len(labels))
    ax.plot(x, eph, "-", color="0.5", zorder=1)
    ax.scatter([x[i] for i in range(len(x)) if val[i]], [eph[i] for i in range(len(x)) if val[i]],
               s=80, color="C0", label="ED-validated", zorder=2)
    ax.scatter([x[i] for i in range(len(x)) if not val[i]], [eph[i] for i in range(len(x)) if not val[i]],
               s=80, color="C1", marker="D", label="convergence-certified", zorder=2)
    for i, r in enumerate(results):
        ax.annotate(f"{r['E_per_hole']:.4f}", (x[i], eph[i]),
                    textcoords="offset points", xytext=(0, 8), ha="center", fontsize=9)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_xlabel("cluster"); ax.set_ylabel("E / hole")
    ax.set_title("Energy per hole across certified clusters")
    ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(OUT_DIR / "energy_per_hole.png", dpi=140)
    plt.close(fig)


def _report(results):
    """Print a human-readable certification report to stdout."""
    print("DMRG certification of ED-infeasible clusters (analog of the 2x2/2x3 ED gate)")
    print("=" * 92)
    hdr = f"{'cluster':7} {'E_DMRG':>12} {'E/hole':>9} {'Mmax':>5} {'stop':>12} " \
          f"{'monotonic':>10} {'residual':>10} {'certify':>8}  validation"
    print(hdr); print("-" * 92)
    for r in results:
        mono = "ok" if r["mono_worst"] <= 1e-10 else f"UP {r['mono_worst']:.1e}"
        resid = f"{r['residual']:.1e}" if r["residual"] is not None else "  --  "
        if r["ed_validated"]:
            val = f"ED gate, diff {r['ed_diff']:.1e}"
        else:
            val = f"conv, r={r['r_tail']:.3f} -> E_inf={r['E_extrap']:.8f}"
        cert = "YES" if r["certified"] else ("(ED)" if r["ed_validated"] else "no")
        print(f"{r['cluster']:7} {r['E_dmrg']:12.6f} {r['E_per_hole']:9.4f} {r['M_max']:5d} "
              f"{r['stop']:>12} {mono:>10} {resid:>10} {cert:>8}  {val}")
    print("-" * 92)
    print(f"figures + tables -> {OUT_DIR}")


if __name__ == "__main__":
    _report(analyze())
