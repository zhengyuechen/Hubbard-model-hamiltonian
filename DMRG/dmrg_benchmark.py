"""DMRG benchmark on Emery Cu-O clusters up to 2D (2x2..2x4, 3x3, 4x4) — tuned + fully recorded.

Speed levers vs the first validation run: multithreaded (n_threads=16), Fiedler orbital reordering,
and a STAGED bond-dimension schedule with early-stop (converge / time-budget). 3x3 and 4x4 are WIDE
2D, where DMRG's bond dimension grows fast, so their energies are variational UPPER BOUNDS — the
convergence curve (E vs M) shows how close to exact they are. 2x2/2x3 keep the ED gate, which also
re-validates that multithreading + reordering did not corrupt the result.

Records (under records/<timestamp>/): per-cluster convergence CSVs (M, energy, sweep_time, discarded),
a master summary (txt/csv/json), metadata (threads/schedule/params/platform), and plots
(E-vs-M convergence, wall-time vs system size). Saved incrementally so a killed 4x4 keeps the rest.

Run: PYTHONPATH=<repo>/src KMP_DUPLICATE_LIB_OK=TRUE python DMRG/dmrg_benchmark.py
"""
import csv
import datetime
import json
import os
import platform
import time
from math import comb
from pathlib import Path

import numpy as np

PARAMS = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
_DISP = [(1, 0), (-1, 0), (0, 1), (0, -1)]
HERE = Path(__file__).resolve().parent
NTHREADS = min(16, os.cpu_count() or 4)
M_STAGES = [250, 500, 1000, 2000, 4000]
SWEEPS_PER_STAGE = 6
CONV_TOL = 1e-7
TIME_BUDGET = {"3x3": 1800.0, "4x4": 3600.0}      # seconds; default below
DEFAULT_BUDGET = 600.0
ED_MAX_DIM = 1_000_000


def _pd_sign(dx, dy):
    return (1 if dx > 0 else -1) if dy == 0 else -(1 if dy > 0 else -1)


def cu_grid_positions(nx, ny, a=2):
    return [(a * ix, a * iy) for iy in range(ny) for ix in range(nx)]


def emery_integrals(cu_pos, bridging_only=True, params=PARAMS):
    nc = len(cu_pos)
    o_nb = {}
    for c, (cx, cy) in enumerate(cu_pos):
        for dx, dy in _DISP:
            o_nb.setdefault((cx + dx, cy + dy), []).append((c, _pd_sign(dx, dy)))
    o_list = sorted(o for o, nb in o_nb.items() if (len(nb) >= 2 or not bridging_only))
    o_index = {o: nc + i for i, o in enumerate(o_list)}
    norb = nc + len(o_list)
    eps = [params["eps_d"]] * nc + [params["Delta"]] * len(o_list)
    h1e = np.zeros((norb, norb))
    g2e = np.zeros((norb, norb, norb, norb))
    for p in range(norb):
        h1e[p, p] = eps[p]
        g2e[p, p, p, p] = params["U_d"] if p < nc else params["U_p"]
    for o in o_list:
        oi = o_index[o]
        for (c, s) in o_nb[o]:
            t = s * params["t_pd"]
            h1e[c, oi] += t; h1e[oi, c] += t
            g2e[c, c, oi, oi] += params["V_pd"]; g2e[oi, oi, c, c] += params["V_pd"]
    return h1e, g2e, norb, nc


def ed_energy(cu_pos, bridging_only=True):
    from scipy.sparse.linalg import eigsh
    from cuo_downfold.models.clusters_multi import build_cu_grid
    nc = len(cu_pos)
    H, _, _ = build_cu_grid(cu_pos, nc, PARAMS, bridging_only=bridging_only)
    w = eigsh(H, k=1, which="SA", maxiter=80000, tol=1e-10, ncv=min(40, H.shape[0] - 1))[0]
    return float(w[0])


def run_dmrg_staged(h1e, g2e, norb, n_elec, spin, budget, scratch):
    """Staged DMRG with reordering; returns (convergence_records, meta)."""
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes
    driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SZ, n_threads=NTHREADS)
    driver.initialize_system(n_sites=norb, n_elec=n_elec, spin=spin)
    reordered = False
    try:
        order = np.asarray(driver.orbital_reordering(h1e, g2e))
        h1e = h1e[np.ix_(order, order)]
        g2e = g2e[np.ix_(order, order, order, order)]
        reordered = True
    except Exception as exc:
        order = None
        print(f"    [reorder skipped: {exc}]", flush=True)
    mpo = driver.get_qc_mpo(h1e=h1e, g2e=g2e, ecore=0.0, iprint=0)
    ket = driver.get_random_mps(tag="KET", bond_dim=M_STAGES[0], nroots=1)
    conv, prev, t_start = [], None, time.time()
    for k, M in enumerate(M_STAGES):
        noise0 = max(1e-4 / (10 ** k), 0.0)
        noises = [noise0] * (SWEEPS_PER_STAGE // 2) + [0.0] * (SWEEPS_PER_STAGE - SWEEPS_PER_STAGE // 2)
        t0 = time.time()
        e = driver.dmrg(mpo, ket, n_sweeps=SWEEPS_PER_STAGE, bond_dims=[M] * SWEEPS_PER_STAGE,
                        noises=noises, thrds=[1e-11] * SWEEPS_PER_STAGE, iprint=0)
        dt = time.time() - t0
        dw = None
        try:
            dw = float(driver.get_dmrg_results()[-1])
        except Exception:
            pass
        rec = dict(M=M, energy=float(e), sweep_time_s=round(dt, 2), discarded=dw)
        de = None if prev is None else abs(e - prev)
        rec["dE_from_prev"] = None if de is None else float(de)
        conv.append(rec)
        print(f"    M={M:>5}  E={e:.8f}  dE={('%.2e' % de) if de is not None else '  --  '}  "
              f"({dt:.1f}s)", flush=True)
        if de is not None and de < CONV_TOL:
            rec["stop"] = "converged"; break
        if time.time() - t_start > budget:
            rec["stop"] = "time_budget"; break
        prev = e
    return conv, dict(reordered=reordered, n_threads=NTHREADS, total_time_s=round(time.time() - t_start, 1))


def main():
    stamp = datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S")
    rec_dir = HERE / "records" / stamp
    rec_dir.mkdir(parents=True, exist_ok=True)
    clusters = [("2x2", 2, 2), ("2x3", 3, 2), ("2x4", 4, 2), ("3x3", 3, 3), ("4x4", 4, 4)]
    meta = dict(timestamp=stamp, n_threads=NTHREADS, M_stages=M_STAGES, sweeps_per_stage=SWEEPS_PER_STAGE,
                conv_tol=CONV_TOL, params=PARAMS, platform=platform.platform(),
                python=platform.python_version(), bridging_oxygen=True, filling="parent (1 hole/Cu), Sz=min")
    try:
        import block2
        meta["block2_version"] = getattr(block2, "__version__", "unknown")
    except Exception:
        pass
    (rec_dir / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    summary = []
    print(f"DMRG BENCHMARK — Emery Cu-O, bridging-O, parent filling, {NTHREADS} threads\n"
          f"records -> {rec_dir}\n" + "=" * 88, flush=True)
    for label, nx, ny in clusters:
        cu_pos = cu_grid_positions(nx, ny)
        h1e, g2e, norb, nc = emery_integrals(cu_pos)
        n_elec = nc
        spin = nc % 2
        ed_dim = comb(2 * norb, n_elec)
        budget = TIME_BUDGET.get(label, DEFAULT_BUDGET)
        print(f"\n### {label}: Cu{nc}O{norb-nc}  {norb} orb / {2*norb} spin-orb  "
              f"n_holes={n_elec} (2Sz={spin})  ED_dim={ed_dim:,}  budget={budget:.0f}s", flush=True)
        conv, dmeta = run_dmrg_staged(h1e, g2e, norb, n_elec, spin, budget,
                                      scratch=str(rec_dir / f"scratch_{label}"))
        e_final = conv[-1]["energy"]
        m_max = conv[-1]["M"]
        stop = conv[-1].get("stop", "schedule_end")
        e_ed = diff = None
        if ed_dim <= ED_MAX_DIM:
            e_ed = ed_energy(cu_pos)
            diff = e_final - e_ed
            print(f"    ED: E={e_ed:.8f}  DMRG-ED diff={diff:+.2e}", flush=True)
        row = dict(cluster=label, n_cu=nc, norb=norb, n_spin_orb=2 * norb, n_holes=n_elec, twoSz=spin,
                   ed_dim=ed_dim, E_dmrg=e_final, E_per_hole=e_final / n_elec, M_max=m_max,
                   stop=stop, total_time_s=dmeta["total_time_s"], reordered=dmeta["reordered"],
                   E_ed=e_ed, diff_vs_ed=diff)
        summary.append(row)
        # incremental saves
        with open(rec_dir / f"convergence_{label}.csv", "w", newline="", encoding="utf-8") as f:
            wtr = csv.DictWriter(f, fieldnames=["M", "energy", "dE_from_prev", "sweep_time_s", "discarded", "stop"])
            wtr.writeheader()
            for c in conv:
                wtr.writerow({k: c.get(k) for k in wtr.fieldnames})
        (rec_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
        with open(rec_dir / "summary.csv", "w", newline="", encoding="utf-8") as f:
            wtr = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
            wtr.writeheader(); wtr.writerows(summary)

    # human-readable master + plots
    lines = ["DMRG benchmark — Emery Cu-O (bridging-O, parent filling), tuned + multithreaded", "=" * 88]
    for r in summary:
        ed = f"E_ED={r['E_ed']:.6f} diff={r['diff_vs_ed']:+.2e}" if r["E_ed"] is not None else f"ED-infeasible ({r['ed_dim']:,})"
        lines.append(f"{r['cluster']}: Cu{r['n_cu']} {r['norb']}orb  E_DMRG={r['E_dmrg']:.6f}  "
                     f"E/hole={r['E_per_hole']:.4f}  Mmax={r['M_max']}  {r['stop']}  "
                     f"{r['total_time_s']:.0f}s  | {ed}")
    (rec_dir / "summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print("\n" + "\n".join(lines), flush=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(13, 5))
        for label, nx, ny in clusters:
            p = rec_dir / f"convergence_{label}.csv"
            if not p.exists():
                continue
            Ms, Es = [], []
            with open(p) as f:
                for row in csv.DictReader(f):
                    Ms.append(int(row["M"])); Es.append(float(row["energy"]))
            ax[0].plot(Ms, Es, "o-", label=label)
        ax[0].set_xlabel("bond dimension M"); ax[0].set_ylabel("E_DMRG"); ax[0].set_xscale("log")
        ax[0].set_title("convergence (E vs M)"); ax[0].legend(); ax[0].grid(alpha=.3, which="both")
        so = [r["n_spin_orb"] for r in summary]; tt = [r["total_time_s"] for r in summary]
        ax[1].plot(so, tt, "s-");
        for r in summary:
            ax[1].annotate(r["cluster"], (r["n_spin_orb"], r["total_time_s"]))
        ax[1].set_xlabel("spin-orbitals"); ax[1].set_ylabel("wall time (s)"); ax[1].set_yscale("log")
        ax[1].set_title("DMRG wall time vs system size"); ax[1].grid(alpha=.3, which="both")
        fig.tight_layout(); fig.savefig(rec_dir / "benchmark_plots.png", dpi=140)
        print(f"[plots] {rec_dir / 'benchmark_plots.png'}", flush=True)
    except Exception as exc:
        print(f"[plot skipped: {exc}]", flush=True)
    print(f"\n[all records saved] {rec_dir}", flush=True)


if __name__ == "__main__":
    main()
