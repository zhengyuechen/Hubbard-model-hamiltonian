"""Two-hole pair-binding energy on doped Emery Cu-O clusters via DMRG.

The dark-state directions (static + dynamical) were proxies for one question — does the three-band
model bind doped holes? — and both stalled on 4-Cu finite size. This is the cheapest decisive probe
of that question with the now-certified DMRG machinery: it needs only ground-state energies at three
adjacent fillings, exactly the quantity the convergence certification showed DMRG nails to ~1e-10.

Reference = parent filling (1 hole/Cu, the half-filled charge-transfer insulator). Add DOPING_SIGN*k
holes for k = 0,1,2 and form the two-hole binding energy

    E_b = E(N+2) + E(N) - 2 E(N+1)          (N = parent hole count)

E_b < 0  -> the two doped holes BIND (pairing tendency);  E_b > 0 -> unbound (a clean three-band null).

Two pitfalls this guards, both flagged in the Gate-0 findings:
  * doped ground states need not be minimal-spin (Nagaoka) -> scan a few 2Sz sectors, keep the lowest;
  * E_b is a small difference of O(1-10) energies -> each energy's last dE is propagated into an error
    bar on E_b, so a reported binding is only trusted if |E_b| exceeds it.

Reuses the benchmark's integrals + staged DMRG driver unchanged (import, not copy). Records mirror the
benchmark: per-(filling,spin) convergence CSVs + a binding summary (csv/json/txt) + metadata, under
records/<timestamp>/. Needs the DMRG env (block2); this file imports cleanly without it (block2 is
imported lazily inside run_dmrg_staged).

Run: PYTHONPATH=<repo>/src KMP_DUPLICATE_LIB_OK=TRUE python DMRG/dmrg_pair_binding.py
"""
import csv
import datetime
import json
import platform
from math import comb
from pathlib import Path

from dmrg_benchmark import (
    NTHREADS, M_STAGES, PARAMS,
    cu_grid_positions, emery_integrals, run_dmrg_staged,
)

HERE = Path(__file__).resolve().parent

# --- config ---------------------------------------------------------------------------------------
CLUSTERS = [("2x2", 2, 2), ("2x3", 3, 2), ("2x4", 4, 2), ("3x3", 3, 3)]  # 4x4 excluded: not converged
DOPING_SIGN = +1          # +1 = hole-doping (add holes, SC-relevant); -1 = electron-doping
MAX_DOPING = 2            # need k=0,1,2 for the two-hole binding energy
MAX_EXTRA_2SZ = 2         # per filling, scan 2Sz in {p, p+2, ... p+MAX_EXTRA_2SZ}; keep lowest E
BUDGET = {"2x2": 300.0, "2x3": 600.0, "2x4": 1200.0, "3x3": 2400.0}
DEFAULT_BUDGET = 1200.0


def allowed_spins(n_elec, norb):
    """2Sz sectors to scan for a filling: same parity as n_elec, from minimal up to +MAX_EXTRA_2SZ.

    Capped so n_up=(n_elec+2Sz)/2 <= norb and n_down=(n_elec-2Sz)/2 >= 0 (both spin channels valid).
    """
    p = n_elec % 2
    hi = min(n_elec, 2 * norb - n_elec)          # fully-polarized cap for this filling
    return [s for s in range(p, p + MAX_EXTRA_2SZ + 1, 2) if s <= hi]


def solve_filling(h1e, g2e, norb, n_elec, budget, scratch_base):
    """Ground-state energy at a fixed hole count, scanning spin sectors; return the lowest-E sector.

    Returns dict(n_elec, best_2Sz, energy, dE_last, stop, sectors) where `sectors` lists every scanned
    (2Sz, energy) so a near-degenerate spin competition is visible in the record, not hidden.
    """
    sectors = []
    for spin in allowed_spins(n_elec, norb):
        conv, dmeta = run_dmrg_staged(h1e, g2e, norb, n_elec, spin, budget,
                                      scratch=f"{scratch_base}_n{n_elec}_2sz{spin}")
        last = conv[-1]
        sectors.append(dict(twoSz=spin, energy=float(last["energy"]),
                            dE_last=last.get("dE_from_prev"), M_max=last["M"],
                            stop=last.get("stop", "schedule_end"), conv=conv))
        print(f"      2Sz={spin}: E={last['energy']:.8f}  ({dmeta['total_time_s']:.0f}s)", flush=True)
    best = min(sectors, key=lambda s: s["energy"])
    return dict(n_elec=n_elec, best_2Sz=best["twoSz"], energy=best["energy"],
                dE_last=best["dE_last"], M_max=best["M_max"], stop=best["stop"], sectors=sectors)


def binding_energy(fillings):
    """E_b = E(N+2)+E(N)-2E(N+1) and a worst-case error bar from the three convergence residuals."""
    e0, e1, e2 = (fillings[k]["energy"] for k in (0, 1, 2))
    d0, d1, d2 = (abs(fillings[k]["dE_last"] or 0.0) for k in (0, 1, 2))
    return e2 + e0 - 2 * e1, d0 + 2 * d1 + d2


def _save_convergence(rec_dir, label, filling):
    """Write one convergence CSV per scanned spin sector for a filling."""
    for sec in filling["sectors"]:
        fn = rec_dir / f"convergence_{label}_n{filling['n_elec']}_2sz{sec['twoSz']}.csv"
        with open(fn, "w", newline="", encoding="utf-8") as f:
            wtr = csv.DictWriter(f, fieldnames=["M", "energy", "dE_from_prev", "sweep_time_s", "discarded", "stop"])
            wtr.writeheader()
            for c in sec["conv"]:
                wtr.writerow({k: c.get(k) for k in wtr.fieldnames})


def main():
    """Run parent + two doped fillings per cluster, compute pair-binding, save records incrementally."""
    stamp = datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S")
    rec_dir = HERE / "records" / f"{stamp}_pair-binding"
    rec_dir.mkdir(parents=True, exist_ok=True)
    meta = dict(timestamp=stamp, analysis="two-hole pair-binding", n_threads=NTHREADS,
                M_stages=M_STAGES, doping_sign=DOPING_SIGN, max_doping=MAX_DOPING,
                max_extra_2Sz=MAX_EXTRA_2SZ, params=PARAMS, platform=platform.platform(),
                python=platform.python_version(), bridging_oxygen=True,
                reference="parent (1 hole/Cu); doped fillings add DOPING_SIGN*k holes")
    (rec_dir / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    summary = []
    print(f"DMRG PAIR-BINDING — Emery Cu-O, {'hole' if DOPING_SIGN > 0 else 'electron'}-doped, "
          f"{NTHREADS} threads\nrecords -> {rec_dir}\n" + "=" * 88, flush=True)
    for label, nx, ny in CLUSTERS:
        cu_pos = cu_grid_positions(nx, ny)
        h1e, g2e, norb, nc = emery_integrals(cu_pos)
        budget = BUDGET.get(label, DEFAULT_BUDGET)
        print(f"\n### {label}: Cu{nc}O{norb - nc}  parent n_holes={nc}  budget={budget:.0f}s", flush=True)
        fillings = []
        for k in range(MAX_DOPING + 1):
            n_elec = nc + DOPING_SIGN * k
            print(f"  filling k=+{k}: n_holes={n_elec}", flush=True)
            filling = solve_filling(h1e, g2e, norb, n_elec, budget, str(rec_dir / f"scratch_{label}"))
            fillings.append(filling)
            _save_convergence(rec_dir, label, filling)

        e_b, err = binding_energy(fillings)
        bound = e_b < -err                      # binding trusted only if it clears the error bar
        row = dict(cluster=label, n_cu=nc, norb=norb, parent_holes=nc,
                   E_N=fillings[0]["energy"], E_N1=fillings[1]["energy"], E_N2=fillings[2]["energy"],
                   twoSz_N=fillings[0]["best_2Sz"], twoSz_N1=fillings[1]["best_2Sz"],
                   twoSz_N2=fillings[2]["best_2Sz"], E_bind=e_b, E_bind_err=err,
                   binds=bool(bound), ed_dim_N=comb(2 * norb, nc))
        summary.append(row)
        print(f"    => E_b = {e_b:+.6f} +/- {err:.1e}  "
              f"[{'BINDS' if bound else 'unbound / within error'}]", flush=True)

        # incremental master saves so a killed later cluster keeps the earlier ones
        (rec_dir / "binding_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
        with open(rec_dir / "binding_summary.csv", "w", newline="", encoding="utf-8") as f:
            wtr = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
            wtr.writeheader(); wtr.writerows(summary)

    lines = ["DMRG two-hole pair-binding — Emery Cu-O (bridging-O), "
             f"{'hole' if DOPING_SIGN > 0 else 'electron'}-doped", "=" * 88,
             "E_b = E(N+2)+E(N)-2E(N+1);  E_b<0 => two doped holes bind (pairing tendency)", "-" * 88]
    for r in summary:
        verdict = "BINDS" if r["binds"] else "unbound/within-error"
        lines.append(f"{r['cluster']}: E(N)={r['E_N']:.6f} E(N+1)={r['E_N1']:.6f} E(N+2)={r['E_N2']:.6f}  "
                     f"|  E_b={r['E_bind']:+.6f} +/- {r['E_bind_err']:.1e}  [{verdict}]  "
                     f"(2Sz {r['twoSz_N']}/{r['twoSz_N1']}/{r['twoSz_N2']})")
    (rec_dir / "binding_summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print("\n" + "\n".join(lines), flush=True)
    print(f"\n[all records saved] {rec_dir}", flush=True)


if __name__ == "__main__":
    main()
