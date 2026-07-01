"""DMRG (block2) vs ED on a 2xN Cu-O (Emery) cluster sweep — method validation + scaling.

Maps the Emery model (hole rep) to quantum-chemistry integrals for block2:
  site energy / hopping -> h1e[p,q];  Hubbard U_p -> g2e[p,p,p,p];  inter-site V_pd -> g2e[p,p,q,q].
Runs DMRG at the parent filling (1 hole / Cu, total Sz=0) for 2x2, 2x3, 2x4 (bridging-O clusters),
and compares 2x2 & 2x3 against exact diagonalization (audited build_cu_grid + eigsh). 2x4 is ED-
infeasible (C(36,8)=30M) -> DMRG only, demonstrating the method past the ED wall.

Bridging-O is used so the 2x3 ED is tractable (C(26,6)=230k vs full-O 9.4M); the comparison validates
the METHOD (DMRG==ED on the same Hamiltonian), after which full-O DMRG needs no ED gate.
Run: PYTHONPATH=<repo>/src python DMRG/dmrg_emery_sweep.py
"""
import datetime
import json
from pathlib import Path

import numpy as np

PARAMS = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
_DISP = [(1, 0), (-1, 0), (0, 1), (0, -1)]
HERE = Path(__file__).resolve().parent


def _pd_sign(dx, dy):
    return (1 if dx > 0 else -1) if dy == 0 else -(1 if dy > 0 else -1)


def cu_grid_positions(nx, ny, a=2):
    return [(a * ix, a * iy) for iy in range(ny) for ix in range(nx)]


def emery_integrals(cu_pos, bridging_only=True, params=PARAMS):
    """Emery Hamiltonian (hole rep) as block2 chemist integrals (h1e, g2e) over spatial orbitals."""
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
        g2e[p, p, p, p] = params["U_d"] if p < nc else params["U_p"]   # Hubbard U
    for o in o_list:
        oi = o_index[o]
        for (c, s) in o_nb[o]:
            t = s * params["t_pd"]
            h1e[c, oi] += t; h1e[oi, c] += t                           # Cu-O hopping
            g2e[c, c, oi, oi] += params["V_pd"]; g2e[oi, oi, c, c] += params["V_pd"]   # n_Cu n_O
    return h1e, g2e, norb, nc


def run_dmrg(h1e, g2e, norb, n_elec, maxM=1500, scratch=None):
    """block2 DMRG ground-state energy at total Sz=0 with a ramped bond-dimension schedule."""
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes
    scratch = scratch or str(HERE / "scratch")
    driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SZ, n_threads=1)
    driver.initialize_system(n_sites=norb, n_elec=n_elec, spin=0)
    mpo = driver.get_qc_mpo(h1e=h1e, g2e=g2e, ecore=0.0, iprint=0)
    ket = driver.get_random_mps(tag="KET", bond_dim=250, nroots=1)
    bd = [250] * 4 + [500] * 4 + [1000] * 6 + [maxM] * 8
    no = [1e-3] * 4 + [1e-4] * 4 + [1e-5] * 4 + [0.0] * 10
    th = [1e-11] * len(bd)
    e = driver.dmrg(mpo, ket, n_sweeps=len(bd), bond_dims=bd, noises=no, thrds=th, iprint=0)
    return float(e)


def ed_energy(cu_pos, bridging_only=True):
    """Exact ground-state energy at parent filling via the audited build_cu_grid + eigsh."""
    from scipy.sparse.linalg import eigsh
    from cuo_downfold.models.clusters_multi import build_cu_grid
    nc = len(cu_pos)
    H, _, _ = build_cu_grid(cu_pos, nc, PARAMS, bridging_only=bridging_only)
    w = eigsh(H, k=1, which="SA", maxiter=80000, tol=1e-10,
              ncv=min(40, H.shape[0] - 1))[0]
    return float(w[0]), int(H.shape[0])


def main():
    clusters = [("2x2", 2, 4960), ("2x3", 3, None), ("2x4", 4, None)]  # ED feasible if dim small
    ED_MAX_DIM = 1_000_000          # only run ED below this Hilbert dimension
    rows = []
    print("DMRG (block2) vs ED — Emery 2xN Cu-O sweep, bridging-O, parent filling, Sz=0\n" + "=" * 84, flush=True)
    for label, nx, _ in clusters:
        cu_pos = cu_grid_positions(nx, 2)
        h1e, g2e, norb, nc = emery_integrals(cu_pos)
        n_elec = nc
        t0 = datetime.datetime.now()
        e_dmrg = run_dmrg(h1e, g2e, norb, n_elec)
        dt = (datetime.datetime.now() - t0).total_seconds()
        # ED reference (only where the Hilbert space is tractable)
        from math import comb
        ed_dim = comb(2 * norb, n_elec)
        if ed_dim <= ED_MAX_DIM:
            e_ed, dim = ed_energy(cu_pos)
            err = e_dmrg - e_ed
            rel = abs(err) / abs(e_ed)
            line = (f"{label}: Cu{nc}O{norb-nc} ({norb} orb, {2*norb} spin-orb)  n_holes={n_elec}  "
                    f"E_DMRG={e_dmrg:.6f}  E_ED={e_ed:.6f}  diff={err:+.2e}  rel={rel:.2e}  "
                    f"[ED dim={ed_dim:,}]  ({dt:.0f}s DMRG)")
            rows.append(dict(cluster=label, norb=norb, n_holes=n_elec, E_dmrg=e_dmrg, E_ed=e_ed,
                             diff=err, rel_err=rel, ed_dim=ed_dim, dmrg_sec=dt))
        else:
            line = (f"{label}: Cu{nc}O{norb-nc} ({norb} orb, {2*norb} spin-orb)  n_holes={n_elec}  "
                    f"E_DMRG={e_dmrg:.6f}  E_ED= (ED-infeasible, dim={ed_dim:,})  ({dt:.0f}s DMRG)")
            rows.append(dict(cluster=label, norb=norb, n_holes=n_elec, E_dmrg=e_dmrg, E_ed=None,
                             ed_dim=ed_dim, dmrg_sec=dt))
        print(line, flush=True)

    out = HERE / "results"
    out.mkdir(parents=True, exist_ok=True)
    stamp = datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S")
    (out / f"{stamp}_dmrg_vs_ed_sweep.txt").write_text(
        "DMRG (block2) vs ED — Emery 2xN Cu-O bridging-O sweep, parent filling, Sz=0\n" +
        "\n".join(
            (f"{r['cluster']}: E_DMRG={r['E_dmrg']:.6f}  " +
             (f"E_ED={r['E_ed']:.6f}  rel_err={r['rel_err']:.2e}" if r["E_ed"] is not None
              else f"E_ED=N/A (ED dim={r['ed_dim']:,})")) for r in rows),
        encoding="utf-8")
    (out / f"{stamp}_dmrg_vs_ed_sweep.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(f"\n[saved] {out}", flush=True)


if __name__ == "__main__":
    main()
