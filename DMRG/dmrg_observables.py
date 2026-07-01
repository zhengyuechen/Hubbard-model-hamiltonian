"""Tier-1 static observables on the in-hand Emery ladders (2x2/2x3/2x4) — no larger clusters.

Three local/near-local measurements on the DMRG ground state, each using block2 operators validated
against exact ED (see commit-time smoke tests): charge density (Cu vs O — the Zhang-Rice-singlet
test), spin correlations (near-neighbor Cu-Cu AFM), and the d-wave vs s-wave pair-correlation
structure. The last extends Direction-1's central null (off-diagonal d-wave coherence ~0 on 4 Cu) to
6 and 8 Cu, addressing that finding's explicit "would need a larger cluster" caveat — using clusters
already run, not longer ones.

Operator conventions (block2 SZ, verified): lowercase c/d = spin-up create/destroy, uppercase C/D =
spin-down. n_i = <cd>+<CD>; Sz_i=(n_up-n_dn)/2; S_i.S_j built from Sz.Sz + (S+ S- + S- S+)/2;
singlet bond-pair Delta^dag_{ij} = (c_i^up c_j^dn - c_i^dn c_j^up)/sqrt2, correlation
<Delta^dag_b Delta_b'> as a validated 4-operator term.

Runs a compact staged DMRG (keeps the ket) per (cluster, filling), then measures. Records ->
records/<timestamp>_observables/. Needs block2 (installed in ds100quarto on this Mac).

Run: KMP_DUPLICATE_LIB_OK=TRUE python DMRG/dmrg_observables.py
"""
import csv
import datetime
import json
import platform
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from dmrg_benchmark import cu_grid_positions, emery_integrals, PARAMS, NTHREADS

HERE = Path(__file__).resolve().parent
CLUSTERS = [("2x2", 2, 2), ("2x3", 3, 2), ("2x4", 4, 2)]   # ladders already run; no larger clusters
M_MEAS = [250, 500, 1000, 1500]                              # bond-dim ramp for the measurement MPS
SWEEPS = 8


def cu_nn_bonds(cu_pos):
    """Nearest-neighbor Cu-Cu bonds as (i, j, axis): axis 'x' if along length, 'y' if a rung.

    Cu sit on an even lattice (spacing 2); NN Cu differ by (+-2, 0) or (0, +-2). Returned once per
    unordered pair with i<j. axis tags the d-wave form factor (+1 on x, -1 on y).
    """
    bonds = []
    for i in range(len(cu_pos)):
        for j in range(i + 1, len(cu_pos)):
            dx = cu_pos[j][0] - cu_pos[i][0]
            dy = cu_pos[j][1] - cu_pos[i][1]
            if (abs(dx), abs(dy)) == (2, 0):
                bonds.append((i, j, "x"))
            elif (abs(dx), abs(dy)) == (0, 2):
                bonds.append((i, j, "y"))
    return bonds


def run_ground_state(h1e, g2e, norb, n_elec, spin, scratch):
    """Compact staged DMRG; return (driver, ket, energy). Keeps the MPS for measurement."""
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes
    driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SZ, n_threads=NTHREADS)
    driver.initialize_system(n_sites=norb, n_elec=n_elec, spin=spin)
    mpo = driver.get_qc_mpo(h1e=h1e, g2e=g2e, ecore=0.0, iprint=0)
    ket = driver.get_random_mps(tag="KET", bond_dim=M_MEAS[0], nroots=1)
    bond_dims, noises = [], []
    for M in M_MEAS:
        bond_dims += [M] * (SWEEPS // len(M_MEAS))
    noises = [1e-4, 1e-4, 1e-5, 1e-5] + [0.0] * (len(bond_dims) - 4)
    e = driver.dmrg(mpo, ket, n_sweeps=len(bond_dims), bond_dims=bond_dims,
                    noises=noises, thrds=[1e-10] * len(bond_dims), iprint=0)
    return driver, ket, float(e)


def _expect(driver, ket, terms):
    """<ket| O |ket> for O = sum of (op_string, indices, coeff) terms."""
    b = driver.expr_builder()
    for s, idx, co in terms:
        b.add_term(s, idx, co)
    return float(driver.expectation(ket, driver.get_mpo(b.finalize(), iprint=0), ket))


def measure_density(driver, ket, norb, nc):
    """Per-site hole density <n_i> (spin-resolved 1pdm), plus Cu-total and O-total hole counts."""
    pdm = np.asarray(driver.get_1pdm(ket))           # (2, norb, norb): up, dn blocks
    n_up = np.diag(pdm[0]); n_dn = np.diag(pdm[1])
    n_site = n_up + n_dn
    sz_site = 0.5 * (n_up - n_dn)
    return dict(n_site=n_site.tolist(), sz_site=sz_site.tolist(),
                cu_holes=float(n_site[:nc].sum()), o_holes=float(n_site[nc:].sum()))


def measure_spin_nn(driver, ket, bonds):
    """Mean nearest-neighbor Cu-Cu spin correlation <S_i.S_j> (AFM if negative)."""
    def SdotS(i, j):
        t = []
        for a, sa in [("cd", +1), ("CD", -1)]:
            for b_, sb in [("cd", +1), ("CD", -1)]:
                t.append((a + b_, [i, i, j, j], 0.25 * sa * sb))
        t.append(("cDCd", [i, i, j, j], 0.5))         # 1/2 S+_i S-_j
        t.append(("CdcD", [i, i, j, j], 0.5))         # 1/2 S-_i S+_j
        return _expect(driver, ket, t)
    vals = {f"{i}-{j}({ax})": SdotS(i, j) for i, j, ax in bonds}
    return dict(per_bond=vals, mean_nn=float(np.mean(list(vals.values()))))


def _pair_corr(driver, ket, b1, b2):
    """<Delta^dag_{b1} Delta_{b2}> for singlet bond-pair operators (validated 4-operator term)."""
    i, j = b1[0], b1[1]
    k, l = b2[0], b2[1]
    terms = [("cCDd", [i, j, l, k], 0.5), ("cCdD", [i, j, l, k], -0.5),
             ("CcDd", [i, j, l, k], -0.5), ("CcdD", [i, j, l, k], 0.5)]
    return _expect(driver, ket, terms)


def measure_pairing(driver, ket, bonds):
    """d- vs s-wave pair structure: diagonal (density) and off-diagonal (coherence) sums.

    Follows Direction-1: the off-diagonal coherence Sum_{b!=b'} g[b]g[b'] <Delta^dag_b Delta_b'> is the
    genuine pairing measure (diagonal is just pair density). g_d=+1 on x-bonds/-1 on y-bonds; g_s=+1.
    Returns the raw sums and per-off-diagonal-pair averages so magnitudes are size-comparable.
    """
    g = {"x": +1.0, "y": -1.0}
    P = {}
    for a, bb in combinations_with_replacement(range(len(bonds)), 2):
        P[(a, bb)] = P[(bb, a)] = _pair_corr(driver, ket, bonds[a], bonds[bb])
    diag = sum(P[(a, a)] for a in range(len(bonds)))
    d_off = s_off = 0.0
    noff = 0
    for a in range(len(bonds)):
        for bb in range(len(bonds)):
            if a == bb:
                continue
            gda, gdb = g[bonds[a][2]], g[bonds[bb][2]]
            d_off += gda * gdb * P[(a, bb)]
            s_off += P[(a, bb)]
            noff += 1
    return dict(n_bonds=len(bonds), diag_density=float(diag),
                dwave_offdiag=float(d_off), swave_offdiag=float(s_off),
                dwave_offdiag_per_pair=float(d_off / noff) if noff else 0.0,
                swave_offdiag_per_pair=float(s_off / noff) if noff else 0.0)


def main():
    """Run parent (density+spin) and +2-hole (density+pairing) measurements on each ladder; save."""
    stamp = datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S")
    rec = HERE / "records" / f"{stamp}_observables"
    rec.mkdir(parents=True, exist_ok=True)
    (rec / "metadata.json").write_text(json.dumps(dict(
        timestamp=stamp, analysis="tier-1 static observables", clusters=[c[0] for c in CLUSTERS],
        M_meas=M_MEAS, params=PARAMS, platform=platform.platform()), indent=2), encoding="utf-8")

    out = []
    print(f"TIER-1 OBSERVABLES — Emery ladders, records -> {rec}\n" + "=" * 88, flush=True)
    for label, nx, ny in CLUSTERS:
        cu_pos = cu_grid_positions(nx, ny)
        h1e, g2e, norb, nc = emery_integrals(cu_pos)
        bonds = cu_nn_bonds(cu_pos)
        row = dict(cluster=label, n_cu=nc, norb=norb, n_bonds=len(bonds))

        # parent: density baseline + spin correlations
        drv, ket, e0 = run_ground_state(h1e, g2e, norb, nc, nc % 2, str(rec / f"sc_{label}_par"))
        dens0 = measure_density(drv, ket, norb, nc)
        spin0 = measure_spin_nn(drv, ket, bonds)
        row.update(E_parent=e0, parent_density=dens0, parent_spin=spin0)
        print(f"\n### {label}: Cu{nc} O{norb-nc}  {len(bonds)} Cu-Cu bonds", flush=True)
        print(f"  parent: <S_i.S_j>_NN mean = {spin0['mean_nn']:+.4f}  "
              f"(Cu holes {dens0['cu_holes']:.3f} / O holes {dens0['o_holes']:.3f})", flush=True)

        # +2 holes: density (where do holes go) + pairing structure
        drv2, ket2, e2 = run_ground_state(h1e, g2e, norb, nc + 2, nc % 2, str(rec / f"sc_{label}_dop"))
        dens2 = measure_density(drv2, ket2, norb, nc)
        pair2 = measure_pairing(drv2, ket2, bonds)
        d_cu = dens2["cu_holes"] - dens0["cu_holes"]
        d_o = dens2["o_holes"] - dens0["o_holes"]
        row.update(E_doped=e2, doped_density=dens2, pairing=pair2,
                   doped_holes_on_Cu=d_cu, doped_holes_on_O=d_o)
        print(f"  +2 holes -> Cu:{d_cu:+.3f}  O:{d_o:+.3f}  (of 2 added)", flush=True)
        print(f"  pairing: diag(density)={pair2['diag_density']:+.4f}  "
              f"d-wave off-diag={pair2['dwave_offdiag']:+.4f}  s-wave off-diag={pair2['swave_offdiag']:+.4f}",
              flush=True)

        out.append(row)
        (rec / "observables.json").write_text(json.dumps(out, indent=2), encoding="utf-8")

    # flat summary csv
    with open(rec / "observables_summary.csv", "w", newline="", encoding="utf-8") as f:
        wtr = csv.writer(f)
        wtr.writerow(["cluster", "n_cu", "n_bonds", "SS_nn_mean", "doped_Cu", "doped_O",
                      "pair_diag", "dwave_offdiag", "swave_offdiag", "dwave_per_pair"])
        for r in out:
            wtr.writerow([r["cluster"], r["n_cu"], r["n_bonds"],
                          round(r["parent_spin"]["mean_nn"], 5), round(r["doped_holes_on_Cu"], 4),
                          round(r["doped_holes_on_O"], 4), round(r["pairing"]["diag_density"], 5),
                          round(r["pairing"]["dwave_offdiag"], 5), round(r["pairing"]["swave_offdiag"], 5),
                          round(r["pairing"]["dwave_offdiag_per_pair"], 6)])
    print(f"\n[saved] {rec}", flush=True)


if __name__ == "__main__":
    main()
