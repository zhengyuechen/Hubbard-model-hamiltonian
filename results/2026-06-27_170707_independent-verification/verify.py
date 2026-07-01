#!/usr/bin/env python3
"""Independent re-check of the PI-prototype claims and two suspected confounds.

(1) Reproduce the fixed-one-band projection drop (code1 Cu2O7, code3 d+L).
(2) Reproduce the extended-fit identifiability spread for code1 (is P a discovery?).
(3) CONFOUND A/B test on code3: the fixed active orbital is built from the N=1 sector.
    Re-optimize the single active orbital angle theta to MAXIMIZE the N=3 projection.
    If even the best single orbital cannot hold N=3, the "drop" is partly active-space
    saturation (a hole forced into the complementary orbital), not pure orbital change.
(4) A cleaner, assumption-light reorganization signal: per-cell d vs L hole occupation
    vs doping (fit-free, no fixed-orbital choice, no saturation issue).
"""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

HUB = Path(r"D:\Software\My Drive\Ran's Lab\projects\research-agents\Hubbard-model-hamiltonian")
sys.path.insert(0, str(HUB))
import code1
import code3

np.set_printoptions(precision=4, suppress=True)


def sep(t):
    print("\n" + "=" * 70 + f"\n{t}\n" + "=" * 70)


# ---------- (1) reproduce projections ----------
sep("(1) Fixed-one-band projections (reproduce)")

# code3
p3 = dict(ed=0.0, eL=3.0, tpd=1.3, tLL=0.55, tdL_inter=0.35, Ud=8.0, UL=4.0, VdL=1.2)
e_phi, coeff = code3.local_active_coeffs(p3)
dims3 = {1: 4, 2: 6, 3: 4}
targ3 = {}
print(f"code3 active orbital phi = {coeff[0]:.4f}|d> + {coeff[1]:.4f}|L>  (ligand wt {coeff[1]**2:.3f})")
for N in (1, 2, 3):
    H, _ = code3.build_full_H(N, p3)
    w, v = np.linalg.eigh(H)
    targ3[N] = w[:dims3[N]]
    Vact, _ = code3.active_subspace_vectors(N, coeff)
    projs = np.sum((Vact.T @ v[:, :dims3[N]]) ** 2, axis=0)
    print(f"  code3 N={N}: GS proj={projs[0]:.4f}   all={np.round(projs,4)}")

# code1
par1 = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3, "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}
Csp, phi, S = code1.local_active_orbitals(par1)
Cspin = code1.active_spin_matrix(Csp)
for N in (1, 2, 3):
    H, basis = code1.build_cu2o7_hamiltonian(N, par1)
    w, vv = code1.low_eigs(H, k=8)
    Q = code1.projection_matrix_to_active(N, basis, Cspin)
    proj = np.sum((Q.T @ vv) ** 2, axis=0)
    print(f"  code1 N={N}: GS proj={proj[0]:.4f}   low={np.round(proj[:4],4)}")


# ---------- (2) identifiability of the extended fit (code1) ----------
sep("(2) code1 extended-fit identifiability (is P a discovery?)")
full_targets = {}
for N in (1, 2, 3):
    H, _ = code1.build_cu2o7_hamiltonian(N, par1)
    w, _ = code1.low_eigs(H, k=8)
    full_targets[N] = w

def resid(par):
    ens = code1.eff_energies(par, [1, 2, 3], extended=True)
    pred = np.concatenate([ens[1][:4], ens[2][:4], ens[3][:4]])
    tg = np.concatenate([full_targets[1][:4], full_targets[2][:4], full_targets[3][:4]])
    return pred - tg

rng = np.random.default_rng(0)
good = []
for _ in range(30):
    x0 = np.array([rng.uniform(-1.5, 0), rng.uniform(0.05, 0.6), rng.uniform(1, 8),
                   rng.uniform(-0.5, 1), rng.uniform(-0.5, 0.5), rng.uniform(-3, 3)])
    r = least_squares(resid, x0=x0, max_nfev=50000)
    if r.cost < 1e-6:
        good.append(r.x)
good = np.array(good)
keys = ["eps", "t", "U", "V", "X", "P"]
print(f"near-perfect fits: {len(good)}/30")
for j, k in enumerate(keys):
    c = good[:, j]
    print(f"  {k:>3}: min={c.min():+.3f} max={c.max():+.3f} std={c.std():.3f}")


# ---------- (3) confound test: re-optimize the active orbital for N=3 ----------
sep("(3) code3: can ANY single active orbital hold N=3? (circularity/saturation)")
H3, _ = code3.build_full_H(3, p3)
w3, v3 = np.linalg.eigh(H3)
gs3 = v3[:, 0]

def n3_gs_projection(theta):
    c = np.array([np.cos(theta), np.sin(theta)])
    Vact, _ = code3.active_subspace_vectors(3, c)
    # orthonormalize columns defensively
    Q, _ = np.linalg.qr(Vact)
    return np.sum((Q.T @ gs3) ** 2)

thetas = np.linspace(0, np.pi, 400)
projs = np.array([n3_gs_projection(t) for t in thetas])
theta_N1 = np.arctan2(coeff[1], coeff[0])
print(f"  N=1-derived orbital -> N=3 GS projection = {n3_gs_projection(theta_N1):.4f}")
print(f"  BEST single orbital  -> N=3 GS projection = {projs.max():.4f} (at theta={thetas[projs.argmax()]:.3f})")
print(f"  full N=3 dim = {len(gs3)}, single-orbital active N=3 dim = 4")
print("  -> if BEST is still well below 1, one orbital/cell cannot represent the doped state")
print("     (a 2nd, complementary orbital is required): reorganization is real, but the")
print("     headline must use a per-sector OPTIMAL orbital, not the N=1 one, to be clean.")


# ---------- (4) assumption-light signal: d vs L occupation vs doping ----------
sep("(4) code3: per-cell d/L hole occupation vs doping (fit-free, no orbital choice)")
def occ(N):
    H, basis = code3.build_full_H(N, p3)
    w, v = np.linalg.eigh(H)
    g = v[:, 0] ** 2
    out = {}
    for cell in (0, 1):
        nd = sum(g[j] for j, s in enumerate(basis)
                 for sp in (0, 1) if (s >> code3.full_idx(cell, 0, sp)) & 1)
        nL = sum(g[j] for j, s in enumerate(basis)
                 for sp in (0, 1) if (s >> code3.full_idx(cell, 1, sp)) & 1)
        out[cell] = (nd, nL)
    return out

for N in (1, 2, 3):
    o = occ(N)
    nd0, nL0 = o[0]
    print(f"  N={N}: cell0  n_d={nd0:.3f} n_L={nL0:.3f}  ligand frac={nL0/(nd0+nL0):.3f}")
