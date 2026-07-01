#!/usr/bin/env python3
"""Test whether code1's extended-model fit is well-posed.

The claim under scrutiny: the fitted beyond-Hubbard parameters (V, density-assisted
hopping X, pair hopping P) are *physically meaningful*. If instead many very different
parameter sets reproduce the same full-cluster spectrum equally well, the fit is
ill-posed and the specific values (notably the runaway P ~ -2.9 from a single run)
cannot be trusted as discoveries.

Method: build the Cu2O7 full-model targets once, then run the same least-squares
extended fit from many random starting points. Report the spread of the resulting
parameters among the runs that reach a low residual.
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

# Import the PI's prototype as a module (it guards __main__, so import is side-effect free).
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import code1


def build_targets():
    """Return the full Cu2O7 low-energy targets for N_h = 1, 2, 3, plus the parameters used."""
    params = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3,
              "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}
    full_targets = {}
    for N in (1, 2, 3):
        H, _ = code1.build_cu2o7_hamiltonian(N, params)
        w, _ = code1.low_eigs(H, k=8)
        full_targets[N] = w
    return full_targets, params


def residual_ext(par, full_targets):
    """Residual between extended two-site model and full-cluster targets over N=1,2,3 (4 states each)."""
    ens = code1.eff_energies(par, [1, 2, 3], extended=True)
    pred = np.concatenate([ens[1][:4], ens[2][:4], ens[3][:4]])
    target = np.concatenate([full_targets[1][:4], full_targets[2][:4], full_targets[3][:4]])
    return pred - target


def main():
    rng = np.random.default_rng(0)
    full_targets, params = build_targets()

    keys = ["eps", "t", "U", "V", "X", "P"]
    rows = []
    n_starts = 40
    for _ in range(n_starts):
        # Broad but physically plausible random starts.
        x0 = np.array([
            rng.uniform(-1.5, 0.0),   # eps
            rng.uniform(0.05, 0.6),   # t
            rng.uniform(1.0, 8.0),    # U
            rng.uniform(-0.5, 1.0),   # V
            rng.uniform(-0.5, 0.5),   # X
            rng.uniform(-3.0, 3.0),   # P
        ])
        res = least_squares(residual_ext, x0=x0, args=(full_targets,), max_nfev=50000)
        rows.append((res.cost, *res.x))

    arr = np.array(rows)
    cost = arr[:, 0]
    good = arr[cost < 1e-6]  # runs that essentially reproduce the spectrum

    lines = []
    lines.append("Cu2O7 extended-fit identifiability check")
    lines.append("=" * 50)
    lines.append(f"Full-model parameters: {params}")
    lines.append(f"Random starts: {n_starts}")
    lines.append(f"Runs reaching cost < 1e-6 (near-perfect spectrum match): {len(good)}")
    lines.append("")
    if len(good):
        lines.append("Among near-perfect fits, spread of each parameter:")
        lines.append(f"{'param':>5}  {'min':>10}  {'max':>10}  {'mean':>10}  {'std':>10}")
        for j, k in enumerate(keys):
            col = good[:, j + 1]
            lines.append(f"{k:>5}  {col.min():10.4f}  {col.max():10.4f}  {col.mean():10.4f}  {col.std():10.4f}")
        lines.append("")
        lines.append("Interpretation: if a parameter's spread across near-perfect fits is large")
        lines.append("(comparable to its magnitude), that parameter is NOT identifiable from the")
        lines.append("spectrum alone -- the fit is ill-posed and its value is not a discovery.")
    else:
        lines.append("No run reached cost < 1e-6; revisit fit setup.")

    text = "\n".join(lines)
    print(text)
    (Path(__file__).parent / "results.txt").write_text(text + "\n")


if __name__ == "__main__":
    main()
