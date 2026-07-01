#!/usr/bin/env python3
"""Is the extended-model fit well-posed? (self-contained)

The prototypes fit beyond-Hubbard terms (V, density-assisted hopping X, pair
hopping P) to the exact Cu2O7 spectrum and reported specific values. This scans
the same least-squares fit from many random starts: if many very different
parameter sets reproduce the spectrum equally well, the fit is ill-posed and the
values are not discoveries.
"""

import numpy as np
from scipy.optimize import least_squares

from cuo_downfold.models import clusters
from cuo_downfold.archive.effective import effective_energies
from cuo_downfold.archive.analysis.fixed_orbital import low_eigs


def cu2o7_targets(params, n_per_sector=4):
    """Lowest `n_per_sector` exact Cu2O7 energies for N=1,2,3 (the fit targets)."""
    out = {}
    for N in (1, 2, 3):
        H, _ = clusters.build_cu2o7(N, params)
        w, _ = low_eigs(H, max(8, n_per_sector))
        out[N] = w[:n_per_sector]
    return out


def scan(params, n_starts=40, seed=0, n_per_sector=4):
    """Fit the extended model from many random starts; return parameter spreads.

    Returns (n_good, spread) where spread maps each parameter name to
    (min, max, mean, std) over the fits that reproduce the spectrum (cost < 1e-6).
    """
    targets = cu2o7_targets(params, n_per_sector)
    tvec = np.concatenate([targets[N] for N in (1, 2, 3)])

    def resid(par):
        ens = effective_energies(par, [1, 2, 3], extended=True)
        return np.concatenate([ens[N][:n_per_sector] for N in (1, 2, 3)]) - tvec

    rng = np.random.default_rng(seed)
    keys = ["eps", "t", "U", "V", "X", "P"]
    good = []
    for _ in range(n_starts):
        x0 = np.array([rng.uniform(-1.5, 0.0), rng.uniform(0.05, 0.6),
                       rng.uniform(1.0, 8.0), rng.uniform(-0.5, 1.0),
                       rng.uniform(-0.5, 0.5), rng.uniform(-3.0, 3.0)])
        r = least_squares(resid, x0=x0, max_nfev=50000)
        if r.cost < 1e-6:
            good.append(r.x)
    good = np.array(good)
    spread = {k: (good[:, j].min(), good[:, j].max(), good[:, j].mean(), good[:, j].std())
              for j, k in enumerate(keys)}
    return len(good), spread
