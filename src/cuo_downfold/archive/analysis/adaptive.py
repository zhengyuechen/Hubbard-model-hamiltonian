#!/usr/bin/env python3
"""Adaptive (configuration-dependent) local basis: per-site Wannier + cell-RDM retention.

Construction (v6, found during implementation): the v5 "wide window" spec was self-
defeating — projecting trials onto the full single-particle space is the identity, giving
bare Cu-d orbitals with no oxygen tail, so adaptive-k=1 would NOT equal the fixed
Zhang-Rice one-band orbital. Fix: build the per-site Wannier set as **ZR orbital +
orthogonal complement** — the k=1 orbital IS the fixed side's ZR orbital
(`fixed_orbital.cu2o7_local_orbitals`), and each higher-k orbital is a ligand trial
Gram-Schmidt'd against all existing orbitals. This guarantees k=1 ≡ fixed, is
well-conditioned by construction, and removes the window knob entirely.

Then the many-body **cell-RDM** (load-bearing per the pre-registration) decides how many
local states are retained: d_loc(w_min). If the doped (2-hole) block retains an
oxygen/ligand-Wannier natural state, the adaptive freedom is real on Cu₂O₇; if not,
adaptive ≡ fixed and Cu₂O₇ is confirmed a wiring check.
"""

import itertools
from collections import defaultdict

import numpy as np

from cuo_downfold.models import clusters
from cuo_downfold.archive.analysis import fixed_orbital as fo

# Cu0 / Cu1 ligand (b1g) trial combinations, signs matching d_x2-y2 / p_sigma phases.
_LIG = {0: ([2, 3, 5, 6], [-.5, .5, -.5, .5]),
        1: ([3, 4, 7, 8], [-.5, .5, -.5, .5])}
# a second, higher ligand combination per Cu (orthogonal phase) for k=3
_LIG2 = {0: ([2, 3, 5, 6], [.5, .5, .5, .5]),
         1: ([3, 4, 7, 8], [.5, .5, .5, .5])}


def zr_complement_wannier(params, k):
    """Per-site spatial Wannier orbitals (9 x 2k), ordered [site0's k, site1's k].

    Column 0/k are the fixed ZR orbitals; higher columns are ligand trials orthogonalized
    against all existing orbitals. Returns (W_spatial, min_norm) where min_norm flags
    ill-conditioning (a near-zero orthogonal complement).
    """
    Csp = fo.cu2o7_local_orbitals(params)          # 9x2 ZR orbitals (Cu0, Cu1)
    site = {0: [Csp[:, 0]], 1: [Csp[:, 1]]}
    allcols = [Csp[:, 0].copy(), Csp[:, 1].copy()]
    min_norm = 1.0
    extra_trials = [_LIG, _LIG2]
    for j in range(1, k):
        tr = extra_trials[j - 1]
        for s in (0, 1):
            idx, amp = tr[s]
            v = np.zeros(9)
            v[idx] = amp
            for c in allcols:                      # Gram-Schmidt vs all existing
                v = v - (v @ c) * c
            n = np.linalg.norm(v)
            min_norm = min(min_norm, n)
            if n < 1e-8:
                v = np.zeros(9)
            else:
                v = v / n
            site[s].append(v)
            allcols.append(v)
    W = np.column_stack(site[0] + site[1])         # 9 x 2k, [site0 k | site1 k]
    return W, min_norm


def spin_lift(W_spatial, k):
    """Lift a (9 x 2k) spatial Wannier matrix to (18 x 4k) spin-orbitals (modes 2*w+spin)."""
    nsp = 2 * k
    C = np.zeros((18, 2 * nsp))
    for w in range(nsp):
        for spin in (0, 1):
            for orb in range(9):
                C[2 * orb + spin, 2 * w + spin] = W_spatial[orb, w]
    return C


def project_states(builder, Wspin, N, M):
    """Project the lowest M exact N-hole states onto the 4k-Wannier Fock space.

    Returns (active_basis, A, lost) where active_basis lists the N-hole determinants over
    the 4k Wannier modes, A is (n_det x M) the states in those coordinates, and `lost` is
    the per-state projection-lost weight 1 - ||A_n||^2 (part of the accuracy ledger).
    """
    nmodes = Wspin.shape[1]
    H, basis = builder(N)
    w, v = fo.low_eigs(H, M)
    active = [list(c) for c in itertools.combinations(range(nmodes), N)]
    Q = np.zeros((len(basis), len(active)))
    for r, state in enumerate(basis):
        occ = [i for i in range(18) if (state >> i) & 1]
        for c, acc in enumerate(active):
            Q[r, c] = np.linalg.det(Wspin[np.ix_(occ, acc)])
    A = Q.T @ v[:, :M]
    lost = 1.0 - np.sum(A ** 2, axis=0)
    return [sum(1 << m for m in a) for a in active], A, lost


def site0_rdm(sector_data, k):
    """Ensemble site-0 reduced density matrix over the supplied sectors' projected states.

    sector_data: list of (active_basis_ints, A). Returns rho0 (2^{2k} x 2^{2k}), trace-normalized.
    """
    nm0 = 2 * k
    dim0 = 1 << nm0
    rho = np.zeros((dim0, dim0))
    for active, A in sector_data:
        groups = defaultdict(list)
        for di, det in enumerate(active):
            s0 = det & (dim0 - 1)
            s1 = det >> nm0
            groups[s1].append((s0, di))
        for _, lst in groups.items():
            for s0a, da in lst:
                row_a = A[da]
                for s0b, db in lst:
                    rho[s0a, s0b] += float(row_a @ A[db])
    rho = 0.5 * (rho + rho.T)
    tr = np.trace(rho)
    return rho / tr if tr > 0 else rho


def natural_states_by_occupancy(rho0, k):
    """Diagonalize the site-0 RDM per on-site hole number.

    Returns dict occ -> (occupations sorted desc, eigenvectors, ligand_occupation per state),
    where ligand occupation is the weight on the 2nd..k-th (complement/ligand) Wannier orbitals.
    """
    nm0 = 2 * k
    dim0 = 1 << nm0
    popc = [bin(s).count("1") for s in range(dim0)]
    ligand_modes = list(range(2, nm0))  # modes of Wannier orbitals 1..k-1 (the complements)
    out = {}
    for occ in range(nm0 + 1):
        idx = [s for s in range(dim0) if popc[s] == occ]
        if not idx:
            continue
        sub = rho0[np.ix_(idx, idx)]
        evals, evecs = np.linalg.eigh(sub)
        order = np.argsort(evals)[::-1]
        evals = evals[order]
        evecs = evecs[:, order]
        ligwt = []
        for col in range(len(idx)):
            psi2 = evecs[:, col] ** 2
            lw = sum(psi2[r] * sum(1 for m in ligand_modes if (idx[r] >> m) & 1)
                     for r in range(len(idx)))
            ligwt.append(lw)
        out[occ] = (evals, evecs, np.array(ligwt))
    return out
