#!/usr/bin/env python3
"""Fixed one-band orbital projection (the prototype's original headline) + its confound.

Reimplemented self-contained. Builds a single fixed local orbital from the
one-hole sector, then measures how much of each charge sector's exact ground
state still lives in that fixed-orbital subspace. This reproduces the
"0.99 (undoped) -> ~0.5-0.7 (doped)" drop -- and the circularity check shows the
drop shrinks (0.52 -> 0.72) once the orbital is re-optimised for the doped
sector, which motivated the cleaner Dyson diagnostic in ``orbital_diagnostic``.

Two clusters: the lumped d+L two-plaquette model and the explicit-oxygen Cu2O7.
"""

import itertools

import numpy as np

from cuo_downfold.models import clusters


def low_eigs(H, k=8):
    """Lowest k eigenpairs (dense), accepting dense or sparse H. Returns (w, v)."""
    A = H.toarray() if hasattr(H, "toarray") else np.asarray(H)
    w, v = np.linalg.eigh(A)
    k = min(k, A.shape[0])
    return w[:k], v[:, :k]


# --- lumped d+L two-plaquette model ---------------------------------------

def _dl_idx(cell, orb, spin):
    """Spin-orbital index for the d+L model: ((cell*2+orb)*2+spin)."""
    return ((cell * 2 + orb) * 2 + spin)


def dl_active_coeffs(params):
    """One-hole local active orbital phi = a|d> + b|L> from the 2x2 d-L block."""
    h = np.array([[params["ed"], -params["tpd"]],
                  [-params["tpd"], params["eL"]]], dtype=float)
    w, v = np.linalg.eigh(h)
    vec = v[:, 0]
    if vec[0] < 0:
        vec = -vec
    return vec


def dl_active_subspace(N, coeff):
    """Orthonormal Slater-determinant basis of the fixed-orbital subspace at N holes.

    The fixed orbital `coeff` (over [d, L]) is placed on both cells; columns are
    the N-hole determinants formed from the four active spin-orbitals.
    """
    active_modes = [(0, 0), (0, 1), (1, 0), (1, 1)]  # (cell, spin)
    full_basis_N = clusters.make_basis(8, N)[0]
    vecs = []
    for occ_modes in itertools.combinations(range(4), N):
        basis, vec, curN = [0], np.array([1.0]), 0
        for m in occ_modes:
            cell, spin = active_modes[m]
            basis_to, idx_to = clusters.make_basis(8, curN + 1)
            out = np.zeros(len(basis_to))
            for amp, s in zip(vec, basis):
                if abs(amp) < 1e-14:
                    continue
                for orb, c in ((0, coeff[0]), (1, coeff[1])):
                    st, sg = clusters._create(s, _dl_idx(cell, orb, spin))
                    if st is not None:
                        out[idx_to[st]] += amp * c * sg
            vec, basis, curN = out, basis_to, curN + 1
        assert basis == full_basis_N
        vecs.append(vec)
    return np.column_stack(vecs)


def dl_projections(params):
    """Per-eigenstate fixed-orbital projections for N=1,2,3 (GS first). Returns dict."""
    coeff = dl_active_coeffs(params)
    dims = {1: 4, 2: 6, 3: 4}
    out = {}
    for N in (1, 2, 3):
        H, _ = clusters.build_cuo4_dl_two_plaquette(N, params)
        _, v = low_eigs(H, dims[N])
        Vact = dl_active_subspace(N, coeff)
        out[N] = np.sum((Vact.T @ v) ** 2, axis=0)
    return out


def dl_circularity(params):
    """Re-optimise the single active orbital to maximise the N=3 GS projection.

    Returns (proj_from_N1_orbital, best_proj, best_theta). A large gap between the
    two means the 'drop' was partly a sub-optimal (N=1-derived) orbital choice.
    """
    H3, _ = clusters.build_cuo4_dl_two_plaquette(3, params)
    _, v3 = low_eigs(H3, 1)
    gs3 = v3[:, 0]

    def proj(theta):
        c = np.array([np.cos(theta), np.sin(theta)])
        Vact = dl_active_subspace(3, c)
        Q, _ = np.linalg.qr(Vact)
        return float(np.sum((Q.T @ gs3) ** 2))

    coeff = dl_active_coeffs(params)
    theta_N1 = float(np.arctan2(coeff[1], coeff[0]))
    thetas = np.linspace(0, np.pi, 400)
    vals = np.array([proj(t) for t in thetas])
    return proj(theta_N1), float(vals.max()), float(thetas[vals.argmax()])


# --- explicit-oxygen Cu2O7 model ------------------------------------------

def cu2o7_local_orbitals(params):
    """Two orthonormal Cu-centred one-band orbitals (9x2) from local CuO4 one-hole states."""
    Delta = params.get("Delta", 3.0)
    t_pd = params.get("t_pd", 1.0)
    h = np.zeros((5, 5))
    for i in range(1, 5):
        h[i, i] = Delta
    for a, s in enumerate([-1, +1, -1, +1], start=1):
        h[0, a] = h[a, 0] = s * t_pd
    w, v = np.linalg.eigh(h)
    phi = v[:, 0]
    if phi[0] < 0:
        phi = -phi
    c0, c1 = np.zeros(9), np.zeros(9)
    c0[[0, 2, 3, 5, 6]] = phi          # Cu0 + its O
    c1[[1, 3, 4, 7, 8]] = phi          # Cu1 + its O (bridge O3 shared)
    C = np.stack([c0, c1], axis=1)
    S = C.T @ C
    evals, evecs = np.linalg.eigh(S)
    Sinvhalf = evecs @ np.diag(1 / np.sqrt(evals)) @ evecs.T
    return C @ Sinvhalf


def _cu2o7_spin_matrix(Cspatial):
    """Lift the 9x2 spatial active orbitals to an 18x4 spin-orbital matrix."""
    C = np.zeros((18, 4))
    for a in range(2):
        for spin in (0, 1):
            for orb in range(9):
                C[2 * orb + spin, 2 * a + spin] = Cspatial[orb, a]
    return C


def _cu2o7_projector(N, full_basis, Cspin):
    """Slater-determinant overlap matrix between full states and the active N-hole space."""
    active_basis = list(itertools.combinations(range(4), N))
    Q = np.zeros((len(full_basis), len(active_basis)))
    for r, state in enumerate(full_basis):
        full_occ = [i for i in range(18) if (state >> i) & 1]
        for c, act_occ in enumerate(active_basis):
            Q[r, c] = np.linalg.det(Cspin[np.ix_(full_occ, act_occ)])
    return Q


def cu2o7_projections(params):
    """Per-eigenstate fixed-orbital projections for Cu2O7, N=1,2,3 (GS first)."""
    Cspin = _cu2o7_spin_matrix(cu2o7_local_orbitals(params))
    out = {}
    for N in (1, 2, 3):
        H, basis = clusters.build_cu2o7(N, params)
        _, v = low_eigs(H, 8)
        Q = _cu2o7_projector(N, basis, Cspin)
        out[N] = np.sum((Q.T @ v) ** 2, axis=0)
    return out
