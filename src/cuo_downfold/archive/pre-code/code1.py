#!/usr/bin/env python3
"""
Cu2O7 adaptive Hamiltonian prototype.

Minimal exact diagonalization of a two-Cu, seven-O copper-oxide bond cluster
in the hole representation. The code compares the full Cu-O model to a
fixed one-band Hubbard projection and to an extended two-site effective
Hamiltonian containing V, density-assisted hopping X, and pair hopping P.

This is a proof-of-principle model, not a production-grade cuprate calculation.
"""

import itertools
import numpy as np
from numpy.linalg import eigh
from scipy.sparse import dok_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import least_squares


def bitcount(x):
    return x.bit_count()


def make_basis(n_spin_orb, N):
    basis = []
    for occ in itertools.combinations(range(n_spin_orb), N):
        s = 0
        for i in occ:
            s |= (1 << i)
        basis.append(s)
    return basis, {s: i for i, s in enumerate(basis)}


def fermion_apply_annihilate(state, p):
    if ((state >> p) & 1) == 0:
        return None, 0
    nbelow = bitcount(state & ((1 << p) - 1))
    sign = -1 if (nbelow % 2) else 1
    return state & ~(1 << p), sign


def fermion_apply_create(state, p):
    if ((state >> p) & 1) == 1:
        return None, 0
    nbelow = bitcount(state & ((1 << p) - 1))
    sign = -1 if (nbelow % 2) else 1
    return state | (1 << p), sign


def apply_cdag_c(state, p, q):
    s1, sign1 = fermion_apply_annihilate(state, q)
    if s1 is None:
        return None, 0
    s2, sign2 = fermion_apply_create(s1, p)
    if s2 is None:
        return None, 0
    return s2, sign1 * sign2


def apply_ops(state, ops):
    """Apply a product of fermion operators.

    ops are given left-to-right, e.g. c0^dag c1 is
    [('create',0), ('ann',1)]. Rightmost acts first.
    """
    s = state
    sign = 1
    for typ, p in reversed(ops):
        if typ == "ann":
            s2, sg = fermion_apply_annihilate(s, p)
        else:
            s2, sg = fermion_apply_create(s, p)
        if s2 is None:
            return None, 0
        s = s2
        sign *= sg
    return s, sign


def build_cu2o7_hamiltonian(N, params):
    """Build full Cu2O7 Hamiltonian in hole representation.

    Spatial orbital indices:
      0 d0, 1 d1,
      2 O_left, 3 O_bridge, 4 O_right,
      5 O_up0, 6 O_down0, 7 O_up1, 8 O_down1.

    Spin orbital index = 2*spatial + spin.
    """
    n_spatial = 9
    n_spin = 2 * n_spatial

    eps_d = params.get("eps_d", 0.0)
    eps_p = params.get("Delta", 3.0)
    t_pd = params.get("t_pd", 1.0)
    t_pp = params.get("t_pp", 0.3)
    U_d = params.get("U_d", 8.0)
    U_p = params.get("U_p", 4.0)
    V_pd = params.get("V_pd", 0.5)

    basis, index = make_basis(n_spin, N)
    H = dok_matrix((len(basis), len(basis)), dtype=float)

    eps = [eps_d, eps_d] + [eps_p] * 7
    pd_bonds = [(0, 2), (0, 3), (0, 5), (0, 6),
                (1, 3), (1, 4), (1, 7), (1, 8)]

    for col, state in enumerate(basis):
        e = 0.0
        for orb in range(n_spatial):
            n = ((state >> (2 * orb)) & 1) + ((state >> (2 * orb + 1)) & 1)
            e += eps[orb] * n

        # on-site Hubbard interactions
        for orb, U in [(0, U_d), (1, U_d)] + [(o, U_p) for o in range(2, 9)]:
            if ((state >> (2 * orb)) & 1) and ((state >> (2 * orb + 1)) & 1):
                e += U

        # nearest Cu-O density interaction
        for d, o in pd_bonds:
            nd = ((state >> (2 * d)) & 1) + ((state >> (2 * d + 1)) & 1)
            no = ((state >> (2 * o)) & 1) + ((state >> (2 * o + 1)) & 1)
            e += V_pd * nd * no

        H[col, col] = e

    # Cu-O hopping signs follow a simple p_sigma/d_x2-y2 convention.
    hops = []
    hops += [(0, 2, -t_pd), (0, 3, +t_pd), (0, 5, -t_pd), (0, 6, +t_pd)]
    hops += [(1, 3, -t_pd), (1, 4, +t_pd), (1, 7, -t_pd), (1, 8, +t_pd)]

    # O-O hoppings around each Cu plaquette.
    pp_bonds = [(2, 5), (2, 6), (3, 5), (3, 6),
                (3, 7), (3, 8), (4, 7), (4, 8)]
    for i, j in pp_bonds:
        hops.append((i, j, t_pp))

    for i, j, t in hops:
        for spin in [0, 1]:
            p = 2 * i + spin
            q = 2 * j + spin
            for col, state in enumerate(basis):
                ns, sg = apply_cdag_c(state, p, q)
                if ns is not None and ns in index:
                    H[index[ns], col] += t * sg
                ns, sg = apply_cdag_c(state, q, p)
                if ns is not None and ns in index:
                    H[index[ns], col] += t * sg

    return H.tocsr(), basis


def low_eigs(H, k=8):
    dim = H.shape[0]
    if dim <= 400:
        w, v = np.linalg.eigh(H.toarray())
        return w[:min(k, dim)], v[:, :min(k, dim)]
    kk = min(k, dim - 2)
    w, v = eigsh(H, k=kk, which="SA", tol=1e-10, maxiter=10000)
    idx = np.argsort(w)
    return w[idx], v[:, idx]


def local_active_orbitals(params):
    """Construct two orthonormal Cu-centered one-band orbitals.

    Each Cu-centered active orbital is taken from a local CuO4 one-hole
    diagonalization, then the two overlapping cluster orbitals are
    symmetrically orthonormalized.
    """
    Delta = params.get("Delta", 3.0)
    t_pd = params.get("t_pd", 1.0)

    h = np.zeros((5, 5))
    for i in range(1, 5):
        h[i, i] = Delta

    # local order: left/right/up/down with d_x2-y2 / p_sigma signs
    signs = np.array([-1, +1, -1, +1], dtype=float)
    for a, s in enumerate(signs, start=1):
        h[0, a] = h[a, 0] = s * t_pd

    w, v = eigh(h)
    phi = v[:, 0]
    if phi[0] < 0:
        phi = -phi

    c0 = np.zeros(9)
    c1 = np.zeros(9)

    # Cu0: d0, O_left, O_bridge, O_up0, O_down0
    c0[0] = phi[0]
    c0[2] = phi[1]
    c0[3] = phi[2]
    c0[5] = phi[3]
    c0[6] = phi[4]

    # Cu1: d1, O_bridge, O_right, O_up1, O_down1
    c1[1] = phi[0]
    c1[3] = phi[1]
    c1[4] = phi[2]
    c1[7] = phi[3]
    c1[8] = phi[4]

    C = np.stack([c0, c1], axis=1)
    S = C.T @ C
    evals, evecs = eigh(S)
    Sinvhalf = evecs @ np.diag(1 / np.sqrt(evals)) @ evecs.T
    Corth = C @ Sinvhalf
    return Corth, phi, S


def active_spin_matrix(Cspatial):
    C = np.zeros((18, 4))
    for a in range(2):
        for spin in [0, 1]:
            col = 2 * a + spin
            for orb in range(9):
                C[2 * orb + spin, col] = Cspatial[orb, a]
    return C


def projection_matrix_to_active(N, full_basis, Cspin):
    active_basis = list(itertools.combinations(range(4), N))
    Q = np.zeros((len(full_basis), len(active_basis)))
    for r, state in enumerate(full_basis):
        full_occ = [i for i in range(18) if (state >> i) & 1]
        for c, act_occ in enumerate(active_basis):
            Q[r, c] = np.linalg.det(Cspin[np.ix_(full_occ, act_occ)])
    return Q


def build_effective_two_site(N, params_eff, extended=False):
    eps = params_eff.get("eps", 0.0)
    t = params_eff.get("t", 1.0)
    U = params_eff.get("U", 0.0)
    V = params_eff.get("V", 0.0)
    X = params_eff.get("X", 0.0)
    P = params_eff.get("P", 0.0)

    basis, index = make_basis(4, N)
    H = dok_matrix((len(basis), len(basis)), dtype=float)

    def n_site(state, site):
        return ((state >> (2 * site)) & 1) + ((state >> (2 * site + 1)) & 1)

    for col, state in enumerate(basis):
        e = eps * bitcount(state)
        for site in [0, 1]:
            if ((state >> (2 * site)) & 1) and ((state >> (2 * site + 1)) & 1):
                e += U
        if extended:
            e += V * n_site(state, 0) * n_site(state, 1)
        H[col, col] = e

    for spin in [0, 1]:
        p0 = spin
        p1 = 2 + spin
        for col, state in enumerate(basis):
            n0bar = (state >> (1 - spin)) & 1
            n1bar = (state >> (2 + (1 - spin))) & 1
            coeff = -t
            if extended:
                coeff += X * (n0bar + n1bar)
            for p, q in [(p0, p1), (p1, p0)]:
                ns, sg = apply_cdag_c(state, p, q)
                if ns is not None and ns in index:
                    H[index[ns], col] += coeff * sg

    if extended:
        ops1 = [("create", 0), ("create", 1), ("ann", 3), ("ann", 2)]
        ops2 = [("create", 2), ("create", 3), ("ann", 1), ("ann", 0)]
        for col, state in enumerate(basis):
            for ops in [ops1, ops2]:
                ns, sg = apply_ops(state, ops)
                if ns is not None and ns in index:
                    H[index[ns], col] += P * sg

    return H.tocsr(), basis


def eff_energies(par, Ns=(1, 2, 3), extended=False):
    keys = ["eps", "t", "U", "V", "X", "P"] if extended else ["eps", "t", "U"]
    params_eff = dict(zip(keys, par))
    out = {}
    for N in Ns:
        H, _ = build_effective_two_site(N, params_eff, extended=extended)
        out[N] = np.sort(np.linalg.eigvalsh(H.toarray()))
    return out


def run():
    params = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3,
              "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}

    Csp, phi, S = local_active_orbitals(params)
    Cspin = active_spin_matrix(Csp)

    full_targets = {}
    projections = {}
    dims = {}
    for N in [1, 2, 3]:
        H, basis = build_cu2o7_hamiltonian(N, params)
        w, v = low_eigs(H, k=8)
        Q = projection_matrix_to_active(N, basis, Cspin)
        proj = np.sum((Q.T @ v) ** 2, axis=0)
        full_targets[N] = w
        projections[N] = proj
        dims[N] = len(basis)

    target12 = np.concatenate([full_targets[1][:4], full_targets[2][:4]])

    def residual_std(par):
        ens = eff_energies(par, [1, 2], extended=False)
        pred = np.concatenate([ens[1][:4], ens[2][:4]])
        return pred - target12

    res = least_squares(residual_std, x0=np.array([-0.9, 0.2, 4.0]), max_nfev=20000)
    par_std = res.x
    ens_std = eff_energies(par_std, [1, 2, 3], extended=False)

    target123 = np.concatenate([full_targets[1][:4], full_targets[2][:4], full_targets[3][:4]])

    def residual_ext(par):
        ens = eff_energies(par, [1, 2, 3], extended=True)
        pred = np.concatenate([ens[1][:4], ens[2][:4], ens[3][:4]])
        return pred - target123

    best = None
    starts = [
        np.array([par_std[0], par_std[1], par_std[2], 0.2, 0.05, -0.05]),
        np.array([-0.9, 0.2, 4.0, 0.5, 0.1, -0.1]),
        np.array([-1.0, 0.3, 3.0, 0.0, 0.0, 0.0]),
    ]
    for x0 in starts:
        res2 = least_squares(residual_ext, x0=x0, max_nfev=50000)
        if best is None or res2.cost < best.cost:
            best = res2

    par_ext = best.x
    ens_ext = eff_energies(par_ext, [1, 2, 3], extended=True)

    lines = []
    lines.append("Cu2O7 adaptive Hamiltonian prototype")
    lines.append("=" * 50)
    lines.append(f"Full-model parameters: {params}")
    lines.append("")
    lines.append("Local CuO4 one-hole active orbital coefficients")
    lines.append("order: d, O_left, O_right, O_up, O_down")
    lines.append(np.array2string(phi, precision=6, suppress_small=False))
    lines.append(f"Raw overlap between two Cu-centered active orbitals:\n{S}")
    lines.append("")
    for N in [1, 2, 3]:
        lines.append(f"N_h={N}, full Hilbert dimension={dims[N]}")
        lines.append(f"  Full low energies: {np.array2string(full_targets[N][:6], precision=6)}")
        lines.append(f"  Fixed one-band projections: {np.array2string(projections[N][:6], precision=6)}")
        lines.append("")

    lines.append("Standard Hubbard fit to N_h=1,2")
    lines.append(f"  eps={par_std[0]:.6f}, t={par_std[1]:.6f}, U={par_std[2]:.6f}")
    for N in [1, 2, 3]:
        n = min(4, len(ens_std[N]), len(full_targets[N]))
        rmse = np.sqrt(np.mean((ens_std[N][:n] - full_targets[N][:n]) ** 2))
        lines.append(f"  N_h={N} target={np.array2string(full_targets[N][:n], precision=6)}")
        lines.append(f"        Hubbard={np.array2string(ens_std[N][:n], precision=6)}")
        lines.append(f"        RMSE={rmse:.6f}")

    lines.append("")
    lines.append("Extended effective model fit to N_h=1,2,3")
    lines.append("Hamiltonian terms: eps, t, U, V, density-assisted hopping X, pair hopping P")
    lines.append(f"  eps={par_ext[0]:.6f}, t={par_ext[1]:.6f}, U={par_ext[2]:.6f}, V={par_ext[3]:.6f}, X={par_ext[4]:.6f}, P={par_ext[5]:.6f}")
    for N in [1, 2, 3]:
        n = min(4, len(ens_ext[N]), len(full_targets[N]))
        rmse = np.sqrt(np.mean((ens_ext[N][:n] - full_targets[N][:n]) ** 2))
        lines.append(f"  N_h={N} target={np.array2string(full_targets[N][:n], precision=6)}")
        lines.append(f"        Extended={np.array2string(ens_ext[N][:n], precision=6)}")
        lines.append(f"        RMSE={rmse:.6e}")

    text = "\n".join(lines)
    print(text)
    return text


if __name__ == "__main__":
    run()