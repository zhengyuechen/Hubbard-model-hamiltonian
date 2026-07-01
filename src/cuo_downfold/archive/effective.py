#!/usr/bin/env python3
"""Effective two-site one-band models (standard Hubbard and extended).

Reimplemented self-contained (the exploratory prototypes are archived in
``pre-code/`` and not used). Two sites, one orbital each, four spin-orbitals
(mode = 2*site + spin). The extended model adds nearest-neighbour repulsion V,
density-assisted hopping X, and pair hopping P:

  H = eps*n + U*n_up*n_dn (per site)
      + [V*n0*n1] + sum_sigma (-t + X*(n0,-sigma + n1,-sigma)) c†_sigma c_sigma
      + [P (c†_0up c†_0dn c_1dn c_1up + h.c.)]

These are the models the prototypes *fit* to the exact cluster spectrum; the
identifiability analysis uses them to show the fitted X, P are not determined by
the spectrum.
"""

import numpy as np

from cuo_downfold.models.clusters import make_basis, apply_cdag_c, _annihilate, _create


def _apply_ops(state, ops):
    """Apply a product of fermion operators (rightmost acts first).

    ops is a list like [("create", 0), ("ann", 3)]. Returns (state, sign) or
    (None, 0) if any factor annihilates the state.
    """
    s, sign = state, 1
    for typ, p in reversed(ops):
        s2, sg = (_annihilate(s, p) if typ == "ann" else _create(s, p))
        if s2 is None:
            return None, 0
        s, sign = s2, sign * sg
    return s, sign


def build_effective(N, pars, extended=False):
    """Two-site effective Hamiltonian in the N-hole sector. Returns (H_dense, basis)."""
    eps = pars.get("eps", 0.0)
    t = pars.get("t", 1.0)
    U = pars.get("U", 0.0)
    V = pars.get("V", 0.0)
    X = pars.get("X", 0.0)
    P = pars.get("P", 0.0)

    basis, index = make_basis(4, N)
    H = np.zeros((len(basis), len(basis)), dtype=float)

    def n_site(state, site):
        return ((state >> (2 * site)) & 1) + ((state >> (2 * site + 1)) & 1)

    for col, state in enumerate(basis):
        e = eps * int(state).bit_count()
        for site in (0, 1):
            if ((state >> (2 * site)) & 1) and ((state >> (2 * site + 1)) & 1):
                e += U
        if extended:
            e += V * n_site(state, 0) * n_site(state, 1)
        H[col, col] = e

    for spin in (0, 1):
        p0, p1 = spin, 2 + spin
        for col, state in enumerate(basis):
            n0bar = (state >> (1 - spin)) & 1
            n1bar = (state >> (2 + (1 - spin))) & 1
            coeff = -t + (X * (n0bar + n1bar) if extended else 0.0)
            for p, q in ((p0, p1), (p1, p0)):
                ns, sg = apply_cdag_c(state, p, q)
                if ns is not None and ns in index:
                    H[index[ns], col] += coeff * sg

    if extended:
        ops1 = [("create", 0), ("create", 1), ("ann", 3), ("ann", 2)]
        ops2 = [("create", 2), ("create", 3), ("ann", 1), ("ann", 0)]
        for col, state in enumerate(basis):
            for ops in (ops1, ops2):
                ns, sg = _apply_ops(state, ops)
                if ns is not None and ns in index:
                    H[index[ns], col] += P * sg

    return H, basis


def effective_energies(par, Ns=(1, 2, 3), extended=False):
    """Sorted eigenvalues of the effective model for each hole number in Ns.

    `par` is the ordered parameter vector matching the standard/extended key set,
    so it plugs directly into a least-squares fit against exact-cluster targets.
    """
    keys = ["eps", "t", "U", "V", "X", "P"] if extended else ["eps", "t", "U"]
    pars = dict(zip(keys, par))
    return {N: np.sort(np.linalg.eigvalsh(build_effective(N, pars, extended)[0])) for N in Ns}
