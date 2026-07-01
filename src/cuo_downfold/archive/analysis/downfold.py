#!/usr/bin/env python3
"""Projection (canonical / Löwdin) downfolding and identifiable operator extraction.

This replaces eigenvalue-fitting, which an identifiability scan proved ill-posed
(pair hopping P spans -2.9..+3.0 across equally-good fits). Here the effective
one-band Hamiltonian is constructed by *projection*:

  1. take the lowest exact cluster eigenstates of each charge sector,
  2. project them onto the fixed one-band active space and Löwdin-orthonormalize,
  3. H_eff = sum_n E_n |chi_n><chi_n|  (des Cloizeaux canonical effective Hamiltonian),
     which reproduces the exact low-energy spectrum and is a definite matrix.

The effective couplings (t, U, V, X, P, J, ...) are then read off as a linear
decomposition of that matrix in an operator dictionary -- i.e. matrix elements,
not a spectral fit -- so they are uniquely determined (identifiable).
"""

import numpy as np

from cuo_downfold.models import clusters
from cuo_downfold.archive.analysis import fixed_orbital as fo
from cuo_downfold.archive.analysis.orbital_diagnostic import popcount, create, annihilate


# --- effective one-band operator dictionary on the 2-site active Fock space ---
# active spin-orbital mode = 2*site + spin ; site in {0,1}, spin 0=up,1=down.

def _apply_ops(state, ops):
    """Apply a product of fermion ops [('cre'/'ann', mode), ...]; rightmost acts first."""
    s, sg = state, 1
    for typ, p in reversed(ops):
        s2, g = (annihilate(s, p) if typ == "ann" else create(s, p))
        if s2 is None:
            return None, 0
        s, sg = s2, sg * g
    return s, sg


def operator_matrix(N, kind):
    """Hermitian matrix of a named effective operator in the N-hole active-det basis.

    Kinds: const, eps (number), t (hop), U (Hubbard), V (nn repulsion),
    X (density-assisted hop), P (pair hop), J (spin exchange S_i.S_j).
    """
    basis, index = clusters.make_basis(4, N)
    d = len(basis)
    M = np.zeros((d, d))

    def occ(s, m):
        return (s >> m) & 1

    for col, s in enumerate(basis):
        n0 = occ(s, 0) + occ(s, 1)
        n1 = occ(s, 2) + occ(s, 3)
        if kind == "const":
            M[col, col] += 1.0
        elif kind == "eps":
            M[col, col] += n0 + n1
        elif kind == "U":
            M[col, col] += occ(s, 0) * occ(s, 1) + occ(s, 2) * occ(s, 3)
        elif kind == "V":
            M[col, col] += n0 * n1
        elif kind == "J":  # S_0 . S_1 = Sz Sz + 1/2 (S+ S- + S- S+)
            sz0 = 0.5 * (occ(s, 0) - occ(s, 1))
            sz1 = 0.5 * (occ(s, 2) - occ(s, 3))
            M[col, col] += sz0 * sz1
            for (a, b) in (((0, 1), (3, 2)), ((1, 0), (2, 3))):  # S+_0 S-_1 and S-_0 S+_1 style
                ns, sg = _apply_ops(s, [("cre", a[0]), ("ann", a[1]), ("cre", b[0]), ("ann", b[1])])
                if ns is not None and ns in index:
                    M[index[ns], col] += 0.5 * sg
        elif kind == "t":
            for spin in (0, 1):
                p, q = spin, 2 + spin
                for x, y in ((p, q), (q, p)):
                    ns, sg = clusters.apply_cdag_c(s, x, y)
                    if ns is not None and ns in index:
                        M[index[ns], col] += sg
        elif kind == "X":  # (n_{0,-s}+n_{1,-s}) c^dag_{0s} c_{1s} + h.c.
            for spin in (0, 1):
                p, q = spin, 2 + spin
                fac = occ(s, 1 - spin) + occ(s, 2 + (1 - spin))
                if fac:
                    for x, y in ((p, q), (q, p)):
                        ns, sg = clusters.apply_cdag_c(s, x, y)
                        if ns is not None and ns in index:
                            M[index[ns], col] += fac * sg
        elif kind == "P":  # c^dag_0up c^dag_0dn c_1dn c_1up + h.c.
            for ops in ([("cre", 0), ("cre", 1), ("ann", 3), ("ann", 2)],
                        [("cre", 2), ("cre", 3), ("ann", 1), ("ann", 0)]):
                ns, sg = _apply_ops(s, ops)
                if ns is not None and ns in index:
                    M[index[ns], col] += sg
        else:
            raise ValueError(kind)

    return 0.5 * (M + M.T)  # enforce Hermiticity (symmetric here)


# --- canonical projection downfolding -------------------------------------

def canonical_blocks(builder, Cspin, sectors):
    """Canonical effective one-band Hamiltonian block per charge sector.

    Returns {N: (H_eff_block, exact_eigenvalues, min_overlap_eigval)}. The block is
    in the N-hole active-determinant basis; min_overlap_eigval is the smallest
    eigenvalue of the projected-state overlap matrix (near 0 => the fixed basis
    cannot represent that sector, i.e. the downfolding is breaking down).
    """
    out = {}
    for N in sectors:
        H, basis = builder(N)
        d = len(list(clusters.make_basis(4, N)[0]))
        w, v = fo.low_eigs(H, d)
        Q = fo._cu2o7_projector(N, basis, Cspin)      # full x d, columns = active dets
        A = Q.T @ v[:, :d]                              # d x d, column n = projection of psi_n
        Smat = A.T @ A
        ev, U = np.linalg.eigh(Smat)
        ev_clipped = np.clip(ev, 1e-12, None)
        Sinvhalf = U @ np.diag(1.0 / np.sqrt(ev_clipped)) @ U.T
        C = A @ Sinvhalf
        Heff = C @ np.diag(w[:d]) @ C.T
        out[N] = (0.5 * (Heff + Heff.T), w[:d], float(ev.min()))
    return out


def extract_couplings(blocks, dictionary):
    """Least-squares decomposition of the H_eff blocks in the operator dictionary.

    Matches the full matrix elements (all sectors at once), so the couplings are
    uniquely determined. Returns (couplings dict, residual_norm, rel_residual).
    """
    cols, target = [], []
    op_vecs = {name: [] for name in dictionary}
    for N, (Heff, _, _) in blocks.items():
        target.append(Heff.ravel())
        for name in dictionary:
            op_vecs[name].append(operator_matrix(N, name).ravel())
    h = np.concatenate(target)
    Mmat = np.column_stack([np.concatenate(op_vecs[name]) for name in dictionary])
    g, *_ = np.linalg.lstsq(Mmat, h, rcond=None)
    resid = float(np.linalg.norm(Mmat @ g - h))
    rel = resid / float(np.linalg.norm(h))
    return dict(zip(dictionary, g)), resid, rel


def complexity(couplings, t_ref, eps, counted, weighted=False):
    """Complexity metric C = (#local states per site) + operator term.

    Indicator form: count operators with |coupling|/t_ref > eps. Weighted form:
    sum of |coupling|/t_ref over the counted operators. Local states per site = 4.
    """
    op_term = 0.0
    for name in counted:
        r = abs(couplings.get(name, 0.0)) / t_ref
        op_term += (r if weighted else (1.0 if r > eps else 0.0))
    return 4 + op_term
