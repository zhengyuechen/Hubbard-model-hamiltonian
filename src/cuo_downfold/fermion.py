"""Fermionic second-quantization operators on a finite Fock space.

The many-body Hilbert space spans all 2**n_modes occupation-number basis
states, where ``n_modes`` counts spin-orbitals. A basis state is encoded as an
integer whose bit ``k`` (value ``1 << k``) is the occupation of mode ``k``.

Fermionic anticommutation is enforced with the Jordan-Wigner convention: the
creation operator on mode ``k`` carries a sign ``(-1)**p`` where ``p`` is the
number of occupied modes with index below ``k``. Modes are ordered 0, 1, 2, ...
"""
import numpy as np
import scipy.sparse as sp


def creation(k, n_modes):
    """Return the creation operator on mode ``k`` as a sparse matrix.

    Acting on an occupation state, it vanishes if mode ``k`` is already
    occupied and otherwise sets bit ``k`` with the Jordan-Wigner sign for the
    occupied modes ordered before ``k``.
    """
    dim = 1 << n_modes
    below_mask = (1 << k) - 1  # bits for modes 0..k-1
    rows, cols, vals = [], [], []
    for state in range(dim):
        if (state >> k) & 1:
            continue  # mode k already occupied -> annihilated
        sign = -1.0 if bin(state & below_mask).count("1") & 1 else 1.0
        target = state | (1 << k)
        rows.append(target)
        cols.append(state)
        vals.append(sign)
    return sp.csr_matrix((vals, (rows, cols)), shape=(dim, dim))


def annihilation(k, n_modes):
    """Return the annihilation operator on mode ``k`` (Hermitian conjugate of creation)."""
    return creation(k, n_modes).transpose().tocsr()


def number(k, n_modes):
    """Return the number operator ``n_k = c_k^dagger c_k`` as a sparse diagonal matrix."""
    dim = 1 << n_modes
    diag = np.array([(state >> k) & 1 for state in range(dim)], dtype=float)
    return sp.diags(diag, format="csr")


def fixed_n_states(n_modes, n_particles):
    """Indices of the occupation-number basis states with exactly ``n_particles`` filled modes.

    These index into the full 2**n_modes Fock space, so they can slice a Fock-space
    operator down to one particle-number sector (which the Hamiltonians conserve).
    """
    return [s for s in range(1 << n_modes) if bin(s).count("1") == n_particles]


def restrict(operator, states):
    """Restrict a Fock-space operator to the subspace spanned by ``states``.

    Accepts a sparse or dense operator and returns the dense submatrix on the
    given basis-state indices (e.g. a fixed particle-number sector).
    """
    A = operator.toarray() if hasattr(operator, "toarray") else np.asarray(operator)
    idx = np.asarray(states)
    return A[np.ix_(idx, idx)]
