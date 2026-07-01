"""Reusable exact-diagonalization engine for small Cu-O clusters in hole representation,
plus a 2-site one-band effective-model builder. Used by the absorb / failure-map /
new-operator experiments. Verified against limits in the driver scripts.
"""
import numpy as np
from functools import lru_cache


# ----------------------------------------------------------------------
# generic fermion ED on n spin-orbitals (dense; fine up to ~14 spin-orbitals)
# ----------------------------------------------------------------------
def _sign(state, p):
    return -1.0 if bin(state & ((1 << p) - 1)).count("1") & 1 else 1.0


def make_ops(n):
    """Return lists Cd, C, Nop of creation/annihilation/number matrices (2^n x 2^n)."""
    dim = 1 << n
    Cd = []
    for p in range(n):
        M = np.zeros((dim, dim))
        for s in range(dim):
            if not (s >> p) & 1:
                t = s | (1 << p)
                M[t, s] = _sign(s, p)
        Cd.append(M)
    C = [m.T.copy() for m in Cd]
    Nop = [Cd[p] @ C[p] for p in range(n)]
    return Cd, C, Nop


def hole_number_indices(n):
    """Map total hole number -> list of basis indices."""
    out = {}
    for s in range(1 << n):
        k = bin(s).count("1")
        out.setdefault(k, []).append(s)
    return out


# ----------------------------------------------------------------------
# Cu-O-Cu cluster: spatial 0=Cu_L d, 1=O bridge p_sigma, 2=Cu_R d (hole rep)
#   spin-orbital index = 2*spatial + spin (spin 0=up,1=dn) -> 6 spin-orbitals
# ----------------------------------------------------------------------
@lru_cache(maxsize=4)
def _cuocu_ops():
    return make_ops(6)


def cuocu_H(Delta, tpd=1.0, Ud=8.0, Up=4.0, Vpd=1.0):
    Cd, C, Nop = _cuocu_ops()
    # spin-orbital indices
    dLu, dLd = 0, 1      # Cu_L d up/dn
    Ou, Od = 2, 3        # O up/dn
    dRu, dRd = 4, 5      # Cu_R d up/dn
    H = np.zeros_like(Cd[0])
    # on-site hole energies: Cu d = 0, O = Delta
    H += Delta * (Nop[Ou] + Nop[Od])
    # Cu-O hybridization (both bonds, both spins)
    for (a, b) in [(dLu, Ou), (dLd, Od), (Ou, dRu), (Od, dRd)]:
        H += tpd * (Cd[a] @ C[b] + Cd[b] @ C[a])
    # Hubbard U
    H += Ud * (Nop[dLu] @ Nop[dLd])
    H += Ud * (Nop[dRu] @ Nop[dRd])
    H += Up * (Nop[Ou] @ Nop[Od])
    # nearest-neighbor Cu-O repulsion
    ndL = Nop[dLu] + Nop[dLd]; nO = Nop[Ou] + Nop[Od]; ndR = Nop[dRu] + Nop[dRd]
    H += Vpd * (ndL @ nO + nO @ ndR)
    return H


def low_spectrum(H, hidx, nh, k):
    """Lowest k eigenvalues in the given hole-number sector."""
    idx = hidx[nh]
    sub = H[np.ix_(idx, idx)]
    w = np.linalg.eigvalsh(sub)
    return w[:k]


# ----------------------------------------------------------------------
# 2-site one-band effective model with {eps,t,U,V,X,P} (hole rep)
#   4 spin-orbitals: 0=i up,1=i dn,2=j up,3=j dn
# ----------------------------------------------------------------------
@lru_cache(maxsize=4)
def _oneband_ops():
    return make_ops(4)


def oneband_H(eps, t, U, V, X, P):
    Cd, C, Nop = _oneband_ops()
    iu, id_, ju, jd = 0, 1, 2, 3
    H = np.zeros_like(Cd[0])
    ni = Nop[iu] + Nop[id_]; nj = Nop[ju] + Nop[jd]
    H += eps * (ni + nj)
    # hopping
    hop = (Cd[iu] @ C[ju] + Cd[ju] @ C[iu] + Cd[id_] @ C[jd] + Cd[jd] @ C[id_])
    H += -t * hop
    # Hubbard U, nn V
    H += U * (Nop[iu] @ Nop[id_] + Nop[ju] @ Nop[jd])
    H += V * (ni @ nj)
    # density-assisted hopping X: (n_{i,-s}+n_{j,-s}) (c^dag_{is} c_{js} + h.c.)
    da_up = (Nop[id_] + Nop[jd]) @ (Cd[iu] @ C[ju] + Cd[ju] @ C[iu])
    da_dn = (Nop[iu] + Nop[ju]) @ (Cd[id_] @ C[jd] + Cd[jd] @ C[id_])
    H += X * (da_up + da_dn)
    # pair hopping P
    pair = Cd[iu] @ Cd[id_] @ C[jd] @ C[ju]
    H += P * (pair + pair.T)
    return H


def oneband_spectrum(params, k_by_sector):
    """Return dict nh -> lowest k eigenvalues for the one-band model."""
    eps, t, U, V, X, P = params
    H = oneband_H(eps, t, U, V, X, P)
    hidx = hole_number_indices(4)
    out = {}
    for nh, k in k_by_sector.items():
        idx = hidx[nh]
        sub = H[np.ix_(idx, idx)]
        w = np.linalg.eigvalsh(sub)
        out[nh] = w[:k]
    return out
