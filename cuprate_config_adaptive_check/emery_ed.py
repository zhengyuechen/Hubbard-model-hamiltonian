"""Sparse exact diagonalization for Emery (three-band) Cu-O clusters, hole rep.
General builder over a geometry (Cu list, O list, Cu-O bonds). t_pp=0 so all t_pd
signs are gauge-removable (uniform +t_pd); AF superexchange / ZRS arise from U_d.
Calibration checks live in the driver (parent 2-hole state must be a spin singlet).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from itertools import combinations


class Emery:
    def __init__(self, n_cu, o_list, bonds, Delta, tpd=1.0, Ud=8.0, Up=4.0, Vpd=1.0):
        """n_cu Cu (spatial 0..n_cu-1) + len(o_list) O (spatial n_cu..).
        bonds: list of (cu_spatial, o_spatial) Cu-O hopping bonds.
        Cu hole energy 0, O hole energy Delta."""
        self.ncu = n_cu
        self.nsp = n_cu + len(o_list)        # spatial orbitals
        self.n = 2 * self.nsp                 # spin-orbitals
        self.is_cu = [i < n_cu for i in range(self.nsp)]
        self.eps = [0.0] * n_cu + [Delta] * len(o_list)
        self.bonds = bonds
        self.tpd, self.Ud, self.Up, self.Vpd = tpd, Ud, Up, Vpd

    def so(self, spatial, spin):
        return 2 * spatial + spin

    def _basis(self, nh):
        states = [sum(1 << p for p in c) for c in combinations(range(self.n), nh)]
        index = {s: i for i, s in enumerate(states)}
        return states, index

    @staticmethod
    def _occ(state, p):
        return (state >> p) & 1

    @staticmethod
    def _sign(state, p):
        return -1.0 if bin(state & ((1 << p) - 1)).count("1") & 1 else 1.0

    def _hop_to(self, state, p, q):
        """c^dag_p c_q |state> ; return (sign, newstate) or None."""
        if not self._occ(state, q):
            return None
        s1 = self._sign(state, q); s = state & ~(1 << q)
        if self._occ(s, p):
            return None
        s2 = self._sign(s, p); s = s | (1 << p)
        return s1 * s2, s

    def build(self, nh):
        states, index = self._basis(nh)
        D = len(states)
        rows, cols, vals = [], [], []
        for i, st in enumerate(states):
            # diagonal: site energies, U, V
            diag = 0.0
            for sp_ in range(self.nsp):
                nu = self._occ(st, self.so(sp_, 0)); nd = self._occ(st, self.so(sp_, 1))
                diag += self.eps[sp_] * (nu + nd)
                if self.is_cu[sp_]:
                    diag += self.Ud * nu * nd
                else:
                    diag += self.Up * nu * nd
            for (cu, o) in self.bonds:
                ncu = self._occ(st, self.so(cu, 0)) + self._occ(st, self.so(cu, 1))
                no = self._occ(st, self.so(o, 0)) + self._occ(st, self.so(o, 1))
                diag += self.Vpd * ncu * no
            if diag:
                rows.append(i); cols.append(i); vals.append(diag)
            # off-diagonal: Cu-O hopping (both spins)
            for (cu, o) in self.bonds:
                for spin in (0, 1):
                    p = self.so(cu, spin); q = self.so(o, spin)
                    for (a, b) in ((p, q), (q, p)):
                        res = self._hop_to(st, a, b)
                        if res is not None:
                            sgn, ns = res
                            j = index.get(ns)
                            if j is not None:
                                rows.append(j); cols.append(i)
                                vals.append(self.tpd * sgn)
        H = sp.csr_matrix((vals, (rows, cols)), shape=(D, D))
        return H, states, index

    def low(self, nh, k=6):
        H, states, index = self.build(nh)
        D = H.shape[0]
        k = min(k, D - 1) if D > 1 else 1
        if D <= 1:
            return np.array([H[0, 0] if D == 1 else 0.0]), None, states
        if D < 50:
            w, v = np.linalg.eigh(H.toarray())
            return w[:k], v[:, :k], states
        w, v = eigsh(H, k=k, which="SA")
        o = np.argsort(w)
        return w[o], v[:, o], states

    def spin_corr(self, vec, states, A, B):
        """<S_A . S_B> for spatial sites A,B given an eigenvector."""
        idx = {s: i for i, s in enumerate(states)}
        Au, Ad = self.so(A, 0), self.so(A, 1)
        Bu, Bd = self.so(B, 0), self.so(B, 1)
        # Sz Sz
        val = 0.0
        for i, st in enumerate(states):
            szA = 0.5 * (self._occ(st, Au) - self._occ(st, Ad))
            szB = 0.5 * (self._occ(st, Bu) - self._occ(st, Bd))
            val += szA * szB * abs(vec[i]) ** 2
        # S+ S- + S- S+ : 0.5*(SpA SmB + SmA SpB)
        flip = 0.0
        for i, st in enumerate(states):
            # SpA SmB: A gains up loses dn, B loses up gains dn
            for (pu, pd, qu, qd) in [(Au, Ad, Bu, Bd), (Bu, Bd, Au, Ad)]:
                # S+_X = c^dag_{X up} c_{X dn}; S-_Y = c^dag_{Y dn} c_{Y up}
                r1 = self._hop_to(st, qd, qu)  # S-_Y on Y
                if r1 is None:
                    continue
                s1, st1 = r1
                r2 = self._hop_to(st1, pu, pd)  # S+_X on X
                if r2 is None:
                    continue
                s2, st2 = r2
                j = idx.get(st2)
                if j is not None:
                    flip += 0.5 * s1 * s2 * (vec[j] * vec[i])
        return val + flip
