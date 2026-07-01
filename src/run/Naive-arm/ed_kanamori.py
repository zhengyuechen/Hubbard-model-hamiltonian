"""Atomic-limit exact diagonalization of the 2-orbital Kanamori interaction.

Single physical site, orbitals {alpha, beta} with on-site offset Delta on beta.
4 spin-orbitals -> 16-dim Fock space. We compare the FULL rotationally-invariant
Kanamori Hamiltonian against the density-density-only ("Ising") truncation that
keeps U, U', J in the n-n channel but drops spin-flip and pair-hopping. Goal:
show the local moment (S=1 Hund triplet at n=2) and what the Ising truncation
gets wrong (triplet degeneracy, singlet energy, pair fluctuations).
"""
import numpy as np
import itertools

U, J = 3.0, 0.60
Up = U - 2 * J          # 1.8, the rotationally-invariant relation (matches given U'=1.8)
Delta = 0.50
eps = {0: 0.0, 1: Delta}   # orbital 0 = alpha, 1 = beta

# spin-orbital index = orb*2 + spin  (spin 0=up,1=down)
def idx(orb, spin): return orb * 2 + spin
NORB, NSPIN, NSO = 2, 2, 4
states = list(range(1 << NSO))   # 16 Fock states as bitmasks

def occ(state, p): return (state >> p) & 1
def count_below(state, p): return bin(state & ((1 << p) - 1)).count("1")

def cdag(state, p):
    """Apply c^dagger_p; return (sign, new_state) or (0, None) if occupied."""
    if occ(state, p): return 0, None
    sign = -1 if (count_below(state, p) & 1) else 1
    return sign, state | (1 << p)

def cann(state, p):
    """Apply c_p; return (sign, new_state) or (0, None) if empty."""
    if not occ(state, p): return 0, None
    sign = -1 if (count_below(state, p) & 1) else 1
    return sign, state & ~(1 << p)

def apply_term(coeff, ops, state):
    """ops = list of ('c'/'cd', p) applied right-to-left. Return list of (amp,new)."""
    sign, s = 1, state
    for kind, p in reversed(ops):
        sgn, s = (cann(s, p) if kind == "c" else cdag(s, p))
        if sgn == 0: return []
        sign *= sgn
    return [(coeff * sign, s)]

dim = len(states)
index = {s: i for i, s in enumerate(states)}

def build(full=True):
    H = np.zeros((dim, dim))
    for s in states:
        i = index[s]
        # --- one-body: orbital energies ---
        for orb in range(NORB):
            for sp in range(NSPIN):
                if occ(s, idx(orb, sp)):
                    H[i, i] += eps[orb]
        # --- intra-orbital U ---
        for orb in range(NORB):
            if occ(s, idx(orb, 0)) and occ(s, idx(orb, 1)):
                H[i, i] += U
        # --- inter-orbital density-density ---
        # antiparallel spins: U' ; parallel spins: U'-J
        nA_up, nA_dn = occ(s, idx(0, 0)), occ(s, idx(0, 1))
        nB_up, nB_dn = occ(s, idx(1, 0)), occ(s, idx(1, 1))
        H[i, i] += Up * (nA_up * nB_dn + nA_dn * nB_up)
        H[i, i] += (Up - J) * (nA_up * nB_up + nA_dn * nB_dn)
        if full:
            # --- spin-flip: -J c+_{A up} c_{A dn} c+_{B dn} c_{B up} + (A<->B) ---
            for (a, b) in [(0, 1), (1, 0)]:
                for (amp, ns) in apply_term(-J, [("cd", idx(a, 0)), ("c", idx(a, 1)),
                                                 ("cd", idx(b, 1)), ("c", idx(b, 0))], s):
                    H[index[ns], i] += amp
            # --- pair-hopping: +J c+_{A up} c+_{A dn} c_{B dn} c_{B up} + (A<->B) ---
            for (a, b) in [(0, 1), (1, 0)]:
                for (amp, ns) in apply_term(+J, [("cd", idx(a, 0)), ("cd", idx(a, 1)),
                                                 ("c", idx(b, 1)), ("c", idx(b, 0))], s):
                    H[index[ns], i] += amp
    return H

# total particle number and S^2 operators (diagonal-ish helpers)
def Nop():
    N = np.zeros(dim)
    for s in states:
        N[index[s]] = bin(s).count("1")
    return N

def S2_matrix():
    """Total spin-squared operator S^2 = Sz^2 + (S+ S- + S- S+)/2 in Fock basis."""
    S2 = np.zeros((dim, dim))
    # Sz
    Sz = np.zeros(dim)
    for s in states:
        up = occ(s, idx(0, 0)) + occ(s, idx(1, 0))
        dn = occ(s, idx(0, 1)) + occ(s, idx(1, 1))
        Sz[index[s]] = 0.5 * (up - dn)
    for i in range(dim):
        S2[i, i] += Sz[i] ** 2
    # S+ S- and S- S+ : S+ = sum_orb c+_{up} c_{dn}
    def Splus(state):
        out = []
        for orb in range(NORB):
            for (amp, ns) in apply_term(1.0, [("cd", idx(orb, 0)), ("c", idx(orb, 1))], state):
                out.append((amp, ns))
        return out
    def Sminus(state):
        out = []
        for orb in range(NORB):
            for (amp, ns) in apply_term(1.0, [("cd", idx(orb, 1)), ("c", idx(orb, 0))], state):
                out.append((amp, ns))
        return out
    for s in states:
        i = index[s]
        # 0.5*(S+ S- + S- S+)
        for (a1, m1) in Sminus(s):
            for (a2, m2) in Splus(m1):
                S2[index[m2], i] += 0.5 * a1 * a2
        for (a1, m1) in Splus(s):
            for (a2, m2) in Sminus(m1):
                S2[index[m2], i] += 0.5 * a1 * a2
    return S2

N = Nop()
S2 = S2_matrix()

for full in (True, False):
    tag = "FULL Kanamori" if full else "Ising (n-n only)"
    H = build(full)
    print(f"\n===== {tag} =====")
    for Ntarget in (1, 2, 3):
        sub = [i for i in range(dim) if abs(N[i] - Ntarget) < 1e-9]
        Hs = H[np.ix_(sub, sub)]
        w, v = np.linalg.eigh(Hs)
        # S^2 expectation of ground manifold
        S2s = S2[np.ix_(sub, sub)]
        e0 = w[0]
        deg = int(np.sum(np.abs(w - e0) < 1e-7))
        gs = v[:, 0]
        s2val = gs @ S2s @ gs
        Sval = (-1 + np.sqrt(1 + 4 * s2val)) / 2
        print(f"  N={Ntarget}: E0={e0:+.3f} eV, deg={deg}, <S^2>={s2val:.3f} -> S={Sval:.2f}; "
              f"spectrum={np.round(w,3)}")
