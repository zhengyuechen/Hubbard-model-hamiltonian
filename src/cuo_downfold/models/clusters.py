#!/usr/bin/env python3
"""Self-contained Cu-O cluster Hamiltonians in the hole representation.

Authored fresh for the deliverable pipeline so that downstream code does not
depend on the exploratory prototypes (now archived in ``pre-code/``). Two
clusters are provided:

  build_cu2o7                  -- Cu2O7: 2 Cu d + 7 O p (18 spin-orbitals), the
                                  explicit-oxygen three-band-like cluster.
  build_cuo4_dl_two_plaquette  -- two CuO4 plaquettes, each reduced to one Cu d
                                  and one lumped ligand (b1g) orbital (8 spin-orbitals).

Conventions shared with the rest of the pipeline:
  * Hole representation (vacuum = filled d10 p6).
  * A basis state is an integer; bit ``m`` is the occupation of spin-orbital ``m``.
  * Spin-orbital mode index = 2*spatial + spin, with spin 0 = up, 1 = down.
  * Hamiltonians conserve particle number and Sz.
"""

import itertools

import numpy as np
from scipy.sparse import dok_matrix


def make_basis(n_modes, N):
    """All occupation-number basis states (as integers) with exactly N holes.

    Returns (basis_list, index_map) where index_map sends a state integer to its
    row/column position, so a builder's matrix and basis share one ordering.
    """
    basis = []
    for occ in itertools.combinations(range(n_modes), N):
        s = 0
        for i in occ:
            s |= (1 << i)
        basis.append(s)
    return basis, {s: i for i, s in enumerate(basis)}


def _annihilate(state, p):
    """Annihilate a hole in mode p; return (new_state, Jordan-Wigner sign) or (None, 0)."""
    if ((state >> p) & 1) == 0:
        return None, 0
    sign = -1 if (int(state & ((1 << p) - 1)).bit_count() % 2) else 1
    return state & ~(1 << p), sign


def _create(state, p):
    """Create a hole in mode p; return (new_state, Jordan-Wigner sign) or (None, 0)."""
    if ((state >> p) & 1) == 1:
        return None, 0
    sign = -1 if (int(state & ((1 << p) - 1)).bit_count() % 2) else 1
    return state | (1 << p), sign


def apply_cdag_c(state, p, q):
    """Apply c_p^dagger c_q to a basis state; return (new_state, sign) or (None, 0)."""
    s1, sg1 = _annihilate(state, q)
    if s1 is None:
        return None, 0
    s2, sg2 = _create(s1, p)
    if s2 is None:
        return None, 0
    return s2, sg1 * sg2


def build_cu2o7(N, params):
    """Cu2O7 cluster Hamiltonian (18 spin-orbitals) in the N-hole sector.

    Spatial orbitals: 0,1 = Cu d_x2-y2 ; 2,3,4 = in-plane bridging/edge O ;
    5,6,7,8 = the remaining plaquette O. Returns (H_csr, basis_list).
    """
    eps_d = params.get("eps_d", 0.0)
    eps_p = params.get("Delta", 3.0)
    t_pd = params.get("t_pd", 1.0)
    t_pp = params.get("t_pp", 0.3)
    U_d = params.get("U_d", 8.0)
    U_p = params.get("U_p", 4.0)
    V_pd = params.get("V_pd", 0.5)

    n_spatial = 9
    n_spin = 2 * n_spatial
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
        for orb, U in [(0, U_d), (1, U_d)] + [(o, U_p) for o in range(2, 9)]:
            if ((state >> (2 * orb)) & 1) and ((state >> (2 * orb + 1)) & 1):
                e += U
        for d, o in pd_bonds:
            nd = ((state >> (2 * d)) & 1) + ((state >> (2 * d + 1)) & 1)
            no = ((state >> (2 * o)) & 1) + ((state >> (2 * o + 1)) & 1)
            e += V_pd * nd * no
        H[col, col] = e

    hops = [(0, 2, -t_pd), (0, 3, +t_pd), (0, 5, -t_pd), (0, 6, +t_pd),
            (1, 3, -t_pd), (1, 4, +t_pd), (1, 7, -t_pd), (1, 8, +t_pd)]
    pp_bonds = [(2, 5), (2, 6), (3, 5), (3, 6),
                (3, 7), (3, 8), (4, 7), (4, 8)]
    for i, j in pp_bonds:
        hops.append((i, j, t_pp))

    for i, j, t in hops:
        for spin in (0, 1):
            p, q = 2 * i + spin, 2 * j + spin
            for col, state in enumerate(basis):
                for a, b in ((p, q), (q, p)):
                    ns, sg = apply_cdag_c(state, a, b)
                    if ns is not None and ns in index:
                        H[index[ns], col] += t * sg

    return H.tocsr(), basis


def _dl_idx(cell, orb, spin):
    """Spin-orbital index for the d+L two-plaquette model: ((cell*2+orb)*2+spin)."""
    return ((cell * 2 + orb) * 2 + spin)


def build_cuo4_dl_two_plaquette(N, params):
    """Two CuO4 plaquettes reduced to (Cu d + lumped ligand L) each (8 spin-orbitals).

    Spatial orbitals: 0 = d(cell0), 1 = L(cell0), 2 = d(cell1), 3 = L(cell1).
    Returns (H_dense, basis_list).
    """
    ed = params.get("ed", 0.0)
    eL = params.get("eL", 3.0)
    tpd = params.get("tpd", 1.3)
    tLL = params.get("tLL", 0.55)
    tdL = params.get("tdL_inter", 0.35)
    Ud = params.get("Ud", 8.0)
    UL = params.get("UL", 4.0)
    V = params.get("VdL", 1.2)

    n_spin = 8
    basis, index = make_basis(n_spin, N)
    H = np.zeros((len(basis), len(basis)), dtype=float)

    for j, s in enumerate(basis):
        E = 0.0
        for cell in (0, 1):
            nd = sum((s >> _dl_idx(cell, 0, sp)) & 1 for sp in (0, 1))
            nL = sum((s >> _dl_idx(cell, 1, sp)) & 1 for sp in (0, 1))
            E += ed * nd + eL * nL
            E += Ud * (((s >> _dl_idx(cell, 0, 0)) & 1) * ((s >> _dl_idx(cell, 0, 1)) & 1))
            E += UL * (((s >> _dl_idx(cell, 1, 0)) & 1) * ((s >> _dl_idx(cell, 1, 1)) & 1))
            E += V * nd * nL
        H[j, j] = E

    def add_hop(p, q, amp):
        for j, s in enumerate(basis):
            for a, b in ((p, q), (q, p)):
                ns, sg = apply_cdag_c(s, a, b)
                if ns is not None and ns in index:
                    H[index[ns], j] += amp * sg

    for cell in (0, 1):
        for sp in (0, 1):
            add_hop(_dl_idx(cell, 0, sp), _dl_idx(cell, 1, sp), -tpd)
    for sp in (0, 1):
        add_hop(_dl_idx(0, 1, sp), _dl_idx(1, 1, sp), -tLL)
        add_hop(_dl_idx(0, 0, sp), _dl_idx(1, 1, sp), -tdL)
        add_hop(_dl_idx(1, 0, sp), _dl_idx(0, 1, sp), -tdL)

    return H, basis


def build_cuo_chain(N, params):
    """Periodic 1D Cu-O chain with explicit oxygen, in the N-hole sector.

    `n_cu` coppers in a ring, each carrying a d_x2-y2 hole orbital, with one
    bridging oxygen p_sigma orbital between neighbours. Spatial orbitals:
    0..n_cu-1 = Cu_i, then n_cu..2*n_cu-1 = O_i (O_i bridges Cu_i and Cu_{i+1}).
    Cu-O hopping alternates sign across each oxygen to mimic the d_x2-y2 / p_sigma
    lobe structure. (No direct O-O hopping: the oxygens are not neighbours in 1D.)
    Returns (H_csr, basis). This is the multi-cell, explicit-oxygen cluster used to
    remove the 2-site finite-size artifact seen in Phase 0.
    """
    n_cu = params.get("n_cu", 4)
    eps_d = params.get("eps_d", 0.0)
    Delta = params.get("Delta", 3.6)
    t_pd = params.get("t_pd", 1.3)
    U_d = params.get("U_d", 8.8)
    U_p = params.get("U_p", 6.0)
    V_pd = params.get("V_pd", 1.2)

    n_spatial = 2 * n_cu
    n_spin = 2 * n_spatial
    basis, index = make_basis(n_spin, N)
    H = dok_matrix((len(basis), len(basis)), dtype=float)

    def cu(i):
        return i % n_cu

    def ox(i):
        return n_cu + (i % n_cu)

    eps = [eps_d] * n_cu + [Delta] * n_cu
    # each oxygen O_i bonds to Cu_i (right lobe, +) and Cu_{i+1} (left lobe, -)
    pd_bonds = []
    for i in range(n_cu):
        pd_bonds.append((cu(i), ox(i)))
        pd_bonds.append((cu(i + 1), ox(i)))

    for col, state in enumerate(basis):
        e = 0.0
        for orb in range(n_spatial):
            n = ((state >> (2 * orb)) & 1) + ((state >> (2 * orb + 1)) & 1)
            e += eps[orb] * n
        for orb in range(n_spatial):
            U = U_d if orb < n_cu else U_p
            if ((state >> (2 * orb)) & 1) and ((state >> (2 * orb + 1)) & 1):
                e += U
        for d, o in pd_bonds:
            nd = ((state >> (2 * d)) & 1) + ((state >> (2 * d + 1)) & 1)
            no = ((state >> (2 * o)) & 1) + ((state >> (2 * o + 1)) & 1)
            e += V_pd * nd * no
        H[col, col] = e

    hops = []
    for i in range(n_cu):
        hops.append((cu(i), ox(i), +t_pd))
        hops.append((cu(i + 1), ox(i), -t_pd))

    for i, j, t in hops:
        for spin in (0, 1):
            p, q = 2 * i + spin, 2 * j + spin
            for col, state in enumerate(basis):
                for a, b in ((p, q), (q, p)):
                    ns, sg = apply_cdag_c(state, a, b)
                    if ns is not None and ns in index:
                        H[index[ns], col] += t * sg

    return H.tocsr(), basis


# 2x2 plaquette geometry: Cu at square corners, O on the four edges. Cu-O hopping signs
# follow d_x2-y2 (x-bonds +, y-bonds -) with a p_sigma direction flip across each O, so the
# cluster carries a genuine 4-site ring (and ring/plaquette operators) absent from the 1D chain.
PLAQ_PD = [(0, 4, +1), (1, 4, -1),    # O_a (x) bridges Cu0(+), Cu1(-)
           (2, 6, +1), (3, 6, -1),    # O_c (x) bridges Cu2(+), Cu3(-)
           (0, 7, -1), (2, 7, +1),    # O_d (y) bridges Cu0(-), Cu2(+)
           (1, 5, -1), (3, 5, +1)]    # O_b (y) bridges Cu1(-), Cu3(+)
PLAQ_PP = [(4, 5), (5, 6), (6, 7), (7, 4)]   # O-O around the ring (shared Cu corners)


def build_plaquette_2x2(N, params):
    """Open 2x2 Cu plaquette (Cu4O4): 4 Cu d_x2-y2 + 4 bridging O p_sigma (16 spin-orbitals).

    Spatial: 0-3 = Cu0..Cu3 (square corners), 4-7 = O_a..O_d (edges). The smallest cluster with
    a genuine 2D ring — where ring/plaquette beyond-Hubbard operators can exist. Returns
    (H_csr, basis). t_pp defaults to 0 (its plaquette sign convention is a separate choice).
    """
    eps_d = params.get("eps_d", 0.0)
    Delta = params.get("Delta", 3.6)
    t_pd = params.get("t_pd", 1.3)
    t_pp = params.get("t_pp", 0.0)
    U_d = params.get("U_d", 8.8)
    U_p = params.get("U_p", 6.0)
    V_pd = params.get("V_pd", 1.2)

    basis, index = make_basis(16, N)
    H = dok_matrix((len(basis), len(basis)), dtype=float)
    eps = [eps_d] * 4 + [Delta] * 4
    pd_bonds = [(c, o) for c, o, _ in PLAQ_PD]

    for col, state in enumerate(basis):
        e = 0.0
        for orb in range(8):
            n = ((state >> (2 * orb)) & 1) + ((state >> (2 * orb + 1)) & 1)
            e += eps[orb] * n
        for orb in range(8):
            U = U_d if orb < 4 else U_p
            if ((state >> (2 * orb)) & 1) and ((state >> (2 * orb + 1)) & 1):
                e += U
        for d, o in pd_bonds:
            nd = ((state >> (2 * d)) & 1) + ((state >> (2 * d + 1)) & 1)
            no = ((state >> (2 * o)) & 1) + ((state >> (2 * o + 1)) & 1)
            e += V_pd * nd * no
        H[col, col] = e

    hops = [(c, o, s * t_pd) for c, o, s in PLAQ_PD] + [(i, j, t_pp) for i, j in PLAQ_PP]
    for i, j, t in hops:
        if t == 0.0:
            continue
        for spin in (0, 1):
            p, q = 2 * i + spin, 2 * j + spin
            for col, state in enumerate(basis):
                for a, b in ((p, q), (q, p)):
                    ns, sg = apply_cdag_c(state, a, b)
                    if ns is not None and ns in index:
                        H[index[ns], col] += t * sg

    return H.tocsr(), basis


def build_cu4o12(N, params):
    """Full 2x2 cuprate plaquette Cu4O12: 4 Cu d_x2-y2 (each with a complete 4-oxygen square)
    + 12 O p_sigma (4 shared internal + 8 outer), 32 spin-orbitals.

    Spatial: 0-3 = Cu at (0,0),(2,0),(0,2),(2,2); 4-15 = O at the Cu +/- unit displacements.
    Cu-O sign convention = d_x2-y2 lobe (x-bond +, y-bond -) times the p_sigma direction sign,
    so shared O carry opposite signs on their two Cu. Built sparse (COO -> CSR) for Lanczos;
    use eigsh, not dense, at the physical fillings (N=4 parent, N=5 doped). Returns (H_csr, basis).
    """
    from scipy.sparse import csr_matrix

    eps_d = params.get("eps_d", 0.0)
    Delta = params.get("Delta", 3.6)
    t_pd = params.get("t_pd", 1.3)
    U_d = params.get("U_d", 8.8)
    U_p = params.get("U_p", 6.0)
    V_pd = params.get("V_pd", 1.2)

    cu_pos = {0: (0, 0), 1: (2, 0), 2: (0, 2), 3: (2, 2)}
    o_pos = [(1, 0), (-1, 0), (0, 1), (0, -1), (3, 0), (2, 1), (2, -1),
             (1, 2), (-1, 2), (0, 3), (3, 2), (2, 3)]
    o_idx = {p: 4 + i for i, p in enumerate(o_pos)}
    pd = []  # (cu, o, sign)
    for c, (cx, cy) in cu_pos.items():
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            p = (cx + dx, cy + dy)
            if p in o_idx:
                s = (1 if dx > 0 else -1) if dy == 0 else -(1 if dy > 0 else -1)
                pd.append((c, o_idx[p], s))

    eps = [eps_d] * 4 + [Delta] * 12
    basis, index = make_basis(32, N)
    rows, cols, data = [], [], []

    for col, state in enumerate(basis):
        e = 0.0
        for orb in range(16):
            n = ((state >> (2 * orb)) & 1) + ((state >> (2 * orb + 1)) & 1)
            e += eps[orb] * n
            if ((state >> (2 * orb)) & 1) and ((state >> (2 * orb + 1)) & 1):
                e += U_d if orb < 4 else U_p
        for c, o, _ in pd:
            nd = ((state >> (2 * c)) & 1) + ((state >> (2 * c + 1)) & 1)
            no = ((state >> (2 * o)) & 1) + ((state >> (2 * o + 1)) & 1)
            e += V_pd * nd * no
        rows.append(col); cols.append(col); data.append(e)

    for c, o, s in pd:
        amp = s * t_pd
        for spin in (0, 1):
            p, q = 2 * c + spin, 2 * o + spin
            for col, state in enumerate(basis):
                for a, b in ((p, q), (q, p)):
                    ns, sg = apply_cdag_c(state, a, b)
                    if ns is not None:
                        j = index.get(ns)
                        if j is not None:
                            rows.append(j); cols.append(col); data.append(amp * sg)

    # Oxygen-oxygen hopping t_pp. Default 0.0 preserves the original Cu4O12 builder exactly;
    # nonzero adds nearest-neighbour O-O bonds (squared distance 2) with a uniform sign, matching
    # the build_cu2o7 convention. Generated from o_pos so the geometry is not hand-typed.
    t_pp = params.get("t_pp", 0.0)
    if t_pp != 0.0:
        opos = {4 + i: p for i, p in enumerate(o_pos)}
        oids = sorted(opos)
        pp_bonds = [(oa, ob) for ia, oa in enumerate(oids) for ob in oids[ia + 1:]
                    if (opos[oa][0] - opos[ob][0]) ** 2 + (opos[oa][1] - opos[ob][1]) ** 2 == 2]
        for o1, o2 in pp_bonds:
            for spin in (0, 1):
                p, q = 2 * o1 + spin, 2 * o2 + spin
                for col, state in enumerate(basis):
                    for a, b in ((p, q), (q, p)):
                        ns, sg = apply_cdag_c(state, a, b)
                        if ns is not None:
                            j = index.get(ns)
                            if j is not None:
                                rows.append(j); cols.append(col); data.append(t_pp * sg)

    H = csr_matrix((data, (rows, cols)), shape=(len(basis), len(basis)))
    return H, basis
