"""General explicit-oxygen Cu-O grid Hamiltonians (hole rep), for clusters beyond Cu4O12.

Generalizes build_cu4o12's geometry to an arbitrary set of Cu positions on the square
lattice (spacing 2), placing a p_sigma oxygen at every Cu +/- unit displacement with the
d_x2-y2 lobe sign convention. `bridging_only=True` keeps only oxygens shared by two Cu
(the minimal corner-/edge-sharing model) to cut the spin-orbital count for larger clusters.

Validated against the audited build_cu4o12: build_cu_grid(cu4_positions(), N) reproduces it
exactly (see gate0_cu6_diagnostic.py calibration). Conventions identical to clusters.py:
hole rep, mode = 2*spatial+spin, particle-number and Sz conserved.
"""
import numpy as np
from scipy.sparse import csr_matrix
from cuo_downfold.models.clusters import make_basis, apply_cdag_c

_DISP = [(1, 0), (-1, 0), (0, 1), (0, -1)]


def _pd_sign(dx, dy):
    """d_x2-y2 lobe sign x p_sigma direction: x-bonds +/-, y-bonds -/+ (matches build_cu4o12)."""
    return (1 if dx > 0 else -1) if dy == 0 else -(1 if dy > 0 else -1)


def cu_grid_positions(nx, ny, a=2):
    """Cu positions for an nx-by-ny rectangular plaquette block (lattice spacing a)."""
    return [(a * ix, a * iy) for iy in range(ny) for ix in range(nx)]


def cu4_positions():
    """The build_cu4o12 Cu layout (for the calibration cross-check)."""
    return [(0, 0), (2, 0), (0, 2), (2, 2)]


def build_cu_grid(cu_pos, N, params=None, bridging_only=False, t_pp=0.0):
    """Explicit-oxygen Cu-O Hamiltonian over arbitrary Cu positions, N-hole sector.

    Spatial orbitals: 0..nc-1 = Cu (order of cu_pos); then oxygens (sorted position order).
    Returns (H_csr, basis, info) where info has 'n_cu','n_o','n_spatial','o_pos','pd'.
    Defaults match build_cu4o12 (Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2).
    """
    p = params or {}
    eps_d = p.get("eps_d", 0.0); Delta = p.get("Delta", 3.6)
    t_pd = p.get("t_pd", 1.3); U_d = p.get("U_d", 8.8)
    U_p = p.get("U_p", 6.0); V_pd = p.get("V_pd", 1.2)
    t_pp = p.get("t_pp", t_pp)

    nc = len(cu_pos)
    # collect oxygens and which Cu they bond to (with sign)
    o_nb = {}  # o_pos -> [(cu_idx, sign), ...]
    for c, (cx, cy) in enumerate(cu_pos):
        for dx, dy in _DISP:
            opos = (cx + dx, cy + dy)
            o_nb.setdefault(opos, []).append((c, _pd_sign(dx, dy)))
    if bridging_only:
        o_list = sorted(o for o, nb in o_nb.items() if len(nb) >= 2)
    else:
        o_list = sorted(o_nb.keys())
    o_index = {o: nc + i for i, o in enumerate(o_list)}
    n_spatial = nc + len(o_list)
    pd = [(c, o_index[o], s) for o in o_list for (c, s) in o_nb[o]]

    eps = [eps_d] * nc + [Delta] * len(o_list)
    basis, index = make_basis(2 * n_spatial, N)
    rows, cols, data = [], [], []

    for col, state in enumerate(basis):
        e = 0.0
        for orb in range(n_spatial):
            n = ((state >> (2 * orb)) & 1) + ((state >> (2 * orb + 1)) & 1)
            e += eps[orb] * n
            if ((state >> (2 * orb)) & 1) and ((state >> (2 * orb + 1)) & 1):
                e += U_d if orb < nc else U_p
        for c, o, _ in pd:
            nd = ((state >> (2 * c)) & 1) + ((state >> (2 * c + 1)) & 1)
            no = ((state >> (2 * o)) & 1) + ((state >> (2 * o + 1)) & 1)
            e += V_pd * nd * no
        rows.append(col); cols.append(col); data.append(e)

    for c, o, s in pd:
        amp = s * t_pd
        for spin in (0, 1):
            p_, q_ = 2 * c + spin, 2 * o + spin
            for col, state in enumerate(basis):
                for a, b in ((p_, q_), (q_, p_)):
                    ns, sg = apply_cdag_c(state, a, b)
                    if ns is not None:
                        j = index.get(ns)
                        if j is not None:
                            rows.append(j); cols.append(col); data.append(amp * sg)

    if t_pp != 0.0:
        opos = {o_index[o]: o for o in o_list}
        oids = sorted(opos)
        pp = [(a, b) for ia, a in enumerate(oids) for b in oids[ia + 1:]
              if (opos[a][0] - opos[b][0]) ** 2 + (opos[a][1] - opos[b][1]) ** 2 == 2]
        for o1, o2 in pp:
            for spin in (0, 1):
                p_, q_ = 2 * o1 + spin, 2 * o2 + spin
                for col, state in enumerate(basis):
                    for a, b in ((p_, q_), (q_, p_)):
                        ns, sg = apply_cdag_c(state, a, b)
                        if ns is not None:
                            j = index.get(ns)
                            if j is not None:
                                rows.append(j); cols.append(col); data.append(t_pp * sg)

    H = csr_matrix((data, (rows, cols)), shape=(len(basis), len(basis)))
    info = dict(n_cu=nc, n_o=len(o_list), n_spatial=n_spatial, o_pos=o_list, pd=pd)
    return H, basis, info
