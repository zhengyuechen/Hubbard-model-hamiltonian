"""
adaptive_hubbard_toy_v1.py

Minimal proof-of-principle for an occupation-adaptive/beyond-Hubbard effective Hamiltonian.

Full model:
  two sites; each site has a compact orbital c and an expanded orbital e, both spinful.
  Single occupancy prefers c, while double occupancy can relax through pair conversion c^2 <-> e^2.

Effective models compared:
  (1) standard one-band Hubbard model
  (2) one-band model with density-assisted hopping X and pair hopping P

Run:
  python adaptive_hubbard_toy_v1.py

Dependencies:
  numpy, scipy
"""

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize, minimize_scalar


def popcount(x: int) -> int:
    return int(x.bit_count())


def apply_annihilate(state: int, p: int):
    if not ((state >> p) & 1):
        return None, 0
    n_below = popcount(state & ((1 << p) - 1))
    sign = -1 if n_below % 2 else 1
    return state ^ (1 << p), sign


def apply_create(state: int, p: int):
    if (state >> p) & 1:
        return None, 0
    n_below = popcount(state & ((1 << p) - 1))
    sign = -1 if n_below % 2 else 1
    return state | (1 << p), sign


def apply_ops(state: int, ops):
    """Apply operator string. ops are applied from left to right in this list."""
    amp = 1
    st = state
    for op, p in ops:
        if op == "ann":
            st, s = apply_annihilate(st, p)
        elif op == "cre":
            st, s = apply_create(st, p)
        else:
            raise ValueError(op)
        if st is None:
            return None, 0
        amp *= s
    return st, amp


def basis_states(n_spin_orbitals: int, N: int):
    return [s for s in range(1 << n_spin_orbitals) if popcount(s) == N]


# Full model index: site=0,1; orbital=0 compact c / 1 expanded e; spin=0 up / 1 down.
def idx_full(site: int, orbital: int, spin: int) -> int:
    return ((site * 2 + orbital) * 2 + spin)


# Effective one-band index: site=0,1; spin=0 up / 1 down.
def idx_eff(site: int, spin: int) -> int:
    return site * 2 + spin


def build_full(N: int, params):
    eps_c = params["eps_c"]
    eps_e = params["eps_e"]
    Ucc = params["Ucc"]
    Uee = params["Uee"]
    Uce = params["Uce"]
    pair = params["pair"]
    tc = params["tc"]
    te = params["te"]

    n_spin_orbitals = 8
    basis = basis_states(n_spin_orbitals, N)
    index = {s: i for i, s in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), dtype=float)

    # Diagonal local terms.
    for s in basis:
        row = index[s]
        E = 0.0
        for site in [0, 1]:
            for spin in [0, 1]:
                E += eps_c * ((s >> idx_full(site, 0, spin)) & 1)
                E += eps_e * ((s >> idx_full(site, 1, spin)) & 1)
            nc_up = (s >> idx_full(site, 0, 0)) & 1
            nc_dn = (s >> idx_full(site, 0, 1)) & 1
            ne_up = (s >> idx_full(site, 1, 0)) & 1
            ne_dn = (s >> idx_full(site, 1, 1)) & 1
            nc = nc_up + nc_dn
            ne = ne_up + ne_dn
            E += Ucc * nc_up * nc_dn + Uee * ne_up * ne_dn + Uce * nc * ne
        H[row, row] = E

    # Hopping within the same orbital across the two sites.
    for orbital, t in [(0, tc), (1, te)]:
        for spin in [0, 1]:
            p0 = idx_full(0, orbital, spin)
            p1 = idx_full(1, orbital, spin)
            for s in basis:
                for a, b in [(p0, p1), (p1, p0)]:
                    st, amp = apply_ops(s, [("ann", b), ("cre", a)])
                    if st is not None and st in index:
                        H[index[st], index[s]] += -t * amp

    # On-site pair conversion: c_up c_down <-> e_up e_down.
    # This is the minimal orbital-relaxation channel.
    for site in [0, 1]:
        cu = idx_full(site, 0, 0)
        cd = idx_full(site, 0, 1)
        eu = idx_full(site, 1, 0)
        ed = idx_full(site, 1, 1)
        for s in basis:
            st, amp = apply_ops(s, [("ann", cu), ("ann", cd), ("cre", ed), ("cre", eu)])
            if st is not None and st in index:
                H[index[st], index[s]] += -pair * amp
            st, amp = apply_ops(s, [("ann", eu), ("ann", ed), ("cre", cd), ("cre", cu)])
            if st is not None and st in index:
                H[index[st], index[s]] += -pair * amp

    return (H + H.T) / 2, basis


def build_local_two_orbital_atom(N: int, params):
    """One site only, with compact and expanded spinful orbitals."""
    eps_c = params["eps_c"]
    eps_e = params["eps_e"]
    Ucc = params["Ucc"]
    Uee = params["Uee"]
    Uce = params["Uce"]
    pair = params["pair"]

    basis = basis_states(4, N)
    index = {s: i for i, s in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), dtype=float)

    for s in basis:
        row = index[s]
        nc = ((s >> 0) & 1) + ((s >> 1) & 1)
        ne = ((s >> 2) & 1) + ((s >> 3) & 1)
        E = eps_c * nc + eps_e * ne
        E += Ucc * ((s >> 0) & 1) * ((s >> 1) & 1)
        E += Uee * ((s >> 2) & 1) * ((s >> 3) & 1)
        E += Uce * nc * ne
        H[row, row] = E

    cu, cd, eu, ed = 0, 1, 2, 3
    for s in basis:
        st, amp = apply_ops(s, [("ann", cu), ("ann", cd), ("cre", ed), ("cre", eu)])
        if st is not None and st in index:
            H[index[st], index[s]] += -pair * amp
        st, amp = apply_ops(s, [("ann", eu), ("ann", ed), ("cre", cd), ("cre", cu)])
        if st is not None and st in index:
            H[index[st], index[s]] += -pair * amp

    return (H + H.T) / 2, basis


def build_standard_hubbard(N: int, t: float, U: float):
    basis = basis_states(4, N)
    index = {s: i for i, s in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), dtype=float)

    for s in basis:
        row = index[s]
        for site in [0, 1]:
            nu = (s >> idx_eff(site, 0)) & 1
            nd = (s >> idx_eff(site, 1)) & 1
            H[row, row] += U * nu * nd

    for spin in [0, 1]:
        p0 = idx_eff(0, spin)
        p1 = idx_eff(1, spin)
        for s in basis:
            for a, b in [(p0, p1), (p1, p0)]:
                st, amp = apply_ops(s, [("ann", b), ("cre", a)])
                if st is not None and st in index:
                    H[index[st], index[s]] += -t * amp

    return (H + H.T) / 2, basis


def build_adaptive_effective(N: int, t: float, U: float, X: float, P: float):
    """One-band effective model with density-assisted hopping X and pair hopping P.

    H = -sum [t - X(n_i,-s + n_j,-s)] c_i,s^dag c_j,s
        + U sum n_i,up n_i,down
        + P sum c_i,up^dag c_i,down^dag c_j,down c_j,up + h.c.
    """
    basis = basis_states(4, N)
    index = {s: i for i, s in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), dtype=float)

    for s in basis:
        row = index[s]
        for site in [0, 1]:
            nu = (s >> idx_eff(site, 0)) & 1
            nd = (s >> idx_eff(site, 1)) & 1
            H[row, row] += U * nu * nd

    # Density-assisted hopping.
    for spin in [0, 1]:
        bar = 1 - spin
        for i_site, j_site in [(0, 1), (1, 0)]:
            pi = idx_eff(i_site, spin)
            pj = idx_eff(j_site, spin)
            ni_bar = idx_eff(i_site, bar)
            nj_bar = idx_eff(j_site, bar)
            for s in basis:
                occ_factor = ((s >> ni_bar) & 1) + ((s >> nj_bar) & 1)
                hop_amp = -(t - X * occ_factor)
                st, amp = apply_ops(s, [("ann", pj), ("cre", pi)])
                if st is not None and st in index:
                    H[index[st], index[s]] += hop_amp * amp

    # Pair hopping.
    for i_site, j_site in [(0, 1), (1, 0)]:
        iu = idx_eff(i_site, 0)
        idn = idx_eff(i_site, 1)
        ju = idx_eff(j_site, 0)
        jdn = idx_eff(j_site, 1)
        for s in basis:
            st, amp = apply_ops(s, [("ann", ju), ("ann", jdn), ("cre", idn), ("cre", iu)])
            if st is not None and st in index:
                H[index[st], index[s]] += P * amp

    return (H + H.T) / 2, basis


def c_only_projection(vec, basis):
    expanded_mask = 0
    for site in [0, 1]:
        for spin in [0, 1]:
            expanded_mask |= 1 << idx_full(site, 1, spin)
    return float(sum(abs(vec[i]) ** 2 for i, s in enumerate(basis) if (s & expanded_mask) == 0))


def local_c_only_projection(vec, basis):
    expanded_mask = (1 << 2) | (1 << 3)
    return float(sum(abs(vec[i]) ** 2 for i, s in enumerate(basis) if (s & expanded_mask) == 0))


def rms(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    return float(np.sqrt(np.mean((a - b) ** 2)))


def main():
    params = dict(
        eps_c=0.0,
        eps_e=2.0,
        Ucc=8.0,
        Uee=0.5,
        Uce=5.5,
        pair=2.0,
        tc=1.0,
        te=0.25,
    )

    print("=== Full-model parameters ===")
    for k, v in params.items():
        print(f"{k:>6s} = {v}")

    print("\n=== Local one-site orbital relaxation ===")
    Hloc, bloc = build_local_two_orbital_atom(2, params)
    wloc, vloc = eigh(Hloc)
    p_c = local_c_only_projection(vloc[:, 0], bloc)
    print(f"Local N=2 ground energy = {wloc[0]:.6f}")
    print(f"Projection onto fixed compact-orbital double state = {p_c:.6f}")
    print(f"Local Hubbard failure index eta = 1 - projection = {1 - p_c:.6f}")

    print("\n=== Full two-site spectra and compact-orbital projection ===")
    targets = {}
    for N, k in [(1, 4), (2, 4), (3, 4)]:
        H, basis = build_full(N, params)
        w, v = eigh(H)
        targets[N] = w[:k]
        projections = [c_only_projection(v[:, i], basis) for i in range(k)]
        print(f"N={N}: energies = {np.round(w[:k], 6)}")
        print(f"N={N}: c-only projections = {np.round(projections, 6)}")

    # Standard Hubbard: fit t to N=1 exactly; fit U to N=2 ground sector.
    def n2_loss(U):
        Hh, _ = build_standard_hubbard(2, 1.0, U)
        wh = eigh(Hh, eigvals_only=True)[:4]
        return np.mean((wh - targets[2]) ** 2)

    res_U = minimize_scalar(n2_loss, bounds=(0, 20), method="bounded")
    t_hub = 1.0
    U_hub = float(res_U.x)

    print("\n=== Standard Hubbard fit ===")
    print("Fit choice: t fixed by N=1 splitting; U fitted to N=2 low spectrum.")
    print(f"t = {t_hub:.6f}, U = {U_hub:.6f}")
    for N, target in targets.items():
        Hh, _ = build_standard_hubbard(N, t_hub, U_hub)
        pred = eigh(Hh, eigvals_only=True)[: len(target)]
        print(f"N={N}: target={np.round(target, 6)} pred={np.round(pred, 6)} RMSE={rms(target, pred):.6f}")

    # Adaptive effective model: fit t, U, X, P to N=1,2,3 low spectra.
    def adaptive_loss(x):
        t, U, X, P = x
        if t < 0 or U < 0:
            return 1e9
        loss = 0.0
        for N, target in targets.items():
            Hx, _ = build_adaptive_effective(N, t, U, X, P)
            pred = eigh(Hx, eigvals_only=True)[: len(target)]
            loss += np.mean((pred - target) ** 2)
        return loss

    best = None
    starts = [
        [1.0, 4.0, 0.4, -2.0],
        [1.0, 4.0, 0.4, -1.0],
        [1.0, 4.0, 0.4, 0.0],
        [1.0, 7.0, 1.0, -2.0],
        [1.0, 7.0, 1.0, 2.0],
    ]
    for start in starts:
        res = minimize(adaptive_loss, start, method="Nelder-Mead", options={"maxiter": 10000})
        if best is None or res.fun < best.fun:
            best = res

    t, U, X, P = best.x
    print("\n=== Configuration-adaptive effective fit ===")
    print("Model: Hubbard + density-assisted hopping X + pair hopping P")
    print(f"t = {t:.6f}, U = {U:.6f}, X = {X:.6f}, P = {P:.6f}")
    print(f"total mean-square loss = {best.fun:.3e}")
    for N, target in targets.items():
        Hx, _ = build_adaptive_effective(N, t, U, X, P)
        pred = eigh(Hx, eigvals_only=True)[: len(target)]
        print(f"N={N}: target={np.round(target, 6)} pred={np.round(pred, 6)} RMSE={rms(target, pred):.6e}")


if __name__ == "__main__":
    main()
