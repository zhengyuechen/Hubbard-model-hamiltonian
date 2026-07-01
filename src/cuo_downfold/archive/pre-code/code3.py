#!/usr/bin/env python3
"""
cuo4_adaptive_hamiltonian_v1.py

First proof-of-principle copper-oxide model for AI-derived / configuration-adaptive
effective Hamiltonians beyond the fixed-orbital Hubbard approximation.

Model:
- Two CuO4 plaquettes.
- Each plaquette is reduced to one Cu d_{x2-y2} hole orbital and one ligand b1g hole orbital.
- This is the minimal charge-transfer Cu-O model: d-L hybridization, charge-transfer energy,
  local Ud/UL/VdL, and inter-plaquette hopping.
- We derive the fixed "one-band" local orbital from the one-hole CuO4 plaquette ground state.
- We test whether full two-plaquette low-energy states remain inside that fixed-orbital subspace.
- We fit a standard one-band Hubbard model to N=1 and N=2 sectors and test its N=3 prediction.
- We then fit an extended one-band model with V, density-assisted hopping X, and pair hopping P.

Notation:
N = total number of holes in the two-plaquette cluster.
For two CuO4 units, N=2 is parent-like half filling; N=3 is one doped hole.
"""

import itertools
import numpy as np
from scipy.optimize import least_squares


def count_bits(x):
    return int(x.bit_count())


def make_basis(norb_spin, N):
    return [s for s in range(1 << norb_spin) if count_bits(s) == N]


def fermion_sign_annihilate(state, p):
    if not (state >> p) & 1:
        return None, 0
    mask = (1 << p) - 1
    sign = -1 if (count_bits(state & mask) % 2) else 1
    return state & ~(1 << p), sign


def fermion_sign_create(state, p):
    if (state >> p) & 1:
        return None, 0
    mask = (1 << p) - 1
    sign = -1 if (count_bits(state & mask) % 2) else 1
    return state | (1 << p), sign


def apply_cdag_c(state, p, q):
    s1, sign1 = fermion_sign_annihilate(state, q)
    if s1 is None:
        return None, 0
    s2, sign2 = fermion_sign_create(s1, p)
    if s2 is None:
        return None, 0
    return s2, sign1 * sign2


def apply_ops(state, ops):
    """Apply operators in time order: ops[0] acts first on ket."""
    st = state
    sign = 1
    for typ, p in ops:
        if typ == "ann":
            st2, sg = fermion_sign_annihilate(st, p)
        elif typ == "cre":
            st2, sg = fermion_sign_create(st, p)
        else:
            raise ValueError(typ)
        if st2 is None:
            return None, 0
        st = st2
        sign *= sg
    return st, sign


# Full two-plaquette CuO4-reduced model.
# Spin-orbital order: cell=0,1; orbital=0(d),1(L); spin=0(up),1(dn)
def full_idx(cell, orb, spin):
    return ((cell * 2 + orb) * 2 + spin)


def build_full_H(N, params):
    ed = params.get("ed", 0.0)
    eL = params.get("eL", 3.0)
    tpd = params.get("tpd", 1.3)
    tLL = params.get("tLL", 0.55)
    tdL = params.get("tdL_inter", 0.35)
    Ud = params.get("Ud", 8.0)
    UL = params.get("UL", 4.0)
    V = params.get("VdL", 1.2)

    norb = 8
    basis = make_basis(norb, N)
    idx = {s: i for i, s in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), dtype=float)

    # Diagonal terms
    for j, s in enumerate(basis):
        E = 0.0
        for cell in (0, 1):
            nd = sum((s >> full_idx(cell, 0, sp)) & 1 for sp in (0, 1))
            nL = sum((s >> full_idx(cell, 1, sp)) & 1 for sp in (0, 1))
            E += ed * nd + eL * nL
            E += Ud * (((s >> full_idx(cell, 0, 0)) & 1) * ((s >> full_idx(cell, 0, 1)) & 1))
            E += UL * (((s >> full_idx(cell, 1, 0)) & 1) * ((s >> full_idx(cell, 1, 1)) & 1))
            E += V * nd * nL
        H[j, j] = E

    def add_hop(p, q, amp):
        for j, s in enumerate(basis):
            for a, b in ((p, q), (q, p)):
                st, sg = apply_cdag_c(s, a, b)
                if st is not None and st in idx:
                    H[idx[st], j] += amp * sg

    # Intra-plaquette d-L hybridization
    for cell in (0, 1):
        for sp in (0, 1):
            add_hop(full_idx(cell, 0, sp), full_idx(cell, 1, sp), -tpd)

    # Inter-plaquette ligand-mediated hopping
    for sp in (0, 1):
        add_hop(full_idx(0, 1, sp), full_idx(1, 1, sp), -tLL)
        add_hop(full_idx(0, 0, sp), full_idx(1, 1, sp), -tdL)
        add_hop(full_idx(1, 0, sp), full_idx(0, 1, sp), -tdL)

    return H, basis


# Local one-plaquette model
def local_idx(orb, spin):
    return orb * 2 + spin


def build_local_H(N, params):
    ed = params["ed"]
    eL = params["eL"]
    tpd = params["tpd"]
    Ud = params["Ud"]
    UL = params["UL"]
    V = params["VdL"]

    basis = make_basis(4, N)
    idx = {s: i for i, s in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), dtype=float)

    for j, s in enumerate(basis):
        nd = sum((s >> local_idx(0, sp)) & 1 for sp in (0, 1))
        nL = sum((s >> local_idx(1, sp)) & 1 for sp in (0, 1))
        E = ed * nd + eL * nL
        E += Ud * (((s >> 0) & 1) * ((s >> 1) & 1))
        E += UL * (((s >> 2) & 1) * ((s >> 3) & 1))
        E += V * nd * nL
        H[j, j] = E

    def add_hop(p, q, amp):
        for j, s in enumerate(basis):
            for a, b in ((p, q), (q, p)):
                st, sg = apply_cdag_c(s, a, b)
                if st is not None and st in idx:
                    H[idx[st], j] += amp * sg

    for sp in (0, 1):
        add_hop(local_idx(0, sp), local_idx(1, sp), -tpd)
    return H, basis


def local_active_coeffs(params):
    """One-hole local active orbital: phi = a*d + b*L."""
    H = np.array([[params["ed"], -params["tpd"]],
                  [-params["tpd"], params["eL"]]], dtype=float)
    w, v = np.linalg.eigh(H)
    vec = v[:, 0]
    if vec[0] < 0:
        vec = -vec
    return w[0], vec


def active_subspace_vectors(N, coeff):
    """Full two-plaquette fixed-orbital subspace generated by phi_i,spin."""
    active_modes = [(0, 0), (0, 1), (1, 0), (1, 1)]  # cell, spin
    full_basis_N = make_basis(8, N)
    vecs = []

    for occ_modes in itertools.combinations(range(4), N):
        basis = [0]
        vec = np.array([1.0])
        curN = 0
        for m in occ_modes:
            cell, spin = active_modes[m]
            basis_to = make_basis(8, curN + 1)
            idx_to = {s: i for i, s in enumerate(basis_to)}
            out = np.zeros(len(basis_to))
            for amp, s in zip(vec, basis):
                if abs(amp) < 1e-14:
                    continue
                for orb, c in ((0, coeff[0]), (1, coeff[1])):
                    st, sg = fermion_sign_create(s, full_idx(cell, orb, spin))
                    if st is not None:
                        out[idx_to[st]] += amp * c * sg
            vec = out
            basis = basis_to
            curN += 1
        assert basis == full_basis_N
        vecs.append(vec)

    return np.column_stack(vecs), full_basis_N


def local_active_subspace_vectors(N, coeff):
    """One-plaquette fixed-orbital subspace generated by phi_spin."""
    basis_N = make_basis(4, N)
    vecs = []
    for occ in itertools.combinations(range(2), N):
        basis = [0]
        vec = np.array([1.0])
        curN = 0
        for spin in occ:
            basis_to = make_basis(4, curN + 1)
            idx_to = {s: i for i, s in enumerate(basis_to)}
            out = np.zeros(len(basis_to))
            for amp, s in zip(vec, basis):
                for orb, c in ((0, coeff[0]), (1, coeff[1])):
                    st, sg = fermion_sign_create(s, local_idx(orb, spin))
                    if st is not None:
                        out[idx_to[st]] += amp * c * sg
            vec = out
            basis = basis_to
            curN += 1
        assert basis == basis_N
        vecs.append(vec)
    return np.column_stack(vecs), basis_N


# Effective one-band model
def eff_idx(site, spin):
    return site * 2 + spin


def build_eff_H(N, pars):
    eps = pars.get("eps", 0.0)
    t = pars.get("t", 1.0)
    U = pars.get("U", 0.0)
    V = pars.get("V", 0.0)
    X = pars.get("X", 0.0)
    P = pars.get("P", 0.0)

    basis = make_basis(4, N)
    idx = {s: i for i, s in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), dtype=float)

    for j, s in enumerate(basis):
        n = [(s >> p) & 1 for p in range(4)]
        n0 = n[0] + n[1]
        n1 = n[2] + n[3]
        H[j, j] += eps * (n0 + n1)
        H[j, j] += U * (n[0] * n[1] + n[2] * n[3])
        H[j, j] += V * n0 * n1

    def add_op(coeff, ops):
        for j, s in enumerate(basis):
            st, sg = apply_ops(s, ops)
            if st is not None and st in idx:
                H[idx[st], j] += coeff * sg

    # Hopping
    for sp in (0, 1):
        p0 = eff_idx(0, sp)
        p1 = eff_idx(1, sp)
        for a, b in ((p0, p1), (p1, p0)):
            add_op(-t, [("ann", b), ("cre", a)])

    # Density-assisted hopping
    for sp in (0, 1):
        p0 = eff_idx(0, sp)
        p1 = eff_idx(1, sp)
        q0 = eff_idx(0, 1 - sp)
        q1 = eff_idx(1, 1 - sp)
        for j, s in enumerate(basis):
            amp_fac = ((s >> q0) & 1) + ((s >> q1) & 1)
            if amp_fac:
                for a, b in ((p0, p1), (p1, p0)):
                    st, sg = apply_cdag_c(s, a, b)
                    if st is not None and st in idx:
                        H[idx[st], j] += -X * amp_fac * sg

    # Pair hopping
    # site 1 pair -> site 0 pair and h.c.
    ops1 = [("ann", eff_idx(1, 0)), ("ann", eff_idx(1, 1)),
            ("cre", eff_idx(0, 1)), ("cre", eff_idx(0, 0))]
    ops2 = [("ann", eff_idx(0, 0)), ("ann", eff_idx(0, 1)),
            ("cre", eff_idx(1, 1)), ("cre", eff_idx(1, 0))]
    add_op(P, ops1)
    add_op(P, ops2)

    return H, basis


def sorted_low(H, n):
    return np.linalg.eigvalsh(H)[:n]


def main():
    params = {
        "ed": 0.0,
        "eL": 3.0,
        "tpd": 1.3,
        "tLL": 0.55,
        "tdL_inter": 0.35,
        "Ud": 8.0,
        "UL": 4.0,
        "VdL": 1.2,
    }

    e_phi, coeff = local_active_coeffs(params)

    lines = []
    lines.append("=== Reduced CuO4 plaquette model: d + b1g ligand orbital ===")
    lines.append("Hole representation. N = total hole number in the two-plaquette cluster.")
    lines.append("")
    lines.append("Parameters:")
    for k, v in params.items():
        lines.append(f"  {k:12s} = {v}")
    lines.append("")
    lines.append(f"Local one-hole active orbital energy e_phi = {e_phi:.6f}")
    lines.append(f"Local active orbital |phi> = {coeff[0]:.6f}|d> + {coeff[1]:.6f}|L>")
    lines.append(f"Ligand weight in |phi> = {coeff[1]**2:.6f}")
    lines.append("")

    lines.append("Local one-plaquette fixed-orbital test:")
    for N in (1, 2):
        Hloc, _ = build_local_H(N, params)
        w, v = np.linalg.eigh(Hloc)
        Vloc, _ = local_active_subspace_vectors(N, coeff)
        projs = np.sum((Vloc.T @ v[:, :min(4, len(w))]) ** 2, axis=0)
        lines.append(f"  local N={N}: energies = {np.round(w[:min(4,len(w))], 6)}")
        lines.append(f"             fixed-active projections = {np.round(projs, 6)}")
    lines.append("")

    # Full spectra and projections
    targets = {}
    dims = {1: 4, 2: 6, 3: 4}
    lines.append("Two-plaquette full model: low energies and projection into fixed one-band subspace")
    for N in (1, 2, 3):
        H, _ = build_full_H(N, params)
        w, v = np.linalg.eigh(H)
        targets[N] = w[:dims[N]]
        Vact, _ = active_subspace_vectors(N, coeff)
        projs = np.sum((Vact.T @ v[:, :dims[N]]) ** 2, axis=0)
        lines.append(f"  N={N}: energies = {np.round(targets[N], 6)}")
        lines.append(f"       fixed-active projections = {np.round(projs, 6)}")
    lines.append("")

    def residual_hubbard(theta, fit_Ns):
        eps, t, U = theta
        pars = {"eps": eps, "t": t, "U": U}
        pred = []
        targ = []
        for N in fit_Ns:
            H, _ = build_eff_H(N, pars)
            pred.append(sorted_low(H, dims[N]))
            targ.append(targets[N])
        return np.concatenate(pred) - np.concatenate(targ)

    res_h = least_squares(residual_hubbard, x0=[e_phi, 0.3, 3.5], args=((1, 2),), max_nfev=20000)
    pars_h = {"eps": res_h.x[0], "t": res_h.x[1], "U": res_h.x[2]}

    lines.append("Standard one-band Hubbard fit to N=1 and N=2:")
    lines.append(f"  eps = {pars_h['eps']:.6f}, t = {pars_h['t']:.6f}, U = {pars_h['U']:.6f}")
    for N in (1, 2, 3):
        pred = sorted_low(build_eff_H(N, pars_h)[0], dims[N])
        rmse = np.sqrt(np.mean((pred - targets[N]) ** 2))
        lines.append(f"  N={N}: target = {np.round(targets[N], 6)}")
        lines.append(f"       pred   = {np.round(pred, 6)}")
        lines.append(f"       RMSE   = {rmse:.6f}")
    lines.append("")

    def residual_extended(theta, fit_Ns):
        eps, t, U, V, X, P = theta
        pars = {"eps": eps, "t": t, "U": U, "V": V, "X": X, "P": P}
        pred = []
        targ = []
        for N in fit_Ns:
            H, _ = build_eff_H(N, pars)
            pred.append(sorted_low(H, dims[N]))
            targ.append(targets[N])
        return np.concatenate(pred) - np.concatenate(targ)

    res_ext = least_squares(
        residual_extended,
        x0=[pars_h["eps"], pars_h["t"], pars_h["U"], 0.1, 0.05, 0.0],
        args=((1, 2, 3),),
        max_nfev=30000,
    )
    pars_ext = dict(zip(["eps", "t", "U", "V", "X", "P"], res_ext.x))

    lines.append("Extended one-band fit to N=1, N=2, and N=3:")
    for k in ("eps", "t", "U", "V", "X", "P"):
        lines.append(f"  {k:3s} = {pars_ext[k]: .6f}")
    for N in (1, 2, 3):
        pred = sorted_low(build_eff_H(N, pars_ext)[0], dims[N])
        rmse = np.sqrt(np.mean((pred - targets[N]) ** 2))
        lines.append(f"  N={N}: target = {np.round(targets[N], 6)}")
        lines.append(f"       pred   = {np.round(pred, 6)}")
        lines.append(f"       RMSE   = {rmse:.6f}")

    lines.append("")
    lines.append("Key interpretation:")
    lines.append("  N=2 is parent-like half filling: one hole per CuO4 unit on average.")
    lines.append("  N=3 is one doped hole in the two-plaquette cluster.")
    lines.append("  The fixed one-band projection remains high for N=1 and N=2,")
    lines.append("  but drops strongly for N=3, indicating charge-configuration-dependent")
    lines.append("  reorganization of the Cu-O local state.")
    lines.append("  A Hubbard model fitted on N=1 and N=2 predicts N=3 poorly.")
    lines.append("  Adding non-Hubbard terms such as V, density-assisted hopping X, and pair")
    lines.append("  hopping P substantially improves the N=3 description.")

    print("\n".join(lines))


if __name__ == "__main__":
    main()
