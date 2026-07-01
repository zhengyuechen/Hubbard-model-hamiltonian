#!/usr/bin/env python3
"""Configuration-adaptive one-band diagnostic (clean, saturation-immune).

Replaces the fixed-N=1-orbital projection used in the prototypes (code1/code3),
which an identifiability/confound check showed is partly circular: re-optimizing
the orbital lifted the code3 N=3 projection 0.52 -> 0.72, so ~0.20 of the
advertised "0.99 -> 0.52 drop" was just a sub-optimal orbital choice, and the
many-body projection also saturates at high filling.

This module instead asks the logically-prior, single-particle question directly:

  Does a single fixed creation operator (one-band quasiparticle) connect the
  exact ground states of adjacent charge sectors?

For each doping step N -> N+1 we compute, from the exact cluster ground states
|Psi_N>, |Psi_{N+1}> (taken in fixed (N, Sz) sectors so the added hole has a
definite spin):

  v_p   = <Psi_{N+1}| c_{p,sigma}^dagger |Psi_N>        (Dyson amplitude per spatial orbital p)
  Z     = sum_p |v_p|^2                                  quasiparticle weight of the optimal addition
  u     = v / |v|                                        Dyson orbital (optimal addition orbital)
  F     = Z / || a_u^dagger |Psi_N> ||^2                 single-addition fidelity in [0,1]
  A     = 1 - F                                          configuration-adaptation index
  S     = |<u_{N-1->N} | u_{N->N+1}>|^2                  orbital rotation between steps
  w_L   = sum_{p in ligand} u_p^2                        ligand/oxygen weight of the Dyson orbital

F = 1 means the doped ground state is EXACTLY one extra hole placed in orbital u
on top of the parent -- a fixed one-band quasiparticle exists. F < 1 means the
doped state is genuinely reorganized beyond any single-particle addition. S < 1
means the optimal orbital itself rotates with doping. Neither quantity depends on
a pre-chosen fixed orbital, and neither saturates with filling, so they fix both
confounds in the prototype projection.

Cluster Hamiltonians and the integer bit-encoding are reused from the PI's
prototypes code1.py (Cu2O7) and code3.py (two CuO4 d+L plaquettes). In both,
spin-orbital mode index = 2*spatial + spin, with spin 0 = up.
"""

import numpy as np

import code1
import code3


def popcount(x):
    """Number of set bits (occupied spin-orbitals) in an integer basis state."""
    return int(x).bit_count()


def create(state, mode):
    """Apply the fermion creation operator on a spin-orbital `mode`.

    Returns (new_state, sign) with the Jordan-Wigner sign, or (None, 0) if the
    mode is already occupied. Sign convention matches code1/code3.
    """
    if (state >> mode) & 1:
        return None, 0
    sign = -1 if (popcount(state & ((1 << mode) - 1)) % 2) else 1
    return state | (1 << mode), sign


def _dense(H):
    """Return H as a dense ndarray, accepting either dense or scipy-sparse input."""
    return H.toarray() if hasattr(H, "toarray") else np.asarray(H)


def ground_state_fixed_sz(builder, N, n_spin):
    """Exact ground state of sector N, resolved into a fixed (N, Sz) sub-sector.

    The cluster Hamiltonian conserves Sz, so each particle-number sector splits
    into closed n_up blocks. We diagonalize each block, take the lowest energy
    overall, and among degenerate blocks pick the largest n_up (so a doublet is
    represented by its Sz = +1/2 member). Returns
    (psi: dict state->amplitude, n_up, energy, gap_to_next_in_block).
    """
    H = _dense(builder(N)[0])
    basis = builder(N)[1]
    up_mask = 0
    for p in range(n_spin // 2):
        up_mask |= 1 << (2 * p)  # even modes are spin-up

    best = None  # (energy, n_up, psi_dict, gap)
    n_up_values = sorted({popcount(s & up_mask) for s in basis})
    for n_up in n_up_values:
        idxs = [i for i, s in enumerate(basis) if popcount(s & up_mask) == n_up]
        if not idxs:
            continue
        sub = H[np.ix_(idxs, idxs)]
        w, v = np.linalg.eigh(sub)
        e0 = w[0]
        gap = (w[1] - w[0]) if len(w) > 1 else np.inf
        psi = {basis[idxs[k]]: v[k, 0] for k in range(len(idxs))}
        cand = (e0, n_up, psi, gap)
        if best is None or e0 < best[0] - 1e-9:
            best = cand
        elif abs(e0 - best[0]) <= 1e-9 and n_up > best[1]:
            best = cand  # prefer the higher-Sz member of a degenerate ground manifold
    return best


def dyson_step(psi_N, n_up_N, psi_Np1, n_up_Np1, n_spin, ligand_spatials):
    """Optimal single-hole addition connecting |Psi_N> -> |Psi_{N+1}>.

    Determines the added-hole spin from the change in n_up, builds the Dyson
    amplitude vector over spatial orbitals, and returns a dict of diagnostics
    (Z, F, A, the normalized Dyson orbital u, and its ligand weight).
    """
    n_spatial = n_spin // 2
    sigma = 0 if n_up_Np1 == n_up_N + 1 else 1  # 0 = up, 1 = down

    v = np.zeros(n_spatial)
    for p in range(n_spatial):
        m = 2 * p + sigma
        acc = 0.0
        for s, a in psi_N.items():
            s2, sg = create(s, m)
            if s2 is not None:
                acc += a * sg * psi_Np1.get(s2, 0.0)
        v[p] = acc

    norm_v = np.linalg.norm(v)
    Z = norm_v ** 2
    u = v / norm_v if norm_v > 1e-14 else v

    # || a_u^dagger |Psi_N> ||^2  =  occupied weight available to the optimal orbital
    w = {}
    for s, a in psi_N.items():
        for p in range(n_spatial):
            if abs(u[p]) < 1e-15:
                continue
            s2, sg = create(s, 2 * p + sigma)
            if s2 is not None:
                w[s2] = w.get(s2, 0.0) + u[p] * a * sg
    norm2 = sum(val * val for val in w.values())
    F = Z / norm2 if norm2 > 1e-14 else 0.0

    w_ligand = float(sum(u[p] ** 2 for p in ligand_spatials))
    return {"sigma": sigma, "Z": Z, "F": F, "A": 1.0 - F, "u": u, "w_ligand": w_ligand}


def local_overlap(u_a, u_b, cell_spatials):
    """Squared overlap of two Dyson orbitals restricted to one cell, normalized.

    Removes the inter-cell bonding/antibonding phase so that a 2-site cluster's
    trivial parent(bonding) -> doped(antibonding) k-filling does not masquerade
    as local orbital reorganization. ~1 means the *local* orbital is unchanged
    (only the cell phase flipped); <1 means a genuine local rotation.
    """
    a = np.array([u_a[p] for p in cell_spatials])
    b = np.array([u_b[p] for p in cell_spatials])
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na < 1e-12 or nb < 1e-12:
        return float("nan")
    return float((a @ b / (na * nb)) ** 2)


MODELS = {
    "code3 (CuO4 d+L, 2 plaquettes)": {
        "builder": lambda N: code3.build_full_H(
            N, dict(ed=0.0, eL=3.0, tpd=1.3, tLL=0.55, tdL_inter=0.35,
                    Ud=8.0, UL=4.0, VdL=1.2)),
        "n_spin": 8,
        "ligand_spatials": [1, 3],   # the two L orbitals
        "cells": [[0, 1], [2, 3]],   # cell0 = d0,L0 ; cell1 = d1,L1
    },
    "code1 (Cu2O7 three-band)": {
        "builder": lambda N: code1.build_cu2o7_hamiltonian(
            N, {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3,
                "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}),
        "n_spin": 18,
        "ligand_spatials": list(range(2, 9)),     # the seven O orbitals
        "cells": [[0, 2, 3, 5, 6], [1, 3, 4, 7, 8]],  # Cu0 / Cu1 local sets (bridge O3 shared)
    },
}


def run():
    """Compute and print the clean diagnostic for both prototype clusters."""
    lines = []
    for name, m in MODELS.items():
        builder, n_spin, ligand = m["builder"], m["n_spin"], m["ligand_spatials"]
        cells = m["cells"]
        lines.append("=" * 72)
        lines.append(name)
        lines.append("=" * 72)

        gs = {}
        for N in (1, 2, 3):
            e0, n_up, psi, gap = ground_state_fixed_sz(builder, N, n_spin)
            gs[N] = (e0, n_up, psi, gap)
            n_dn = N - n_up
            flag = "  <-- near-degenerate GS, diagnostic may be basis-dependent" if gap < 1e-4 else ""
            lines.append(f"  N={N}: E0={e0:.5f}  (n_up={n_up}, n_dn={n_dn}, Sz={(n_up-n_dn)/2:+.1f})"
                         f"  in-block gap={gap:.4f}{flag}")
        lines.append("")

        steps = {}
        for N in (1, 2):
            _, n_up_N, psi_N, _ = gs[N]
            _, n_up_Np1, psi_Np1, _ = gs[N + 1]
            d = dyson_step(psi_N, n_up_N, psi_Np1, n_up_Np1, n_spin, ligand)
            steps[N] = d
            spin = "up" if d["sigma"] == 0 else "dn"
            lines.append(f"  step N={N}->{N+1} (added {spin} hole):")
            lines.append(f"      quasiparticle weight Z        = {d['Z']:.4f}")
            lines.append(f"      single-addition fidelity F    = {d['F']:.4f}")
            lines.append(f"      adaptation index   A = 1-F    = {d['A']:.4f}")
            lines.append(f"      Dyson-orbital ligand weight   = {d['w_ligand']:.4f}")

        # orbital rotation between the two doping steps
        u12, u23 = steps[1]["u"], steps[2]["u"]
        S = float(np.dot(u12, u23) ** 2)
        S_local = local_overlap(u12, u23, cells[0])
        lines.append("")
        lines.append(f"  orbital rotation (full cluster)  S = |<u12|u23>|^2       = {S:.4f}")
        lines.append(f"  orbital rotation (cell-0 local)  S_local                 = {S_local:.4f}")
        lines.append(f"    (full S mixes real rotation with 2-site bonding/antibonding k-filling;")
        lines.append(f"     S_local removes the cell phase -> isolates true local reorganization)")
        lines.append("")
        lines.append("  Reading: F measures whether the doped state is one coherent extra hole;")
        lines.append("  A=1-F and (1-S) are the clean, saturation-immune breakdown signals that")
        lines.append("  replace the partly-circular fixed-N=1-orbital projection.")
        lines.append("")

    text = "\n".join(lines)
    print(text)
    return text


if __name__ == "__main__":
    run()
