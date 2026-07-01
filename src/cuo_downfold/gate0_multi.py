"""Gate 0 generalized to arbitrary Cu-O clusters — the larger-cluster follow-up to gate0_pairvertex.

The Cu4O12 wall was that the DOPED (n_cu-1)-hole reference is a Nagaoka S=3/2 ferromagnet, which
structurally annihilates the d-wave singlet pair channel (g_d . chi0 . g_d = 0). The Nagaoka
diagnostic (gate0_cu6_diagnostic.py) showed a 2x3 cluster has a LOW-spin (S=1/2) doped reference.

This module computes the GATE-LEVEL escape: on a given cluster/filling, the GS-weighted pair bubble
chi0 and whether the d-wave channel is SUPPORTED (g_d . chi0 . g_d > 0) rather than annihilated.
That only needs the (N-2) reference ground state (a small sector), so it is feasible for 6 Cu, unlike
the full dark-mediated vertex which needs ~C(2*n_cu, N) states at the doped filling (HPC-scale).

Reuses the audited geometry (build_cu_grid, validated == build_cu4o12) and the one-band ZR/projection
machinery generalized from phase2_hunt/phase2_decompose. Calibrated against gate0_pairvertex on Cu4:
parent (N=4) d-channel supported (g_d.chi0.g_d=6.49), doped (N=5) annihilated (=0) -- the verified wall.
"""
import itertools
from math import comb

import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models.clusters import make_basis, _create, _annihilate
from cuo_downfold.models.clusters_multi import (build_cu_grid, cu_grid_positions,
                                                cu4_positions, _pd_sign, _DISP)
from cuo_downfold.gate0_pairvertex import (split_manifold, w_second_order, w_cross,
                                           pair_sandwich, retained_gram_min_eig,
                                           _gen_eig, _verdict)

PARAMS = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)


def cluster_spec(cu_pos, bridging_only=True, params=PARAMS):
    """Geometry + one-band data for a Cu-O cluster: pd map, NN bonds, d/s form factors."""
    nc = len(cu_pos)
    o_nb = {}
    for c, (cx, cy) in enumerate(cu_pos):
        for dx, dy in _DISP:
            o_nb.setdefault((cx + dx, cy + dy), []).append((c, _pd_sign(dx, dy)))
    o_list = sorted(o for o, nb in o_nb.items() if (len(nb) >= 2 or not bridging_only))
    o_index = {o: nc + i for i, o in enumerate(o_list)}
    n_spatial = nc + len(o_list)
    pd = [(c, o_index[o], s) for o in o_list for (c, s) in o_nb[o]]
    bonds, gd = [], []
    for i in range(nc):
        for j in range(i + 1, nc):
            dx, dy = cu_pos[i][0] - cu_pos[j][0], cu_pos[i][1] - cu_pos[j][1]
            if dx * dx + dy * dy == 4:                       # nearest-neighbour Cu (spacing 2)
                bonds.append((i, j))
                gd.append(+1.0 if dy == 0 else -1.0)         # d_x2-y2: x-bond +, y-bond -
    return dict(cu_pos=cu_pos, pd=pd, n_cu=nc, n_spatial=n_spatial, bonds=bonds,
                g_d=np.array(gd), g_s=np.ones(len(bonds)), params=params,
                build_fn=lambda N: build_cu_grid(cu_pos, N, params, bridging_only=bridging_only))


def zr_wannier_multi(pd, n_cu, n_spatial, params):
    """Per-Cu Zhang-Rice orbital (Cu + its O, local one-hole GS), Löwdin-orthonormalized. (n_spatial x n_cu)."""
    cu_o = {c: [] for c in range(n_cu)}
    for c, o, s in pd:
        cu_o[c].append((o, s))
    cols = []
    for c in range(n_cu):
        os = cu_o[c]
        h = np.zeros((1 + len(os), 1 + len(os)))
        h[0, 0] = params["eps_d"]
        for k, (o, s) in enumerate(os, 1):
            h[k, k] = params["Delta"]
            h[0, k] = h[k, 0] = s * params["t_pd"]
        g = np.linalg.eigh(h)[1][:, 0]
        if g[0] < 0:
            g = -g
        vec = np.zeros(n_spatial)
        vec[c] = g[0]
        for k, (o, s) in enumerate(os, 1):
            vec[o] = g[k]
        cols.append(vec)
    C = np.column_stack(cols)
    ev, U = np.linalg.eigh(C.T @ C)
    W = C @ (U @ np.diag(1.0 / np.sqrt(ev)) @ U.T)
    return W, float(ev.min())


def spin_lift_multi(W):
    """(n_spatial x n_cu) spatial -> (2 n_spatial x 2 n_cu) spin-orbital, mode = 2*orb+spin."""
    n_spatial, n_cu = W.shape
    C = np.zeros((2 * n_spatial, 2 * n_cu))
    for w in range(n_cu):
        for s in (0, 1):
            for orb in range(n_spatial):
                C[2 * orb + s, 2 * w + s] = W[orb, w]
    return C


def project_multi(build_fn, N, Wspin, n_cu, k=None):
    """Lowest k exact N-hole states projected onto the one-band determinant space (C(2 n_cu, N) x k).

    k defaults to the full one-band multiplicity C(2 n_cu, N) (needed for the dark split); pass a small
    k to get just the reference ground manifold cheaply.
    """
    Mdim = comb(2 * n_cu, N)
    H, basis, info = build_fn(N)
    kk = min(Mdim if k is None else k, H.shape[0] - 1)
    w, v = eigsh(H, k=kk, which="SA", maxiter=80000, tol=1e-9,
                 ncv=min(2 * kk + 10, H.shape[0] - 1))
    o = np.argsort(w)
    w, v = w[o], v[:, o]
    nmodes_full = 2 * info["n_spatial"]
    occ = np.array([[m for m in range(nmodes_full) if (s >> m) & 1] for s in basis])
    WO = Wspin[occ]
    active = list(itertools.combinations(range(2 * n_cu), N))
    D = np.empty((len(basis), Mdim))
    for i, acc in enumerate(active):
        D[:, i] = np.linalg.det(WO[:, :, list(acc)])
    return w, D.T @ v


def _apply_string(state, ops):
    s, sg = state, 1
    for typ, p in reversed(ops):
        s2, g = (_annihilate(s, p) if typ == "ann" else _create(s, p))
        if s2 is None:
            return None, 0
        s, sg = s2, sg * g
    return s, sg


def bond_pair_annihilate_multi(N, bond, nmodes):
    """Singlet pair annihilation Delta_{ij} on the one-band space (nmodes = 2 n_cu). (C(nmodes,N-2) x C(nmodes,N))."""
    i, j = bond
    src, _ = make_basis(nmodes, N)
    dst, dst_index = make_basis(nmodes, N - 2)
    Mat = np.zeros((len(dst), len(src)))
    terms = [(+1.0, [("ann", 2 * i), ("ann", 2 * j + 1)]),
             (-1.0, [("ann", 2 * i + 1), ("ann", 2 * j)])]
    for col, s in enumerate(src):
        for amp, ops in terms:
            ns, sg = _apply_string(s, ops)
            if ns is not None and ns in dst_index:
                Mat[dst_index[ns], col] += amp * sg
    return Mat


def pair_states_multi(N, ref, bonds, nmodes):
    return np.column_stack([bond_pair_annihilate_multi(N, b, nmodes).T @ np.asarray(ref, float)
                            for b in bonds])


def chi0_support(spec, N, ref_k=10):
    """Gate-level escape check at filling N: GS-weighted pair bubble chi0 and d-channel support.

    Returns the (N-2) reference's spin-degeneracy + one-band weight, chi0 spectrum, and
    g_d.chi0.g_d / g_s.chi0.g_s. d-channel SUPPORTED (escape) iff g_d.chi0.g_d > 0; the Cu4 doped
    wall has it == 0 (the structurally-annihilated d-wave).
    """
    W, _ = zr_wannier_multi(spec["pd"], spec["n_cu"], spec["n_spatial"], spec["params"])
    Wl = spin_lift_multi(W)
    w2, A2 = project_multi(spec["build_fn"], N - 2, Wl, spec["n_cu"], k=ref_k)
    E0 = w2[0]
    deg = int(np.sum(w2 < E0 + 1e-6))
    ref = A2[:, 0]
    ref_wt = float((ref ** 2).sum())
    ref = ref / np.linalg.norm(ref)
    nmodes = 2 * spec["n_cu"]
    P = pair_states_multi(N, ref, spec["bonds"], nmodes)
    chi0 = P.T @ P
    gd, gs = spec["g_d"], spec["g_s"]
    eig = np.linalg.eigvalsh(chi0)
    return dict(N=N, n_cu=spec["n_cu"], n_bonds=len(spec["bonds"]), ref_deg=deg,
                ref_oneband_wt=ref_wt, chi0_eig=eig, min_eig=float(eig.min()),
                gd_norm=float(gd @ chi0 @ gd), gs_norm=float(gs @ chi0 @ gs))


def classify_multi(Mmat, chi0, g_d, g_s):
    """Metric-correct pairing read (M phi = lambda chi0 phi) with cluster-specific form factors."""
    Mmat = np.asarray(Mmat, float); chi0 = np.asarray(chi0, float)
    mineig = float(np.linalg.eigvalsh(chi0).min())
    evals, evecs = _gen_eig(Mmat, chi0)
    k = int(np.argmin(evals)); phi = evecs[:, k]

    def ov(g):
        gcg = float(g @ chi0 @ g); pcp = float(phi @ chi0 @ phi)
        if gcg <= 1e-12 or pcp <= 1e-12:
            return 0.0
        return float((phi @ chi0 @ g) ** 2 / (pcp * gcg))

    def lam(g):
        gcg = float(g @ chi0 @ g)
        return float(g @ Mmat @ g) / gcg if gcg > 1e-12 else 0.0

    d_ov, s_ov = ov(g_d), ov(g_s)
    lam_d, lam_s = lam(g_d), lam(g_s)
    den = abs(lam_d) + abs(lam_s)
    Dt = (lam_d - lam_s) / den if den > 1e-15 else 0.0
    sym = "d" if (d_ov > 0.6 and d_ov > s_ov) else ("s" if (s_ov > 0.6 and s_ov > d_ov) else "mixed")
    return dict(lam_lead=float(evals[k]), d_overlap=d_ov, s_overlap=s_ov, symmetry=sym,
                Dtilde=float(Dt), min_eig_chi0=mineig)


def gate0_full(spec, N, n_z=21, ref_k=10):
    """Full Gate-0 read on an arbitrary cluster at filling N: dark-mediated vertex sandwich over z.

    Needs the full one-band multiplicity C(2 n_cu, N) of low states (the expensive part).
    Returns the verdict dict (verdict, symmetry trajectory, D-tilde, vertex/bubble diagnostics).
    """
    W, _ = zr_wannier_multi(spec["pd"], spec["n_cu"], spec["n_spatial"], spec["params"])
    Wl = spin_lift_multi(W)
    w, A = project_multi(spec["build_fn"], N, Wl, spec["n_cu"])          # full multiplicity
    s = split_manifold(w, A)
    w2, A2 = project_multi(spec["build_fn"], N - 2, Wl, spec["n_cu"], k=ref_k)
    ref = A2[:, 0]; nm2_w = float((ref ** 2).sum()); ref = ref / np.linalg.norm(ref)
    nmodes = 2 * spec["n_cu"]
    P = pair_states_multi(N, ref, spec["bonds"], nmodes)
    chi0_full = P.T @ P
    gram = retained_gram_min_eig(A, s["retained"])
    gd, gs = spec["g_d"], spec["g_s"]
    zgrid = np.linspace(0.0, s["ret_top"], n_z)
    sym, Dt, agree = [], [], []
    for z in zgrid:
        Mso, chi0 = pair_sandwich(w_second_order(w, A, s["dark"], z), P)
        c = classify_multi(Mso, chi0, gd, gs)
        sym.append(c["symmetry"]); Dt.append(c["Dtilde"])
        Mcr, _ = pair_sandwich(w_cross(w, A, s["retained"], s["dark"], z), P)
        agree.append(c["symmetry"] == classify_multi(Mcr, chi0, gd, gs)["symmetry"])
    Dt = np.array(Dt)
    chi0min = float(np.linalg.eigvalsh(chi0_full).min())
    dark_total = sum((A[:, j] ** 2).sum() for j in s["dark"])
    healthy = (chi0min > 1e-6) and (gram > 1e-6) and (nm2_w > 0.1) and (s["dropped_weight"] <= dark_total)
    verdict = _verdict(sym, Dt, zgrid, agree, healthy)
    if not healthy or not all(agree):
        verdict = "MARGINAL"
    return dict(N=N, verdict=verdict, symmetry=sym, Dtilde=Dt, gf_agree=agree,
                gd_norm=float(gd @ chi0_full @ gd), gs_norm=float(gs @ chi0_full @ gs),
                min_eig_chi0=chi0min, gram=gram, nm2_weight=nm2_w, ret_top=s["ret_top"], gap=s["gap"],
                n_retained=len(s["retained"]), n_dark=len(s["dark"]), dark_total=dark_total,
                dropped_weight=s["dropped_weight"])


def _fmt(r, label):
    supp = "SUPPORTED (escape)" if r["gd_norm"] > 1e-6 else "ANNIHILATED (wall)"
    return (f"{label}: N={r['N']} ref_deg={r['ref_deg']} ref_wt={r['ref_oneband_wt']:.3f}  "
            f"g_d.chi0.g_d={r['gd_norm']:.4f}  g_s.chi0.g_s={r['gs_norm']:.4f}  "
            f"min_eig(chi0)={r['min_eig']:.2e}  d-channel {supp}")


def main():
    """Calibrate on Cu4 (reproduce the wall), then the 2x3 Cu6 gate-level escape check."""
    print("GATE-0 MULTI — gate-level d-channel support (g_d.chi0.g_d) across clusters\n" + "=" * 92)
    cu4 = cluster_spec(cu4_positions(), bridging_only=False)
    print("[calibration on Cu4O12 — must reproduce gate0_pairvertex]")
    print("  " + _fmt(chi0_support(cu4, 4), "Cu4 parent"))   # expect supported, ~6.49
    print("  " + _fmt(chi0_support(cu4, 5), "Cu4 doped "))   # expect annihilated, ~0  (the wall)
    print("\n[Cu6 2x3 bridging-O (Cu6O7) — the larger cluster that escapes Nagaoka]")
    cu6 = cluster_spec(cu_grid_positions(3, 2), bridging_only=True)
    print("  " + _fmt(chi0_support(cu6, 6), "Cu6 parent"))
    print("  " + _fmt(chi0_support(cu6, 7), "Cu6 doped "))   # expect SUPPORTED -> escape
    print("\nReading: g_d.chi0.g_d>0 means the doped d-wave singlet pair channel is supported on the")
    print("reference -> the Nagaoka wall is gone and the full dark-mediated vertex is now well-posed")
    print("(its evaluation needs ~C(2 n_cu,N) states at the doped filling: HPC-scale for 6 Cu).")


if __name__ == "__main__":
    main()
