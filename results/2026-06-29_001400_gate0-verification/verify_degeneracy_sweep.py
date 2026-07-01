"""CONCERN 2 -- is nm2_reference's ref=A2[:,0] an arbitrary pick of a DEGENERATE (N-2) GS manifold?

If degenerate, sweep the whole manifold (random unit combos + each basis member) and check whether
(a) the dark-block weight of |P_d>, and (b) M~0 / d-annihilation, are INVARIANT to the choice.
Also report the degeneracy count of the (N-2) ground level.
"""
import numpy as np
np.set_printoptions(precision=5, suppress=True, linewidth=170)

from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold.harness import degeneracy_count
from cuo_downfold import gate0_pairvertex as g0

print("numpy", np.__version__)

W, _ = zr_wannier(HS)
Wspin = spin_lift(W)


def pair_states_from_ref(N, ref):
    """Bond-pair states column-stacked for an arbitrary (N-2) ref (mirrors g0.pair_states)."""
    return np.column_stack([g0.bond_pair_annihilate(N, b).T @ np.asarray(ref, float) for b in g0.BONDS])


for N, lab in ((4, "parent"), (5, "doped")):
    print("\n" + "=" * 78)
    print(f"N={N} ({lab})  -> (N-2)={N-2} reference sector")
    w2, A2 = project(N - 2, Wspin)
    deg = degeneracy_count(w2, rtol=1e-3)
    gaps = np.diff(w2)[:6]
    print(f"(N-2) ground level degeneracy (rtol=1e-3) = {deg}")
    print(f"(N-2) lowest energies: {w2[:max(deg+2,4)]}")
    print(f"(N-2) first gaps: {gaps}")

    w, A = project(N, Wspin)
    s = g0.split_manifold(w, A)
    dark = s["dark"]
    zmid = 0.5 * s["ret_top"]
    Wz = g0.w_second_order(w, A, dark, zmid)

    Gman = A2[:, :deg]
    print(f"\nSweeping the {deg}-dim (N-2) ground manifold; for each ref report "
          f"|P_d|^2, dark-weight(P_d), g_d.M.g_d, g_d.chi0.g_d:")

    rng = np.random.default_rng(0)
    refs = []
    for k in range(deg):
        refs.append(("basis%d" % k, Gman[:, k] / np.linalg.norm(Gman[:, k])))
    for t in range(5):
        c = rng.standard_normal(deg)
        v = Gman @ c
        refs.append(("rand%d" % t, v / np.linalg.norm(v)))

    res = []
    for name, ref in refs:
        P = pair_states_from_ref(N, ref)
        chi0 = P.T @ P
        Pd = P @ g0.G_D
        nd2 = float(Pd @ Pd)
        darkwt = float(sum((A[:, d] @ Pd) ** 2 for d in dark))
        gd_M_gd = float(g0.G_D @ (P.T @ Wz @ P) @ g0.G_D)
        gd_chi_gd = float(g0.G_D @ chi0 @ g0.G_D)
        Mmax = float(np.abs(P.T @ Wz @ P).max())
        res.append((name, nd2, darkwt, gd_M_gd, gd_chi_gd, Mmax))
        print(f"  {name:8s}  |P_d|^2={nd2:11.4e}  darkwt={darkwt:11.4e}  "
              f"g_d.M.g_d={gd_M_gd:+11.4e}  g_d.chi0.g_d={gd_chi_gd:+11.4e}  |M|max={Mmax:.3e}")

    gdc = np.array([r[4] for r in res])
    print(f"\n  SUMMARY N={N}: g_d.chi0.g_d range [{gdc.min():.4e}, {gdc.max():.4e}]  "
          f"max|M| over all refs = {max(r[5] for r in res):.3e}")
    if N == 5:
        print(f"  -> d-channel annihilation (g_d.chi0.g_d ~ 0) {'INVARIANT' if np.all(np.abs(gdc) < 1e-10) else 'NOT invariant (depends on pick!)'} to manifold choice")
    if N == 4:
        print(f"  -> M~0 {'INVARIANT' if max(r[5] for r in res) < 1e-15 else 'NOT invariant'} to manifold choice (chi0 stays full-rank)")
