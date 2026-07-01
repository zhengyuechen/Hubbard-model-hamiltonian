"""Independent confirmation that at N=5 the d-wave annihilation is an EXACT operator identity,
not a small-overlap accident. Build |P_d> = sum_b g_d[b] Delta_b^dag |ref> directly from the
sparse operator and check its norm is exactly 0 (machine), while |P_s> is O(1).

Also: confirm the N=4 'M~0' is a genuine selection rule by checking the SYMMETRY of where |P_d>
lives -- it lives entirely in the RETAINED (one-band-bright) block, which W(z) (built only from
dark states) cannot couple to. This is the structural reason M~0, independent of any matrix algebra.
"""
import numpy as np
np.set_printoptions(precision=6, suppress=True, linewidth=170)

from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold import gate0_pairvertex as g0

print("numpy", np.__version__)
W, _ = zr_wannier(HS)
Wspin = spin_lift(W)

for N in (4, 5):
    print("\n" + "=" * 70)
    print(f"N={N}")
    ref, nm2_w = g0.nm2_reference(N)
    # raw bond-pair state matrix columns (active-det space), reuse audited builder
    cols = [g0.bond_pair_annihilate(N, b).T @ ref for b in g0.BONDS]
    Pd = sum(c * w for c, w in zip(g0.G_D, cols))
    Ps = sum(c * w for c, w in zip(g0.G_S, cols))
    print(f"  ||sum_b g_d[b] Delta_b^dag|ref>|| = {np.linalg.norm(Pd):.6e}")
    print(f"  ||sum_b g_s[b] Delta_b^dag|ref>|| = {np.linalg.norm(Ps):.6e}")
    # individual bond norms
    bn = [np.linalg.norm(c) for c in cols]
    print(f"  per-bond ||Delta_b^dag|ref>||: {['%.4f'%b for b in bn]}")
    # the pairwise overlaps that make d cancel:  <D0|D0>+<D1|D1>-<D2|D2>-<D3|D3> style
    chi0 = np.array([[float(ci @ cj) for cj in cols] for ci in cols])
    print("  chi0 (bond-pair Gram):\n", chi0)
    print(f"  g_d.chi0.g_d = {g0.G_D @ chi0 @ g0.G_D:.6e}   g_s.chi0.g_s = {g0.G_S @ chi0 @ g0.G_S:.6e}")

    # where does |P_d> live: retained vs dark
    w, A = project(N, Wspin)
    s = g0.split_manifold(w, A)
    proj_full = A.T @ Pd          # weight of Pd on each exact eigenstate (A columns are the bright/exact states' one-band proj)
    # Note: A columns span the one-band model space; reconstruct fraction on retained vs dark
    wt_ret = float(sum((A[:, j] @ Pd) ** 2 for j in s["retained"]))
    wt_dark = float(sum((A[:, j] @ Pd) ** 2 for j in s["dark"]))
    wt_un = float(sum((A[:, j] @ Pd) ** 2 for j in s["unassigned"]))
    tot = wt_ret + wt_dark + wt_un
    print(f"  |P_d>^2 split: retained={wt_ret:.4e} dark={wt_dark:.4e} unassigned={wt_un:.4e}  (sum={tot:.4e}, ||P_d||^2={np.dot(Pd,Pd):.4e})")
    if tot > 1e-30:
        print(f"  -> fraction of |P_d> on DARK block = {wt_dark/tot:.3e}  (W(z) is built ONLY from dark states; no dark weight => M~0 structurally)")
