"""Reproduce the prior gate0 baseline at N=4 and N=5, plus raw chi0 / M diagnostics."""
import numpy as np
np.set_printoptions(precision=4, suppress=False, linewidth=160)

from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold import gate0_pairvertex as g0

print("numpy", np.__version__)

W, _ = zr_wannier(HS)
Wspin = spin_lift(W)

for N, lab in ((4, "parent"), (5, "doped")):
    print("\n" + "=" * 70)
    print(f"N={N} ({lab})")
    w, A = project(N, Wspin)
    s = g0.split_manifold(w, A)
    ref, nm2_w = g0.nm2_reference(N)
    P = g0.pair_states(N, ref)
    chi0 = P.T @ P
    print(f"ret_top={s['ret_top']:.4f}  gap={s['gap']:.4f}  n_dark={len(s['dark'])}  nm2_w={nm2_w:.4f}")
    evchi = np.linalg.eigvalsh(chi0)
    print("chi0 eigvals:", evchi)
    print("rank(chi0) tol=1e-9:", int(np.linalg.matrix_rank(chi0, tol=1e-9*max(evchi.max(),1.0))))
    gd, gs = g0.G_D, g0.G_S
    print(f"g_d . chi0 . g_d = {gd@chi0@gd:.6e}")
    print(f"g_s . chi0 . g_s = {gs@chi0@gs:.6e}")
    print("chi0 . g_d =", chi0 @ gd)
    # M at a representative z
    zmid = 0.5 * s['ret_top']
    Wz = g0.w_second_order(w, A, s['dark'], zmid)
    M, chi0b = g0.pair_sandwich(Wz, P)
    print(f"z={zmid:.4f}: |M| max abs = {np.abs(M).max():.3e}")
    print("M=\n", M)
    r = g0.gate0(N)
    print("VERDICT:", r['verdict'], " symmetry:", r['symmetry'][0], "->", r['symmetry'][-1])
    print("Dtilde:", f"{r['Dtilde'][0]:+.3f} -> {r['Dtilde'][-1]:+.3f}")
