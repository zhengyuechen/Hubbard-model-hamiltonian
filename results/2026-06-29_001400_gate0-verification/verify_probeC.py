"""PROBE C -- independent spectral-sum recompute of the dark-mediated d-wave pairing signal.

Does NOT use w_second_order / pair_sandwich for the core number. Instead computes
  R_sym(z) = sum_{d in dark} (w_d^2/(z-(w_d-E0))) * <A_d|P_sym>^2
as an EXPLICIT spectral sum over only the dark states, an independent path from the
matrix sandwich, and cross-checks against the gate's matrix-sandwich M.

Also dumps the FULL overlap spectrum |<A_d|P_d>|^2 over EVERY exact state d (not just
dark) to see where the d-wave pair state's weight actually lives in the exact eigenbasis.
"""
import numpy as np
np.set_printoptions(precision=5, suppress=True, linewidth=170)

from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold import gate0_pairvertex as g0

print("numpy", np.__version__)

W, _ = zr_wannier(HS)
Wspin = spin_lift(W)


def spectral_R(w, A, dark, P_sym, z):
    """Explicit dark-only spectral sum R_sym(z) = sum_d w_d^2 * <A_d|P_sym>^2 / (z-(w_d-E0))."""
    w = np.asarray(w, float)
    E0 = float(w[0])
    R = 0.0
    for d in dark:
        ov = float(A[:, d] @ P_sym)
        R += (w[d] ** 2) * ov * ov / (z - (w[d] - E0))
    return R


for N, lab in ((4, "parent"), (5, "doped")):
    print("\n" + "=" * 78)
    print(f"N={N} ({lab})")
    w, A = project(N, Wspin)
    s = g0.split_manifold(w, A)
    dark = s["dark"]
    E0 = float(w[0])

    # --- Step 1: build reference and bond-pair d/s states (reuse audited builders) ---
    ref, nm2_w = g0.nm2_reference(N)
    P = g0.pair_states(N, ref)          # (active-det x 4 bonds) in the N-particle model space
    Pd = P @ g0.G_D                      # |Pd> = sum_b g_d[b] Delta_b^dag |ref>
    Ps = P @ g0.G_S                      # |Ps>
    nd = float(np.linalg.norm(Pd))
    ns = float(np.linalg.norm(Ps))
    print(f"||P_d|| = {nd:.6e}   ||P_s|| = {ns:.6e}   (||P_d||^2 = g_d.chi0.g_d)")
    print(f"||P_d||^2 = {nd**2:.6e}   g_d.chi0.g_d = {g0.G_D @ (P.T@P) @ g0.G_D:.6e}")

    # --- Step 3: FULL overlap spectrum over EVERY exact state (independent of z, dark/retained) ---
    ovd = np.array([float(A[:, j] @ Pd) for j in range(A.shape[1])])
    ovs = np.array([float(A[:, j] @ Ps) for j in range(A.shape[1])])
    eps = w - E0
    isdark = np.zeros(len(w), bool); isdark[dark] = True
    isret = np.zeros(len(w), bool); isret[s["retained"]] = True
    wt_total_d = float((ovd ** 2).sum())
    wt_dark_d = float((ovd[dark] ** 2).sum())
    wt_ret_d = float((ovd[s["retained"]] ** 2).sum())
    print(f"\n|P_d> weight  ||P_d||^2={wt_total_d:.6e}  on DARK block={wt_dark_d:.6e}  on RETAINED={wt_ret_d:.6e}")
    wt_total_s = float((ovs ** 2).sum())
    wt_dark_s = float((ovs[dark] ** 2).sum())
    print(f"|P_s> weight  ||P_s||^2={wt_total_s:.6e}  on DARK block={wt_dark_s:.6e}  on RETAINED={float((ovs[s['retained']]**2).sum()):.6e}")
    # show the largest-overlap states for P_d
    order = np.argsort(-ovd ** 2)
    print("  top-8 states by |<A_j|P_d>|^2 :")
    for j in order[:8]:
        tag = "DARK" if isdark[j] else ("RET " if isret[j] else "unas")
        print(f"    state {j:3d}  eps={eps[j]:+.4f}  {tag}  <A|Pd>^2={ovd[j]**2:.4e}  <A|Ps>^2={ovs[j]**2:.4e}")

    # --- Step 2: dark-only spectral sum R_d(z), R_s(z) over a few z in (0, ret_top) ---
    ret_top = s["ret_top"]
    zs = np.linspace(0.05 * ret_top, 0.95 * ret_top, 5) if ret_top > 0 else np.array([0.0])
    print(f"\n  ret_top={ret_top:.4f}   spectral-sum R_sym(z) (dark-only, independent path):")
    for z in zs:
        Rd = spectral_R(w, A, dark, Pd, z)
        Rs = spectral_R(w, A, dark, Ps, z)
        # cross-check: gate's matrix sandwich <Pd|W(z)|Pd> via w_second_order
        Wz = g0.w_second_order(w, A, dark, z)
        Md = float(Pd @ Wz @ Pd)
        Ms = float(Ps @ Wz @ Ps)
        print(f"    z={z:.4f}  R_d={Rd:+.4e}  (sandwich {Md:+.4e}, diff {abs(Rd-Md):.2e})   "
              f"R_s={Rs:+.4e}  (sandwich {Ms:+.4e}, diff {abs(Rs-Ms):.2e})")

    # --- Step 4: compare to the gate's d-channel reading (g_d . M . g_d normalized) ---
    zmid = 0.5 * ret_top
    Wz = g0.w_second_order(w, A, dark, zmid)
    Mmat, chi0 = g0.pair_sandwich(Wz, P)
    gd_M_gd = float(g0.G_D @ Mmat @ g0.G_D)
    gd_chi_gd = float(g0.G_D @ chi0 @ g0.G_D)
    print(f"\n  gate d-channel @ z={zmid:.4f}:  g_d.M.g_d={gd_M_gd:+.4e}  g_d.chi0.g_d={gd_chi_gd:.4e}  "
          f"lam_d={gd_M_gd/gd_chi_gd if abs(gd_chi_gd)>1e-12 else float('nan'):+.4e}")
    print(f"  independent R_d(z={zmid:.4f}) = {spectral_R(w, A, dark, Pd, zmid):+.4e}  "
          f"(should equal g_d.M.g_d since Pd=P@g_d)")
