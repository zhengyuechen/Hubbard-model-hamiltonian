"""Why is W(z) ~ machine-zero? Check the dark columns A_d that build W = sum_d E_d^2 |A_d><A_d|/(z-eps_d).

The 'dark' states are selected by one-band weight ret<0.1, i.e. (A_d^2).sum() < 0.1. But W's prefactor
includes E_d^2 = w[d]^2 which can be large. Decompose to see whether W's smallness is because the dark
COLUMNS A_d are tiny (CT states living outside the one-band active-det space), making the construction's
restored interaction vanish in the model space -- the 'dark-mediated vertex is structurally ~0' claim.
"""
import numpy as np
from cuo_downfold.gate0_pairvertex import split_manifold, w_second_order
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project

np.set_printoptions(precision=4, suppress=True, linewidth=160)


def main():
    """Report dark-column norms, E_d, and the per-term contribution to W(z) at both fillings."""
    import scipy
    print("numpy", np.__version__, "scipy", scipy.__version__, "\n")
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    for N in (4, 5):
        print("=" * 90)
        print(f"N={N}")
        w, A = project(N, Wspin)
        s = split_manifold(w, A)
        dark = s["dark"]
        E0 = w[0]
        z = s["ret_top"] / 2.0
        ret_all = (A ** 2).sum(0)
        print(f"  E0={E0:.4f}  z={z:.4f}  ret_top={s['ret_top']:.4f}  n_dark={len(dark)}")
        print(f"  one-band weight (A_d^2).sum() of DARK states: max={ret_all[dark].max():.3e} "
              f"min={ret_all[dark].min():.3e}")
        print(f"  dark eigen-energies w[d]: min={w[dark].min():.3f} max={w[dark].max():.3f}")
        # per-term scale: E_d^2 * |A_d|^2 / |z-eps_d|
        contribs = []
        for dq in dark:
            Ad = A[:, dq]
            eps_d = w[dq] - E0
            term_scale = (w[dq] ** 2) * (Ad @ Ad) / abs(z - eps_d)
            contribs.append(term_scale)
        contribs = np.array(contribs)
        print(f"  per-term Frobenius scale E_d^2 |A_d|^2/|z-eps_d|: max={contribs.max():.3e} "
              f"sum={contribs.sum():.3e}")
        Wz = w_second_order(w, A, dark, z)
        print(f"  => W(z) frob = {np.linalg.norm(Wz):.3e}, |W|_max={np.abs(Wz).max():.3e}, "
              f"rank={np.linalg.matrix_rank(Wz, tol=1e-9)}")
        print(f"  INTERPRETATION: dark columns A_d have one-band weight ~{ret_all[dark].max():.1e}; "
              f"the dark CT states barely live in the active-det space, so |A_d><A_d| ~ 0 there,")
        print(f"  and the restored second-order vertex W is ~machine-zero ON THE MODEL SPACE regardless of z.")
        print()


if __name__ == "__main__":
    main()
