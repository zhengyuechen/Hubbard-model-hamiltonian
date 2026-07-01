"""PROBE A — degeneracy robustness of the Gate-0 dark-mediated pairing read.

Concern: nm2_reference uses A2[:,0], one member of a possibly-degenerate (N-2) ground
manifold. We test whether the d-wave annihilation (g_d.chi0.g_d=0) and M~0 are invariant
to the reference choice, or artifacts of that arbitrary pick.

Reuses the audited module functions; does NOT reimplement them. The only independent piece
is the loop over alternative reference vectors (individual members, random combos, ensemble).
"""
import numpy as np

from cuo_downfold.gate0_pairvertex import (
    BONDS, G_D, G_S, split_manifold, w_second_order, pair_states, pair_sandwich,
    classify, nm2_reference,
)
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project

np.set_printoptions(precision=4, suppress=False, linewidth=140)


def reference_manifold(N, tol=1e-8):
    """Return (w2, A2, d) for the (N-2) reference sector and the count d of states within tol of min eig."""
    W, _ = zr_wannier(HS)
    w2, A2 = project(N - 2, spin_lift(W))
    emin = float(w2.min())
    d = int(np.sum(w2 <= emin + tol))
    return w2, A2, d, emin


def reads_for_ref(N, w, A, dark_idx, ret_top, ref):
    """Pairing read for one (N-2) reference vector ref. Returns dict of diagnostics at z=ret_top/2."""
    ref = np.asarray(ref, float)
    ref = ref / np.linalg.norm(ref)
    P = pair_states(N, ref)
    chi0 = P.T @ P
    z = ret_top / 2.0 if ret_top > 0 else 0.0
    Wz = w_second_order(w, A, dark_idx, z)
    Mmat, chi0_b = pair_sandwich(Wz, P)          # chi0_b == chi0
    c = classify(Mmat, chi0_b)
    return dict(
        gd_chi0_gd=float(G_D @ chi0 @ G_D),
        gs_chi0_gs=float(G_S @ chi0 @ G_S),
        chi0_g_d_norm=float(np.linalg.norm(chi0 @ G_D)),   # exactness of chi0.g_d=0
        min_eig_chi0=float(np.linalg.eigvalsh(chi0).min()),
        rank_chi0=int(np.linalg.matrix_rank(chi0, tol=1e-9)),
        lam_lead=c["lam_lead"],
        M_absmax=float(np.abs(Mmat).max()),
        d_overlap=c["d_overlap"], s_overlap=c["s_overlap"], symmetry=c["symmetry"],
        z=z,
    )


def run_filling(N, n_rand=5, seed=0):
    """Full Probe A for one filling N. Prints A2[:,0] result, per-member, random combos, ensemble."""
    print("=" * 100)
    print(f"FILLING N={N}  (reference sector = N-2 = {N-2})")
    print("=" * 100)

    # N-particle exact spectrum + dark block (the W side; reference-independent)
    W, _ = zr_wannier(HS)
    w, A = project(N, spin_lift(W))
    s = split_manifold(w, A)
    dark_idx = s["dark"]
    ret_top = s["ret_top"]
    print(f"  N={N} split: n_retained={len(s['retained'])} n_dark={len(dark_idx)} "
          f"n_unassigned={len(s['unassigned'])} ret_top={ret_top:.4f} gap={s['gap']:.4f}")

    # reference manifold degeneracy
    w2, A2, d, emin = reference_manifold(N)
    print(f"  (N-2)={N-2} reference sector: min eig = {emin:.6f}")
    print(f"  lowest 6 eigenvalues: {w2[:6]}")
    print(f"  gaps above min (eig-emin): {(w2[:6]-emin)}")
    print(f"  --> DEGENERACY d = {d} (states within 1e-8 of min)")
    print()

    # --- canonical: the module's own choice (A2[:,0] via nm2_reference) ---
    ref0, nm2w = nm2_reference(N)
    r0 = reads_for_ref(N, w, A, dark_idx, ret_top, ref0)
    print(f"  [module nm2_reference -> A2[:,0]] (nm2_weight={nm2w:.4f}, z={r0['z']:.4f})")
    _print_read(r0)
    print()

    # --- (i) each individual degenerate member ---
    print(f"  (i) INDIVIDUAL degenerate members m=0..{d-1}:")
    member_results = []
    for m in range(d):
        rm = reads_for_ref(N, w, A, dark_idx, ret_top, A2[:, m])
        member_results.append(rm)
        print(f"    m={m}: ", end="")
        _print_read(rm, inline=True)
    print()

    # --- (ii) random unit-norm combos within the degenerate manifold ---
    print(f"  (ii) RANDOM combos within the d={d} manifold (n={n_rand}, seed={seed}):")
    rng = np.random.default_rng(seed)
    rand_results = []
    if d > 1:
        for r in range(n_rand):
            coef = rng.standard_normal(d)
            coef /= np.linalg.norm(coef)
            ref_r = A2[:, :d] @ coef
            rr = reads_for_ref(N, w, A, dark_idx, ret_top, ref_r)
            rand_results.append(rr)
            print(f"    r={r}: ", end="")
            _print_read(rr, inline=True)
    else:
        print("    (manifold non-degenerate, d=1 -> no combos)")
    print()

    # --- (iii) ensemble / density-matrix reference ---
    print(f"  (iii) ENSEMBLE reference: chi0_ens=(1/d)sum P_m^T P_m, M_ens=(1/d)sum P_m^T W P_m:")
    z = ret_top / 2.0 if ret_top > 0 else 0.0
    Wz = w_second_order(w, A, dark_idx, z)
    chi0_ens = np.zeros((4, 4))
    M_ens = np.zeros((4, 4))
    for m in range(d):
        refm = A2[:, m]
        refm = refm / np.linalg.norm(refm)
        Pm = pair_states(N, refm)
        Mm, chi0m = pair_sandwich(Wz, Pm)
        chi0_ens += chi0m
        M_ens += Mm
    chi0_ens /= d
    M_ens /= d
    c_ens = classify(M_ens, chi0_ens)
    ens = dict(
        gd_chi0_gd=float(G_D @ chi0_ens @ G_D),
        gs_chi0_gs=float(G_S @ chi0_ens @ G_S),
        chi0_g_d_norm=float(np.linalg.norm(chi0_ens @ G_D)),
        min_eig_chi0=float(np.linalg.eigvalsh(chi0_ens).min()),
        rank_chi0=int(np.linalg.matrix_rank(chi0_ens, tol=1e-9)),
        lam_lead=c_ens["lam_lead"], M_absmax=float(np.abs(M_ens).max()),
        d_overlap=c_ens["d_overlap"], s_overlap=c_ens["s_overlap"], symmetry=c_ens["symmetry"], z=z,
    )
    _print_read(ens)
    print(f"    chi0_ens eigvals: {np.linalg.eigvalsh(chi0_ens)}")
    print()

    # --- verdict logic for this filling ---
    all_reads = [r0] + member_results + rand_results + [ens]
    gd_vals = np.array([r["gd_chi0_gd"] for r in all_reads])
    M_vals = np.array([r["M_absmax"] for r in all_reads])
    lam_vals = np.array([abs(r["lam_lead"]) for r in all_reads])
    print(f"  SUMMARY N={N}:")
    print(f"    g_d.chi0.g_d across ALL refs: min={gd_vals.min():.3e} max={gd_vals.max():.3e}")
    print(f"    |M|_max across ALL refs:      min={M_vals.min():.3e} max={M_vals.max():.3e}")
    print(f"    |lam_lead| across ALL refs:   min={lam_vals.min():.3e} max={lam_vals.max():.3e}")
    # is d-annihilation present for EVERY ref (invariant) or only A2[:,0]?
    d_annihilated = gd_vals < 1e-9
    M_zero = M_vals < 1e-12
    print(f"    g_d annihilated (<1e-9) for: {d_annihilated.sum()}/{len(all_reads)} refs")
    print(f"    M ~ machine-zero (<1e-12) for: {M_zero.sum()}/{len(all_reads)} refs")
    print()
    return dict(N=N, d=d, gd_vals=gd_vals, M_vals=M_vals, lam_vals=lam_vals,
                d_annihilated=d_annihilated, M_zero=M_zero)


def _print_read(r, inline=False):
    """Pretty-print one read dict."""
    txt = (f"gd.chi0.gd={r['gd_chi0_gd']:.3e}  gs.chi0.gs={r['gs_chi0_gs']:.3e}  "
           f"|chi0.gd|={r['chi0_g_d_norm']:.3e}  min_eig(chi0)={r['min_eig_chi0']:.3e}  "
           f"rank={r['rank_chi0']}  lam_lead={r['lam_lead']:.3e}  |M|max={r['M_absmax']:.3e}  "
           f"d_ov={r['d_overlap']:.2f} s_ov={r['s_overlap']:.2f} sym={r['symmetry']}")
    if inline:
        print(txt)
    else:
        print(f"    {txt}")


def main():
    """Run Probe A at both fillings and emit an overall artifact/genuine verdict."""
    print("numpy version:", np.__version__)
    import scipy
    print("scipy version:", scipy.__version__)
    print()
    res4 = run_filling(4)
    res5 = run_filling(5)

    print("#" * 100)
    print("OVERALL VERDICT LOGIC")
    print("#" * 100)
    for res in (res4, res5):
        N = res["N"]
        invariant_dann = res["d_annihilated"].all() or (not res["d_annihilated"].any())
        invariant_Mzero = res["M_zero"].all() or (not res["M_zero"].any())
        print(f"N={N}: degeneracy d={res['d']}")
        print(f"  d-annihilation flips across refs? {'NO (invariant)' if invariant_dann else 'YES (ARTIFACT)'}"
              f"  [annihilated in {res['d_annihilated'].sum()}/{len(res['d_annihilated'])}]")
        print(f"  M~0 flips across refs?            {'NO (invariant)' if invariant_Mzero else 'YES (ARTIFACT)'}"
              f"  [M~0 in {res['M_zero'].sum()}/{len(res['M_zero'])}]")


if __name__ == "__main__":
    main()
