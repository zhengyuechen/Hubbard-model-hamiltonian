"""Probe E -- positive control / sensitivity sweep.

Perturb the Cu4O12 cluster (shrink charge-transfer gap Delta, grow t_pd) so the dark (CT) states
descend toward the retained band and couple more strongly, then re-run the SAME audited read pipeline
on N=4 (full-rank bubble). Track |M| (leading |gen-eigenvalue| and raw spectral norm of P^T W P),
|D-tilde|, and d/s overlaps vs perturbation. Tests whether the original M~0 grows smoothly nonzero
(=> genuine weak-coupling null) or stays exactly 0 (=> structural selection rule / bug).

Mutates the shared HS dict IN PLACE so every read path (zr_wannier, project, nm2_reference) sees the
perturbed parameters; restores it afterward.
"""
import numpy as np
import cuo_downfold.phase2_hunt as ph
import cuo_downfold.phase2_decompose as pdc
from cuo_downfold.phase2_hunt import zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold import gate0_pairvertex as g0
from cuo_downfold.gate0_pairvertex import (
    split_manifold, pair_states, nm2_reference, w_second_order, w_cross,
    pair_sandwich, classify, G_D, G_S,
)

assert ph.HS is pdc.HS, "HS must be shared so an in-place mutation reaches every read path"
BASE = dict(ph.HS)  # snapshot for restore


def run_pipeline_N4(n_z=21):
    """Run the audited N=4 read on the CURRENT HS; return diagnostics over the z-grid.

    Uses the same calls as gate0(): zr_wannier -> project -> split_manifold -> nm2_reference ->
    pair_states -> w_second_order/w_cross -> pair_sandwich -> classify. Returns the peak over z of
    the leading generalized eigenvalue magnitude, the raw spectral norm of M=P^T W P, |D-tilde|,
    and the d/s overlaps, plus the manifold structure.
    """
    N = 4
    W, _ = zr_wannier(ph.HS)
    w, A = project(N, spin_lift(W))
    s = split_manifold(w, A)
    ref, nm2_w = nm2_reference(N)
    P = pair_states(N, ref)
    chi0 = P.T @ P
    zgrid = np.linspace(0.0, s["ret_top"], n_z)

    lam_lead_abs, Mnorm, Dt_abs, d_ov, s_ov = [], [], [], [], []
    sym = []
    for z in zgrid:
        Wz = w_second_order(w, A, s["dark"], z)
        Mmat, chi0_z = pair_sandwich(Wz, P)
        c = classify(Mmat, chi0_z)
        lam_lead_abs.append(abs(c["lam_lead"]))
        Mnorm.append(float(np.linalg.norm(Mmat, 2)))   # raw spectral norm of P^T W P
        Dt_abs.append(abs(c["Dtilde"]))
        d_ov.append(c["d_overlap"])
        s_ov.append(c["s_overlap"])
        sym.append(c["symmetry"])
    # pick the z that maximizes |leading gen-eigenvalue| (strongest attraction signal)
    k = int(np.argmax(lam_lead_abs))
    return dict(
        ret_top=s["ret_top"], gap=s["gap"], n_dark=len(s["dark"]),
        dark_onset=min((s["eps"][j] for j in s["dark"]), default=float("inf")),
        nm2_w=nm2_w,
        min_eig_chi0=float(np.linalg.eigvalsh(chi0).min()),
        chi0_eigvals=np.linalg.eigvalsh(chi0),
        gd_norm=float(G_D @ chi0 @ G_D), gs_norm=float(G_S @ chi0 @ G_S),
        lam_lead_abs_peak=lam_lead_abs[k], Mnorm_peak=Mnorm[k],
        lam_lead_abs_max=max(lam_lead_abs), Mnorm_max=max(Mnorm),
        Dt_abs_peak=Dt_abs[k], d_ov_peak=d_ov[k], s_ov_peak=s_ov[k],
        sym_at_peak=sym[k], z_at_peak=float(zgrid[k]),
    )


def set_HS(**kw):
    """Mutate the shared HS dict in place (so all modules see it), starting from the snapshot."""
    ph.HS.clear()
    ph.HS.update(BASE)
    ph.HS.update(kw)


# Perturbation grid: shrink Delta (CT gap) and/or grow t_pd. Base: Delta=3.6, t_pd=1.3.
# strength s in [0,1]: Delta(s) = 3.6 - s*3.0 (3.6 -> 0.6), t_pd(s) = 1.3 + s*1.7 (1.3 -> 3.0).
strengths = [0.0, 0.1, 0.25, 0.5, 0.75, 1.0]

print(f"numpy {np.__version__}   BASE HS = {BASE}")
print("=" * 132)
hdr = (f"{'s':>5} {'Delta':>6} {'t_pd':>5} {'n_dark':>6} {'dark_onset':>10} {'gap':>7} "
       f"{'min_chi0':>10} {'|M|_eig_pk':>11} {'|M|_norm_pk':>12} {'|Dt|_pk':>8} {'d_ov':>6} {'s_ov':>6} {'sym':>5}")
print(hdr)
print("-" * 132)

rows = []
for st in strengths:
    Delta = 3.6 - st * 3.0
    t_pd = 1.3 + st * 1.7
    set_HS(Delta=Delta, t_pd=t_pd)
    r = run_pipeline_N4()
    rows.append((st, Delta, t_pd, r))
    print(f"{st:>5.2f} {Delta:>6.2f} {t_pd:>5.2f} {r['n_dark']:>6d} {r['dark_onset']:>10.3f} "
          f"{r['gap']:>7.3f} {r['min_eig_chi0']:>10.2e} {r['lam_lead_abs_peak']:>11.3e} "
          f"{r['Mnorm_peak']:>12.3e} {r['Dt_abs_peak']:>8.3f} {r['d_ov_peak']:>6.3f} "
          f"{r['s_ov_peak']:>6.3f} {r['sym_at_peak']:>5}")

print("=" * 132)
print("\nDetail (chi0 eigenvalues + g.chi0.g norms) per strength:")
for st, Delta, t_pd, r in rows:
    print(f"  s={st:.2f} Delta={Delta:.2f} t_pd={t_pd:.2f}: chi0_eig="
          f"{np.array2string(r['chi0_eigvals'], precision=4)} gd_norm={r['gd_norm']:.3e} "
          f"gs_norm={r['gs_norm']:.3e} nm2_w={r['nm2_w']:.4f} ret_top={r['ret_top']:.3f}")

# restore
ph.HS.clear(); ph.HS.update(BASE)
print("\nHS restored ->", ph.HS)
