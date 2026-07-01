#!/usr/bin/env python3
"""Item 6 — the breathing/Hirsch-enriched downfold (Layer-1 test).

Emery Cu4O12 + one expanded d' orbital per Cu as a pure on-site relaxation channel (no d' hopping,
no d'-O hybridization). A doubly-occupied Cu relaxes by converting d^2 <-> d'^2 (amplitude g), with a
reduced expanded repulsion U_{d'd'}=U_d-DU and a cross-repulsion Uce. This injects a >2-body source
(occupation-dependent U) absent from pure Emery. We downfold onto the SAME ZR one-band space (d' is
integrated out) and ask, as a function of the breathing strength lambda, whether a beyond-2-body
operator survives (R2(<=2-body) rises) or is absorbed into a renormalized 2-body U.

Frozen protocol: docs/2026-06-27-item6-breathing-preregistration.md. The lambda=0 anchor MUST
reproduce Emery exactly (it also guards the d-O geometry replication). Reuses op4/chi_block/decompose
(phase2_decompose), kbody_ops/cumulative_R2 (phase2_complete_basis), zr_wannier (phase2_hunt),
build_cu4o12 (models.clusters). Run:
    PYTHONPATH=src python -m cuo_downfold.item6_breathing
"""

import itertools
from datetime import datetime
from math import comb
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

from cuo_downfold.models import clusters
from cuo_downfold.models.clusters import make_basis, _create, _annihilate, apply_cdag_c
from cuo_downfold.phase2_hunt import zr_wannier
from cuo_downfold.phase2_decompose import op4, chi_block, decompose, OPS
from cuo_downfold.phase2_complete_basis import kbody_ops, cumulative_R2

DBASE = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)   # HS d-O base
LAMBDAS = [0.0, 0.25, 0.5, 0.75, 1.0]
DU_MAX, G_MAX, UCE = 3.0, 1.5, 6.0
OMEGA0_MAIN, OMEGA0_BAND = 2.5, [1.5, 4.0]

# d-O geometry, replicated from clusters.build_cu4o12 (guarded by the lambda=0 anchor).
CU_POS = {0: (0, 0), 1: (2, 0), 2: (0, 2), 3: (2, 2)}
O_POS = [(1, 0), (-1, 0), (0, 1), (0, -1), (3, 0), (2, 1), (2, -1),
         (1, 2), (-1, 2), (0, 3), (3, 2), (2, 3)]


def _pd_bonds():
    """(Cu, O, sign) Cu-O bonds with the d_x2-y2 lobe x p_sigma sign convention (= build_cu4o12)."""
    o_idx = {p: 4 + i for i, p in enumerate(O_POS)}
    pd = []
    for c, (cx, cy) in CU_POS.items():
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            p = (cx + dx, cy + dy)
            if p in o_idx:
                s = (1 if dx > 0 else -1) if dy == 0 else -(1 if dy > 0 else -1)
                pd.append((c, o_idx[p], s))
    return pd


def build_cu4o12_dprime(N, params):
    """Enriched Cu4O12 + d' (40 spin-orbitals): spatial 0-3 Cu d, 4-15 O, 16-19 Cu d'. (H_csr, basis).

    d' couples to the rest ONLY through the on-site pair conversion g (d^2 <-> d'^2); at g=0 it
    decouples and the d-O block is identical to build_cu4o12.
    """
    eps_d, Delta, t_pd = params["eps_d"], params["Delta"], params["t_pd"]
    U_d, U_p, V_pd = params["U_d"], params["U_p"], params["V_pd"]
    omega0, dU, g, uce = params["omega0"], params["dU"], params["g"], params["Uce"]
    U_dp = U_d - dU

    pd = _pd_bonds()
    eps = [eps_d] * 4 + [Delta] * 12 + [omega0] * 4
    U_orb = [U_d] * 4 + [U_p] * 12 + [U_dp] * 4
    basis, index = make_basis(40, N)
    rows, cols, data = [], [], []

    for col, state in enumerate(basis):
        e = 0.0
        for orb in range(20):
            nu = (state >> (2 * orb)) & 1
            nd = (state >> (2 * orb + 1)) & 1
            e += eps[orb] * (nu + nd)
            if nu and nd:
                e += U_orb[orb]
        for c, o, _ in pd:                              # V_pd nd*no on d-O bonds
            nc = ((state >> (2 * c)) & 1) + ((state >> (2 * c + 1)) & 1)
            no = ((state >> (2 * o)) & 1) + ((state >> (2 * o + 1)) & 1)
            e += V_pd * nc * no
        for c in range(4):                              # Uce cross-repulsion d-d' on the same Cu
            nc = ((state >> (2 * c)) & 1) + ((state >> (2 * c + 1)) & 1)
            ncp = ((state >> (2 * (16 + c))) & 1) + ((state >> (2 * (16 + c) + 1)) & 1)
            e += uce * nc * ncp
        rows.append(col); cols.append(col); data.append(e)

    for c, o, s in pd:                                  # d-O hopping (= build_cu4o12)
        amp = s * t_pd
        for spin in (0, 1):
            p, q = 2 * c + spin, 2 * o + spin
            for col, state in enumerate(basis):
                for a, b in ((p, q), (q, p)):
                    ns, sg = apply_cdag_c(state, a, b)
                    if ns is not None:
                        j = index.get(ns)
                        if j is not None:
                            rows.append(j); cols.append(col); data.append(amp * sg)

    for c in range(4):                                  # pair conversion g: d^2 <-> d'^2 (both dirs)
        du, dd = 2 * c, 2 * c + 1
        pu, pdn = 2 * (16 + c), 2 * (16 + c) + 1
        fwd = [("ann", du), ("ann", dd), ("cre", pdn), ("cre", pu)]      # d^2 -> d'^2
        bwd = [("ann", pu), ("ann", pdn), ("cre", dd), ("cre", du)]      # d'^2 -> d^2
        for ops in (fwd, bwd):
            for col, state in enumerate(basis):
                ns, sg = _apply_string(state, ops)
                if ns is not None:
                    j = index.get(ns)
                    if j is not None:
                        rows.append(j); cols.append(col); data.append(-g * sg)

    H = csr_matrix((data, (rows, cols)), shape=(len(basis), len(basis)))
    return H, basis


def _apply_string(state, ops):
    """Apply a fermion-operator string (rightmost first); return (new_state, sign) or (None, 0)."""
    s, sg = state, 1
    for typ, p in reversed(ops):
        s2, gsign = (_annihilate(s, p) if typ == "ann" else _create(s, p))
        if s2 is None:
            return None, 0
        s, sg = s2, sg * gsign
    return s, sg


def zr_wannier40(params):
    """ZR one-band Wannier embedded in the 40-spin-orbital space (zero weight on d'). (C 40x8, smin)."""
    W16, smin = zr_wannier(params)                      # 16x4 on d-O
    C = np.zeros((40, 8))
    for w in range(4):
        for sp in (0, 1):
            for orb in range(16):
                C[2 * orb + sp, 2 * w + sp] = W16[orb, w]
    return C, smin


def project_dprime(N, Wspin40, params, buffer=24):
    """Lowest C(8,N)+buffer exact states and the one-band projection A (active-det x states)."""
    Mdim = comb(8, N)
    H, basis = build_cu4o12_dprime(N, params)
    k = min(Mdim + buffer, H.shape[0] - 1)
    ncv = min(2 * k + 10, H.shape[0] - 1)
    w, v = eigsh(H, k=k, which="SA", maxiter=100000, tol=1e-9, ncv=ncv)
    o = np.argsort(w)
    w, v = w[o], v[:, o]
    occ = np.array([[m for m in range(40) if (s >> m) & 1] for s in basis])
    WO = Wspin40[occ]
    D = np.array([np.linalg.det(WO[:, :, list(acc)]) for acc in itertools.combinations(range(8), N)])
    return w, D @ v


def metrics(N, Wspin40, params, opmats, kops):
    """R2(<=1,2,3-body), effective U/t, conditioning, and a capture check, on the retained block."""
    w, A = project_dprime(N, Wspin40, params)
    ret = np.sum(A ** 2, axis=0)
    sel = [j for j in range(len(w)) if ret[j] > 0.5]
    captured = (len(sel) == 0) or (max(sel) < len(w) - 1)   # buffer above the last retained state?
    if len(sel) < 2:
        return dict(retained=len(sel), captured=captured, meig=float("nan"),
                    r2_le1=float("nan"), r2_le2=float("nan"), r2_le3=float("nan"),
                    vac2=True, vac3=True, U_over_t=float("nan"), gs=float(w[0]))
    C, Em, meig = chi_block(w, A, sel)
    rows = cumulative_R2(C, Em, [("<=1", kops[1]), ("<=2", kops[2]), ("<=3", kops[3])])
    by = {r[0]: r for r in rows}
    g, _, _, _, _ = decompose(C, Em, opmats)
    tref = abs(g["t"]) if abs(g["t"]) > 1e-9 else 1.0
    return dict(retained=len(sel), captured=captured, meig=meig,
                r2_le1=by["<=1"][4], r2_le2=by["<=2"][4], r2_le3=by["<=3"][4],
                vac2=by["<=2"][5], vac3=by["<=3"][5], U_over_t=g["U"] / tref, gs=float(w[0]))


def main():
    """Run the lambda-sweep (+ omega0 band), the lambda=0 anchor, and write results + figure."""
    stamp = datetime.now().strftime("%Y-%m-%d_%H%M%S")
    out = Path(__file__).resolve().parents[2] / "results" / f"{stamp}_item6-breathing-sweep"
    out.mkdir(parents=True, exist_ok=True)
    L = ["ITEM 6 — breathing/Hirsch-enriched downfold; R2(<=2-body) vs lambda", "=" * 74]

    # grid: omega0=2.5 full lambda for N=5 and N=4; omega0 band (1.5, 4.0) full lambda for N=5 only.
    runs = {5: [(OMEGA0_MAIN, LAMBDAS)] + [(o, LAMBDAS) for o in OMEGA0_BAND],
            4: [(OMEGA0_MAIN, LAMBDAS)]}
    results = {4: {}, 5: {}}
    for N in (5, 4):
        opmats = {k: op4(N, k) for k in OPS}
        kops = {b: kbody_ops(N, b) for b in (1, 2, 3)}
        Wspin40, smin = zr_wannier40({**DBASE})
        for omega0, lams in runs[N]:
            for lam in lams:
                params = {**DBASE, "omega0": omega0, "dU": lam * DU_MAX,
                          "g": lam * G_MAX, "Uce": UCE}
                m = metrics(N, Wspin40, params, opmats, kops)
                results[N][(omega0, lam)] = m
                flag = "" if m["captured"] else "  <-- NOT CAPTURED (raise buffer)"
                L.append(f"N={N} omega0={omega0:.1f} lam={lam:.2f}: retained={m['retained']:2d} "
                         f"min-eig={m['meig']:.3f}  R2(<=2)={m['r2_le2']*100:5.2f}% "
                         f"R2(<=3)={m['r2_le3']*100:5.2f}%  U/t={m['U_over_t']:+.2f}  E0={m['gs']:.4f}"
                         f"{'  [vac2]' if m['vac2'] else ''}{flag}")
        L.append("")

    # lambda=0 anchor verdict
    a5, a4 = results[5][(OMEGA0_MAIN, 0.0)], results[4][(OMEGA0_MAIN, 0.0)]
    e5_emery = float(eigsh(clusters.build_cu4o12(5, DBASE)[0], k=1, which="SA", tol=1e-9,
                           ncv=40)[0][0])
    L.append("lambda=0 ANCHOR (must reproduce Emery):")
    L.append(f"  enriched E0(N=5,lam=0)={a5['gs']:.6f}  vs  Emery E0={e5_emery:.6f}  "
             f"diff={abs(a5['gs']-e5_emery):.2e}")
    L.append(f"  R2(<=2): N=5={a5['r2_le2']*100:.2f}% (Phase-2 ~0.00), "
             f"N=4={a4['r2_le2']*100:.2f}% (Phase-2 ~0.41); retained(N=5)={a5['retained']} (~32)")
    text = "\n".join(L)
    print(text)
    (out / "results.txt").write_text(text, encoding="utf-8")

    np.savez(out / "item6.npz", lambdas=LAMBDAS,
             r2le2_n5=np.array([results[5][(OMEGA0_MAIN, l)]["r2_le2"] for l in LAMBDAS]),
             r2le2_n5_lo=np.array([results[5][(OMEGA0_BAND[0], l)]["r2_le2"] for l in LAMBDAS]),
             r2le2_n5_hi=np.array([results[5][(OMEGA0_BAND[1], l)]["r2_le2"] for l in LAMBDAS]),
             r2le3_n5=np.array([results[5][(OMEGA0_MAIN, l)]["r2_le3"] for l in LAMBDAS]),
             uot_n5=np.array([results[5][(OMEGA0_MAIN, l)]["U_over_t"] for l in LAMBDAS]),
             r2le2_n4=np.array([results[4][(OMEGA0_MAIN, l)]["r2_le2"] for l in LAMBDAS]))
    _figure(results, out / "item6_breathing.png")
    print(f"\n[saved] {out}")
    return text


def _figure(results, path):
    """R2(<=2) vs lambda (N=5 with omega0 band, N=4), plus the U/t and R2(<=3) discriminators."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    lo = [results[5][(OMEGA0_BAND[0], l)]["r2_le2"] * 100 for l in LAMBDAS]
    hi = [results[5][(OMEGA0_BAND[1], l)]["r2_le2"] * 100 for l in LAMBDAS]
    mid = [results[5][(OMEGA0_MAIN, l)]["r2_le2"] * 100 for l in LAMBDAS]
    n4 = [results[4][(OMEGA0_MAIN, l)]["r2_le2"] * 100 for l in LAMBDAS]
    r3 = [results[5][(OMEGA0_MAIN, l)]["r2_le3"] * 100 for l in LAMBDAS]
    uot = [results[5][(OMEGA0_MAIN, l)]["U_over_t"] for l in LAMBDAS]

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    ax[0].fill_between(LAMBDAS, np.minimum(lo, hi), np.maximum(lo, hi), alpha=0.25, color="C0",
                       label=r"$\omega_0$ band [1.5, 4.0]")
    ax[0].plot(LAMBDAS, mid, "o-", color="C0", label=r"N=5 ($\omega_0$=2.5)")
    ax[0].plot(LAMBDAS, n4, "s--", color="C1", label="N=4")
    ax[0].axhline(5, color="r", ls=":", lw=1, label="WIN threshold 5%")
    ax[0].set_xlabel(r"$\lambda$ (breathing strength)")
    ax[0].set_ylabel("R2(<=2-body)  [%]")
    ax[0].set_title("headline: does novelty switch on?")
    ax[0].legend(fontsize=8)
    ax[1].plot(LAMBDAS, uot, "o-", color="C2")
    ax[1].set_xlabel(r"$\lambda$"); ax[1].set_ylabel("effective U/t")
    ax[1].set_title("NULL discriminator: U renormalization")
    ax[2].plot(LAMBDAS, mid, "o-", color="C0", label="R2(<=2)")
    ax[2].plot(LAMBDAS, r3, "^-", color="C3", label="R2(<=3)")
    ax[2].set_xlabel(r"$\lambda$"); ax[2].set_ylabel("R2  [%]")
    ax[2].set_title("WIN check: residual is 3-body?")
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    main()
