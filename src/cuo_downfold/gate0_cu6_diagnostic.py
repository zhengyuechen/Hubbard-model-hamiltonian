"""Nagaoka diagnostic for larger clusters — the cheap gate that decides whether a 6-Cu
geometry escapes the finite-cluster wall that killed Gate 0 at the doped filling on Cu4O12.

Gate 0's doped read uses the (n_cu-1)-hole ground state as the pairing reference. On the 2x2
Cu4O12 plaquette that reference is a fully-polarized S=3/2 Nagaoka ferromagnet, which cannot host
an inter-site singlet pair (=> the d-channel was structurally annihilated). This script computes
the TOTAL SPIN of that doped reference (and the parent reference) on candidate geometries, so we
learn which 6-Cu cluster gives a LOW-spin doped reference BEFORE paying for the full ~C(12,N)-state
gate run. Only the ground manifold is needed, so it is cheap.

Calibration: build_cu_grid(cu4_positions()) must reproduce the audited build_cu4o12 spectrum, and
Cu4O12's doped reference must come back S=3/2 (reproducing the verified wall).
"""
import datetime
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import eigsh

from cuo_downfold.models.clusters import _create, _annihilate
from cuo_downfold.models import clusters as C
from cuo_downfold.models.clusters_multi import build_cu_grid, cu_grid_positions, cu4_positions


def low_states(H, k=16):
    """Lowest k (eigenvalues, eigenvectors) of a sparse Hermitian H."""
    k = min(k, H.shape[0] - 1)
    w, v = eigsh(H, k=k, which="SA", maxiter=80000, tol=1e-9,
                 ncv=min(max(2 * k + 1, 20), H.shape[0] - 1))
    o = np.argsort(w)
    return w[o], v[:, o]


def s2_manifold(vecs, basis, n_spatial):
    """<S^2> matrix (k x k) over total spin S = sum over ALL spatial orbitals (Cu and O).

    S^2 = S- S+ + Sz^2 + Sz with S- = (S+)^dagger (guarantees PSD). Computed by applying S+
    to each eigenvector (no dense S^2). Eigenvalues of the degenerate-manifold block give S(S+1).
    """
    index = {s: i for i, s in enumerate(basis)}
    D, k = vecs.shape
    sz = np.array([0.5 * sum(((s >> (2 * o)) & 1) - ((s >> (2 * o + 1)) & 1)
                             for o in range(n_spatial)) for s in basis])
    SpV = np.zeros((D, k))
    for col, s in enumerate(basis):
        amp = vecs[col]
        if not amp.any():
            continue
        for o in range(n_spatial):
            a, g1 = _annihilate(s, 2 * o + 1)      # remove down
            if a is None:
                continue
            c, g2 = _create(a, 2 * o)              # add up
            if c is None:
                continue
            j = index.get(c)
            if j is not None:
                SpV[j] += (g1 * g2) * amp
    G = SpV.T @ SpV
    G += vecs.T @ ((sz ** 2)[:, None] * vecs)
    G += vecs.T @ (sz[:, None] * vecs)
    return 0.5 * (G + G.T)


def spin_of(s2):
    return (-1 + np.sqrt(1 + 4 * max(s2, 0.0))) / 2


def reference_spin(H, basis, n_spatial, tol=1e-6):
    """Spin content of the ground manifold of H (the pairing reference)."""
    w, v = low_states(H)
    E0 = w[0]
    deg = int(np.sum(w < E0 + tol))
    G = s2_manifold(v[:, :deg], basis, n_spatial)
    s2vals = np.linalg.eigvalsh(G)
    spins = sorted({round(float(spin_of(x)), 2) for x in s2vals})
    return E0, deg, s2vals, spins


def run(geoms, out=None):
    L = ["GATE-0 NAGAOKA DIAGNOSTIC — spin of the (n_cu-1)-hole doped reference per geometry",
         "Cu4O12 doped ref must be S=3/2 (the verified wall); a 6-Cu geometry ESCAPES if its",
         "doped reference is low-spin (S=1/2 ideally), allowing the singlet d-wave pair channel.",
         "=" * 92]
    # calibration: general builder vs audited build_cu4o12
    Hc, _, _ = build_cu_grid(cu4_positions(), 3)
    Hr, _ = C.build_cu4o12(3, {})
    wc, _ = low_states(Hc, 6); wr, _ = low_states(Hr, 6)
    ok = np.allclose(np.sort(wc)[:6], np.sort(wr)[:6], atol=1e-6)
    L.append(f"[calibration] build_cu_grid(cu4) vs build_cu4o12 lowest-6 match: {ok}\n")

    for name, Hbuild, n_cu in geoms:
        L.append(f"### {name}  (n_cu={n_cu})")
        for tag, Nref in [("parent ref (n_cu-2)", n_cu - 2), ("DOPED ref (n_cu-1)", n_cu - 1)]:
            H, basis, info = Hbuild(Nref)
            E0, deg, s2vals, spins = reference_spin(H, basis, info["n_spatial"])
            verdict = ""
            if "DOPED" in tag:
                verdict = ("  <- HIGH-SPIN (Nagaoka wall persists)" if max(spins) >= 1.4
                           else "  <- LOW-SPIN: escapes the wall")
            L.append(f"   {tag:22s} N={Nref}  dim={H.shape[0]:>8d}  E0={E0:.4f}  deg={deg}  "
                     f"S in {spins}{verdict}")
            L.append(f"        manifold S^2 eigenvalues = {np.round(s2vals, 3).tolist()}")
        L.append("")
    text = "\n".join(L)
    print(text)
    if out:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text(text, encoding="utf-8")
    return text


def main():
    P = {}  # default params (match build_cu4o12)
    geoms = [
        ("Cu4O12 2x2 full-O (CONTROL, known wall)",
         lambda N: build_cu_grid(cu4_positions(), N, P), 4),
        ("Cu6 2x3 bridging-O (Cu6O7)",
         lambda N: build_cu_grid(cu_grid_positions(3, 2), N, P, bridging_only=True), 6),
        ("Cu6 1x6 chain bridging-O",
         lambda N: build_cu_grid(cu_grid_positions(6, 1), N, P, bridging_only=True), 6),
    ]
    stamp = datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S")
    out = Path(__file__).resolve().parents[2] / "results" / f"{stamp}_gate0-cu6-nagaoka" / "diagnostic.txt"
    run(geoms, out=out)


if __name__ == "__main__":
    main()
