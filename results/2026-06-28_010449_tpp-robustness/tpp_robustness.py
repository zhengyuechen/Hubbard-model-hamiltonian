#!/usr/bin/env python3
"""Red-team item 1: does turning on O-O hopping (t_pp) in Cu4O12 change the operator-hunt null?

The paper's operator hunt + failure map ran on Cu4O12 with t_pp=0 (no O-O hopping) -- the term
that most readily generates oxygen-mediated 3-site / ring / correlated operators. This re-runs the
named-dictionary R2, the complete-2-body-basis R2(<=2), the oxygen weight, and the joint
cross-sector fit at t_pp = 0 (anchor; must reproduce the paper) and t_pp = 0.65 eV (physical HS).

Projector held FIXED (zr_wannier uses a local Cu+4O block that ignores t_pp), so this tests whether
the *true* t_pp Hamiltonian downfolds to a more-than-2-body model on the standard ZR space.
"""
import sys, time
import numpy as np
from scipy.sparse.linalg import eigsh
sys.path.insert(0, "src")
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project, chi_block, decompose, op4, OPS, PHYS
from cuo_downfold.phase2_complete_basis import kbody_ops, cumulative_R2
from cuo_downfold.models import clusters

TPPS = [0.0, 0.65]
W, smin = zr_wannier(HS)            # projector is t_pp-independent by construction
Wspin = spin_lift(W)
opmats = {N: {k: op4(N, k) for k in OPS} for N in (3, 4, 5)}     # t_pp-independent
ops12  = {N: (kbody_ops(N, 1), kbody_ops(N, 2)) for N in (3, 4, 5)}

def oxygen_weight(N):
    H, basis = clusters.build_cu4o12(N, HS)
    w, v = eigsh(H, k=1, which="SA", maxiter=60000, tol=1e-9, ncv=min(40, H.shape[0] - 1))
    g = v[:, 0] ** 2
    nCu = nO = 0.0
    for orb in range(16):
        col = np.fromiter((((s >> (2*orb)) & 1) + ((s >> (2*orb+1)) & 1) for s in basis), float, len(basis))
        wt = float((g * col).sum())
        if orb < 4: nCu += wt
        else: nO += wt
    return nCu, nO

L = []
def P(s): L.append(s); print(s, flush=True)

P("t_pp ROBUSTNESS of the Cu4O12 operator hunt (fixed ZR projector; t_pp in the true Hamiltonian)")
P("=" * 92)
P(f"ZR Wannier Lowdin min-eig = {smin:.3f}  (projector is identical at all t_pp)")
for tpp in TPPS:
    HS["t_pp"] = tpp
    t0 = time.time()
    P(f"\n################  t_pp = {tpp} eV  ################")
    for N, lab in ((4, "parent"), (5, "doped")):
        nCu, nO = oxygen_weight(N)
        P(f"  O-weight {lab:6s} N={N}: holes Cu={nCu:.3f}  O={nO:.3f}   O-fraction={nO/(nCu+nO):.3f}")
    blocks = {}
    for N in (3, 4, 5):
        w, A = project(N, Wspin)
        ret = (A ** 2).sum(0)
        sel = [j for j in range(len(w)) if ret[j] > 0.5]
        C, Em, meig = chi_block(w, A, sel)
        g, r2, r2c, rank, _ = decompose(C, Em, opmats[N])
        ops1, ops2 = ops12[N]
        cb = cumulative_R2(C, Em, [("<=1", ops1), ("<=2", ops2)])
        _, _, rk2, full2, r2_2, vac2 = cb[-1]
        blocks[N] = dict(C=C, Em=Em, opmats=opmats[N])
        P(f"  N={N}: matched {len(sel):>2}, min-eig(M)={meig:.3f}, rank {rank}/{len(OPS)}, "
          f"named-R2={r2*100:5.2f}%  |  complete-2body R2(<=2)={r2_2*100:5.2f}% "
          f"(rank {rk2}/{full2}{' VACUOUS' if vac2 else ''})")
    # joint cross-sector fit
    target = np.concatenate([np.diag(blocks[N]["Em"]).ravel() for N in (3, 4, 5)])
    shared = {a: np.concatenate([(blocks[N]["C"].T @ blocks[N]["opmats"][a] @ blocks[N]["C"]).ravel()
                                 for N in (3, 4, 5)]) for a in PHYS}
    Msh = np.column_stack([shared[a] for a in PHYS])
    sizes = {N: blocks[N]["C"].shape[1] ** 2 for N in (3, 4, 5)}
    total = sum(sizes.values()); gauge = []; off = 0
    for N in (3, 4, 5):
        c = np.zeros(total); c[off:off + sizes[N]] = np.eye(blocks[N]["C"].shape[1]).ravel()
        gauge.append(c); off += sizes[N]
    Mj = np.column_stack([Msh] + gauge)
    gj, *_ = np.linalg.lstsq(Mj, target, rcond=None)
    rj = float(np.linalg.norm(Mj @ gj - target) / np.linalg.norm(target))
    tref = abs(gj[PHYS.index("t")]) or 1.0
    P(f"  joint cross-sector R2 = {rj*100:.2f}%   shared V/t = {gj[PHYS.index('V')]/tref:+.2f}, "
      f"U/t = {gj[PHYS.index('U')]/tref:+.2f}   ({time.time()-t0:.0f}s)")

P("\nReading: if R2(<=2) stays ~0 and named-R2 ~0 at t_pp=0.65, the 2-body/extended-Hubbard null is")
P("robust to O-O hopping. If R2(<=2) rises with t_pp, the t_pp=0 choice had suppressed the novelty.")
open("results/2026-06-28_010449_tpp-robustness/results.txt", "w").write("\n".join(L))
