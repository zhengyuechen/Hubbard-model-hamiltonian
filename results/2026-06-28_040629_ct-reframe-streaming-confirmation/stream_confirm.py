"""Empirical confirmation: the streaming complete-<=2-body operator arm runs on the 16-mode two-band
space at cuprate filling. Build each Sz-conserving <=2-body operator sparse, project to C^T O C (kxk),
discard; time it; compute the non-vacuity rank. No two-band cluster needed -- this stresses the OPERATOR
ARM, which is the feasibility question."""
import sys; sys.path.insert(0, "src")
import itertools, time, tracemalloc
import numpy as np
import scipy.sparse as sp
from cuo_downfold.models.clusters import make_basis
from cuo_downfold.phase2_complete_basis import _apply_ops

def stream_le2(n_modes, N):
    basis, index = make_basis(n_modes, N)
    d = len(basis)
    szsum = lambda ids: sum(1 if o % 2 == 0 else -1 for o in ids)
    for k in (1, 2):
        sets = list(itertools.combinations(range(n_modes), k))
        for cre in sets:
            for ann in sets:
                if szsum(cre) != szsum(ann):
                    continue
                oplist = [("cre", a) for a in cre] + [("ann", b) for b in ann]
                r, c, v = [], [], []
                for col, s in enumerate(basis):
                    ns, sg = _apply_ops(s, oplist)
                    if ns is not None and ns in index:
                        r.append(index[ns]); c.append(col); v.append(sg)
                if not v:
                    continue
                M = sp.csr_matrix((v, (r, c)), shape=(d, d))
                M = 0.5 * (M + M.T)
                if abs(M).max() > 1e-12:
                    yield M, d

for N in (4, 5):
    kk = 60
    rng = np.random.default_rng(0)
    t0 = time.time(); tracemalloc.start()
    cols, nops, d = [], 0, None
    Cmat = None
    for O, d in stream_le2(16, N):
        if Cmat is None:
            Cmat, _ = np.linalg.qr(rng.standard_normal((d, kk)))   # orthonormal chi basis d x k
        cols.append((Cmat.T @ (O @ Cmat)).ravel()); nops += 1
    design = np.array(cols)                                         # nops x k^2
    rank = int(np.linalg.matrix_rank(design.T, tol=1e-9))
    peak = tracemalloc.get_traced_memory()[1] / 1e6; tracemalloc.stop()
    full = kk * (kk + 1) // 2
    print(f"N={N}: dim={d}  nops(<=2-body)={nops}  time={time.time()-t0:.1f}s  "
          f"rank={rank}/{full}  non-vacuous={rank < full}  peak_py_mem={peak:.0f}MB")
