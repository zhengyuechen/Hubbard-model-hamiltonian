#!/usr/bin/env python3
"""Phase 2 — automatic complete few-body operator basis (provable completeness).

Replaces the 14 hand-named operators with the COMPLETE set of Sz-conserving fermion-string
operators, generated automatically by body order (1-body, then 1+2-body). For each charge sector we
decompose H_eff (on the conditioning-clean sub-manifold) onto the cumulative basis and report:
  - R2(<=k-body): residual not captured by operators up to body order k. R2(<=2) ~ 0 means the
    effective model is a pure 2-body (extended-Hubbard) operator -- NO 3-site/ring/plaquette term of
    any kind is needed, named or not.
  - a vacuity guard: if the operators span the full symmetric-operator space of the (small)
    sub-manifold, R2 is trivially 0 and the test has no teeth (reported honestly).

Run: PYTHONPATH=src python -m cuo_downfold.phase2_complete_basis
"""

import itertools
from math import comb

import numpy as np

from cuo_downfold.models.clusters import make_basis
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project, chi_block, _apply_ops


def kbody_ops(N, k):
    """All real-symmetric Sz-conserving k-body operators c†(A)c(B) on the N-hole one-band sector."""
    basis, index = make_basis(8, N)
    d = len(basis)

    def szsum(idxs):
        return sum(1 if (o % 2 == 0) else -1 for o in idxs)   # mode even = up(+1), odd = down(-1)

    sets = list(itertools.combinations(range(8), k))
    ops = []
    for cre in sets:
        for ann in sets:
            if szsum(cre) != szsum(ann):
                continue
            oplist = [("cre", a) for a in cre] + [("ann", b) for b in ann]
            M = np.zeros((d, d))
            for col, s in enumerate(basis):
                ns, sg = _apply_ops(s, oplist)
                if ns is not None and ns in index:
                    M[index[ns], col] += sg
            Msym = 0.5 * (M + M.T)
            if np.abs(Msym).max() > 1e-12:
                ops.append(Msym)
    return ops


def cumulative_R2(C, Em, op_groups):
    """R2 of H_eff (diag(Em) in chi basis) against operators up to each body order; with rank/vacuity."""
    target = np.diag(Em).ravel()
    k = C.shape[1]
    full_sym = k * (k + 1) // 2
    out = []
    design_cols = []
    for order, ops in op_groups:
        for O in ops:
            design_cols.append((C.T @ O @ C).ravel())
        M = np.column_stack(design_cols)
        g, *_ = np.linalg.lstsq(M, target, rcond=None)
        r2 = float(np.linalg.norm(M @ g - target) / np.linalg.norm(target))
        rank = int(np.linalg.matrix_rank(M, tol=1e-9))
        vacuous = rank >= full_sym - 1
        out.append((order, len(design_cols), rank, full_sym, r2, vacuous))
    return out


def main():
    """Per-sector completeness test on the retained sub-manifold."""
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    L = []
    L.append("PHASE 2 — automatic complete few-body basis: at what body order is H_eff captured?")
    L.append("=" * 80)
    for N in (3, 4, 5):
        w, A = project(N, Wspin)
        ret = np.sum(A ** 2, axis=0)
        sel = [j for j in range(len(w)) if ret[j] > 0.5]
        C, Em, meig = chi_block(w, A, sel)
        ops1 = kbody_ops(N, 1)
        ops2 = kbody_ops(N, 2)
        rows = cumulative_R2(C, Em, [("<=1-body", ops1), ("<=2-body", ops2)])
        L.append(f"\nN={N}: sub-manifold k={len(sel)}, symmetric-op space dim={len(sel)*(len(sel)+1)//2}, "
                 f"generated {len(ops1)} 1-body + {len(ops2)} 2-body operators")
        for order, nops, rank, full, r2, vac in rows:
            tag = "  <-- VACUOUS (operators span the whole small manifold; no teeth)" if vac else ""
            L.append(f"   {order:>9}: {nops} ops, independent rank {rank}/{full},  R2 = {r2*100:.2f}%{tag}")
        L.append("   reading: R2(<=2-body) ~ 0 with rank < full  =>  H_eff is a pure 2-body")
        L.append("            (extended-Hubbard) operator; no 3-site/ring/plaquette term is needed.")
    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
