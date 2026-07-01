#!/usr/bin/env python3
"""Honest, calibrated downfolding harness (Path 2, Step 1).

One trustworthy measurement, `assess(builder, params, N)`, with every gate implemented as code and
proven on the four frozen calibration cases. Frozen spec:
docs/2026-06-28-honest-harness-calibration-preregistration.md (v4).

Reuses the audited engine unchanged (build_cu4o12, zr_wannier, spin_lift, chi_block, decompose,
op4, OPS, kbody_ops, cumulative_R2); adds only the manifold finder, the two-number conditioning gate,
the operator arm (incl. the complete-<=2-body headline metric), op_ring + the dual rank gate, and the
synthetic / stress / embedded calibration targets.
"""
from functools import lru_cache

import numpy as np

from cuo_downfold.phase2_decompose import op4, decompose, OPS, chi_block
from cuo_downfold.phase2_complete_basis import kbody_ops, cumulative_R2
from cuo_downfold.phase2_hunt import zr_wannier, spin_lift
from cuo_downfold.failure_map import project_at


def assess_states(w, A, N, sel=None, zr_cond=1.0):
    """Gate + decompose a set of exact low states already projected onto the one-band space.

    ``A`` (active-det x states) is the projection of the exact states onto the one-band determinants;
    ``sel`` selects the retained sub-manifold (default all). Returns both conditioning numbers, the
    CLEAN/MARGINAL verdict, and both operator-arm metrics. Shared by the cluster path (``assess``) and
    the synthetic end-to-end case (Case 4).
    """
    if sel is None:
        sel = list(range(len(w)))
    C, Em, min_eig_M = chi_block(w, A, sel)
    arm = operator_arm(C, Em, N)
    return dict(zr_cond=float(zr_cond), min_eig_M=float(min_eig_M),
                verdict=conditioning(zr_cond, min_eig_M), n_retained=len(sel),
                chi=C, energies=Em, **arm)


def assess(params, N):
    """Full downfolding chain on Cu4O12 at given params/sector, returning the gated verdict.

    zr_wannier (orbital conditioning) -> project the exact low states onto the one-band space ->
    keep the retained (>0.5) sub-manifold -> chi_block (many-body conditioning) -> operator arm.
    """
    W, zr_cond = zr_wannier(params)
    w, A = project_at(N, spin_lift(W), params)
    ret = (A ** 2).sum(axis=0)
    sel = [j for j in range(len(w)) if ret[j] > 0.5]
    return assess_states(w, A, N, sel=sel, zr_cond=float(zr_cond))


def _beyond2_part(M, N):
    """Component of operator ``M`` orthogonal to the <=2-body span (its genuine >2-body content)."""
    Q = _span_basis(N, 2)
    f = np.asarray(M, dtype=float).ravel()
    return (f - Q @ (Q.T @ f)).reshape(np.asarray(M).shape)


def embedded_block(H_low, w_vec, G):
    """(dim+1)x(dim+1) Hamiltonian: one-band block ``H_low`` + a single high state at ``G`` coupled by |w>.

    Its 2nd-order downfold onto the one-band block generates ``H_low - |w><w|/G``; the >2-body part of
    ``-|w><w|/G`` is the operator the harness must detect end-to-end (Case 4).
    """
    H_low = np.asarray(H_low, dtype=float)
    dim = H_low.shape[0]
    H = np.zeros((dim + 1, dim + 1))
    H[:dim, :dim] = H_low
    H[:dim, dim] = w_vec
    H[dim, :dim] = w_vec
    H[dim, dim] = G
    return H


@lru_cache(maxsize=None)
def _le2_mats(N):
    """Cached tuple of all <=2-body operator matrices on the C(8,N) one-band sector."""
    return tuple(kbody_ops(N, 1)) + tuple(kbody_ops(N, 2))


@lru_cache(maxsize=None)
def _ops_mats(N):
    """Cached tuple of the named extended-Hubbard (OPS) operator matrices on the C(8,N) sector."""
    return tuple(op4(N, k) for k in OPS)


def _op_rank(mats):
    """Numerical rank of a set of operators viewed as vectors in operator (Hilbert-Schmidt) space."""
    return int(np.linalg.matrix_rank(np.array([M.ravel() for M in mats]), tol=1e-9))


@lru_cache(maxsize=None)
def _le3_mats(N):
    """Cached tuple of all <=3-body operator matrices on the C(8,N) one-band sector."""
    return _le2_mats(N) + tuple(kbody_ops(N, 3))


@lru_cache(maxsize=None)
def _span_basis(N, order):
    """Orthonormal basis (d^2 x r) of the <=order-body operator span, for fast in-span tests."""
    mats = _le2_mats(N) if order == 2 else _le3_mats(N)
    A = np.array([M.ravel() for M in mats])          # (n_ops, d^2)
    U, S, _ = np.linalg.svd(A.T, full_matrices=False)
    r = int((S > 1e-9 * S[0]).sum())
    return U[:, :r]


def _genuine_beyond(O, N, order):
    """True iff operator ``O`` has weight outside the <=order-body span (genuinely (order+1)-body+)."""
    Q = _span_basis(N, order)
    f = np.asarray(O, dtype=float).ravel()
    resid = f - Q @ (Q.T @ f)
    return np.linalg.norm(resid) > 1e-9 * max(1.0, np.linalg.norm(f))


def wellposed(O, N):
    """True iff ``O`` is a genuine, independent addition to BOTH the OPS and the complete <=2-body bases.

    Implements v4's frozen well-posedness gate on the same C(8,N) one-band basis the calibration uses:
    ``rank([OPS, O]) == rank(OPS)+1`` AND ``rank([<=2body, O]) == rank(<=2body)+1`` AND
    ``rank(<=2body) < full Hermitian-operator dim`` (non-vacuity). A zero operator adds no rank; an
    in-span operator does not augment -- both are rejected.
    """
    O = np.asarray(O, dtype=float)
    dim = O.shape[0]
    le2, ops = _le2_mats(N), _ops_mats(N)
    r_le2 = _op_rank(le2)
    if r_le2 >= dim * (dim + 1) // 2:
        return False
    aug_le2 = _op_rank(le2 + (O,)) == r_le2 + 1
    aug_ops = _op_rank(ops + (O,)) == _op_rank(ops) + 1
    return bool(aug_le2 and aug_ops)


def op_extra(N):
    """A rank-gate-selected beyond-2-body (3-body) operator outside OPS and the <=2-body span.

    Calibrates the headline ``R2(<=2)`` metric, which is the Frobenius residual orthogonal to the
    *entire* <=2-body span and so registers ANY >=3-body content by linearity; a 3-body injection is the
    lowest-order (most stringent) such test. v4 freezes the rank-augmentation gate as the operational
    definition of a valid ``O_extra``; this returns the first 3-body operator (deterministic enumeration
    order) that passes ``wellposed``.

    NOTE: this validates the *metric's* sensitivity to >=3-body content. It does NOT by itself establish
    that an independent *4-body* ring/plaquette operator exists on these finite sectors; whether such an
    operator exists (and is therefore directly, not just by-linearity, calibrated) is settled by the
    body-order rank diagnostic and recorded in the findings.
    """
    for O in kbody_ops(N, 3):
        if wellposed(O, N):
            return O
    raise RuntimeError(f"no rank-augmenting 3-body operator found at N={N}")


def op_extra4(N):
    """First wellposed 4-body operator (deterministic order) -- directly calibrates 'no ring/plaquette'.

    Independent 4-body operators exist only where the body-order rank diagnostic shows >=4-body content
    (N=4 on the Cu4O12 one-band cluster; they vanish at N=3 by particle count and collapse into <=3-body
    at N=5). Raises if none exists -- the caller treats that sector's 4-body claim as vacuous.
    """
    for O in kbody_ops(N, 4):
        if _genuine_beyond(O, N, order=3):   # genuinely 4-body = augments the <=3-body span
            return O
    raise RuntimeError(f"no genuine 4-body operator at N={N} (4-body content vacuous here)")


def synthetic_target(N, O, target_r2=0.15):
    """Build a one-band target H = (extended-Hubbard) + c*O with c set so complete R2(<=2) ~= target_r2.

    Returns (V, E, c): the eigenvectors V (perfectly-conditioned chi basis), eigenvalues E, and the
    injection strength c. ``c`` is calibrated numerically (R2 is ~linear in c at small c) rather than
    guessed, so detectability is guaranteed by construction.
    """
    H2 = 0.25 * op4(N, "t") + 2.5 * op4(N, "U") + 0.4 * op4(N, "V")

    def r2_at(c):
        E, V = np.linalg.eigh(H2 + c * O)
        return operator_arm(V, E, N)["complete_r2_le2"], (V, E)

    c = 1.0
    for _ in range(4):                       # 2-3 linear refinements land in [0.13, 0.17]
        r, (V, E) = r2_at(c)
        if 0.13 <= r <= 0.17:
            break
        c *= target_r2 / max(r, 1e-9)
    return V, E, c


def recover(N, V, E, O):
    """Refit diag(E) (in chi basis V) onto [<=2-body, O]; return (coefficient of O, fractional residual)."""
    le2 = _le2_mats(N)
    cols = [(V.T @ M @ V).ravel() for M in le2] + [(V.T @ O @ V).ravel()]
    design = np.column_stack(cols)
    target = np.diag(E).ravel()
    g, *_ = np.linalg.lstsq(design, target, rcond=None)
    resid = float(np.linalg.norm(design @ g - target) / np.linalg.norm(target))
    return float(g[-1]), resid


def operator_arm(C, Em, N):
    """Decompose H_eff (eigenvalues ``Em`` in the chi basis ``C``) onto the operator dictionaries.

    Returns both the named extended-Hubbard arm (``decompose``/``OPS``: couplings, R2, centered-R2,
    rank) and the *headline* complete-by-body-order arm (``cumulative_R2``/``kbody_ops``): the residual
    ``complete_r2_le2`` not captured by operators of body order <= 2, with its non-vacuity rank check.
    """
    opmats = {k: op4(N, k) for k in OPS}
    couplings, ops_r2, ops_cr2, rank, _ = decompose(C, Em, opmats)
    rows = cumulative_R2(C, Em, [("<=1", kbody_ops(N, 1)), ("<=2", kbody_ops(N, 2))])
    _, _, c_rank, c_full, c_r2, c_vac = rows[-1]   # the <=2-body row
    return dict(couplings=couplings, ops_r2=ops_r2, ops_centered_r2=ops_cr2, rank=rank,
                complete_r2_le2=c_r2, complete_rank=c_rank, complete_full=c_full, vacuous=c_vac)


def degeneracy_count(w, rtol=1e-3):
    """Size of the ground (lowest-energy) manifold under a *relative* degeneracy tolerance.

    Consecutive sorted levels join the ground manifold while their gap is below
    ``rtol * max(1, |E|)`` (scaled to the energy magnitude, so it is correct at large |E| where an
    absolute tolerance would spuriously split a true degeneracy). Returns the count of the lowest
    contiguous group.
    """
    w = np.sort(np.asarray(w, dtype=float))
    n = 1
    for i in range(1, len(w)):
        scale = max(1.0, abs(w[i - 1]), abs(w[i]))
        if (w[i] - w[i - 1]) <= rtol * scale:
            n += 1
        else:
            break
    return n


def residual_ok(H, w, v, tol=1e-6):
    """True iff every (w_j, v_j) is an eigenpair of H to relative residual ``tol``.

    Guards against silently accepting a non-converged or ghost vector: checks
    ``||H v_j - w_j v_j|| / ||v_j|| < tol`` for each column j.
    """
    A = H.toarray() if hasattr(H, "toarray") else np.asarray(H, dtype=float)
    w = np.asarray(w, dtype=float)
    v = np.asarray(v, dtype=float)
    for j in range(v.shape[1]):
        vj = v[:, j]
        nv = np.linalg.norm(vj)
        if nv < 1e-14:
            return False
        if np.linalg.norm(A @ vj - w[j] * vj) / nv >= tol:
            return False
    return True


def conditioning(zr_cond, min_eig_M):
    """Verdict on whether a downfold is trustworthy: CLEAN iff both conditioning numbers are healthy.

    ``zr_cond`` is the Loewdin (orbital-basis) overlap minimum eigenvalue; ``min_eig_M`` is the
    many-body projected-state overlap minimum eigenvalue. CLEAN iff zr_cond >= 0.05 AND
    min_eig_M >= 0.5; otherwise MARGINAL (no couplings/R2 are interpreted on a MARGINAL manifold).
    """
    return "CLEAN" if (zr_cond >= 0.05 and min_eig_M >= 0.5) else "MARGINAL"
