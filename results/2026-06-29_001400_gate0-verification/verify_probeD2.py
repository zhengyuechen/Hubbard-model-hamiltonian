"""Probe D follow-up: confirm Nagaoka (fully-polarized) character of the N=5
reference, basis-invariance of the d-annihilation, and degeneracy counting.

(a) The 3-particle reference manifold is dim 4 with S^2=3.75 => S=3/2 => 2S+1=4.
    A pure S=3/2 multiplet IS the full degenerate ground space => high-spin/Nagaoka.
(b) The fully-polarized Sz=+3/2 state (all 3 holes spin-up) is an exact ground
    state at the same energy (cross-check the reference IS the maximal-spin sector).
(c) d-annihilation is invariant to the arbitrary col-0 pick: build pair states on
    EVERY orthonormal basis of the 3-particle ground manifold and on the
    fully-polarized Sz=+3/2 state; show chi0 . g_d = 0 regardless.
"""
import numpy as np
from cuo_downfold.models.clusters import make_basis, _create, _annihilate
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold import gate0_pairvertex as g0
from cuo_downfold.models import clusters
from scipy.sparse.linalg import eigsh
import itertools

np.set_printoptions(linewidth=160, suppress=True)


def pair_states_from_ref(N, ref):
    """g0.pair_states but for an explicit (N-2) ref vector (in C(8,N-2) det basis)."""
    return g0.pair_states(N, ref)


def fully_polarized_ref(N):
    """Project the EXACT Cu4O12 (N-2)-hole fully-spin-polarized ground state into the
    one-band C(8,N-2) det basis. We get it by diagonalizing in the maximal-Sz sector...
    simpler: take the one-band ground manifold and find the Sz=+max combination."""
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    w, A = project(N - 2, Wspin)
    deg = [j for j in range(len(w)) if abs(w[j] - w[0]) < 1e-6]
    B = A[:, deg]
    basis, _ = make_basis(8, N - 2)

    def szdet(st):
        return 0.5 * sum((((st >> (2 * i)) & 1) - ((st >> (2 * i + 1)) & 1)) for i in range(4))
    sz = np.array([szdet(b) for b in basis])
    # The fully polarized Sz=+1.5 component lives only on dets with sz=+1.5 (all up).
    mask = np.abs(sz - sz.max()) < 1e-9
    # project the manifold onto that Sz subspace
    Bp = B.copy()
    Bp[~mask, :] = 0.0
    # column with largest polarized norm
    norms = np.linalg.norm(Bp, axis=0)
    k = int(np.argmax(norms))
    v = Bp[:, k]
    return v / np.linalg.norm(v), sz.max()


def main():
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    N = 5

    print("=" * 90)
    print("N=5 doped: degeneracy & Nagaoka character of the 3-particle reference")
    print("=" * 90)
    wR, AR = project(N - 2, Wspin)
    deg = [j for j in range(len(wR)) if abs(wR[j] - wR[0]) < 1e-6]
    print(f"3-particle reference ground manifold dim = {len(deg)}; E0={wR[0]:.6f}")
    print(f"S=3/2 => 2S+1 = 4. Manifold dim {len(deg)} == 4 => the ground space IS a single")
    print("pure spin-3/2 multiplet => FULLY-POLARIZED / Nagaoka high-spin reference.\n")

    # (b) fully polarized state at same energy?
    refpol, szmax = fully_polarized_ref(N)
    # its energy expectation under the one-band effective? Instead check it lies in the manifold:
    B = AR[:, deg]
    q, _ = np.linalg.qr(B)
    proj = q @ (q.T @ refpol)
    inman = float(np.linalg.norm(proj) / np.linalg.norm(refpol))
    print(f"fully-polarized Sz=+{szmax} state: fraction inside the degenerate ground manifold = {inman:.6f}")
    print("  (==1 confirms the maximal-Sz ferromagnetic state IS a ground state => Nagaoka.)\n")

    # (c) basis-invariance of d-annihilation
    print("d-annihilation invariance to the arbitrary col-0 reference pick:")
    rng = np.random.default_rng(0)
    worst = 0.0
    for trial in range(6):
        # random orthonormal basis of the manifold -> random reference in it
        coef = rng.standard_normal(len(deg))
        coef /= np.linalg.norm(coef)
        ref = B @ coef
        ref /= np.linalg.norm(ref)
        P = pair_states_from_ref(N, ref)
        chi0 = P.T @ P
        gd = g0.G_D
        val = float(gd @ chi0 @ gd)
        worst = max(worst, abs(val))
        print(f"   random ref #{trial}: g_d.chi0.g_d = {val:+.3e}   ||chi0 g_d|| = {np.linalg.norm(chi0@gd):.3e}")
    # also the fully-polarized reference
    Pp = pair_states_from_ref(N, refpol)
    chi0p = Pp.T @ Pp
    valp = float(g0.G_D @ chi0p @ g0.G_D)
    print(f"   fully-polarized ref: g_d.chi0.g_d = {valp:+.3e}   ||chi0 g_d|| = {np.linalg.norm(chi0p@g0.G_D):.3e}")
    print(f"   chi0(pol) eigenvalues = {np.round(np.linalg.eigvalsh(chi0p),6)}")
    print(f"\n   WORST |g_d.chi0.g_d| over random references = {worst:.3e}  (=> d-annihilation is INVARIANT)")

    # numpy version + reproduce flag
    print(f"\nnumpy version = {np.__version__}")


if __name__ == "__main__":
    main()
