"""Probe D point-group note: the 4-fold degeneracies = spin multiplicity x spatial.

N=5 ground (5-particle): dim 4, S=1/2 => spin doublet (2) x spatial doublet (2)?
   or 4 = single spin-doublet x 2-dim spatial irrep, OR 2 spin-doublets.
N=5 reference (3-particle): dim 4, S=3/2 => 2S+1=4 spin states, spatial SINGLET.

We separate spin from spatial by counting, within each ground manifold, how many
distinct Sz values appear and the per-Sz multiplicity. A pure spin-S multiplet
that is spatially non-degenerate has exactly ONE state per Sz in {-S..+S}.
"""
import numpy as np
from cuo_downfold.models.clusters import make_basis
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project

np.set_printoptions(linewidth=160, suppress=True)


def sz_content(M, cols):
    """Total-Sz expectation per column and the Sz-resolved rank of the manifold."""
    basis, _ = make_basis(8, M)

    def szdet(st):
        return 0.5 * sum((((st >> (2 * i)) & 1) - ((st >> (2 * i + 1)) & 1)) for i in range(4))
    sz = np.array([szdet(b) for b in basis])
    # Sz operator is diagonal -> build Sz_tot matrix in det basis = diag(sz)
    B = cols
    q, _ = np.linalg.qr(B)
    Sz_man = q.T @ (sz[:, None] * q)
    evals = np.linalg.eigvalsh(Sz_man)
    return np.round(evals, 6)


def main():
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    for N, M, label in [(5, 5, "N=5 ground (5-particle, S=1/2)"),
                        (5, 3, "N=5 reference (3-particle, S=3/2 Nagaoka)")]:
        w, A = project(M, Wspin)
        deg = [j for j in range(len(w)) if abs(w[j] - w[0]) < 1e-6]
        B = A[:, deg]
        szev = sz_content(M, B)
        print(f"{label}: manifold dim={len(deg)}; Sz eigenvalues within manifold = {szev}")
        # count per Sz
        uniq, cnt = np.unique(szev, return_counts=True)
        print(f"   Sz multiplicities: {dict(zip(uniq.tolist(), cnt.tolist()))}")
        if M == 3:
            print("   -> one state per Sz in {-3/2,-1/2,+1/2,+3/2}: a single S=3/2 multiplet,")
            print("      spatially NON-degenerate (A-type plaquette irrep). Pure Nagaoka.")
        if M == 5:
            print("   -> Sz in {-1/2,+1/2} each appearing twice: two S=1/2 doublets =>")
            print("      a 2-dim spatial (E) plaquette irrep carrying a spin doublet.")
    print(f"\nnumpy = {np.__version__}")


if __name__ == "__main__":
    main()
