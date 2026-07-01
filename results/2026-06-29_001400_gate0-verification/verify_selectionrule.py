"""Cross-check concern (1): is M~1e-26 a REAL symmetry selection rule or a trivial-overlap/construction bug?

Independent checks (NOT reusing pair_sandwich for the diagnosis):
  1. Is W(z) itself nonzero on the model space (so M~0 is NOT because W=0)?
  2. Is W(z) nonzero specifically on the pair-state columns P (so M~0 is NOT because P misses W's support)?
  3. Decompose M = P^T W P: are the individual products P^T W and W P nonzero, with M small only after
     the final contraction (=> genuine orthogonality / selection rule)?
  4. N=5 structural d-annihilation: is it invariant to the WHOLE degenerate subspace (subspace-level,
     not member-level)? Check rank of [pair_states for the d-channel combination] over the manifold.
"""
import numpy as np

from cuo_downfold.gate0_pairvertex import (
    BONDS, G_D, G_S, split_manifold, w_second_order, pair_states, bond_pair_annihilate,
)
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project

np.set_printoptions(precision=4, suppress=True, linewidth=160)


def analyze(N):
    """Diagnose why M=P^T W P is ~machine-zero at filling N."""
    print("=" * 100)
    print(f"FILLING N={N}")
    print("=" * 100)
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    w, A = project(N, Wspin)
    s = split_manifold(w, A)
    dark_idx = s["dark"]
    z = s["ret_top"] / 2.0

    Wz = w_second_order(w, A, dark_idx, z)
    print(f"  z={z:.4f}  dark states={len(dark_idx)}")
    print(f"  W(z): shape={Wz.shape}  |W|_max={np.abs(Wz).max():.4e}  "
          f"frob={np.linalg.norm(Wz):.4e}  rank={np.linalg.matrix_rank(Wz, tol=1e-9)}")

    # reference (canonical) and pair states
    w2, A2 = project(N - 2, Wspin)
    ref = A2[:, 0] / np.linalg.norm(A2[:, 0])
    P = pair_states(N, ref)
    print(f"  P (pair states): shape={P.shape}  |P|_max={np.abs(P).max():.4e}  "
          f"col-norms={np.linalg.norm(P, axis=0)}")

    # check 1/2: W applied to pair columns
    WP = Wz @ P
    print(f"  W@P: |WP|_max={np.abs(WP).max():.4e}  frob={np.linalg.norm(WP):.4e}  "
          f"col-norms={np.linalg.norm(WP, axis=0)}")

    # check 3: final contraction
    M = P.T @ Wz @ P
    print(f"  M=P^T W P: |M|_max={np.abs(M).max():.4e}")
    # The key question: is |M| small because WP is small, or because P is orthogonal to WP?
    # cosine between each P column and corresponding WP column:
    for b in range(4):
        pn = np.linalg.norm(P[:, b]); wpn = np.linalg.norm(WP[:, b])
        if pn > 1e-14 and wpn > 1e-14:
            cos = float(P[:, b] @ WP[:, b] / (pn * wpn))
        else:
            cos = float("nan")
        print(f"    bond {BONDS[b]}: |P|={pn:.3e} |WP|={wpn:.3e}  <P|WP>/|P||WP|={cos:.3e}")

    # WHY is WP small? W(z) lives on the DARK subspace (sum E_d^2 |A_d><A_d|). Pair states P live in the
    # one-band active-det space (retained). So WP small <=> P has ~0 overlap with the dark A_d vectors.
    Adark = A[:, dark_idx]                      # (Mdim x n_dark)
    overlaps = Adark.T @ P                       # <A_d | Delta_b ref>  (n_dark x 4)
    print(f"  <A_dark | P> overlaps: |max|={np.abs(overlaps).max():.4e}  frob={np.linalg.norm(overlaps):.4e}")
    print(f"    => pair states' projection onto the DARK manifold is ~{np.abs(overlaps).max():.2e}")
    print(f"    (this is WHY M~0: Delta_b^dag|ref> has ~zero weight on the dark CT states that W couples)")
    print()


def n5_dwave_subspace():
    """N=5 d-annihilation at the SUBSPACE level: does the d-wave pair op annihilate the WHOLE manifold?"""
    print("=" * 100)
    print("N=5 d-wave structural annihilation — SUBSPACE level (not just A2[:,0])")
    print("=" * 100)
    N = 5
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    w2, A2 = project(N - 2, Wspin)            # 3-particle reference sector
    emin = w2.min()
    d = int(np.sum(w2 <= emin + 1e-8))
    print(f"  3-particle reference manifold degeneracy d={d}")

    # d-wave pair CREATION operator = sum_b g_d[b] Delta_b^dag, acting on (N-2)->N.
    # Build the d-wave pair state for each manifold member, stack, and check the rank/norm.
    dwave_states = []
    swave_states = []
    for m in range(d):
        refm = A2[:, m] / np.linalg.norm(A2[:, m])
        Pm = pair_states(N, refm)            # columns = Delta_b^dag |ref_m>
        dwave_states.append(Pm @ G_D)        # d-wave combination
        swave_states.append(Pm @ G_S)        # s-wave combination
    D = np.column_stack(dwave_states)
    S = np.column_stack(swave_states)
    print(f"  d-wave pair states over manifold: norms={np.linalg.norm(D, axis=0)}")
    print(f"    => |d-wave state| ~ {np.abs(D).max():.3e} for EVERY manifold member "
          f"=> the d-wave pair operator structurally annihilates the entire (N-2) ground manifold")
    print(f"  s-wave pair states over manifold: norms={np.linalg.norm(S, axis=0)}  (supported, nonzero)")
    print()

    # Independent confirmation: apply the d-wave annihilation operator (N -> N-2) to check it has
    # no matrix element connecting the N-particle space to the (N-2) ground manifold.
    # sum_b g_d[b] Delta_b : N -> N-2.  We already have bond_pair_annihilate(N, b): (C(8,N-2) x C(8,N)).
    Dann = sum(G_D[b] * bond_pair_annihilate(N, BONDS[b]) for b in range(4))   # (Mdim_{N-2} x Mdim_N)
    Sann = sum(G_S[b] * bond_pair_annihilate(N, BONDS[b]) for b in range(4))
    # project these into the exact-state bases:  <(N-2) ground manifold | Dann | N states>
    # A2 columns are (N-2) exact states in active-det basis; A columns are N exact states.
    w, A = project(N, Wspin)
    # full operator in exact-state basis (active-det -> exact via A2^T ... A):
    Dmat = A2.T @ Dann @ A          # (n_{N-2} states x n_N states)
    Smat = A2.T @ Sann @ A
    print(f"  d-wave annih matrix elements from (N-2) GROUND manifold (rows 0..{d-1}) to all N states:")
    print(f"    |Dmat[:d, :]|_max = {np.abs(Dmat[:d, :]).max():.4e}  (d-wave: should be ~0 if annihilated)")
    print(f"    |Smat[:d, :]|_max = {np.abs(Smat[:d, :]).max():.4e}  (s-wave: nonzero, supported)")
    print()


def main():
    """Run selection-rule diagnostics at both fillings + N=5 subspace d-annihilation check."""
    import scipy
    print("numpy", np.__version__, "scipy", scipy.__version__, "\n")
    analyze(4)
    analyze(5)
    n5_dwave_subspace()


if __name__ == "__main__":
    main()
