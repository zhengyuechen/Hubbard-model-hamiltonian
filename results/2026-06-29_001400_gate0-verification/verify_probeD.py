"""PROBE D -- degeneracy character (S^2) of the manifolds feeding Gate 0.

Builds S^2 = (sum_i S_i)^2 as a many-body operator in the 8-mode one-band
determinant space (site i -> modes 2i up, 2i+1 dn; basis = make_basis(8, M)),
matching the space the audited project()/nm2_reference() vectors live in.

Reuses the audited engine: project, zr_wannier, spin_lift, HS, nm2_reference,
pair_states, pair_sandwich, w_second_order, classify, split_manifold.
Reports the ACTUAL numbers computed.
"""
import numpy as np
from cuo_downfold.models.clusters import make_basis, _create, _annihilate
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold import gate0_pairvertex as g0

np.set_printoptions(linewidth=160, suppress=True)


def _apply_string(state, ops):
    """Apply ordered op string (rightmost first); return (state, sign) or (None, 0)."""
    s, sg = state, 1
    for typ, p in reversed(ops):
        s2, gg = (_annihilate(s, p) if typ == "ann" else _create(s, p))
        if s2 is None:
            return None, 0
        s, sg = s2, sg * gg
    return s, sg


def s2_operator(M, nsite=4):
    """Many-body S^2 = (sum_i S_i)^2 in the C(8,M) one-band determinant basis.

    S^2 = sum_i [ S_i^z(S_i^z) ... ] expanded as
      S^2 = Sz_tot^2 + Sz_tot + sum_{i,j} S_i^- S_j^+    (using S^2 = Sz^2 - Sz + S^+ S^-,
    but cleanest is the pairwise form): build S^2 directly from
      S^2 = sum_{i,j} ( Sz_i Sz_j + 1/2 (S_i^+ S_j^- + S_i^- S_j^+) ).
    Site i: up=2i, dn=2i+1. S_i^+ = c_{i up}^dag c_{i dn}; S_i^- = c_{i dn}^dag c_{i up};
    Sz_i = 1/2 (n_{i up} - n_{i dn}).
    """
    basis, index = make_basis(8, M)
    d = len(basis)
    S2 = np.zeros((d, d))
    for col, s in enumerate(basis):
        # diagonal: sum_{i,j} Sz_i Sz_j
        sz = np.array([0.5 * (((s >> (2 * i)) & 1) - ((s >> (2 * i + 1)) & 1)) for i in range(nsite)])
        S2[col, col] += float(np.sum(np.outer(sz, sz)))
        # off-diagonal: 1/2 sum_{i,j} (S_i^+ S_j^- + S_i^- S_j^+)
        for i in range(nsite):
            for j in range(nsite):
                # S_i^+ S_j^-  = c_{iu}^dag c_{id} c_{ju}^dag c_{jd}^... careful ordering:
                # S_j^- = c_{jd}^dag c_{ju};  S_i^+ = c_{iu}^dag c_{id}
                # term S_i^+ S_j^- applied to ket:
                ops = [("cre", 2 * i), ("ann", 2 * i + 1), ("cre", 2 * j + 1), ("ann", 2 * j)]
                ns, sg = _apply_string(s, ops)
                if ns is not None and ns in index:
                    S2[index[ns], col] += 0.5 * sg
                # term S_i^- S_j^+
                ops2 = [("cre", 2 * i + 1), ("ann", 2 * i), ("cre", 2 * j), ("ann", 2 * j + 1)]
                ns2, sg2 = _apply_string(s, ops2)
                if ns2 is not None and ns2 in index:
                    S2[index[ns2], col] += 0.5 * sg2
    return 0.5 * (S2 + S2.T)


def s_from_eig(val):
    """Solve S(S+1)=val for S (>=0)."""
    return 0.5 * (-1 + np.sqrt(max(0.0, 1 + 4 * val)))


def degenerate_block(w, tol=1e-6):
    """Indices of the ground-degenerate block (within tol of w[0])."""
    return [j for j in range(len(w)) if abs(w[j] - w[0]) < tol]


def report_manifold(label, M, states_cols, w):
    """Print S^2 character of a degenerate manifold given as columns in the C(8,M) det basis."""
    print(f"\n=== {label}: M={M}-particle sector, manifold dim reported below ===")
    deg = degenerate_block(w)
    print(f"  ground energy E0={w[0]:.8f}; degenerate block indices (|E-E0|<1e-6): {deg}  (dim {len(deg)})")
    print(f"  nearby eigenvalues: {np.round(w[:min(8,len(w))], 6)}")
    S2 = s2_operator(M)
    # <S^2> for each degenerate ground eigenvector (as returned by project, column-by-column)
    print("  <S^2> and inferred S for each degenerate ground eigenvector:")
    for j in deg:
        v = states_cols[:, j]
        v = v / np.linalg.norm(v)
        exp = float(v @ S2 @ v)
        print(f"    col {j}: <S^2>={exp:+.6f}  -> S={s_from_eig(exp):.4f}")
    # S^2 eigenvalues WITHIN the degenerate manifold (basis-choice-invariant)
    if len(deg) >= 1:
        B = states_cols[:, deg]
        # orthonormalize
        q, _ = np.linalg.qr(B)
        S2_man = q.T @ S2 @ q
        evals = np.linalg.eigvalsh(S2_man)
        print(f"  S^2 eigenvalues restricted to the degenerate manifold (invariant): {np.round(evals,6)}")
        print(f"    -> S values: {[round(s_from_eig(e),4) for e in evals]}")
    return S2, deg


def main():
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)

    # ---- Reproduce the prior Gate-0 structural claims first ----
    print("#" * 100)
    print("STEP 0 -- reproduce prior structural result (chi0 rank, M scale, d-annihilation)")
    print("#" * 100)
    for N in (4, 5):
        w, A = project(N, Wspin)
        s = g0.split_manifold(w, A)
        ref, nm2w = g0.nm2_reference(N)
        P = g0.pair_states(N, ref)
        chi0 = P.T @ P
        ev = np.linalg.eigvalsh(chi0)
        gd, gs = g0.G_D, g0.G_S
        gd_norm = float(gd @ chi0 @ gd)
        gs_norm = float(gs @ chi0 @ gs)
        chi0_gd = chi0 @ gd
        # M at a representative z (mid window)
        ztop = s["ret_top"]
        zmid = 0.5 * ztop
        Wz = g0.w_second_order(w, A, s["dark"], zmid)
        Mmat, chi0b = g0.pair_sandwich(Wz, P)
        Mscale = float(np.max(np.abs(Mmat)))
        print(f"\nN={N}: ret_top={ztop:.4f} nm2_w={nm2w:.4f} n_dark={len(s['dark'])}")
        print(f"  chi0 eigenvalues = {np.round(ev,6)}  (rank@1e-9={int(np.sum(ev>1e-9*max(ev.max(),1)))})")
        print(f"  g_d.chi0.g_d = {gd_norm:.3e}    g_s.chi0.g_s = {gs_norm:.3e}")
        print(f"  ||chi0 @ g_d|| = {np.linalg.norm(chi0_gd):.3e}")
        print(f"  max|M=P^T W(z) P| at z={zmid:.3f}: {Mscale:.3e}")

    # ---- Probe D: S^2 character of the manifolds feeding Gate 0 ----
    print("\n" + "#" * 100)
    print("PROBE D -- S^2 character of the (N-2) reference manifold and the N ground manifold")
    print("#" * 100)
    for N in (4, 5):
        print("\n" + "=" * 90)
        print(f"FILLING N={N}")
        print("=" * 90)
        # N ground manifold
        wN, AN = project(N, Wspin)
        report_manifold(f"N={N} ground manifold (N-particle)", N, AN, wN)
        # (N-2) reference manifold
        Nm2 = N - 2
        wR, AR = project(Nm2, Wspin)
        S2R, degR = report_manifold(f"N={N} reference manifold (N-2={Nm2}-particle)", Nm2, AR, wR)
        # nm2_reference's actual pick (col 0) -- where does it sit?
        ref, nm2w = g0.nm2_reference(N)
        vexp = float(ref @ S2R @ ref)
        print(f"  >> nm2_reference pick (col 0) used by Gate 0: <S^2>={vexp:+.6f} -> S={s_from_eig(vexp):.4f}")
        # Sz of the reference (which Sz sector does col 0 live in?)
        basisR, _ = make_basis(8, Nm2)
        # Sz of a determinant:
        def szdet(st):
            return 0.5 * sum((((st >> (2 * i)) & 1) - ((st >> (2 * i + 1)) & 1)) for i in range(4))
        szvals = np.array([szdet(b) for b in basisR])
        # weighted Sz of ref
        sz_ref = float(np.sum((ref ** 2) * szvals))
        print(f"     reference Sz (weighted) = {sz_ref:+.3f}; support Sz values present: "
              f"{sorted(set(np.round(szvals[np.abs(ref)>1e-8],3)))}")


if __name__ == "__main__":
    main()
