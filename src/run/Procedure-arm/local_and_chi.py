"""Local atomic multiplets (Kanamori) and bare susceptibility for the
two-orbital bilayer Hubbard model.

Part A: exact diagonalization of one physical site (2 orbitals a=alpha, b=beta,
4 spin-orbitals, dim-16 Fock space) with full Kanamori interaction. Establishes
the high-spin tendency and the sign of the on-site spin coupling.

Part B: bare static Lindhard susceptibility chi0(q) of the partially filled
bands at the chosen Fermi level, to locate the leading magnetic instability.
"""
import numpy as np
from itertools import product

P = dict(t_a=0.50, t_b=0.10, tp_a=0.05, tp_b=0.60, Delta=0.50,
         U=3.0, Up=1.8, J=0.60)

# ============================================================
# Part A: atomic multiplets, full Kanamori, single site (2 orbitals)
# spin-orbitals ordered: 0=a_up, 1=a_dn, 2=b_up, 3=b_dn
# ============================================================
SO = 4
states = list(product([0, 1], repeat=SO))  # occupation strings


def idx(occ):
    return states.index(occ)


def apply_c(occ, p):
    """Annihilate spin-orbital p (Jordan-Wigner sign). Return (sign, new occ) or None."""
    occ = list(occ)
    if occ[p] == 0:
        return None
    sign = (-1) ** sum(occ[:p])
    occ[p] = 0
    return sign, tuple(occ)


def apply_cdag(occ, p):
    occ = list(occ)
    if occ[p] == 1:
        return None
    sign = (-1) ** sum(occ[:p])
    occ[p] = 1
    return sign, tuple(occ)


def two_body(occ, p, q, r, s):
    """<...| c^dag_p c^dag_q c_r c_s |occ>: apply c_s, c_r, c^dag_q, c^dag_p."""
    res = apply_c(occ, s)
    if res is None: return None
    sg, o = res
    res = apply_c(o, r)
    if res is None: return None
    s2, o = res; sg *= s2
    res = apply_cdag(o, q)
    if res is None: return None
    s2, o = res; sg *= s2
    res = apply_cdag(o, p)
    if res is None: return None
    s2, o = res; sg *= s2
    return sg, o


def build_H_atomic(p):
    dim = len(states)
    H = np.zeros((dim, dim))
    U, Up, J, D = p['U'], p['Up'], p['J'], p['Delta']
    a_up, a_dn, b_up, b_dn = 0, 1, 2, 3
    for i, occ in enumerate(states):
        # one-body: orbital offset Delta on beta orbitals
        H[i, i] += D * (occ[b_up] + occ[b_dn])
        # intra-orbital U
        H[i, i] += U * (occ[a_up]*occ[a_dn] + occ[b_up]*occ[b_dn])
        # inter-orbital, opposite spin: U'
        H[i, i] += Up * (occ[a_up]*occ[b_dn] + occ[a_dn]*occ[b_up])
        # inter-orbital, same spin: U' - J
        H[i, i] += (Up - J) * (occ[a_up]*occ[b_up] + occ[a_dn]*occ[b_dn])
    # spin-flip: -J (c^dag_{a_up} c_{a_dn} c^dag_{b_dn} c_{b_up} + h.c.)
    # pair-hopping: +J (c^dag_{a_up} c^dag_{a_dn} c_{b_dn} c_{b_up} + h.c.)
    for i, occ in enumerate(states):
        # spin-flip term 1: c^dag_{a_up} c_{a_dn} c^dag_{b_dn} c_{b_up}
        for (p1, p2, p3, p4, amp) in [
            (a_up, a_dn, b_dn, b_up, -J),   # spin flip
            (b_up, b_dn, a_dn, a_up, -J),   # spin flip h.c. partner
            (a_up, a_dn, b_dn, b_up, 0),    # placeholder
        ]:
            if amp == 0: continue
            # operator c^dag_p1 c_p2 c^dag_p3 c_p4 -- apply right to left
            res = apply_c(occ, p4)
            if res is None: continue
            sg, o = res
            res = apply_cdag(o, p3)
            if res is None: continue
            s2, o = res; sg *= s2
            res = apply_c(o, p2)
            if res is None: continue
            s2, o = res; sg *= s2
            res = apply_cdag(o, p1)
            if res is None: continue
            s2, o = res; sg *= s2
            H[idx(o), i] += amp * sg
        # pair-hopping: +J c^dag_{a_up} c^dag_{a_dn} c_{b_dn} c_{b_up} + h.c.
        for (p1, p2, p3, p4, amp) in [
            (a_up, a_dn, b_dn, b_up, J),
            (b_up, b_dn, a_dn, a_up, J),
        ]:
            r = two_body(occ, p1, p2, p3, p4)
            if r is None: continue
            sg, o = r
            H[idx(o), i] += amp * sg
    return H


def Nop(occ):
    return sum(occ)


def Sz(occ):
    return 0.5*((occ[0]-occ[1]) + (occ[2]-occ[3]))


def analyze_atomic(p):
    H = build_H_atomic(p)
    w, v = np.linalg.eigh(H)
    Nvals = np.array([Nop(s) for s in states])
    print("=== Atomic multiplets (per site, 2 orbitals, full Kanamori) ===")
    print(f"Kanamori check: U'-(U-2J) = {p['Up']-(p['U']-2*p['J']):.3f} (0 => rotationally invariant)\n")
    # group lowest state in each particle-number sector
    for N in range(5):
        # project: find eigenstates living (mostly) in sector N
        sel = []
        for j in range(len(w)):
            wf = v[:, j]
            navg = np.sum(np.abs(wf)**2 * Nvals)
            if abs(navg - N) < 1e-6:
                sel.append((w[j], j))
        if not sel: continue
        sel.sort()
        e0, j0 = sel[0]
        # spin of ground multiplet: estimate <S^2> via degeneracy / Sz spread
        # count near-degenerate states in this sector
        deg = sum(1 for e, _ in sel if abs(e - e0) < 1e-6)
        print(f"N={N}: ground E={e0:.3f} eV, degeneracy={deg}  "
              f"(S~{(deg-1)/2:.1f} if pure spin multiplet)")
    print()
    # explicit N=2 multiplet ladder
    print("N=2 multiplet ladder (energies, eV):")
    sel = []
    for j in range(len(w)):
        wf = v[:, j]
        navg = np.sum(np.abs(wf)**2 * Nvals)
        if abs(navg - 2) < 1e-6:
            sel.append(w[j])
    sel = np.sort(np.array(sel))
    print("  ", np.round(sel, 3))
    print("  => lowest N=2 = high-spin triplet at Delta+U'-J =",
          round(p['Delta']+p['Up']-p['J'], 3),
          "; vs double-occupied alpha at U =", p['U'])
    return w, v


# ============================================================
# Part B: bare static Lindhard susceptibility of partially-filled bands
# ============================================================
def gamma(kx, ky):
    return 2.0*(np.cos(kx)+np.cos(ky))


def bands_grid(nk, p):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks)
    g = gamma(KX, KY)
    E = {
        'alpha_b': -p['t_a']*g - p['tp_a'],
        'alpha_a': -p['t_a']*g + p['tp_a'],
        'beta_b':  p['Delta'] - p['t_b']*g - p['tp_b'],
    }
    return ks, KX, KY, E


def chi0_band(Ek, EF, qx, qy, ks, nk, T=0.01):
    """Intraband static Lindhard for one band on the grid (shift by q via roll)."""
    # map q to grid index shift
    dq = ks[1]-ks[0]
    sx = int(round(qx/dq)) % nk
    sy = int(round(qy/dq)) % nk
    Ekq = np.roll(np.roll(Ek, -sx, axis=1), -sy, axis=0)
    f = 1.0/(np.exp((Ek-EF)/T)+1.0)
    fq = 1.0/(np.exp((Ekq-EF)/T)+1.0)
    num = f - fq
    den = Ekq - Ek
    small = np.abs(den) < 1e-9
    # q->0 limit: [f(E_k)-f(E_k+q)]/(E_k+q - E_k) -> -df/dE = +f(1-f)/T  (positive)
    dfdE = f*(1-f)/T
    val = np.where(small, dfdE, num/np.where(small, 1.0, den))
    return val.mean()


def chi_path(EF, nk=120, T=0.01):
    ks, KX, KY, E = bands_grid(nk, P)
    G, X, M = (0,0), (np.pi,0), (np.pi,np.pi)
    path = []
    for a,b,lab in [(G,X,'G-X'),(X,M,'X-M'),(M,G,'M-G')]:
        for i in range(0,nk//2,nk//12):
            f=i/(nk//2)
            path.append((a[0]+f*(b[0]-a[0]), a[1]+f*(b[1]-a[1])))
    print(f"=== Bare chi0(q) at E_F={EF} (arb units, per band) ===")
    print(f"{'q=(qx/pi,qy/pi)':>20} {'alpha_b':>10} {'beta_b':>10}")
    for (qx,qy) in path:
        ca = chi0_band(E['alpha_b'], EF, qx, qy, ks, nk, T)
        cb = chi0_band(E['beta_b'], EF, qx, qy, ks, nk, T)
        print(f"  ({qx/np.pi:+.2f},{qy/np.pi:+.2f})      {ca:10.3f} {cb:10.3f}")


if __name__ == "__main__":
    np.set_printoptions(suppress=True)
    analyze_atomic(P)
    print()
    chi_path(EF=-0.1)
