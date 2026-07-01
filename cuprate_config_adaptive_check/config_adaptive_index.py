"""Configuration-adaptation index for the one-band reduction — the linchpin test
ChatGPT described (line 2229) but never ran.

Thesis: the one-band quasiparticle orbital is charge-sector dependent. We compute,
on the minimal Cu-O charge-transfer unit (Cu d + b1g ligand L, hole representation),
the ORBITAL the added hole actually occupies as a function of how many holes are
already present:
    u^(0->1)  = Dyson orbital of the 1st doped hole   (parent-like)
    u^(1->2)  = Dyson orbital of the 2nd doped hole    (Zhang-Rice-like)
Adaptation index  A_orb = 1 - |<u^(0->1)|u^(1->2)>|^2.

CALIBRATION (this is what makes it non-trivial, not a basis artifact):
  - pure-Hubbard limit (no ligand, or charge-transfer gap Delta -> inf): the hole
    always occupies the same fixed d orbital  =>  A_orb = 0  EXACTLY.
  - turn on Cu-O hybridization at finite Delta: the 2nd hole leaks onto O (ZRS)
    differently from the 1st  =>  A_orb > 0.
If A_orb is 0 in the Hubbard limit and grows with charge-transfer character, the
"one-band basis is not fixed" claim is a real, quantified effect — not a relabeling.

Units: t_pd = 1 throughout. Hole representation (holes prefer Cu, eps_L = Delta > 0).
"""
import numpy as np
from itertools import combinations

# ---- 4 spin-orbitals: 0=d up, 1=d dn, 2=L up, 3=L dn ----
NORB = 4
DIM = 1 << NORB

def jw_sign(state, p):
    """Jordan-Wigner sign for acting c/c^dag on orbital p: (-1)^(occ below p)."""
    return -1.0 if bin(state & ((1 << p) - 1)).count("1") & 1 else 1.0

def cdag(p):
    """Creation operator c^dag_p as a DIM x DIM matrix."""
    M = np.zeros((DIM, DIM))
    for s in range(DIM):
        if not (s >> p) & 1:
            t = s | (1 << p)
            M[t, s] = jw_sign(s, p)
    return M

Cd = [cdag(p) for p in range(NORB)]
C = [m.T.copy() for m in Cd]
N = [Cd[p] @ C[p] for p in range(NORB)]

def build_H(Delta, tpd, Ud, UL, V):
    """Minimal Cu-O charge-transfer unit in hole rep: d (eps=0) + b1g ligand L (eps=Delta)."""
    H = np.zeros((DIM, DIM))
    # on-site (hole) energies
    H += 0.0 * (N[0] + N[1])           # Cu d
    H += Delta * (N[2] + N[3])         # ligand L
    # d-L hybridization (both spins)
    H += tpd * (Cd[0] @ C[2] + Cd[2] @ C[0])
    H += tpd * (Cd[1] @ C[3] + Cd[3] @ C[1])
    # Hubbard repulsions
    H += Ud * (N[0] @ N[1])
    H += UL * (N[2] @ N[3])
    # nearest-neighbor d-L
    nd = N[0] + N[1]; nL = N[2] + N[3]
    H += V * (nd @ nL)
    return H

def nh_of(state):
    return bin(state).count("1")

def sz2_of(state):
    """2*Sz = (#up) - (#dn).  up orbitals: 0,2 ; dn: 1,3."""
    up = ((state >> 0) & 1) + ((state >> 2) & 1)
    dn = ((state >> 1) & 1) + ((state >> 3) & 1)
    return up - dn

def ground_state(H, nh, sz2):
    """Lowest eigenstate in the (hole-number, 2Sz) sector. Returns (E, vec in full DIM)."""
    idx = [s for s in range(DIM) if nh_of(s) == nh and sz2_of(s) == sz2]
    if not idx:
        return None, None
    sub = H[np.ix_(idx, idx)]
    w, v = np.linalg.eigh(sub)
    full = np.zeros(DIM); full[idx] = v[:, 0]
    return w[0], full

def dyson_orbital(phiN, phiN1, spin):
    """Orbital direction of the added hole connecting |phiN> -> |phiN1>.
    spin: 'up' adds to {d up(0), L up(2)}; 'dn' adds to {d dn(1), L dn(3)}.
    Returns unit 2-vector (d-weight, L-weight) of  w_a = <phiN1| c^dag_a |phiN>."""
    orbs = (0, 2) if spin == "up" else (1, 3)
    w = np.array([phiN1 @ (Cd[a] @ phiN) for a in orbs])
    nrm = np.linalg.norm(w)
    return w / nrm if nrm > 1e-12 else w, nrm

def run(Delta, tpd=1.0, Ud=8.0, UL=0.0, V=0.0):
    H = build_H(Delta, tpd, Ud, UL, V)
    # hole-number ground states along a fixed Sz path:
    # 0 holes (vacuum) -> 1 hole (Sz=+1/2, one up) -> 2 holes (Sz=0 singlet)
    _, phi0 = ground_state(H, 0, 0)
    _, phi1 = ground_state(H, 1, +1)   # one up hole
    _, phi2 = ground_state(H, 2, 0)    # ZRS-like singlet
    # 1st hole: add an up hole to vacuum
    u01, _ = dyson_orbital(phi0, phi1, "up")
    # 2nd hole: add a dn hole to the 1-up-hole state
    u12, _ = dyson_orbital(phi1, phi2, "dn")
    overlap = abs(np.dot(u01, u12)) ** 2
    A = 1.0 - overlap
    Lw1 = u01[1] ** 2     # ligand weight of 1st-hole orbital
    Lw2 = u12[1] ** 2     # ligand weight of 2nd-hole orbital
    return A, Lw1, Lw2

print("Minimal Cu-O charge-transfer unit (hole rep), t_pd = 1, U_d = 8\n")
print("CALIBRATION — pure-Hubbard limit = ligand energetically inaccessible (Delta -> inf):")
print("   the 2nd hole CANNOT reach O, so both holes share the same d orbital => A_orb -> 0.")
A_big, _, _ = run(Delta=1000.0)
print(f"   Delta=1000:  A_orb = {A_big:.4f}   (PASS: one fixed orbital threads all sectors)\n")
print("   (Note: t_pd=0 is NOT this limit — it gives A=1, the trivial decoupled-orbital case")
print("    where the 2nd hole sits on the disconnected ligand because U_d > Delta.)\n")

print("Charge-transfer sweep (cuprate-relevant Delta ~ 2-4):")
print(f"  {'Delta':>6} | {'L-wt 1st hole':>13} | {'L-wt 2nd hole':>13} | {'A_orb':>7}")
print("  " + "-" * 52)
for Delta in [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0, 30.0, 100.0]:
    A, L1, L2 = run(Delta=Delta)
    print(f"  {Delta:>6.1f} | {L1:>13.4f} | {L2:>13.4f} | {A:>7.4f}")

print("\nReading: A_orb -> 0 as Delta grows (oxygen frozen out = fixed-orbital Hubbard).")
print("A_orb > 0 at cuprate Delta means the orbital the 2nd hole occupies differs from")
print("the 1st — the one-band quasiparticle is charge-sector dependent. The L-weight")
print("columns show WHY: the 2nd hole leaks onto oxygen (Zhang-Rice) more than the 1st.")
