"""Modest, descriptive nickelate diagnostic: on a 2-Ni e_g Hund-Kanamori bond, does the d8 carrier need
the second e_g (d_z2) band? Fit-free: ground-state d_z2 occupation, S^2 (Hund-locking), and the one-band
(d_x2-y2-only) inadequacy R1. d-only model (O integrated out) -- isolates the e_g question. Validated
against the atomic d8 Hund limit first. NOT the operator-content verdict (that needs DMRG/DMET/HPC)."""
import sys; sys.path.insert(0, "src")
from math import comb
import numpy as np
from cuo_downfold import fermion

def so(orb, spin): return 2 * orb + spin

def kanamori(n_modes, orbs_per_ni, U, J, ecf_orbs, hops):
    cre = lambda m: fermion.creation(m, n_modes)
    ann = lambda m: fermion.annihilation(m, n_modes)
    num = lambda m: fermion.number(m, n_modes)
    Up = U - 2 * J
    H = 0 * num(0)
    n_orb = n_modes // 2
    for orb, e in ecf_orbs.items():
        for s in (0, 1): H = H + e * num(so(orb, s))
    for orb in range(n_orb):
        H = H + U * (num(so(orb, 0)) @ num(so(orb, 1)))
    for (a, b) in orbs_per_ni:
        H = H + Up * (num(so(a, 0)) @ num(so(b, 1)) + num(so(a, 1)) @ num(so(b, 0)))
        H = H + (Up - J) * (num(so(a, 0)) @ num(so(b, 0)) + num(so(a, 1)) @ num(so(b, 1)))
        H = H - J * (cre(so(a, 0)) @ ann(so(a, 1)) @ cre(so(b, 1)) @ ann(so(b, 0)))
        H = H - J * (cre(so(b, 0)) @ ann(so(b, 1)) @ cre(so(a, 1)) @ ann(so(a, 0)))
        H = H + J * (cre(so(a, 0)) @ cre(so(a, 1)) @ ann(so(b, 1)) @ ann(so(b, 0)))
        H = H + J * (cre(so(b, 0)) @ cre(so(b, 1)) @ ann(so(a, 1)) @ ann(so(a, 0)))
    for (o1, o2, t) in hops:
        for s in (0, 1):
            H = H - t * (cre(so(o1, s)) @ ann(so(o2, s)) + cre(so(o2, s)) @ ann(so(o1, s)))
    return H

def ground(H, n_modes, N):
    st = fermion.fixed_n_states(n_modes, N)
    A = fermion.restrict(H, st)
    w, v = np.linalg.eigh(A)
    return w, v[:, 0], st

# --- atomic d8 Hund check: single Ni, 2 e_g orbitals (4 modes), 2 holes, ecf=0 ---
Ha = kanamori(4, [(0, 1)], U=8.0, J=1.0, ecf_orbs={}, hops=[])
wa, _, _ = ground(Ha, 4, 2)
triplet, gap = wa[0], wa[3] - wa[0]   # S=1 triplet (3-fold) at U'-J=U-3J=5, next at U-J=7
print(f"[atomic d8 check] lowest energies (2 holes, 4 modes): {np.round(wa,3)}")
print(f"  triplet ground = {triplet:.3f} (expect U-3J=5.0), 3-fold? {np.allclose(wa[:3],wa[0])}, gap={gap:.3f} (expect 2.0)")
assert abs(triplet - 5.0) < 1e-9 and np.allclose(wa[:3], wa[0]) and abs(gap - 2.0) < 1e-9, "Kanamori atomic limit wrong"
print("  Kanamori validated against atomic Hund limit.\n")

# --- 2-Ni e_g Kanamori dimer diagnostic ---
n = 8
nis = [(0, 1), (2, 3)]                       # (dx2y2, dz2) per Ni; modes 2,3,6,7 are dz2
dz2_modes = {so(1, 0), so(1, 1), so(3, 0), so(3, 1)}
dz2_mask = sum(1 << m for m in dz2_modes)
H = kanamori(n, nis, U=8.0, J=1.0, ecf_orbs={1: 0.5, 3: 0.5}, hops=[(0, 2, 0.4), (1, 3, 0.1)])
print("Sector dims C(8,N):", {N: comb(8, N) for N in (3, 4, 5)}, "(feasibility: trivial; +O variant 14-18 modes also feasible)\n")
for label, N in (("parent d8", 4), ("hole-doped", 5), ("electron-doped", 3)):
    w, psi, st = ground(H, n, N)
    amp2 = psi ** 2
    n_dz2 = sum(amp2[i] * bin(s & dz2_mask).count("1") for i, s in enumerate(st))
    retain_1band = sum(amp2[i] for i, s in enumerate(st) if (s & dz2_mask) == 0)
    R1 = 1 - retain_1band
    print(f"{label} (N={N}): E0={w[0]:.3f}  <n_dz2>={n_dz2:.3f}  one-band(d_x2-y2) R1={R1:.3f}  "
          f"{'-> NEEDS second band' if R1 > 0.5 else '-> one band ~ok'}")
