"""Faithful nickelate simulation: explicit-oxygen 2-Ni two-e_g + Hund Ni-O Emery cluster.
Orbitals: 0=Ni0 dx2y2, 1=Ni0 dz2, 2=Ni1 dx2y2, 3=Ni1 dz2, 4=bridge O (in-plane, sigma to dx2y2),
5=Ni0 apical O (sigma to dz2), 6=Ni1 apical O. 14 spin-orbitals. d8 parent = 4 holes (2 e_g/Ni).
Diagnostic (fit-free): d_z2 occupation, oxygen (charge-transfer) weight, one-band(dx2y2+O) R1.
Validated against the decoupled-atomic d8 Hund limit. NOT the operator-content verdict (bigger methods)."""
import sys; sys.path.insert(0, "src")
from math import comb
import numpy as np
from cuo_downfold import fermion

n = 14
cre = lambda m: fermion.creation(m, n); ann = lambda m: fermion.annihilation(m, n)
num = lambda m: fermion.number(m, n); so = lambda o, s: 2 * o + s
NI = [(0, 1), (2, 3)]                       # (dx2y2, dz2) per Ni
DZ2 = (1, 3); OXY = (4, 5, 6)
# Ni-O hoppings: (Ni-orb, O-orb, amplitude*sign)
PD = [(0, 4, +1.3), (2, 4, -1.3),          # dx2y2 - bridge O (Ni-O-Ni, opposite signs)
      (1, 5, +1.0), (3, 6, +1.0)]          # dz2 - apical O (local)

def build(N, U, J, ecf_z, Delta, Up_O, Vpd, hop_scale=1.0):
    Up = U - 2 * J; H = 0 * num(0)
    for s in (0, 1):
        for o in (1, 3): H = H + ecf_z * num(so(o, s))      # dz2 crystal field
        for o in OXY:    H = H + Delta * num(so(o, s))      # O charge-transfer level
    for o in range(4):  H = H + U * (num(so(o, 0)) @ num(so(o, 1)))          # intra-orbital U (e_g)
    for o in OXY:       H = H + Up_O * (num(so(o, 0)) @ num(so(o, 1)))       # U_p on O
    for (a, b) in NI:                                                        # Hund-Kanamori per Ni
        H = H + Up * (num(so(a, 0)) @ num(so(b, 1)) + num(so(a, 1)) @ num(so(b, 0)))
        H = H + (Up - J) * (num(so(a, 0)) @ num(so(b, 0)) + num(so(a, 1)) @ num(so(b, 1)))
        H = H - J * (cre(so(a, 0)) @ ann(so(a, 1)) @ cre(so(b, 1)) @ ann(so(b, 0)))
        H = H - J * (cre(so(b, 0)) @ ann(so(b, 1)) @ cre(so(a, 1)) @ ann(so(a, 0)))
        H = H + J * (cre(so(a, 0)) @ cre(so(a, 1)) @ ann(so(b, 1)) @ ann(so(b, 0)))
        H = H + J * (cre(so(b, 0)) @ cre(so(b, 1)) @ ann(so(a, 1)) @ ann(so(a, 0)))
    for (d, o, t) in PD:                                                     # Ni-O hopping
        for s in (0, 1):
            H = H + hop_scale * t * (cre(so(d, s)) @ ann(so(o, s)) + cre(so(o, s)) @ ann(so(d, s)))
    for (d, o, _t) in PD:                                                    # V_pd Ni-O density
        nd = num(so(d, 0)) + num(so(d, 1)); no = num(so(o, 0)) + num(so(o, 1))
        H = H + Vpd * (nd @ no)
    st = fermion.fixed_n_states(n, N)
    return fermion.restrict(H, st), st

P = dict(U=8.0, J=1.0, ecf_z=0.5, Delta=4.0, Up_O=4.0, Vpd=1.0)

# --- validation: decoupled (hop=0) d8 parent -> each Ni Hund S=1, energy 2*(U'-J)=10 ---
Hd, std = build(4, hop_scale=0.0, **P)
wd = np.linalg.eigvalsh(Hd)
print(f"[atomic check] decoupled d8 (4 holes, hop=0): E0={wd[0]:.3f} (expect 2*(U-3J)=10.0), "
      f"degenerate Hund manifold: {np.allclose(wd[:9], wd[0], atol=1e-6)}")
assert abs(wd[0] - 10.0) < 1e-9, "Hund/Kanamori atomic limit wrong"
print("  validated.\n")

dz2_mask = sum(1 << so(o, s) for o in DZ2 for s in (0, 1))
oxy_mask = sum(1 << so(o, s) for o in OXY for s in (0, 1))
print(f"Explicit-oxygen 2-Ni two-e_g nickelate; sectors C(14,N): {{4:{comb(14,4)}, 5:{comb(14,5)}, 3:{comb(14,3)}}}")
print(f"{'filling':>16} {'<n_dz2>':>8} {'<n_O>(CT)':>10} {'1band(dx2y2+O) R1':>18}")
for label, N in (("parent d8 (N=4)", 4), ("hole-doped (N=5)", 5), ("electron-doped (N=3)", 3)):
    H, st = build(N, **P)
    w, v = np.linalg.eigh(H); psi = v[:, 0]; a2 = psi ** 2
    n_dz2 = sum(a2[i] * bin(s & dz2_mask).count("1") for i, s in enumerate(st))
    n_oxy = sum(a2[i] * bin(s & oxy_mask).count("1") for i, s in enumerate(st))
    R1 = 1 - sum(a2[i] for i, s in enumerate(st) if (s & dz2_mask) == 0)   # dz2 empty = one-band
    print(f"{label:>16} {n_dz2:>8.3f} {n_oxy:>10.3f} {R1:>18.3f}")
print("\nReading: <n_dz2>~1/Ni and R1~1 => d8 is two-band (Hund); <n_O> => charge-transfer character now")
print("explicit (the d-only proxy could not show it). Fit-free diagnostic; operator-content still needs bigger methods.")
