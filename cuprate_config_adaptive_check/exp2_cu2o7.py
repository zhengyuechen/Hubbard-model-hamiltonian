"""EXPERIMENT 2: does the fixed-one-band failure / density-assisted hopping X grow on a
realistic Cu2O7 cluster (real Zhang-Rice, 4 O per Cu) vs the minimal Cu-O-Cu bond?

Steps:
  (0) CALIBRATION: CuO4 2-hole ground state must be a spin singlet (ZRS); Emery Cu-O-Cu
      must reproduce the dense cuocu_H spectra.
  (1) Cu2O7 parent (N_h=2) must be an AF singlet (<S_L.S_R> < 0).
  (2) Fit one-band {t,U,V,X,P} to Cu2O7 spectra at N_h=1,2,3; compare |X| to Cu-O-Cu.
  (3) A_orb on CuO4 (real ZRS reorganization).
"""
import numpy as np
from scipy.optimize import least_squares
from emery_ed import Emery
import cuo_engine as eng

np.set_printoptions(precision=4, suppress=True)
PARAMS = dict(Delta=3.0, tpd=1.0, Ud=8.0, Up=4.0, Vpd=1.0)


def total_S2(emery, vec, states):
    """<S^2> of an eigenvector (to identify singlet vs triplet)."""
    sites = list(range(emery.nsp))
    s2 = 0.0
    for A in sites:
        for B in sites:
            s2 += emery.spin_corr(vec, states, A, B)
    return s2


# ---------- (0) CALIBRATION ----------
print("=" * 64)
print("(0) CALIBRATION CHECKS")
print("=" * 64)

# CuO4: 1 Cu (spatial 0) + 4 O (1..4)
cuo4 = Emery(1, [1, 2, 3, 4], [(0, 1), (0, 2), (0, 3), (0, 4)], **PARAMS)
w1, v1, st1 = cuo4.low(1, k=2)
w2, v2, st2 = cuo4.low(2, k=3)
S2_2hole = total_S2(cuo4, v2[:, 0], st2)
print(f"CuO4: E(1 hole)={w1[0]:.4f}  E(2 hole)={w2[0]:.4f}")
print(f"CuO4 2-hole ground <S^2> = {S2_2hole:.4f}   (ZRS => ~0 singlet){'  PASS' if S2_2hole < 0.5 else '  FAIL'}")

# Cu-O-Cu via Emery vs dense cuocu_H
cuocu = Emery(2, [2], [(0, 2), (1, 2)], **PARAMS)
HID6 = eng.hole_number_indices(6)
Hd = eng.cuocu_H(**PARAMS)
for nh in (1, 2, 3):
    we, _, _ = cuocu.low(nh, k=4)
    wd = eng.low_spectrum(Hd, HID6, nh, 4)
    ok = np.allclose(np.sort(we)[:4], np.sort(wd)[:4], atol=1e-6)
    print(f"Cu-O-Cu N_h={nh}: Emery vs dense match = {ok}")

# ---------- (1) Cu2O7 parent ----------
print("\n" + "=" * 64)
print("(1) Cu2O7 PARENT CHECK")
print("=" * 64)
# Cu_L=0, Cu_R=1; O: bridge=2, L-left=3, L-up=4, L-dn=5, R-right=6, R-up=7, R-dn=8
cu2o7 = Emery(
    2, [2, 3, 4, 5, 6, 7, 8],
    [(0, 2), (0, 3), (0, 4), (0, 5),      # Cu_L's 4 O (bridge + 3)
     (1, 2), (1, 6), (1, 7), (1, 8)],     # Cu_R's 4 O (shared bridge + 3)
    **PARAMS)
wp, vp, stp = cu2o7.low(2, k=4)
sLR = cu2o7.spin_corr(vp[:, 0], stp, 0, 1)
print(f"Cu2O7 parent (N_h=2) E0={wp[0]:.4f}  <S_L.S_R>={sLR:.4f}  (AF => <0){'  PASS' if sLR < 0 else '  FAIL'}")

# ---------- (2) one-band fit on Cu2O7 vs Cu-O-Cu ----------
print("\n" + "=" * 64)
print("(2) FIXED ONE-BAND FIT:  Cu-O-Cu  vs  Cu2O7")
print("=" * 64)
K = {1: 4, 2: 6, 3: 4}


def targets(emery):
    out = {}
    for nh, k in K.items():
        w, _, _ = emery.low(nh, k=k + 2)
        out[nh] = np.sort(w)[:k]
    return out


def fit(tg, level):
    def unpack(p):
        if level == "tU":
            t, U = p[:2]; V = X = P = 0.0; a, b = p[2:]
        elif level == "tUV":
            t, U, V = p[:3]; X = P = 0.0; a, b = p[3:]
        else:
            t, U, V, X, P = p[:5]; a, b = p[5:]
        return (t, U, V, X, P), (a, b)

    def resid(p):
        (t, U, V, X, P), (a, b) = unpack(p)
        m = eng.oneband_spectrum((0.0, t, U, V, X, P), K)
        r = []
        for nh in K:
            r.extend(m[nh] + a + b * nh - tg[nh])
        return np.array(r)
    nfit = {"tU": 2, "tUV": 3, "full": 5}[level]
    base = [0.4, 6.0, 0.3, 0.0, 0.0]
    p0 = np.array(base[:nfit] + [0.0, 0.0])
    lb = [0, 0, -5, -5, -5][:nfit] + [-80, -80]
    ub = [5, 40, 5, 5, 5][:nfit] + [80, 80]
    s = least_squares(resid, p0, bounds=(lb, ub), max_nfev=10000)
    return s.x, np.sqrt(np.mean(s.fun ** 2))


for name, em in [("Cu-O-Cu", cuocu), ("Cu2O7 ", cu2o7)]:
    tg = targets(em)
    _, rtU = fit(tg, "tU")
    _, rtUV = fit(tg, "tUV")
    pf, rfull = fit(tg, "full")
    t, U, V, X, P = pf[:5]
    print(f"{name}: RMSE  tU={rtU:.4f}  tUV={rtUV:.4f}  full={rfull:.4f} |  "
          f"t={t:.3f} U={U:.3f} V={V:.3f} X={X:+.3f} P={P:+.3f}")

# ---------- (3) A_orb on CuO4 (real ZRS reorganization) ----------
print("\n" + "=" * 64)
print("(3) A_orb on CuO4 (Dyson orbital of 1st vs 2nd hole, over d + 4 O)")
print("=" * 64)


def a_orb_cuo4(Delta):
    em = Emery(1, [1, 2, 3, 4], [(0, 1), (0, 2), (0, 3), (0, 4)],
               Delta=Delta, tpd=PARAMS["tpd"], Ud=PARAMS["Ud"], Up=PARAMS["Up"], Vpd=PARAMS["Vpd"])
    # ground states: 0 holes (vacuum), 1 hole (Sz=+1/2), 2 holes (Sz=0)
    nsp = em.nsp
    _, v1, s1 = em.low(1, k=2); _, v2, s2 = em.low(2, k=3)
    # vacuum
    phi0 = np.zeros(1); s0 = [0]
    # Dyson orbital u^{0->1}: <phi1| c^dag_{sp,up} |0> = amplitude of single-hole state on orbital sp
    idx1 = {s: i for i, s in enumerate(s1)}
    u01 = np.zeros(nsp)
    for sp_ in range(nsp):
        bit = 1 << em.so(sp_, 0)
        j = idx1.get(bit)
        if j is not None:
            u01[sp_] = v1[j, 0]
    u01 /= np.linalg.norm(u01)
    # u^{1->2}: add a dn hole to the 1-up-hole GS:  <phi2| c^dag_{sp,dn} |phi1>
    idx2 = {s: i for i, s in enumerate(s2)}
    phi1 = v1[:, 0]
    u12 = np.zeros(nsp)
    for sp_ in range(nsp):
        p = em.so(sp_, 1)
        acc = 0.0
        for i, st in enumerate(s1):
            if not (st >> p) & 1:
                sgn = em._sign(st, p); ns = st | (1 << p)
                j = idx2.get(ns)
                if j is not None:
                    acc += v2[j, 0] * sgn * phi1[i]
        u12[sp_] = acc
    u12 /= np.linalg.norm(u12)
    Lw1 = 1 - u01[0] ** 2     # ligand (O) weight of 1st-hole orbital
    Lw2 = 1 - u12[0] ** 2
    A = 1 - abs(np.dot(u01, u12)) ** 2
    return A, Lw1, Lw2


for Delta in [1.0, 2.0, 3.0, 4.0, 6.0, 20.0]:
    A, L1, L2 = a_orb_cuo4(Delta)
    print(f"  Delta={Delta:>5.1f}:  L-wt 1st hole={L1:.3f}  2nd hole={L2:.3f}  A_orb={A:.3f}")
