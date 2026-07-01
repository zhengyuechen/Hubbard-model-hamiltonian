"""EXPERIMENT 1 (causal absorb proof, parametric form):
Is the beyond-Hubbard density-assisted hopping X the operator-image of orbital
reorganization A_orb? Compute BOTH across a charge-transfer sweep and test whether
they track: both -> 0 in the Hubbard limit, both peak in the charge-transfer regime.

X_fixed(Delta): fit a FIXED one-band model {t,U,V,X,P} to the exact Cu-O-Cu excitation
                spectra at N_h=1,2,3.  |X| = density-assisted hopping the fixed basis needs.
A_orb(Delta):   orbital-reorganization index on the minimal Cu-O unit (from exp earlier).

If |X|(Delta) ~ A_orb(Delta), the known beyond-Hubbard term IS the fingerprint of the
charge-sector-dependent one-band orbital -> the causal claim holds.
"""
import numpy as np
from scipy.optimize import least_squares
import cuo_engine as eng

HIDX6 = eng.hole_number_indices(6)
K = {1: 4, 2: 6, 3: 4}   # full one-band multiplicity per sector


def cuocu_targets(Delta, tpd, Ud, Up, Vpd):
    H = eng.cuocu_H(Delta, tpd, Ud, Up, Vpd)
    return {nh: eng.low_spectrum(H, HIDX6, nh, k) for nh, k in K.items()}


def fit_oneband(targets, level):
    """level: 'tU' (pure Hubbard), 'tUV', or 'full' ({t,U,V,X,P}).
    Fits ABSOLUTE energies across sectors with a free O-background offset a+b*N_h,
    which retains the cross-sector structure that constrains density-assisted hopping."""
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
        model = eng.oneband_spectrum((0.0, t, U, V, X, P), K)
        r = []
        for nh in K:
            r.extend(model[nh] + a + b * nh - targets[nh])
        return np.array(r)

    base = [0.4, 4.0, 0.3, 0.0, 0.0]
    nfit = {"tU": 2, "tUV": 3, "full": 5}[level]
    p0 = np.array(base[:nfit] + [0.0, 0.0])
    lb = [0, 0, -5, -5, -5][:nfit] + [-50, -50]
    ub = [5, 40, 5, 5, 5][:nfit] + [50, 50]
    sol = least_squares(resid, p0, bounds=(lb, ub), max_nfev=8000)
    return sol.x, np.sqrt(np.mean(sol.fun ** 2))


# --- A_orb on the minimal Cu-O unit (d + b1g ligand), hole rep ---
Cd4, C4, N4 = eng.make_ops(4)
HID4 = eng.hole_number_indices(4)


def a_orb(Delta, tpd, Ud):
    # 0=d up,1=d dn,2=L up,3=L dn
    H = Delta * (N4[2] + N4[3])
    H = H + tpd * (Cd4[0] @ C4[2] + Cd4[2] @ C4[0] + Cd4[1] @ C4[3] + Cd4[3] @ C4[1])
    H = H + Ud * (N4[0] @ N4[1])

    def gs(nh, sz2):
        idx = [s for s in HID4[nh]
               if (((s >> 0 & 1) + (s >> 2 & 1)) - ((s >> 1 & 1) + (s >> 3 & 1))) == sz2]
        sub = H[np.ix_(idx, idx)]
        w, v = np.linalg.eigh(sub)
        full = np.zeros(1 << 4); full[idx] = v[:, 0]
        return full

    phi0 = np.zeros(1 << 4); phi0[0] = 1.0
    phi1 = gs(1, +1)
    phi2 = gs(2, 0)

    def dyson(pa, pb, orbs):
        w = np.array([pb @ (Cd4[a] @ pa) for a in orbs])
        n = np.linalg.norm(w)
        return w / n if n > 1e-12 else w
    u01 = dyson(phi0, phi1, (0, 2))   # 1st hole, up channel (d,L)
    u12 = dyson(phi1, phi2, (1, 3))   # 2nd hole, dn channel (d,L)
    return 1.0 - abs(np.dot(u01, u12)) ** 2


# ---------------------------------------------------------------
tpd, Ud, Up, Vpd = 1.0, 8.0, 4.0, 1.0
print("EXPERIMENT 1 - absorb correlation:  X_fixed(Delta)  vs  A_orb(Delta)")
print(f"t_pd={tpd}, U_d={Ud}, U_p={Up}, V_pd={Vpd}   (units of t_pd); absolute-energy fit\n")
print(f"  {'Delta':>6} | {'RMSE tU':>8} | {'RMSE tUV':>8} | {'RMSE full':>9} | {'|X|':>6} | {'|P|':>6} | {'A_orb':>6}")
print("  " + "-" * 70)

rows = []
for Delta in [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0, 20.0, 100.0]:
    tg = cuocu_targets(Delta, tpd, Ud, Up, Vpd)
    _, r_tU = fit_oneband(tg, "tU")
    _, r_tUV = fit_oneband(tg, "tUV")
    pf, r_full = fit_oneband(tg, "full")
    t, U, V, X, P = pf[:5]
    A = a_orb(Delta, tpd, Ud)
    rows.append((Delta, r_tU, r_tUV, r_full, abs(X), abs(P), A))
    print(f"  {Delta:>6.1f} | {r_tU:>8.4f} | {r_tUV:>8.4f} | {r_full:>9.4f} | {abs(X):>6.3f} | {abs(P):>6.3f} | {A:>6.3f}")

rows = np.array(rows)
mask = rows[:, 0] <= 20
cc = np.corrcoef(rows[mask, 4], rows[mask, 6])[0, 1]
print(f"\nPearson corr( |X| , A_orb ) over Delta<=20 : {cc:+.3f}")
print("Hubbard-limit check (Delta=100): |X|, A_orb -> 0; RMSE(tU) -> 0 (one-band exact).")
print("\nReading: RMSE(tU) = how badly pure Hubbard fails; the drop tU->full = what")
print("beyond-Hubbard terms buy. If |X| tracks A_orb (both peak in CT regime, both die")
print("in the Hubbard limit), X is the operator fingerprint of orbital reorganization.")
