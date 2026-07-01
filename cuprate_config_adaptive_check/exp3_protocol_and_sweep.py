"""EXPERIMENT 3: explain the chat's 'big failure', and probe the Mott (nickelate-like) regime.
(a) Cu2O7: joint-fit-all-sectors RMSE  vs  fit-N12-then-predict-N3 RMSE.
    If predict-N3 is large but joint is small, the chat's failure was a protocol artifact.
(b) Cu2O7 X(Delta) sweep from charge-transfer (cuprate) into small/Mott (nickelate-like) regime.
"""
import numpy as np
from scipy.optimize import least_squares
from emery_ed import Emery
import cuo_engine as eng

P = dict(tpd=1.0, Ud=8.0, Up=4.0, Vpd=1.0)


def cu2o7(Delta):
    return Emery(2, [2, 3, 4, 5, 6, 7, 8],
                 [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 6), (1, 7), (1, 8)],
                 Delta=Delta, **P)


def targets(em, K):
    return {nh: np.sort(em.low(nh, k=k + 2)[0])[:k] for nh, k in K.items()}


def fit(tg, K, level, fit_sectors=None):
    fit_sectors = fit_sectors or list(K)

    def unpack(p):
        if level == "tU":
            t, U = p[:2]; V = X = Pp = 0.0; a, b = p[2:]
        else:
            t, U, V, X, Pp = p[:5]; a, b = p[5:]
        return (t, U, V, X, Pp), (a, b)

    def resid(p):
        (t, U, V, X, Pp), (a, b) = unpack(p)
        m = eng.oneband_spectrum((0.0, t, U, V, X, Pp), K)
        r = []
        for nh in fit_sectors:
            r.extend(m[nh] + a + b * nh - tg[nh])
        return np.array(r)
    nf = {"tU": 2, "full": 5}[level]
    p0 = np.array([0.4, 6.0, 0.3, 0.0, 0.0][:nf] + [0.0, 0.0])
    lb = [0, 0, -5, -5, -5][:nf] + [-80, -80]; ub = [5, 40, 5, 5, 5][:nf] + [80, 80]
    s = least_squares(resid, p0, bounds=(lb, ub), max_nfev=10000)

    def rmse_on(sectors):
        (t, U, V, X, Pp), (a, b) = unpack(s.x)
        m = eng.oneband_spectrum((0.0, t, U, V, X, Pp), K)
        r = []
        for nh in sectors:
            r.extend(m[nh] + a + b * nh - tg[nh])
        return np.sqrt(np.mean(np.array(r) ** 2))
    return s.x, rmse_on


print("(a) PROTOCOL: joint-fit-all  vs  fit-N12-predict-N3   (Cu2O7, Delta=3)")
K = {1: 4, 2: 6, 3: 4}
tg = targets(cu2o7(3.0), K)
for level in ("tU", "full"):
    _, r_joint = fit(tg, K, level)
    x_p, r_pred = fit(tg, K, level, fit_sectors=[1, 2])
    print(f"   {level:>4}: joint-all RMSE = {r_joint([1,2,3]):.4f}   |   "
          f"fit N12 RMSE = {r_pred([1,2]):.4f}, PREDICT N3 RMSE = {r_pred([3]):.4f}")

print("\n(b) Cu2O7 beyond-Hubbard magnitude vs Delta (cuprate ~3 -> small/Mott = nickelate-like)")
print(f"   {'Delta':>6} | {'RMSE tU':>8} | {'RMSE full':>9} | {'|X|':>6} | {'|P|':>6} | {'V':>6}")
print("   " + "-" * 56)
for Delta in [0.0, 1.0, 2.0, 3.0, 4.0, 6.0]:
    tgD = targets(cu2o7(Delta), K)
    _, rtU = fit(tgD, K, "tU")
    pf, rfull = fit(tgD, K, "full")
    t, U, V, X, Pp = pf[:5]
    print(f"   {Delta:>6.1f} | {rtU([1,2,3]):>8.4f} | {rfull([1,2,3]):>9.4f} | "
          f"{abs(X):>6.3f} | {abs(Pp):>6.3f} | {V:>6.3f}")

print("\nReading: if predict-N3 >> joint-all, the chat's 'fixed basis fails in doped sector'")
print("was mostly an extrapolation artifact. If |X| stays small across all Delta, the")
print("configuration-adaptive upgrade is negligible for these Cu-O clusters.")
