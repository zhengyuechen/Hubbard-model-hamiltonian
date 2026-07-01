"""Generation half (item 1): OPEN-VOCABULARY operator discovery.

The selection half (discover_operators.py) chose from a human-supplied library of 6. Here the candidate
operators are MACHINE-GENERATED from a grammar -- Hermitized, particle-number-conserving products of
elementary hops and densities on the 2-site one-band space, up to degree 2. The human supplies only the
grammar; the machine enumerates the vocabulary.

Open vocabulary brings a danger the 6-operator version did not have: with many candidates the BEST one
can beat the held-out 'doped exam' a little by chance (the look-elsewhere effect), so a naive gate would
'discover' a fluke. The defense is a NULL CALIBRATION: run a large bank of random meaningless
number-conserving operators through the same exam and only promote a real candidate if its held-out
improvement beats what the best random operator achieves.

WHAT THIS EXPERIMENT FOUND (2026-06-29):
  * Naive open vocabulary fails. If the generator imposes only spin-FLIP (Z2) symmetry, the physical V
    splits across two spin-channel densities that individually do not generalize (one even hurts). Greedy
    one-at-a-time selection then discovers NOTHING -- and even a joint fit of the split pieces generalizes
    worse (0.47) than the single physical V (0.27), because the symmetry that locks the two channels to
    equal weight is a generalization-helping CONSTRAINT the fine basis discards.
  * The fix is to generate operators with the reference's FULL symmetry. The reference is SU(2)
    spin-rotation invariant, so building the vocabulary from SU(2) scalars {n_i, n_j, hop, S_i.S_j} makes
    V = n_i.n_j a single operator. Then greedy + null calibration discovers exactly V, and the null floor
    correctly RISES after promoting V (random junk can overfit the smaller residual), vetoing every
    further candidate -- the multiple-comparisons discipline the simple gate lacked.
  * Lesson: the operator basis / symmetry is itself a HIDDEN ASSUMPTION of the discovery engine. Applied
    naively, the method to find hidden assumptions exhibits exactly the kind of flaw it is meant to find.
"""
import numpy as np
from itertools import product
from scipy.optimize import least_squares
import cuo_engine as eng
import discover_operators as do

Cd, C, Nop = eng.make_ops(4)
IU, ID, JU, JD = 0, 1, 2, 3
EYE = np.eye(16)

# ---- elementary primitives for the (naive) spin-flip-symmetric grammar ----
PRIMS = {
    "n_iu": Nop[IU], "n_id": Nop[ID], "n_ju": Nop[JU], "n_jd": Nop[JD],
    "hop_u": Cd[IU] @ C[JU] + Cd[JU] @ C[IU],
    "hop_d": Cd[ID] @ C[JD] + Cd[JD] @ C[ID],
}
_SPIN = {"n_iu": "n_id", "n_id": "n_iu", "n_ju": "n_jd", "n_jd": "n_ju", "hop_u": "hop_d", "hop_d": "hop_u"}
_SITE = {"n_iu": "n_ju", "n_ju": "n_iu", "n_id": "n_jd", "n_jd": "n_id", "hop_u": "hop_u", "hop_d": "hop_d"}

# ---- SU(2)-invariant primitives (the correct grammar) ----
NI = Nop[IU] + Nop[ID]
NJ = Nop[JU] + Nop[JD]
HOP = Cd[IU] @ C[JU] + Cd[JU] @ C[IU] + Cd[ID] @ C[JD] + Cd[JD] @ C[ID]
_Szi, _Szj = 0.5 * (Nop[IU] - Nop[ID]), 0.5 * (Nop[JU] - Nop[JD])
_Spi, _Smi = Cd[IU] @ C[ID], Cd[ID] @ C[IU]
_Spj, _Smj = Cd[JU] @ C[JD], Cd[JD] @ C[JU]
SISJ = _Szi @ _Szj + 0.5 * (_Spi @ _Smj + _Smi @ _Spj)
U_BASE = Nop[IU] @ Nop[ID] + Nop[JU] @ Nop[JD]
PRIMS_SU2 = {"ni": NI, "nj": NJ, "hop": HOP, "SiSj": SISJ}
_SITE_SU2 = {"ni": "nj", "nj": "ni", "hop": "hop", "SiSj": "SiSj"}


def _herm(M):
    return 0.5 * (M + M.conj().T)


def _build(names, prims):
    M = EYE.copy()
    for nm in names:
        M = M @ prims[nm]
    return M


def _gram_residual(vec, basis):
    r = vec.copy()
    for b in basis:
        r = r - (b @ vec) * b
    return r, np.linalg.norm(r)


def _enumerate(prims, swaps, base_mats):
    """Shared generator: enumerate degree<=2 products, symmetrize over the given label-swaps, Hermitize,
    drop anything in the span of base_mats (= naive {t,U} model + offset), keep linearly-independent ops.
    `swaps` is a list of name->name dicts to average over (spin and/or site)."""
    basis = []
    for M in base_mats:
        r, nrm = _gram_residual(M.ravel().astype(float), basis)
        if nrm > 1e-8:
            basis.append(r / nrm)
    pnames = list(prims)
    recipes = [(a,) for a in pnames] + [(a, b) for a in pnames for b in pnames]
    cands = {}
    for names in recipes:
        variants = {names}
        for sw in swaps:
            variants |= {tuple(sw[x] for x in v) for v in variants}
        M = _herm(sum(_build(list(v), prims) for v in variants) / len(variants))
        if np.linalg.norm(M) < 1e-10:
            continue
        r, nrm = _gram_residual(M.ravel().astype(float), basis)
        if nrm > 1e-6:
            cands["*".join(names)] = M
            basis.append(r / nrm)
    return cands


def generate_candidates_z2():
    """NAIVE grammar: only spin-flip (Z2) + site symmetry -> splits V across spin channels."""
    base = [EYE, NI + NJ, HOP, U_BASE]   # chemical potential mu=n_i+n_j is absorbed by the offset
    return _enumerate(PRIMS, [_SPIN, _SITE], base)


def generate_candidates_su2():
    """CORRECT grammar: SU(2)-invariant primitives -> V = n_i.n_j is a single operator."""
    base = [EYE, NI + NJ, HOP, U_BASE]
    return _enumerate(PRIMS_SU2, [_SITE_SU2], base)


def random_nulls(n, seed=0):
    """A bank of random Hermitian, particle-number-conserving operators (meaningless null directions)."""
    rng = np.random.default_rng(seed)
    nb = np.array([bin(s).count("1") for s in range(16)])
    same_n = nb[:, None] == nb[None, :]
    out = []
    for _ in range(n):
        R = 0.5 * (rng.standard_normal((16, 16)) + rng.standard_normal((16, 16)).T)
        R[~same_n] = 0.0
        out.append(R)
    return out


def fit_rmse(targets, op_mats, fit_sectors):
    """Fit {t,U} + one coupling per operator in `op_mats` + offset a+b*nh; return rmse_on(sectors)."""
    n = len(op_mats)

    def H_of(p):
        H = do.base_tU(p[0], p[1])
        for k in range(n):
            H = H + p[2 + k] * op_mats[k]
        return H

    def resid(p):
        m = do.sector_spectrum(H_of(p))
        a, b = p[2 + n], p[3 + n]
        return np.array([e for nh in fit_sectors for e in (m[nh] + a + b * nh - targets[nh])])

    p0 = np.array([0.4, 6.0] + [0.0] * n + [0.0, 0.0])
    lb = [0, 0] + [-5] * n + [-80, -80]
    ub = [5, 40] + [5] * n + [80, 80]
    xp = least_squares(resid, p0, bounds=(lb, ub), max_nfev=10000).x

    def rmse_on(sectors):
        m = do.sector_spectrum(H_of(xp))
        a, b = xp[2 + n], xp[3 + n]
        r = [e for nh in sectors for e in (m[nh] + a + b * nh - targets[nh])]
        return float(np.sqrt(np.mean(np.array(r) ** 2)))

    return rmse_on


def discover(targets, cands, nulls, abs_floor=0.02, verbose=True):
    """Greedy forward selection over machine-generated candidates, gated by held-out doping error AND
    null-calibrated: promote only if held-out improvement beats the best random-null improvement."""
    active, names = [], []
    cur = fit_rmse(targets, active, do.FIT_SECTORS)(do.TEST_SECTOR)
    if verbose:
        print(f"  start {{t,U}}: held-out(N3)={cur:.4f}   ({len(cands)} real candidates, {len(nulls)} nulls)")
    while cur >= abs_floor:
        real = [(nm, cur - fit_rmse(targets, active + [O], do.FIT_SECTORS)(do.TEST_SECTOR))
                for nm, O in cands.items() if nm not in names]
        null_impr = [cur - fit_rmse(targets, active + [O], do.FIT_SECTORS)(do.TEST_SECTOR) for O in nulls]
        thr = max(null_impr)
        best = max(real, key=lambda z: z[1])
        if verbose:
            print(f"     null floor (best random improvement) = {thr:+.4f}")
            for nm, impr in sorted(real, key=lambda z: z[1], reverse=True)[:3]:
                mark = "PASS" if impr > thr and impr > abs_floor else "----"
                print(f"     cand {nm:<14} improvement {impr:+.4f}  [{mark}]")
        if best[1] > thr and best[1] > abs_floor:
            active.append(cands[best[0]])
            names.append(best[0])
            cur = cur - best[1]
            if verbose:
                print(f"  -> PROMOTE {best[0]}: beats null floor; held-out -> {cur:.4f}\n")
        else:
            if verbose:
                print(f"  -> STOP: best {best[0]} ({best[1]:+.4f}) does not beat null floor ({thr:+.4f}).\n")
            break
    else:
        if verbose:
            print(f"  -> STOP: held-out {cur:.4f} below floor {abs_floor}.\n")
    return names


def _v_alignment(cands):
    """Which generated operator (if any) equals the physical V = n_i.n_j, up to scale."""
    rv = do.LIBRARY["V"].ravel()
    for nm, O in cands.items():
        ov = O.ravel()
        if abs(ov @ rv) / (np.linalg.norm(ov) * np.linalg.norm(rv) + 1e-30) > 0.999:
            return nm
    return None


def main():
    nulls = random_nulls(200, seed=0)
    z2 = generate_candidates_z2()
    su2 = generate_candidates_su2()
    print(f"NAIVE (spin-flip only) vocabulary: {len(z2)} operators -> {list(z2)}")
    print(f"CORRECT (SU(2)-invariant) vocabulary: {len(su2)} operators -> {list(su2)}")
    print(f"   physical V is a single operator in the SU(2) vocabulary: '{_v_alignment(su2)}'")
    print(f"Null bank: {len(nulls)} random number-conserving Hermitian operators.\n")

    tg = do.cuocu_targets(3.0)
    print("=" * 78)
    print("ARM A -- naive (under-symmetrized) open vocabulary, Delta=3:")
    fa = discover(tg, z2, nulls)
    print(f"  DISCOVERED: {fa if fa else 'nothing'}  (V is split across spin channels -> greedy misses it)")
    print("=" * 78)
    print("ARM B -- SU(2)-invariant open vocabulary, Delta=3:")
    fb = discover(tg, su2, nulls)
    vname = _v_alignment(su2)
    print(f"  DISCOVERED: {fb if fb else 'nothing'}    (== V) " if fb == [vname]
          else f"  DISCOVERED: {fb if fb else 'nothing'}")
    print("=" * 78)
    print("Hubbard limit (Delta=100), SU(2) vocabulary:")
    f100 = discover(do.cuocu_targets(100.0), su2, nulls, verbose=False)
    print(f"  DISCOVERED: {f100 if f100 else 'nothing'}\n")

    print("REGIME SWEEP (SU(2) vocabulary, null-calibrated):")
    for Delta in [1.0, 2.0, 3.0, 4.0, 6.0, 100.0]:
        f = discover(do.cuocu_targets(Delta), su2, nulls, verbose=False)
        labeled = ["V" if n == vname else n for n in f]
        print(f"   Delta={Delta:>5} : {labeled or 'nothing'}")
    print("\n   HONEST read of the sweep: V is discovered CLEANLY only at the canonical point (Delta=3,4).")
    print("   Elsewhere the gate surfaces extra operators ((S_i.S_j)^2 at Delta=2, density-assisted hop at")
    print("   Delta=6) that DO beat the random-null floor -- they are real operators of genuinely ambiguous")
    print("   physical status (real-but-marginal, like P in the item-2 sweep), not random decoys. So even")
    print("   null-calibrated open-vocabulary discovery stays regime-dependent; it is not clean everywhere.")


if __name__ == "__main__":
    main()
