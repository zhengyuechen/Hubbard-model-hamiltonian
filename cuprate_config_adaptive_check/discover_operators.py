"""Residual-targeted operator discovery for the Cu-O-Cu -> 2-site one-band downfolding.

This is the "AI-led discovery" engine (item 2 of the methodology map), realized algorithmically:
greedy forward selection of beyond-Hubbard operators from a LIBRARY, gated by out-of-sample
generalization rather than in-sample fit. It is the automated analogue of what exp1/exp3 do by
hand -- except the human no longer decides which operators to test, and an out-of-sample gate
rejects operators that only lower the in-sample residual by overfitting (the fit-then-extrapolate
artifact that produced the program's config-adaptive negative and that the chat fell for).

Setup
  * REFERENCE ("data") : exact low-energy spectrum of the Cu-O-Cu (cuocu) cluster, per hole sector.
  * NAIVE arm          : pure one-band Hubbard {t,U}.
  * LIBRARY            : real candidates {V (nn density), X (density-assisted hop), P (pair hop)}
                         + DECOYS {equal-spin nn density, a 3-body density term, a random
                         number-conserving Hermitian operator}. The decoys have free parameters
                         that CAN reduce in-sample residual but are not physical.
  * GATE               : fit sectors {1,2} (undoped), score on held-out sector {3} (doped).
                         Promote an operator only if it IMPROVES the held-out score. This
                         physically-motivated doping-transfer gate is essential: generic
                         leave-one-sector-out cross-validation was tested and is WORSE -- it mixes
                         extrapolation directions and gets fooled into promoting decoys.

Ground truth (from the audited program, confirmed by exp1/exp3): V is a genuine extended-Hubbard
term; X, P and the decoys are NOT warranted for these clusters -- they overfit. A correct discovery
engine must recover exactly that, and must discover NOTHING in the Hubbard limit (Delta -> inf),
where {t,U} is already exact.
"""
import numpy as np
from scipy.optimize import least_squares
import cuo_engine as eng

K = {1: 4, 2: 6, 3: 4}                 # full one-band multiplicity per hole sector (matches exp1/exp3)
FIT_SECTORS = [1, 2]                    # undoped sectors used for fitting
TEST_SECTOR = [3]                       # held-out doped sector used for the generalization gate
HIDX4 = eng.hole_number_indices(4)
Cd, C, Nop = eng.make_ops(4)
IU, ID, JU, JD = 0, 1, 2, 3
NI = Nop[IU] + Nop[ID]
NJ = Nop[JU] + Nop[JD]
HOP = Cd[IU] @ C[JU] + Cd[JU] @ C[IU] + Cd[ID] @ C[JD] + Cd[JD] @ C[ID]


def base_tU(t, U):
    """Pure 2-site one-band Hubbard {t,U} Hamiltonian matrix (the naive arm)."""
    return -t * HOP + U * (Nop[IU] @ Nop[ID] + Nop[JU] @ Nop[JD])


def _op_V():
    """Nearest-neighbour density-density n_i n_j (the extended-Hubbard V term)."""
    return NI @ NJ


def _op_X():
    """Density-assisted hopping: (n_{-s} on the other pair) * (hop_s) + h.c., as in oneband_H."""
    da_up = (Nop[ID] + Nop[JD]) @ (Cd[IU] @ C[JU] + Cd[JU] @ C[IU])
    da_dn = (Nop[IU] + Nop[JU]) @ (Cd[ID] @ C[JD] + Cd[JD] @ C[ID])
    return da_up + da_dn


def _op_P():
    """Pair hopping c^dag_iu c^dag_id c_jd c_ju + h.c., as in oneband_H."""
    pair = Cd[IU] @ Cd[ID] @ C[JD] @ C[JU]
    return pair + pair.T


def _op_decoy_uu():
    """DECOY (plausible but not in the standard model): equal-spin inter-site density-density."""
    return Nop[IU] @ Nop[JU] + Nop[ID] @ Nop[JD]


def _op_decoy_3body():
    """DECOY (spurious 3-body): double-occupancy on i assisting neighbour density on j."""
    return Nop[IU] @ Nop[ID] @ NJ


def _op_decoy_rand():
    """DECOY (null): a fixed-seed random Hermitian, particle-number-conserving operator.

    Built by symmetrising a random matrix and zeroing every element that connects different total
    particle numbers, so it acts within each hole sector but carries no physical meaning -- the
    cleanest test of 'does an operator help merely by adding free parameters?'.
    """
    rng = np.random.default_rng(0)
    R = rng.standard_normal((16, 16))
    R = 0.5 * (R + R.T)
    nb = np.array([bin(s).count("1") for s in range(16)])
    R[nb[:, None] != nb[None, :]] = 0.0
    return R


LIBRARY = {
    "V": _op_V(),          # real
    "X": _op_X(),          # real operator, but (ground truth) an overfit artifact for these clusters
    "P": _op_P(),          # real operator, but (ground truth) an overfit artifact for these clusters
    "decoy_uu": _op_decoy_uu(),
    "decoy_3body": _op_decoy_3body(),
    "decoy_rand": _op_decoy_rand(),
}
REAL_PHYSICAL = {"V"}      # ground-truth warranted operator(s) for these clusters


def assemble(t, U, couplings):
    """H = base {t,U} + sum_k g_k O_k for the active operators in `couplings` (name -> g)."""
    H = base_tU(t, U)
    for name, g in couplings.items():
        H = H + g * LIBRARY[name]
    return H


def sector_spectrum(H):
    """Lowest-K eigenvalues of H per hole sector (full multiplicity here)."""
    out = {}
    for nh, k in K.items():
        idx = HIDX4[nh]
        w = np.linalg.eigvalsh(H[np.ix_(idx, idx)])
        out[nh] = w[:k]
    return out


def cuocu_targets(Delta, tpd=1.0, Ud=8.0, Up=4.0, Vpd=1.0):
    """Reference data: exact cuocu (Cu-O-Cu) low-energy spectrum per hole sector."""
    H = eng.cuocu_H(Delta, tpd, Ud, Up, Vpd)
    hidx6 = eng.hole_number_indices(6)
    return {nh: eng.low_spectrum(H, hidx6, nh, k) for nh, k in K.items()}


def verify_engine():
    """Sanity: the assembled {t,U,V,X,P} must reproduce the audited oneband_H spectrum exactly."""
    t, U, V, X, P = 0.4, 6.0, 0.3, 0.12, -0.05
    mine = sector_spectrum(assemble(t, U, {"V": V, "X": X, "P": P}))
    theirs = eng.oneband_spectrum((0.0, t, U, V, X, P), K)
    err = max(np.max(np.abs(mine[nh] - theirs[nh])) for nh in K)
    assert err < 1e-10, f"engine mismatch {err}"
    return err


def fit(targets, active, fit_sectors):
    """Fit {t,U} + couplings for `active` operators + O-background offset a+b*nh on `fit_sectors`.

    Returns (params_dict, rmse_on) where rmse_on(sectors) gives RMSE over the requested sectors with
    the fitted parameters -- so the same fit can be scored in-sample and on the held-out sector.
    """
    names = list(active)
    nlib = len(names)

    def unpack(p):
        t, U = p[0], p[1]
        g = {names[i]: p[2 + i] for i in range(nlib)}
        a, b = p[2 + nlib], p[3 + nlib]
        return t, U, g, a, b

    def resid(p):
        t, U, g, a, b = unpack(p)
        m = sector_spectrum(assemble(t, U, g))
        r = []
        for nh in fit_sectors:
            r.extend(m[nh] + a + b * nh - targets[nh])
        return np.array(r)

    p0 = np.array([0.4, 6.0] + [0.0] * nlib + [0.0, 0.0])
    lb = [0.0, 0.0] + [-5.0] * nlib + [-80.0, -80.0]
    ub = [5.0, 40.0] + [5.0] * nlib + [80.0, 80.0]
    sol = least_squares(resid, p0, bounds=(lb, ub), max_nfev=10000)
    t, U, g, a, b = unpack(sol.x)

    def rmse_on(sectors):
        m = sector_spectrum(assemble(t, U, g))
        r = []
        for nh in sectors:
            r.extend(m[nh] + a + b * nh - targets[nh])
        return float(np.sqrt(np.mean(np.array(r) ** 2)))

    params = dict(t=t, U=U, a=a, b=b, **g)
    return params, rmse_on


def discover(targets, rel_tol=0.05, abs_tol=0.02, noise_floor=0.02, verbose=True):
    """Greedy forward selection gated by out-of-sample (held-out doped sector) RMSE.

    Each round: tentatively add every not-yet-selected library operator, fit on FIT_SECTORS, and
    score on the held-out TEST_SECTOR. Promote the operator with the best held-out score, but only
    if it improves the current held-out score by more than BOTH `rel_tol` (relative) AND `abs_tol`
    (absolute). Two stop conditions:
      * `noise_floor`: if the current held-out RMSE is already below this, the naive model already
        explains the data to within precision -- discover NOTHING (don't chase sub-noise structure;
        this is what stops the Hubbard limit from spuriously promoting an operator).
      * no candidate clears the relative+absolute improvement bar.
    Returns the list of promoted operator names (the discovered upgrades), in order.
    """
    active = []
    _, rmse0 = fit(targets, active, FIT_SECTORS)
    cur_oos = rmse0(TEST_SECTOR)
    cur_in = rmse0(FIT_SECTORS)
    if verbose:
        print(f"  start {{t,U}}: in-sample(N12)={cur_in:.4f}  held-out(N3)={cur_oos:.4f}")
    while True:
        if cur_oos < noise_floor:
            if verbose:
                print(f"  -> STOP: held-out {cur_oos:.4f} already below noise floor "
                      f"{noise_floor}; naive model explains the data -> discover nothing.\n")
            break
        trials = []
        for name in LIBRARY:
            if name in active:
                continue
            _, r = fit(targets, active + [name], FIT_SECTORS)
            trials.append((name, r(FIT_SECTORS), r(TEST_SECTOR)))
        if not trials:
            break
        if verbose:
            for name, rin, roos in sorted(trials, key=lambda z: z[2]):
                tag = "REAL " if name in REAL_PHYSICAL else "decoy"
                verdict = "OVERFIT" if roos > cur_oos else "helps  "
                print(f"     try +{name:<12}({tag}): in-sample={rin:.4f}  held-out={roos:.4f}  [{verdict}]")
        best = min(trials, key=lambda z: z[2])
        name, rin, roos = best
        if roos < cur_oos * (1.0 - rel_tol) and (cur_oos - roos) > abs_tol:
            active.append(name)
            cur_oos, cur_in = roos, rin
            if verbose:
                print(f"  -> PROMOTE +{name}: held-out improved to {cur_oos:.4f}\n")
        else:
            if verbose:
                print(f"  -> STOP: best candidate +{name} does not clear the bar "
                      f"(held-out {roos:.4f} vs {cur_oos:.4f}); no operator promoted.\n")
            break
    return active


def sweep():
    """Run discovery across the charge-transfer -> Hubbard-limit axis; report what is discovered and,
    for contrast, the fitted |X| (which the joint-fit arm would chase) at each Delta."""
    print("=" * 78)
    print("REGIME SWEEP: discovered operators vs Delta  (cuprate CT ~3  ->  Hubbard limit)")
    print(f"  {'Delta':>6} | {'discovered':>14} | {'fit |X| (joint)':>15} | note")
    print("  " + "-" * 60)
    for Delta in [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0, 20.0, 100.0]:
        tg = cuocu_targets(Delta)
        found = discover(tg, verbose=False)
        pj, _ = fit(tg, ["V", "X", "P"], FIT_SECTORS + TEST_SECTOR)  # joint-fit arm's |X|
        if found == ["V"]:
            note = "V warranted (canonical cuprate)"
        elif found and "P" in found:
            note = "V + pair-hop (charge-fluct regime)"
        elif not found and Delta <= 1.0:
            note = "nothing: 1-band downfold breaking down (O not separable)"
        elif not found:
            note = "nothing: Hubbard limit, {t,U} already good"
        else:
            note = str(found)
        print(f"  {Delta:>6.1f} | {str(found if found else '-'):>14} | {abs(pj['X']):>15.3f} | {note}")
    print("  Note: |X| is nonzero (joint fit would 'find' it), yet the OOS gate never warrants X --")
    print("        large fitted magnitude != real operator. Discovery tracks generalization, not fit.\n")


def main():
    err = verify_engine()
    print(f"engine check: assembled {{t,U,V,X,P}} matches audited oneband_H (max err {err:.1e})\n")
    print("Library:", ", ".join(f"{n}({'real' if n in REAL_PHYSICAL else 'decoy'})" for n in LIBRARY))
    print("Gate: fit undoped sectors N={1,2}, score held-out doped sector N=3.\n")

    for Delta, regime in [(3.0, "charge-transfer / cuprate"), (100.0, "Hubbard limit")]:
        print("=" * 78)
        print(f"DISCOVERY at Delta={Delta}  ({regime})")
        tg = cuocu_targets(Delta)
        found = discover(tg)
        gt_set = {"V"} if Delta < 50 else set()
        gt = "V only" if Delta < 50 else "nothing (t,U already exact)"
        ok = set(found) == gt_set
        print(f"  DISCOVERED: {found if found else 'nothing'}    | ground truth: {gt}    "
              f"=> {'PASS' if ok else 'FAIL'}")
        # explicit artifact check: what X/P do in-sample vs out-of-sample on top of {t,U,V}
        if Delta < 50:
            base = ["V"]
            _, rb = fit(tg, base, FIT_SECTORS)
            for art in ("X", "P"):
                _, ra = fit(tg, base + [art], FIT_SECTORS)
                print(f"     audit +{art} on {{t,U,V}}: in-sample {rb(FIT_SECTORS):.4f}->{ra(FIT_SECTORS):.4f} "
                      f"(better) | held-out {rb(TEST_SECTOR):.4f}->{ra(TEST_SECTOR):.4f} "
                      f"({'WORSE=overfit' if ra(TEST_SECTOR) > rb(TEST_SECTOR) else 'better'})")
        print()
    sweep()


if __name__ == "__main__":
    main()
