"""Adversarial probes on the Hubbard-model-hamiltonian Phase 0 deliverables."""
import sys
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, "src")
from cuo_downfold.models import clusters
from cuo_downfold import fermion  # the "auditable engine" -- unused by pipeline
from cuo_downfold.analysis import orbital_diagnostic as od

CU = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3, "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}


# ---------------------------------------------------------------------------
# (1) Independent cross-check: rebuild Cu2O7 with fermion.py and compare spectra
# ---------------------------------------------------------------------------
def cu2o7_via_fermion(N, params):
    """Build the Cu2O7 N-hole spectrum using ONLY the fermion.py engine.

    Independent JW construction (full 2^18 operators) vs clusters.py's
    basis-restricted apply_cdag_c. Returns sorted eigenvalues of the N sector.
    """
    eps_d = params.get("eps_d", 0.0); eps_p = params["Delta"]
    t_pd = params["t_pd"]; t_pp = params["t_pp"]
    U_d = params["U_d"]; U_p = params["U_p"]; V_pd = params["V_pd"]
    nm = 18
    def c(k): return fermion.creation(k, nm)
    def a(k): return fermion.annihilation(k, nm)
    def num(k): return fermion.number(k, nm)

    eps = [eps_d, eps_d] + [eps_p] * 7
    Us = [U_d, U_d] + [U_p] * 7
    dim = 1 << nm
    H = sp.csr_matrix((dim, dim))
    for orb in range(9):
        H = H + eps[orb] * (num(2 * orb) + num(2 * orb + 1))
        H = H + Us[orb] * (num(2 * orb) @ num(2 * orb + 1))
    pd_bonds = [(0, 2), (0, 3), (0, 5), (0, 6), (1, 3), (1, 4), (1, 7), (1, 8)]
    for d, o in pd_bonds:
        nd = num(2 * d) + num(2 * d + 1)
        no = num(2 * o) + num(2 * o + 1)
        H = H + V_pd * (nd @ no)
    hops = [(0, 2, -t_pd), (0, 3, +t_pd), (0, 5, -t_pd), (0, 6, +t_pd),
            (1, 3, -t_pd), (1, 4, +t_pd), (1, 7, -t_pd), (1, 8, +t_pd)]
    pp_bonds = [(2, 5), (2, 6), (3, 5), (3, 6), (3, 7), (3, 8), (4, 7), (4, 8)]
    for i, j in pp_bonds:
        hops.append((i, j, t_pp))
    for i, j, t in hops:
        for spin in (0, 1):
            p, q = 2 * i + spin, 2 * j + spin
            H = H + t * (c(p) @ a(q) + c(q) @ a(p))
    # restrict to N-hole sector
    idx = [s for s in range(dim) if int(s).bit_count() == N]
    Hs = H.tocsr()[idx][:, idx].toarray()
    # hermiticity check
    asym = np.max(np.abs(Hs - Hs.T))
    w = np.sort(np.linalg.eigvalsh(Hs))
    return w, asym


print("=" * 74)
print("(1) Independent ED cross-check: fermion.py engine vs clusters.py pipeline")
print("=" * 74)
for N in (1, 2, 3):
    Hc, basis = clusters.build_cu2o7(N, CU)
    wc = np.sort(np.linalg.eigvalsh(Hc.toarray()))
    wf, asym = cu2o7_via_fermion(N, CU)
    k = min(5, len(wc))
    dmax = np.max(np.abs(wc[:k] - wf[:k]))
    print(f"  N={N}: max|clusters-fermion| (lowest {k}) = {dmax:.2e} ;  "
          f"fermion-H asym={asym:.1e}")
    print(f"        clusters lowest: {np.round(wc[:k],5)}")
    print(f"        fermion  lowest: {np.round(wf[:k],5)}")


# ---------------------------------------------------------------------------
# (2) ZRS singlet test: <S^2> of the N=2 ground state (promised, never reported)
# ---------------------------------------------------------------------------
def s2_of_gs(builder, N, n_spin):
    """<S^2> of the chosen N-hole ground state.

    S^2 = <S_+ S_-> + Sz^2 - Sz, and <S_+ S_-> = ||S_-|psi>||^2 (S_+ = S_-^dag).
    S_- flips an up hole to a down hole on the same spatial orbital.
    """
    e0, n_up, psi, gap = od.ground_state_fixed_sz(builder, N, n_spin)
    nsp = n_spin // 2
    Sz = 0.5 * (n_up - (N - n_up))
    out = {}
    for s, amp in psi.items():
        if abs(amp) < 1e-15:
            continue
        for p in range(nsp):
            up, dn = 2 * p, 2 * p + 1
            if not ((s >> up) & 1):
                continue
            sgn_a = -1 if (int(s & ((1 << up) - 1)).bit_count() % 2) else 1
            s_after_a = s & ~(1 << up)
            if (s_after_a >> dn) & 1:
                continue
            sgn_c = -1 if (int(s_after_a & ((1 << dn) - 1)).bit_count() % 2) else 1
            s_new = s_after_a | (1 << dn)
            out[s_new] = out.get(s_new, 0.0) + amp * sgn_a * sgn_c
    norm_Sm = sum(v * v for v in out.values())
    s2 = norm_Sm + Sz * Sz - Sz
    return s2, Sz, e0, gap, n_up


print()
print("=" * 74)
print("(2) ZRS singlet check: <S^2> of the N=2 ('undoped', half-filled) ground state")
print("    singlet S=0 -> <S^2>=0 ; triplet S=1 -> <S^2>=2")
print("=" * 74)
MODELS = {
    "Cu2O7 explicit-O": (lambda N: clusters.build_cu2o7(N, CU), 18),
    "d+L lumped": (lambda N: clusters.build_cuo4_dl_two_plaquette(
        N, dict(ed=0.0, eL=3.0, tpd=1.3, tLL=0.55, tdL_inter=0.35, Ud=8.0, UL=4.0, VdL=1.2)), 8),
}
for name, (b, ns) in MODELS.items():
    for N in (1, 2, 3):
        s2, Sz, e0, gap, nup = s2_of_gs(b, N, ns)
        S_eff = (-1 + np.sqrt(1 + 4 * max(s2, 0))) / 2
        print(f"  {name:18s} N={N}: <S^2>={s2:.4f}  -> S~{S_eff:.3f}  "
              f"(Sz={Sz:+.1f}, E0={e0:.5f}, in-block gap={gap:.4f})")


# ---------------------------------------------------------------------------
# (3) Fit-free hole distribution on Cu vs O in the exact GS (is 0.57 just ZRS?)
# ---------------------------------------------------------------------------
def hole_distribution(builder, N, n_spin, ligand_spatials):
    """Total hole number on Cu vs O in the (full, NOT Sz-restricted) GS."""
    H = od._dense(builder(N)[0]); basis = builder(N)[1]
    w, v = np.linalg.eigh(H)
    g = v[:, 0] ** 2
    nsp = n_spin // 2
    n_orb = np.zeros(nsp)
    for j, s in enumerate(basis):
        for p in range(nsp):
            n_orb[p] += g[j] * (((s >> 2 * p) & 1) + ((s >> (2 * p + 1)) & 1))
    n_O = sum(n_orb[p] for p in ligand_spatials)
    n_Cu = n_orb.sum() - n_O
    return n_Cu, n_O, w[1] - w[0]


print()
print("=" * 74)
print("(3) Fit-free hole distribution (full GS, no orbital choice): is 0.57 just ZRS?")
print("=" * 74)
lig = list(range(2, 9))
prev = None
for N in (1, 2, 3):
    nCu, nO, gap = hole_distribution(lambda M: clusters.build_cu2o7(M, CU), N, 18, lig)
    frac = nO / (nCu + nO)
    line = f"  Cu2O7 N={N}: total holes on Cu={nCu:.3f}  on O={nO:.3f}  O-fraction={frac:.3f}  (full-GS gap={gap:.4f})"
    print(line)
    if prev is not None:
        dCu, dO = nCu - prev[0], nO - prev[1]
        print(f"           added hole N={N-1}->{N}: dCu={dCu:+.3f} dO={dO:+.3f}  -> {dO/(dCu+dO)*100:.0f}% of the added hole on O")
    prev = (nCu, nO)


# ---------------------------------------------------------------------------
# (4) Convention sensitivity of the headline 0.57: t_pp sign and magnitude
# ---------------------------------------------------------------------------
print()
print("=" * 74)
print("(4) Is the headline Dyson O-weight (0.57) robust to the (unverified) t_pp sign?")
print("=" * 74)
m = od.MODELS["Cu2O7 three-band (explicit oxygen)"]
for tpp in (0.3, 0.0, -0.3, 0.6):
    par = dict(CU); par["t_pp"] = tpp
    builder = lambda N, p=par: clusters.build_cu2o7(N, p)
    gs = {N: od.ground_state_fixed_sz(builder, N, 18) for N in (1, 2, 3)}
    steps = {}
    for N in (1, 2):
        _, nu, ps, _ = gs[N]; _, nu1, ps1, _ = gs[N + 1]
        steps[N] = od.dyson_step(ps, nu, ps1, nu1, 18, list(range(2, 9)))
    Sloc = od.local_overlap(steps[1]["u"], steps[2]["u"], m["cells"][0])
    print(f"  t_pp={tpp:+.2f}: O-weight undoped={steps[1]['w_ligand']:.3f} doped={steps[2]['w_ligand']:.3f} "
          f"| A undoped={steps[1]['A']:.3f} doped={steps[2]['A']:.3f} | S_local={Sloc:.3f}")
