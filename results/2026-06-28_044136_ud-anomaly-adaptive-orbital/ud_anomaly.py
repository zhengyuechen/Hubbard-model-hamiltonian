"""U_d-anomaly check: is the doped-cuprate R1 rise with U_d (failure map: 0.02->0.30, counter-ZSA) PHYSICS
or an artifact of the static (U-independent) ZR Wannier? Recompute doped R1 with a U-DEPENDENT ZR orbital
(local CuO4 Dyson orbital, construction-independent) vs the static one. Survives -> physics; vanishes ->
the static orbital was the artifact (explains the 'surprise')."""
import sys; sys.path.insert(0, "src")
import numpy as np
from scipy.sparse.linalg import eigsh
from cuo_downfold import fermion
from cuo_downfold.analysis import orbital_diagnostic as od
from cuo_downfold.phase2_hunt import cu_o_map, spin_lift, zr_wannier
from cuo_downfold.failure_map import occ_array, active_dets
from cuo_downfold.models import clusters

BASE = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)
SIGNS = [s for (_o, s) in cu_o_map()[0]]            # 4 dx2y2 lobe signs (same pattern per Cu)

def build_local_cuo4(N, p):                          # 1 Cu(dx2y2)+4 O(sigma), 10 modes
    n = 10; cre = lambda m: fermion.creation(m, n); ann = lambda m: fermion.annihilation(m, n)
    num = lambda m: fermion.number(m, n); so = lambda o, s: 2 * o + s
    H = 0 * num(0)
    for s in (0, 1):
        H = H + p["eps_d"] * num(so(0, s))
        for o in range(1, 5): H = H + p["Delta"] * num(so(o, s))
    H = H + p["U_d"] * (num(so(0, 0)) @ num(so(0, 1)))
    for o in range(1, 5):
        H = H + p["U_p"] * (num(so(o, 0)) @ num(so(o, 1)))
        nd = num(so(0, 0)) + num(so(0, 1)); no = num(so(o, 0)) + num(so(o, 1))
        H = H + p["V_pd"] * (nd @ no)
    for k, o in enumerate(range(1, 5)):
        for s in (0, 1):
            H = H + SIGNS[k] * p["t_pd"] * (cre(so(0, s)) @ ann(so(o, s)) + cre(so(o, s)) @ ann(so(0, s)))
    st = fermion.fixed_n_states(n, N)
    return fermion.restrict(H, st), st

def u_local(p):                                      # U-dependent local Dyson (ZR) orbital, 5-vector
    b = lambda N: build_local_cuo4(N, p)
    _, nu1, psi1, _ = od.ground_state_fixed_sz(b, 1, 10)
    _, nu2, psi2, _ = od.ground_state_fixed_sz(b, 2, 10)
    return od.dyson_step(psi1, nu1, psi2, nu2, 10, ligand_spatials=[1, 2, 3, 4])["u"]

def wannier_from_u(u):                               # assemble 16x4 like zr_wannier, then Lowdin
    m = cu_o_map(); cols = []
    for c in range(4):
        vec = np.zeros(16); vec[c] = u[0]
        for k, (o, _s) in enumerate(m[c]): vec[o] = u[k + 1]
        cols.append(vec)
    C = np.column_stack(cols); S = C.T @ C; ev, U = np.linalg.eigh(S)
    return C @ (U @ np.diag(1.0 / np.sqrt(np.clip(ev, 1e-12, None))) @ U.T)

def retain(Wspin, v, deg, occ):
    D = active_dets(5, Wspin, occ)
    proj = D @ v[:, deg]
    return float((proj ** 2).sum() / len(deg))

# sanity: at U_d=0 the adaptive orbital ~ the static one-hole ZR orbital
u0 = u_local({**BASE, "U_d": 0.0}); ox0 = float(sum(u0[1:5] ** 2))
print(f"[sanity] U_d=0 adaptive-orbital oxygen weight = {ox0:.3f} (static one-hole ZR ~ comparable)\n")

occ = occ_array(5)
print(f"{'U_d':>5} {'R1_static':>10} {'R1_Uadapt':>10} {'u_oxywt':>8}")
for U_d in (3.0, 6.0, 8.8, 12.0):
    p = {**BASE, "U_d": U_d}
    H, _ = clusters.build_cu4o12(5, p)
    w, v = eigsh(H, k=6, which="SA", maxiter=80000, tol=1e-9, ncv=20)
    o = np.argsort(w); w, v = w[o], v[:, o]
    deg = np.where(np.abs(w - w[0]) < 1e-4)[0]
    W_s, _ = zr_wannier(p)                            # static (U-independent)
    u = u_local(p); W_a = wannier_from_u(u)           # U-adaptive
    R1_s = 1 - retain(spin_lift(W_s), v, deg, occ)
    R1_a = 1 - retain(spin_lift(W_a), v, deg, occ)
    print(f"{U_d:>5.1f} {R1_s:>10.3f} {R1_a:>10.3f} {float(sum(u[1:5]**2)):>8.3f}")
print("\nReading: R1_static rises with U_d (the failure-map anomaly). If R1_Uadapt stays ~flat -> the")
print("anomaly was the static-orbital artifact (orbital should adapt to U). If it still rises -> physics.")
