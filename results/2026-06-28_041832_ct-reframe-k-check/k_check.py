"""Terminal k-check: measure the two-band (ZR + antibonding b1g CT) retained manifold size k on Cu4O12.
Teeth for the complete-<=2-body claim need k > ~107 (k(k+1)/2 > 5792). Pre-committed: k<=107 -> vacuous."""
import sys; sys.path.insert(0, "src")
import itertools, time
import numpy as np
from scipy.sparse.linalg import eigsh
from cuo_downfold.models import clusters
from cuo_downfold.phase2_hunt import cu_o_map

HS = dict(eps_d=0.0, Delta=3.6, t_pd=1.3, U_d=8.8, U_p=6.0, V_pd=1.2)

def two_band_wannier(p):                      # 16 spatial x 8 (ZR + antibonding b1g per Cu), Lowdin
    m = cu_o_map(); cols = []
    for c in range(4):
        os = m[c]; h = np.zeros((5, 5)); h[0, 0] = p["eps_d"]
        for k, (o, s) in enumerate(os, 1):
            h[k, k] = p["Delta"]; h[0, k] = h[k, 0] = s * p["t_pd"]
        w, v = np.linalg.eigh(h)
        for band in (0, 4):                   # v[:,0]=bonding ZR ; v[:,4]=antibonding b1g (CT)
            g = v[:, band]; vec = np.zeros(16); vec[c] = g[0]
            for k, (o, s) in enumerate(os, 1):
                vec[o] = g[k]
            cols.append(vec)
    C = np.column_stack(cols); S = C.T @ C; ev, U = np.linalg.eigh(S)
    return C @ (U @ np.diag(1.0 / np.sqrt(np.clip(ev, 1e-12, None))) @ U.T)

def spin_lift16(W):                           # 16 spatial x 8 -> 32 spin x 16
    out = np.zeros((32, 16))
    for o in range(16):
        for c in range(8):
            out[2*o, 2*c] = W[o, c]; out[2*o+1, 2*c+1] = W[o, c]
    return out

N = 4; nst = 130; t0 = time.time()
Wsp = spin_lift16(two_band_wannier(HS))
H, basis = clusters.build_cu4o12(N, HS)
w, V = eigsh(H, k=nst, which="SA", maxiter=80000, tol=1e-9, ncv=min(2*nst+20, H.shape[0]-1))
V = V[:, np.argsort(w)]
occ = np.array([[m for m in range(32) if (s >> m) & 1] for s in basis])
WO = Wsp[occ]                                 # dim x N x 16
D = np.array([np.linalg.det(WO[:, :, list(cfg)]) for cfg in itertools.combinations(range(16), N)])
weight = ((D @ V) ** 2).sum(axis=0)
k_ret = int((weight > 0.5).sum())
print(f"N={N}: {nst} lowest states; retained two-band weight>0.5 -> k={k_ret}")
print(f"teeth need k>107  ->  {'TEETH (rigorous alive)' if k_ret > 107 else 'VACUOUS (pause confirmed)'}")
print(f"time={time.time()-t0:.0f}s ; retained-weight of lowest 20: {np.round(weight[:20],3)}")
print(f"# states with weight>0.5 among first {nst}; max weight={weight.max():.3f}, min={weight.min():.3f}")
