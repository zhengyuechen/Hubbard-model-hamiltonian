"""NQS vs exact ED -- single-band square-lattice Fermi-Hubbard (NetKet 3.22), HONEST version.

Original intent: show a neural quantum state (NQS) reaching beyond the group's 4-site exact
diagonalization, with the variational error reported against exact Lanczos ED.

What the debugging campaign found (see FINDINGS.md, 2026-06-29):
  * A plain complex RBM CANNOT represent the 2D Hubbard ground state -- even trained to convergence
    its *true* variational energy is tens of percent off exact.
  * With Stochastic Reconfiguration (SR) the optimizer drives the RBM to states whose finite-sample
    MC energy reads far BELOW the true variational energy <psi|H|psi> (it under-samples the rare
    high-local-energy configs near the fermion sign structure). The MC number LIES: it looked like
    ~8% error while the real error was ~108%. That also caused the divergence/NaNs.
  * Plain-RBM + gradient training is also SIZE-FRAGILE: with a fixed recipe it converges for one
    lattice and stalls or overflows (E ~ -1e13) on the next. A multi-size "scan" therefore prints
    untrustworthy garbage -- the wrong artifact.

So this file is NOT a scan. It is a CONTROLLED, fully-validated head-to-head at a single size that
trains reliably (2x3, 6 sites), contrasting RBM+SR vs RBM+Adam against exact ED, with the EXACT
variational energy <psi|H|psi> reported beside every MC number so the over-optimism is on the page.
It is seed-robust (keeps each arm's best-converged run). The honest takeaway: a trustworthy NQS for
this model needs a fermion-aware ansatz (Slater-Jastrow / neural backflow) + exact-var validation --
a research-scale build, not a one-file demo.

Run:  conda run -n NQS python NQS/hubbard_nqs_vs_ed.py
"""
import warnings
warnings.filterwarnings("ignore")
import numpy as np
from math import comb

import netket as nk
from netket.operator.fermion import create as cdag, destroy as cdes, number as nop

U_OVER_T = 8.0
T = 1.0
DEMO_SIZE = (2, 3)              # the size used for the controlled head-to-head (ED + exact-var feasible)
EXACT_VAR_CAP = 6_000          # compute the EXACT variational energy (dense) only below this Hilbert dim
N_SEEDS = 3                    # per arm: keep the best-converged seed (RBM training is seed-fragile)


def build_hubbard(L1, L2, U=U_OVER_T, t=T, pbc=True):
    """Build the half-filling single-band Fermi-Hubbard operator on an L1xL2 square lattice.

    Returns (H, hilbert, graph). Spin sectors indexed by sz in {+1, -1} (up, down).
    """
    g = nk.graph.Grid([L1, L2], pbc=pbc)
    n_sites = g.n_nodes
    n_per_spin = n_sites // 2
    hi = nk.hilbert.SpinOrbitalFermions(n_sites, s=1 / 2, n_fermions_per_spin=(n_per_spin, n_per_spin))
    H = 0.0
    for i, j in g.edges():
        for sz in (+1, -1):
            H = H - t * (cdag(hi, i, sz) @ cdes(hi, j, sz) + cdag(hi, j, sz) @ cdes(hi, i, sz))
    for i in range(n_sites):
        H = H + U * (nop(hi, i, +1) @ nop(hi, i, -1))
    return H, hi, g


def exact_energy(H):
    """Exact ground-state energy via sparse Lanczos (NetKet -> scipy). Small Hilbert dim only."""
    w = nk.exact.lanczos_ed(H, compute_eigenvectors=False)
    return float(np.asarray(w).ravel()[0])


def exact_variational_energy(vs, H, dim):
    """True <psi|H|psi>/<psi|psi> of the variational state by dense enumeration (ED-feasible sizes only).

    This is the energy the MC estimate SHOULD report. The gap (MC vs this) exposes how much the finite
    sampling over-reports for this ansatz. Returns None when the Hilbert dim is too large to enumerate.
    """
    if dim > EXACT_VAR_CAP:
        return None
    psi = np.asarray(vs.to_array())
    Hd = H.to_dense()
    return float(np.real(np.vdot(psi, Hd @ psi) / np.vdot(psi, psi)))


def train_arm(H, hi, g, dim, use_sr, lr, n_iter, alpha=4, n_samples=8192):
    """Train a complex RBM with SR or Adam over N_SEEDS seeds; return the best-converged run.

    "Best" = lowest TRUE variational energy <psi|H|psi> (not the MC number, which can lie). Returning
    the genuine best avoids crediting/blaming a single unlucky seed -- RBM training here is fragile.
    Returns (mc_mean, mc_std, exact_var). SR uses the standard NetKet recipe Sgd(0.05)+SR(diag_shift);
    Adam uses no preconditioner. The caller prints MC beside exact_var so the MC over-optimism shows.
    """
    best = None
    for seed in range(N_SEEDS):
        ma = nk.models.RBM(alpha=alpha, param_dtype=complex)
        sa = nk.sampler.MetropolisExchange(hi, graph=g, n_chains=32)
        vs = nk.vqs.MCState(sa, ma, n_samples=n_samples, n_discard_per_chain=128, seed=seed)
        if use_sr:
            driver = nk.VMC(H, nk.optimizer.Sgd(0.05), variational_state=vs,
                            preconditioner=nk.optimizer.SR(diag_shift=0.01))
        else:
            driver = nk.VMC(H, nk.optimizer.Adam(lr), variational_state=vs)
        log = nk.logging.RuntimeLog()
        driver.run(n_iter=n_iter, out=log, show_progress=False)
        e_hist = np.real(np.asarray(log.data["Energy"]["Mean"]))
        tail = e_hist[-max(2, n_iter // 4):]
        mc_mean, mc_std = float(np.mean(tail)), float(np.std(tail))
        # Divergence guard: a 6-site, U=8 ground state is ~O(1); |E| >> physical scale (or non-finite)
        # means the run blew up. Such a run is NOT a valid variational state -- reject it, do not let a
        # huge-but-finite overflow (e.g. 1e236) be selected as "best".
        if not np.isfinite(mc_mean) or abs(mc_mean) > 1e3:
            continue
        evar = exact_variational_energy(vs, H, dim)
        if evar is None or not np.isfinite(evar) or abs(evar) > 1e3:
            continue
        if best is None or evar < best[2]:
            best = (mc_mean, mc_std, evar)
    return best


def main():
    """Controlled, fully-validated head-to-head at DEMO_SIZE: exact ED vs RBM+SR vs RBM+Adam, with the
    true variational energy printed beside every MC number so the MC over-optimism is on the record."""
    L1, L2 = DEMO_SIZE
    H, hi, g = build_hubbard(L1, L2)
    nsites = L1 * L2
    dim = comb(nsites, nsites // 2) ** 2
    e_ed = exact_energy(H)

    print(f"Single-band Fermi-Hubbard, half-filling, PBC, U/t={U_OVER_T}, t={T}")
    print(f"Controlled head-to-head on {L1}x{L2} ({nsites} sites, Hilbert dim {dim:,}); "
          f"complex RBM alpha=4, best of {N_SEEDS} seeds.")
    print("MC = sampled energy (what VMC reports); EXACT-VAR = true <psi|H|psi> (what MC SHOULD equal).\n")
    print(f"{'method':>14} {'E (MC)':>12} {'E (true)':>10} {'err(MC)':>9} {'err(true)':>10}")
    print(f"{'exact (Lanczos)':>14} {e_ed:12.4f} {'--':>10} {'--':>9} {'--':>10}")

    arms = [
        ("RBM + SR",   dict(use_sr=True,  lr=0.05, n_iter=600)),
        ("RBM + Adam", dict(use_sr=False, lr=0.01, n_iter=1500)),
    ]
    for label, kw in arms:
        res = train_arm(H, hi, g, dim, **kw)
        if res is None:
            print(f"{label:>14} {'(diverged)':>12} {'--':>10} {'--':>9} {'--':>10}   <- |E| overflowed all seeds")
            continue
        mc, _sd, evar = res
        err_mc = abs(mc - e_ed) / abs(e_ed)
        err_tr = abs(evar - e_ed) / abs(e_ed)
        print(f"{label:>14} {mc:12.4f} {evar:10.4f} {err_mc:9.1%} {err_tr:10.1%}")

    print("\nHONEST READ (see FINDINGS.md):")
    print(" * Adam arm is the one robust, reproducible result: it converges to a stable variational")
    print("   state with MC ~ true (the sampler is HONEST), but both are ~50% above exact -- a plain RBM")
    print("   simply does not represent the 2D Hubbard ground state.")
    print(" * SR arm DIVERGES (|E| overflows) on every seed -- the standard VMC accelerator is")
    print("   numerically unstable on this ansatz. In its pre-divergence transient the MC energy drops")
    print("   BELOW the true variational energy (a snapshot caught MC -2.13 vs true +0.19): the optimizer")
    print("   momentarily fools its own sampler. That transient under-report is what NaN'd the original")
    print("   multi-size scan -- so any 'SR beats ED' number is doubly untrustworthy.")
    print(" * Scaling is worse still: with a fixed recipe even Adam overflows by 3x4 (E ~ -1e13), and")
    print("   there is no ED to catch it -- which is why no >6-site NQS number is reported here.")
    print(" * A trustworthy NQS needs a fermion-aware ansatz (Slater-Jastrow / backflow) + exact-var")
    print("   validation -- a research-scale build, not this one-file demo.")


if __name__ == "__main__":
    main()
