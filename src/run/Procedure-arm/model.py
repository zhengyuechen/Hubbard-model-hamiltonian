"""Two-orbital bilayer Hubbard model on a square lattice: non-interacting analysis.

Basis (per k): [alpha_top, alpha_bot, beta_top, beta_bot].
The bare Hamiltonian is block-diagonal in orbital (no alpha-beta hopping in the
base model); we keep the full 4x4 so inter-orbital hybridization can be switched
on later as a perturbation.

Outputs: band structure along Gamma-X-M-Gamma, density of states, electron count
vs Fermi level, and a hybridization demo (add small t_ab) showing the avoided
crossing / heavy band that the base model misses.
"""
import numpy as np

# ---- representative parameters (eV) ----
P = dict(t_a=0.50, t_b=0.10, tp_a=0.05, tp_b=0.60, Delta=0.50,
         U=3.0, Up=1.8, J=0.60)


def gamma(kx, ky):
    """Square-lattice NN structure factor: dispersion = -t * gamma(k)."""
    return 2.0 * (np.cos(kx) + np.cos(ky))


def Hk(kx, ky, t_ab=0.0, t_ab_perp=0.0, **p):
    """4x4 Bloch Hamiltonian. t_ab: intralayer alpha-beta NN hopping (k-dependent);
    t_ab_perp: interlayer alpha-beta hopping (on-site, k-independent)."""
    g = gamma(kx, ky)
    ea = -p['t_a'] * g            # alpha on-site energy at k (eps_alpha = 0 ref)
    eb = p['Delta'] - p['t_b'] * g  # beta on-site energy at k
    ta, tb = p['tp_a'], p['tp_b']    # interlayer (perp) hoppings
    hab = -t_ab * g                  # intralayer inter-orbital, same structure factor
    H = np.array([
        [ea,      -ta,      hab,        -t_ab_perp],
        [-ta,      ea,      -t_ab_perp,  hab      ],
        [hab,     -t_ab_perp, eb,       -tb       ],
        [-t_ab_perp, hab,    -tb,        eb       ],
    ], dtype=float)
    return H


def analytic_bands(kx, ky, **p):
    """Closed-form eigenvalues of the decoupled base model (t_ab = 0)."""
    g = gamma(kx, ky)
    return np.array([
        -p['t_a'] * g - p['tp_a'],   # alpha bonding
        -p['t_a'] * g + p['tp_a'],   # alpha antibonding
        p['Delta'] - p['t_b'] * g - p['tp_b'],  # beta bonding
        p['Delta'] - p['t_b'] * g + p['tp_b'],  # beta antibonding
    ])


# ---------- band structure along a high-symmetry path ----------
def kpath(n=200):
    """Gamma(0,0) -> X(pi,0) -> M(pi,pi) -> Gamma."""
    G, X, M = (0, 0), (np.pi, 0), (np.pi, np.pi)
    segs = [(G, X), (X, M), (M, G)]
    pts, xs, ticks = [], [], [0.0]
    x = 0.0
    for a, b in segs:
        for i in range(n):
            f = i / n
            kx = a[0] + f * (b[0] - a[0])
            ky = a[1] + f * (b[1] - a[1])
            pts.append((kx, ky))
            xs.append(x)
            x += np.hypot(b[0]-a[0], b[1]-a[1]) / n
        ticks.append(x)
    pts.append(G); xs.append(x);
    return np.array(pts), np.array(xs), ticks


def band_structure(t_ab=0.0, t_ab_perp=0.0):
    pts, xs, ticks = kpath()
    E = np.zeros((len(pts), 4))
    orbchar = np.zeros((len(pts), 4))  # beta-weight of each eigenstate
    for i, (kx, ky) in enumerate(pts):
        w, v = np.linalg.eigh(Hk(kx, ky, t_ab, t_ab_perp, **P))
        E[i] = w
        # beta character = |<beta|psi>|^2 summed over both layers (rows 2,3)
        orbchar[i] = (np.abs(v[2, :])**2 + np.abs(v[3, :])**2)
    return xs, E, orbchar, ticks


# ---------- DOS and filling on a dense BZ grid ----------
def bz_eigs(nk=400, t_ab=0.0, t_ab_perp=0.0):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks)
    eigs = np.zeros((nk*nk, 4))
    bchar = np.zeros((nk*nk, 4))
    flat = list(zip(KX.ravel(), KY.ravel()))
    for i, (kx, ky) in enumerate(flat):
        w, v = np.linalg.eigh(Hk(kx, ky, t_ab, t_ab_perp, **P))
        eigs[i] = w
        bchar[i] = np.abs(v[2, :])**2 + np.abs(v[3, :])**2
    return eigs, bchar


def dos(eigs, emin=-2.3, emax=1.7, ne=600, sigma=0.02):
    """Gaussian-broadened DOS per unit cell (states/eV, both spins)."""
    E = np.linspace(emin, emax, ne)
    d = np.zeros_like(E)
    flat = eigs.ravel()
    norm = 1.0 / (sigma*np.sqrt(2*np.pi)) / len(flat) * 4  # 4 bands
    for e0 in flat:
        d += np.exp(-0.5*((E-e0)/sigma)**2)
    d *= 1.0/(sigma*np.sqrt(2*np.pi)) / eigs.shape[0]
    d *= 2.0  # spin
    return E, d


def filling_vs_EF(eigs, EFs):
    """Electrons per unit cell (max 8) as a function of Fermi level."""
    flat = eigs.ravel()
    n = np.array([2.0 * np.mean(flat <= ef) * 4 for ef in EFs])
    # 2 (spin) * (fraction of band-states below EF) * 4 bands
    return n


def orbital_filling(eigs, bchar, EF):
    """Return (n_total, n_beta, n_alpha) per unit cell at given EF."""
    occ = eigs <= EF
    n_tot = 2.0 * occ.sum() / eigs.shape[0]
    n_beta = 2.0 * (occ * bchar).sum() / eigs.shape[0]
    n_alpha = n_tot - n_beta
    return n_tot, n_beta, n_alpha


if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True)

    # analytic band edges
    print("=== Analytic band edges (gamma in [-4,4]) ===")
    for name, gpm in [("Gamma (g=+4)", 4), ("M (g=-4)", -4)]:
        eb = analytic_bands(*( (0,0) if gpm==4 else (np.pi,np.pi) ), **P)
        print(f"{name}: alpha_bond={eb[0]:.3f} alpha_anti={eb[1]:.3f} "
              f"beta_bond={eb[2]:.3f} beta_anti={eb[3]:.3f}")

    # dense grid
    eigs, bchar = bz_eigs(nk=300)
    print("\n=== Global band ranges (numeric) ===")
    order = ["alpha_bond","alpha_anti","beta_bond","beta_anti"]
    # sort columns roughly by mean energy of analytic assignment is messy after eigh;
    # instead report min/max of all eigenvalues and the flat-band window
    allmin, allmax = eigs.min(), eigs.max()
    print(f"all bands span [{allmin:.3f}, {allmax:.3f}]")

    # identify beta-bonding window: states with high beta character
    beta_states = eigs[bchar > 0.8]
    print(f"beta-dominated states span [{beta_states.min():.3f}, {beta_states.max():.3f}]")
    # split beta into the two molecular orbitals by energy gap
    bs = np.sort(beta_states)
    # beta-bonding is the lower cluster
    lower = bs[bs < 0.5]
    upper = bs[bs >= 0.5]
    if len(lower): print(f"  beta-bonding band: [{lower.min():.3f}, {lower.max():.3f}]  W={lower.max()-lower.min():.3f}")
    if len(upper): print(f"  beta-antibond band: [{upper.min():.3f}, {upper.max():.3f}]  W={upper.max()-upper.min():.3f}")

    # filling vs EF
    EFs = np.linspace(-2.1, 1.6, 200)
    n = filling_vs_EF(eigs, EFs)
    print("\n=== Filling vs E_F (electrons/unit cell, max 8) ===")
    for target in [1,2,3,4,5,6,7]:
        idx = np.argmin(np.abs(n-target))
        print(f"  n={target}: E_F ~ {EFs[idx]:.3f}")

    # representative hole-doped points: scan EF in the flat-band window
    print("\n=== Orbital-resolved filling near the flat band ===")
    for EF in [-0.4, -0.2, -0.1, 0.0, 0.1, 0.2]:
        nt, nb, na = orbital_filling(eigs, bchar, EF)
        print(f"  E_F={EF:+.2f}: n_tot={nt:.3f}  n_beta={nb:.3f}  n_alpha={na:.3f}")

    # hybridization demo: heavy band from small t_ab_perp
    print("\n=== Hybridization demo (interlayer alpha-beta t_ab_perp) ===")
    for tab in [0.0, 0.05, 0.15]:
        eg, bc = bz_eigs(nk=200, t_ab_perp=tab)
        # effective mass proxy: DOS at a fixed EF in flat-band window
        Eg, dg = dos(eg, sigma=0.015)
        # DOS at E=-0.1
        i0 = np.argmin(np.abs(Eg-(-0.1)))
        print(f"  t_ab_perp={tab:.2f}: DOS(-0.1 eV)={dg[i0]:.3f} states/eV/cell, "
              f"band span [{eg.min():.3f},{eg.max():.3f}]")
