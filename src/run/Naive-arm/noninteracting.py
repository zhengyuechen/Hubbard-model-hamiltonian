"""Non-interacting analysis of the two-orbital bilayer Hubbard model.

Basis per k: (alpha_top, alpha_bot, beta_top, beta_bot). No alpha-beta hopping;
interlayer coupling is intra-orbital only, so H(k) is block-diagonal in orbital
and each 2x2 layer block has eigenvalues xi_orb(k) -/+ t_perp_orb (bonding/antibonding).

Outputs: band structure along Gamma-X-M-Gamma, DOS, integrated filling n(E),
orbital/parity-resolved occupations, and Fermi-surface contours. All saved to the
run folder. Energies in eV; lattice constant a=1.
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

OUT = Path(__file__).resolve().parent

# ---- parameters (eV) ----
t_a, t_b = 0.50, 0.10          # intralayer NN hopping (alpha wide, beta narrow)
tp_a, tp_b = 0.05, 0.60        # interlayer hopping
Delta = 0.50                   # eps_beta - eps_alpha
eps_a, eps_b = 0.0, Delta

def xi(orb, kx, ky):
    """Intralayer dispersion of orbital orb in {'a','b'} on the square lattice."""
    if orb == "a":
        return eps_a - 2.0 * t_a * (np.cos(kx) + np.cos(ky))
    return eps_b - 2.0 * t_b * (np.cos(kx) + np.cos(ky))

def bands(kx, ky):
    """Return the 4 band energies (a-bond, a-antibond, b-bond, b-antibond)."""
    xa, xb = xi("a", kx, ky), xi("b", kx, ky)
    return np.array([xa - tp_a, xa + tp_a, xb - tp_b, xb + tp_b])

# ---- band ranges (analytic check) ----
print("=== band edges (eV) ===")
labels = ["alpha-bonding", "alpha-antibonding", "beta-bonding", "beta-antibonding"]
edges = {}
for i, lab in enumerate(labels):
    # min at Gamma (cos+cos=2) or M (cos+cos=-2); scan corners
    vals = []
    for (kx, ky) in [(0, 0), (np.pi, 0), (np.pi, np.pi)]:
        vals.append(bands(kx, ky)[i])
    lo = min(bands(0, 0)[i], bands(np.pi, np.pi)[i])
    hi = max(bands(0, 0)[i], bands(np.pi, np.pi)[i])
    edges[lab] = [float(lo), float(hi)]
    print(f"  {lab:18s}: [{lo:+.3f}, {hi:+.3f}]  width {abs(hi-lo):.3f}, center {(lo+hi)/2:+.3f}")

# ---- high-symmetry band structure ----
def kpath(n=200):
    G, X, M = (0, 0), (np.pi, 0), (np.pi, np.pi)
    segs = [(G, X), (X, M), (M, G)]
    pts, ticks, dist = [], [0.0], [0.0]
    d = 0.0
    for (a, b) in segs:
        for j in range(n):
            f = j / n
            kx = a[0] + f * (b[0] - a[0])
            ky = a[1] + f * (b[1] - a[1])
            if pts:
                d += np.hypot(kx - pts[-1][0], ky - pts[-1][1])
            pts.append((kx, ky))
            dist.append(d)
        ticks.append(d)
    return np.array(pts), np.array(dist[1:]), ticks

pts, dist, ticks = kpath(300)
BS = np.array([bands(kx, ky) for kx, ky in pts])

plt.figure(figsize=(7, 5))
colors = ["C0", "C0", "C3", "C3"]
styles = ["-", "--", "-", "--"]
for i, lab in enumerate(labels):
    plt.plot(dist, BS[:, i], styles[i], color=colors[i], lw=1.8, label=lab)
for t in ticks:
    plt.axvline(t, color="0.8", lw=0.7)
plt.xticks(ticks, ["$\\Gamma$", "X", "M", "$\\Gamma$"])
plt.ylabel("E (eV)")
plt.axhline(0, color="k", lw=0.5, ls=":")
plt.legend(fontsize=8, ncol=2)
plt.title("Non-interacting bands (blue=wide $\\alpha$, red=narrow $\\beta$)")
plt.tight_layout()
plt.savefig(OUT / "bands.png", dpi=140)
plt.close()

# ---- DOS and integrated filling on a dense grid ----
N = 600
ks = np.linspace(-np.pi, np.pi, N, endpoint=False)
KX, KY = np.meshgrid(ks, ks)
xa = eps_a - 2.0 * t_a * (np.cos(KX) + np.cos(KY))
xb = eps_b - 2.0 * t_b * (np.cos(KX) + np.cos(KY))
E_all = {
    "alpha-bonding": (xa - tp_a),
    "alpha-antibonding": (xa + tp_a),
    "beta-bonding": (xb - tp_b),
    "beta-antibonding": (xb + tp_b),
}
allE = np.concatenate([v.ravel() for v in E_all.values()])

Emin, Emax = allE.min() - 0.1, allE.max() + 0.1
nb = 800
bins = np.linspace(Emin, Emax, nb + 1)
ctr = 0.5 * (bins[:-1] + bins[1:])
dE = bins[1] - bins[0]
norm = 1.0 / (N * N)  # per-band per k-point weight -> states per site per orbital-layer

dos_tot = np.zeros(nb)
dos_orb = {}
for name, E in E_all.items():
    h, _ = np.histogram(E.ravel(), bins=bins)
    h = h * norm / dE  # states/eV/site for this band (spinless)
    dos_orb[name] = h
    dos_tot += h

# include spin factor 2 in the plotted/total DOS
dos_tot_spin = 2 * dos_tot

# integrated electron count per site as a function of Ef (with spin)
# sort all energies, cumulative
sortE = np.sort(allE)
nstates = len(sortE)  # = 4 * N*N
def filling(Ef):
    """Electrons per site (max 8) below Ef, both spins counted."""
    idx = np.searchsorted(sortE, Ef)
    return 2.0 * idx / (N * N)

# occupations per band at given Ef
def occ_band(name, Ef):
    """Electrons per site in a given band below Ef (max 2)."""
    return 2.0 * np.mean(E_all[name] <= Ef)

# ---- find characteristic Fermi levels ----
# (a) Ef where beta-bonding band is half filled (occ=1, i.e. crosses its center)
Ef_grid = np.linspace(Emin, Emax, 4000)
nb_occ = np.array([occ_band("beta-bonding", e) for e in Ef_grid])
Ef_bhalf = Ef_grid[np.argmin(np.abs(nb_occ - 1.0))]
# (b) Ef at overall half filling n=4
ntot = np.array([filling(e) for e in Ef_grid])
Ef_half = Ef_grid[np.argmin(np.abs(ntot - 4.0))]
# (c) Ef where beta sector fully fills bonding band (occ_beta_bond ~ 2): rung-band-insulator point for beta
Ef_bfull = Ef_grid[np.argmin(np.abs(np.array([occ_band("beta-bonding", e) for e in Ef_grid]) - 2.0 + 1e-9))]

report = {"band_edges": edges, "params": dict(t_a=t_a, t_b=t_b, tp_a=tp_a, tp_b=tp_b, Delta=Delta)}
print("\n=== characteristic fillings ===")
for tag, Ef in [("beta-bonding half-filled", Ef_bhalf),
                ("overall half-filling n=4", Ef_half)]:
    n = filling(Ef)
    occ = {k: round(occ_band(k, Ef), 3) for k in E_all}
    print(f"  {tag}: Ef={Ef:+.3f} eV, n_total={n:.3f}")
    for k, v in occ.items():
        print(f"        occ[{k:18s}] = {v}")
    report[tag] = dict(Ef=float(Ef), n_total=float(n), occ=occ)

# DOS at these Ef (with spin)
def dos_at(Ef):
    j = np.argmin(np.abs(ctr - Ef))
    return float(dos_tot_spin[j])
for tag, Ef in [("beta-bonding half-filled", Ef_bhalf), ("overall half-filling n=4", Ef_half)]:
    report[tag]["DOS_total_states_per_eV_site"] = dos_at(Ef)

# van Hove energies (DOS local maxima)
from scipy.signal import argrelextrema
sm = np.convolve(dos_tot_spin, np.ones(5)/5, mode="same")
vh = ctr[argrelextrema(sm, np.greater, order=8)[0]]
report["van_Hove_energies"] = [float(x) for x in vh]
print("\nvan Hove (DOS maxima) at E =", np.round(vh, 3))

# ---- DOS plot ----
plt.figure(figsize=(7, 5))
plt.plot(ctr, dos_tot_spin, "k", lw=1.5, label="total")
for name, h in dos_orb.items():
    c = "C0" if name.startswith("alpha") else "C3"
    ls = "-" if "bonding" in name and "anti" not in name else "--"
    plt.plot(ctr, 2 * h, ls, color=c, lw=1.0, alpha=0.8, label=name)
plt.axvline(Ef_bhalf, color="g", ls="-", lw=1.2, label=f"$E_F$($\\beta$ 1/2) = {Ef_bhalf:+.2f}")
plt.axvline(Ef_half, color="m", ls=":", lw=1.2, label=f"$E_F$(n=4) = {Ef_half:+.2f}")
plt.xlabel("E (eV)")
plt.ylabel("DOS (states / eV / site, incl. spin)")
plt.xlim(-2.5, 2.5)
plt.legend(fontsize=7, ncol=2)
plt.title("Density of states")
plt.tight_layout()
plt.savefig(OUT / "dos.png", dpi=140)
plt.close()

# ---- Fermi surfaces at the two Ef ----
fig, axes = plt.subplots(1, 2, figsize=(11, 5))
for ax, (tag, Ef) in zip(axes, [("beta-bonding half-filled", Ef_bhalf),
                                 ("overall half-filling n=4", Ef_half)]):
    for name, E in E_all.items():
        c = "C0" if name.startswith("alpha") else "C3"
        ax.contour(KX, KY, E, levels=[Ef], colors=c, linewidths=1.6)
    ax.set_title(f"{tag}\n$E_F$={Ef:+.2f} eV, n={filling(Ef):.2f}")
    ax.set_xlabel("$k_x$"); ax.set_ylabel("$k_y$")
    ax.set_aspect("equal")
    ax.set_xticks([-np.pi, 0, np.pi]); ax.set_xticklabels(["$-\\pi$", "0", "$\\pi$"])
    ax.set_yticks([-np.pi, 0, np.pi]); ax.set_yticklabels(["$-\\pi$", "0", "$\\pi$"])
plt.tight_layout()
plt.savefig(OUT / "fermi_surfaces.png", dpi=140)
plt.close()

# ---- correlation-scale diagnostics ----
W_a = 8 * t_a
W_b = 8 * t_b
U, Up, J = 3.0, 1.8, 0.60
report["scales"] = {
    "W_alpha": W_a, "W_beta": W_b,
    "beta_bond_antibond_split": 2 * tp_b,
    "U_over_W_alpha": U / W_a, "U_over_W_beta": U / W_b,
    "Kanamori_check_Uprime_eq_U_minus_2J": Up - (U - 2 * J),
    "beta_bond_antibond_gap": float(edges["beta-antibonding"][0] - edges["beta-bonding"][1]),
}
print("\n=== correlation scales ===")
for k, v in report["scales"].items():
    print(f"  {k} = {v}")

with open(OUT / "noninteracting_report.json", "w") as f:
    json.dump(report, f, indent=2)
print("\nsaved: bands.png, dos.png, fermi_surfaces.png, noninteracting_report.json")
