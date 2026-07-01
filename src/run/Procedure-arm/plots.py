"""Figures for the two-orbital bilayer Hubbard analysis.

(1) Band structure along Gamma-X-M-Gamma, colored by beta-orbital character.
(2) Density of states with the narrow-band peak.
(3) Hybridization demo: the flat beta band acquires an avoided crossing / heavy
    dispersion once interlayer alpha-beta hopping is switched on (singular pert.).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from model import band_structure, bz_eigs, dos, P

fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))

# ---- (1) band structure, colored by beta character ----
xs, E, orb, ticks = band_structure(t_ab=0.0, t_ab_perp=0.0)
for b in range(4):
    pts = np.array([xs, E[:, b]]).T.reshape(-1, 1, 2)
    segs = np.concatenate([pts[:-1], pts[1:]], axis=1)
    lc = LineCollection(segs, cmap="coolwarm", norm=plt.Normalize(0, 1))
    lc.set_array(orb[:, b])
    lc.set_linewidth(2.4)
    ax[0].add_collection(lc)
EF = -0.1
ax[0].axhline(EF, color="k", ls="--", lw=1, alpha=0.7)
ax[0].text(xs[-1]*0.62, EF+0.06, "E_F (n≈2.8, β half-filled)", fontsize=8)
for t in ticks:
    ax[0].axvline(t, color="gray", lw=0.5, alpha=0.5)
ax[0].set_xticks(ticks)
ax[0].set_xticklabels(["Γ", "X", "M", "Γ"])
ax[0].set_xlim(xs[0], xs[-1])
ax[0].set_ylim(-2.3, 1.7)
ax[0].set_ylabel("E (eV)")
ax[0].set_title("Bands (red=β character, blue=α)\nnarrow β-bonding flat band inside wide α bands")
cb = fig.colorbar(lc, ax=ax[0], fraction=0.046, pad=0.04)
cb.set_label("β weight")

# ---- (2) DOS ----
eigs, bchar = bz_eigs(nk=300)
Eg, dg = dos(eigs, sigma=0.02)
# orbital-resolved (beta) DOS
flat_e = eigs.ravel(); flat_b = bchar.ravel()
Eb = np.linspace(-2.3, 1.7, 600); db = np.zeros_like(Eb)
for e0, bw in zip(flat_e, flat_b):
    db += bw*np.exp(-0.5*((Eb-e0)/0.02)**2)
db *= 1.0/(0.02*np.sqrt(2*np.pi))/eigs.shape[0]*2.0
ax[1].plot(Eg, dg, "k", lw=1.6, label="total")
ax[1].fill_between(Eb, 0, db, color="crimson", alpha=0.35, label="β")
ax[1].axvline(EF, color="k", ls="--", lw=1)
ax[1].set_xlim(-2.3, 1.7)
ax[1].set_ylim(0, None)
ax[1].set_xlabel("E (eV)"); ax[1].set_ylabel("DOS (states/eV/cell)")
ax[1].set_title("DOS: sharp narrow-band peak (β) at E_F")
ax[1].legend()

# ---- (3) hybridization demo ----
for tab, col, lab in [(0.0, "0.6", "t⊥_αβ=0 (base, decoupled)"),
                      (0.15, "crimson", "t⊥_αβ=0.15 (hybridized)")]:
    xs2, E2, orb2, ticks2 = band_structure(t_ab=0.0, t_ab_perp=tab)
    for b in range(4):
        ax[2].plot(xs2, E2[:, b], color=col, lw=1.6,
                   label=lab if b == 0 else None)
ax[2].axhline(EF, color="k", ls="--", lw=1)
for t in ticks2:
    ax[2].axvline(t, color="gray", lw=0.5, alpha=0.4)
ax[2].set_xticks(ticks2); ax[2].set_xticklabels(["Γ", "X", "M", "Γ"])
ax[2].set_xlim(xs2[0], xs2[-1]); ax[2].set_ylim(-2.3, 1.7)
ax[2].set_ylabel("E (eV)")
ax[2].set_title("Hybridization opens avoided crossings\n(flat band ↔ heavy quasiparticles)")
ax[2].legend(loc="upper right", fontsize=8)

plt.tight_layout()
plt.savefig("bands_dos_hybridization.png", dpi=140)
print("saved bands_dos_hybridization.png")
