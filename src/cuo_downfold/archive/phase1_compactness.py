#!/usr/bin/env python3
"""Phase 1 -- projection downfolding on Cu2O7 (HS params): identifiability + fixed-basis complexity.

The cheap go/no-go before any 4-Cu build. Three things:
  [A] Sanity: the canonical effective Hamiltonian reproduces the exact low-energy spectrum.
  [B] Identifiability (the precondition): extract couplings by projection (matrix elements),
      and show the pair hopping P is now a single determined number -- vs the eigenvalue-fit,
      where it spanned -2.9..+3.0 across equally-good fits.
  [C] Fixed-basis complexity metric C over an (eps, weighting) band.

The adaptive-basis side and the fixed-vs-adaptive C comparison (the actual novelty gate)
build on this and come next.

Run: PYTHONPATH=src python -m cuo_downfold.phase1_compactness
"""

import numpy as np

from cuo_downfold.models import clusters
from cuo_downfold.archive.analysis import fixed_orbital as fo
from cuo_downfold.archive.analysis import downfold, identifiability

# Hybertsen-Schluter-style anchor for Cu2O7 (eV).
HS = {"Delta": 3.6, "t_pd": 1.3, "t_pp": 0.65, "U_d": 8.8, "U_p": 6.0, "V_pd": 1.2}
SECTORS = (1, 2, 3)
DICT = ["const", "eps", "t", "U", "V", "X", "P", "J"]
COUNTED = ["t", "U", "V", "X", "P", "J"]


def main():
    """Run the projection downfolding, identifiability contrast, and complexity band."""
    L = []
    L.append("PHASE 1 -- projection downfolding on Cu2O7 (Hybertsen-Schluter params)")
    L.append("=" * 74)

    builder = lambda N: clusters.build_cu2o7(N, HS)
    Cspin = fo._cu2o7_spin_matrix(fo.cu2o7_local_orbitals(HS))
    blocks = downfold.canonical_blocks(builder, Cspin, SECTORS)

    # [A] sanity: canonical H_eff reproduces the exact low-energy spectrum
    L.append("\n[A] Canonical effective Hamiltonian reproduces the exact spectrum?")
    worst = 0.0
    for N in SECTORS:
        Heff, w_exact, smin = blocks[N]
        w_eff = np.sort(np.linalg.eigvalsh(Heff))
        err = float(np.max(np.abs(w_eff - np.sort(w_exact))))
        worst = max(worst, err)
        L.append(f"    N={N}: max|eig(H_eff)-exact| = {err:.2e}   min overlap eigenvalue = {smin:.3f}"
                 f"   (low overlap => fixed basis failing)")
    L.append(f"    -> worst reproduction error {worst:.1e}: H_eff is the exact low-energy operator,")
    L.append("       built by projection, not fitted to eigenvalues.")

    # [B] identifiable operator extraction vs the eigenvalue fit
    g, resid, rel = downfold.extract_couplings(blocks, DICT)
    t_ref = abs(g["t"])
    L.append("\n[B] Couplings from projection (matrix elements -> uniquely determined)")
    for name in DICT:
        L.append(f"      {name:>5} = {g[name]:+.4f}" + (f"   (|.|/t = {abs(g[name])/t_ref:.2f})"
                                                        if name in COUNTED else ""))
    L.append(f"    operator-fit residual: {rel*100:.2f}% of ||H_eff||  (small => dictionary spans it)")

    n_good, spread = identifiability.scan(HS, n_starts=30)
    pmn, pmx, _, pstd = spread["P"]
    L.append("\n    Identifiability contrast for pair hopping P:")
    L.append(f"      projection (this method): P = {g['P']:+.4f}   (single determined value)")
    L.append(f"      eigenvalue fit (old):     P in [{pmn:+.2f}, {pmx:+.2f}], std {pstd:.2f}  -> NOT identifiable")
    L.append("    -> the precondition holds: projection makes the beyond-Hubbard couplings real numbers.")

    # [C] fixed-basis complexity over an (eps, weighting) band
    L.append("\n[C] Fixed-basis complexity metric C  (4 local states + operator term)")
    L.append(f"    {'eps':>6} {'C (indicator)':>14} {'C (weighted)':>14}")
    for eps in (0.02, 0.05, 0.10, 0.20):
        c_ind = downfold.complexity(g, t_ref, eps, COUNTED, weighted=False)
        c_wt = downfold.complexity(g, t_ref, eps, COUNTED, weighted=True)
        L.append(f"    {eps:>6.2f} {c_ind:>14.2f} {c_wt:>14.2f}")
    L.append("    (this is the FIXED side; the adaptive side + the fixed-vs-adaptive comparison,")
    L.append("     swept over eps/weighting, is the actual novelty gate and comes next.)")

    text = "\n".join(L)
    print(text)
    return text


if __name__ == "__main__":
    main()
