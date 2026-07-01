# Neural quantum states (NQS) at scale for cuprate / Hubbard physics — literature review

**Date 2026-06-29.** Scope: can NQS serve as a finite-size **firewall** for this project — testing whether a
one-band downfold of a Cu-O cluster survives the thermodynamic limit, ideally by comparing a three-band
(Emery) model to its one-band reduction on a large lattice? Time-weighted to 2023–2025.

**Provenance.** Produced by the `deep-research` harness (5 search angles → 17 primary sources fetched → 82
claims extracted → 25 adversarially verified by 3-vote panels). The harness's final *synthesis* stage emitted
a placeholder stub, so this report was reconstructed from the **22 claims that each survived 3-vote
verification** against primary sources (verbatim quotes checked). Split-vote / contested items are flagged.

## Bottom line

- **Large single-band Cu lattices: solved, and impressively.** NQS now reaches **16×16 (256 sites)** single-band
  2D Hubbard and extracts real cuprate physics (stripes matching experiment), competitive with or beating
  DMRG/AFQMC. *(high confidence)*
- **Large Cu-O clusters with explicit oxygen (three-band/Emery): nobody has done it with NQS.** Both flagship
  2025 NQS Hubbard papers are strictly single-band and explicitly defer multi-band/oxygen to future work. *(high)*
- **Reliability:** the doped 2D Hubbard model is a *hard* regime for **all** variational methods (best-of-all V-score
  ~10⁻², i.e. 1–2 digit energy accuracy). NQS is competitive-to-leading among them but not categorically better. *(high)*
- **Implication for the firewall:** the Role-1 three-band-vs-one-band-at-scale test would be **genuinely novel
  (no template)** but **delicate** — it would compare two ~1–2-digit-accurate numbers, so ansatz error could swamp
  the signal. A validation ladder (calibrate NQS against the project's *exact* ED on small Cu-O clusters first) is
  mandatory, not optional.

## 1. Largest single-band 2D Hubbard solved by NQS

- **[arXiv:2507.02644](https://arxiv.org/abs/2507.02644)** — "Solving the Hubbard model with Neural Quantum States"
  (Gu, Li, Qin, Lv et al., Jul 2025). Transformer/self-attention NQS + backflow orbitals + new optimizer **MARCH**.
  **16×16 = 256 sites**, U/t=8, doping δ=1/8, both open & periodic BC — the **largest 2D Hubbard by NQS to date**
  (prior NQS records: HFDS ≤8×8 (Robledo Moreno et al.); neural backflow ≤12×8 (Luo et al.)). *(3-0)*
  - Benchmarks: 16×4 PBC E=−0.76298 vs HFDS −0.753(2); **16×8 cylinder (t′=−0.2) E=−0.72791, lower than DMRG's
    −0.72747 at bond dimension m=40,000**; expressivity ≈ fermionic PEPS D=10 but more compute-efficient. *(3-0)*
- **[arXiv:2507.10705](https://arxiv.org/abs/2507.10705)** — neural-network-augmented Pfaffian (**HFPS**) (Chen,
  Georges, Roth et al., Jul 2025). State-of-the-art accuracy to **8×8 (64 sites)**; scaling tricks (O(N⁵)→O(N³) per
  VMC step) demonstrated on a **400-site forward pass (~10³ speedup, A6000 GPU)** — *400 sites is a compute-scaling
  demo, not a physics result; physical results stop at 8×8*. *(3-0)*

## 2. Cuprate physics extracted at scale

- Stripes ([arXiv:2507.02644](https://arxiv.org/abs/2507.02644), 3-0): **filled stripe (λ=8)** in the pure model;
  **half-filled stripe (λ=4) at t′=−0.2 matching cuprate experiments**; argues the **horizontal** stripe is favored
  — a question cylinder-DMRG couldn't settle (periodic BC removes the cylinder bias). *Single-paper, mid-2025,
  not yet independently reproduced.*
- HFPS ([arXiv:2507.10705](https://arxiv.org/abs/2507.10705), 3-0): ~10⁻⁴ relative energy error on 8×8 (attractive
  U=−8, n=7/8) matching the AFQMC benchmark's own uncertainty, beating fPEPS(D=16)/Transformer-NNBF/PP+RBM/HFDS
  (~10⁻³); studies s- and d-wave pairing.
  - *Contested (1-2 vote):* a specific "6×6 stripe with competing CDW/SDW orders" framing — not asserted here.

## 3. The multi-band / three-band (Emery) gap — the project's crux

- **No NQS paper treats a three-band/Emery Cu-O model.** Both flagship 2025 papers are strictly single-band and
  list multi-band/oxygen as **future work** — [arXiv:2507.10705](https://arxiv.org/abs/2507.10705)'s Outlook:
  *"HFPS could be used to study multi-band/multiorbital models … more accurate descriptions of cuprates by including
  the oxygen orbitals."* *(3-0)*
- The closest NQS-multi-orbital effort, **[arXiv:2509.12431](https://arxiv.org/abs/2509.12431)** (NQS impurity solver
  for ghost-Gutzwiller embedding, Sep 2025), solves only the **single-orbital** Anderson lattice with a tiny **B=3
  ghost bath (8 spin-orbitals, 256 states — within ED reach)**, benchmarked against ED; multi-orbital is a stated
  future goal. *(3-0)*
- *Contested (1-2):* the V-score dataset reportedly includes three-band Cu-O Hamiltonians solved with **DMRG/FTPS,
  not NQS**, with simulability degrading as bands increase — plausible but not confirmed.

→ A three-band-vs-one-band NQS firewall would be **first-of-its-kind**: an opportunity, but no recipe exists and
the field's own benchmark warns multi-band is harder.

## 4. Reliability — where NQS stands

- **V-score benchmark** ([arXiv:2302.04919](https://arxiv.org/abs/2302.04919), *Science* 2024; 33-author
  consortium incl. Carleo, White, S. Zhang): the **best variational result across ALL methods** on 2D Hubbard reaches
  only **V-score ~10⁻²** (≈1–2 digit energy accuracy) — comparable to frustrated spin models (kagome, pyrochlore),
  far worse than unfrustrated (<10⁻⁴) or 1D (<10⁻⁸). NQS is one of four families benchmarked head-to-head (PMAs,
  NQS, TNs, PQCs). *(core 3-0; the "NQS-specifically worst" gloss was only 2-1 → not asserted)*
- **Pre-NQS reference standard:** the 2015 multi-method face-off ([PRX 5, 041041](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.5.041041)
  — AFQMC, DiagMC, DMET, DMRG, DCA, FN-DMC, …); NQS postdate it (introduced 2017) and later NQS papers benchmark
  against it. *(3-0)*
- **Expressivity limit** ([arXiv:2411.04527](https://arxiv.org/abs/2411.04527), PRR 2025): the HFDS/neural-backflow
  family works efficiently only *near regions where a conventional method already works*; for genuinely
  strongly-correlated states (high 1-RDM entropy) error stays high and **adding network depth gives "only very minor
  improvements."** Shown on small fully-connected/SYK models (NS=6–20), not 2D lattices — a structural caution, not a
  2D-Hubbard verdict. *(3-0)*

## 5. Practical

NetKet/jax is the standard stack (none installed in the lab envs as of this date). Frontier runs are GPU-scale
(A6000-class). The live research front is **optimizers** (MARCH vs SR / Min-SR / SPRING). Named failure modes: the
optimization landscape, fermion sign structure, and the expressivity ceiling above.

## Sources (primary)

| arXiv / ref | What it establishes | Single- or multi-band |
|---|---|---|
| [2507.02644](https://arxiv.org/abs/2507.02644) | Transformer+MARCH NQS, 16×16 (largest), stripes, beats DMRG m=40k on a cylinder | single-band |
| [2507.10705](https://arxiv.org/abs/2507.10705) | HFPS Pfaffian, 8×8 @10⁻⁴, O(N³) scaling, 400-site forward-pass demo; multi-band = future | single-band |
| [2302.04919](https://arxiv.org/abs/2302.04919) | V-score benchmark (*Science* 2024); 2D Hubbard ~10⁻², hard regime for all methods | cross-method |
| [2509.12431](https://arxiv.org/abs/2509.12431) | NQS impurity solver in ghost-Gutzwiller; single-orbital, B=3 bath, ED-benchmarked | single-orbital |
| [2411.04527](https://arxiv.org/abs/2411.04527) | HFDS expressivity limits; depth gives minor gains; works near conventionally-solvable regions | toy fermion models |
| [PRX 5,041041](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.5.041041) | 2015 multi-method 2D Hubbard face-off (pre-NQS reference standard) | single-band |

Companion: the methods-landscape positioning (exactness vs scale) and the role analysis are in the session
discussion that motivated this review; the project-side conclusion (NQS as a verification firewall, not a discovery
engine) is recorded with the [Gate-0 findings](2026-06-29-direction2-gate0-findings.md).
