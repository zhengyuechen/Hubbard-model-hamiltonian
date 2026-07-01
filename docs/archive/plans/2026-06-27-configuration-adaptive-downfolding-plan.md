# Configuration-Adaptive Downfolding of Cu–O Hamiltonians — Project Plan

> **Status:** Approved to start Phase 0 (2026-06-27). Source idea: `../2026-06-27-source-idea-chat.md`.
> **Goal of this document:** a concrete, staged research program.

## Decisions locked (2026-06-27)

- **Compute:** desktop workstation — Intel Core i7 14700K (28 threads), NVIDIA GeForce RTX 5080 (16 GB video memory), 64 GB system memory. This lifts the laptop ceiling: Cu₂O₇ in the full multi-orbital basis is comfortable, Cu₄O₁₂ in a reduced basis becomes plausible, and the graphics processing unit is available for the later variational-Monte-Carlo / neural-quantum-state solver phase.
- **Basis:** layered. Establish every diagnostic first in the minimal three-band basis (the conservative, referee-proof test), then re-run in the full multi-orbital basis (copper 4s + apical oxygen, optionally a radial-breathing function) as a robustness/amplification check that also connects to the axial-orbital → t′/t → material-dependent maximum critical temperature story.
- **Parameters:** anchor the sweep on the Hybertsen–Schlüter three-band parameter set for copper-oxide (La₂CuO₄); extend with Andersen-style axial parameters only for the multi-orbital channel.

**One-sentence goal:** Prove that the "beyond-Hubbard" operators generated when cuprates are downfolded to one band are the *operator residue* of forcing a charge-configuration-independent local Hilbert space onto a Cu–O many-body wavefunction that actually reorganizes with charge sector — then turn that diagnosis into (Paper 2) a solver whose ansatz is dictated by the minimal operator set, and (Paper 3) a recomputed cuprate superconducting phase diagram.

**Architecture / approach:** Start with exact diagonalization (ED) of small three-band Cu–O clusters. From the exact eigenstates in adjacent charge sectors, construct per-sector optimal one-band orbitals and measure whether a *single fixed* orbital can describe all sectors. Compare a **fixed-basis** downfolding against a **configuration-adaptive (Hubbard-operator)** downfolding under a pre-registered complexity metric. Sweep parameters to map where the fixed one-band picture fails. Only then introduce sparse operator regression ("AI" step 1) and an operator-structured variational solver ("AI" step 2).

**Tech stack (laptop-scale):** Python, NumPy/SciPy sparse linear algebra (Lanczos via `scipy.sparse.linalg.eigsh`), QuSpin *or* a hand-rolled fermionic ED in hole representation. Sparse regression: scikit-learn / custom L0–L1. Solver phase (later): NetKet or a custom VMC. No HPC required for Phases 0–2.

---

## Global Constraints

- **Compute:** desktop workstation (Core i7 14700K, RTX 5080, 64 GB). Phase 0–1 run via sparse Lanczos in fixed particle-number sectors (seconds to minutes); Cu₄O₁₂ and the solver phase may use the full machine including the graphics processing unit.
- **Hole representation** for all copper-oxide exact diagonalization (standard for cuprates; vacuum = filled $d^{10}p^6$).
- **Orbital basis is a modeling choice that must be fixed explicitly and held constant within a study.** Layered, per the locked decision: (a) minimal — copper $d_{x^2-y^2}$ + one σ-oriented oxygen $2p$ orbital per oxygen (reproduces Zhang-Rice physics, headline result); then (b) full multi-orbital — add copper $4s$, apical oxygen, optionally a radial-breathing function (robustness + atomic-radial-relaxation layer).
- **Pre-registered complexity metric** (defined in §"Methodological keystone") is chosen *before* running the fixed-vs-adaptive comparison and is not changed to favor the hypothesis.
- **Every claim is code-adjudicated**, not asserted: a diagnostic is "passed" only when the number is computed and reported, including when it disfavors the hypothesis.
- **Results layout (repo convention):** one folder per run under `results/<YYYY-MM-DD>_<HHMMSS>_<kebab-desc>/`; durable narratives as dated `.md` at project root.
- **No over-claiming.** The grand "change high-Tc" statement is the *aspiration* of Phase 4, contingent on Phases 0–3. Papers 1 lead with the diagnostic + failure map, which stand on their own.

---

## Methodological keystone — the complexity metric (decide first)

The entire fixed-vs-adaptive comparison is **tautological unless the comparison is fair**: a larger local Hilbert space (adaptive) will *always* need fewer correction operators because the complexity has been moved into the basis. We must define, before running anything, a single scalar that counts total model complexity on both sides on equal footing. Proposed:

```
C(model) = (# retained local basis states per site)
         + Σ_operators  𝟙[ |coupling| / t_ref > ε ]
```

with a reference scale `t_ref` (nearest-neighbor effective hopping) and cutoff `ε` (e.g. 0.05). A weighted variant `Σ |coupling|/t_ref` is reported alongside. **The hypothesis is supported only if the adaptive model achieves equal spectral/correlator accuracy at *lower or equal* C** — i.e. it is genuinely more compact, not just relabeled. This metric and `ε` are frozen in Phase 0 and reused unchanged in Phases 1–2.

---

## Prior art to confront head-on (novelty firewall)

These must be cited and explicitly distinguished, or the work reads as repackaging:

- **Hirsch dynamic Hubbard model** — orbital relaxation on double occupancy. This is the closest precedent ("basis changes with occupation"). *Our distinction:* we don't posit a relaxation mechanism; we *measure* the breakdown of a fixed embedding and quantify its operator cost.
- **Jiang–Scalapino–White / Hybertsen–Schlüter three-band → one-band downfolding** — already report large density-assisted hopping. *Our distinction:* we explain *why* those terms appear and *when*, via a controlled fixed-vs-adaptive comparison and a validity map — not "here is one more downfolded parameter set."
- **Occupation/density-dependent Wannier functions; cRPA (Schüler, Wehling, et al.)** — *Our distinction:* charge-sector dependence of the *low-energy quasiparticle orbital itself*, framed as a Hilbert-space-existence question.
- **Zhang–Rice singlet** literature — the physical object whose charge-sector reorganization we are quantifying.
- **2D Hubbard ground-state controversy** (Qin et al. PRX 2020 absence of SC; Xu et al. Science 2024 SC with $t'$) — the backdrop that makes Phase 4 high-stakes and topical.

**Stated novelty (the line the program must earn):** *We recast the cuprate effective-model problem from "what are the Hamiltonian parameters?" to "does a charge-configuration-independent one-band local Hilbert space exist?", give a quantitative diagnostic for its breakdown, map where it breaks, and build a solver structured by exactly the operators that breakdown produces.*

---

## Phase 0 — Falsification test (DO THIS BEFORE COMMITTING)

**Purpose:** Cheaply determine whether the central premise is even true. If the optimal one-band orbital barely changes between charge sectors ($S_{N,N+1}\approx 1$), the framing collapses and we replan. This is the highest-information, lowest-cost step.

**Cluster ladder:** CuO₄ (single Cu, sanity) → **Cu₂O₇ (two Cu, the real target** — smallest cluster where inter-site $X$ and $P$ can appear).

**Deliverables**

1. **Three-band Emery cluster ED** (`m0_cluster.py`):
   - Build Cu–O cluster Hamiltonian in hole representation: $\varepsilon_d, \varepsilon_p$ (charge-transfer $\Delta_{pd}$), $t_{pd}, t_{pp}, U_d, U_p, V_{pd}$.
   - Exact-diagonalize (sparse Lanczos) in charge sectors $N_h = 1, 2, 3$.
   - **Verify:** Cu₂O₇ $N_h=2$ ground state is a Zhang-Rice-singlet-like state (spin-0, dominant $d^9$–$d^9$ + ligand-hole character). Cross-check total energy against a brute-force dense diagonalization on CuO₄.
2. **Per-sector optimal one-band orbital** (`m1_orbital.py`):
   - From $|\Psi_N\rangle$, construct the optimal local one-band creation operator $\tilde c^{(N)\dagger}$ (e.g. via the one-body density matrix / natural-orbital or a Gutzwiller-projected Wannier construction — method chosen and documented).
   - Compute the three diagnostics:
     - **Optimal-basis overlap** $S_{N,N+1} = |\langle \tilde c^{(N)} | \tilde c^{(N+1)}\rangle|^2$
     - **Configuration-adaptation index** $\mathcal{A}_N = 1 - \max_{\tilde c}|\langle\phi^{(N+1)}|\tilde c^\dagger|\phi^{(N)}\rangle|^2$
     - **Fixed-basis projection** $P_N^{\text{fixed}} = \langle\Psi_N|\hat P_{\text{one-band}}^{\text{fixed}}|\Psi_N\rangle$
3. **Phase-0 memo** (`results/.../phase0_findings.md`): the three numbers vs charge sector, the ZRS verification, and a go/no-go recommendation.

**DECISION GATE 0 (go/no-go for the whole program):**
- **GO** if $S_{N,N+1}$ is meaningfully below 1 in the doped sector (e.g. $\lesssim 0.9$) and/or $\mathcal{A}_N$ is non-trivial → premise holds, proceed to Phase 1.
- **NO-GO / REPLAN** if the optimal orbital is essentially charge-independent → the "fixed basis fails" thesis is empirically weak; report honestly and reconsider the angle (e.g. pivot to the failure-map-only paper, or to the atomic radial-relaxation layer).

**Laptop feasibility:** Cu₂O₇ in the σ-only basis = 9 orbitals = 18 spin-orbitals; fixed-sector sparse Lanczos is trivial (seconds). Even the two-p-per-O basis (16 orbitals) is fine per-sector with truncation.

**Risk:** The optimal-orbital construction is non-unique; different definitions could give different $S$. *Mitigation:* report two independent constructions (natural-orbital vs projected-Wannier) and confirm the qualitative conclusion is construction-robust.

---

## Phase 1 — Mechanism + failure map (Paper 1 core)

**Purpose:** Establish the two robust contributions (mechanism proof + validity map) that make Paper 1 stand regardless of whether new terms are found.

**Deliverables**

1. **Fixed-basis downfolding** (`m2_downfold_fixed.py`): project the cluster low-energy spectrum onto a *single fixed* one-band orbital; least-squares fit an effective one-band Hamiltonian $H_{\text{Hub}} + X + V + P + \dots$ to the exact spectrum/correlators. Report fitted couplings and residual error.
2. **Adaptive-basis downfolding** (`m3_downfold_adaptive.py`): allow charge-sector-dependent local states $|a_i\rangle$; represent with Hubbard operators $X_i^{ab}=|a_i\rangle\langle b_i|$; fit $H_{\text{adaptive}}=\sum_{i,a}E_a X_i^{aa} + \sum_{\langle ij\rangle}T_{ij}^{ab,cd}X_i^{ab}X_j^{cd}$.
3. **Fair comparison** under the frozen complexity metric $C$ (§keystone). **Contribution-1 claim is earned iff** $|X|,|P|,|V|$ shrink in the adaptive representation *and* $C_{\text{adaptive}} \le C_{\text{fixed}}$ at equal accuracy.
4. **Failure map** (`m4_sweep.py`): sweep $(\Delta_{pd}, t_{pd}, t_{pp}, U_d, U_p, V_{pd}, \text{doping})$; for each point output $P_N^{\text{fixed}}, \mathcal{A}_N, |X|/t, |P|/t, |V|/t`. Classify into three regimes:

   | Regime | Signature | Usable model |
   |---|---|---|
   | Hubbard-valid | high $P^{\text{fixed}}$, small extra terms | standard Hubbard / $t$–$J$ |
   | Extended-Hubbard | one-band OK, $X,V,P$ non-negligible | extended one-band |
   | Adaptive-Hilbert-space | $P^{\text{fixed}}$ drops | configuration-adaptive |

5. **Paper 1 draft skeleton** with figures: diagnostics-vs-sector, fixed-vs-adaptive term magnitudes, the regime map.

**DECISION GATE 1:** Does the adaptive representation win on the frozen metric? If yes → Paper 1 contributions 1+2 are real. If the win is marginal/ambiguous → tighten the metric definition or scope Paper 1 to the failure map alone.

**Laptop feasibility:** Parameter sweep = many independent small EDs; embarrassingly parallel across cores; hours not days.

---

## Phase 2 — Minimal operator set / new-term hunt (Paper 1 stretch → bridge to Paper 2)

**Purpose:** Demystify "AI discovery" into a concrete method and test whether genuinely new operators appear in a larger cluster.

**Method (this is the "AI"):** **Sparse Hamiltonian regression.** Build a dictionary of candidate operators (Hubbard $t,U$; $X$ density-assisted hopping; $V$; $P$ pair hopping; three-site; ring/plaquette; bridge-oxygen-conditioned hopping; ligand-hole-dependent exchange $J_{\text{eff}}=J_0+J_L n_L+\dots$; spin-conditioned hopping $t_s(\mathbf S_i\!\cdot\!\mathbf S_j)c^\dagger c$). Fit the exact Cu₄O₁₂ (or 2×2 CuO₂) low-energy spectrum/correlators with **L0/L1 sparsity** (SINDy-style) to recover the *minimal* operator set at target accuracy.

**Deliverables**

1. `m5_operator_dictionary.py` — candidate operator library.
2. `m6_sparse_fit.py` — sparse regression with cross-validated sparsity vs accuracy (Pareto front).
3. **Minimal-set report:** which operators survive, their magnitudes, whether anything beyond the known $X,V,P$ set is required.

**DECISION GATE 2:** A genuinely new, non-negligible operator → Paper 1 becomes the strong version and Paper 2 has a concrete target. Only known terms → Paper 1 stays the (still solid) diagnostic paper; Paper 2 targets the known minimal set.

**Laptop feasibility risk:** Cu₄O₁₂ in full two-p basis is at the edge of laptop ED. *Mitigation:* start σ-only and/or restricted hole number; if it exceeds laptop memory, this is the natural HPC handoff point — flag to PI rather than silently truncating.

---

## Phase 3 — Operator-adaptive solver (Paper 2)

**Purpose:** Solve the discovered minimal Hamiltonian with an ansatz *structured by its operators* — the conceptual payoff.

**Core principle:** each surviving non-Hubbard operator dictates a wavefunction correlator:

| Discovered term | Ansatz structure |
|---|---|
| density-assisted hopping $X$ | occupancy-conditioned backflow |
| pair hopping $P$ | explicit pair-motion correlator |
| nearest-neighbor $V$ | charge Jastrow |
| spin-dependent hopping | spin-charge backflow |
| ligand/plaquette term | configuration-conditioned / plaquette correlator |

**Method:** operator-adaptive variational Monte Carlo / neural quantum state, $|\Psi\rangle = e^{-\sum_a \theta_a O_a}|\Psi_0\rangle$ with $O_a$ = the minimal operators from Phase 2 (NetKet or custom VMC).

**Deliverables:** ansatz builder keyed to the operator set; benchmark vs ED/DMRG on Phase-0/1 clusters; demonstration that operator-structured ansatz beats a generic one at equal parameter count.

**Note:** Phase 3 likely needs more than a laptop for larger lattices — explicit HPC decision point. Small-cluster benchmarks remain laptop-feasible.

---

## Phase 4 — Cuprate SC phase diagram (Paper 3, aspirational)

**Purpose:** The "change how the community studies high-Tc" claim. Use the Phase-3 solver to recompute the superconducting / stripe / charge-order phase diagram with the minimal beyond-Hubbard terms switched on vs off, and test whether the additional terms are *decisive* in the SC regime.

**This is explicitly high-variance and HPC-scale.** Treated as the program's aspiration, gated on Phases 1–3 landing. Not scoped in detail here.

---

## Risk register

| Risk | Severity | Mitigation |
|---|---|---|
| Premise false: orbital ~charge-independent | Fatal | Phase 0 gate detects cheaply; two orbital constructions |
| Comparison tautological | High | Frozen complexity metric `C` decided before fitting |
| "We already knew this" rejection | High | Lead with diagnostic+map; explicit prior-art firewall |
| Optimal-orbital non-uniqueness | Medium | Report construction-robustness |
| Cu₄O₁₂ exceeds laptop | Medium | σ-only basis; flag HPC handoff, don't silently truncate |
| Phase 4 SC claim doesn't hold | Medium (it's aspirational) | Papers 1–2 stand alone |

---

## Open questions

- **Q1 — Orbital basis.** RESOLVED: layered (minimal three-band → full multi-orbital). See Decisions locked.
- **Q2 — Parameter set.** RESOLVED: Hybertsen–Schlüter (La₂CuO₄). *Action:* confirm the exact numeric table before the parameter sweep (Phase 1); Phase 0 uses widely-cited values, documented and flagged in the config.
- **Q3 — Optimal one-band orbital definition.** OPEN: natural-orbital (one-body reduced density matrix) vs Gutzwiller-projected-Wannier construction for $\tilde c^{(N)}$. Plan: report both; pick the headline after seeing Phase 0 robustness.
- **Q4 — Cluster target.** Working assumption: CuO₄ for sanity, Cu₂O₇ as the Paper-1 headline (smallest cluster where inter-site $X$/$P$ appear). Revisit if Cu₂O₇ diagnostics are ambiguous.
- **Q5 — Tooling.** RESOLVED: hand-rolled fermionic exact diagonalization in NumPy/SciPy for transparency; revisit a library (QuSpin) only if cluster size forces it.
- **Q6 — Compute location.** OPEN: confirm whether this session reaches the RTX 5080, and where heavy (Phase 2+) compute runs.

---

## Recommended immediate next action

Answer Q1–Q5, then I build **Phase 0 only** (the falsification test) and report the three diagnostics + the go/no-go memo. That is the smallest step that tells us whether the entire program is worth pursuing — and it's a few days of laptop work, not a commitment to the full 3-paper arc.
