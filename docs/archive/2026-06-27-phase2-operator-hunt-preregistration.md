# Phase 2 — Pre-registration of the operator hunt on Cu₄O₁₂ (v4)

> **v4 update (match at the CT boundary, not the internal gap; test filling-dependence).** The v3
> sub-manifold was cut at the *first spectral gap* (lowest 16 at N=4) — but that is an **internal
> one-band gap**, not the one-band/CT boundary (the zero-retention CT states are at positions 61–69).
> States 17–60 are one-band-like and usable; cutting at 16 needlessly discards ~44 states and guts the
> null's determining power. **Fix:** match the **full retained block up to the CT boundary**
> (retention > 0.5: ~60 at N=4 with min-eig(M)=0.62; 32 at N=5, already at its CT boundary), with
> `min-eig(M)` re-verified there. **Robustness cross-check:** also extract from the gap-separated 16 at
> N=4 and require the big couplings (t, U, V) to **agree across the 16- and 60-state manifolds** —
> operators stable across manifold size are trustworthy; the larger set then legitimately determines
> the higher-order operators the 16-state weak-null could not see. **Filling-dependence (the founding
> test):** report couplings **per sector (N=3,4,5)** and check agreement — a coupling that is robustly
> filling-dependent (e.g. `V_eff(N=4) ≠ V_eff(N=5)`, surviving the 16-vs-60 cross-check) is the
> **configuration-adaptive signal the whole program started from**, not a truncation artifact, and is
> flagged loudly rather than averaged away.


> **v3 update (gates run; sub-manifold required).** Gate R1 passed (one-band holds the GS). The
> many-body conditioning gate found **min-eig(M) ≈ 0 (singular)** on the *full* C(8,N) sector — the
> lowest-C(8,N) exact states include zero-retention charge-transfer states, so the full-sector
> downfold is ill-posed (see `phase2-conditioning-findings`). A sub-manifold check then showed the CT
> states sit **above** a clean spectral gap, so the **well-retained contiguous low-energy block**
> (lowest 16 at N=4, min-eig(M)=0.985; lowest 32 at N=5, min-eig(M)=0.618) is well-conditioned
> (`phase2-submanifold-findings`). **Therefore the decomposition runs on that sub-manifold**, with two
> pre-commitments: (i) **re-run gate-2(a) (independence) on the sub-manifold** — it is smaller than the
> one-band sector, so the decomposition is *underdetermined* and some operators independent on the full
> sector become unidentifiable; a survivor counts only if identifiable *there*. (ii) **A NULL is
> weakened:** it means "no novel operator *among those this sub-manifold can determine*," not "no novel
> operator" — the higher-order/conditioned operators most likely to be novel are exactly the ones a
> small manifold is least able to see, so a sub-manifold NULL **cannot rule them out**.
>
> **Live hypothesis to hold going in:** the Phase-2 answer may be a *quantified one-band-limitation
> statement* — the one-band operator content of the cuprate plaquette is only weakly determinable
> because charge-transfer states crowd the low-energy window — rather than a new operator. A
> weak/underdetermined verdict is then the finding, reported, not chased as a failure.

> **STATUS: FROZEN BEFORE RUNNING (v2).** v2 closes the two boundary holes a review found: (1) the
> residual was conflated — now **R1** (exact-spectrum vs one-band model space) is the *plaquette
> trigger*, while **R2** (named-vs-complete dictionary) is a *candidate-operator* signal that gets
> named, never discarded; (2) `V_known` is now treated as the **exhaustive** known vocabulary (padded
> with bond-charge, pair-hop, correlated-NNN, 3-site), and any survivor gets an explicit **literature
> check** (gate 3) before "discovery." Dictionary, gates, scales, and the decision/null are fixed here
> before the run. Reuses the machinery frozen in the compactness pre-registration
> ([phase1-compactness-preregistration](2026-06-27-phase1-compactness-preregistration.md)):
> projection (canonical/Löwdin) downfolding, the bare-scale `t_ref`, and the Frobenius extraction.

## Why this, not a plaquette-unit rebuild

The compactness question is **answered**: the per-site one-band picture loses, and the doped carrier
is an oxygen-dominated, plaquette-delocalized object (Cu₂O₇ + Cu₄O₁₂ runs). Re-running compactness
with a plaquette *unit* would mostly restate Zhang–Rice ("the plaquette ZRS singlet is the right local
object" *is* the t–J reduction) — high effort, likely-known result. The thing that actually
distinguishes this program from textbook is the **operator content** of the downfolded model, and
**Cu₄O₁₂ is the first cluster where 3-site / ring / plaquette / conditioned operators can even
exist.** This hunt is the only direct test of novelty, and it is the prerequisite for Phase 3 (the
solver ansatz is structured by the discovered operators — you cannot build it before discovering
them). The plaquette-unit build is justified **only if** the hunt surfaces an operator worth
structuring an ansatz around.

## Target and projection

- **Cluster:** Cu₄O₁₂ at the Hybertsen–Schlüter parameters; low-energy exact states around the parent
  (sectors N = 3, 4, 5), sparse Lanczos.
- **Downfold target:** the **4-site one-band** model (4 Cu, one ZR Wannier orbital each — the
  established `cu2o7`-style ZR construction generalized to the four coppers), via canonical/Löwdin
  projection. Couplings are matrix elements of `H_eff`, never eigenvalue fits.
- **Two distinct residuals — do not conflate them (v2 fix).**
  - **R1 (one-band adequacy, the plaquette trigger):** the retained weight of the *exact* Cu₄O₁₂
    low-energy states in the 4-site one-band model space, `R1 = 1 − Σ_active |⟨active|Ψ_exact⟩|²`,
    reported for the parent and doped ground states. **Pre-committed threshold:** retained ≥ 0.5
    (R1 ≤ 0.5) to proceed; retained < 0.5 ⇒ the one-band space genuinely cannot hold the
    plaquette-delocalized carrier ⇒ **"one-band inadequate → plaquette unit"**, recorded as the result
    (and the trigger to build the plaquette construction). R1 is about the *model space*, computed
    *before* any operator decomposition.
  - **R2 (named-vs-complete, a candidate-operator signal, NOT inadequacy):** once inside the one-band
    space, `H_eff` is decomposed in the **complete** symmetry-adapted basis (so the complete-basis
    residual is ≡ 0 by construction). Weight carried by symmetry-allowed operators that are *not in the
    named list* is **named and reported as a candidate operator** — never routed to "plaquette" and
    never discarded. (A non-zero "named residual" means *you under-named the dictionary*, not that the
    one-band failed.)

## Dictionary (complete, symmetry-adapted), enumerated

Couplings extracted by Frobenius (Hilbert–Schmidt) projection of `H_eff` onto a **complete**
symmetry-adapted basis of Hermitian, N- and Sz-conserving operators on the 4-site one-band Fock
space, invariant under the cluster point group (C4v) × spin SU(2). Named identification:

- **Known `V_known` — treated as the EXHAUSTIVE known vocabulary (v2 fix).** const, ε (site energy),
  `t` (NN ring hop), `t'` (diagonal/NNN hop), `U` (on-site), `V` (NN repulsion), `V'` (diagonal
  repulsion), `J` (NN exchange), `J'` (diagonal exchange), `P` (NN pair hopping), `P'` (diagonal pair
  hopping), `X` (NN density-assisted hop), **bond-charge interaction**, **correlated NNN/diagonal
  hop**, and standard **3-site** correlated hop (both NN and bent geometries). This list IS the plan's
  "novelty firewall" — a survivor is "novel" only if it is *outside this exhaustive list*, so the list
  is padded with every standard extended-Hubbard / correlated-hopping term before the run.
- **Candidate-novel `V_novel`** (now possible on a 4-site loop): 4-site **ring exchange**, **plaquette
  pair-hopping** (cyclic correlated pair motion), **spin-conditioned hopping** `(S_i·S_j) c†c`, and
  occupancy/pair-conditioned correlated hopping not reducible to the above.

The named basis is checked for completeness on the model space (gate 2); any symmetry-allowed weight
it misses is itself decomposed and named (R2 above), not discarded.

## Scales and gates (run FIRST, before reading any "discovery")

- **`t_ref`:** bare (U=0) NN downfolded hopping (primary); interacting `t` (robustness); flip ⇒ marginal.
- **Gate 1 — identifiability.** Couplings are projection matrix elements (a single determined value
  each), not a spectral fit — the fix already validated (pair hopping P went from −3.6…+3.8 to a
  single number). Re-confirmed here.
- **Gate 2 — independence + completeness (interior checks only).** Build every dictionary operator on
  the model space; require (a) **linear independence** — a survivor that is a redundant linear
  combination of `V_known` is rejected, so it cannot be a relabeling of V; (b) **completeness of the
  named basis** — if `‖H_eff − P_named(H_eff)‖_F > ε_min·t_ref` (`ε_min = 0.02`), the named list is
  *incomplete*: decompose that remainder in the complete basis and **name it** (it is R2 — a candidate
  operator), do **not** call it inadequacy. (One-band inadequacy is R1, gate'd separately on the
  *model space*, not here.)
- **Gate 3 — literature check on any survivor (the dictionary boundary, v2 fix).** Gate 2(a) only
  proves a survivor is independent of *this run's* `V_known`; it cannot know if the survivor is a known
  term I forgot to list. So: any operator that clears gates 1–2 and lies outside `V_known` is
  **"unexplained by V_known," not "unprecedented"** — it gets an explicit literature check against the
  firewall before the word "discovery" is used.

## Decision rule (pre-committed) and null

Minimal set = operators with `|g|/t_ref > ε` (swept `ε ∈ {0.02,0.05,0.10,0.20}`) that survive both
gates. Verdict must be stable across `ε` and both `t_ref`.

- **NULL — "extended-Hubbard confirmed" (valuable):** the minimal set ⊆ `V_known`. This is *not* a
  failure — it is the trustworthy, identifiable input Hamiltonian for the Phase-3 solver, and a clean
  statement that the cuprate plaquette needs no operator beyond the known extended-Hubbard / t–J / 3-site
  vocabulary.
- **REAL RESULT:** a non-negligible survivor **outside `V_known`** that passes gate-1 (identifiable)
  and gate-2(a) (independent — not a relabeling). Report it as the candidate novel operator, with its
  magnitude, symmetry character, and parameter trend (as far as one point allows).
- **MARGINAL → caution:** verdict flips with `ε` or `t_ref`; the survivor's magnitude is comparable to
  the completeness residual; or the one-band projection residual is so large that the operator set is
  unreliable (⇒ the plaquette-unit construction is the indicated next step).

## Caveats (kept with the result)

- Finite cluster (one plaquette), one parameter point, `t_pp = 0`.
- The per-Cu ZR one-band orbital is imperfect for a plaquette-delocalized carrier — the projection
  residual quantifies this and is reported, not hidden.
- A NULL here bounds novelty *for this cluster/parameters*, not the lattice; lattice claims need Phase 3.

**Status: ready to run once.** Inviting the focused pass on the **dictionary completeness** (is any
symmetry-allowed operator missing?) and the **two gates** — the parts where a spurious "discovery"
would hide.
