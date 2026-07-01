# Pre-registration — Gate 0: the dark-mediated dynamical d-wave pairing vertex on Cu₄O₁₂

> **RUN 2026-06-29 → verdict: structurally VACUOUS null on Cu₄O₁₂ (not a positive, not a clean dynamical null).**
> The "dark" states carry ~zero one-band weight (≈10⁻²⁴), so `W(z)` and hence the pair vertex `M(z)` are
> machine-zero by construction; the doped d-wave pair state is additionally (reference-robustly) annihilated by
> C₄ symmetry. Does not license Stage 1–2. See findings:
> [2026-06-29-direction2-gate0-findings](../2026-06-29-direction2-gate0-findings.md).

> **Status: FROZEN v5 (2026-06-28) — pairing metric corrected to the GS-weighted direct sandwich (v5 amendment below); seam #1 confirmed; seams #2 and #3
> carried into the implementation plan as build-time decisions.** The cheap, in-hand go/no-go that must run
> *before* either parking the dynamical/dark-states route ("Direction 2") or committing to any
> large-method (DCA/DMET) pipeline. Reuses the existing Cu₄O₁₂ ED and the Direction-1 machinery; the
> only new code is the dark-block dynamical downfold (z-restored `embedded_block`), its pair-channel
> diagonalization, and a decomposition-calibration toy.

> **v2 changelog (review round 1 — adversarial, two passes):**
> - **F1 (decisive) — wrong object class.** v1's primary object was the d-wave pair *susceptibility*
>   difference `Δχ_d(z)`. A susceptibility has **non-negative residues** `|⟨n|Δ_d†|GS⟩|²`, so its
>   intermediate-state decomposition is **sign-frozen** — it cannot host an "attraction" question
>   (attraction lives in the interaction, not the correlation function). Same class as Direction-1's
>   density-vs-coherence red herring. **Object → the dark-block dynamical pairing vertex** (the
>   z-restored `−|w⟩⟨w|/G`), which the harness already owns at z=0.
> - **F1-deeper (decisive, pass 2) — the scalar vertex projection is *also* sign-frozen.** With
>   `V(z)=A†(z−QHQ)⁻¹A`, `A=QHP`: in the retardation window `z` sits **below** the dark (Q) spectrum
>   (onset ≈2.0), so `(z−QHQ)⁻¹ ≺ 0` and `V(z) ⪯ 0`. Hence `g_d·V·g_d ≤ 0` **and** `g_s·V·g_s ≤ 0`
>   (both "attractive"), and `∂_z V = −A†(z−QHQ)⁻²A ⪯ 0` (every channel deepens monotonically toward
>   the gap). So the **sign and the z-monotonicity of a scalar `Γ_d^pair(z)` are generic, not
>   d-wave-specific** — freezing that read would re-commit F1 one level down. **Read → leading
>   eigenvalue + eigenvector *symmetry* of the pair-bond matrix `V_{bb'}(z)`, and the *normalized* d−s
>   differential — never the absolute d projection.**
> - **F2 — dropped the N±2 machinery and the imported "1.9×" number.** The vertex is a **fixed-N**
>   effective interaction, so the fixed-N dark spectrum (onset ≈2.0, window ≈0.9) is the right scale;
>   re-derive retardation there, not in a borrowed sector.
> - **F4 (heavier now) — calibration toy must fix the leading-symmetry, not the total.** The
>   load-bearing step is the vertex's leading-eigenvector symmetry; the toy must have an
>   **analytically-known leading symmetry** of the dark-block vertex, decomposition included. A
>   total-weight sum rule anchors the wrong thing.
> - **F5 (sharper) — we *use* the BSE/DCA pairing read, we are not near it.** "Leading eigenvalue +
>   eigenvector symmetry of the pairing vertex" *is* the DCA/Bethe–Salpeter λ_d read. Novelty rests
>   **only** on (i) attributing the channel to the identified one-band-dark Q block and (ii) the
>   calibrated assumption-promotion discipline. Added EV caveat: a positive must be distinguishable
>   from "CT states contribute to d-wave pairing," already probed by three-band DCA/Emery studies —
>   the **methods** framing survives that, a **discovery** framing does not.
> - **Read-normalization refinement (NEW, vetoable):** report the **normalized** differential
>   `D̃(z)=(λ_d−λ_s)/(|λ_d|+|λ_s|)`, not raw `D=λ_d−λ_s`. Because `∂_z V ⪯ 0` deepens all channels, a
>   uniform scaling `V(z)≈f(z)V₀` makes raw `D` grow even with z-independent d/s *shape*; `D̃` cancels
>   `f`. The eigenvector-symmetry read is already scale-invariant; this only hardens the secondary
>   scalar. *Confirmed and locked (2026-06-28) as the secondary read.*
>
> **v3 amendment (2026-06-28, at plan-time — the v2 notation left the object *construction* open):**
> Plan-writing surfaced that `PHQ(z−QHQ)⁻¹QHP` glosses the coupling definition when the model space and
> the dark eigenstates are non-orthogonal (`A_d ≠ 0`). Locked: `W(z)=Σ_{d∈dark} E_d²|A_d⟩⟨A_d|/(z−ε_d)`
> (`A_d` = the model-space projection of dark eigenstate `d` from `project`; `ε_d=E_d−E_0`) — the
> second-order form, which reduces to `embedded_block`'s `−|w⟩⟨w|/G` at z=0 — **with the projected
> Green's-function effective-Hamiltonian difference as a mandatory cross-check** (leading-eigenvector
> symmetry must agree, else the small-overlap approximation is flagged; reads are scale-invariant so the
> absolute-`E_d` prefactor is harmless to the symmetry). `V_{bb'}(z)` is read on **bond-resolved** singlet
> pair-hop operators (one-bond generalization of `op4`'s `pairhop`), orthonormalized in the chi basis.
> Implementation plan: `docs/plans/2026-06-28-gate0-dynamical-pairvertex-implementation-plan.md`.
>
> **v4 amendment (2026-06-28, plan-attack round — the v3 GF-arm object was *incorrect*, a legitimate
> reopen, not a tightening):** the adversarial review of the plan found, and a numerical check confirmed,
> that the v3 "projected Green's-function effective-Hamiltonian difference" cross-check downfolds the exact
> eigenstates to their *first-order* energies — in the orthonormal limit `H_eff^X(z)=zS_X−G_X(z)⁻¹=Σ_{n∈X}
> ε_n|A_n⟩⟨A_n|`, so the difference is `Σ_dark ε_d|A_d⟩⟨A_d|`: z-independent, positive, first-order —
> opposite in order and sign to the second-order `W(z)`, with no clean limit where they agree.
> - **Cross-check corrected (F-A):** use the **Löwdin-orthogonalized second-order recompute**
>   `W_cross(z)=Σ_dark E_d²|Ã_d⟩⟨Ã_d|/(z−ε_d)` with `Ã_d=(I−P_ret)A_d`, `P_ret` the projector onto
>   `span{A_r:r∈retained}` in M. It → `W(z)` as the dark/retained model overlap → 0 (the small-`‖A_d‖`
>   limit — *not* a full-weight synthetic case), giving the clean-limit anchor; the registered check asserts
>   leading-symmetry agreement there.
> - **Read corrected (F-B):** the bond-pair basis is non-orthogonal with a *channel-dependent* metric
>   `S_bb'=⟨Δ_b†,Δ_b'†⟩_HS` (the d- and s-irreps have different norms), so plain `eigh(V)` and
>   `λ_x=g·V·g/(g·g)` are metric-wrong — biasing both the leading-eigenvector symmetry *and* `D̃`. Locked:
>   the **generalized eigenproblem `Vφ=λSφ`** (`S` = Hilbert–Schmidt overlap of the bond-pair operators),
>   `λ_x=(g_x·V·g_x)/(g_x·S·g_x)`, gated on `min-eig(S)` — the same conditioning discipline as `min-eig(M)`.
> - **Window corrected (F-C):** sweep `z∈[0, ret_top]` (the physical retardation window); verdict from the
>   *trend* across it, never a pole-approaching endpoint near the dark onset.
> - **Calibration added:** the cross-check must *assert* small-overlap symmetry agreement; the operator-fit
>   needs a rank/independence gate + reported pair-channel residual; and an end-to-end
>   `split→W→de-mix→classify` synthetic-dark-block toy with a planted leading symmetry (the instrument chain
>   was uncalibrated). The revised plan supersedes the v1 plan.
>
> **v5 amendment (2026-06-28, plan-attack round 2 — the v4 metric was *physically wrong*, a legitimate
> reopen):** the review found the v4 read metric `S_bb'=⟨Δ_b†,Δ_b'†⟩_HS=Tr(Δ_bΔ_b'ᵀ)` is the
> Hilbert–Schmidt *operator* overlap — an *unweighted* sum over all C(8,N) determinants, with no knowledge
> of which configurations the ground state occupies. "Which pair channel is most attractive" is a GS
> property, so the metric must be the **GS-weighted pair bubble**, not the operator trace; the two have
> different channel-norm ratios `S_d/S_s` and can flip the d-vs-s verdict. The v4 form was also uncalibrated
> (the metric toy used a synthetic `S`; the cross-check *shares* the metric, so `gf_agree` was blind to it).
> - **Read corrected (the blocker) — direct GS-weighted sandwich (drops seam #2):** build the bond-pair
>   states on the **(N−2) model-space ground state** `ref` (forced — `W` lives in the N-particle model
>   space, so pair states are `Δ_b†|ref⟩`); with `P=[Δ_b†|ref⟩]` (`M_N×4`): interaction
>   `M_{bb'}(z)=(PᵀW(z)P)_{bb'}`, bubble metric `χ₀=PᵀP` (GS-weighted, PSD by construction); read =
>   generalized eigenproblem `Mφ=λχ₀φ`, gated on `min-eig(χ₀)`. This makes `M` and the metric the same
>   reference (self-consistent) and removes the lstsq/HS operator-fit entirely.
> - **`w_cross` conditioning gate (W-1):** gate `min-eig(AᵣᵀAᵣ)` (the retained Gram, ≈32 footprints in a
>   56-dim space can be near-collinear; `pinv` silently amplifies null directions into `Ã_d`) → MARGINAL.
> - **Cross-check disagreement calibration (W-2):** add a planted large-overlap case where the Löwdin
>   stripping *flips* the symmetry and `gf_agree` correctly returns False — the cross-check was calibrated
>   for agreement only.
> - **Trend (minor):** verdict from a regression slope (+ monotonicity) across `[0,ret_top]`, not the two
>   endpoints. **Metric-choice calibration added:** report/compare the verdict under the physical bubble
>   vs the identity/HS metric so the sensitivity is in the suite. v2 plan superseded.

## Why this exists (the lineage, stated honestly)

[Direction 1](2026-06-27-direction1-dark-states-findings.md) asked the **wrong object** and returned a
null on it: it compared the *equal-time, within-state* d-wave coherence ⟨ψ|Δ_d†Δ_d|ψ⟩ of the
one-band-**dark** charge-transfer (CT) states vs the **retained** states, and found the off-diagonal
d-wave coherence ≈0 in *both* groups (the apparent signal was diagonal pair *density* — a hole-count
red herring, the fifth would-be false positive). That settles "**do the dark states themselves
pair?**" — no.

It does **not** settle the question Sheng Ran raised: *the deleted states need not matter at first
order but can at higher order (BCS is 2nd-order phonon; Kondo is high-order).* The higher-order role of
the dark states is as **virtual intermediate states** that mediate an *interaction* for the ground
state. The microscopic object is the second-order downfold of the dark (Q) block,

  W(z) = P H Q (z − QHQ)⁻¹ QHP,   projected onto the d-wave pair channel,

a **fixed-N** effective interaction on the retained (P) space. This is **not** Direction-1's
correlation function, and **not** a susceptibility: it is the interaction whose sign and symmetry
decide pairing. The static harness already owns its **z=0 limit**: `H_eff = H_low − |w⟩⟨w|/G`
(`harness.embedded_block`, `harness.py:60-65`) is exactly `W(z=0)` with the dark block as a single high
state at the gap `G`. Gate 0 restores z and asks whether opening the frequency axis grows a **d-wave**
attractive channel the z=0 downfold lacks.

## The bar — what new result, not precluded

The cuprate one-band program **provably deletes** a set of low-energy CT states (one-band-*dark*, ~zero
one-band weight, above a clean spectral gap — the conditioning gate), and the static ≤2-body downfold
is proven adequate **at z=0** (doped R2(≤2)=0: the static pair vertex is plain extended-Hubbard, no
novel d-wave term). "Does the adequacy verdict survive opening the z-axis — does the dark (Q) block, as
a virtual intermediary, grow a **d-wave-symmetric** attractive piece of the pairing vertex that the z=0
downfold misses?" is well-posed, is **not** answered by Direction-1 (wrong object) or by the static
harness (wrong frequency), and is answerable **on the plaquette already in hand**.

**Why it has teeth where prior arms did not:** the read is the leading eigenvector *symmetry* of a
**fixed external channel** (the d-wave pair bond basis), not a fit against a completable operator
dictionary. So it is **immune to the finite-manifold vacuity wall** that closed the
[multi-band CT reframe](2026-06-28-ct-reframe-multiband-preregistration.md) and to the doped-sector
R2(≤2)=0 vacuity. The probe is live at every filling.

**Honest EV.** Base rate (every downfold so far = extended-Hubbard; Direction-1 null; the static z=0
vertex is plain extended-Hubbard) says the likely outcome is a **null**: the vertex's d/s symmetry is
z-flat at its static value, the dark block grows no new d-wave attraction. That null is **valuable, not
modest** — it upgrades the paper's negative from *static* to *dynamical* ("the deleted states grow no
pairing channel even as retarded virtual mediators"), a strictly stronger and rarely-made claim. A
**positive** (the leading eigenvector turns d-wave and its dominance grows with z) is base-rate-unlikely
and would only **license** the expensive pipeline — on a 4-site cluster it would not establish pairing
(see Caveats). Compute-don't-extrapolate.

## What is reused vs genuinely new (own the new code — no validation transfer)

- **Reused:** the existing Cu₄O₁₂ ED (`clusters.build_cu4o12`, N=4 parent, N=5 doped — **fixed N**, no
  N±2 sectors); `zr_wannier`/`spin_lift` one-band projection and the retained(proj>0.5)/dark(proj<0.1)
  split (`dark_states.retentions`) to define P and Q; the d-wave singlet pair bonds (`dark_states.DWAVE`,
  x-bonds +, y-bonds −; per-bond singlet `c†_{i↑}c†_{j↓} − c†_{i↓}c†_{j↑}`) as the **fixed external
  channel basis**; the clean-spectral-gap CT identification (Q well-separated, onset ≈2.0); the static
  downfold `H_low − |w⟩⟨w|/G` (`harness.embedded_block`) as the **z=0 baseline** the dynamical vertex
  must reduce to.
- **NEW (the bulk of the work, uncalibrated until its suite is green):**
  1. the **dark-block dynamical downfold** `W(z) = PHQ(z−QHQ)⁻¹QHP` — `embedded_block` with z restored
     and the *full* dark block as Q (not a single high state);
  2. its **pair-bond matrix** `V_{bb'}(z) = ⟨Φ_b| W(z) |Φ_b'⟩` (4×4, b over the NN bonds) and its
     **diagonalization** — leading eigenvalue/eigenvector symmetry;
  3. the **decomposition-calibration toy** with analytically-known leading symmetry (§Calibration).
  **The VALIDATED harness stamp does not transfer** — `W(z)`/`V_{bb'}(z)` are new objects with their
  own calibration before any verdict.

## The object (precise) and the read

**Object — the dark-mediated d-wave pairing vertex matrix.** For the parent (N=4) and doped (N=5)
ground states, with P = one-band-retained low manifold and Q = one-band-dark CT block:

  `W(z) = P H Q (z − QHQ)⁻¹ QHP`,   `V_{bb'}(z) = ⟨Φ_b| W(z) |Φ_b'⟩`,

where `|Φ_b⟩` is the singlet pair on NN bond `b ∈ {(0,1),(2,3),(0,2),(1,3)}` in the P-space. `V(z)` is
Hermitian and (for `z` below the Q onset) negative-semidefinite. Sweep `z` across the fixed-N
retardation window `[0, ~0.9]` (below onset ≈2.0; the resolvent never hits a Q pole). Diagonalize
`V(z)`; let `λ_max(z)` be the most-negative eigenvalue with eigenvector `u(z)`. Classify `u(z)` by
symmetry against the bond basis: **d-wave** `g_d=(+,+,−,−)`, **s/extended-s** `g_s=(+,+,+,+)`. Also form
the channel projections `λ_d(z)=g_d·V·g_d/(g_d·g_d)`, `λ_s(z)=g_s·V·g_s/(g_s·g_s)` and the
**normalized differential** `D̃(z)=(λ_d−λ_s)/(|λ_d|+|λ_s|)`.

> **Why not the scalar `Γ_d^pair(z)=λ_d(z)` alone (documented trap — do not re-commit):** `V(z) ⪯ 0`
> and `∂_z V ⪯ 0` in the window, so `λ_d`, `λ_s` are **both** ≤0 and **both** deepen monotonically
> toward the gap *regardless of symmetry*. The sign and z-slope of `λ_d` are generic. Only the
> **eigenvector symmetry** of `λ_max` and the **normalized** `D̃` discriminate d from s. This is the
> vertex-level analog of `dark_states.py`'s signed-`pair_d` / unsigned-`pair_s` split.

### Registered reads (pre-committed)

The read is **differential vs z=0**. `V(0)` is the static `−|w⟩⟨w|/G` pair channel — already validated
as plain extended-Hubbard at the doped filling (whatever d/s structure superexchange gives, nothing
novel). Gate 0 asks whether **opening z grows new d-wave dominance** absent at z=0.

- **POSITIVE → license the pipeline.** `λ_max(z)`'s eigenvector is **d-wave** AND `D̃(z)` becomes
  **more d-dominant with z**, beyond its z=0 value. Then the static downfold discards a retarded,
  d-wave-symmetric attractive vertex sourced by the one-band-deleted CT block. *Does not establish
  pairing* (finite cluster); **licenses** Stage 1–2 (differential dynamical downfold → lattice
  linearized-Eliashberg Δλ). Report symmetry, magnitude, z-profile; d-wave must dominate s-wave (the
  Direction-1 lesson, now at vertex level).
- **NULL → refute cheaply, strengthen the paper.** `λ_max(z)`'s eigenvector is **s/extended-s**, OR
  `D̃(z)` is **z-flat at its z=0 value** (no new d-wave dynamics). Then the static extended-Hubbard
  verdict **survives dynamically**: the deleted states grow no pairing channel even as retarded
  mediators. Fold into the cuprate paper as *"the ≤2-body adequacy is not an artifact of the static
  approximation"* — a dynamical negative, strictly stronger than the static one. Direction-2 closed
  cheaply; **no DCA/DMET build.**
- **MARGINAL → report, do not over-read.** `λ_max` near-degenerate / mixed-symmetry; or `D̃` growth
  within the finite-cluster pole-discreteness noise; or the unassigned band (proj 0.1–0.5) carries the
  signal so the Q attribution is ambiguous. Report as suggestive, name the larger/embedded computation
  that would resolve it, do not license.
- Standing rule: any apparent POSITIVE must survive the **skepticism that caught the five prior false
  positives** — eigenvector-symmetry (d vs s), the normalized differential, and a pole-discreteness
  check — before it is called real.

## Prior-art firewall (the novelty is the framing, not the method)

The leading-eigenvalue + eigenvector-symmetry read of a pairing vertex **is** the canonical DCA/BSE
pairing read (Maier–Jarrell–Scalapino λ_d). Gate 0 **uses** it; it does not neighbor or reinvent it.
Adjacent prior art Gate 0 must not claim to invent:

- **Hirsch dynamic Hubbard model** — frequency-dependent effective U from integrating out high-energy
  states; the closest conceptual neighbor.
- **cluster-DMFT / DCA pairing vertex** (Maier–Jarrell–Scalapino; Gull; Millis) — the cluster→lattice
  dynamical-pairing pipeline; this **is** Stage 1–2's prior art and firewall.
- **Bethe–Salpeter / linearized Eliashberg** leading eigenvalue λ_d — the read itself.
- **Three-band / Emery DCA** studies of CT (oxygen) states' role in d-wave pairing — the **specific**
  prior result a Gate-0 positive must be shown distinct from.
- **Frequency-dependent downfolding / cRPA U(ω)** (Aryasetiawan; Werner).

Defensible new content, narrow: *does this program's **calibrated ≤2-body adequacy verdict** survive
opening z, with the grown channel attributed **specifically to the identified one-band-dark CT block**,
read by symmetry, as a cheap in-hand go/no-go.* A calibrated **assumption-promotion** measurement
(promote the implicit static, state-independent coupling g → g(z)), not a new many-body method. **EV
caveat:** a positive must be distinguishable from "CT states contribute to d-wave pairing," which
three-band DCA/Emery studies already probed — the **methods** framing survives that, a
**physics-discovery** framing does not. Frame the paper as methods.

## Calibration (new code is not trusted until its suite is green — house rule)

Before any read of `V(z)`:

1. **z=0 anchor.** `V(0)` and its leading eigenvector must reproduce the static `−|w⟩⟨w|/G`
   pair-channel content of `harness.embedded_block` — the dynamical object *must* reduce to the
   validated z=0 vertex, closing the loop with the instrument.
2. **Leading-symmetry toy (load-bearing).** A small synthetic P⊕Q system with `A=QHP` and `QHQ` chosen
   so the dark-block vertex `V(z)` has an **analytically-known leading eigenvector symmetry** — one
   toy with a known **d-wave** leading eigenvector, one with **s-wave** — and the code must recover the
   symmetry classification and the sign of `D̃`, *not merely the total weight*. (A total-weight sum
   rule would anchor the wrong thing — the v1→v2 lesson.)
3. **Convergence / discreteness guard.** Pole-position and residue stability vs Lanczos depth and η in
   building `(z−QHQ)⁻¹`; flag any read that depends on η (the Case-3 stress-gate analog).
4. **Negative-semidefinite check.** Numerically confirm `V(z) ⪯ 0` across the window — a guard that the
   code's sign conventions match the analytic structure (if violated, a bug, not physics).

## Feasibility

Cheap and in-hand — the entire point. `W(z)` is built from eigenvectors already computed (P, Q from the
existing `retentions` split) plus a resolvent in the dark block (k ~ tens; `eigsh`/continued-fraction,
no dense high-dimensional storage); `V_{bb'}(z)` is a 4×4 diagonalization per z. No new builder, no new
material, no N±2 sectors, **no HPC.** The proportionate gate that Stage 1–2 (embedded vertex → lattice
gap equation) is explicitly *not*.

## Caveats (load-bearing — read before freezing)

- **Asymmetric power.** Gate 0 can **cheaply REFUTE**; a POSITIVE only **LICENSES**, it does not
  establish the physics. A finite-cluster `V(z)` reads a *structure / symmetry / sign* statement (does
  a d-wave-symmetric retarded channel grow from the dark block *at all*), **never a Tc, never an
  instability.** Converting vertex → pairing needs the thermodynamic limit (Fermi surface + Cooper log)
  via Stage 1–2; out of scope.
- **The semidefiniteness trap is structural, not incidental.** `V(z) ⪯ 0` and `∂_z V ⪯ 0` in the
  window mean *every* channel is attractive and deepens — so only **relative** (symmetry / normalized
  differential) reads are admissible. Documented above so it is not re-committed a third time.
- **The gap-vs-size tension is deferred, not escaped.** Retardation is large here *because* the cluster
  is small (onset ≈2.0); a larger ED reopens the CT gap and shrinks the effect. Gate 0 exploits the
  small-cluster regime for the cheap *symmetry* question; it does not resolve the tension. A positive is
  not "pairing seen."
- **Static-baseline / cluster.** A statement about Cu₄O₁₂, not a phase boundary.
- **The unassigned intermediate band** (proj 0.1–0.5) is neither P nor Q; register how its weight is
  reported (separately; never force-assigned). If it carries the signal → MARGINAL.
- **New, uncalibrated code** until §Calibration is green; the leading-symmetry toy is load-bearing.

## Seams (#1 resolved at freeze; #2 and #3 carried into the implementation plan)

1. **Read-normalization — RESOLVED at freeze (2026-06-28).** Locks `D̃=(λ_d−λ_s)/(|λ_d|+|λ_s|)` (cancels
   the universal `∂_z V ⪯ 0` deepening) as the secondary scalar, with leading-eigenvector symmetry as
   the scale-invariant primary. Locked; not deferred.
2. **Pair-bond basis & P-space embedding.** The exact construction of `|Φ_b⟩` (singlet pair on bond `b`
   embedded in the retained P manifold) and whether `V_{bb'}` is read on the bare bond basis or after
   orthonormalizing the four `|Φ_b⟩` (they may be non-orthogonal in P) — fix so the 4×4 eigenproblem is
   well-posed.
3. **MARGINAL boundary.** A pre-committed threshold for "leading eigenvector is d-wave" (overlap with
   `g_d` vs `g_s`) and for "`D̃` grows," tied to the pole-discreteness noise floor — so the read is
   committed, not eyeballed.

**Status: FROZEN v5 (2026-06-28).** Object and read settled through adversarial passes on both the spec
(susceptibility → vertex → symmetry-discriminated vertex) and the plan (round 1: the GF-arm cross-check was
a first-order object → Löwdin-orthogonalized recompute; round 2: the read metric was the GS-*independent*
HS operator overlap → the GS-weighted direct sandwich `Mφ=λχ₀φ`, which also drops the lstsq seam). Window is
the physical `[0,ret_top]`. Seam #1 confirmed; #2 dissolved by the direct sandwich; #3 in the plan. Next:
execute the revised plan (TDD) — calibration green (incl. the metric-choice check) before any cluster verdict.
