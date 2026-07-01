# Program retrospective — the plan vs. what happened

Scores the original [project plan](plans/2026-06-27-configuration-adaptive-downfolding-plan.md)
against outcomes, for whoever revisits why this landed where it did. Written at the wrap-up point
(Phase 2 closed, paper drafted, failure map done, Phases 3–4 dropped).

## One-line verdict

**The central scientific bet lost; the methodology won.** The premise — that the cuprate one-band
"beyond-Hubbard" operators are the residue of forcing a charge-configuration-independent local
Hilbert space — was tested hard and **disconfirmed**: the plaquette's low-energy effective model is
plain, filling-independent extended-Hubbard / t–J. But the plan's *discipline* (cheap falsification
gate, pre-registration, code-adjudication, prior-art firewall, pre-authorized fallbacks) converted
that loss into a clean, publishable methods + bounded-negative result instead of a sunk cost.

## Scorecard

| Plan element | The bet / prediction | Outcome | Verdict |
|---|---|---|---|
| **Central premise** (config-adaptive Hilbert space; novel operators) | New, non-negligible operator survives downfolding | Pure extended-Hubbard; joint cross-sector fit 0.8% → **filling-independent**; provably ≤2-body | **FAILED** (the headline bet) |
| **Phase-0 gate** (S_{N,N+1}≲0.9 or 𝒜 nontrivial → GO) | Orbital adapts ⇒ premise alive | Orbital *does* adapt (O-rich doped carrier) — but it is textbook **ZSA / Zhang–Rice**, not novel | **PASSED but mis-calibrated** — detected real adaptation, couldn't tell "novel" from "known" |
| **Keystone: fairness/tautology worry** | Adaptive-vs-fixed must be counted on equal footing | The worry was *exactly right* and became central — but the deciding instruments were **identifiability** (projection, not eigenvalue-fit) and the **conditioning gate** min-eig(M), not the planned complexity metric C | **RIGHT WORRY, BETTER INSTRUMENT** (found mid-flight) |
| **Phase-0 method** (optimal-orbital / eigenvalue fitting) | Fit couplings to the spectrum | Eigenvalue-fit shown **ill-posed** (pair-hop unidentifiable, −3.6…+3.8); replaced by Dyson diagnostics + projection downfolding | **WRONG TOOL**, corrected |
| **Phase-1 mechanism** (per-site adaptive beats fixed) | Adaptive more compact at equal accuracy | Per-site adaptive ≡ fixed (d_loc=4); real finding: the carrier is a **plaquette object** (delocalized, O-rich) | **REFRAMED** — mechanism found, but not the planned "win" |
| **Phase-1 Gate 1** (adaptive wins on metric C?) | Yes → contributions 1+2 real | **No** — adaptive = fixed | **FAILED → fell back to "failure map alone," as the gate pre-authorized** |
| **Phase-2 operator hunt** (SINDy/L0-L1 sparse regression) | Recover a minimal set incl. something new | Replaced by **complete symmetry-adapted basis** (provable completeness, R2); **no new operator** | **EXECUTED, NULL** (more rigorous than planned) |
| **Phase-2 Gate 2** (new operator?) | Yes → strong Paper 1 + Paper 2 target | No → "Paper 1 stays the solid diagnostic paper" | **FAILED → fell back exactly as the gate pre-authorized** |
| **Phases 3–4** (operator-structured solver; SC phase diagram) | Build ansatz from the discovered operators | No operators to build from → **dropped** | **CORRECTLY ABANDONED** (premise spent) |
| **Prior-art firewall** (Hirsch, JSW/HS, ZRS, ZSA) | "We already knew this" is the fatal risk | That risk **materialized** — the precondition was known physics | **VINDICATED** (it named the failure in advance) |
| **Cluster target** (Cu₂O₇ as Paper-1 headline) | Smallest cluster showing inter-site X/P | Cu₂O₇ marginal/ambiguous (bridge-O) → escalated to **Cu₄O₁₂** | **EVOLVED as the plan's own "revisit if ambiguous" clause allowed** |
| **Basis layering** (minimal → full multi-orbital) | Run both as robustness | Minimal (σ-only) done thoroughly; **multi-orbital / breathing not done** | **HALF-DONE** (openly deferred — item 6) |
| **Compute** (workstation + RTX 5080, GPU for solver) | Needed for Phases 3–4 | Everything ran **laptop-scale, seconds–minutes** (Cu₄O₁₂ 201k sector; 99-pt map in ~15 min) | **OVER-PROVISIONED** (program stopped before the heavy phases) |

## What the plan got right

- **Phase-0-first, cheap-falsification design.** The single best decision: it surfaced the weakness
  before the 3-paper arc was committed. The program failed *early and cheaply*, by construction.
- **Pre-authorized fallbacks at every gate.** "Scope Paper 1 to the failure map alone," "Paper 1
  stays the diagnostic paper" — the pivot the project actually made was written into the plan in
  advance, so the landing was graceful, not a crisis.
- **The prior-art firewall named the cause of death.** "We already knew this (ZSA/ZRS)" was listed as
  the High/Fatal risk and is precisely what happened.
- **Code-adjudication + pre-registration.** The discipline caught **five** would-be discoveries that
  were artifacts (runaway P, ligand-"ZRS", singular full-sector downfold, V/t truncation drift,
  dark-state pair *density*). Every one came from a hidden choice the gates exposed.

## What the plan got wrong (or got lucky to survive)

- **It front-loaded a 3-paper arc on an unproven premise.** Only the Phase-0-first structure kept
  this from being expensive. The risk register rated the premise "Fatal" yet the program scope
  assumed it would hold — a tension the design (not the scope) resolved.
- **The Phase-0 gate couldn't distinguish a real effect from a *known* effect.** S<0.9 fired on
  ordinary Zhang–Rice adaptation. The fix in hindsight: put the novelty firewall *inside* the gate
  (compare against the ZSA/ZRS prediction), not downstream.
- **The named methodological keystone (complexity metric C) was not the tool that mattered.** The
  fairness worry was correct; the instrument that actually neutralized the tautology was
  projection-based identifiability + the conditioning gate, discovered while running, not planned.
- **"AI discovery" was over-billed.** Sparse SINDy regression reduced to (more honest) linear algebra
  on a complete operator basis. Demystifying it was itself useful — but it was not the advertised AI.

## Where the value actually landed

A **methods + bounded-negative paper**: (1) identifiability — couplings are matrix elements via
projection, not eigenvalue fits; (2) the min-eig(M) **conditioning gate** that must precede any
operator read-off; (3) the bounded, plane-wide negative ("extended-Hubbard confirmed" + the
[validity map](2026-06-27-failure-map-findings.md)); (4) the believable-negative discipline as a
transferable recipe. The map also produced the **next bet**: the one-band form is robust throughout
the cuprates' positive-Δ region, so the place to point the same gates and expect them to *fire* is the
negative-charge-transfer materials — the nickelates (Direction 3).

## Lessons for the next program

1. **Falsify first, cheaply, with a gate that subtracts known physics** — not just "is there an
   effect" but "is there an effect *beyond the textbook one*."
2. **Identify couplings as matrix elements (projection); never fit them to eigenvalues** — the latter
   is ill-posed and manufactures discoveries.
3. **Gate nulls as hard as discoveries**; run the conditioning gate before reading any operator.
4. **Pre-register and code-adjudicate** — it is what caught all five artifacts here.
5. **Don't scope a multi-paper arc on an unproven premise** — or if you must, pre-authorize the
   fallback at every gate so the negative outcome is still a deliverable. This program did, and that
   is the only reason a failed central bet produced a paper.
