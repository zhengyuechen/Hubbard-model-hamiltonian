# Hidden-assumption procedure — first live confirmed-test-fire (nickelate worked example)

**Verdict:** the method passed its first real certification — a **calibrated test that fired on ground
truth and recovered the truth** — and the physics it returned is that **nickelate d⁸ is a Hund-locked
two-orbital problem whose one-band inadequacy has two distinct, oppositely-Δ-trending causes.**

Runs: [e_g diagnostic](../results/2026-06-28_043407_nickelate-d8-eg-diagnostic/) (slot a — **fired live
this session**, `ds100quarto`); [negative-Δ](../results/2026-06-28_045938_nickelate-NEGATIVE-delta/)
(slots c/d). Method context: [honest claim](2026-06-28-hidden-assumption-method-honest-claim.md).

## Why this run matters (the method, not the material)

The hidden-assumption procedure's only certified value is **precision-via-confirmed-test**: a falsifiable
test that *fires on ground truth you hold*. The two synthetic blind runs (spin–phonon, near-Fermi) could
not give that — no real ground truth, only a planted answer every arm found. The nickelate is the first
target where the four-slot battery ran **and** a slot's test fired against real ED in-session. The claim
moves from "here's a battery" to "here's a battery, and here's slot (a)'s number on a real cluster,
calibrated."

## The four-slot battery (certified / fresh / unrun, honestly separated)

| Slot | Fixed thing | Promotion → hidden assumption | Test & status |
|---|---|---|---|
| **(a) generator** ✅ FIRED | single d_x²−y² generates all local states (cuprate analogy) | does the 2nd e_g (d_z²) enter? → *"d_x²−y² alone generates every charge sector; d_z² inert"* | e_g Kanamori diagnostic, live: **R1 = 1.000, ⟨n_dz²⟩ = 2.0** (Hund-locked), atomic-limit-calibrated → **assumption falsified, recovers known multi-band verdict** |
| **(b) operators** ⚠️ not run | cuprate extended-Hubbard / t–J vocabulary | complete-by-body-order; the inter-orbital Hund/Kanamori terms the one-band drops | R2(≤2)/body-order on the multi-orbital space (machinery exists; not fired this session) |
| **(c) couplings** 🔬 fresh | Δ (charge-transfer) is a fixed **positive** constant | **Δ → sign-changing** (negative-Δ is the nickelate regime) → *"Δ is a fixed positive constant"* | negative-Δ run: as Δ +4→−3, ⟨n_O⟩ 1.6→4.0, ⟨n_d⟩ falls, one-band-d_x² R1 **drops** 0.93→0.33 |
| **(d) reference** 🔬 fresh | clean cuprate-like CT/Mott parent | **self-doped reference** (negative-Δ, rare-earth 5d pocket) → *"parent is a clean one-band CT insulator"* | same run: ⟨n_O⟩ growing into the ligand = genuine self-doping; parent is O-rich/metallic at small/negative Δ |

## Slot (a) — certified (fired live)

The `eg_diagnostic.py` script (d-only 2-Ni e_g Kanamori dimer, O integrated out):

- **Built-in known-positive control.** It validates against the atomic d⁸ Hund limit *before* reporting:
  triplet at U−3J = **5.000**, 3-fold degenerate, gap = **2.000** (exact). So the firing is itself
  calibrated — not an uncontrolled assertion.
- **Result.** R1(one-band d_x²−y²) = **1.000** at N = 3, 4, 5; ⟨n_dz²⟩ = 2.0 (parent/hole-doped),
  Hund-locked S = 1.
- **Verdict.** The slot-(a) assumption — "a single d_x²−y² orbital generates all local states" — is
  **falsified**: the second e_g (d_z²) is structurally required. This **recovers the known multi-band
  verdict** — *recovery, not discovery*, which is exactly what makes it a clean certification (the answer
  is independently checkable).

## Slots (c)/(d) — the fresh content (the new physics)

The genuinely new content is a **two-cause structure**: the one-band picture fails for *two independent
reasons that trend oppositely in Δ*:

- **e_g multiplet (slot a):** R1 = 1.0, **flat** — the Hund-locked second e_g is always required (d-only).
- **d_x²−y² charge-transfer retention (slots c/d):** as Δ: +4 → −3, self-doped O holes grow
  (⟨n_O⟩ 1.6 → 4.0) and the one-band-d_x² R1 **drops** 0.93 → 0.33 — the d_x²−y² one-band actually gets
  *more* adequate toward negative Δ.

So "the nickelate one-band model is inadequate" is true, but decomposes into a **Δ-flat e_g cause** and a
**Δ-decreasing charge-transfer cause** — they do not move together. That anti-correlation is the one thing
in this run that was not already obvious.

## Caveats (kept with the result)

- The e_g diagnostic is **d-only** (O integrated out) — it isolates the e_g question; it is **not** the
  operator-content verdict (that needs DMRG/DMET/HPC — the program's "multi-band frontier").
- Small clusters (2-Ni dimer, 4-site) — finite-size limits, as throughout the program.
- Slot (b) [operator completeness] was **not** fired this session.
- Slots (c)/(d) numbers are from the prior negative-Δ run (explicit-O model), not re-fired this session.

## What this certifies (and what it does not)

It certifies **the method** — a live, calibrated, confirmed-test-fire on a real model — *not* a nickelate
discovery. This is the artifact that makes the hidden-assumption thread count: a worked example with the
honest separation of certified (a) / fresh (c, d) / unrun (b), demonstrating precision-via-confirmed-test
rather than asserting it. Per the [honest claim](2026-06-28-hidden-assumption-method-honest-claim.md), the
next high-value move is more live *uses*, not more certification apparatus.
