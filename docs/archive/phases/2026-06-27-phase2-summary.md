# Phase 2 Summary — The operator hunt (is there a new term, or just known physics?)

**Date:** 2026-06-27
**Phase:** 2 (the operator hunt — the only direct test of the program's novelty)
**Verdict:** **Extended-Hubbard confirmed.** On the real cuprate plaquette, the low-energy effective
model needs *no* operator beyond the known vocabulary; the leading scales (hopping `t`, repulsion
`U≈9–10 t`) are pinned and ordinary; the finer terms are only weakly determinable; and **no** new or
charge-adaptive operator survived the checks. No false discovery — by design.

---

## 1. What Phase 2 was for (plain terms)

Phase 1 showed the per-site adaptive idea doesn't pay off and the doped carrier is a plaquette object.
The one thing that could still make this program *new* rather than textbook is the **operator content**:
when you boil the real copper-oxygen plaquette down to a one-orbital-per-copper model, does it need a
**genuinely new kind of term** (a ring term, a spin-conditioned hop, a charge-dependent coupling) — or
only the terms everyone already knows? Cu₄O₁₂ is the first cluster big enough for new terms to even
exist, so it's where the question can finally be asked.

## 2. What we did (and the traps we avoided)

1. **Solved the real plaquette** (Cu₄O₁₂, 32 spin-orbitals) with sparse methods — a laptop calculation
   at the physical doping.
2. **Checked the downfolding is trustworthy before reading anything off it.** Two conditioning gates:
   - the one-band orbital space *holds the ground state* (good), but
   - matching the full low-energy set is **ill-posed** (singular) — because charge-transfer states sit
     at low energy but are invisible to the one-band orbital. The gate **stopped a fake result here.**
   - the fix: only use the well-behaved block of states below a clean energy gap, *verified* clean.
3. **Read off the operators** on that trustworthy block, in a complete list of known terms, **per
   doping level**, with two robustness checks: do the couplings agree across block sizes, and do they
   change with doping?

## 3. What we found

- **No new term.** The part of the effective model that lies *outside* the known vocabulary is **~0%**
  in every sector — the known extended-Hubbard / t–J terms fully account for it.
- **The big knobs are ordinary and solid:** hopping `t` and on-site repulsion `U ≈ 9–10 t`,
  cuprate-typical, consistent across doping.
- **The finer terms are not reliably pinned down** — they wobble with how many states you include
  (the 16-vs-61 check disagreed) and even came out with an unphysical sign. So we **don't** quote them.
- **The founding "charge-adaptive" idea is not confirmed here.** A coupling did appear to drift with
  doping — which would have been the headline — but it **failed the robustness check**, so it's a
  truncation artifact, not a real signal. We flag it as *not* claimed rather than chase it.

## 4. Why it matters

- **It's a real, defensible result, not a non-result.** "The cuprate plaquette's low-energy model is
  ordinary extended-Hubbard, with `t` and `U≈9–10t` set and the finer terms only weakly determinable"
  is exactly the kind of honest, quantified statement the whole rigor effort was for — and it's the
  trustworthy **input** a solver (Phase 3) would need.
- **The guards worked.** Three separate checks each stopped a tempting-but-wrong claim (a singular
  downfold, unstable couplings, a fake doping-dependence). The earlier "runaway pair-hopping" lesson —
  don't trust an ill-posed inverse — held at every level.
- **The novelty bar was not cleared — and that's stated plainly.** Within what a clean sub-manifold can
  see, there is no new operator. That bounds the claim honestly.

## 5. Solid vs. still open

**Solid:** the plaquette ground-state physics; that the one-band downfold is valid only on a low-energy
sub-manifold (CT states above a gap); that the known vocabulary spans it; `t` and `U`.

**Open (the weakened-null caveat):** the trustworthy sub-manifold is smaller than the full model, so
higher-order operators acting mainly *outside* the low-energy block could be invisible. A clean "no new
term" here **cannot rule those out** — settling them needs a bigger, better-conditioned calculation
(the solver-phase scale).

## 6. Where the work lives

- **Code:** `src/cuo_downfold/` — `models/clusters.py` (`build_cu4o12`), `phase2_hunt.py` (gate R1),
  `phase2_conditioning.py` / `phase2_submanifold.py` (the M-conditioning gates), `phase2_decompose.py`
  (the decomposition).
- **Docs:** the pre-registration (`…phase2-operator-hunt-preregistration`, v4) and the dated findings
  (`…hunt-R1`, `…conditioning`, `…submanifold`, `…decomposition`).
- **Runs:** `results/2026-06-27_20…`–`21…` folders (each script + `results.txt`).

## 7. Bottom line and next

**Phase 2 asked the program's one make-or-break question — is there a new operator? — on the real
cuprate plaquette, and answered it honestly: no detectable new operator; the model is ordinary
extended-Hubbard with `t` and `U` pinned; the finer content is weakly determinable; the charge-adaptive
hypothesis did not survive.** The guards prevented a false discovery at three points.

**Next:** this is the natural decision point for the program. Either (a) accept "extended-Hubbard
confirmed" as the Phase-3 solver's input and pivot to *solving* that model (recompute pairing with the
known terms on vs off), or (b) push the novelty question past the weakened-null by going to a larger,
better-conditioned cluster where higher-order operators become visible. The honest read is that the
**big new-operator bet has not paid off so far**, so (a) — a solid methods + validity + "what the
correct low-energy model is" paper, feeding the solver — is the lower-risk, well-supported path.
