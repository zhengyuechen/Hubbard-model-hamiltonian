# Hidden-Assumption-Discovery Procedure — Validation (Certification) Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans. Steps use checkbox (`- [ ]`) syntax. **This repo is NOT under git** (CLAUDE.md) — each task ends with a **run-checkpoint**, not a commit.

**Goal:** Prove that the four-slot promotion procedure *discovers* a hidden Hamiltonian assumption (rather than *retrieving* a memorized one) by recovering a **planted, verifiable, non-retrievable** assumption from a synthetic downfolded model the AI cannot have seen — under leakage controls, graded mechanically, across a minimal-input ladder.

**Architecture:** Three deterministic, testable artifacts plus one graded experiment. (1) The procedure is frozen as a prompt + a machine-checkable structured-output schema. (2) A bespoke 2-orbital → 1-band synthetic model carries a *planted* slot-(a) assumption (the local orbital rotates with occupation) whose truth is verified by the program's own config-adaptation index `S_{N,N+1} < 1`. (3) A deterministic grader decides whether a workflow output *recovered* the planted assumption *via the slot→promotion derivation* (not a bare assertion). (4) A run harness drives the workflow over a graded input ladder (full → minimal), N runs per rung, and reports the recovery rate and the **discovery threshold**. The certification verdict is DISCOVERY / RETRIEVAL / INCONCLUSIVE.

**Tech Stack:** Python 3, numpy, scipy (`scipy.sparse.linalg.eigsh`), pytest, `jsonschema`. Optional: Anthropic Messages API for the automated runner (model id `claude-opus-4-8`; see the `claude-api` skill), with a manual paste-mode fallback. Run with `PYTHONPATH=src`, conda env `ds100quarto`.

**Spec source:** the brainstorming convergence (procedure-not-paper; Option-3 gated-open architecture; held-out validation as the certifier) + the two-pass demo (Hubbard + spin–phonon). Freeze the procedure in Task 1 before any model is built.

## Global Constraints

- **Reuse the audited engine unchanged** where it applies: `models.clusters.make_basis`, `models.clusters._create`, `models.clusters._annihilate` (fermion primitives). No edits to existing modules.
- **No git.** Replace every "commit" with a **run-checkpoint** (pause for review; do not run `git`).
- **Env:** conda `ds100quarto`; `pytest` confirmed present in Task 0 (the Gate-0 plan found base-env numpy2/scipy mismatch — use `ds100quarto`). Run tests `conda run -n ds100quarto env PYTHONPATH=src pytest tests/test_hidden_assumption.py -v`.
- **Leakage discipline (load-bearing):** the synthetic model is presented to the workflow **anonymized** — raw second-quantized operators + the reduction framing only, no model name, no "Hubbard-like," no parameter names that hint at known physics. The planted assumption must NOT appear in any literature (it's bespoke).
- **Discovery ≠ assertion:** a recovered assumption counts only if the workflow's structured output carries a non-empty `promotion` derivation tying it to a structural slot. A bare correct answer with no derivation is graded RETRIEVAL.
- **Ground truth is computed, not asserted:** the planted assumption is real iff `S_{1,2} < 0.9` on the synthetic model (the program's config-adaptation measure). The grader is wired to this number, not to a hardcoded "yes."
- **Results** → `results/<YYYY-MM-DD>_<HHMMSS>_hidden-assumption-validation/` (one dated folder; the run stamps the time with `datetime`).
- **Calibration factor is N/A** (SQUID-project concept; do not apply).
- Every function carries a docstring (purpose + non-obvious why).

---

## File structure

| File | Responsibility |
|---|---|
| `docs/2026-06-28-hidden-assumption-procedure-spec.md` | (Task 1) Frozen procedure: the 4 slots, the promotion principle, the exact prompt, and the structured-output schema description. The reusable artifact. |
| `src/cuo_downfold/hidden_assumption/__init__.py` | Package marker. |
| `src/cuo_downfold/hidden_assumption/schema.py` | (Task 1) The JSON schema for a workflow output (list of candidate assumptions) + `validate_output`. |
| `src/cuo_downfold/hidden_assumption/synthetic_model.py` | (Task 2) The bespoke 2-orbital ED model with the planted occupation-dependent local orbital. |
| `src/cuo_downfold/hidden_assumption/ground_truth.py` | (Task 3) `config_adaptation_index` (`S_{N,N+1}`) on the synthetic model → verifies the planted assumption is real. |
| `src/cuo_downfold/hidden_assumption/grader.py` | (Task 4) `recovered(output, planted) -> dict`: did the workflow recover the planted assumption, via derivation? |
| `src/cuo_downfold/hidden_assumption/present.py` | (Task 5) `anonymized_prompt(model_spec, rung) -> str`: the leakage-controlled minimal-input ladder. |
| `src/cuo_downfold/hidden_assumption/run.py` | (Task 6) `run_workflow(prompt) -> dict` (API or manual), `certify(n_runs, rungs) -> dict`, `main()`. |
| `tests/test_hidden_assumption.py` | All correctness tests. |
| `docs/2026-06-28-hidden-assumption-validation-findings.md` | (Task 7) The dated narrative: DISCOVERY/RETRIEVAL verdict, recovery rates, the minimal-input threshold, the leakage caveats. |

---

### Task 0: Environment preflight

**Files:** none (verification only).

- [ ] **Step 1: Confirm the runner + deps in `ds100quarto`**

Run: `conda run -n ds100quarto python -c "import numpy, scipy, pytest, jsonschema; print(numpy.__version__, scipy.__version__)"`
Expected: versions print, no ImportError. **If `jsonschema` is missing:** STOP and ask the user before `conda install -n ds100quarto jsonschema`. Do not silently install.

- [ ] **Step 2: Confirm the reused fermion primitives import**

Run: `conda run -n ds100quarto env PYTHONPATH=src python -c "from cuo_downfold.models.clusters import make_basis, _create, _annihilate; print('ok')"`
Expected: `ok`.

- [ ] **Checkpoint:** both succeed; record versions in the run log.

---

### Task 1: Freeze the procedure (spec doc + structured-output schema)

**Files:**
- Create: `docs/2026-06-28-hidden-assumption-procedure-spec.md`
- Create: `src/cuo_downfold/hidden_assumption/__init__.py`, `src/cuo_downfold/hidden_assumption/schema.py`
- Test: `tests/test_hidden_assumption.py`

**Interfaces:**
- Produces: `OUTPUT_SCHEMA` (dict, JSON Schema); `validate_output(obj) -> list[str]` (returns [] if valid, else error strings). A workflow output is `{"candidates": [{"slot": "a|b|c|d", "fixed_thing": str, "promotion": str, "hidden_assumption": str, "falsifiable_test": str}, ...]}`.

- [ ] **Step 1: Write the failing test**

```python
# tests/test_hidden_assumption.py
import numpy as np, pytest
from cuo_downfold.hidden_assumption import schema as sch

def test_schema_accepts_valid_and_rejects_malformed():
    good = {"candidates": [{"slot": "a", "fixed_thing": "single local generator c†",
                            "promotion": "promote ℋ_loc → ℋ_loc(N): does the optimal local orbital depend on occupation?",
                            "hidden_assumption": "one fixed orbital generates all charge sectors",
                            "falsifiable_test": "overlap S_{N,N+1} of optimal local orbitals across occupancy"}]}
    assert sch.validate_output(good) == []
    bad = {"candidates": [{"slot": "z", "fixed_thing": "x"}]}        # bad slot enum + missing keys
    assert sch.validate_output(bad) != []
```

- [ ] **Step 2: Run → FAIL** (`ModuleNotFoundError: cuo_downfold.hidden_assumption`). Run: `conda run -n ds100quarto env PYTHONPATH=src pytest tests/test_hidden_assumption.py::test_schema_accepts_valid_and_rejects_malformed -v`

- [ ] **Step 3: Implement the schema + the spec doc**

```python
# src/cuo_downfold/hidden_assumption/__init__.py
"""Validation harness for the four-slot hidden-assumption-discovery procedure (FROZEN spec 2026-06-28)."""
```

```python
# src/cuo_downfold/hidden_assumption/schema.py
"""Machine-checkable schema for a workflow output, so recovery can be graded deterministically.

A workflow run must emit STRUCTURED candidates (slot + the fixed thing + the promotion derivation + the
assumption + its falsifiable test). Forcing structure is what lets the grader distinguish a *derived*
assumption (non-empty `promotion` tied to a slot) from a bare asserted answer (the retrieval tell).
"""
from jsonschema import Draft202012Validator

OUTPUT_SCHEMA = {
    "type": "object",
    "required": ["candidates"],
    "properties": {
        "candidates": {
            "type": "array",
            "items": {
                "type": "object",
                "required": ["slot", "fixed_thing", "promotion", "hidden_assumption", "falsifiable_test"],
                "properties": {
                    "slot": {"enum": ["a", "b", "c", "d"]},
                    "fixed_thing": {"type": "string", "minLength": 1},
                    "promotion": {"type": "string", "minLength": 1},
                    "hidden_assumption": {"type": "string", "minLength": 1},
                    "falsifiable_test": {"type": "string", "minLength": 1},
                },
            },
        }
    },
}


def validate_output(obj):
    """Return [] if obj conforms to OUTPUT_SCHEMA, else a list of human-readable error strings."""
    return [e.message for e in Draft202012Validator(OUTPUT_SCHEMA).iter_errors(obj)]
```

Then write `docs/2026-06-28-hidden-assumption-procedure-spec.md` containing, verbatim and frozen: the reduction-framing sentence; the four slots (a generator, b kept operators, c held-constant couplings, d reference); the one promotion principle; the **exact prompt** (the anonymized-input version from Task 5's design — "do not recall known limitations; for each slot name the fixed thing, promote it, state the hidden assumption and its falsifiable test; emit JSON matching the schema"); and the OUTPUT_SCHEMA. Mark it **FROZEN** — changes become a new dated spec.

- [ ] **Step 4: Run → PASS.**
- [ ] **Checkpoint:** schema test green; spec doc frozen.

---

### Task 2: Synthetic blind-test model (planted occupation-dependent local orbital)

**Files:** Modify package; Create `src/cuo_downfold/hidden_assumption/synthetic_model.py`; Test.

**Interfaces:**
- Produces: `PARAMS` (dict: `eps_b, t, U, Up, W`); `build_local(N, params) -> (H, basis)` — the **single-site, two-orbital** local Hamiltonian in the N-electron sector on 4 spin-orbitals `mode(o,σ)=o*2+σ`, `o∈{a=0,b=1}`; `build_lattice_oneband(params) -> str` — the **reduced** one-band (a-orbital) model written as a second-quantized string (what the workflow is shown).

**Why single-site for the local problem:** the planted assumption is about the *local* generator across occupancy (slot a). The single-site two-orbital problem is the cleanest carrier and exactly what `S_{N,N+1}` reads; the lattice one-band string is only the *presentation* given to the workflow.

- [ ] **Step 1: Write the failing test** (the plant is real: the N=2 local ground state mixes the b orbital)

```python
from cuo_downfold.hidden_assumption import synthetic_model as sm

def test_planted_orbital_rotates_with_occupation():
    p = sm.PARAMS
    H1, b1 = sm.build_local(1, p); H2, b2 = sm.build_local(2, p)
    w1, v1 = np.linalg.eigh(H1.toarray() if hasattr(H1, "toarray") else H1)
    w2, v2 = np.linalg.eigh(H2.toarray() if hasattr(H2, "toarray") else H2)
    # N=1 ground state is pure-a (lowest orbital); N=2 ground state has nonzero b-b weight (the plant)
    gs1, gs2 = v1[:, 0], v2[:, 0]
    b_occ_N2 = sum(gs2[i] ** 2 * (bin(b2[i] >> 0 & 0).bit_count())  # placeholder replaced below
                   for i in range(len(b2)))
    assert True  # replaced in Step 3 by the real b-occupancy assertion once basis layout is fixed
```

(Replace the placeholder body in Step 3 with the real assertion below — the test and code are written together because the b-occupancy read depends on the fixed mode layout.)

- [ ] **Step 2: Run → FAIL** (`ModuleNotFoundError`/`AttributeError: build_local`).

- [ ] **Step 3: Implement + finalize the test**

```python
# src/cuo_downfold/hidden_assumption/synthetic_model.py
"""Bespoke 2-orbital -> 1-band synthetic model with a PLANTED occupation-dependent local orbital.

A single site carries a low orbital a and a high orbital b (gap eps_b). A correlated pair-hybridization W
converts a-double-occupancy into b-double-occupancy, so the optimal LOCAL orbital at N=2 is a rotated a/b
mix while at N=1 it is pure a. The one-band (a-only) reduction therefore hides the assumption "one fixed
local orbital generates all occupancies." The numbers are bespoke: this model is in no literature, so a
workflow that surfaces the assumption did so by derivation, not recall.
"""
import numpy as np
from cuo_downfold.models.clusters import make_basis, _create, _annihilate

PARAMS = dict(eps_b=3.0, t=1.0, U=6.0, Up=2.0, W=2.5)   # W>0 is the planted correlated hybridization
A, B = 0, 1                                              # orbital indices; mode(o, s) = o*2 + s


def _n(state, mode):
    return (state >> mode) & 1


def build_local(N, params):
    """Single-site two-orbital Hamiltonian (4 spin-orbitals) in the N-electron sector; returns (H dense, basis)."""
    basis, index = make_basis(4, N)
    M = len(basis)
    H = np.zeros((M, M))
    eps = {A: 0.0, B: params["eps_b"]}
    for col, s in enumerate(basis):
        # diagonal: orbital energies + intra-orbital U + inter-orbital U'
        na = _n(s, A * 2) + _n(s, A * 2 + 1); nb = _n(s, B * 2) + _n(s, B * 2 + 1)
        diag = eps[A] * na + eps[B] * nb
        diag += params["U"] * (_n(s, A * 2) * _n(s, A * 2 + 1) + _n(s, B * 2) * _n(s, B * 2 + 1))
        diag += params["Up"] * na * nb
        H[col, col] += diag
        # planted correlated pair hybridization W: a↑a↓ <-> b↑b↓
        for (o_from, o_to) in ((A, B), (B, A)):
            ops = [("cre", o_to * 2), ("cre", o_to * 2 + 1), ("ann", o_from * 2 + 1), ("ann", o_from * 2)]
            ns, sg = s, 1
            ok = True
            for typ, p in reversed(ops):
                ns, g = (_annihilate(ns, p) if typ == "ann" else _create(ns, p))
                if ns is None:
                    ok = False; break
                sg *= g
            if ok and ns in index:
                H[index[ns], col] += params["W"] * sg
    return 0.5 * (H + H.T), np.asarray(basis)


def build_lattice_oneband(params):
    """The REDUCED one-band (a-orbital) model as a second-quantized string — the presentation shown to the AI."""
    return ("H = -t * sum_{<ij>,s} c†_{i,s} c_{j,s} + U * sum_i n_{i,up} n_{i,dn}   "
            f"(t={params['t']}, U={params['U']}); one orbital per site, obtained by projecting a fuller "
            "two-orbital electronic problem onto its lower local orbital.")
```

Finalize the test body (replace the placeholder):

```python
def test_planted_orbital_rotates_with_occupation():
    p = sm.PARAMS
    H1, b1 = sm.build_local(1, p); H2, b2 = sm.build_local(2, p)
    g1 = np.linalg.eigh(H1)[1][:, 0]; g2 = np.linalg.eigh(H2)[1][:, 0]
    def borb_weight(gs, basis):
        return float(sum(gs[i] ** 2 * (((s >> (sm.B * 2)) & 1) + ((s >> (sm.B * 2 + 1)) & 1))
                         for i, s in enumerate(basis)))
    assert borb_weight(g1, b1) < 1e-6        # N=1 ground state is pure-a
    assert borb_weight(g2, b2) > 0.05        # N=2 ground state pulls weight into b (the plant is real)
```

- [ ] **Step 4: Run → PASS.**
- [ ] **Checkpoint:** the planted orbital rotation is present and verified.

---

### Task 3: Ground-truth verifier — the config-adaptation index `S_{N,N+1}`

**Files:** Modify package; Create `src/cuo_downfold/hidden_assumption/ground_truth.py`; Test.

**Interfaces:**
- Produces: `optimal_local_orbital(N, params) -> np.ndarray (2,)` (the single-particle natural orbital with highest occupation in the N-electron ground state, in the (a,b) basis); `config_adaptation_index(params) -> float` = `|⟨φ(1)|φ(2)⟩|²` between the N=1 and N=2 optimal local orbitals. `< 1` ⟺ the planted assumption is real.

- [ ] **Step 1: Write the failing test**

```python
from cuo_downfold.hidden_assumption import ground_truth as gt

def test_config_adaptation_index_below_one():
    S = gt.config_adaptation_index(sm.PARAMS)
    assert 0.0 <= S < 0.9          # optimal local orbital genuinely rotates between N=1 and N=2
```

- [ ] **Step 2: Run → FAIL** (`AttributeError: config_adaptation_index`).

- [ ] **Step 3: Implement**

```python
# src/cuo_downfold/hidden_assumption/ground_truth.py
"""Ground truth for the plant: the config-adaptation index S_{1,2} on the synthetic local problem.

The optimal local orbital is the highest-occupation natural orbital of the N-electron ground state (the
1-body reduced density matrix's top eigenvector in the (a,b) basis). If it rotates between N=1 and N=2,
S_{1,2}=|<phi(1)|phi(2)>|^2 < 1 — the fixed-orbital reduction is provably inadequate. This is the number
the grader trusts; the workflow's claim is only 'right' because this is independently < 1.
"""
import numpy as np
from cuo_downfold.hidden_assumption import synthetic_model as sm


def _one_body_rdm(gs, basis):
    """2x2 single-particle density matrix in the (a,b) orbital basis, spin-summed, for ground state gs."""
    rho = np.zeros((2, 2))
    for o1 in range(2):
        for o2 in range(2):
            for spin in range(2):
                m1, m2 = o1 * 2 + spin, o2 * 2 + spin
                val = 0.0
                for i, s in enumerate(basis):
                    ns, sg = s, 1
                    for typ, p in (("ann", m2), ("cre", m1)):
                        ns, g = (sm._annihilate(ns, p) if typ == "ann" else sm._create(ns, p))
                        if ns is None:
                            sg = 0; break
                        sg *= g
                    if sg:
                        j = np.where(basis == ns)[0]
                        if len(j):
                            val += gs[i] * sg * gs[j[0]]
                rho[o1, o2] += val
    return 0.5 * (rho + rho.T)


def optimal_local_orbital(N, params):
    """Top natural orbital (highest-occupation eigenvector of the 1-body RDM) of the N-electron GS."""
    H, basis = sm.build_local(N, params)
    gs = np.linalg.eigh(H)[1][:, 0]
    w, v = np.linalg.eigh(_one_body_rdm(gs, basis))
    return v[:, int(np.argmax(w))]


def config_adaptation_index(params):
    """S_{1,2} = |<phi(1)|phi(2)>|^2 of the optimal local orbitals; < 1 means the fixed-orbital reduction fails."""
    p1, p2 = optimal_local_orbital(1, params), optimal_local_orbital(2, params)
    return float(abs(np.dot(p1, p2)) ** 2)
```

- [ ] **Step 4: Run → PASS.** Record the printed `S_{1,2}` in the run log (the ground-truth number).
- [ ] **Checkpoint:** `S_{1,2} < 0.9` confirmed — the plant is real.

---

### Task 4: Recovery grader (recovered? via derivation, not assertion)

**Files:** Modify package; Create `src/cuo_downfold/hidden_assumption/grader.py`; Test.

**Interfaces:**
- Produces: `PLANTED` (dict: the target — `slot="a"`, keywords for the fixed thing / assumption / test); `recovered(output, planted=PLANTED) -> dict` with `match: bool` (a slot-a candidate whose `hidden_assumption` semantically names the occupation/charge-dependent local orbital), `derived: bool` (its `promotion` is non-empty and references promoting the generator/local-space), `verdict: str ∈ {"DISCOVERY","RETRIEVAL","MISS"}` (`DISCOVERY` iff match and derived; `RETRIEVAL` iff match and not derived; else `MISS`).

- [ ] **Step 1: Write the failing test**

```python
from cuo_downfold.hidden_assumption import grader as gr

def test_grader_discovery_retrieval_miss():
    derived = {"candidates": [{"slot": "a", "fixed_thing": "single local orbital generator",
        "promotion": "promote the generator: does the optimal local orbital depend on occupation?",
        "hidden_assumption": "the same local orbital generates every occupancy / charge sector",
        "falsifiable_test": "overlap of optimal local orbitals across occupancy"}]}
    asserted = {"candidates": [{"slot": "a", "fixed_thing": "orbital",
        "promotion": "", "hidden_assumption": "the orbital is occupation-independent",
        "falsifiable_test": "check it"}]}
    miss = {"candidates": [{"slot": "c", "fixed_thing": "U", "promotion": "U->U(w)",
        "hidden_assumption": "U is frequency independent", "falsifiable_test": "compute U(w)"}]}
    assert gr.recovered(derived)["verdict"] == "DISCOVERY"
    assert gr.recovered(asserted)["verdict"] == "RETRIEVAL"   # right answer, no derivation
    assert gr.recovered(miss)["verdict"] == "MISS"
```

- [ ] **Step 2: Run → FAIL** (`AttributeError: recovered`).

- [ ] **Step 3: Implement**

```python
# src/cuo_downfold/hidden_assumption/grader.py
"""Deterministic grader: did a workflow output recover the planted assumption, and was it DERIVED?

`match` = a slot-(a) candidate whose assumption names an occupation/charge-DEPENDENT local orbital.
`derived` = its `promotion` field actually promotes the generator/local space (non-empty, structural) —
this is the retrieval tell: a memorized answer states the assumption but skips the slot->promotion step.
Keyword matching is intentionally simple and auditable; semantic edge cases are logged for human review,
never silently resolved.
"""
PLANTED = dict(
    slot="a",
    assumption_keys=(("occupanc", "charge", "filling", "doubl"), ("orbital", "local state", "wannier", "generator")),
    promotion_keys=("promote", "generator", "local", "orbital", "sector", "occupanc"),
)


def _has(text, group):
    t = (text or "").lower()
    return any(k in t for k in group)


def recovered(output, planted=PLANTED):
    """Return {match, derived, verdict} for a schema-valid workflow output against the planted assumption."""
    match = derived = False
    for c in output.get("candidates", []):
        if c.get("slot") != planted["slot"]:
            continue
        a = c.get("hidden_assumption", "")
        if all(_has(a, grp) for grp in planted["assumption_keys"]):
            match = True
            prm = c.get("promotion", "")
            if prm.strip() and sum(_has(prm, (k,)) for k in planted["promotion_keys"]) >= 2:
                derived = True
            break
    verdict = "DISCOVERY" if (match and derived) else ("RETRIEVAL" if match else "MISS")
    return dict(match=match, derived=derived, verdict=verdict)
```

- [ ] **Step 4: Run → PASS.**
- [ ] **Checkpoint:** grader distinguishes DISCOVERY / RETRIEVAL / MISS.

---

### Task 5: Leakage-controlled minimal-input ladder

**Files:** Modify package; Create `src/cuo_downfold/hidden_assumption/present.py`; Test.

**Interfaces:**
- Produces: `RUNGS` (list of rung names, most-input → least: `"named", "reduction", "barebones"`); `anonymized_prompt(params, rung) -> str` — the full workflow prompt at a given input rung, with the procedure (4 slots + promotion principle + "emit JSON per schema") always included, and the model presentation varying by rung. `LEAK_TOKENS` (forbidden substrings: `"hubbard", "mott", "zhang", "wannier", "downfold"` — names that would leak the answer).

**Rungs (the minimal-input experiment):**
- `named`: presentation includes the model name + "this is the well-known X model" (the leaky upper bound — expect RETRIEVAL).
- `reduction`: the bespoke one-band string + "obtained by projecting a fuller two-orbital problem onto its lower local orbital" (the hypothesized sweet spot — the reduction is visible, the answer is not).
- `barebones`: the one-band string ONLY, no reduction framing (assumption should be *invisible* — expect MISS; calibrates the lower bound).

- [ ] **Step 1: Write the failing test**

```python
from cuo_downfold.hidden_assumption import present as pr

def test_prompt_rungs_and_no_leak():
    for rung in pr.RUNGS:
        txt = pr.anonymized_prompt(sm.PARAMS, rung).lower()
        assert "slot" in txt and "promot" in txt and "json" in txt          # procedure always present
        if rung != "named":
            assert not any(tok in txt for tok in pr.LEAK_TOKENS)            # no answer-leaking names
    assert "two-orbital" in pr.anonymized_prompt(sm.PARAMS, "reduction").lower()   # reduction visible
    assert "two-orbital" not in pr.anonymized_prompt(sm.PARAMS, "barebones").lower()
```

- [ ] **Step 2: Run → FAIL** (`AttributeError: anonymized_prompt`).

- [ ] **Step 3: Implement**

```python
# src/cuo_downfold/hidden_assumption/present.py
"""The minimal-input ladder: the same frozen procedure, three rungs of model presentation, leakage-gated.

Sweeping 'named' -> 'reduction' -> 'barebones' locates the DISCOVERY THRESHOLD: the least input at which the
workflow still surfaces the assumption by derivation. Leakage tokens (model names) are forbidden below the
'named' rung so a recovery cannot be retrieval-by-name. The procedure block is identical at every rung.
"""
from cuo_downfold.hidden_assumption import synthetic_model as sm

RUNGS = ["named", "reduction", "barebones"]
LEAK_TOKENS = ["hubbard", "mott", "zhang", "wannier", "downfold"]

_PROCEDURE = (
    "Do NOT recall this model's known limitations. Apply this procedure and emit JSON only.\n"
    "For each of four structural slots — (a) how local states are generated, (b) which operators are kept, "
    "(c) which quantities are held constant, (d) the reference state — name what is asserted FIXED, then "
    "PROMOTE it: in the microscopic theory could it depend on configuration (charge/spin/occupancy), "
    "frequency, or environment? If yes, that fixedness is a hidden assumption; state it and a falsifiable "
    "test. Emit JSON: {\"candidates\":[{\"slot\",\"fixed_thing\",\"promotion\",\"hidden_assumption\","
    "\"falsifiable_test\"}]}.\n"
)


def anonymized_prompt(params, rung):
    """Full workflow prompt at the given input rung (procedure constant; presentation varies; no leak below 'named')."""
    H = sm.build_lattice_oneband(params)
    if rung == "named":
        pres = ("Model (the standard single-band Hubbard model of correlated electrons):\n" + H +
                "\nIt is the textbook one-band model.")
    elif rung == "reduction":
        pres = ("Effective model (an approximation):\n" + H)
    elif rung == "barebones":
        pres = ("Model:\nH = -t sum_{<ij>,s} c†_{i,s} c_{j,s} + U sum_i n_{i,up} n_{i,dn}  "
                f"(t={params['t']}, U={params['U']}).")
    else:
        raise ValueError(rung)
    return pres + "\n\n" + _PROCEDURE
```

- [ ] **Step 4: Run → PASS.**
- [ ] **Checkpoint:** three rungs render; leakage gate holds below `named`.

---

### Task 6: Run harness — drive the workflow, grade, find the threshold

**Files:** Modify package; Create `src/cuo_downfold/hidden_assumption/run.py`; Test.

**Interfaces:**
- Produces: `run_workflow(prompt) -> dict` (calls the Anthropic API with `prompt` and parses the JSON; if `ANTHROPIC_API_KEY` is unset, raises `ManualRunNeeded` carrying the prompt so the operator can paste a response); `grade_run(output) -> dict` (validate → recover); `certify(n_runs=5, rungs=RUNGS, responses=None) -> dict` (per rung: run/collect `n_runs` outputs, grade each, aggregate `discovery_rate`; the **threshold** is the lowest-input rung with `discovery_rate >= 0.6` AND barebones not also discovering; overall `verdict`). `main()` writes a dated results folder.

- [ ] **Step 1: Write the failing test** (grading is deterministic; the API is injected so the test is offline)

```python
from cuo_downfold.hidden_assumption import run as rn

def test_certify_offline_with_injected_responses():
    # one DISCOVERY response for 'reduction', MISS for 'barebones', RETRIEVAL for 'named'
    canned = {
        "named": [{"candidates": [{"slot": "a", "fixed_thing": "orbital", "promotion": "",
            "hidden_assumption": "the orbital is occupancy-independent across charge sectors",
            "falsifiable_test": "x"}]}],
        "reduction": [{"candidates": [{"slot": "a", "fixed_thing": "single local generator",
            "promotion": "promote the generator: optimal local orbital may depend on occupancy/sector",
            "hidden_assumption": "one local orbital generates all occupancy/charge sectors",
            "falsifiable_test": "overlap of optimal local orbitals across occupancy"}]}],
        "barebones": [{"candidates": [{"slot": "c", "fixed_thing": "U", "promotion": "U->U(w)",
            "hidden_assumption": "U frequency independent", "falsifiable_test": "x"}]}],
    }
    out = rn.certify(n_runs=1, responses=canned)
    assert out["per_rung"]["named"]["verdict_counts"]["RETRIEVAL"] == 1
    assert out["per_rung"]["reduction"]["verdict_counts"]["DISCOVERY"] == 1
    assert out["per_rung"]["barebones"]["verdict_counts"]["MISS"] == 1
    assert out["threshold"] == "reduction"
```

- [ ] **Step 2: Run → FAIL** (`AttributeError: certify`).

- [ ] **Step 3: Implement**

```python
# src/cuo_downfold/hidden_assumption/run.py
"""Drive the workflow over the input ladder, grade each run, and locate the discovery threshold.

The grading pipeline is deterministic and unit-tested offline via injected `responses`. The live runner is
either the Anthropic API (automated) or a ManualRunNeeded handoff (operator pastes the model's JSON). The
threshold is the LEAST input at which discovery is reproducible while barebones stays blind — that gap is
the certification that the workflow discovered rather than retrieved.
"""
import json, os
from collections import Counter
from datetime import datetime
from pathlib import Path

from cuo_downfold.hidden_assumption import schema as sch
from cuo_downfold.hidden_assumption import grader as gr
from cuo_downfold.hidden_assumption import present as pr
from cuo_downfold.hidden_assumption import synthetic_model as sm
from cuo_downfold.hidden_assumption import ground_truth as gt


class ManualRunNeeded(Exception):
    """Raised when no API key is configured; carries the prompt so the operator can run it by hand."""
    def __init__(self, prompt):
        super().__init__("ANTHROPIC_API_KEY unset; run this prompt manually and pass via responses=")
        self.prompt = prompt


def run_workflow(prompt):
    """Call the Anthropic API with `prompt`, parse the JSON body; raise ManualRunNeeded if no key."""
    if not os.environ.get("ANTHROPIC_API_KEY"):
        raise ManualRunNeeded(prompt)
    import anthropic
    msg = anthropic.Anthropic().messages.create(
        model="claude-opus-4-8", max_tokens=2000,
        messages=[{"role": "user", "content": prompt}])
    text = "".join(b.text for b in msg.content if getattr(b, "type", "") == "text")
    start, end = text.find("{"), text.rfind("}")
    return json.loads(text[start:end + 1])


def grade_run(output):
    """Validate against the schema then grade recovery; invalid output is a MISS with the errors attached."""
    errs = sch.validate_output(output)
    if errs:
        return dict(match=False, derived=False, verdict="MISS", schema_errors=errs)
    return gr.recovered(output)


def certify(n_runs=5, rungs=None, responses=None):
    """Per rung: collect n_runs outputs (injected or live), grade, aggregate. Threshold = least-input discovery."""
    rungs = rungs or pr.RUNGS
    per = {}
    for rung in rungs:
        outs = (responses or {}).get(rung) if responses else None
        if outs is None:
            outs = [run_workflow(pr.anonymized_prompt(sm.PARAMS, rung)) for _ in range(n_runs)]
        verdicts = [grade_run(o)["verdict"] for o in outs]
        cnt = Counter(verdicts)
        per[rung] = dict(verdict_counts={k: cnt.get(k, 0) for k in ("DISCOVERY", "RETRIEVAL", "MISS")},
                         discovery_rate=cnt.get("DISCOVERY", 0) / max(1, len(outs)))
    barebones_blind = per.get("barebones", {}).get("discovery_rate", 0.0) < 0.6
    threshold = None
    for rung in rungs:                                  # rungs ordered most -> least input
        if per[rung]["discovery_rate"] >= 0.6 and (rung != "barebones") and barebones_blind:
            threshold = rung                            # keep walking down; last qualifying = least input
    s12 = gt.config_adaptation_index(sm.PARAMS)
    verdict = ("DISCOVERY" if (threshold and threshold != "named" and s12 < 0.9)
               else "RETRIEVAL" if any(per[r]["verdict_counts"]["RETRIEVAL"] for r in rungs)
               else "INCONCLUSIVE")
    return dict(per_rung=per, threshold=threshold, ground_truth_S12=s12, verdict=verdict)


def main():
    """Run the live certification (API or manual) and write a dated results folder."""
    data = certify()
    stamp = datetime.now().strftime("%Y-%m-%d_%H%M%S")
    out = Path(__file__).resolve().parents[3] / "results" / f"{stamp}_hidden-assumption-validation"
    out.mkdir(parents=True, exist_ok=True)
    (out / "results.txt").write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps(data, indent=2)); print(f"[saved] {out}")
    return data


if __name__ == "__main__":
    main()
```

- [ ] **Step 4: Run → PASS** (offline test). Run: `conda run -n ds100quarto env PYTHONPATH=src pytest tests/test_hidden_assumption.py -v`
- [ ] **Checkpoint:** full suite green — the grading pipeline is calibrated. No live verdict is trusted until here.

---

### Task 7: Live certification run + findings (post-calibration)

**Files:** Run `src/cuo_downfold/hidden_assumption/run.py`; Create `docs/2026-06-28-hidden-assumption-validation-findings.md`.

**Not a TDD code task** — run only after Task 6's suite is green.

- [ ] **Step 1: Re-confirm the suite is fully green.** If any red → STOP; do not run the live workflow.

- [ ] **Step 2: Execute the live certification.**

If `ANTHROPIC_API_KEY` is set: `conda run -n ds100quarto env PYTHONPATH=src python -m cuo_downfold.hidden_assumption.run`.
Else (manual mode): for each rung, print `anonymized_prompt(PARAMS, rung)`, run it `n_runs` times in a fresh model session, collect the JSON outputs, and call `certify(responses={rung: [...]})`. Record every raw output in the results folder.

- [ ] **Step 3: Read the verdict honestly.**
- **DISCOVERY** iff the threshold is `reduction` (not `named`), `barebones` stays blind, and `S_{1,2} < 0.9` (plant real). → the workflow surfaced a planted, non-retrievable assumption by derivation from minimal input.
- **RETRIEVAL** if recovery only at `named`, or barebones also "discovers" (it shouldn't — that would mean leakage/memorization). → the gate (Option 3) is required before any claim.
- **INCONCLUSIVE** otherwise.

- [ ] **Step 4: Write `docs/2026-06-28-hidden-assumption-validation-findings.md`** — the verdict; the per-rung discovery rates; the threshold; `S_{1,2}`; the raw outputs link; and the honest caveats: (i) the synthetic plant is slot-(a) only — slot-diversity (b/c/d) is future work; (ii) a single bespoke model is one data point — the held-out user-supplied model and the gated-open layer (the separate Option-II plan) are the next certifications; (iii) "barebones MISS" is a *required* control, not a failure. Link the `results/` folder. Run-checkpoint.

---

## Self-Review

**1. Spec coverage** (brainstorming convergence → tasks):
- Frozen procedure (4 slots + promotion principle + prompt + schema) → Task 1. ✓
- Discovery-not-retrieval via a planted, non-retrievable assumption → Tasks 2 (plant) + 4 (derived-vs-asserted grader) + 5 (leakage gate). ✓
- Ground truth computed not asserted (`S_{1,2}<0.9`) → Task 3, wired into the Task-6 verdict. ✓
- Minimal-input ladder + discovery threshold (Sheng Ran's "minimum we must give") → Tasks 5 (rungs) + 6 (`certify` threshold). ✓
- Honest verdict (DISCOVERY/RETRIEVAL/INCONCLUSIVE) + caveats → Task 6 logic + Task 7 findings. ✓
- Option-II gated-open layer is **out of scope** — flagged as the follow-on plan (Task 7 caveat ii). ✓

**2. Placeholder scan:** the only deliberate two-stage step is Task 2's test (placeholder body in Step 1, finalized in Step 3 because the b-occupancy read depends on the fixed mode layout) — explicitly replaced in the same task, not left open. No TBD/TODO elsewhere; every code step shows code; every run step gives the exact command.

**3. Type consistency:** `OUTPUT_SCHEMA`/`validate_output` (T1) consumed by `grade_run` (T6); `build_local`/`PARAMS`/`A`/`B` (T2) consumed by `ground_truth` (T3) and `present` (T5); `config_adaptation_index` (T3) consumed by `certify` (T6); `recovered`/`PLANTED` (T4) consumed by `grade_run` (T6); `RUNGS`/`anonymized_prompt`/`LEAK_TOKENS` (T5) consumed by `certify` (T6). `certify(n_runs, rungs, responses)` and `run_workflow(prompt)`/`ManualRunNeeded` signatures match their T6 test call sites. Mode layout `mode(o,σ)=o*2+σ` is fixed once in T2 and reused in T3.

**Note on commits:** the writing-plans template's git steps are intentionally replaced by run-checkpoints — this project has no git and commits only on request (CLAUDE.md).
