# Gate 0 — Dark-Mediated Dynamical Pairing Vertex — Implementation Plan (v3, post-attack-2)

> **For agentic workers:** REQUIRED SUB-SKILL: superpowers:subagent-driven-development or superpowers:executing-plans. Checkbox steps. **This repo is NOT under git** (CLAUDE.md) — each task ends with a **run-checkpoint**, not a commit.

**Goal:** Compute the dark-mediated dynamical d-wave pairing read on Cu₄O₁₂ (N=4 parent, N=5 doped) as a **GS-weighted direct sandwich** — interaction `M_{bb'}(z)=⟨Δ_b†ref|W(z)|Δ_b'†ref⟩`, bubble metric `χ₀=⟨Δ_b†ref|Δ_b'†ref⟩`, read by the generalized eigenproblem `Mφ=λχ₀φ` over `z∈[0,ret_top]` — and return the FROZEN v5 POSITIVE/NULL/MARGINAL verdict, calibration green first.

**Architecture:** One module `src/cuo_downfold/gate0_pairvertex.py`, reusing the audited engine unchanged. `W(z)` (second-order dark interaction) and `W_cross(z)` (Löwdin-orthogonalized cross-check) on the N-particle model space; the pair channel is read by sandwiching `W` between bond-pair states `Δ_b†|ref⟩` built on the **(N−2) model-space ground state** `ref` — so the metric `χ₀=PᵀP` is the **GS-weighted pair bubble** (physical, PSD) and there is **no operator-fit / HS metric** (seam #2 dissolved). Tests are the calibration suite, including a **metric-choice** test that shows the identity/HS metric can flip the verdict.

**Tech Stack:** Python 3, numpy, scipy (`scipy.linalg.eigh` generalized, `scipy.sparse.linalg.eigsh`), pytest, conda env `ds100quarto`, `PYTHONPATH=src`.

**Spec:** [docs/2026-06-28-direction2-gate0-pair-susceptibility-preregistration.md](../2026-06-28-direction2-gate0-pair-susceptibility-preregistration.md) (FROZEN v5).

## Global Constraints

- **Reuse unchanged:** `phase2_decompose.project`, `phase2_hunt.{zr_wannier,spin_lift,HS}`, `models.clusters.{make_basis,_create,_annihilate}`, `harness.embedded_block`. No edits there.
- **Interaction (v5):** `W(z)=Σ_{d∈dark} E_d²|A_d⟩⟨A_d|/(z−ε_d)`; `E_d=w[d]`, `ε_d=w[d]−w[0]`.
- **Cross-check (v5):** `W_cross(z)` = Löwdin-orthogonalized recompute, `Ã_d=(I−P_ret)A_d`, **gated on `min-eig(AᵣᵀAᵣ)`** (W-1). Asserts symmetry **agreement** at small overlap *and* **disagreement** when stripping flips the channel (W-2).
- **Read (v5):** pair states `P=[Δ_b†|ref⟩]` (`ref`=(N−2) model-space GS); `M=PᵀWP`, `χ₀=PᵀP`; generalized eigenproblem `Mφ=λχ₀φ`; `λ_x=(g_x·M·g_x)/(g_x·χ₀·g_x)`; `D̃=(λ_d−λ_s)/(|λ_d|+|λ_s|)`; gate `min-eig(χ₀)`. **No lstsq, no HS metric.**
- **Window (v5):** `z∈[0,ret_top]`; verdict from a **regression slope + monotonicity**, not endpoints.
- **Metric-choice calibration:** every cluster run reports the verdict under the **physical bubble χ₀** and under the **identity** metric; a flip is surfaced, not hidden.
- **Calibration green before verdict.** **No git** — run-checkpoints. Fixed N∈{4,5} (pair ops use N−2 internally).
- **Bonds:** `BONDS=[(0,1),(2,3),(0,2),(1,3)]`; `G_D=[+1,+1,−1,−1]`; `G_S=[+1,+1,+1,+1]`. Docstrings on every function. Results → `results/<YYYY-MM-DD>_<HHMMSS>_gate0-pairvertex/`.

---

### Task 0: Environment preflight

- [ ] **Step 1:** `conda run -n ds100quarto python -c "import numpy,scipy,pytest; from scipy.linalg import eigh; print(numpy.__version__,scipy.__version__)"` → versions, no ImportError. **If pytest missing / version mismatch: STOP, ask the user before installing.**
- [ ] **Step 2:** confirm engine imports: `conda run -n ds100quarto python -c "import sys;sys.path.insert(0,'src');from cuo_downfold.phase2_decompose import project;from cuo_downfold.phase2_hunt import HS,zr_wannier,spin_lift;from cuo_downfold.harness import embedded_block;from cuo_downfold.models.clusters import make_basis,_create,_annihilate;print('ok')"` → `ok`.
- [ ] **Checkpoint:** both succeed; record versions.

---

### Task 1: Manifold split (+ report dropped weight)

**Files:** Create `src/cuo_downfold/gate0_pairvertex.py`; Test `tests/test_gate0.py`.
**Interfaces:** `split_manifold(w, A, ret_hi=0.5, ret_lo=0.1) -> dict{retained,dark,unassigned:list[int]; E0,float; eps,ndarray; ret_top,gap,dropped_weight:float}`.

- [ ] **Step 1: Failing test**

```python
# tests/test_gate0.py
import numpy as np, pytest
from math import comb
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project
from cuo_downfold import gate0_pairvertex as g0

@pytest.fixture(scope="module")
def proj5():
    W, _ = zr_wannier(HS); w, A = project(5, spin_lift(W)); return w, A

def test_split_clean_gap_and_dropped(proj5):
    w, A = proj5; s = g0.split_manifold(w, A)
    assert s["retained"] and s["dark"] and s["gap"] > 0
    assert min(s["eps"][j] for j in s["dark"]) > s["ret_top"]
    assert s["dropped_weight"] >= 0.0
```

- [ ] **Step 2: Run → FAIL** (`AttributeError`). `conda run -n ds100quarto env PYTHONPATH=src pytest tests/test_gate0.py::test_split_clean_gap_and_dropped -v`
- [ ] **Step 3: Implement**

```python
# src/cuo_downfold/gate0_pairvertex.py
"""Gate 0 — dark-mediated dynamical d-wave pairing read on Cu4O12 (FROZEN v5 spec).

Restores the frequency dependence the static one-band downfold deletes. The pair channel is read by
sandwiching the dark-block interaction W(z) between bond-pair states built on the (N-2) ground state, so
the metric is the GS-weighted pair bubble (physical), via the generalized eigenproblem M phi = lambda chi0
phi. Reads are scale-invariant; the cross-check is the Lowdin-orthogonalized recompute (NOT a Green's-
function H_eff difference, which is first-order; NOT an HS-operator metric, which is GS-independent).
"""
import numpy as np
from math import comb
from scipy.linalg import eigh as geigh
from cuo_downfold.models.clusters import make_basis, _create, _annihilate

BONDS = [(0, 1), (2, 3), (0, 2), (1, 3)]
G_D = np.array([+1.0, +1.0, -1.0, -1.0]); G_S = np.array([+1.0, +1.0, +1.0, +1.0])

def split_manifold(w, A, ret_hi=0.5, ret_lo=0.1):
    """Split the low-energy manifold by one-band weight into retained / dark / unassigned.

    ret=(A**2).sum(0) is each exact state's one-band weight. Dark (ret<ret_lo) are the deleted CT states
    Gate 0 restores; gap is their clean separation above the retained band. The unassigned band's total
    weight is reported (never silently dropped).
    """
    w = np.asarray(w, float); ret = (np.asarray(A, float) ** 2).sum(0)
    E0 = float(w[0]); eps = w - E0
    retained = [j for j in range(len(w)) if ret[j] > ret_hi]
    dark = [j for j in range(len(w)) if ret[j] < ret_lo]
    unassigned = [j for j in range(len(w)) if ret_lo <= ret[j] <= ret_hi]
    ret_top = max((eps[j] for j in retained), default=0.0)
    onset = min((eps[j] for j in dark), default=float("inf"))
    return dict(retained=retained, dark=dark, unassigned=unassigned, E0=E0, eps=eps,
                ret_top=float(ret_top), gap=float(onset - ret_top),
                dropped_weight=float(sum(ret[j] for j in unassigned)))
```

- [ ] **Step 4: Run → PASS** (record `ret_top`, `gap`, `dropped_weight`).
- [ ] **Checkpoint:** suite green.

---

### Task 2: Second-order `W(z)` + z=0 `embedded_block` anchor

**Interfaces:** `w_second_order(w, A, dark_idx, z) -> ndarray (M,M)`.

- [ ] **Step 1: Failing test**

```python
from cuo_downfold.harness import embedded_block
def test_w_second_order_z0_matches_embedded():
    rng = np.random.default_rng(0); M = 6; A_d = rng.standard_normal(M)
    E0, E_d = -3.7, -1.2; w = np.array([E0, E_d]); A = np.column_stack([rng.standard_normal(M), A_d])
    Wz0 = g0.w_second_order(w, A, [1], 0.0)
    assert np.allclose(Wz0, -np.outer(E_d*A_d, E_d*A_d)/(E_d-E0), atol=1e-10)
```

- [ ] **Step 2: Run → FAIL.**
- [ ] **Step 3: Implement**

```python
def w_second_order(w, A, dark_idx, z):
    """Second-order interaction generated by the dark block (locked v5): sum_d E_d^2 |A_d><A_d|/(z-eps_d).

    Reduces to embedded_block's -|w><w|/G at z=0 (coupling <m|H|d>=E_d A_d(m)). z stays below the dark
    onset so the resolvent is pole-free. The absolute-E_d prefactor is a near-uniform scale the
    scale-invariant read ignores; w_cross guards residual reweighting.
    """
    w = np.asarray(w, float); A = np.asarray(A, float); E0 = float(w[0]); M = A.shape[0]
    Wz = np.zeros((M, M))
    for d in dark_idx:
        Ad = A[:, d]; Wz += (w[d]**2) * np.outer(Ad, Ad) / (z - (w[d]-E0))
    return 0.5 * (Wz + Wz.T)
```

- [ ] **Step 4: Run → PASS.** **Checkpoint:** suite green.

---

### Task 3: Bond pair operators, pair states, (N−2) reference

**Interfaces:**
- `bond_pair_annihilate(N, bond) -> ndarray (M2,M)`: `Δ_{ij}=c_{i↑}c_{j↓}−c_{i↓}c_{j↑}`, N→N−2.
- `pair_states(N, ref) -> ndarray (M,4)`: columns `Δ_b†|ref⟩` for `b∈BONDS`, `ref∈R^{M2}`.
- `nm2_reference(N) -> (ref: ndarray(M2), weight: float)`: model-space (N−2) ground state, normalized; `weight`=‖A₂[:,0]‖² (gate if small — a dark N−2 GS).

- [ ] **Step 1: Failing tests**

```python
def test_pair_states_and_annihilate():
    N = 5; M2 = comb(8, N-2)
    ref = np.zeros(M2); ref[0] = 1.0
    P = g0.pair_states(N, ref)
    assert P.shape == (comb(8, N), 4)
    # column b equals Δ_b† ref = bond_pair_annihilate(N,b).T @ ref
    assert np.allclose(P[:, 0], g0.bond_pair_annihilate(N, g0.BONDS[0]).T @ ref)

def test_nm2_reference_is_physical(proj5):
    ref, wt = g0.nm2_reference(5)
    assert ref.shape == (comb(8, 3),) and abs(np.linalg.norm(ref) - 1.0) < 1e-9 and wt > 0.1
```

- [ ] **Step 2: Run → FAIL.**
- [ ] **Step 3: Implement**

```python
def _apply_string(state, ops):
    s, sg = state, 1
    for typ, p in reversed(ops):
        s2, g = (_annihilate(s, p) if typ == "ann" else _create(s, p))
        if s2 is None:
            return None, 0
        s, sg = s2, sg*g
    return s, sg

def bond_pair_annihilate(N, bond):
    """Inter-site singlet pair annihilation Δ_{ij}=c_i↑ c_j↓ - c_i↓ c_j↑ : N -> N-2 dets (C(8,N-2) x C(8,N))."""
    i, j = bond; src, _ = make_basis(8, N); dst, dst_index = make_basis(8, N-2)
    Mat = np.zeros((len(dst), len(src)))
    terms = [(+1.0, [("ann", 2*i), ("ann", 2*j+1)]), (-1.0, [("ann", 2*i+1), ("ann", 2*j)])]
    for col, s in enumerate(src):
        for amp, ops in terms:
            ns, sg = _apply_string(s, ops)
            if ns is not None and ns in dst_index:
                Mat[dst_index[ns], col] += amp*sg
    return Mat

def pair_states(N, ref):
    """The 4 bond-pair states Δ_b†|ref⟩ as columns in the N-particle model space (ref an (N-2) model state)."""
    return np.column_stack([bond_pair_annihilate(N, b).T @ np.asarray(ref, float) for b in BONDS])

def nm2_reference(N):
    """Model-space ground state of the (N-2) sector (the pairing reference), normalized; + its one-band weight.

    Pair states must be Δ_b†|ref> with ref an (N-2) state (W lives in the N-particle model space). Using the
    (N-2) ground state makes chi0 = <Δ_b†ref|Δ_b'†ref> the GS-weighted pair bubble. weight<~0.1 => the (N-2)
    GS is itself dark (gate).
    """
    from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
    from cuo_downfold.phase2_decompose import project
    W, _ = zr_wannier(HS); w2, A2 = project(N-2, spin_lift(W))
    ref = A2[:, 0]; nrm = float(np.linalg.norm(ref))
    return ref/nrm, nrm**2
```

- [ ] **Step 4: Run → PASS.** **Checkpoint:** suite green.

---

### Task 4: Direct sandwich `M(z)`, bubble metric `χ₀`

**Interfaces:** `pair_sandwich(Wz, P) -> (Mmat: ndarray(4,4), chi0: ndarray(4,4))` with `Mmat=PᵀWzP`, `chi0=PᵀP`.

- [ ] **Step 1: Failing test**

```python
def test_pair_sandwich_shapes_and_psd():
    N = 5; M2 = comb(8, N-2); ref = np.zeros(M2); ref[0] = 1.0
    P = g0.pair_states(N, ref); Wz = np.eye(comb(8, N))
    Mmat, chi0 = g0.pair_sandwich(Wz, P)
    assert Mmat.shape == (4, 4) and chi0.shape == (4, 4)
    assert np.allclose(chi0, chi0.T) and np.linalg.eigvalsh(chi0).min() > -1e-9   # bubble is PSD
```

- [ ] **Step 2: Run → FAIL.**
- [ ] **Step 3: Implement**

```python
def pair_sandwich(Wz, P):
    """Pair-channel sandwich: interaction M=P^T W P and GS-weighted bubble metric chi0=P^T P (both 4x4).

    P columns are the bond-pair states Δ_b†|ref>. chi0 is the physical pair-state overlap (the bubble),
    PSD by construction; M is the pairing interaction in the same basis. The read is the generalized
    eigenproblem M phi = lambda chi0 phi -- self-consistent (same reference both sides), no operator fit.
    """
    P = np.asarray(P, float); Wz = np.asarray(Wz, float)
    Mmat = P.T @ Wz @ P
    return 0.5*(Mmat + Mmat.T), P.T @ P
```

- [ ] **Step 4: Run → PASS.** **Checkpoint:** suite green.

---

### Task 5: Metric-correct classifier + metric-choice (flip) calibration

**Interfaces:** `classify(Mmat, chi0) -> dict{lam_lead,d_overlap,s_overlap,symmetry,Dtilde,min_eig_chi0}`. Generalized eigenproblem `Mφ=λχ₀φ`; overlaps and `λ_x` in the `χ₀` metric. Seam-#3 thresholds: `"d"` iff `d_overlap>0.6 and >s_overlap` (sym. for `"s"`).

- [ ] **Step 1: Failing test** (the metric flips the verdict — the F-B/v5 calibration)

```python
def test_classify_metric_flips_verdict():
    gd, gs = g0.G_D, g0.G_S
    Pd = np.outer(gd, gd)/(gd@gd); Ps = np.outer(gs, gs)/(gs@gs)
    chi0 = np.eye(4) + (0.1-1)*Pd + (3.0-1)*Ps           # bubble: d light, s heavy (channel-dependent)
    def oS(g): return np.outer(chi0@g, chi0@g)/(g@chi0@g)
    M = -2.0*oS(gd) - 0.3*oS(gs)
    assert g0.classify(M, chi0)["symmetry"] == "d" and g0.classify(M, chi0)["min_eig_chi0"] > 0
    assert g0.classify(M, np.eye(4))["symmetry"] == "s"   # identity/HS metric flips the verdict
```

- [ ] **Step 2: Run → FAIL.**
- [ ] **Step 3: Implement**

```python
def classify(Mmat, chi0):
    """Metric-correct pairing read: generalized eigenproblem M phi = lambda chi0 phi (FROZEN v5).

    chi0 is the GS-weighted pair bubble; the most-negative generalized eigenvalue is the most-attractive
    channel, and its chi0-overlap with g_d/g_s classifies symmetry. lambda_x and D̃ use the chi0 metric.
    Caller gates on min_eig_chi0 (a near-singular bubble => an unsupported channel => MARGINAL).
    """
    Mmat = np.asarray(Mmat, float); chi0 = np.asarray(chi0, float)
    mineig = float(np.linalg.eigvalsh(chi0).min())
    evals, evecs = geigh(Mmat, chi0)
    k = int(np.argmin(evals)); phi = evecs[:, k]
    def ov(g): return float((phi@chi0@g)**2 / ((phi@chi0@phi)*(g@chi0@g)))
    d_ov, s_ov = ov(G_D), ov(G_S)
    lam_d = float(G_D@Mmat@G_D)/float(G_D@chi0@G_D); lam_s = float(G_S@Mmat@G_S)/float(G_S@chi0@G_S)
    den = abs(lam_d)+abs(lam_s); Dt = (lam_d-lam_s)/den if den > 1e-15 else 0.0
    sym = "d" if (d_ov > 0.6 and d_ov > s_ov) else ("s" if (s_ov > 0.6 and s_ov > d_ov) else "mixed")
    return dict(lam_lead=float(evals[k]), vec_lead=phi, d_overlap=d_ov, s_overlap=s_ov,
                symmetry=sym, Dtilde=float(Dt), min_eig_chi0=mineig)
```

- [ ] **Step 4: Run → PASS.** **Checkpoint:** suite green.

---

### Task 6: `w_cross` (Löwdin) + W-1 Gram gate + F-A agreement + W-2 disagreement + neg-semidef

**Interfaces:**
- `retained_gram_min_eig(A, ret_idx) -> float` (the W-1 conditioning number `min-eig(AᵣᵀAᵣ)`).
- `w_cross(w, A, ret_idx, dark_idx, z) -> ndarray (M,M)`.
- `symmetry_agrees(M_a, M_b, chi0) -> bool`.

- [ ] **Step 1: Failing tests** (F-A clean-limit agreement; W-2 stripping flips → disagreement flagged; `W⪯0`)

```python
def test_w_cross_agrees_small_overlap():
    rng = np.random.default_rng(4); M = 12
    Ar = rng.standard_normal((M, 2)); Pr = Ar@np.linalg.pinv(Ar.T@Ar)@Ar.T
    Ad = (np.eye(M)-Pr)@rng.standard_normal((M, 2)) + 1e-3*(Ar@rng.standard_normal((2, 2)))
    A = np.column_stack([Ar, Ad]); w = np.array([-5.0, -4.7, -2.0, -1.6])
    Wso = g0.w_second_order(w, A, [2, 3], 0.3); Wc = g0.w_cross(w, A, [0, 1], [2, 3], 0.3)
    assert np.linalg.norm(Wc-Wso)/np.linalg.norm(Wso) < 0.05            # F-A clean-limit anchor

def test_w_cross_flags_disagreement_when_stripping_flips():
    N = 4; M2 = comb(8, N-2); ref = np.zeros(M2); ref[0] = 1.0
    P = g0.pair_states(N, ref); ps = P@g0.G_S; pd = P@g0.G_D
    A_r = ps/np.linalg.norm(ps)
    A_d = 0.05*pd/np.linalg.norm(pd) + 1.0*A_r            # full A_d s-dominated; stripped ~ d
    A = np.column_stack([A_r, A_d]); w = np.array([-5.0, -2.0])
    _, chi0 = g0.pair_sandwich(g0.w_second_order(w, A, [1], 0.3), P)
    Mso, _ = g0.pair_sandwich(g0.w_second_order(w, A, [1], 0.3), P)
    Mcr, _ = g0.pair_sandwich(g0.w_cross(w, A, [0], [1], 0.3), P)
    assert not g0.symmetry_agrees(Mso, Mcr, chi0)         # cross-check CAN disagree (W-2)

def test_w_negative_semidefinite_below_onset(proj5):
    w, A = proj5; s = g0.split_manifold(w, A)
    assert np.linalg.eigvalsh(g0.w_second_order(w, A, s["dark"], 0.5*s["ret_top"])).max() < 1e-8
```

(If `ref[0]` makes `ps` or `pd` vanish, pick another `ref[k]`; the construction only needs an s-dominated full `A_d` whose stripped part is d — noted inline.)

- [ ] **Step 2: Run → FAIL.**
- [ ] **Step 3: Implement**

```python
def retained_gram_min_eig(A, ret_idx):
    """W-1 conditioning number: min eigenvalue of the retained footprint Gram AᵣᵀAᵣ (near-0 => collinear)."""
    Ar = np.asarray(A, float)[:, list(ret_idx)]
    return float(np.linalg.eigvalsh(Ar.T @ Ar).min())

def w_cross(w, A, ret_idx, dark_idx, z):
    """Lowdin-orthogonalized second-order cross-check (F-A): tilde A_d = (I - P_ret) A_d before the term.

    P_ret projects onto span{A_r : retained}; removing it leaves the genuinely-new dark contribution.
    Agrees with w_second_order as overlap -> 0. Conditioning of AᵣᵀAᵣ is the caller's gate (W-1). Replaces
    the v1-plan z S - G^{-1} difference (a first-order object).
    """
    w = np.asarray(w, float); A = np.asarray(A, float); E0 = float(w[0]); M = A.shape[0]
    Ar = A[:, list(ret_idx)]; P_ret = Ar @ np.linalg.pinv(Ar.T @ Ar) @ Ar.T; Q = np.eye(M) - P_ret
    Wc = np.zeros((M, M))
    for d in dark_idx:
        Ad = Q @ A[:, d]; Wc += (w[d]**2) * np.outer(Ad, Ad) / (z - (w[d]-E0))
    return 0.5*(Wc + Wc.T)

def symmetry_agrees(M_a, M_b, chi0):
    """True iff two interaction matrices share a leading-symmetry label under the bubble metric chi0."""
    return classify(M_a, chi0)["symmetry"] == classify(M_b, chi0)["symmetry"]
```

- [ ] **Step 4: Run → PASS.** **Checkpoint:** suite green (F-A agreement *and* W-2 disagreement both calibrated).

---

### Task 7: End-to-end planted-d-wave calibration (H-F, full chain incl. split)

- [ ] **Step 1: Failing test** (a small-weight dark state aligned with the d-wave pair direction flows `split→W→sandwich→classify` to `"d"`)

```python
def test_endtoend_planted_dwave():
    N = 4; M2 = comb(8, N-2); ref = np.zeros(M2); ref[0] = 1.0
    P = g0.pair_states(N, ref); pd = P @ g0.G_D
    if np.linalg.norm(pd) < 1e-9:
        ref = np.zeros(M2); ref[1] = 1.0; P = g0.pair_states(N, ref); pd = P @ g0.G_D
    A_d = np.sqrt(0.06) * pd/np.linalg.norm(pd)          # ret=0.06<0.1 -> split labels it dark
    MN = comb(8, N); Ar = np.zeros((MN, 2)); Ar[1, 0] = 0.9; Ar[2, 1] = 0.9   # ret=0.81>0.5 retained
    A = np.column_stack([Ar, A_d]); w = np.array([-5.0, -4.8, -2.0])
    s = g0.split_manifold(w, A); assert s["dark"] == [2]
    z = 0.5*s["ret_top"] if s["ret_top"] > 0 else 0.4
    Mmat, chi0 = g0.pair_sandwich(g0.w_second_order(w, A, s["dark"], z), P)
    c = g0.classify(Mmat, chi0)
    assert c["symmetry"] == "d" and c["min_eig_chi0"] > 0
```

- [ ] **Step 2: Run → FAIL** (any wrong piece breaks the planted recovery — the integration gate).
- [ ] **Step 3:** No new code; passes once Tasks 1–6 are correct. If it fails, debug the *chain wiring* (systematic-debugging).
- [ ] **Step 4: Run → PASS.** **Checkpoint:** the instrument chain is calibrated end-to-end.

---

### Task 8: Driver — window, slope-trend, cross-check, metric-choice report

**Interfaces:** `gate0(N, n_z=21) -> dict{N,zgrid,symmetry,Dtilde,gf_agree,verdict,gap,ret_top,dropped_weight,min_eig_chi0,gram_min_eig,nm2_weight,verdict_identity}`. `main()` runs N=4,5.

**Verdict (v5):** `POSITIVE` iff symmetry `"d"` across the upper half **and** `D̃` slope`·ret_top>0.05` with no major reversal (monotone-ish) **and** all `gf_agree` **and** `min_eig_chi0`, `gram_min_eig`, `nm2_weight` all healthy. `NULL` iff `"s"/"mixed"` over the window **or** `|slope·ret_top|≤0.05`. `MARGINAL` otherwise, or any conditioning gate red, or `dropped_weight` exceeds total dark weight. `verdict_identity` (same logic, identity metric) is reported for the metric-choice flip.

- [ ] **Step 1: Failing test**

```python
def test_gate0_runs_and_verdicts(proj5):
    out = g0.gate0(5, n_z=11)
    assert out["verdict"] in {"POSITIVE", "NULL", "MARGINAL"}
    assert out["zgrid"][0] == 0.0 and out["zgrid"][-1] <= out["ret_top"] + 1e-12
    assert "verdict_identity" in out          # metric-choice sensitivity is surfaced
```

- [ ] **Step 2: Run → FAIL.**
- [ ] **Step 3: Implement**

```python
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project

def _verdict(sym, Dt, zgrid, agree, healthy):
    """POSITIVE/NULL/MARGINAL from the symmetry trajectory + D̃ slope across the window (v5)."""
    n = len(sym); upper = sym[(n+1)//2:]
    slope = float(np.polyfit(zgrid, Dt, 1)[0]) if zgrid[-1] > 0 else 0.0
    span = slope * (zgrid[-1] - zgrid[0]); reversal = float(np.min(np.diff(Dt))) if n > 1 else 0.0
    if all(t == "d" for t in upper) and span > 0.05 and reversal > -0.05 and all(agree) and healthy:
        return "POSITIVE"
    if (set(sym) <= {"s", "mixed"}) or abs(span) <= 0.05:
        return "NULL"
    return "MARGINAL"

def gate0(N, n_z=21):
    """Run Gate 0 at filling N: GS-weighted sandwich read over z in [0, ret_top]; verdict from the trend."""
    W, _ = zr_wannier(HS); w, A = project(N, spin_lift(W)); s = split_manifold(w, A)
    ref, nm2_w = nm2_reference(N); P = pair_states(N, ref)
    gram = retained_gram_min_eig(A, s["retained"])
    zgrid = np.linspace(0.0, s["ret_top"], n_z)
    sym, Dt, agree, chi0min = [], [], [], None
    sym_id, Dt_id = [], []
    for z in zgrid:
        Mso, chi0 = pair_sandwich(w_second_order(w, A, s["dark"], z), P); chi0min = float(np.linalg.eigvalsh(chi0).min())
        c = classify(Mso, chi0); sym.append(c["symmetry"]); Dt.append(c["Dtilde"])
        Mcr, _ = pair_sandwich(w_cross(w, A, s["retained"], s["dark"], z), P)
        agree.append(symmetry_agrees(Mso, Mcr, chi0))
        cid = classify(Mso, np.eye(4)); sym_id.append(cid["symmetry"]); Dt_id.append(cid["Dtilde"])
    Dt = np.array(Dt)
    healthy = (chi0min > 1e-6) and (gram > 1e-6) and (nm2_w > 0.1) and (s["dropped_weight"] <= sum((A[:, j]**2).sum() for j in s["dark"]))
    verdict = _verdict(sym, Dt, zgrid, agree, healthy)
    if not healthy or not all(agree):
        verdict = "MARGINAL"
    verdict_id = _verdict(sym_id, np.array(Dt_id), zgrid, [True]*n_z, True)
    return dict(N=N, zgrid=zgrid, symmetry=sym, Dtilde=Dt, gf_agree=agree, verdict=verdict,
                gap=s["gap"], ret_top=s["ret_top"], dropped_weight=s["dropped_weight"],
                min_eig_chi0=chi0min, gram_min_eig=gram, nm2_weight=nm2_w, verdict_identity=verdict_id)

def main():
    """Run Gate 0 at N=4 (parent) and N=5 (doped); print and return the report."""
    L = ["GATE 0 — dark-mediated dynamical d-wave pairing read (Cu4O12 @ HS) — GS-weighted sandwich, z in [0,ret_top]",
         "=" * 104]
    for N, lab in ((4, "parent"), (5, "doped")):
        r = gate0(N)
        L += [f"\nN={N} ({lab}): ret_top={r['ret_top']:.3f} gap={r['gap']:.3f} dropped_wt={r['dropped_weight']:.3f} "
              f"min_eig(chi0)={r['min_eig_chi0']:.2e} gram={r['gram_min_eig']:.2e} nm2_wt={r['nm2_weight']:.2f}",
              f"   symmetry: {r['symmetry']}",
              f"   D̃: {r['Dtilde'][0]:+.3f} -> {r['Dtilde'][-1]:+.3f}  GF-agree={all(r['gf_agree'])}",
              f"   VERDICT (bubble metric): {r['verdict']}   [identity-metric would say: {r['verdict_identity']}]"]
    text = "\n".join(L); print(text); return text

if __name__ == "__main__":
    main()
```

- [ ] **Step 4: Run the full suite → PASS** (calibration-green gate). `conda run -n ds100quarto env PYTHONPATH=src pytest tests/test_gate0.py -v`
- [ ] **Checkpoint:** every calibration + end-to-end test green.

---

### Task 9: Run + dated results + findings (run-checkpoints, no git)

- [ ] **Step 1:** re-run suite; confirm fully green. Any red → STOP, no cluster read.
- [ ] **Step 2:** run into a dated folder:

```bash
RUN="results/$(date +%Y-%m-%d_%H%M%S)_gate0-pairvertex"; mkdir -p "$RUN"
conda run -n ds100quarto env PYTHONPATH=src python -m cuo_downfold.gate0_pairvertex | tee "$RUN/results.txt"
```

- [ ] **Step 3:** write `docs/2026-06-28-direction2-gate0-findings.md` — verdict per filling (**under the bubble metric AND the identity metric**, so the metric-sensitivity is on the record); symmetry trajectory + `D̃` slope; `gf_agree`; conditioning numbers (`min_eig_chi0`, `gram_min_eig`, `nm2_weight`); `dropped_weight`; seam-#3 thresholds; honest read per FROZEN v5 (NULL → upgrades the cuprate negative static→dynamical; POSITIVE → *licenses* Stage 1–2, not pairing, finite-cluster caveat; MARGINAL → name the resolving computation). Note the η-convergence substitution (direct spectral sum; guarded by the window cap + neg-semidef). Link `results/`.
- [ ] **Checkpoint:** results + findings exist; findings verdict matches `results.txt`.

---

## Self-Review

**1. Spec coverage (FROZEN v5 → tasks):** `W(z)`→T2 (z=0 anchor); `W_cross`+W-1 Gram gate→T6 (F-A agreement *and* W-2 disagreement); GS-weighted sandwich `M`,`χ₀`→T3/T4; generalized eigenproblem + `min-eig(χ₀)`→T5 (+ metric-flip calibration); physical window + slope-trend→T8; end-to-end planted symmetry→T7 (H-F); metric-choice report (bubble vs identity)→T8/T9; dropped-weight + conditioning gates→T1/T6/T8; env preflight→T0; no-git run-checkpoints→all. η-convergence N/A (direct sum) → window-cap + neg-semidef, flagged for findings. **Seam #2 (lstsq/HS) is dissolved** — no `pair_scatter_op`/`pair_vertex`/`pair_metric`.

**2. Placeholder scan:** no TBD/TODO; every code step shows code; T6/T7 document the `ref` adjustment inline.

**3. Type consistency:** `split_manifold` keys consistent in T6/T8; `pair_states(N,ref)`/`nm2_reference(N)`/`pair_sandwich(Wz,P)→(M,χ₀)`/`classify(M,χ₀)` signatures match all call sites (T4–T8); `w_second_order`/`w_cross` signatures match; `BONDS/G_D/G_S` defined once; `geigh` imported once.

**Known residuals to watch at execution:** (a) T6/T7 depend on the synthetic `ref` determinant giving non-vanishing `ps`/`pd` — inline fallback provided; (b) the (N−2) reference is the GS — if a broader reference is later wanted it's localized to `nm2_reference`; (c) `geigh` needs `χ₀` positive-definite — the `min_eig_chi0` gate catches the singular case and routes to MARGINAL rather than crashing (verify `geigh` raises vs warns on a semidefinite `χ₀` during T5 and clamp if needed).
