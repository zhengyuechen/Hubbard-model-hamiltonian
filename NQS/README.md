# NQS demo — neural quantum states vs exact ED on the single-band Hubbard model

A small, **honest** demonstration of running a neural quantum state (NQS) on the single-band square-lattice
Fermi-Hubbard model and checking it against exact diagonalization. The punchline turned out to be a
cautionary one — see [`FINDINGS.md`](FINDINGS.md).

This is the "watch NQS run" companion to the [NQS-at-scale literature review](../docs/2026-06-29-nqs-at-scale-literature-review.md).
It is **single-band only** and says nothing about the three-band Cu-O / firewall question (which has no NQS
template anywhere yet).

## What it actually shows

The original intent was a multi-size scan (4×4 etc.) showing NQS "reaching beyond" the group's 4-site ED.
A debugging campaign found that intent was **unsound as built** ([`FINDINGS.md`](FINDINGS.md)):

- a **plain complex RBM cannot represent** the 2D Hubbard ground state (its *true* variational energy
  plateaus ~49% above exact on 6 sites);
- **stochastic reconfiguration (SR)** drives the RBM to **fool its own Monte-Carlo energy estimator** — the
  sampled energy reads *below* the true ⟨ψ|H|ψ⟩ — producing impossible sub-ground-state numbers and then
  NaN/overflow. The MC value cannot be trusted on its own.

So the script is now a **controlled, fully-validated head-to-head at one reliable size (2×3, 6 sites)**:
exact Lanczos ED vs RBM+SR vs RBM+Adam, **best of 3 seeds**, divergence-guarded, with the **exact
variational energy `⟨ψ|H|ψ⟩`** printed beside every Monte-Carlo number so the MC over-optimism is on the
page (`err(MC)` vs `err(true)`).

Representative result (U/t=8, 2×3): exact = **−2.3108**; **RBM+Adam** stable at E(true) = **−1.17 (~49%
off)** with MC ≈ true (honest sampler); **RBM+SR diverges** on every seed (its pre-divergence transient is
where the MC energy "lies"). No >6-site number is reported — there is no ED to validate it.

## Run it

```bash
~/anaconda3/envs/NQS/bin/python NQS/hubbard_nqs_vs_ed.py
```

Output → [`results.txt`](results.txt).

## Environment

Dedicated conda env **`NQS`** (separate from the project's `ds100quarto`): Python 3.11 + `netket 3.22`
(pulls `jax`, `flax`, `optax`). `conda run` is sandbox-blocked, so call the interpreter directly:
`~/anaconda3/envs/NQS/bin/python`.

## The lesson (for the program)

"NQS as a fresh tool to reach beyond 4-site ED" **does not work naively**. A trustworthy NQS for 2D Hubbard
needs a **fermion-aware ansatz** (Slater–Jastrow / neural backflow), careful optimization, and **energy
validation against exact diagonalization on the small cases** — a research-scale build, not a one-file demo.
This is the hands-on confirmation of the literature review's "2D Hubbard is a ~1–2-digit regime for all
variational methods," and it reinforces the program's core discipline: **don't trust a number that beats ED.**
