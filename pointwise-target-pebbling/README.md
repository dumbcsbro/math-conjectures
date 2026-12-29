# Pointwise Multi-Target Graph Pebbling Disproof ($D = e_0 + e_1 + e_2$)

Self-contained disproof of the **Pointwise Weak** and **Pointwise Strong (Unassisted / General)** Multi-Target Graph Pebbling Conjectures for $D = e_0 + e_1 + e_2$ — **no orchestration harness code required**.

Read the full preprint first: **[`POINTWISE_TARGET_DISPROOF.pdf`](POINTWISE_TARGET_DISPROOF.pdf)** (LaTeX source: [`POINTWISE_TARGET_DISPROOF.tex`](POINTWISE_TARGET_DISPROOF.tex), summary: [`POINTWISE_TARGET_DISPROOF.md`](POINTWISE_TARGET_DISPROOF.md)).

> **Scope note:** This refutes the **pointwise** conjectures (fixed configuration $C$). It does **not** refute the strictly weaker **extremal** Target Pebbling Conjecture $\pi(G, D) \le \max_{r \in T} \pi(G, |D| e_r)$, which remains open.

## Contents

- `POINTWISE_TARGET_DISPROOF.pdf` / `POINTWISE_TARGET_DISPROOF.tex` / `POINTWISE_TARGET_DISPROOF.md` — complete 6-page preprint (dyadic forest bases, Auxiliary-Pebble Peeling Theorem, rank-1 cut elimination, Chvátal rank-2 refutations at $n = 10, 12, 15, 17, 18$, and HiGHS presolve pitfall).
- `DisprovePointwiseTarget.lean` — zero-dependency pure Lean 4 core formalization of the minimal $n = 15, |E| = 21, \sum C = 12$ counterexample (`CERT-N15-WEAK`), kernel-verified under **Lean 4.37.1** (`exit 0`, zero errors, zero warnings, no `sorry`, only standard axioms `[propext, Classical.choice, Quot.sound]`).
- `disprove_conjecture.py` — standalone exact `Fraction` + pure-integer exhaustion verification script for both `CERT-N15-WEAK` (`n = 15`, 64 zero-loss states) and `CERT-N18-PRIV` (`n = 18`, 729 zero-loss states), with optional SciPy HiGHS (`presolve=False`) cross-check.

## Quick Verification

```powershell
# Lean 4 kernel verification (pure Lean 4 core, no Mathlib needed)
lean DisprovePointwiseTarget.lean

# Standalone Python exact rational + integer exhaustion check
python disprove_conjecture.py
```

## Requirements

- **Lean verification:** Lean 4 (`v4.37.1` tested; zero external packages).
- **Python verification:** Python `>= 3.11` (standard library only; optional `numpy` + `scipy` for HiGHS cross-check with `presolve=False`).
