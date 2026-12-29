# Pointwise Multi-Target Graph Pebbling Disproof ($D = e_0 + e_1 + e_2$)

Self-contained disproof of the **Pointwise Weak** and **Pointwise Strong (Unassisted / General)** Multi-Target Graph Pebbling Conjectures for $D = e_0 + e_1 + e_2$ — **no orchestration harness code required**.

Read the full preprint first: **[`POINTWISE_TARGET_DISPROOF.pdf`](POINTWISE_TARGET_DISPROOF.pdf)** (LaTeX source: [`POINTWISE_TARGET_DISPROOF.tex`](POINTWISE_TARGET_DISPROOF.tex), summary: [`POINTWISE_TARGET_DISPROOF.md`](POINTWISE_TARGET_DISPROOF.md)).

> **Scope note & independent context:** This work refutes the **pointwise** conjectures (fixed configuration $`C`$). The strictly weaker **extremal** Target Pebbling Conjecture $`\pi(G, D) \le \max_{r \in T} \pi(G, |D| e_r)`$ was recently refuted independently by William Lundberg ([Hexagon `2612.08613v2`](https://hexagonmath.org/2612.08613v2); Lean 4: [`wlundberg/target-pebbling-lean4`](https://github.com/wlundberg/target-pebbling-lean4/releases/tag/v1.0.0); 92 vertices, 493 edges, 2,160 pebbles), with a related disjoint-paths note by Clear1nsight (`1337isnot1337`, [`ROUTING.md`](https://github.com/1337isnot1337/solved-conjectures/blob/0972242df8ece6e8e61479847f5f0091cf5dd20e/research/strong-target/ROUTING.md)). Using a **different, structural approach**, this bundle contributes three distinct results:
> 1. **Minimal Pointwise Obstruction:** While the extremal refutation requires 92 vertices (plus infinite families) and 2,160 pebbles, our construction isolates the exact minimal pointwise failure at **15 vertices, 21 edges, and 12 pebbles** (plus smaller rank-2 cut examples down to $`n = 10`$).
> 2. **LP Integrality Gap Characterization:** We explicitly identify the **Chvátal rank-2 lock** that defeats all rank-1 cuts and fools standard LP relaxations (and HiGHS presolve), exposing the underlying matching-conflict mechanism cleanly.
> 3. **Zero-Dependency Lean 4 Kernel Proof:** Our certificate is verified in pure Lean 4 core (`v4.37.1`) without Mathlib or multi-agent orchestration overhead.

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
