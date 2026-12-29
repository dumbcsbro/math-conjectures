# Disproof of the Pointwise Weak & Strong Multi-Target Graph Pebbling Conjectures ($`D = e_0 + e_1 + e_2`$)

**Status:** **DISPROVED** (exact rational `Fraction` arithmetic + exact pure-integer exhaustion + independent SciPy HiGHS cross-check with `presolve=False`).  
**Verification script:** [`disprove_conjecture.py`](disprove_conjecture.py)

> **Scope note & independent context:** This work refutes the **pointwise** conjectures (fixed configuration $`C`$). The strictly weaker **extremal** Target Pebbling Conjecture $`\pi(G, D) \le \max_{r \in T} \pi(G, |D| e_r)`$ was recently refuted independently by William Lundberg ([Hexagon `2612.08613v2`](https://hexagonmath.org/2612.08613v2); Lean 4: [`wlundberg/target-pebbling-lean4`](https://github.com/wlundberg/target-pebbling-lean4/releases/tag/v1.0.0); 92 vertices, 493 edges, 2,160 pebbles), with a related disjoint-paths note by Clear1nsight (`1337isnot1337`, [`ROUTING.md`](https://github.com/1337isnot1337/solved-conjectures/blob/0972242df8ece6e8e61479847f5f0091cf5dd20e/research/strong-target/ROUTING.md)). Taking a **different, structural approach**, our contribution is distinct and complementary:
> 1. **Minimal Pointwise Obstruction:** While the extremal refutation requires 92 vertices (plus infinite families) and 2,160 pebbles, our construction isolates the exact minimal pointwise failure at **15 vertices, 21 edges, and 12 pebbles** (plus smaller rank-2 cut examples down to $`n = 10`$).
> 2. **LP Integrality Gap Characterization:** We explicitly identify the **Chvátal rank-2 lock** that defeats all rank-1 cuts and fools standard Linear Programming relaxations (and HiGHS presolve), explaining the underlying combinatorial mechanism cleanly.
> 3. **Zero-Dependency Lean 4 Kernel Proof:** Our certificate is verified in pure Lean 4 core (`v4.37.1`) without Mathlib or multi-agent orchestration overhead.

---

## 1. Exact Statement

Let $`G = (V, E)`$ be a finite simple undirected graph, $`C \in \mathbb{Z}_{\ge 0}^V`$ an initial pebble configuration, and $`D \in \mathbb{Z}_{\ge 0}^V`$ a nonnegative demand vector. Let $`\partial_2 \in \{-2, 0, +1\}^{V \times 2E}`$ be the pebbling incidence matrix whose column for arc $`a = (u \to v)`$ has $`-2`$ at $`u`$, $`+1`$ at $`v`$, and $`0`$ elsewhere.

Define:

```math
P_D(G, C) = \{m \in \mathbb{R}_{\ge 0}^{2E} : \partial_2 m \ge D - C\}, \qquad I_D(G, C) = P_D(G, C) \cap \mathbb{Z}^{2E}.
```

Fix three distinct targets $`T = \{0, 1, 2\} \subseteq V`$ with demand $`D = e_0 + e_1 + e_2`$. For each $`r \in T`$, let $`C_r = C + \sum_{o \in T \setminus \{r\}} e_o`$.

- **Pointwise Weak Conjecture:** If $`P_D(G, C) \ne \emptyset`$ and $`I_{3e_r}(G, C_r) \ne \emptyset`$ for all $`r \in \{0, 1, 2\}`$, then $`I_D(G, C) \ne \emptyset`$.
- **Pointwise Strong Conjecture:** The same implication for arbitrary demands $`D`$ with $`|D| \ge 2`$ (and/or unassisted lifts $`C \to |D| e_r`$ and/or dropping $`\text{LP}_D`$).

Since $`\text{Strong} \implies \text{Weak}`$, any instance where $`C`$ sequentially solves all three **unassisted** lifts $`3e_0, 3e_1, 3e_2`$ (hence also all assisted lifts $`C_r \to 3e_r`$), has $`P_D(G, C) \ne \emptyset`$, and satisfies $`I_D(G, C) = \emptyset`$ simultaneously disproves both.

---

## 2. Counterexamples

Both instances have $`T = \{0, 1, 2\}`$, $`D = e_0 + e_1 + e_2`$, $`C = 2`$ on all $`6`$ distance-$`2`$ cells, $`C = 0`$ on all targets and hubs ($`\sum_v C(v) = 12`$), and tight potential $`\Phi_T(C) = \Phi_T(D) = 3`$ where $`\Phi_T(v) = 2^{-d_T(v)}`$.

### Counterexample 1 — Minimal ($`n = 15, |E| = 21`$)
- **Targets:** $`0, 1, 2`$
- **Hubs:** $`3, 4, 5`$ adjacent to $`\{0, 2\}`$; $`6, 7, 8`$ adjacent to $`\{1\}`$
- **Cells ($`C = 2`$):** $`9, 10, 11, 12, 13, 14`$
- **Matchings:** $`M_0 = \{\{9,10\}, \{11,12\}, \{13,14\}\}`$, $`M_1 = \{\{9,11\}, \{10,13\}, \{12,14\}\}`$ (edge-disjoint $`6`$-cycle)

### Counterexample 2 — Strictly Private Hubs ($`n = 18, |E| = 27`$)
No twin targets and no shared hubs:
- **Targets:** $`0, 1, 2`$ (pairwise disjoint hub neighborhoods)
- **Hubs:** $`3,4,5 \to 0`$ ($`M_0`$), $`6,7,8 \to 1`$ ($`M_1`$), $`9,10,11 \to 2`$ ($`M_2`$)
- **Cells ($`C = 2`$):** $`12, 13, 14, 15, 16, 17`$
- **Matchings:** $`M_0 = \{\{12,13\}, \{14,15\}, \{16,17\}\}`$, $`M_1 = \{\{12,14\}, \{13,16\}, \{15,17\}\}`$, $`M_2 = \{\{12,15\}, \{13,14\}, \{16,17\}\}`$ (rainbow-free)

---

## 3. Why Both Fail $`I_D(G, C)`$

1. **Unassisted & Assisted Lifts:** Each $`r \in \{0, 1, 2\}`$ has an explicit $`9`$-move sequential solution $`C \to 3e_r`$ (verified step-by-step in `disprove_conjecture.py`), which also implies $`C_r \to 3e_r`$.
2. **Exact $`\text{LP}_D`$ Feasibility:** Averaging the three lift move vectors with weight $`\tfrac{1}{3}`$ yields an exact rational feasible flow $`m \in P_D(G, C)`$ with total cost $`9`$.
3. **Exact $`\text{IP}_D`$ Infeasibility:** Every arc $`(u \to v)`$ satisfies $`\Phi_T(v) - 2\Phi_T(u) \le 0`$ with equality iff $`d_T(v) = d_T(u) - 1`$. Since $`\Phi_T(C) = \Phi_T(D) = 3`$, any feasible integer flow must use only distance-decreasing arcs with exact balance equality: each of the $`6`$ cells sends $`1`$ unit to one of its distance-$`1`$ hub neighbors, and each hub receives an even inflow and sends half to its target(s). Exhaustive integer enumeration over all zero-loss assignments confirms **no** integral solution exists.
4. **Independent Solver Cross-Check:** SciPy HiGHS with `presolve=False` confirms `IP` infeasible (`status=2`) and `LP` feasible with objective `9.0`. *(Note: `presolve=False` avoids a SciPy 1.12.0 HiGHS presolve bug returning fractional `0.5` values on `n = 15`.)*
