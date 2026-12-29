# Proof Flow: Pointwise Multi-Target Graph Pebbling Disproof

A clean, end-to-end map of how the structural theory and Chvátal rank-2 counterexamples in this folder fit together—from initial problem formulation to verified Lean 4.37.1 proof.

---

## 1. Problem Setup

For a finite simple undirected graph $`G = (V, E)`$, initial configuration $`C \in \mathbb{Z}_{\ge 0}^V`$, and target demand $`D \in \mathbb{Z}_{\ge 0}^V`$, let $`\partial_2 \in \{-2, 0, +1\}^{V \times 2E}`$ be the pebbling incidence matrix (column $`(u \to v)`$ has $`-2`$ at $`u`$, $`+1`$ at $`v`$).

```math
P_D(G, C) = \{m \in \mathbb{R}_{\ge 0}^{2E} : \partial_2 m \ge D - C\}, \qquad I_D(G, C) = P_D(G, C) \cap \mathbb{Z}^{2E}.
```

For $`T = \{0, 1, 2\}`$, $`D = e_0 + e_1 + e_2`$, and assisted configurations $`C_r = C + \sum_{o \in T \setminus \{r\}} e_o`$:
- **Pointwise Weak Conjecture:** $`P_D(G, C) \ne \emptyset`$ and $`I_{3e_r}(G, C_r) \ne \emptyset`$ ($`\forall r \in T`$) $`\implies I_D(G, C) \ne \emptyset`$.
- **Pointwise Strong (Unassisted) Conjecture:** $`C`$ sequentially solves $`3e_r`$ ($`\forall r \in T`$) $`\implies C`$ sequentially solves $`D`$.

---

## 2. Structural Deduction Flow

```text
[Step 1] Acyclic Flow Equivalence (Prop. 2.1)
         I_D(G, C) != empty  <==>  C sequentially pebbles D
         (Directed-cycle peeling on min-cost integer flow => DAG support)
                |
                v
[Step 2] Strict Forest & Pure Dyadic Basis Theorem (Thm. 2.2)
         Every min-cost LP vertex m* of P_D has forest support meeting supp(D),
         |det(B)| = 2^q, and m* in Z[1/2]^{2E}  (no odd / 3-torsion denominators)
                |
                v
[Step 3] Auxiliary-Pebble Peeling Theorem (Thm. 3.1)
         Assisted lifts C_r -> 3e_r either solve D directly, OR peel down
         to unassisted integral flows solving D^(r) = 2e_r + e_{pi(r)}
                |
                v
[Step 4] Zero-Loss Convex Recombination & Rank-1 Cut Elimination (Thm. 3.2)
         D in conv{D^(0), D^(1), D^(2)}
         ==> LP_D is automatically implied by the 3 assisted lifts
         ==> NO rank-1 Chvatal-Gomory cut (any denominator) can prove I_D = empty
                |
                v
[Step 5] Tight-Potential Reduction (Phi_T(v) = 2^{-d_T(v)})
         If Phi_T(C) == Phi_T(D), every feasible flow satisfies exact equality
         and uses ONLY strictly distance-decreasing arcs (U -> H -> T)
                |
                v
[Step 6] Chvatal Rank-2 Matching-Conflict Obstruction (Thm. 4.1)
         Test the irreducible rank >= 2 edge case on even cells C(u) = 2
         and degree-2 hubs C(h) = 0 with edge-disjoint perfect matchings
         ==> Refutes both Pointwise Weak and Pointwise Strong!
```

---

## 3. Ladder of Matching-Conflict Counterexamples

| Certificate | $`n`$ | $`\lvert E \rvert`$ | $`\sum C`$ | Role in Proof Flow | Verified In |
|---|---:|---:|---:|---|---|
| `CERT-N10-K2` | 10 | 12 | 8 | Minimal $`k=2`$ obstruction ($`C \to 2e_0, 2e_1 \not\Rightarrow e_0 + e_1`$) | Preprint |
| `CERT-N12-HALF` | 12 | 14 | 9 | Refutes half-integral unassisted transfer ($`2e_1 + e_0, 2e_2 + e_0 \not\Rightarrow D`$) | Preprint |
| **`CERT-N15-WEAK`** | **15** | **21** | **12** | **Minimal $`D = e_0 + e_1 + e_2`$ disproof** ($`M_0, M_1`$ form $`C_6`$) | **Lean 4.37.1**, Python, HiGHS (`presolve=False`) |
| `CERT-N17-ASYM` | 17 | 25 | 12 | Twin-free intermediate ($`N(0), N(1), N(2)`$ pairwise distinct) | Preprint |
| **`CERT-N18-PRIV`** | **18** | **27** | **12** | **Strictly private hubs** ($`M_0, M_1, M_2`$ rainbow-free) | Python, HiGHS (`presolve=False`) |

---

## 4. Exact Rank-2 Kill on `CERT-N15-WEAK` ($`n = 15`$)

1. **Unassisted lifts pass:** Firing all 6 cells along $`M_0`$ puts 2 pebbles on each of $`a_1, a_2, a_3`$, which fire to $`0`$ ($`3e_0`$) or $`2`$ ($`3e_2`$). Firing along $`M_1`$ puts 2 pebbles on each of $`b_1, b_2, b_3`$, which fire to $`1`$ ($`3e_1`$).
2. **Exact LP feasibility:** Averaging the three lift move vectors with weight $`1/3`$ yields $`\bar{m} \in P_D(G_{15}, C_{15})`$ with cost $`9`$.
3. **Tight potential:** $`\Phi_T(C_{15}) = 6 \cdot 2 \cdot \tfrac{1}{4} = 3 = \Phi_T(D)`$ kills all 21 reverse arcs and forces every cell to send exactly $`1`$ unit into $`H`$.
4. **Six rank-1 cuts:** For each pair $`(a_i, b_j)`$ sharing a cell, $`2(y_{a_i} + y_{b_j}) \le 3 \implies y_{a_i} + y_{b_j} \le 1`$.
5. **Rank-2 contradiction:** Summing $`y_{b_1} + y_{a_1} \le 1`$, $`y_{b_1} + y_{a_2} \le 1`$, $`y_{a_3} \le 1`$, and $`-(y_{a_1} + y_{a_2} + y_{a_3}) \le -2`$ gives $`2y_{b_1} \le 1 \implies y_{b_1} = 0`$. Symmetrically $`y_{b_2} = y_{b_3} = 0`$, contradicting $`y_{b_1} + y_{b_2} + y_{b_3} \ge 1`$.

---

## 5. Verification Chain

1. **Pure Python exactness:** [`disprove_conjecture.py`](disprove_conjecture.py) verifies all sequential moves, exact `Fraction` LP witness (`cost = 9`), and exhaustive pure-integer zero-loss checks (`64` states on `n = 15`, `729` on `n = 18`).
2. **MILP cross-check:** SciPy HiGHS with `presolve=False` confirms `IP status=2` (infeasible) and `LP obj=9.0` (*note: SciPy 1.12.0 HiGHS `presolve=True` falsely returns `0.5` fractional solutions on `n = 15` and `n = 17`*).
3. **Lean 4 kernel proof:** [`DisprovePointwiseTarget.lean`](DisprovePointwiseTarget.lean) verifies both `disprove_pointwise_weak_conjecture` and `disprove_pointwise_strong_unassisted_conjecture` in pure Lean 4.37.1 core (`exit 0`, zero errors/warnings/`sorry`, axioms: `[propext, Classical.choice, Quot.sound]`).
4. **Preprint:** [`POINTWISE_TARGET_DISPROOF.tex`](POINTWISE_TARGET_DISPROOF.tex) / [`POINTWISE_TARGET_DISPROOF.pdf`](POINTWISE_TARGET_DISPROOF.pdf) (7 pages).
