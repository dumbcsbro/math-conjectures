# Proof Flow: Pointwise Multi-Target Graph Pebbling Disproof

Complete end-to-end flow of how the campaign moved from the split-graph $`t = 2`$ proof attempt, through structural reductions and dead-end sweeps, to the Chvátal rank-2 counterexample and pure Lean 4.37.1 proof.

---

## 1. Full Campaign Arc (From Log to Disproof)

```text
[Phase 1] Split-Graph t = 2 Track (Case 1 proved, Case 2 mostly proved, Case 3 open)
          - Attempted general proof via bidirectional assumption-chasing (->, <-, <->)
          - Built general structural reductions: E1-E3a, THM-SEP, CLIQUE-BYPASS, DISJOINT-I0-LB
                |
                v
[Phase 2] Cross-Field Injection (Advanced LP / Flow / Modular ILP / Hypergraphs)
          - Recast pebbling as integer flow: partial_2 m >= D - C
          - Tested 3-/4-/6-uniform hypergraphs & GPU sieves (revealed why naive sweeps fail)
          - Halted brute-force sweeps -> demanded theoretical pruning + pure theory
                |
                v
[Phase 3] Positive Structural Collapse (Sections 2-3 of Preprint)
          (A) Acyclic Flow Equivalence (Prop. 2.1):
              I_D(G, C) != empty  <==>  C sequentially pebbles D
          (B) Strict Forest & Pure Dyadic Basis Theorem (Thm. 2.2):
              Min-cost LP vertex m* has forest support meeting supp(D),
              |det(B)| = 2^q, m* in Z[1/2]^{2E}  (kills all odd / 3-torsion denominators)
          (C) Auxiliary-Pebble Peeling Theorem (Thm. 3.1):
              Assisted lifts C_r -> 3e_r either solve D directly, OR peel down
              to unassisted integral flows solving D^(r) = 2e_r + e_{pi(r)}
          (D) Zero-Loss Convex Recombination & Rank-1 Cut Elimination (Thm. 3.2):
              D in conv{D^(0), D^(1), D^(2)}
              ==> LP_D is automatically implied by the 3 assisted lifts
              ==> NO rank-1 Chvatal-Gomory cut (any denominator) can prove I_D = empty
                |
                v
[Phase 4] Sharpest Subcase Test -> Counterexample Breakthrough!
          - Tested the irreducible Route-A wall: half-integral unassisted transfer
            (2e_1 + e_0, 2e_2 + e_0 ==> e_0 + e_1 + e_2)
          - Isolated tight-potential matching-conflict obstruction (Phi_T(C) = Phi_T(D))
            on even cells C(u) = 2 and degree-2 hubs C(h) = 0
                |
                v
[Phase 5] Ladder of Exact Refutations (Chvatal Rank 2)
          n = 10 (k = 2) -> n = 12 (half-integral) -> n = 15 (MINIMAL D = e_0+e_1+e_2)
          -> n = 17 (twin-free) -> n = 18 (strictly private hubs, rainbow-free)
                |
                v
[Phase 6] Staged Verification & Formalization Lock-In
          1. Exact statement (Pointwise Weak & Strong vs. Extremal)
          2. Standalone exact Python (Fraction + integer exhaustion + HiGHS presolve=False)
          3. Pure Lean 4.37.1 kernel proof (zero Mathlib, zero sorry)
          4. LaTeX preprint + 7-page PDF + public math-conjectures bundle
```

---

## 2. Ladder of Matching-Conflict Counterexamples

| Certificate | $`n`$ | $`\lvert E \rvert`$ | $`\sum C`$ | Role in Proof Flow | Verified In |
|---|---:|---:|---:|---|---|
| `CERT-N10-K2` | 10 | 12 | 8 | Minimal $`k=2`$ obstruction ($`C \to 2e_0, 2e_1 \not\Rightarrow e_0 + e_1`$) | Preprint |
| `CERT-N12-HALF` | 12 | 14 | 9 | Refutes half-integral unassisted transfer ($`2e_1 + e_0, 2e_2 + e_0 \not\Rightarrow D`$) | Preprint |
| **`CERT-N15-WEAK`** | **15** | **21** | **12** | **Minimal $`D = e_0 + e_1 + e_2`$ disproof** ($`M_0, M_1`$ form $`C_6`$) | **Lean 4.37.1**, Python, HiGHS (`presolve=False`) |
| `CERT-N17-ASYM` | 17 | 25 | 12 | Twin-free intermediate ($`N(0), N(1), N(2)`$ pairwise distinct) | Preprint |
| **`CERT-N18-PRIV`** | **18** | **27** | **12** | **Strictly private hubs** ($`M_0, M_1, M_2`$ rainbow-free) | Python, HiGHS (`presolve=False`) |

---

## 3. Exact Rank-2 Kill on `CERT-N15-WEAK` ($`n = 15`$)

1. **Unassisted lifts pass:** Firing all 6 cells along $`M_0`$ puts 2 pebbles on each of $`a_1, a_2, a_3`$, which fire to $`0`$ ($`3e_0`$) or $`2`$ ($`3e_2`$). Firing along $`M_1`$ puts 2 pebbles on each of $`b_1, b_2, b_3`$, which fire to $`1`$ ($`3e_1`$).
2. **Exact LP feasibility:** Averaging the three lift move vectors with weight $`1/3`$ yields $`\bar{m} \in P_D(G_{15}, C_{15})`$ with cost $`9`$.
3. **Tight potential:** $`\Phi_T(C_{15}) = 6 \cdot 2 \cdot \tfrac{1}{4} = 3 = \Phi_T(D)`$ kills all 21 reverse arcs and forces every cell to send exactly $`1`$ unit into $`H`$.
4. **Six rank-1 cuts:** For each pair $`(a_i, b_j)`$ sharing a cell, $`2(y_{a_i} + y_{b_j}) \le 3 \implies y_{a_i} + y_{b_j} \le 1`$.
5. **Rank-2 contradiction:** Summing $`y_{b_1} + y_{a_1} \le 1`$, $`y_{b_1} + y_{a_2} \le 1`$, $`y_{a_3} \le 1`$, and $`-(y_{a_1} + y_{a_2} + y_{a_3}) \le -2`$ gives $`2y_{b_1} \le 1 \implies y_{b_1} = 0`$. Symmetrically $`y_{b_2} = y_{b_3} = 0`$, contradicting $`y_{b_1} + y_{b_2} + y_{b_3} \ge 1`$.

---

## 4. Verification Chain

1. **Pure Python exactness:** [`disprove_conjecture.py`](disprove_conjecture.py) verifies all sequential moves, exact `Fraction` LP witness (`cost = 9`), and exhaustive pure-integer zero-loss checks (`64` states on `n = 15`, `729` on `n = 18`).
2. **MILP cross-check:** SciPy HiGHS with `presolve=False` confirms `IP status=2` (infeasible) and `LP obj=9.0` (*note: SciPy 1.12.0 HiGHS `presolve=True` falsely returns `0.5` fractional solutions on `n = 15` and `n = 17`*).
3. **Lean 4 kernel proof:** [`DisprovePointwiseTarget.lean`](DisprovePointwiseTarget.lean) verifies both `disprove_pointwise_weak_conjecture` and `disprove_pointwise_strong_unassisted_conjecture` in pure Lean 4.37.1 core (`exit 0`, zero errors/warnings/`sorry`, axioms: `[propext, Classical.choice, Quot.sound]`).
4. **Preprint:** [`POINTWISE_TARGET_DISPROOF.tex`](POINTWISE_TARGET_DISPROOF.tex) / [`POINTWISE_TARGET_DISPROOF.pdf`](POINTWISE_TARGET_DISPROOF.pdf) (7 pages).
