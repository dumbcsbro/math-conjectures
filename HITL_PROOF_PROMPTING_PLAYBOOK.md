# General Methods for Prompting AI Agents on Proofs with Human-in-the-Loop (HITL)

A distilled, reusable playbook extracted from the `pointwise-target-pebbling` proof/refutation campaign. Use this protocol when collaborating with an AI agent on open math problems, structural reductions, or counterexample construction.

---

## 1. Core Operating Rules (Set Upfront)

1. **Theory-first, zero wasted compute:** Instruct the agent to derive structural reductions and proofs *before* running brute-force sweeps. Only run scripts to test or verify a sharp, theoretically isolated candidate.
2. **No fluff or padded roadmaps:** Force the agent to strip redundant machinery aggressively and separate optional tools from the 1–2 genuine core bottlenecks.
3. **Exactness over solver trust:** Never treat floating-point LP/MILP solver outputs (especially with presolve enabled) as proof. Every counterexample or sharp bound must be backed by exact integer/rational arithmetic (`Fraction`, `flint.arb`, `sympy`, Z3) or a formal kernel proof (Lean 4).
4. **Human-in-the-loop (HITL) steering:** The human acts as the strategic filter—killing unproductive loops, switching between *prove* and *disprove*, injecting cross-field searches, and demanding explicit status audits before moving stages.

---

## 2. The 7-Stage HITL Attack Pipeline

### Stage 1 — Theoretical Pruning Before Any Search
- **Goal:** Eliminate every mathematically impossible candidate *before* generating or testing instances.
- **Prompt pattern:**
  > "List every mathematically sound (zero-false-negative) elimination rule—symmetries, dual/potential bounds, connectivity floors, and canonical deduplication. Collapse the search space to the smallest uneliminated core before writing any script."

### Stage 2 — Loose-End Audit
- **Goal:** Force an honest inventory of what is actually proved versus merely assumed or guessed.
- **Prompt pattern:**
  > "Tell me exactly where the loose ends still remain in the proof. Separate fully proved lemmas, conditional claims, and unproved gaps. No hand-waving."

### Stage 3 — Cross-Field Literature Injection
- **Goal:** Break fixation by translating the obstruction into neighboring mathematical fields.
- **Prompt pattern:**
  > "Do not search only inside this problem's literature. Look for unrelated or adjacent methods (e.g., generalized flows, subdeterminant/modular ILP theory, cutting-plane rank, duality cones, discrepancy, Graver bases, lift-and-project) and map their exact inequalities onto our bottleneck."

### Stage 4 — Bottleneck Compression
- **Goal:** Shrink a sprawling roadmap down to the single irreducible core.
- **Prompt pattern:**
  > "Why is so much still left? Strip out redundant proof engines and isolate the minimal 1–2 irreducible walls. Express each wall as sharp competing routes (e.g., peeling/reduction vs. direct rounding)."

### Stage 5 — Full-Force Prove-or-Refute on the Sharpest Subcase
- **Goal:** Attack the tightest stripped-down edge case directly. If the conjecture is false, trying to *prove* the sharpest reduced subcase exposes the exact minimal obstruction mechanism, which then lifts back to refute the full conjecture.
- **Prompt pattern:**
  > "Attack Wall 1 directly: attempt to **prove or refute** this exact minimal subcase (e.g., $`k = 2`$, minimal denominator, or simplest topology). Do not generalize until this exact subcase is resolved."

### Stage 6 — Logical Implication Audit Across Variants
- **Goal:** Know exactly what falls automatically by contrapositive and what strictly weaker variants remain open.
- **Prompt pattern:**
  > "Map the exact implication graph between Weak, Strong, Pointwise, Sequential, LP-relaxation, and Extremal versions. If variant X is refuted, state precisely which variants fall automatically and which remain untouched."

### Stage 7 — Staged Verification & Formalization Lock-In
Lock the foundation strictly in this order **before** writing a full paper or packaging a repo:
1. **Exact statement:** Write the unambiguous formal statement of the conjecture (and distinguish it from weaker/stronger variants).
2. **Exact standalone script:** Verify the proof/counterexample using pure integer / `Fraction` arithmetic (avoid floating-point presolver trust).
3. **Formal kernel proof:** Formalize the minimal core in self-contained Lean 4 (zero external dependencies, zero `sorry`, explicit `#print axioms`).
4. **Preprint & reproducible bundle:** Draft `PREPRINT.tex` / `PREPRINT.md` / `README.md`, compile `PREPRINT.pdf`, and keep only verified, self-contained artifacts in the public repo.

---

## 3. High-Entropy Conceptual Steering ("Buzzword Prompting")

When an AI gets stuck grinding inside one familiar algebraic framework, the HITL prompter does **not** need a fully worked-out suggestion—dropping high-level cross-domain terms or even half-formed conceptual triggers (e.g., *"use lifting or tensors"*, *"modular hypergraph synthesis"*, *"look at subdeterminants / Graver bases / duality cones / bidirected flows"*) acts as a **deliberate exploration method** to jump the model into a different region of its representation space.

### Why It Works (It's a Method, Not a Bluff)
1. **Breaks local-minimum fixation:** Without an external perturbation, models repeatedly attempt minor tweaks to the same failing argument. A domain-shifting phrase forces a fresh reformulation of the problem.
2. **Activates dormant structural analogies:** Mentioning *tensors*, *hypergraphs*, *lift-and-project*, or *Chvátal–Gomory rank* pulls in exact theorems (e.g., Sherali–Adams, unimodularity/dyadic bases, cutting-plane separation, hyperedge conflicts) that the model would never surface under a neutral *"try harder"* prompt.
3. **Expands the search surface cheaply:** The prompter only pays a few words to unlock entire toolkits; the AI is responsible for testing whether the analogy actually lands or collapses.

### Mandatory Guardrail (Verify or Kill Immediately)
High-entropy steering is **only** sound when paired with ruthless verification:
- Force the AI to either **instantiate the exact mathematical translation** (concrete inequality, reduction, or counterexample) **or** reject the analogy explicitly.
- Never keep vague terminology once it produces a real object—strip the buzzword away and verify the resulting claim with exact arithmetic or Lean 4.

### Examples That Paid Off in This Campaign
- *"Look for unrelated methods—any topic can be useful"* → pulled in generalized flows, bidirected/binet matrices, and Chvátal–Gomory cutting planes.
- *"Use lifting or tensors or make a new theory or find disproofs"* → triggered lift-and-project (`SA-1`) / rank-2 separation analysis and shifted focus straight to minimal matching-conflict obstructions.
- *"Look at hypergraphs / non-P construction algorithms"* → surfaced 3-/4-uniform conflict hypergraphs and rainbow-free matching constructions (`CERT-N15-WEAK`, `CERT-N18-PRIV`).
- *"Advanced LP and graph theory / subdeterminant & modular ILP"* → led directly to the Strict Forest & Pure Dyadic Basis Theorem ($`|\det(B)| = 2^q`$) and exact rank-1 cut elimination.

---

## 4. Common Failure Modes to Catch Early

| Failure Mode | Symptom | HITL Fix |
|---|---|---|
| **Fixation on brute-force sweeps** | Running millions of random instances with zero hits | Halt scripts; demand zero-false-negative theoretical pruning first |
| **Roadmap bloat** | 10+ speculative sub-lemmas with no clear bottleneck | Ask: *"What is the single irreducible wall?"* and prune the rest |
| **Solver hallucinations** | MILP solver reports feasible with fractional values (e.g., SciPy 1.12.0 HiGHS `presolve=True` returning `0.5`) | Disable presolve (`presolve=False`) and require exact `Fraction` + integer exhaustion |
| **Over-claiming scope** | Treating a pointwise refutation as refuting an extremal conjecture | Run a strict logical implication audit before claiming victory |
| **Unverified formalizations** | `sorry`, `admit`, custom axioms, or weakened quantifiers | Require `#print axioms` output and confirm exact statement equivalence |
