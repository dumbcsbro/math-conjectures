# HITL Proof Prompting Playbook — Full Distilled Methodology

Complete playbook of the **actual** Human-in-the-Loop (HITL) prompting techniques extracted from the full 16,191-line `pointwise-target-pebbling` research log (`gemini-export-split-graph-pebbling-proof-2026-12-29.md`). Every method below was used directly in the loop that cracked the conjecture.

---

## 1. Core Operating Rules (Set Upfront)

1. **Theory-first, zero wasted compute:** Force the agent to derive structural reductions and proofs *before* writing or running brute-force sweeps. When running compute, keep long GPU/CPU runs on the human's machine (*"DO NOT RUN THE SCRIPT YOURSELF — only do theory work"*).
2. **Strip fluff, keep the bottleneck:** Repeatedly compress sprawling roadmaps down to the 1–2 irreducible walls.
3. **Exactness over solver trust:** Never treat floating-point LP/MILP solver outputs (especially with presolve enabled) as proof. Back every result with exact integer/`Fraction` arithmetic or a formal Lean 4 kernel proof.
4. **Skeptical human-in-the-loop (HITL) steering:** Ask blunt status checks (*"ok so have you actually done it?"*, *"do not write the paper yet — say yes or no and explain why"*), kill unproductive loops, and audit every claim before building on it.

---

## 2. The 10 HITL Prompting Methods Used in This Campaign

### Method 1 — Bidirectional Assumption-Chasing (`->`, `<-`, `<->`)
When stuck proving forward from known lemmas, force the agent to work from **both ends**:
> *"Start with 'assume X is true' or 'assume the conjecture is true', then do `->`, `<-`, and `<->` until you hit a provable lemma and retrace back. Formulate endpoints for each subcase and connect them to known results by bidirectional search."*

### Method 2 — High-Entropy Conceptual Steering ("Buzzword Prompting")
This is **not** bluffing—it is a deliberate HITL exploration method. When the AI gets stuck grinding inside one familiar algebraic groove, dropping high-level cross-domain terms or even half-formed conceptual triggers forces the model into a different region of its representation space and surfaces novel mechanisms:
- **Examples used in the log:**
  - *"use high-level vector analysis or graph algorithms or lifting"*
  - *"use lifting or tensors or make a new theory or find disproofs on unprovable theorems"*
  - *"look into hypergraphs and non-P construction algorithms"*
  - *"look for stuff in advanced LP, generalized flow, and modular ILP"*
- **Why it works:** Breaks local-minimum fixation, activates dormant structural analogies (e.g., Sherali–Adams lift-and-project, dyadic/unimodular bases, Chvátal–Gomory rank, rainbow-free matching hypergraphs), and costs only a few words to unlock entire toolkits.
- **Mandatory guardrail:** Verify or kill immediately. Force the agent to translate the analogy into an **exact** inequality, reduction, or counterexample—and strip the buzzword away before verifying in Python/Lean 4.

### Method 3 — Out-of-Field & Recency-Filtered Literature Injection
Avoid circular citation loops inside the problem's own literature:
> *"Don't look for pebbling literature. Look for unrelated methods from the last 1 year (2024–2026). Apply any method from any topic that can be useful—even 50 candidate lemmas per wall."*
- Delegate deep wide-context web searches to a long-context search model, paste the verified theorems back into the prover chat, and command: *"Close walls Ax.x and Bx.x using these theorems."*

### Method 4 — Explicit "Why Couldn't It Close?" Post-Mortem
When external theorems fail to finish a wall, don't just ask for more papers:
> *"Why couldn't those theorems close it? Extend them further into sub-theorems and construct a solution."*

### Method 5 — Diagramming & Bottleneck Compression
When the proof tree balloons, stop and force a visual/structural reset:
> *"Halt. Make a diagram of current results and what is missing. Still so much is left? Strip out redundant proof engines and pick Route A vs. Route B."*

### Method 6 — Theoretical Pruning *Before* Any Search
Born directly out of wasted multi-hour GPU sweeps:
> *"Mathematically eliminate extra graphs before they are generated, using deduction from known results—zero heuristic false negatives. Only a very small uneliminated core should be left."*

### Method 7 — Loose-End Audit
Force an honest inventory of proved vs. assumed:
> *"Tell me exactly where the loose ends still remain in the proof."*

### Method 8 — Full-Force Prove-or-Refute on the Sharpest Subcase
Attack **one** wall at a time via its tightest stripped-down edge case. If the conjecture is false, trying to *prove* that minimal subcase immediately exposes the exact counterexample mechanism:
> *"Attempt to prove or refute the half-integral unassisted transfer lemma: if C integrally solves `2e1 + e0` and `2e2 + e0`, prove C solves `e0 + e1 + e2`—or find the exact minimal parity obstruction."*

### Method 9 — Logical Implication Audit Across Variants
Never confuse which variants fell and which survived:
> *"If the weak version is refuted, is the strong version automatically refuted? Map exactly what falls by contrapositive and what strictly weaker versions remain open."*

### Method 10 — Staged Verification & Context-Transfer Lock-In
Lock the result strictly in this order **before** writing a full repo package:
1. Write the **exact formal statement** of the conjecture.
2. Write a **standalone exact Python script** (pure integer / `Fraction` arithmetic, no floating-point presolver trust).
3. Formalize the disproof in **pure Lean 4** (zero external dependencies, zero `sorry`, explicit `#print axioms`).
4. Draft the **LaTeX preprint** (`pdflatex` clean), compile PDF, and package into a minimal reproducible folder.
5. Split **context transfer** cleanly when starting a new chat: Block 1 = pure HITL methodology only; Block 2 = problem-specific mathematical context.

---

## 3. Common Failure Modes Caught in the Log

| Failure Mode | Symptom | HITL Fix |
|---|---|---|
| **Wasted brute-force compute** | 7-hour GPU run with 0 hits / wrong family | Halt; demand zero-false-negative theoretical pruning before running |
| **Looping inside one framework** | Repeated minor tweaks to a dead lemma | Use **buzzword prompting** / out-of-field literature injection |
| **Roadmap bloat** | Dozens of loose sub-lemmas | Ask *"Still so much left?"*, force a diagram, compress to 1–2 walls |
| **Solver hallucinations** | HiGHS `presolve=True` returns fractional `0.5` | Disable presolve (`presolve=False`) + require exact `Fraction` / integer exhaustion |
| **Over-claiming scope** | Treating a pointwise refutation as refuting an extremal conjecture | Run a strict logical implication audit across variants |
| **Premature paper writing** | Offering to write a paper before proving anything | Ask *"Do not write it—say yes or no and explain why"* |
