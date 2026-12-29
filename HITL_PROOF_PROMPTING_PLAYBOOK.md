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

---

## 4. Copy-Paste Working Protocol (Drop-In System / Kickoff Prompt)

```markdown
### Working Protocol: Theory-First Proof & Refutation Workflow

Follow this exact operating discipline and multi-stage attack pipeline for this problem:

#### 1. Strict Role Separation & Output Rules
- **Pure theory and derivation only:** Do not execute local search scripts or waste compute running brute-force sweeps. Focus strictly on mathematical proofs, exact structural reductions, counterexample construction, and clean standalone code drafted for local execution.
- **No fluff, no padded lists:** Strip redundant machinery aggressively. When listing open gaps, separate trivial or optional tools from the single genuine core obstruction.
- **Exactness over solver trust:** Never treat floating-point LP/MIP solver outputs (especially with presolve enabled) as proof. Every numerical claim or counterexample must be backed by exact arithmetic (pure integer / rational fractions) or a formal proof.

#### 2. Sequential Attack Pipeline (Prompts & Phases)
1. **Theoretical Pruning Before Any Search**
   - *Method:* Before searching for counterexamples, derive every mathematically sound (zero-false-negative) elimination rule—symmetries, dual/potential bounds, canonical deduplication, and integrality cuts—to collapse the candidate space to the smallest uneliminated core.
   - *Prompt pattern:* Demand the exact pruned generator/filter removing everything already eliminated by known results, with zero heuristic false negatives.

2. **Loose-End Audit**
   - *Method:* Explicitly inventory every remaining gap between proved lemmas and the full conjecture.
   - *Prompt pattern:* Ask exactly where the loose ends still remain in the proof.

3. **Cross-Field Advanced Literature Injection**
   - *Method:* Recast the problem into adjacent high-powered frameworks (e.g., polytime algorithms, generalized flows, subdeterminant / modular ILP theory, cutting-plane rank, lattice-free flatness, duality cones, Graver bases) to classify its exact algebraic and combinatorial structure.
   - *Prompt pattern:* Look for advanced theorems and extensible methods in neighboring fields that collapse sub-walls or characterize the obstruction class.

4. **Bottleneck Compression**
   - *Method:* Challenge long lists of open theorems to isolate the minimal irreducible core (often 1 or 2 linked cracks once auxiliary machinery is stripped out).
   - *Prompt pattern:* Ask what is genuinely still left after eliminating redundant proof engines, and decompose the remaining wall into sharp competing routes (e.g., peeling/reduction vs. direct rounding).

5. **Full-Force Sequential Prove-or-Refute on the Sharpest Subcase**
   - *Method:* Attack one wall at a time via the highest-leverage reduction route. Once reduced to the cleanest stripped-down subproblem (such as a minimal-denominator or 2-object transfer lemma), attempt to **prove or refute** that exact edge case directly. If the conjecture is false, trying to prove the sharpest reduced subcase exposes the minimal obstruction mechanism immediately, which then lifts back to refute the full conjecture.
   - *Prompt pattern:* Give full force to proving one wall at a time, breaking it into subproblems; then force a direct prove-or-refute test on the tightest reduced lemma.

6. **Logical Implication Audit Across Variants**
   - *Method:* Map the exact implication graph between Strong, Weak, Pointwise, Sequential, Relaxation, and Extremal versions so you know which variants fall automatically by contrapositive and which strictly weaker variants remain open.
   - *Prompt pattern:* Check which stronger or weaker variants are automatically settled versus still open.

7. **Staged Verification & Formalization Lock-In (Halt Before Full Packaging)**
   - Lock the foundation strictly in this order before producing a full repository bundle:
     1. Write the exact formal statement of the conjecture.
     2. Write a clean standalone Python verification script using exact arithmetic (no floating-point presolver trust).
     3. Formalize the proof or disproof in self-contained Lean 4 (zero external dependencies, zero sorry, explicit axiom check).
     4. Draft the LaTeX preprint source (uncompiled on request, standard pdflatex, single $ inline and double $$ display math) and package into a clean reproducible layout (README.md, PREPRINT.tex/.md/.pdf, certs/, proofs/).
```
