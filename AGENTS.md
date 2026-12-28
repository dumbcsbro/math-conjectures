# AGENTS.md — Working Guide for `math-campaigns`

Concise operational rules and invariants for coding and research agents working in this repository.

## Project Summary

`math-campaigns` is the clean-room successor to `C:\Users\tanma\Desktop\math-agent`.
It uses deterministic Python orchestration over SQLite (`data/research.db`) to coordinate persistent, quota-aware, multi-session mathematical research campaigns.

## Hard Safety & Integrity Rules

1. **Legacy source is strictly read-only.** Never modify, delete, rename, or run write commands against `C:\Users\tanma\Desktop\math-agent`.
2. **Legacy data may be reorganized/edited when requested.** Archive or relocate files from `data/exports/` cleanly when explicitly instructed by the user (keep `data/research.db` intact).
3. **Zero secrets in repo.** Never commit, log, copy, or hardcode API keys, tokens, cookies, or `.env` / `.mcp.json` contents. Reference credential aliases in `config/providers.yaml` only.
4. **Never fake verification.**
   - Do not promote unverified LLM assertions to `FORMALLY_VERIFIED` or `HUMAN_ACCEPTED`.
   - Do not mark a legacy claim `FORMALLY_VERIFIED` unless its source artifact exists in the export (and ideally compiles cleanly with `lean`).
   - An originating session (`claims.originating_session`) must never act as its own `reviewer_session`.
5. **Preserve failure distinctions.** Always classify failures accurately (`mathematical`, `formalization`, `infrastructure`, `review`, `policy_gate`). Never record a crash, timeout, rate limit, or formalization error as a mathematical disproof.
6. **Preserve target statements.** Never weaken or alter quantifiers or hypotheses during formalization (`formalization/formalization_validator.py`). Reject `sorry`, `admit`, and unauthorized axioms (`verification/lean_runner.py`).

## Architecture Conventions

- **Orchestrator role:** The strongest available model with full tooling (code execution, file access, web/SubQ search, and independent verification) serves as the **orchestrator**, coordinating at most **2 frontier subagents** at a time and scaling horizontally via the `.env` API-pool agents (`sessions/api_adapter.py`). Call `subq_search` whenever deep literature/prior-art search is needed, never use `subq` for general reasoning loops, and return to the human only when a rigorous conclusion is reached (or blocked by an external constraint).
- **Compute acceleration (`compute_accel.py`):**
  - Always set `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1` *before* importing NumPy when running parallel `k`-point or radial sweeps (prevents 16×16 BLAS oversubscription).
  - Use `periodic_bloch_scf_fast()` (1-RDM single-FFT + real-symmetric `float64` fast path + 16-thread pool; measured **`21.85–37.99×`** faster than baseline) for 3D periodic Bloch SCF.
  - Use `radial_lt_sum_parallel()` (16-core Numba Sturm sequence; **`2.1–2.6×`** faster than SciPy, zero eigenvector alloc) for radial Schrödinger sweeps.
  - Use `fft3d_batch()` for large 3D FFTs (`64³`: **`8.06×`**, `128³`: **`23.27×`** on RTX 2050 `cuFFT`), and let `batched_eigh()` auto-route `float64` small/medium matrices to the 16-core CPU (**`8.3×`** faster than RTX 2050 FP64 `cuSOLVER`).
  - **FP32 screening is never proof:** use `batched_eigh_screen_verify()` so winners are always re-solved in `float64` (and cross-check sharp constants in `mpmath` / `flint.arb`).
  - Always verify optimized routines and worker claims against trusted NumPy/SciPy/`mpmath`/`flint.arb` references (audit `|E|`, `g**2.5`, kinetic factors like `6*b1*b2`, and singular `r=0` integrals via `scipy.integrate.quad`).
- **Deterministic controller:** Put scheduling, retries, cooldowns, and state transitions in Python (`orchestrator/`, `quota/`, `verification/`), not in prompts.
- **Default round pipeline:** `Phase 0 LITERATURE (SubQ deep analysis -> local research/literature.md + global data/knowledge/) -> Phase 1 DISPROVE (1 strategist + 2 skeptic computational disprovers) -> one-way switch -> Phase 2 PROVE (1 strategist + 2 prover; never goes back to disprover)`. `max_tasks_per_round = 0` (unlimited), `BudgetGate` removed.
- **Compact session context:** Use `sessions/context_builder.py` to pass minimal task-specific snapshots rather than full conversation histories.
- **Foreign keys & transactions:** Always access SQLite through `storage/database.py` (`Database`) so `PRAGMA foreign_keys = ON`, WAL mode, and atomic transactions stay enforced.
- **Schema changes:** Update `storage/schema.sql` and increment `CURRENT_SCHEMA_VERSION` in `storage/database.py` with an explicit migration path.
- **Role prompts:** Keep `agents/<role>/ROLE.md` concise, role-scoped, and free of legacy `math-agent` module names.

## Resource Efficiency

- Read only files relevant to the current task; use targeted searches and line ranges.
- Batch related shell checks where practical (note: Windows PowerShell 5.1 — avoid `&&`/`||`, use `;` or piped Python scripts).
- Prefer targeted `pytest` runs during edits and one full validation pass before finishing.

## Key Commands

```powershell
# Health check (Python, codex, lean, git, export, DB integrity)
python scripts/doctor.py

# Validate DB integrity, FK checks, and legacy provenance invariants
python scripts/validate_migration.py

# Run full test suite (must stay green before finishing changes)
pytest -v

# Campaign execution and reporting
python scripts/run_campaign.py <campaign_id> --rounds 1
python scripts/campaign_report.py <campaign_id>
```

## File Map

- `storage/schema.sql`, `storage/database.py`, `storage/artifact_store.py`, `storage/writer_actor.py` — SQLite schema v5 (`leases`, `idempotency_keys`, `artifacts`, `artifact_relations`, `claim_evidence`, `dead_ends`, `model_capabilities`), immutable artifact store, and single-writer actor.
- `export/` — Read-only SQLite snapshot backup, JSONL export, secret redaction, SHA-256 verification.
- `migration/` — Normalization, deduplication, provenance, idempotent import, DB validator.
- `intake/` — Candidate registration, human approval gate, campaign workspace initialization.
- `discovery/` — Problem discovery and `strategy_fingerprint.py` (skeleton fingerprinting, dedup, grind detector).
- `formalization/` — Quantifier/assumption preservation (`formalization_validator.py`, `assumption_checker.py`).
- `quota/` — Credential aliases, provider health/cooldowns/failover, `capability_router.py` (wrapping `onnx_health.py`; `BudgetGate` removed).
- `sessions/` — Byte-stable prefix cache (`context_cache.py`, `context_manifest.py`), `codex`/API adapters with stickiness & schema mode, `win_job_object.py`, isolated workspaces, crash recovery.
- `orchestrator/` — State machine, `controller.py`, `worker_pool.py`, `lease_manager.py`, `resource_ledger.py`, `preflight.py`, `obligation_scheduler.py`, `creativity_engine.py`, `exploration_lanes.py`, `policy_optimizer.py`.
- `verification/` — Claim state machine, lineage-wide independent review gate, fail-closed Lean audit, `proof_cache.py`, `computation_cache.py`, `goal_analyzer.py`, `lean_worker.py`.
- `mcp/services/` — Extracted permission-checked service modules (`research_state`, `literature`, `computation`, `lean`, `verification`).
- `benchmarks/` — Frozen replay corpus, passive telemetry metrics, and A/B/C/D multi-trial replay harness.
- `tests/` — Storage/migration, sessions/recovery, quota, verification/Lean, 250-round synthetic test, and Wave 0–4 suites (`54 passed, 2 skipped`).

## Known Remaining Operational Step

- All v1 core modules and v2 incremental upgrade waves (Pre-Wave 0 through Wave 4, schema v5) are implemented and verified (`54 passed, 2 skipped` pytest, `5/5` Go dashboard tests).
- `codex_adapter.py` invokes `codex exec`, and `lean_worker.py` wraps `leanprover-community/repl`; automated tests use pluggable mocks to avoid burning real quota and because `lean`/`lake`/`elan` (`v4.37.0`) are not currently installed on host.
