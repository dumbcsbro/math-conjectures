# 3D Lieb–Thirring ($d=3, \gamma=1$) Results & Verification Code

Self-contained bundle of verified certificates, exact proof write-ups, adversarial tests, and refutations — **no orchestration harness code required**.

Read the full preprint first: **[`PREPRINT.pdf`](PREPRINT.pdf)** (LaTeX source: [`PREPRINT.tex`](PREPRINT.tex), Markdown: [`PREPRINT.md`](PREPRINT.md)).

## Contents

- `PREPRINT.pdf` / `PREPRINT.tex` / `PREPRINT.md` — complete 5-page preprint (clearly separating **PROVED**, **VERIFIED (conditional)**, **CONJECTURED**, and **REFUTED**).
- `certs/`
  - `CERT_L_REPORT.md` — referee report for `CERT L` (`R_{1,3} <= [1.129555092735764365045 +/- 4.93e-22]`, conditional on Uyar Dec 12, 2026).
  - `verify_certL_standalone.py` — standalone zero-float `Fraction` + `flint.arb` replay of all 6 certificate layers.
  - `prover1_certL_arb.json`, `prover1_nash_L100_arb.json`, `prover1_nash_L100_den96_arb.json` — rigorous Arb certificates.
  - `uyar_verify_r3.py` — reference module loaded by `verify_certL_standalone.py`.
- `v2_creative/`
  - `UNCONDITIONAL_11517_PROOF.md` — complete 5-line unconditional proof of Theorem (B1) + Route A/B audit.
  - `CALLBACK_FINDINGS_CB18.md` — sharp `c_B* = 1/18` discovery, `eq. (3.9)` IBP reduction, and 5th-KdV refutation.
  - `technique_cards_v2.json` — 7 structured cross-subfield technique cards + 4 exact objections.
  - `verify_unconditional_lt3d.py` — `flint.arb` (`dps=80`) + `sympy` verification of Theorem (B1) and Route B bounds.
  - `test_cB_18_adversarial.py` — 46+ adversarial scalar/Bloch/matrix/Nelder–Mead tests for `c_B* = 1/18`.
  - `test_routeA_radial_tau.py` — Route A oracle (`1.136104`) vs convex mixture (`1.141913`).
  - `test_frank_ivanisvili_and_tau_r.py`, `test_arXiv2610_2612.py`, `test_peteranderl_d3.py`, `test_three_cards.py` — supporting exact calculations and counterexamples.

## Requirements

Python `>= 3.11`, `python-flint`, `sympy`, `mpmath`, `numpy`, `scipy`.

## Quick Verification

```powershell
# Replay all 6 CERT L layers (exact Fraction + flint.arb)
python certs/verify_certL_standalone.py

# Verify Theorem (B1) (exact kappa_cl) and Route B arithmetic in Arb (dps=80)
python v2_creative/verify_unconditional_lt3d.py

# Adversarial stress-tests for Conjecture 1 (c_B* = 1/18)
python v2_creative/test_cB_18_adversarial.py
```
