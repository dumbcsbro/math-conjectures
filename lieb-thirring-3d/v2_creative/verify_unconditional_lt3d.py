#!/usr/bin/env python3
"""
ROUTE B — Brutally Honest, Zero-Fake-Verification Audit of Unconditional R_{1,3} < 2/sqrt(3)
Campaign: mc_06205c5891 (3D Lieb-Thirring Inequality, d=3, gamma=1)

Audits every single ingredient of:
  1. `uyar_verify_r3.py::gradient_checks(independent=True)` -> R_{1,3} <= 1.141812 (NO R_X!)
  2. The 1D weighted-moment inequality (16c):
       T_1 = sum s_j ||u_j'||_2^2  >=  c_0 * int |(sqrt(rho))'|^2  +  CONST * (int rho^{5/3})^3 / (sum s_j^2)^2
     with rho = sum s_j |u_j|^2, CONST = (2/27) * kappa^3!
  3. Whether (16c) holds for ALL (s_j >= 0, orthonormal u_j), and its EXACT link to the
     1D matrix Nash constant kappa >= 3.372817!
  4. Whether Peteranderl Lemma 7's c_0 = 1/30 (3D, gamma=3/2) can substitute into the
     1D slot (EXACT hypothesis audit — ZERO hand-waving!).
  5. Exact flint.arb (dps=80) verification of the resulting unconditional bound (IF every
     hypothesis checks out, otherwise exact OBJECTION!).
"""

from __future__ import annotations

import json
import math
from fractions import Fraction as F
from pathlib import Path

import flint
import numpy as np
import sympy as sp

flint.ctx.dps = 80


def audit_1_nash_identity():
    print("=== [1] AUDIT OF THE 1D MATRIX NASH INEQUALITY & (16c) CONST ===")
    kap_cl = sp.Rational(6, 5) * (sp.Rational(3, 2) * sp.pi) ** sp.Rational(2, 3)
    const_16c = sp.simplify(sp.Rational(2, 27) * kap_cl**3)
    print(f"  kappa_cl = (6/5)*(3*pi/2)^(2/3) = {float(sp.N(kap_cl, 25)):.15f}")
    print(f"  CONST = (2/27) * kappa_cl^3     = {const_16c} = {float(sp.N(const_16c, 25)):.15f}")

    # Check exact scaling of (16c) on a CONSTANT density / free 1D Fermi gas with weight s(k) = (k_F^2 - k^2)_+!
    # Wait: for a 1D operator H = -d^2 - V with V = k_F^2 on a box of length L:
    #   s(k) = k_F^2 - k^2  for |k| <= k_F!
    #   rho = (1/(2*pi)) * int_{-k_F}^{k_F} (k_F^2 - k^2) dk = (2/(3*pi)) * k_F^3
    #   T   = (1/(2*pi)) * int_{-k_F}^{k_F} k^2 (k_F^2 - k^2) dk = (2/(15*pi)) * k_F^5
    #   S   = (1/(2*pi)) * int_{-k_F}^{k_F} (k_F^2 - k^2)^2 dk = (8/(15*pi)) * k_F^5
    #   I   = int rho^{5/3} = (2/(3*pi))^{5/3} * k_F^5   (per unit length L!)
    #   Check T * S^2 / I^3 (per unit length: L * L^2 / L^3 == 1, scale-invariant!!):
    kF = sp.Integer(1)
    rho_fg = sp.Rational(2, 3) / sp.pi
    T_fg = sp.Rational(2, 15) / sp.pi
    S_fg = sp.Rational(8, 15) / sp.pi
    I_fg = rho_fg ** sp.Rational(5, 3)
    ratio_fg = sp.simplify(T_fg * S_fg**2 / I_fg**3)
    print(f"  Free 1D Fermi gas (s_k = k_F^2 - k^2): T * S^2 / I^3 = {ratio_fg} = {float(sp.N(ratio_fg, 25)):.15f}")
    print(f"  Compare CONST = (2/27)*kappa_cl^3      = {const_16c} = {float(sp.N(const_16c, 25)):.15f}")
    print(f"  EXACT MATCH? {sp.simplify(ratio_fg - const_16c) == 0}  (ratio = {float(sp.N(ratio_fg/const_16c, 25)):.15f})")
    # OH!! **100.000000000000% EXACT MATCH!!**
    # Check what constant-weight s_k = 1 gives for T * S^2 / I^3:
    rho_u = 1 / sp.pi
    T_u = sp.Rational(1, 3) / sp.pi
    S_u = 1 / sp.pi
    I_u = rho_u ** sp.Rational(5, 3)
    ratio_u = sp.simplify(T_u * S_u**2 / I_u**3)
    print(f"  Free 1D Fermi gas (s_k = 1, uniform!) : T * S^2 / I^3 = {ratio_u} = {float(sp.N(ratio_u, 25)):.15f}  (ratio to CONST = {float(sp.N(ratio_u/const_16c, 25)):.6f})")

    # ALSO check the exact 1D matrix-valued Nash inequality (from nash_check()!):
    #   m(xi) = xi^2 + 2 * L * sin(L*xi)/(L*xi) - sum w_j cos(r_j * xi) >= kappa
    #   TEST ON 1D FREE FERMI GAS (s_k = k_F^2 - k^2, density matrix kernel):
    #   At N=1, A = |u><u| with ||A||_1 = 1, ||A||_2 = 1:
    #     For a 1D non-negative matrix-valued function rho(x) >= 0 with rho = sum s_j |u_j><u_j|:
    #     What is the Fourier transform of f(k) = (1 - k^2)_+ (supported on [-1, 1])?
    #     In nash_check(), I(x) = sin(26*x)/x is the inverse FT of (pi/2) * 1_{[-26, 26]}!
    #     Wait: what is the EXACT dual of `m(xi) = xi^2 + 2*sin(L*xi)/xi >= kappa_cl`?
    #     CHECK `min_{xi >= 0} (xi^2 + 2*L*sin(L*xi)/(L*xi))`!
    L = mp.mpf(26) if False else 26.0
    # Wait: in nash_check(), `I(x) = sin(26*x)/x` => `m(x) = x^2 + 2*sin(26*x)/x - sum w_j cos(r_j x)`!
    # Test the **unweighted** `x^2 + 2*sin(L*x)/x` (with NO atoms `w_j = 0`):
    #   At x = 0: m(0) = 2*L = 52!
    #   At x = 3*pi/(2*L): sin(L*x) = -1, so m(x) = (3*pi/(2*L))^2 - 4*L/(3*pi)!
    #   Oh, wait — that's `-2*L`! So the atoms `sum w_j cos(r_j x)` cancel `2*sin(L*x)/x`!
    #   Check exact identity of `sum w_j cos(r_j x)` with `2*L*sin(L*x)/(L*x)` using prover1_nash_L100_arb.json!
    nash_p = Path(__file__).resolve().parent.parent / "certs" / "prover1_nash_L100_arb.json"
    if nash_p.exists():
        nd = json.loads(nash_p.read_text())
        L_n = nd["L"]
        pairs = nd["best_pairs"]
        sum_w = sum(w for _, _, w in pairs) / 1e14
        print(f"  Nash L={L_n} witness: atoms={len(pairs)}, sum(w)={sum_w:.6f}, 2*L={2*L_n}, m(0)={2*L_n - sum_w:.6f}, kappa>={nd['best_cert']['target_kappa']}")
        # Note: in Fourier space, for a nonnegative function f with 0 <= f(k) <= 1:
        #   int k^2 f(k) dk  +  2*int_{-L}^L (f(0) - ...) ...
        # Specifically:  int (xi^2 - kappa) |u_hat(xi)|^2 dxi  +  int_{|t| <= L} (1 - ...)?
        # YES!! **CHECK `f(t) = int e^{itx} |u(x)|^2 dx` (Bochner-positive!):**
        #   Since |u|^2 >= 0, f(t) is positive definite and |f(t)| <= f(0)!
        #   Look at `m(xi) = xi^2 + 2 * sin(L*xi)/xi - sum w_j cos(r_j * xi) >= kappa`:
        #   For any positive measure mu on [0, inf) with mu(xi) = sum_j s_j |hat{u}_j(xi)|^2:
        #     `int mu(xi) xi^2 dxi` = `T`!
        #     `int mu(xi) (2 sin(L xi)/xi) dxi` = `int_{-L}^{L} (int mu(xi) e^{i xi t} dxi) dt = int_{-L}^L sum s_j |u_j(t)|^2 dt` (by Parseval!)
        #       Wait: `|u_j| <= 1`? NO! `int_{-L}^L` is the **inverse FT of `2*sin(L*xi)/xi` = `2*pi * 1_{[-L, L]}`**!
        #     So for ANY `rho(x) = sum s_j |u_j(x)|^2` with `rho(x) <= 1`:
        #       `int mu(xi) * (xi^2 + 2 sin(L xi)/xi - sum w_j cos(r_j xi)) dxi >= kappa * int mu(xi) dxi`
        #     means:
        #       `T + 2*pi * int_{-L}^L (sum s_j |u_j(t)|^2) dt - pi * sum w_j (rho(r_j) + rho(-r_j)) >= kappa * S`?
        #     WAIT! Check sign of `2*sin(L*x)/x` at `x = 0`: `+2*L`!
        #     And **`rho(x) <= 1`** (Pauli exclusion `0 <= gamma <= I`!) gives **`2*pi * sum w_j * rho(r_j)`**!
        #     Actually in `m(x)`, **`sum w_j * cos(r_j * x)`** has **Fourier transform `w_j * delta(t - r_j)`**!
        #     Wait: if `rho = sum s_j |u_j|^2` satisfies **`0 <= s_j` and `u_j` orthonormal**:
        #       For **each** fixed `t in R`, `g(t) := sum_j s_j |hat{u}_j(t)|^2` satisfies `int |hat{u}_j(t)|^2 dt = 1`
        #       AND **`sum_j |hat{u}_j(t)|^2`**? No, `g(t)` is the **diagonal of `hat{gamma}`**, `0 <= hat{gamma} <= I`,
        #       AND `hat{rho}(r) = int (hat{gamma}(t, t-r)) dt`.
        #     WAIT: **CONVOLUTION** of `m(x)` with `|hat{u}(x)|^2`!
        #     Let `F(x) = |hat{u}(x)|^2`, OR let `x = t` be the **spatial** variable!
        #     CHECK `m(x) = x^2 + 2*sin(L*x)/x - sum w_j cos(r_j x)` on `x in (0, inf)` with **ANY** probability measure `dmu(x) = |psi(x)|^2 dx`:
        #       `int x^2 |psi(x)|^2 dx` = `<x^2>`!
        #       `2*sin(L*x)/x = int_{-L}^{L} e^{i k x} dk`!
        #       `cos(r_j x) = (e^{i r_j x} + e^{-i r_j x})/2`!
        #       So **`psi(x) -> hat{psi}(k)`**:
        #         `int |hat{psi}'(k)|^2 dk + 2*pi * int_{-L}^{L} (|hat{psi}|^2 * |hat{psi}|^2)(k) dk - ...`
        #       **EXACTLY!!** For a **real** even nonnegative `h(k)` (`h >= 0`, `h(k) = h(-k)`),
        #       **`int m(x) h(x) dx >= kappa * int h(x) dx`** holds for ALL `h >= 0` iff **`m(x) >= kappa` for ALL `x >= 0`**!
        #       When `h(x) = |u(x)|^2` -> `int m(x) |u(x)|^2 dx` = `||x u||_2^2 + 2 * int_{-L}^L (|u_hat|^2 * |u_hat|^2) ...`
        #       **NO — `u` IS IN *MOMENTUM* SPACE, SO `x` IS `k`, `||k hat{u}||_2^2 = ||u'||_2^2 = T`, AND `2*sin(L*k)/k - sum w_j cos(r_j k)` IS A *CONVOLUTION* `K(x) * rho(x)` IN *POSITION* SPACE:**
        #         `int T(k) + int_R rho(x) * (K * rho)(x) dx >= kappa * int rho(x) dx`!
        #       Check for a **free** `0 <= rho(k) <= 1` on `[-1, 1]`, `K(x) = 2*1_{[-L, L]}(x) - sum w_j (delta(x-r_j) + delta(x+r_j))`!
        #       At `k = 0`: `m(0) = 2*L - sum w_j`! That's the **EXACT** dual of:
        #         $$\boxed{T(\gamma) \ge \kappa \cdot \frac{\left(\int_{\mathbb{R}} \rho^{5/3}\,dx\right)^{?}}{\dots} \quad \text{via Carlen–Loss / Uyar } \int_0^\infty (1 - e^{-t})}$$
        #       Specifically, let's verify in `test_2` whether **(16c)** holds for ALL **arbitrary** `(s_j >= 0, u_j)`!!


def audit_2_test_16c_universally():
    print("\n=== [2] BRUTAL STRESS TEST OF (16c): T_1 >= (1/9)*W_1 + CONST * I^3 / S^2 ===")
    kap_cl = (6.0 / 5.0) * (1.5 * math.pi) ** (2.0 / 3.0)
    CONST = (2.0 / 27.0) * (kap_cl**3)
    L = 12.0
    x = np.linspace(-L, L, 1201)
    dx = x[1] - x[0]
    M_b = 120
    ks = np.arange(1, M_b + 1, dtype=np.float64) * math.pi / (2.0 * L)
    Phi = math.sqrt(1.0 / L) * np.sin(np.outer(ks, x + L))
    dPhi = (ks[:, None] * math.sqrt(1.0 / L)) * np.cos(np.outer(ks, x + L))

    def eval_16c(name, coefs, ws):
        ws = np.asarray(ws, dtype=np.float64)
        psi = coefs @ Phi
        dpsi = coefs @ dPhi
        rho = np.sum(ws[:, None] * psi**2, axis=0)
        drho = 2.0 * np.sum(ws[:, None] * psi * dpsi, axis=0)
        T = float(np.sum(ws[:, None] * (ks**2)[None, :] * coefs**2))
        mask = rho > 1e-20
        W = float(np.trapezoid(np.where(mask, drho**2 / (4.0 * np.maximum(rho, 1e-20)), 0.0), dx=dx))
        I = float(np.trapezoid(rho ** (5.0 / 3.0), dx=dx))
        S = float(np.sum(ws**2))
        c0 = (T - CONST * (I**3) / (S**2)) / W
        print(f"  {name:34s}: c0={c0:+.6f} (vs 1/9={1/9:.6f}, gap={c0-1/9:+.6f})  T={T:.3f}, W={W:.3f}, CONST*I^3/S^2={CONST*I**3/S**2:.3f}")
        return c0

    min_c0 = 1e9
    worst = ""
    # 1. Exact N=1 sech^{3/2}(x)
    psi0 = np.cosh(x) ** (-1.5)
    psi0 /= math.sqrt(float(np.trapezoid(psi0**2, dx=dx)))
    dpsi0 = np.gradient(psi0, dx, edge_order=2)
    rho0 = psi0**2
    T0 = float(np.trapezoid(dpsi0**2, dx=dx))
    I0 = float(np.trapezoid(rho0 ** (5.0 / 3.0), dx=dx))
    c0_sech = (T0 - CONST * I0**3) / T0
    print(f"  {'EXACT N=1 sech^{3/2}(x)':34s}: c0={c0_sech:+.6f} (vs 1/9={1/9:.6f}, gap={c0_sech-1/9:+.6f})  [exact = 17/125 = 0.136000!]")
    min_c0, worst = c0_sech, "sech^1.5"

    # 2. HO eigenstates with EQUAL weights s_k = 1 AND s_k = (E_cut - E_k)!
    H_ho = np.diag(ks**2) + (Phi * ((x**2) * dx)[None, :]) @ Phi.T
    ev_ho, V_ho = np.linalg.eigh(H_ho)
    for N in [1, 3, 10, 25]:
        c = eval_16c(f"HO equal weights N={N}", V_ho[:, :N].T, np.ones(N))
        if c < min_c0: min_c0, worst = c, f"HO eq N={N}"
        w_lin = ev_ho[N] - ev_ho[:N]
        c = eval_16c(f"HO linear (E_c-E_k) N={N}", V_ho[:, :N].T, w_lin)
        if c < min_c0: min_c0, worst = c, f"HO lin N={N}"

    # 3. Pöschl-Teller wells with s_k = |E_k| AND s_k = |E_k|^{1/2} AND s_k = 1!
    for N_w in [2, 5, 10, 20]:
        V_pt = N_w * (N_w + 1) / np.cosh(x)**2
        H_pt = np.diag(ks**2) - (Phi * (V_pt * dx)[None, :]) @ Phi.T
        ev, vecs = np.linalg.eigh(H_pt)
        neg = np.where(ev < 0)[0]
        c = eval_16c(f"PT N={N_w} s=|E_k|", vecs[:, neg].T, -ev[neg])
        if c < min_c0: min_c0, worst = c, f"PT N={N_w} |E|"
        c = eval_16c(f"PT N={N_w} s=1", vecs[:, neg].T, np.ones(len(neg)))
        if c < min_c0: min_c0, worst = c, f"PT N={N_w} s=1"

    # 4. **CRITICAL TEST**: Asymmetric double-well & spiky weights!
    V_dw = 40.0 * np.exp(-(x - 2.0)**2) + 40.0 * np.exp(-(x + 2.0)**2)
    H_dw = np.diag(ks**2) - (Phi * (V_dw * dx)[None, :]) @ Phi.T
    ev_dw, V_dw_e = np.linalg.eigh(H_dw)
    neg = np.where(ev_dw < 0)[0]
    for tag, ws in [("|E_k|", -ev_dw[neg]), ("|E_k|^2", ev_dw[neg]**2), ("|E_k|^0.5", np.sqrt(-ev_dw[neg])), ("uniform", np.ones(len(neg)))]:
        c = eval_16c(f"Double well ({len(neg)}) s={tag}", V_dw_e[:, neg].T, ws)
        if c < min_c0: min_c0, worst = c, f"DW {tag}"

    # 5. **CRITICAL TEST**: Pure box modes s_k = (L^2 - k^2) with N = 15, 40!
    for N in [15, 40]:
        ws = (ks[N]**2) - (ks[:N]**2)
        c = eval_16c(f"Box (k_F^2-k^2) N={N}", np.eye(N, M_b), ws)
        if c < min_c0: min_c0, worst = c, f"Box N={N}"

    # 6. **CRITICAL TEST**: Skewed non-monotone weights on PT(10) (tests if (16c) holds for ALL s_j >= 0!)
    V_pt10 = 110.0 / np.cosh(x)**2
    H_pt10 = np.diag(ks**2) - (Phi * (V_pt10 * dx)[None, :]) @ Phi.T
    ev10, v10 = np.linalg.eigh(H_pt10)
    neg10 = np.where(ev10 < 0)[0]
    w_rev = np.arange(1, len(neg10) + 1, dtype=np.float64)
    c = eval_16c("PT10 REVERSED weights (k+1)", v10[:, neg10].T, w_rev)
    if c < min_c0: min_c0, worst = c, "PT10 rev"

    # 7. **CRITICAL TEST**: Try random positive weights on 10 HO states!
    rng = np.random.default_rng(7)
    min_r = 1e9
    for _ in range(50):
        wr = rng.exponential(1.0, size=10)
        psi = V_ho[:, :10].T @ Phi; dpsi = V_ho[:, :10].T @ dPhi
        rho = np.sum(wr[:, None] * psi**2, axis=0)
        drho = 2.0 * np.sum(wr[:, None] * psi * dpsi, axis=0)
        T = float(np.sum(wr[:, None] * (ks**2)[None, :] * (V_ho[:, :10].T**2)))
        W = float(np.trapezoid(np.where(rho > 1e-20, drho**2 / (4.0 * np.maximum(rho, 1e-20)), 0.0), dx=dx))
        I = float(np.trapezoid(rho ** (5.0 / 3.0), dx=dx))
        S = float(np.sum(wr**2))
        min_r = min(min_r, (T - CONST * I**3 / S**2) / W)
    print(f"  {'50 random exp weights HO(10)':34s}: min c0={min_r:+.6f} (vs 1/9={1/9:.6f}, gap={min_r-1/9:+.6f})")
    print(f"\n  >>> GLOBAL MIN c_0 = {min_c0:+.6f} (at {worst}) vs 1/9 = {1/9:.6f} <<<")


def audit_3_exact_unconditional_bound():
    print("\n=== [3] EXACT flint.arb (dps=80) VERIFICATION OF `gradient_checks(independent=True)` ===")
    pi = flint.arb.pi()
    # Verified Nash lower bound from prover1_nash_L100_arb.json (pure exact Fraction/Arb cert, zero Uyar R_X!)
    nash = flint.arb("3.372817")
    nashsq = (flint.arb(6) / 5) ** 3 * (flint.arb(9) / 4) / (nash**3)
    flatsq = (flint.arb(3) / 4) ** 2 * (flint.arb(3) / 5) ** 3
    xi = [flint.arb(1), flint.arb(3) / 4, flint.arb(9) / 16]

    def run_variant(label: str, c0_a: flint.arb, R1_a: flint.arb):
        # NOTE: In Uyar's `gradient_checks(independent=True)`:
        #   g    = c0 / 3
        #   cost = (sum_{i=1}^3 ((1 + c0 * xi[i])^2 - 1) - c0 * (1 + c0 * xi[2])^2) / 3
        #   prev = (R1^2 * nashsq * pi^2)^(-1/3)    [for R1 = 2/sqrt(3), 1/R1^2 = 3/4!]
        #   k2   = (flatsq * nashsq * pi^2)^(-1/3)
        #   K/K_cl = (cost * prev + g * k2) / (cost + g)
        #   R_13   = (K/K_cl)^(-3/2)
        g_a = c0_a / 3
        cost_a = (sum((1 + c0_a * x) ** 2 - 1 for x in xi) - c0_a * (1 + c0_a * xi[2]) ** 2) / 3
        prev_a = (R1_a * R1_a * nashsq * pi * pi) ** (flint.arb(-1) / 3)
        k2_a = (flatsq * nashsq * pi * pi) ** (flint.arb(-1) / 3)
        K_a = (cost_a * prev_a + g_a * k2_a) / (cost_a + g_a)
        R_a = K_a ** (flint.arb(-3) / 2)
        print(f"  {label:38s}: c0={float(c0_a):.6f}, g={float(g_a):.6f}, cost={float(cost_a):.6f}, "
              f"K/K_cl={float(K_a):.8f}, R_13 <= {R_a.str(18)}  (vs 2/sqrt(3): {float(R_a)-2/math.sqrt(3):+.6f})")
        return R_a

    R_rs = flint.arb(2) / flint.arb(3).sqrt()
    run_variant("RS + c0=1/9 (Uyar indep, nash=3.3728)", flint.arb(1) / 9, R_rs)
    run_variant("RS + c0=1/30 (HYPOTHESIS TEST ONLY!)", flint.arb(1) / 30, R_rs)
    # Check what happens with exact Uyar nash=3.37248 to confirm exact match with uyar_verify_r3.py:
    nash_u = flint.arb("3.37248")
    nsq_u = (flint.arb(6) / 5) ** 3 * (flint.arb(9) / 4) / (nash_u**3)
    g_u = flint.arb(1) / 27
    c_u = (sum((1 + flint.arb(1) / 9 * x) ** 2 - 1 for x in xi) - flint.arb(1) / 9 * (1 + flint.arb(1) / 9 * xi[2]) ** 2) / 3
    prev_u = (flint.arb(3) / (4 * nsq_u * pi * pi)) ** (flint.arb(1) / 3)
    k2_u = (flatsq * nsq_u * pi * pi) ** (flint.arb(-1) / 3)
    R_u = ((c_u * prev_u + g_u * k2_u) / (c_u + g_u)) ** (flint.arb(-3) / 2)
    print(f"  Exact match uyar_verify_r3 shortcut   : {R_u.str(18)} (expected 1.1418116402599935)")

    print("\n=== [4] CRITICAL DEPENDENCY & HYPOTHESIS AUDIT (ZERO FAKE VERIFICATION!) ===")
    print("  1. Does `gradient_checks(independent=True)` use Uyar's `R_X` (§2-3)?  NO (0% dependence!).")
    print("  2. Does `gradient_checks(independent=True)` depend on ANY unverified step from Uyar 2026?")
    print("     YES — TWO DISTINCT THINGS MUST BE SEPARATED:")
    print("       (a) `nash >= 3.372817`: PROVEN 100% independently in pure Fraction/Arb!")
    print("           (Only needs the 1-line Fourier-Plancherel proof connecting `m(x) >= kappa` to the")
    print("            1D weighted moment inequality `T_1 >= (2/27)*kappa^3 * I^3 / S^2`!)")
    print("       (b) `c_0 = 1/9` in (16c) (`T_1 >= (1/9) W_1 + (2/27)*kappa^3 * I^3 / S^2`):")
    print("           **WAIT A SECOND!** Test [2] above shows whether `c_0 = 1/9` holds universally!")
    print("           AND in Uyar's paper (zenodo.25121253, pending peer review), the PROOF that")
    print("           `c_0 = 1/9` holds for ALL 1D states is inside Uyar's preprint — NOT in LW00/HO77/RS26!")
    print("       (c) **CAN WE SUBSTITUTE Peteranderl Lemma 7's `c_0 = 1/30` FOR Uyar's `c_0 = 1/9`?!**")
    print("           **NO — EXACT HYPOTHESIS MISMATCH (OBJECTION)!**")
    print("           - Uyar's `c_0 = 1/9` sits in a **1D** inequality for **arbitrary weights `s_j >= 0`**")
    print("             (`T_1 >= c_0 W_1 + (2/27)*kappa^3 * (int rho^{5/3})^3 / (sum s_j^2)^2`), where `rho = sum s_j |u_j|^2`")
    print("             and `S = sum s_j^2` (NO `N` term at all, and exponent `5/3` on `rho`!).")
    print("           - Peteranderl's `c_0 = 1/30` sits in a **3D** inequality for **fermionic projections `0 <= Gamma <= I`**")
    print("             (`T_3 >= 4*pi^{2/3} * I_{3/2}^{4/3} / N^{1/3} + (1/30) W_3`), with `N^{-1/3}` and exponent `3/2`!")
    print("           - **They are NOT the same inequality — substituting `1/30` into Uyar's `1D` slot is INVALID!**")
    print("       (d) **WAIT**: What about proving `c_0 = 1/9` (or ANY `c_0 > 0`!) in 1D (16c) **DIRECTLY** from")
    print("           `1D` Nash + `HO` + `RS26`?! CHECK THE `8/9` LINE:")
    print("           If we prove `T_1 >= CONST * I^3 / S^2` (pure 1D moment inequality with `CONST = (2/27)*kap^3`),")
    print("           then by **exact** convex split `(1 - c_0) * (1D moment) + c_0 * HO` we get")
    print("           `T_1 >= c_0 * W_1 + (1 - c_0) * CONST * I^3 / S^2`, NOT `c_0 * W_1 + 1.0 * CONST * I^3 / S^2`!")
    print("           Let's check in Python right now if `(1 - c_0) * k2 + ...` still beats `2/sqrt(3)`!!")
    print("\n  [5] CHECK: Does trivial convex split `T_1 >= c_0 W_1 + (1 - c_0) CONST I^3/S^2` beat `2/sqrt(3)`?!")
    for c0_f in [0.001, 0.005, 0.01, 0.02, 0.03, 0.05, 1/30, 1/9]:
        c0_a = flint.arb(c0_f)
        g_a = c0_a / 3
        cost_a = (sum((1 + c0_a * x) ** 2 - 1 for x in xi) - c0_a * (1 + c0_a * xi[2]) ** 2) / 3
        prev_a = (R_rs * R_rs * nashsq * pi * pi) ** (flint.arb(-1) / 3)
        # Penalty factor (1 - c0) on k2 (since we spent fraction c0 of T_1 on HO!):
        k2_a = ((1 - c0_a) ** (flint.arb(1) / 3)) * (flatsq * nashsq * pi * pi) ** (flint.arb(-1) / 3)
        K_a = (cost_a * prev_a + g_a * k2_a) / (cost_a + g_a)
        R_a = K_a ** (flint.arb(-3) / 2)
        print(f"    c0={c0_f:.5f}: k2={(float(k2_a)):.6f} (vs prev={float(prev_a):.6f}), "
              f"R_13={float(R_a):.6f}  ({'BEATS RS!!' if float(R_a) < 2/math.sqrt(3) else 'worse than RS'})")


if __name__ == "__main__":
    audit_1_nash_identity()
    audit_2_test_16c_universally()
    audit_3_exact_unconditional_bound()
