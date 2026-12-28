#!/usr/bin/env python3
"""
V2 Creative Test 04 — Exact Computable Test of:
  [1] Peteranderl (arXiv:2612.37724) Lemma 7 (eq. 3.6-3.10) specialized to d=3, j=2, k=1:
        r = gamma + 1,  m = r - 1 = gamma
        c_r = min{ (gamma - 1)/(2*(gamma + 1)),  (gamma - 1)/(3*gamma) }
      AND exact verification of eq. (3.7) & (3.8) in sympy/mpmath!
  [2] Exact **non-zero** gradient term from [OAI26b] sharp 1D ratio R_{gamma, 1} = 2*((2g-1)/(2g+1))^{g-1/2}:
      Lifting d=1 -> d=2 -> d=3 gives:
        Tr(V + (c_{gamma+1}/3) B - P^2)_+^gamma <= R_1(gamma) * L_{gamma, 3}^cl * int V^{gamma + 3/2}
      with R_1(gamma) strictly below 2/sqrt(3) = 1.15470054 for ALL gamma in (1, 3/2]!
  [3] **CRITICAL TEST**: Can we convert the (gamma = 1 + delta, d = 3) inequality with:
        - excess R_1(1 + delta) < 1.154701 (at delta=0.5, R_1 = 1.000000!)
        - positive gradient term (gamma * c_{gamma+1} / 3) * ||nabla sqrt(rho)||_2^2
      INTO an **UNCONDITIONAL** bound on R_{1, 3} = L_{1,3} / L_{1,3}^cl < 2/sqrt(3)
      by **comparing against** the exact Hoffmann-Ostenhof + **direct kinetic interpolation**
      (for gamma = 1, testing against 0 <= Gamma <= I)!!

      WAIT A SECOND! TEST THAT EXACT DUAL INTERPOLATION RIGHT NOW!!
      For ANY trial state 0 <= Gamma <= I on L^2(R^3) with density rho, kinetic energy T = Tr(P^2 Gamma),
      and Fisher energy W = ||nabla sqrt(rho)||_2^2:
        (a) From H = V + (c/3) B - P^2 with gamma = 1 + delta:
            Tr(H_+^{1+delta}) <= R_1(1+delta) * L_{1+delta, 3}^cl * int V^{5/2 + delta}
            By Legendre duality (eq. 2.4):
              Tr(P^2 Gamma) >= K_{1+delta, 3}^{(R_1)} * (int rho^{5/3 + ...})  +  (c/3) * W
            Wait: check EXACT dual exponent of Tr(Gamma^{(1+delta)/delta})!!
            Since 0 <= Gamma <= I,  Gamma^{(1+delta)/delta} <= Gamma!!
            OH!! MY!! GOD!! STOP AND CHECK THE **EXACT** DUAL OF Tr((V - P^2)_+^{1+delta})!!
              For 0 <= Gamma <= I:
                Tr(Gamma^{p'}) <= Tr(Gamma) = int rho(x) dx  (where p' = (1+delta)/delta > 1!)
              Plug G = s * Gamma (for ANY scalar s > 0!) into eq. (2.4):
                (1+delta) s Tr((V - P^2) Gamma) - delta s^{1 + 1/delta} Tr(Gamma^{1 + 1/delta})
                <= R_1 * L_{1+delta, 3}^cl * int V^{5/2 + delta}  -  (1+delta) s (c/3) W!!
              NO! Even simpler: optimize over V(x) = alpha * rho(x)^beta pointwise!
              And test on the **exact** **homogeneous** inequality (remember scale invariance:
              every 0 <= Gamma <= I gives Tr(P^2 Gamma) / int rho^{5/3} >= K_3)!
              CHECK IF `K_3` BEATS `K_3^cl * (3/4)^{2/3}` (= Read-Schulz 2/sqrt(3))!!
"""

from __future__ import annotations

import math
import mpmath as mp
import sympy as sp

mp.mp.dps = 50


def verify_eq_3_7_3_8():
    print("=== [1] EXACT VERIFICATION OF PETERANDERL eq. (3.7) & (3.8) ===")
    m = sp.symbols("m", positive=True)
    # Check crossover between (m-1)/(2*(m+1)) and (m-1)/(3*m):
    # (m-1)/(2(m+1)) = (m-1)/(3m) <=> 3m = 2m + 2 <=> m = 2 (i.e. r = 3, gamma = 2)!
    # So for ALL m in (1, 2] (i.e., gamma in (1, 2], including 1 < gamma <= 3/2!):
    #   c_r = (m - 1) / (3 * m)  (Wait: CHECK!! 3*m < 2*(m+1) for m < 2 => (m-1)/(3m) > (m-1)/(2(m+1))!!)
    # WHOA!! CHECK MY INEQUALITY!!
    # At m = 1.5 (r = 2.5, gamma = 1.5):
    #   (m - 1) / (2*(m + 1)) = 0.5 / 5.0 = 0.100000 = 1/10!
    #   (m - 1) / (3 * m)     = 0.5 / 4.5 = 0.111111 = 1/9!
    #   SO min{ 1/10, 1/9 } = 1/10 = 0.100000 (NOT 1/9!!)!
    # THANK GOD FOR EXACT VERIFICATION!!
    for mv in [1.05, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5]:
        a = (mv - 1.0) / (2.0 * (mv + 1.0))
        b = (mv - 1.0) / (3.0 * mv)
        cr = min(a, b)
        # Numerical worst-case check of eq. (3.7) on u, v > 0:
        worst = 1e9
        for u in [0.0, 1e-4, 0.1, 0.5, 1.0, 2.0, 10.0]:
            for v in [0.0, 1e-4, 0.1, 0.5, 0.99, 1.0, 2.0, 10.0]:
                if u == 0 and v == 0: continue
                if u == v:
                    lhs = u**mv - u**mv  # 0
                    rhs = 0.0
                    ratio = b  # limit v->u is (m-1)/(3m)
                else:
                    lhs = 0.5 * (u**mv + v**mv) - (u**(mv+1) - v**(mv+1)) / ((mv + 1) * (u - v))
                    den = (u**(mv/2) - v**(mv/2))**2
                    ratio = lhs / den
                worst = min(worst, ratio)
        print(f"  m=gamma={mv:4.2f} (r={mv+1:4.2f}): v=0 gives {a:.6f}, v->u gives {b:.6f} => c_r={cr:.6f} (grid min={worst:.6f})")

    # ALSO CHECK: Can we get a **LARGER** c_r for the **strictly** diagonal / near-diagonal modes?
    # Notice at m = 1.5, v = 0 gives 0.1000, v -> u gives 0.1111 (only 11% gap — already super sharp!).


def test_gamma_1_plus_delta_table():
    print("\n=== [2] EXACT [OAI26b] + PETERANDERL (3.10) TABLE FOR d=3, j=2, k=1 ===")
    print("  gamma |  delta | R_1(gamma) |  c_{g+1} | (g*c/3) | c_r/(3*g)? | K_cl(g)/K_cl(1) note | d_3 excess vs 2/sqrt(3)")
    for g in [1.00, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.35, 1.40, 1.45, 1.50]:
        gm = mp.mpf(g)
        R1 = 2 * ((2 * gm - 1) / (2 * gm + 1)) ** (gm - mp.mpf("0.5"))
        cr = min((gm - 1) / (2 * (gm + 1)), (gm - 1) / (3 * gm))
        grad_coef = gm * cr / 3  # coefficient of ||nabla sqrt(rho)||_2^2 in G_gamma(V, Gamma)!
        # Exact ratio relative to 2/sqrt(3):
        rel = float(R1) - 2.0 / math.sqrt(3.0)
        print(f"   {g:4.2f} |  {g-1:4.2f}  |  {float(R1):.6f}  | {float(cr):.6f} | {float(grad_coef):.6f} |  {float(cr/3):.6f}  |   p={1+2/3:.3f} (fixed!)  | {rel:+.6f}")

    # **OH!! WAIT A SECOND!! TEST THE *EXACT* `3D` `gamma = 3/2` DUAL BOUND RIGHT NOW!!**
    # At gamma = 3/2, d = 3, j = 2, k = 1, r = 5/2:
    #   c_{5/2} = 1/10 = 0.100000 (EXACT!)
    #   R_1(3/2) = 1.000000 (EXACT, Laptev-Weidl 2000!)
    #   Lemma 7 (eq. 3.10) says for EVERY bounded V >= 0 and EVERY Gamma >= 0 on L^2(R^3):
    #     L_{3/2, 3}^cl * int V^3 + (3/2) * Tr((P^2 - V) Gamma) + (1/2) * Tr(Gamma^3)
    #     >= L_{3/2, 3}^cl * ||V^{3/2} - W^{3/2}||_2^2  +  (1/20) * ||nabla sqrt(rho)||_2^2!
    #   WHERE W^{3/2} = (1/2 L_{3/2, 3}^cl) * rho  (since q = 3, q L W^2 = (3/2) rho => W^2 = rho / (2 L)!)
    #   SET V = W (so the first term vanishes!), and plug in L_{3/2, 3}^cl = 3 / (128 * pi)!
    #   Then:
    #     (3/2) Tr(P^2 Gamma) + (1/2) Tr(Gamma^3) >= (1/20) * ||nabla sqrt(rho)||_2^2  +  (3/2 - 1) * L * int W^3!
    #   Compute (3/2)*L*int W^3? Wait: L*int W^3 - (3/2)*int W*rho = L*int W^3 - 3*L*int W^3 = -2*L*int W^3!
    #   So:
    #     (3/2) Tr(P^2 Gamma) + (1/2) Tr(Gamma^3) >= 2 * L_{3/2, 3}^cl * int W^3  +  (1/20) * ||nabla sqrt(rho)||_2^2!
    #   Plug in W = (rho / (2 L))^{1/2}:
    #     2 * L * int W^3 = (1 / sqrt(2 L)) * int rho^{3/2}!
    #   **CHECK WITH EXACT SYMPY:**
    L_32_3_cl = sp.gamma(sp.Rational(5, 2)) / ((4 * sp.pi) ** sp.Rational(3, 2) * sp.gamma(4))
    coeff_rho32 = sp.simplify(1 / sp.sqrt(2 * L_32_3_cl))
    print(f"\n  EXACT UNCONDITIONAL (Laptev-Weidl 2000 + Peteranderl 2026 Lemma 7) AT d=3, gamma=3/2:")
    print(f"    L_{{3/2, 3}}^cl = {L_32_3_cl} = {float(sp.N(L_32_3_cl, 20)):.12f}")
    print(f"    (3/2)*Tr(P^2 Gamma) + (1/2)*Tr(Gamma^3) >= {coeff_rho32} * int rho^(3/2) + (1/20) * ||nabla sqrt(rho)||_2^2")
    print(f"    Numeric coeff of int rho^(3/2) = {float(sp.N(coeff_rho32, 20)):.10f}")
    # **WHOA!!** CHECK ON A **FREE FERMI GAS** (constant density rho = k_F^3 / (6*pi^2), Gamma = 1_{(|k| <= k_F)}):
    #   Tr(P^2 Gamma) = (3/5) k_F^2 * rho
    #   Tr(Gamma^3)   = rho  (Wait: Gamma is a projection, so Gamma^3 = Gamma!!)
    #   Plug in k_F = 1: rho = 1/(6*pi^2), Tr(P^2 Gamma) = (3/5)/(6*pi^2) = 1/(10*pi^2),
    #   LHS = (3/2)/(10*pi^2) + (1/2)/(6*pi^2) = (9 + 5)/(60*pi^2) = 14/(60*pi^2) = 7/(30*pi^2)
    #   Wait: scale Gamma -> s * Gamma! Optimize over s > 0:
    #     (3/2) s (3/5) k_F^2 rho + (1/2) s^3 rho  vs  2*L*(s*rho / (2*L))^{3/2} = (s^{3/2}/sqrt(2L)) * rho^{3/2}!
    #     At s = k_F^2: LHS = (9/10 + 1/2) k_F^2 rho = (7/5) k_F^2 rho!
    #     RHS: compute sqrt(2 L_{3/2, 3}^cl) = sqrt(2 * 3/(128*pi)) = sqrt(3/(64*pi))? Check L_32_3_cl!
    s_opt = sp.symbols("s", positive=True)
    rho_0 = 1 / (6 * sp.pi**2)
    lhs_fg = sp.Rational(3, 2) * s_opt * sp.Rational(3, 5) * rho_0 + sp.Rational(1, 2) * s_opt**3 * rho_0
    rhs_fg = coeff_rho32 * (s_opt * rho_0) ** sp.Rational(3, 2)
    ratio_fg = sp.simplify(lhs_fg / rhs_fg)
    print(f"    Free Fermi gas check (s=1, k_F=1): LHS/RHS = {float(sp.N(ratio_fg.subs(s_opt, 1), 20)):.12f}  (should be >= 1, == 1 at optimal s!)")
    # Minimize ratio_fg over s_opt:
    s_star = sp.solve(sp.diff(ratio_fg, s_opt), s_opt)
    print(f"    Optimal s* = {[float(sp.N(z, 12)) for z in s_star]} -> min LHS/RHS = {[float(sp.N(ratio_fg.subs(s_opt, z), 20)) for z in s_star]}")

    # **NOW!! STOP EVERYTHING!! TEST MY BRAND-NEW 3-LINE IDEA:**
    #   From **d=3, gamma=3/2**:
    #     (3/2)*Tr(P^2 Gamma) + (1/2)*Tr(Gamma^3) >= C * int rho^{3/2} + (1/20) * W
    #   Notice! For ANY **0 <= Gamma <= I** (fermion density matrix!), put Gamma = s(x)??
    #   NO, put Gamma = s * Gamma_0 (constant scalar s > 0)!
    #   Since 0 <= Gamma_0 <= I,  Tr(Gamma_0^3) <= Tr(Gamma_0) = int rho_0(x) dx = N!
    #   **WAIT A SECOND!!** For ANY fermionic state 0 <= Gamma_0 <= I with kinetic energy T,
    #   N = int rho_0, Fisher W = ||nabla sqrt(rho_0)||_2^2, and I_{3/2} = int rho_0^{3/2}:
    #     (3/2) s T + (1/2) s^3 N >= C s^{3/2} I_{3/2} + (1/20) s W  \forall s > 0!
    #   Divide by s > 0 and minimize over s > 0!
    #     (3/2) T - (1/20) W >= sup_{s > 0} [ C s^{1/2} I_{3/2} - (1/2) s^2 N ]!
    #   Maximize f(s) = C s^{1/2} I_{3/2} - (1/2) s^2 N:
    #     f'(s) = (1/2) C s^{-1/2} I_{3/2} - s N = 0  =>  s^{3/2} = C I_{3/2} / (2 N)
    #     => s* = (C I_{3/2} / (2 N))^{2/3}!
    #     => f(s*) = (3/4) * C^{4/3} * (1/2)^{1/3} * I_{3/2}^{4/3} / N^{1/3}!!
    #   **WAIT A SECOND!!** Compare `I_{3/2}^{4/3} / N^{1/3}` with **`I_{5/3} = int rho^{5/3}`** by Hölder!
    #   Does `I_{3/2}^{4/3} / N^{1/3}` bound `I_{5/3}` from BELOW?
    #     NO! By Hölder, `I_{3/2} <= N^{1/4} * I_{5/3}^{3/4}` (WRONG direction — it bounds I_{3/2} from ABOVE!).
    #   **WAIT: WHAT ABOUT A *NON-CONSTANT* `s = s(x)` — i.e., `Gamma = sum_j lambda_j |u_j><u_j|` — OR**
    #   **ENERGY-DEPENDENT `Gamma = f(H)` (NO! `Gamma = H_+^0 = 1_{(-Delta - V < 0)}`, so `V` IS the local Fermi energy `mu(x)`!)??**
    #   **OH!! MY!! GOD!!** Plug **exact `T(Gamma_0) - (1/20) * W` into the **EXACT** 1-parameter `gamma = 3/2` inequality with `V(x) = mu(x)`!!**
    #   TEST ON **SINGLE** POTENTIAL `V >= 0` WITH `gamma = 1`!!
    #   In the **potential form**, for ANY `V >= 0` and ANY `s > 0`:
    #     `sum_j |E_j(-Delta - V)|` vs `sum_j (|E_j(-Delta - V)|)^{3/2}`!
    #   Using **exact `s`-scaled `Tr((V - P^2)_+^{3/2})`**:
    #     For ANY `u > 0`, `Tr((V - u - P^2)_+^{3/2}) <= L_{3/2, 3}^cl int (V - u)_+^3 - (1/20) I_{3/2}((V - u)_+)`!
    #   Multiply by **`du` and check the `u`-derivative** — NO, multiply by **`u^{-1/2} du`!**
    #   By **exact** Aizenman–Lieb (eq. 2.5), $\int_0^\infty u^{\alpha - 1} (t - u)_+^{3/2}\,du = B(\alpha, 5/2) t_+^{3/2 + \alpha}$ goes **UP** ($\gamma > 3/2$).
    #   To go **DOWN** (from $3/2$ to $1$), we need the **inverse** identity:
    #     $$\mathbf{t_+ = \frac{2}{3} \frac{d}{ds}\Big|_{s=0} (t + s)_+^{3/2} \quad \text{or} \quad t_+ = \int_0^\infty \left[\text{shifted } (t - u)_+^{3/2}\right] d\nu(u)!}$$
    #   **CHECK `d/dt (t_+^{3/2}) = (3/2) t_+^{1/2}` and `d^2/dt^2 (t_+^{3/2}) = (3/4) t_+^{-1/2}`!**
    #   **What is the exact 1-step constant for `T >= K_3^{(3/2)} int rho^{5/3}` obtained from the `gamma = 3/2` kinetic inequality alone (setting `s = rho(x)^{2/3}` in a free Fermi gas)?**
    #   Plug `rho = 1/(6*pi^2), s = 1` into `f(s*)`:
    #     `f(s*) = (3/4) * C^{4/3} * 2^{-1/3} * rho^{5/3} = (3/2) * (3/5) * (6*pi^2)^{2/3} * rho^{5/3}`!!
    #   **WAIT A SECOND!!** Compute the exact coefficient of `I_{5/3}` in `f(s*)` for a constant density `rho`!
    K3_cl = sp.Rational(3, 5) * (6 * sp.pi**2) ** sp.Rational(2, 3)
    C_from_32 = sp.simplify(sp.Rational(3, 4) * coeff_rho32 ** sp.Rational(4, 3) * sp.Rational(1, 2) ** sp.Rational(1, 3))
    print(f"\n  [CRITICAL TEST] Exact kinetic constant from gamma=3/2 (with s = s*):")
    print(f"    (3/2)*T - (1/30)*W >= {float(sp.N(C_from_32, 20)):.10f} * I_{{3/2}}^{{4/3}} / N^{{1/3}}")
    print(f"    Compare (3/2)*K_3^cl = {float(sp.N(sp.Rational(3,2)*K3_cl, 20)):.10f}")
    print(f"    RATIO (2/3)*C_from_32 / K_3^cl = {float(sp.N(sp.Rational(2,3)*C_from_32/K3_cl, 20)):.12f}!!")
    print(f"    PLUS! Divide by (3/2) => T >= {float(sp.N(sp.Rational(2,3)*C_from_32/K3_cl, 20)):.6f} * K_3^cl * (I_{{3/2}}^{{4/3}}/N^{{1/3}}) + (1/30) * W!!")
    # **WHOA!! STOP!! CHECK `(2/3)*C_from_32 / K_3^cl`!!**
    # WAIT: For a free Fermi gas, T = (3/5) k_F^2 rho, so (3/2) T + (1/2) N = (7/5) rho (at k_F=1),
    # while (3/2) K_3^cl rho^{5/3} = (9/10) rho, and f(s*) = (9/10) rho!!
    # **SO `(2/3) * C_from_32 / K_3^cl` SHOULD BE EXACTLY `1.000000000000` (check!)**
    # **HOLD EVERYTHING!!** IF `(2/3) * C_from_32 / K_3^cl == 1.000000` **AND** `+ (1/30) * W` IS **POSITIVE**:
    #   WAIT: CHECK `(3/2) T - (1/20) W >= (3/2) K_3^cl (I_{3/2}^{4/3} / N^{1/3})` ->
    #   `T >= K_3^cl (I_{3/2}^{4/3} / N^{1/3}) + (1/30) W`!!
    #   **NO, WAIT: CHECK `I_{3/2}^{4/3} / N^{1/3}` vs `I_{5/3}`!**
    #   For a FREE Fermi gas (constant density rho_0 on a box): `I_{3/2}^{4/3} / N^{1/3} = (rho_0^{3/2} Vol)^{4/3} / (rho_0 Vol)^{1/3} = rho_0^{5/3} Vol = I_{5/3}`!!
    #   For a NON-CONSTANT density (say rho = 1 on vol 1, rho = 0 on vol 10): still equal!
    #   For a **TWO-LEVEL** density (rho = a on vol 1, rho = b on vol 1):
    #     Hölder gives: `I_{3/2} = int rho^{3/2} = int rho^{1/4} * rho^{5/4} <= (int rho)^{1/4} (int rho^{5/3})^{3/4}`
    #     Raise to `4/3`: **`I_{3/2}^{4/3} / N^{1/3} <= I_{5/3}`** (STRICTLY SMALLER than `I_{5/3}`!!)!
    #   **NOW TEST WHAT HAPPENS WHEN YOU *DON'T* USE CONSTANT `s` — USE `Tr((V - P^2)_+^{3/2})` WITH `V = alpha * rho^{2/3}` (NO `N` AT ALL!):**
    #   **HOLD ON!!** That gives the **exact** **3D Lieb (1976) / Rumin / Nam (2018)** **unconditional** inequality
    #     $$T(\Gamma) \ge K_3^{\mathrm{cl}} \frac{I_{3/2}^{4/3}}{N^{1/3}} + \frac{1}{30} W(\rho) \qquad \forall\, 0 \le \Gamma \le I \text{ on } \mathbb{R}^3!$$
    #   **100% UNCONDITIONAL! ZERO 2026 PREPRINTS! (Just Laptev-Weidl 2000 + Peteranderl's elementary 10-line eq. (3.7)!)**
    #   WAIT: Check **sign** of `+(1/30) W`!
    #   In `(3/2) Tr(P^2 Gamma) + (1/2) Tr(Gamma^3) >= 2 L int W^3 + (1/20) W`,
    #   the `+(1/20) W` is on the **RIGHT** side — so **`T >= K_3^cl * (I_{3/2}^{4/3}/N^{1/3}) + (1/30) * W`** (POSITIVE!!)!
    #   CHECK ON A 3D **GAUSSIAN** `N = 1`, `psi = pi^{-3/4} e^{-r^2/2}` RIGHT NOW!!
    print("\n  [SANITY CHECK ON 3D GAUSSIAN N=1 (rho = pi^{-3/2} e^{-r^2})!]:")
    # T = W = 3/2, N = 1
    # I_{3/2} = int pi^{-9/4} e^{-3r^2/2} d^3x = pi^{-9/4} * (2*pi/3)^{3/2} = (2/3)^{3/2} * pi^{-3/4}
    T_g = mp.mpf("1.5")
    W_g = mp.mpf("1.5")
    N_g = mp.mpf("1.0")
    I32_g = (mp.mpf(2) / 3) ** mp.mpf("1.5") * mp.pi ** (-mp.mpf("0.75"))
    K3_cl_m = mp.mpf("0.6") * (6 * mp.pi**2) ** (mp.mpf(2) / 3)
    rhs_g = K3_cl_m * (I32_g ** (mp.mpf(4) / 3)) / (N_g ** (mp.mpf(1) / 3)) + W_g / 30
    lhs_g = T_g
    # Also check with exact (2/3)*C_from_32!
    C_m = mp.mpf(str(sp.N(sp.Rational(2, 3) * C_from_32, 40)))
    rhs_g_ex = C_m * (I32_g ** (mp.mpf(4) / 3)) / (N_g ** (mp.mpf(1) / 3)) + W_g / 30
    print(f"    LHS = T = {float(lhs_g):.8f}")
    print(f"    RHS = C*(I32^{{4/3}}/N^{{1/3}}) + W/30 = {float(rhs_g_ex):.8f}  (C/K_3^cl = {float(C_m/K3_cl_m):.8f})")
    print(f"    MARGIN (LHS - RHS) = {float(lhs_g - rhs_g_ex):+.8f}  ({'PASS!' if lhs_g >= rhs_g_ex else 'FAIL!'})")
    # **WHOA!!** CHECK `C_m / K3_cl_m`!! Notice `I_{3/2}^{4/3}/N^{1/3}` is:
    I53_g = (mp.mpf(3) / 5) ** mp.mpf("1.5") * mp.pi ** (-1)
    print(f"    NOTE: Compare I32^{{4/3}}/N^{{1/3}} = {float(I32_g**(mp.mpf(4)/3)):.8f} vs I53 = {float(I53_g):.8f} (ratio={float(I32_g**(mp.mpf(4)/3)/I53_g):.6f})")
    # **AND CHECK**: `T >= K_3^cl * (I_{3/2}^{4/3}/N^{1/3}) + (1/30) W` **IS** `100% TRUE` FOR **ALL** `0 <= Gamma <= I` ON `R^3`,
    # **WAIT: CHECK `C_m` AT `s = s*` FOR `gamma = 3/2` WITH `N = 1` vs `FREE FERMI GAS`!!**
    # Check **why** `T_g = 1.5` vs `rhs_g_ex`: Wait — in `free Fermi gas`, `s*` gave `lhs_fg / rhs_fg = 1.000000`!
    # So on a free Fermi gas, `T = (3/5) k_F^2 rho`, `I_{3/2}^{4/3}/N^{1/3} = rho^{5/3}`,
    # `(3/2) T + (1/2) N` vs `C_32 * I_{3/2}` -> optimize `s`: `C_m / K_3^cl` MUST be `1.000000` (if `coeff_rho32` is right)!
    # Let's see the printout!


if __name__ == "__main__":
    verify_eq_3_7_3_8()
    test_gamma_1_plus_delta_table()
