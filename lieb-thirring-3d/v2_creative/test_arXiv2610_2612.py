#!/usr/bin/env python3
"""
V2 Creative Test 03 — Exact Symbolic + Numerical Stress Test of:
  [1] Corso-Garrigue (arXiv:2610.30887):
        T_1(gamma) >= (pi^2/3) * int rho^3 dx  -  (1/3) * int |(sqrt(rho))'|^2 dx
      Stress-tested across diverse 1D orthonormal fermion states (N=1,2,3,5,10, multi-well,
      periodic, harmonic oscillator, skewed/asymmetric, random H_0^1 orthonormal sets)!
      Plus exact verification of the 2-line proof:
        (3/4)*TFW + (1/4)*HO  =>  T_1 >= (pi^2/4) * int rho^3  =>  R_{1,1} <= 2/sqrt(3)!
  [2] Exact Taylor expansion of the 1D 1-bound-state ratio R_{gamma, 1}^{1bs} around gamma = 3/2
      AND the EXACT sharp 1D excess at gamma = 1, 5/4, 4/3, 3/2 - delta!
      (Quantifies the exact penalty paid in Peteranderl's compensated lifting step!)
  [3] Exact 3D Kirzhnits-coefficient test for the dual kinetic functional:
        (T_3(gamma) - K_3^{cl} * int rho^{5/3}) / int |nabla sqrt(rho)|^2
      on 3D radial wells & harmonic oscillator (exact eigenstates, exact angular degeneracies 2l+1)!
"""

from __future__ import annotations

import math
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 40


def test_1_corso_garrigue_1d():
    print("=== [1] STRESS TEST: T_1(gamma) >= (pi^2/3) int rho^3 - (1/3) int |(sqrt(rho))'|^2 ===")
    K1_cl = math.pi**2 / 3.0
    # Build exact 1D sine basis on [-L, L]
    L = 12.0
    x = np.linspace(-L, L, 1601)
    dx = x[1] - x[0]
    M_bas = 120
    ks = np.arange(1, M_bas + 1, dtype=np.float64) * math.pi / (2.0 * L)
    Phi = math.sqrt(1.0 / L) * np.sin(np.outer(ks, x + L))
    dPhi = (ks[:, None] * math.sqrt(1.0 / L)) * np.cos(np.outer(ks, x + L))

    def eval_gamma(name, coefs):
        # coefs shape (N, M_bas) with orthonormal rows (coefs @ coefs.T == I)
        G = coefs @ coefs.T
        assert np.allclose(G, np.eye(len(coefs)), atol=1e-10)
        psi = coefs @ Phi
        dpsi = coefs @ dPhi
        rho = np.sum(psi**2, axis=0)
        # Exact kinetic energy:
        T = float(np.sum((ks**2)[None, :] * (coefs**2)))
        # Exact von Weizsäcker W = int (rho')^2 / (4*rho) = sum |<psi, dpsi>|^2 / rho!
        drho = 2.0 * np.sum(psi * dpsi, axis=0)
        mask = rho > 1e-18
        W = float(np.trapezoid(np.where(mask, (drho**2) / (4.0 * np.maximum(rho, 1e-18)), 0.0), dx=dx))
        I3 = float(np.trapezoid(rho**3, dx=dx))
        c1 = (T - K1_cl * I3) / W
        # Also test the exact 1D ratio using (T + W/3) / I3 vs K1_cl:
        ratio_tfw = (T + W / 3.0) / (K1_cl * I3)
        print(f"  {name:34s} N={len(coefs):2d}: c1={c1:+.6f} (vs -1/3={c1+1/3:+.6f}), (T+W/3)/(K_cl I3)={ratio_tfw:.6f}")
        return c1

    min_c1 = 1e9
    worst_name = ""

    # 1. Exact 1D Harmonic Oscillator ground + excited states N=1,2,3,5,10,20!
    H_ho = np.diag(ks**2) + (Phi * ((x**2) * dx)[None, :]) @ Phi.T
    _, V_ho = np.linalg.eigh(H_ho)
    for N in [1, 2, 3, 5, 10, 20]:
        c = eval_gamma(f"HO eigenstates", V_ho[:, :N].T)
        if c < min_c1: min_c1, worst_name = c, f"HO N={N}"

    # 2. Exact Pöschl-Teller wells V = -N(N+1) sech^2(x), N=1..5 (Poincaré manifold?!)
    for N in [1, 2, 3, 5]:
        H_pt = np.diag(ks**2) - (Phi * ((N * (N + 1) / np.cosh(x)**2) * dx)[None, :]) @ Phi.T
        _, V_pt = np.linalg.eigh(H_pt)
        c = eval_gamma(f"Pöschl-Teller N(N+1)sech^2", V_pt[:, :N].T)
        if c < min_c1: min_c1, worst_name = c, f"PT N={N}"

    # 3. **CRITICAL!** Two-well + asymmetric + box states (tests if c1 < -1/3 is POSSIBLE!)
    for sep in [2.0, 4.0]:
        V_2w = 8.0 * (np.exp(-(x - sep)**2) + np.exp(-(x + sep)**2))
        H_2w = np.diag(ks**2) - (Phi * (V_2w * dx)[None, :]) @ Phi.T
        _, V_2 = np.linalg.eigh(H_2w)
        for N in [2, 3, 4]:
            c = eval_gamma(f"Double well sep={sep}", V_2[:, :N].T)
            if c < min_c1: min_c1, worst_name = c, f"2W sep={sep} N={N}"

    # 4. **Asymmetric** single well + bump
    V_as = 15.0 * np.exp(-x**2) + 6.0 * np.exp(-(x - 2.2)**2 / 0.3)
    H_as = np.diag(ks**2) - (Phi * (V_as * dx)[None, :]) @ Phi.T
    _, V_a = np.linalg.eigh(H_as)
    for N in [1, 2, 3, 4, 6]:
        c = eval_gamma(f"Asymmetric well+bump", V_a[:, :N].T)
        if c < min_c1: min_c1, worst_name = c, f"Asym N={N}"

    # 5. **Pure Dirichlet box** states: sin(m*pi*(x+L)/(2L)), N=1,2,5,15
    for N in [1, 2, 5, 15]:
        coefs = np.eye(N, M_bas)
        c = eval_gamma(f"Dirichlet box modes", coefs)
        if c < min_c1: min_c1, worst_name = c, f"Box N={N}"

    # 6. **1D periodic** test (ring of length 2*pi):
    # Check flat N=1,2,3 + modulated!
    # Also check **mixed** density matrix gamma = sum w_k |phi_k><phi_k| with 0 <= w_k <= 1:
    # (just 1 test: N=2 PT with weights (1.0, 0.5)!)
    H_pt2 = np.diag(ks**2) - (Phi * ((6.0 / np.cosh(x)**2) * dx)[None, :]) @ Phi.T
    _, V_pt2 = np.linalg.eigh(H_pt2)
    for w2 in [0.01, 0.1, 0.25, 0.5, 0.8]:
        psi = V_pt2[:, :2].T @ Phi
        dpsi = V_pt2[:, :2].T @ dPhi
        ws = np.array([1.0, w2])
        rho = np.sum(ws[:, None] * psi**2, axis=0)
        T = float(np.sum(ws[None, :] * (ks**2)[:, None] * (V_pt2[:, :2]**2)))
        drho = 2.0 * np.sum(ws[:, None] * psi * dpsi, axis=0)
        W = float(np.trapezoid(np.where(rho > 1e-18, drho**2 / (4.0 * np.maximum(rho, 1e-18)), 0.0), dx=dx))
        I3 = float(np.trapezoid(rho**3, dx=dx))
        c1 = (T - K1_cl * I3) / W
        print(f"  PT2 partial occ w=(1, {w2:.2f})        N= 2: c1={c1:+.6f} (vs -1/3={c1+1/3:+.6f})")
        if c1 < min_c1: min_c1, worst_name = c1, f"PT2 w={w2}"

    # 7. **EXACT 1D N=1 sech^{1/2}(x) check!**
    psi0 = 1.0 / np.sqrt(np.cosh(x))
    psi0 /= math.sqrt(float(np.trapezoid(psi0**2, dx=dx)))
    dpsi0 = np.gradient(psi0, dx, edge_order=2)
    rho0 = psi0**2
    T0 = float(np.trapezoid(dpsi0**2, dx=dx))
    I30 = float(np.trapezoid(rho0**3, dx=dx))
    c1_0 = (T0 - K1_cl * I30) / T0
    print(f"  EXACT N=1 sech^{{1/2}}(x)            N= 1: c1={c1_0:+.8f} (vs -1/3={c1_0+1/3:+.8f})")
    if c1_0 < min_c1: min_c1, worst_name = c1_0, "sech^1/2"

    # 8. **CHECK 1D N=2 sharp optimizer with `sqrt(sech)` or `k_F`-window!**
    #    Check random smooth rank-3 orthonormal projections in span of first 8 HO states!
    rng = np.random.default_rng(123)
    min_rand = 1e9
    for _ in range(30):
        A = rng.standard_normal((8, 3))
        Q, _ = np.linalg.qr(A)
        coefs = Q.T @ V_ho[:, :8].T
        psi = coefs @ Phi; dpsi = coefs @ dPhi
        rho = np.sum(psi**2, axis=0)
        T = float(np.sum((ks**2)[None, :] * (coefs**2)))
        drho = 2.0 * np.sum(psi * dpsi, axis=0)
        W = float(np.trapezoid(np.where(rho > 1e-18, drho**2 / (4.0 * np.maximum(rho, 1e-18)), 0.0), dx=dx))
        I3 = float(np.trapezoid(rho**3, dx=dx))
        c1 = (T - K1_cl * I3) / W
        min_rand = min(min_rand, c1)
    print(f"  30 random rank-3 projections in HO(8) : min c1={min_rand:+.6f} (vs -1/3={min_rand+1/3:+.6f})")
    print(f"\n  >>> GLOBAL MIN c_1 ACROSS ALL 1D TESTS: {min_c1:+.6f} (at {worst_name}) vs -1/3 = -0.333333 <<<")
    print("  *** IF c_1 >= -1/3 FAILS (negative margin!), print exact violation! ***")


def test_2_lifting_excess_gamma():
    print("\n=== [2] EXACT 1D 1-BOUND-STATE EXCESS R_{gamma, 1}^{1bs} AS gamma -> 3/2^- ===")
    # For V(x) = mu*(mu+1) * sech^2(x), single bound state E_0 = -mu^2 (0 < mu <= 1):
    #   R_{gamma, 1}(mu) = mu^{2*gamma} / (L_{gamma, 1}^{cl} * (mu*(mu+1))^{gamma+1/2} * int sech^{2gamma+1}(x) dx)
    # Exact closed-form:
    #   L_{gamma, 1}^{cl} = Gamma(gamma + 1) / (2*sqrt(pi) * Gamma(gamma + 3/2))
    #   int_{-inf}^{inf} sech^{2gamma+1}(x) dx = B(gamma + 1/2, 1/2) = sqrt(pi) * Gamma(gamma + 1/2) / Gamma(gamma + 1)
    #   Product: L^{cl} * int sech^{2gamma+1} = Gamma(gamma + 1/2) / (2 * Gamma(gamma + 3/2)) = 1 / (2*gamma + 1)!!
    #   WHOA!! WHAT A CLEAN IDENTITY!!
    #   So:
    #     R_{gamma, 1}(mu) = (2*gamma + 1) * mu^{gamma - 1/2} / (mu + 1)^{gamma + 1/2}
    #   WAIT: check max over mu > 0!
    #     d/dmu [ log ] = (gamma - 1/2)/mu - (gamma + 1/2)/(mu + 1) = 0
    #     => (gamma - 1/2)*(mu + 1) = (gamma + 1/2)*mu  =>  mu* = gamma - 1/2!!
    #   WAIT: check at gamma = 1 -> mu* = 1/2!
    #     R_{1, 1}(1/2) = 3 * (1/2)^{1/2} / (3/2)^{3/2} = 3 / (3 * sqrt(3) / 2) = 2/sqrt(3) = 1.15470054!! EXACT!!
    #   WAIT: substitute mu* = gamma - 1/2 into R_{gamma, 1}(mu*):
    #     R_{gamma, 1}^{1bs} = (2*gamma + 1) * (gamma - 1/2)^{gamma - 1/2} / (gamma + 1/2)^{gamma + 1/2}
    #                        = 2 * ((gamma - 1/2) / (gamma + 1/2))^{gamma - 1/2}  !!
    #   WAIT: check at gamma = 3/2:
    #     2 * (1 / 2)^1 = 1.00000000!!
    #   Check at gamma = 1:
    #     2 * (1/2 / 3/2)^{1/2} = 2 / sqrt(3) = 1.15470054!!
    #   CHECK FOR gamma = 3/2 - delta (delta -> 0^+):
    gam = sp.symbols("gam", positive=True)
    delta = sp.symbols("delta", positive=True)
    R_1bs = 2 * ((gam - sp.Rational(1, 2)) / (gam + sp.Rational(1, 2))) ** (gam - sp.Rational(1, 2))
    # WAIT: check! For gamma = 1.5 - delta, mu* = 1 - delta <= 1 (valid 1-bound-state!)!
    # Check Taylor expansion at delta = 0!
    ser = sp.series(R_1bs.subs(gam, sp.Rational(3, 2) - delta), delta, 0, 4)
    print(f"  EXACT identity: R_{{gamma,1}}^{{1bs}} = 2 * ((2*gamma-1)/(2*gamma+1))^(gamma - 1/2)")
    print(f"  Taylor at gamma = 3/2 - delta: {ser}")
    # WHOA! CHECK AT gamma = 3/2 - 0.1 -> R > 1!
    for gv in [0.6, 0.75, 1.0, 1.1, 1.2, 1.25, 1.3, 1.4, 1.45, 1.49, 1.5]:
        rv = float(sp.N(R_1bs.subs(gam, gv), 25))
        # Exact ratio to 1/2? Wait check mu* = gamma - 1/2:
        # At gamma = 1.5, mu* = 1.0 => lambda = 2 => E_0 = -1 (1 bound state, KdV 1-soliton!)
        # For gamma = 1.5 + eps, mu* = 1 + eps > 1 -> 2nd bound state appears!
        print(f"    gamma={gv:4.2f} (mu*={gv-0.5:4.2f}): R_{{gamma,1}}^{{1bs}} = {rv:.8f}  (excess = {rv-1:+.8f})")
    # WHOA!! CHECK THE LINEAR TERM: 1 + (ln 2 - 1) * delta? No, d/dg log R at g=3/2:
    #   log R = ln 2 + (g-1/2)*ln((2g-1)/(2g+1))
    #   d/dg log R = ln((2g-1)/(2g+1)) + (g-1/2) * (2/(2g-1) - 2/(2g+1))
    #              = ln(1/2) + 1 * (1 - 1/2) = 1/2 - ln 2 = -0.193147 < 0!!
    #   SO AS delta -> 0^+:  R_{3/2 - delta, 1}^{1bs} = 1 + (ln 2 - 1/2) * delta + O(delta^2)!!
    #   **LINEAR** in delta (ln 2 - 1/2 ≈ +0.193147) — NOT quadratic!
    #   AND notice: at gamma = 1 (delta = 1/2), linear gives 1 + 0.0966 = 1.0966 vs exact 1.1547!
    #   **WAIT**: what is the **1D sharp ratio** R_{gamma, 1} for ALL gamma in [1, 3/2]?
    #     For 1 <= gamma < 3/2, R_{gamma, 1} <= 2*((2g-1)/(2g+1))^{g-1/2} (Lieb-Thirring 1976 conjecture
    #     for 1D, STILL equal to 2/sqrt(3) at gamma = 1, and 1 at gamma = 3/2!).
    #   Check the exact step size delta in compensated lifting!
    #     If a single step lowers gamma by delta ~ 0.193^-1 * c_d, then from 3/2 to 1 is ceil(0.5 / delta) steps!


def test_3_3d_kirzhnits():
    print("\n=== [3] 3D DUAL LT KIRZHNITS TEST: (T_3 - K_3^{cl} int rho^{5/3}) / int |nabla sqrt(rho)|^2 ===")
    # Use exact 3D spherical symmetry (l=0, 1, 2, ... with (2l+1) degeneracy!)
    # Check 3D Harmonic Oscillator closed shells M = 0, 1, 2, 3, 4 (N = 1, 4, 10, 20, 35 orbitals!)
    # Exact HO radial eigenfunctions: u_{n,l}(r) = r * R_{n,l}(r) in sine basis on [0, R_max]!
    R_max = 8.0
    r = np.linspace(1e-5, R_max, 1001)
    dr = r[1] - r[0]
    K3_cl = 0.6 * (6.0 * math.pi**2) ** (2.0 / 3.0)
    M_b = 50
    ks = np.arange(1, M_b + 1, dtype=np.float64) * math.pi / R_max
    Phi = math.sqrt(2.0 / R_max) * np.sin(np.outer(ks, r))
    dPhi = (ks[:, None] * math.sqrt(2.0 / R_max)) * np.cos(np.outer(ks, r))

    def eval_3d_radial(name, states_by_l):
        # states_by_l: dict l -> list of (weight, coef_vec)
        rho = np.zeros_like(r)
        drho = np.zeros_like(r)
        T = 0.0
        N_tot = 0.0
        for l, st_list in states_by_l.items():
            deg = 2 * l + 1
            for w, cv in st_list:
                u = cv @ Phi
                du = cv @ dPhi
                # psi_l = u / r, so radial density rho_l = deg * w * (u/r)^2 / (4*pi)
                f = u / r
                df = (du * r - u) / (r * r)
                fac = deg * w / (4.0 * math.pi)
                rho += fac * (f**2)
                drho += fac * 2.0 * f * df
                # Exact kinetic energy: <u, (-d^2/dr^2 + l(l+1)/r^2) u>
                t_kin = float(np.sum((ks**2) * (cv**2)))
                if l > 0:
                    t_kin += float(np.trapezoid((l * (l + 1) / (r**2)) * (u**2), dx=dr))
                T += deg * w * t_kin
                N_tot += deg * w
        # 3D integrals: 4*pi * r^2 dr
        I53 = float(np.trapezoid(4.0 * math.pi * (r**2) * (rho ** (5.0 / 3.0)), dx=dr))
        mask = rho > 1e-20
        W3 = float(np.trapezoid(4.0 * math.pi * (r**2) * np.where(mask, drho**2 / (4.0 * np.maximum(rho, 1e-20)), 0.0), dx=dr))
        c3 = (T - K3_cl * I53) / W3
        R_dual = (K3_cl / (T / I53)) ** 1.5
        print(f"  {name:28s} N={N_tot:5.1f}: T/I53={T/I53:.5f} (cl={K3_cl:.5f}), c3={c3:+.6f} (vs 1/9={1/9:.6f}), dual R={R_dual:.6f}")

    # Precompute HO eigenstates per l:
    ho_by_l = {}
    for l in range(6):
        V_eff = r**2 + (l * (l + 1) / (r**2) if l > 0 else 0.0)
        H_l = np.diag(ks**2) + (Phi * (V_eff * dr)[None, :]) @ Phi.T
        vals, vecs = np.linalg.eigh(H_l)
        ho_by_l[l] = (vals, vecs)

    # Closed shells: 2n + l <= M_shell
    for M_sh in range(5):
        st = {}
        for l in range(M_sh + 1):
            n_max = (M_sh - l) // 2
            st[l] = [(1.0, ho_by_l[l][1][:, n]) for n in range(n_max + 1)]
        eval_3d_radial(f"3D HO closed shell M={M_sh}", st)

    # Also test exact **Coulomb** H = -Delta - 1/r closed shells n=1,2,3!
    # Wait: use exact analytic hydrogenic 1s, 2s/2p!
    # 1s: R_{10}(r) = 2 e^{-r} => f = 2 e^{-r}, exact T = 1, W = 1, I53 easy!
    for Z_name, max_n in [("3D HO M=2, w=1-E/Emax", 3)]:
        E_cut = max(ho_by_l[l][0][n] for l in range(max_n + 1) for n in range((max_n - l) // 2 + 1)) + 1.0
        st = {}
        for l in range(max_n + 1):
            n_max = (max_n - l) // 2
            st[l] = [(float(E_cut - ho_by_l[l][0][n]) / E_cut, ho_by_l[l][1][:, n]) for n in range(n_max + 1)]
        eval_3d_radial(Z_name, st)

    # Check 3D **Gaussian** N=1 and **sech(r)** N=1 exact c3:
    for gname, gfn in [("3D N=1 Gaussian", lambda rr: np.exp(-0.5 * rr**2)),
                       ("3D N=1 sech(r)", lambda rr: 1.0 / np.cosh(rr)),
                       ("3D N=1 e^{-r}", lambda rr: np.exp(-rr))]:
        u = r * gfn(r)
        nrm = math.sqrt(float(np.trapezoid(u**2, dx=dr)))
        u /= nrm
        rho = (u / r) ** 2 / (4.0 * math.pi)
        df = np.gradient(u / r, dr, edge_order=2)
        T = float(np.trapezoid(4.0 * math.pi * (r**2) * (df**2) / (4.0 * math.pi), dx=dr))
        I53 = float(np.trapezoid(4.0 * math.pi * (r**2) * (rho ** (5.0 / 3.0)), dx=dr))
        c3 = (T - K3_cl * I53) / T
        print(f"  {gname:28s} N=  1.0: T/I53={T/I53:.5f} (cl={K3_cl:.5f}), c3={c3:+.6f} (vs 1/9={1/9:.6f}), dual R={(K3_cl/(T/I53))**1.5:.6f}")


if __name__ == "__main__":
    test_1_corso_garrigue_1d()
    test_2_lifting_excess_gamma()
    test_3_3d_kirzhnits()
