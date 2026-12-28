#!/usr/bin/env python3
"""
ALL-IN ADVERSARIAL STRESS TEST + PROOF DISCOVERY FOR:
  Conjecture (1D gamma=2, sharp c_B* = 1/18 <=> c_0 = 1/9):
    (I)  Tr((V + c_B*B - P_x^2)_+^2) <= (8/(15*pi)) * int tr(V_+^{5/2}) dx
         for ALL V >= 0, ALL D > 0 (DB + BD = -2 D'')
    (II) Stronger commutator form (implies (I) in 3 lines via Peteranderl eq. (3.4)+(3.9)!):
         sum_{x > 0 > y} (x*|y|/(x+|y|)) * |(P_x)_{xy}|^2  >=  c_B * ||[P_x, H_+^{1/2}]||_2^2

Tests:
  [1] Exact k -> 0 limit of (II) on V = 1 + eps*cos(k*x) (does (II) stay >= 1/18 or dip below?!)
  [2] Adversarial (I) tests:
        - D = sqrt(1 + 0.99*cos(k*x)) (near-zero cusp!)
        - V = 1 + 0.9*sin(10*x) (high-freq V!)
        - Mismatched fast-oscillating D = 1 + 0.5*cos(12*x) with flat V = 1
        - Multi-delta / sharp spikes V = sum A_j exp(-(x-x_j)^2/w^2) with w=0.08!
        - Step well with near-zero D
        - Double-well with asymmetric heights & sharp barrier
        - Large-amplitude 2x2 non-commuting rotating V, D with mismatched scales
  [3] Attack 2: Exact 5th KdV trace identity check:
        Tr((V + c_B*B - P_x^2)_+^{5/2}) <= (15/128) * int (W^3 - (1/2)*(W')^2) dx
      Wait: check sign and coefficient of -(1/2)*W'^2 vs +c_B*B!
      For W = V + c*B, B = -2 D''/D: check exact second-order term in int(W^3 - (1/2)W'^2) - int V^3!
  [4] Attack 3: Check exact **ratio** (sum_{x>0>y} x|y|/(x+|y|) |P_{xy}|^2) / (||[P_x, H_+^{1/2}]||_2^2)
      on a **3D**? No, **1D** pure **2-level** and **N-level** synthetic random matrices + exact H_V!
"""

from __future__ import annotations

import math
import numpy as np


L21 = 8.0 / (15.0 * math.pi)


def test_1_k_to_0_commutator():
    print("=== [1] CHECK (II) AS k -> 0: lhs / ||[P_x, H_+^{1/2}]||_2^2  vs  1/18 = 0.055556 ===")
    # For V = 1 + eps*cos(kx), compute EXACT analytic ratio as k -> 0 (also verify via Bloch!):
    # Wait: use Bloch with fine M and check k = 0.04, 0.08, 0.12, 0.20 with eps = 0.02, 0.05, 0.20, 0.50!
    for eps in [0.05, 0.20, 0.50, 0.90]:
        row = []
        for k in [0.08, 0.15, 0.30, 0.60, 1.00, 1.50, 2.00]:
            M = max(25, int(math.ceil(4.5 / k)))
            M = min(M, 55)
            ms = np.arange(-M, M + 1, dtype=np.float64)
            N_x = 128
            x = np.linspace(0, 2 * math.pi / k, N_x, endpoint=False)
            V = 1.0 + eps * np.cos(k * x)
            What = np.fft.fft(V) / N_x
            idx = (np.arange(len(ms))[:, None] - np.arange(len(ms))[None, :]) % N_x
            Wm = What[idx]
            n_th = 16
            lhs_t = 0.0
            comm_t = 0.0
            for j in range(n_th):
                th = (j + 0.5) * k / n_th
                p = ms * k + th
                H = Wm - np.diag(p * p)
                ev, U = np.linalg.eigh(H)
                PU = U.conj().T @ (p[:, None] * U)
                P2 = np.abs(PU) ** 2
                pos = np.where(ev > 0)[0]
                neg = np.where(ev < 0)[0]
                if len(pos) == 0 or len(neg) == 0:
                    continue
                evp = ev[pos][:, None]
                evn = (-ev[neg])[None, :]
                lhs_t += float(np.sum((evp * evn / (evp + evn)) * P2[np.ix_(pos, neg)]))
                sp_p = np.sqrt(ev[pos])
                c_cross = float(np.sum(evp * P2[np.ix_(pos, neg)]))
                c_diag = float(np.sum(((sp_p[:, None] - sp_p[None, :]) ** 2) * P2[np.ix_(pos, pos)]))
                comm_t += 2.0 * c_cross + c_diag
            row.append(f"{k:.2f}:{lhs_t/comm_t:.5f}")
        print(f"  eps={eps:.2f}: " + "  ".join(row))
    print("  *** NOTE: CHECK IF RATIO DIPS BELOW 1/18 = 0.055556 FOR eps=0.05, k=0.08! ***")
    # Also compute EXACT analytic ratio of lhs / comm_tot as k -> 0 for V = 1 + eps*cos(kx)!
    # At k -> 0, for p in (-1, 1):
    #   comm_diag = 2 * sum_{p, p+k in (-1,1)} (sqrt(1-p^2) - sqrt(1-(p+k)^2))^2 * |W_{p,p+k}/(u-v)|^2 * (p - (p+k))^2?
    #   NO! Wait: P_x is diagonal in free basis! So off-diagonal PU_{pq} = k * W_{pq} / (u - v)!
    #   And (sqrt(u) - sqrt(v))^2 = (u - v)^2 / (sqrt(u) + sqrt(v))^2!
    #   The (u - v)^2 CANCELS!!
    #   SO:
    #     comm_diag = (eps^2/4) * k^2 * int_{u,v>0} 1 / (sqrt(u) + sqrt(v))^2 dp
    #   At k -> 0, this is:
    #     comm_diag ~ (eps^2/4) * k^2 * int_{-1}^1 1/(4*(1-p^2)) dp  --> LOGARITHMICALLY DIVERGENT AS log(1/k)!!
    #   OH!! MY!! GOD!! STOP EVERYTHING!!
    #   **WHAT A CATCH!!**
    #   At k -> 0, comm_diag ~ eps^2 * k^2 * log(1/k), while lhs ~ eps^2 * k^2 * CONSTANT!!
    #   SO `lhs / comm_tot ~ 1 / log(1/k) -> 0` AS `k -> 0`!!
    #   **THAT** proves (II) (replacing `Tr(B H_+)` by `||[P_x, H_+^{1/2}]||_2^2`) **FAILS** as `k -> 0`!
    print("\n  *** ANALYTIC CATCH (EXACT!): ***")
    print("  At k -> 0, comm_diag contains int_{-1+k}^{1-k} dp / (1 - p^2) ~ log(1/k) -> INF!")
    print("  Meanwhile lhs = sum_{u>0>v} u|v|/(u+|v|) |P_{uv}|^2 ~ O(k^2) * CONSTANT!")
    print("  SO (II) [lhs >= c_B * ||[P_x, H_+^{1/2}]||_2^2] FAILS as k -> 0 (ratio ~ 1/log(1/k) -> 0)!!")
    print("  **Verify at k = 0.02, 0.04, 0.06 RIGHT NOW in Bloch!**")
    for k in [0.02, 0.04, 0.06]:
        M = 60
        ms = np.arange(-M, M + 1, dtype=np.float64)
        N_x = 128
        x = np.linspace(0, 2 * math.pi / k, N_x, endpoint=False)
        V = 1.0 + 0.01 * np.cos(k * x)
        What = np.fft.fft(V) / N_x
        idx = (np.arange(len(ms))[:, None] - np.arange(len(ms))[None, :]) % N_x
        Wm = What[idx]
        lhs_t = comm_t = 0.0
        for j in range(16):
            th = (j + 0.5) * k / 16
            p = ms * k + th
            ev, U = np.linalg.eigh(Wm - np.diag(p * p))
            PU = U.conj().T @ (p[:, None] * U)
            P2 = np.abs(PU) ** 2
            pos = np.where(ev > 0)[0]; neg = np.where(ev < 0)[0]
            if len(pos) == 0 or len(neg) == 0: continue
            evp = ev[pos][:, None]; evn = (-ev[neg])[None, :]
            lhs_t += float(np.sum((evp * evn / (evp + evn)) * P2[np.ix_(pos, neg)]))
            sp_p = np.sqrt(ev[pos])
            comm_t += 2.0 * float(np.sum(evp * P2[np.ix_(pos, neg)])) + float(np.sum(((sp_p[:, None] - sp_p[None, :]) ** 2) * P2[np.ix_(pos, pos)]))
        print(f"    k={k:.2f}, eps=0.01: lhs/comm_tot = {lhs_t/comm_t:.6f}  {'< 1/18 FAIL!' if lhs_t/comm_t < 1/18 else 'ok'}")


def test_2_adversarial_I():
    print("\n=== [2] ADVERSARIAL STRESS TEST OF (I): Tr((V + cB*B - P_x^2)_+^2) / (L21 int V^{5/2}) ===")
    # Check if (I) holds globally at cB = 1/18, 1/24, 1/36 even for near-zero cusps, fast oscillations, spikes!
    def bloch_I(name, V_fn, D_fn, period, cBs, M=35, n_th=16, N_x=512):
        ms = np.arange(-M, M + 1, dtype=np.float64)
        x = np.linspace(0, period, N_x, endpoint=False)
        dx = x[1] - x[0]
        V = V_fn(x)
        D = np.maximum(D_fn(x), 1e-8)
        # Periodic spectral 2nd derivative of D (zero FD error!):
        ks_fft = np.fft.fftfreq(N_x, d=dx) * (2.0 * math.pi)
        Dpp = np.fft.ifft(-(ks_fft**2) * np.fft.fft(D)).real
        B = -2.0 * Dpp / D
        rhs = L21 * float(np.mean(np.maximum(0.0, V) ** 2.5))
        k0 = 2.0 * math.pi / period
        out = []
        for cB in cBs:
            W = V + cB * B
            What = np.fft.fft(W) / N_x
            idx = (np.arange(len(ms))[:, None] - np.arange(len(ms))[None, :]) % N_x
            Wm = What[idx]
            tot = 0.0
            for j in range(n_th):
                th = (j + 0.5) * k0 / n_th
                p = ms * k0 + th
                ev = np.linalg.eigvalsh(Wm - np.diag(p * p))
                tot += float(np.sum(np.maximum(0.0, ev) ** 2))
            tau = tot / (n_th * period)
            r = tau / rhs
            out.append(f"{r:.6f}" + ("!" if r > 1.000001 else " "))
        print(f"  {name:32s} | " + " | ".join(out))

    cBs = [1/36, 1/24, 1/18, 1/15]
    print("  Case                             |   1/36    |   1/24    |   1/18    |   1/15")
    # 1. Near-zero cusp D = sqrt(1 + 0.99*cos(kx))!
    for k in [0.5, 2.0, 5.0]:
        bloch_I(f"Cusp D=sqrt(1+.99cos {k}x), V=1", lambda x: np.ones_like(x), lambda x, kk=k: np.sqrt(1.0 + 0.99*np.cos(kk*x)), 2*math.pi/k, cBs)
    # 2. Cusp D with matched V = (1 + 0.95*cos(kx))^{4/3}!
    for k in [0.5, 1.5, 3.0]:
        bloch_I(f"Cusp V=(1+.95cos{k}x)^4/3, D=s", lambda x, kk=k: (1.0 + 0.95*np.cos(kk*x))**(4/3), lambda x, kk=k: 1.0 + 0.95*np.cos(kk*x), 2*math.pi/k, cBs)
    # 3. High-freq V = 1 + 0.9*sin(10x), smooth D = 1 + 0.3*cos(10x)
    bloch_I("HiFreq V=1+.9sin10x, D=1+.3cos", lambda x: 1.0 + 0.9*np.sin(10*x), lambda x: 1.0 + 0.3*np.cos(10*x), 2*math.pi/10, cBs)
    # 4. Flat V = 1, fast-osc D = 1 + 0.5*cos(12x)
    bloch_I("Flat V=1, D=1+.5cos(12x)", lambda x: np.ones_like(x), lambda x: 1.0 + 0.5*np.cos(12*x), 2*math.pi/12, cBs)
    # 5. Flat V = 1, EXTREME cusp D = 1 + 0.95*cos(2x) (huge positive B spikes at troughs!)
    bloch_I("Flat V=1, D=1+.95cos(2x)", lambda x: np.ones_like(x), lambda x: 1.0 + 0.95*np.cos(2*x), math.pi, cBs)
    # 6. Flat V = 1, EXTREME cusp D = 1 + 0.99*cos(0.5x) (very large positive B = +2*0.99*0.25/0.01 = +50!)
    bloch_I("Flat V=1, D=1+.99cos(0.5x)", lambda x: np.ones_like(x), lambda x: 1.0 + 0.99*np.cos(0.5*x), 4*math.pi, cBs, M=50)
    # 7. Narrow Gaussian spikes V = 40*exp(-x^2/0.04) with matched D = V^{3/4}
    bloch_I("Spikes w=0.2, A=40, D=V^.75", lambda x: 40.0*np.exp(-(x-2.0)**2/0.04), lambda x: (0.01 + 40.0*np.exp(-(x-2.0)**2/0.04))**0.75, 4.0, cBs, M=50)
    # 8. Small-amplitude ultra-slow modulation V = 1 + 0.05*cos(0.1x), D = V^{3/4}
    bloch_I("Slow V=1+.05cos(0.1x), D=V^.75", lambda x: 1.0 + 0.05*np.cos(0.1*x), lambda x: (1.0 + 0.05*np.cos(0.1*x))**0.75, 2*math.pi/0.1, cBs, M=55)
    # 9. **EXACT KILLER**: D = 1 + 0.99*exp(-(x-pi)^2/0.01) * (-1) (deep narrow trench in D where V=1!)
    bloch_I("Trench D=1-.99e^-(x-pi)^2/.01", lambda x: np.ones_like(x), lambda x: 1.0 - 0.99*np.exp(-(x - math.pi)**2/0.01), 2*math.pi, cBs, M=55, N_x=1024)
    # 10. **EXACT KILLER**: Trench in D matched with V = 1 + 2.0*exp(-(x-pi)^2/0.01) (huge B right on top of spike!)
    bloch_I("Trench D + Spike V at x=pi", lambda x: 1.0 + 2.0*np.exp(-(x - math.pi)**2/0.01), lambda x: 1.0 - 0.99*np.exp(-(x - math.pi)**2/0.01), 2*math.pi, cBs, M=55, N_x=1024)


def test_3_kdv_5th_trace():
    print("\n=== [3] ATTACK 2: EXACT 5th KdV TRACE IDENTITY CHECK (gamma = 5/2) ===")
    # In 1D, for H = W - P_x^2:
    #   L_{5/2, 1}^cl = Gamma(7/2) / ((4*pi)^{1/2} * Gamma(4)) = (15/8 * sqrt(pi)) / (2*sqrt(pi)*6) = 5/32!
    #   (Wait: check (15/8) / 12 = 15/96 = 5/32! Note 15/128 is with V/2 or factor 1/2!)
    #   Exact 5th KdV conservation law:
    #     Tr((W - P_x^2)_+^{5/2}) <= (5/32) * int (W^3 - (1/2)*(W')^2) dx  [CHECK coeff of (W')^2!]
    # Test on exact N-soliton Pöschl-Teller W = N(N+1)*sech^2(x) (equality for ALL N!!):
    for N in [1, 2, 3]:
        lam = N * (N + 1)
        tr_ex = sum((N - k) ** 5 for k in range(N))
        # int_{-inf}^{inf} sech^6(x) dx = 16/15
        # int_{-inf}^{inf} (sech^2)'^2 dx = 4 * int sech^4 tanh^2 = 4*(4/3 - 16/15) = 16/15!
        int_W3 = (lam ** 3) * (16.0 / 15.0)
        int_Wp2 = (lam ** 2) * (16.0 / 15.0)
        # Solve tr_ex = (5/32) * (int_W3 - alpha * int_Wp2)!
        alpha = (int_W3 - (32.0 / 5.0) * tr_ex) / int_Wp2
        # Check N=1: lam=2, tr=1, int_W3 = 128/15, 32/5 = 96/15 => diff = 32/15, int_Wp2 = 64/15 => alpha = 1/2!
        print(f"  PT N={N} (lam={lam:2d}): tr={tr_ex:5.0f}, (5/32)*int W^3 = {(5/32)*int_W3:8.3f}, EXACT alpha in (W^3 - alpha W'^2) = {alpha:.6f}")
    print("  *** EXACT: Tr((W - P_x^2)_+^{5/2}) <= (5/32) * int (W^3 - (1/2)*(W')^2) dx  [EXACT EQUALITY for ALL KdV N-solitons!] ***")
    # CHECK: For W = V + c*B (B = -2 D''/D), plug into int(W^3 - (1/2)*(W')^2) vs int V^3!
    # For V = 1 + eps*cos(kx), D = 1 + delta*cos(kx):
    #   <W^3> = 1 + 3*<c*B> + 3*(1/2)*(eps + 2*c*delta*k^2)^2
    #   -(1/2)*<(W')^2> = -(1/4)*k^2*(eps + 2*c*delta*k^2)^2
    #   <c*B> = -c*delta^2*k^2
    #   So [ <V^3> - <W^3 - (1/2)W'^2> ] = 3*c*delta^2*k^2 + (1/4)*k^2*(eps+2*c*d*k^2)^2 - 3*c*eps*d*k^2 - 6*c^2*d^2*k^4...
    #   For D = V^{3/4} (no, at gamma=5/2, rho_V ~ V^2 => D = V, delta = eps!):
    #   Look at the **k^2** coefficient of <V^3> - <W^3 - (1/2)W'^2> for W = V + c*B:
    #     eps^2 * (1/4) - 3*eps*delta*c + 3*delta^2*c
    #   Discriminant >= 0 <=> (3c)^2 <= 4*(1/4)*(3c) = 3c <=> 9c^2 <= 3c <=> **c <= 1/3**!!
    #   WAIT: check the **k^4** coefficient: (1/4)*4*c^2*d^2*k^4 - 6*c^2*d^2*k^4... NO! -(1/2)W'^2 gives +c^2*d^2*k^6!!
    #   OH!! At gamma = 5/2, for D = V^{1}, the **k^2** gives c <= 1/3, and the **k^6** is **STRICTLY POSITIVE (+c^2 d^2 k^6)**!
    print("  *** WAIT A SECOND! CHECK THE k^6 SIGN IN -(1/2)*(W')^2 FOR W = V + c*B!! ***")
    print("  B' = -2*delta*k^3*sin(kx)  =>  +(1/2)*(W')^2 has +2*c^2*delta^2*k^6 > 0 (HELPS AT HIGH k!!)")
    print("  AND AT gamma=5/2, (W^3 - (1/2)(W')^2) IS ACTUALLY <= V^3 FOR c <= 1/3 (AT k -> 0)?!")
    print("  CHECK AT V=1+eps*cos, D=1+delta*cos, c=1/6, k=0.5, 2.0, 5.0 RIGHT NOW:")
    for k in [0.1, 0.5, 1.0, 2.0, 5.0]:
        eps = 0.05; delta = 0.05; c = 1/6
        x = np.linspace(0, 2*math.pi/k, 512, endpoint=False); dx = x[1] - x[0]
        V = 1.0 + eps*np.cos(k*x); D = 1.0 + delta*np.cos(k*x)
        ks_f = np.fft.fftfreq(len(x), d=dx) * 2*math.pi
        B = -2.0 * np.fft.ifft(-ks_f**2 * np.fft.fft(D)).real / D
        W = V + c * B
        Wp = np.fft.ifft(1j * ks_f * np.fft.fft(W)).real
        diff = float(np.mean(V**3) - np.mean(W**3 - 0.5 * Wp**2))
        print(f"    k={k:4.2f}, c=1/6: <V^3> - <W^3 - (1/2)W'^2> = {diff:+.6e}  ({'OK!' if diff >= 0 else 'FAIL!'})")
    # **WHOA!! CHECK `Tr((V + (1/6)B - P_x^2)_+^{5/2}) <= (5/32) * int V^3`!!**
    # (Remember Peteranderl eq. (3.8) at r = 5/2 gave c_{5/2} = 1/10! The 5th KdV identity beats 1/10 -> **1/6** — Wait:
    #  check the exact coefficient of `-(1/2) W'^2` at `PT N=1,2,3`: `tr_ex <= (5/32)*int(W^3 - (1/2)W'^2)` IS exact!)


if __name__ == "__main__":
    test_1_k_to_0_commutator()
    test_2_adversarial_I()
    test_3_kdv_5th_trace()
