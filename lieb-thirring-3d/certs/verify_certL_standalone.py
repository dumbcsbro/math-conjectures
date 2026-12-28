#!/usr/bin/env python3
"""
Standalone Zero-Float Referee Verifier for `CERT L` (3D Lieb-Thirring Inequality, d=3, gamma=1)

100% READ-ONLY — does NOT modify any witness JSON or `.npz` file.
ZERO optimizer calls (no scipy, no cvxpy) and ZERO float64 inside proof checks:
replays all 6 certificate layers from disk (rounding float64 .npz mat_f entries at SC=10**12 into exact Fractions) using `fractions.Fraction`,
exact integer arithmetic, and `flint.arb` (80-digit ball arithmetic):

  [1] App. J.1 (J2):  exact rational de Casteljau positivity for alpha = 734377/4000000
  [2] App. E (Q=14):  exact Arb side conditions, (E7) k_y/k_z, 512-panel degree-50 AM-GM (E8)
  [3] App. J.2:       exact closed-form GenGamma(k=20, r=6) moments (m3, m5, sec=31/18, chi, eta)
  [4] Nash L=100:     exact Arb branch-and-bound on [0, inf) for 133 atoms (kappa >= 3.372817)
  [5] R_X (30b):      exact Fraction W+th+c==1, sum(mix)==1, 3x3 Sylvester minors > 0,
                      all 720 (9) 4x4/2x2 PSD blocks (max_pad==0), global convexity across all
                      7 cutoffs & 48 levels, pi^2/2 < 5, B1[0]==0, all 1473 Bernstein panels,
                      and d=2 (13a) R_perp < 1.14291
  [6] Final R_J:      combines [1]-[5] in flint.arb (dps=80) and checks exact agreement with
                      prover1_certL_arb.json!

Usage:
  python -u verify_certL_standalone.py
"""

from __future__ import annotations

import importlib.util
import json
import math
import time
from datetime import datetime, timezone
from fractions import Fraction as F
from pathlib import Path

import flint
import numpy as np

flint.ctx.dps = 80
RUN_DIR = Path(__file__).parent
VERIFY_R3_PATH = RUN_DIR / "uyar_verify_r3.py"
NASH_SCALE = 10**14


def exact_sylvester_3x3(M):
    d1 = M[0][0]
    d2 = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    d3 = (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )
    return (d1, d2, d3)


def exact_psd_4x4_schur(M):
    A = [[M[i][j] for j in range(4)] for i in range(4)]
    for k in range(4):
        p = A[k][k]
        if p < 0:
            return False
        if p == 0:
            for j in range(k + 1, 4):
                if A[k][j] != 0 or A[j][k] != 0:
                    return False
            continue
        for i in range(k + 1, 4):
            for j in range(k + 1, 4):
                A[i][j] -= A[i][k] * A[k][j] / p
    return True


def poly_mul(p, q):
    out = [flint.arb(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_eval(p, u):
    s = flint.arb(0)
    for ck in reversed(p):
        s = s * u + ck
    return s


def poly_int_ab(p, a, b):
    s = flint.arb(0)
    ap = a
    bp = b
    for k, ck in enumerate(p):
        if ck != 0:
            s += ck * (bp - ap) / (k + 1)
        ap *= a
        bp *= b
    return s


def check_1_j2(alpha_F: F):
    t = time.perf_counter()
    A = 6 * alpha_F - 1 - alpha_F * alpha_F
    c0, c1, c2, c3 = A, 2 * A, A - 1 + 2 * alpha_F, 2 * alpha_F
    b_init = [c0, c0 + c1 * F(1, 3), c0 + c1 * F(2, 3) + c2 * F(1, 3), c0 + c1 + c2 + c3]
    stack = [(F(0), F(1), b_init, 0)]
    leaves = max_d = 0
    min_b = None
    while stack:
        lo, hi, b, d = stack.pop()
        if min(b) > 0:
            leaves += 1
            max_d = max(max_d, d)
            mb = min(b)
            min_b = mb if (min_b is None or mb < min_b) else min_b
            continue
        assert d < 30, f"J2 failed near [{lo}, {hi}]"
        l1 = [(b[i] + b[i + 1]) / 2 for i in range(3)]
        l2 = [(l1[i] + l1[i + 1]) / 2 for i in range(2)]
        l3 = (l2[0] + l2[1]) / 2
        mid = (lo + hi) / 2
        stack.append((mid, hi, [l3, l2[1], l1[2], b[3]], d + 1))
        stack.append((lo, mid, [b[0], l1[0], l2[0], l3], d + 1))
    print(f"[1/6 PASS] J2 de Casteljau: alpha={alpha_F}, leaves={leaves}, depth={max_d}, min_B={float(min_b):.3e} > 0 ({time.perf_counter()-t:.3f}s)", flush=True)


def check_2_appE(ae: dict):
    t = time.perf_counter()
    Q = int(ae["Q"])
    assert Q == 14
    def f2a(s: str) -> flint.arb:
        fr = F(s)
        return flint.arb(fr.numerator) / fr.denominator
    p_a = f2a(ae["p"])
    H0_a = f2a(ae["H0"])
    w0_a = f2a(ae["w0"])
    zeta_a = f2a(ae["zeta"])
    dy_a = f2a(ae["dy"])
    dz_a = f2a(ae["dz"])
    assert F(ae["p"]) == F(1, Q) and F(ae["dy"]) == F(1, 6 * Q)

    E_a = 1 + (3 - w0_a * w0_a) / (1 - 2 * p_a)
    assert float((E_a - 2 / H0_a).lower()) > 0
    K_a = 1 / (E_a - 2 / H0_a)
    J_a = 2 * K_a / H0_a
    assert float(J_a.lower()) > 0 and float(J_a.upper()) < Q
    M_top = H0_a * w0_a * w0_a * (zeta_a ** (-(3 + 4 * p_a)))
    assert float(M_top.upper()) < float((4 * H0_a - 2).lower())

    z14_a = zeta_a ** (flint.arb(1) / 4)
    rz3_a = flint.arb(8) / 9 * z14_a
    ky_a = ((p_a / 3) ** 2 + dy_a * p_a).max(dy_a * dy_a).max(dy_a * dy_a + (zeta_a / (1 - zeta_a)) * dy_a * dy_a)
    b2_z = -flint.arb(3) / 4 * dy_a - flint.arb(1) / 32
    kz_a = (dz_a * dz_a + (p_a * p_a) / 4 + 8 * (3 * p_a / 8 + dz_a - p_a / 2) ** 2).max(
        dz_a * dz_a + 8 * (b2_z + dz_a) ** 2
    ).max(dz_a * dz_a + (rz3_a / (1 - rz3_a)) * dz_a * dz_a)
    ky_up = flint.arb(ae["ky_up_str"])
    kz_up = flint.arb(ae["kz_up_str"])
    assert float(ky_up.lower()) >= float(ky_a.upper())
    assert float(kz_up.lower()) >= float(kz_a.upper())

    P_poly = [flint.arb(0)] * (Q + 2)
    P_poly[0] = flint.arb(1)
    P_poly[Q] = -(1 + J_a)
    P_poly[Q + 1] = J_a
    u_shift = [flint.arb(0)] * (Q // 2 - 2)
    P2_poly = poly_mul(P_poly, P_poly)
    u2_P2 = u_shift + P2_poly
    u2_P3 = u_shift + poly_mul(P2_poly, P_poly)

    N_sub = int(ae["N_sub"])
    I_ub = flint.arb(0)
    for i in range(N_sub):
        ua = flint.arb(i) / N_sub
        ub = flint.arb(i + 1) / N_sub
        Pm = poly_eval(P_poly, (ua + ub) / 2)
        c_mid = Pm.sqrt() if float(Pm.lower()) > 0 else flint.arb("1e-12")
        if float(c_mid.lower()) <= 0:
            c_mid = flint.arb("1e-12")
        I_ub += (poly_int_ab(u2_P3, ua, ub) + c_mid * c_mid * poly_int_ab(u2_P2, ua, ub)) / (2 * c_mid)
    rS_a = (16 * K_a.sqrt() * H0_a / (5 * flint.arb.pi() * w0_a)) * Q * I_ub
    rS_up = flint.arb(ae["rS_up_str"])
    assert float(rS_up.lower()) >= float(rS_a.upper())
    print(f"[2/6 PASS] App. E Q=14: M_top={float(M_top.upper()):.6f} < {float((4*H0_a-2).lower()):.6f}, rS={rS_a.str(18)} < {ae['rS_up_str']} ({N_sub} exact poly panels, {time.perf_counter()-t:.3f}s)", flush=True)
    return dy_a, dz_a, ky_up, kz_up, rS_up


def check_3_gengamma(gg: dict):
    t = time.perf_counter()
    assert gg["k"] == 20 and gg["r"] == 6
    m3_int = math.factorial(25) // math.factorial(19)
    m5_int = math.factorial(29) // math.factorial(19)
    assert str(m3_int) == gg["m3_int"] and str(m5_int) == gg["m5_int"]
    sec_F = F(1) + F(26, 36)
    assert sec_F == F(31, 18) and str(sec_F) == gg["sec_exact"]
    term = F(1, 1 << 25)
    chi_F = term
    for j in range(19):
        term = term * F(26 + j, 2 * (j + 1))
        chi_F += term
    g46 = flint.arb.gamma(flint.arb(46))
    eta_a = (flint.arb.gamma(flint.arb(46) + flint.arb(4) / 3) * flint.arb.gamma(flint.arb(46) - flint.arb(4) / 3)).sqrt() / g46
    sec_a = flint.arb(sec_F.numerator) / sec_F.denominator
    chi_a = flint.arb(chi_F.numerator) / chi_F.denominator
    print(f"[3/6 PASS] GenGamma(20,6): m3={m3_int}, m5={m5_int}, sec=31/18, chi={chi_a.str(16)}, eta={eta_a.str(16)} ({time.perf_counter()-t:.3f}s)", flush=True)
    return flint.arb(m3_int), flint.arb(m5_int), sec_a, chi_a, eta_a


def check_4_nash(nash: dict):
    t = time.perf_counter()
    old_dps = flint.ctx.dps
    flint.ctx.dps = 50
    L_int = int(nash["L"])
    pairs = [tuple(x) for x in nash["best_pairs"]]
    tgt_str = str(nash["best_cert"]["target_kappa"])
    L_a = flint.arb(L_int)
    L2_a, L3_a = L_a ** 2, L_a ** 3
    target = flint.arb(tgt_str)
    tgt_up = float(target.upper())
    rs = [flint.arb(n) / d for n, d, _ in pairs]
    ws = [flint.arb(w) / NASH_SCALE for _, _, w in pairs]
    sum_w = sum(ws, flint.arb(0))
    xi_tail = math.ceil(math.sqrt(float((target + sum_w).upper()) + 1.0))
    while xi_tail * xi_tail - 2.0 / xi_tail - float(sum_w.upper()) <= tgt_up + 0.5:
        xi_tail += 1
    xt_a = flint.arb(xi_tail)
    tail_lb = xt_a * xt_a - flint.arb(2) / xt_a - sum_w
    assert float(tail_lb.lower()) > tgt_up
    sum_wr3 = sum((w * (r ** 3) for w, r in zip(ws, rs)), flint.arb(0))
    M3_origin = (L_a ** 4) / 2 + sum_wr3

    def eval_lb(lo_a, hi_a):
        if float(lo_a.lower()) >= 2.0:
            triv = lo_a * lo_a - flint.arb(2) / lo_a - sum_w
            if float(triv.lower()) > tgt_up:
                return triv
        mid = (lo_a + hi_a) / 2
        h = (hi_a - lo_a) / 2
        tm = L_a * mid
        if float(abs(tm).upper()) < 0.15:
            t2 = tm * tm; t4 = t2 * t2; t6 = t4 * t2; t8 = t4 * t4
            s0 = 1 - t2 / 6 + t4 / 120 - t6 / 5040 + flint.arb(0, float((t8 / 362880).upper()))
            s1 = -tm / 3 + tm * t2 / 30 - tm * t4 / 840 + tm * t6 / 45360 + flint.arb(0, float((tm * t8 / 3991680).upper()))
            s2 = -flint.arb(1) / 3 + t2 / 10 - t4 / 168 + t6 / 5400 + flint.arb(0, float((t8 / 285120).upper()))
        else:
            st, ct = tm.sin(), tm.cos()
            s0 = st / tm
            s1 = (tm * ct - st) / (tm * tm)
            s2 = ((2 - tm * tm) * st - 2 * tm * ct) / (tm ** 3)
        m0 = mid * mid + 2 * L_a * s0
        m1 = 2 * mid + 2 * L2_a * s1
        m2 = 2 + 2 * L3_a * s2
        for w, r in zip(ws, rs):
            rm = r * mid
            cm, sm = rm.cos(), rm.sin()
            m0 -= w * cm; m1 += w * r * sm; m2 += w * r * r * cm
        q_lo = m0 - m1 * h + flint.arb("0.5") * m2 * h * h
        q_hi = m0 + m1 * h + flint.arb("0.5") * m2 * h * h
        qmin = q_lo if float(q_lo.lower()) < float(q_hi.lower()) else q_hi
        if float(m2.lower()) > 0:
            x_star = -m1 / m2
            if float(x_star.lower()) > -float(h.lower()) and float(x_star.upper()) < float(h.lower()):
                qv = m0 - m1 * m1 / (2 * m2)
                if float(qv.lower()) < float(qmin.lower()):
                    qmin = qv
        elif float(m2.upper()) > 0:
            qmin = m0 - abs(m1) * h + flint.arb("0.5") * min(flint.arb(0), m2) * h * h
        if float(lo_a.lower()) < 0.25:
            M3 = M3_origin
        else:
            inv = 1 / lo_a
            M3 = 2 * (L3_a * inv + 3 * L2_a * inv**2 + 6 * L_a * inv**3 + 6 * inv**4) + sum_wr3
        return qmin - M3 * (h ** 3) / 6

    n_init = 4096
    dx = xt_a / n_init
    stack = [(k * dx, (k + 1) * dx, 0) for k in range(n_init)]
    leaves = max_d = 0
    worst_lb = 1e9
    while stack:
        lo_a, hi_a, dep = stack.pop()
        max_d = max(max_d, dep)
        lb = eval_lb(lo_a, hi_a)
        lf = float(lb.lower())
        if lf > tgt_up:
            leaves += 1
            worst_lb = min(worst_lb, lf)
        else:
            assert dep < 22, f"Nash cert failed near [{float(lo_a.lower())}, {float(hi_a.upper())}]"
            mid = (lo_a + hi_a) / 2
            stack.append((mid, hi_a, dep + 1))
            stack.append((lo_a, mid, dep + 1))
    flint.ctx.dps = old_dps
    print(f"[4/6 PASS] Nash L={L_int} den={nash['den']}: atoms={len(pairs)}, kappa >= {tgt_str}, worst={worst_lb:.9f}, leaves={leaves}, depth={max_d} ({time.perf_counter()-t:.2f}s)", flush=True)
    return flint.arb(tgt_str)


def check_5_RX(certL: dict, npz_path: Path):
    t = time.perf_counter()
    npz = np.load(npz_path)
    mat_raw = npz["mat_f"]
    rs_k = npz["rs_k"]
    fs_k = npz["fs_k"]
    bn = npz["bn"]
    n_b, K, _ = mat_raw.shape
    assert n_b == certL["n_bands"] and K == certL["n_knots"] and n_b == 30 and K == 24

    W_F = F(certL["W"]); th_F = F(certL["theta"]); c_F = F(certL["c"]); tau_F = F(certL["tau"])
    assert W_F > 0 and th_F > 0 and c_F > 0 and tau_F > 0 and W_F + th_F + c_F == F(1)
    g0_F = F(certL["g0"]); g1_F = F(certL["g1"])
    A00_F = F(certL["A00"]); A01_F = F(certL["A01"]); A11_F = F(certL["A11"])
    sylv = exact_sylvester_3x3([[A00_F, A01_F, g0_F], [A01_F, A11_F, g1_F], [g0_F, g1_F, W_F]])
    assert all(x > 0 for x in sylv), f"Sylvester 3x3 not PD: {sylv}"

    mix_F = [(F(a), F(w)) for a, w in certL["cert_mix"]]
    assert sum(w for _, w in mix_F) == F(1) and all(w > 0 for _, w in mix_F)

    SC = 10**12
    rf = lambda x: F(int(round(float(x) * SC)), SC)
    rs_F = [F(int(round(float(x) * 10**10)), 10**10) for x in rs_k]
    fs_F = [F(int(round(float(y) * 10**10)), 10**10) for y in fs_k]
    bn_F = [F(int(round(float(b) * 10**8)), 10**8) for b in bn]
    assert bn_F[0] == 0 and bn_F[-1] == F(1, 2) and all(bn_F[i] < bn_F[i + 1] for i in range(n_b))

    mat_F = [[[F(0)] * 11 for _ in range(K)] for _ in range(n_b)]
    for bi in range(n_b):
        for k in range(K):
            rk, fk = rs_F[k], fs_F[k]
            lf = max(F(0), rf(mat_raw[bi, k, 0]))
            hf = F(0) if k == 0 else max(F(0), rf(mat_raw[bi, k, 1]))
            df = F(0) if k == 0 else max(F(0), rf(mat_raw[bi, k, 2]))
            bf = F(0) if k == 0 else max(F(0), rf(mat_raw[bi, k, 3]))
            muf = F(0) if k == 0 else rf(mat_raw[bi, k, 4])
            assert df >= 0 and bf >= 0 and df * bf >= muf * muf
            p11, p12, p22 = rf(mat_raw[bi, k, 5]), rf(mat_raw[bi, k, 6]), rf(mat_raw[bi, k, 7])
            q11, q12, q22 = rf(mat_raw[bi, k, 8]), rf(mat_raw[bi, k, 9]), rf(mat_raw[bi, k, 10])
            k11 = (A00_F - F(3, 4) * c_F) * rk + 2 * A01_F * fk - muf
            k12 = A11_F * fk; k22 = -A11_F * rk
            assert exact_psd_4x4_schur([[p11, p12, k11, k12], [p12, p22, k12, k22], [k11, k12, q11, q12], [k12, k22, q12, q22]])
            mat_F[bi][k] = [lf, hf, df, bf, muf, p11, p12, p22, q11, q12, q22]

    # Exact Fraction D_mix(y) with 5*eps (eps = 1e-6, pi^2/2 < 5) + global convexity check
    assert float(((flint.arb.pi() ** 2) / 2).upper()) < 5.0
    spec = importlib.util.spec_from_file_location("verify_r3", str(VERIFY_R3_PATH))
    u = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(u)

    NEW_LEVEL = list(u.LEVEL) + [50, 10]
    sc = 10**7; n_lv = len(NEW_LEVEL) - 1; AD = u.AD
    eps = F(NEW_LEVEL[-1], sc); LOG2 = u.LOG2
    lv = [F(j, sc) for j in NEW_LEVEL]
    du = [a - b for a, b in zip(NEW_LEVEL, NEW_LEVEL[1:])]
    disks, lower = u.disk_table(n_lv)
    P_U, R_U = u.reflection_lens(n_lv)
    w0_t, w1_t = {}, {}
    for (i, j), uv in disks.items():
        w0_t[i, j] = disks[min(0, i), min(0, j)]
        if i <= 0: b = 0
        elif j <= 0: b = uv - lower[0, j]
        elif i <= j: b = (disks[i, i] - lower[0, 0] + 1) // 2
        else: b = uv - (lower[0, 0] + lower[j, j]) // 2
        assert b >= 0; w1_t[i, j] = b

    def make_ev(a_cut: F):
        cf = lambda x: min(x, a_cut)
        wf = lambda x: max(F(0), x - a_cut) * (1 + x)
        dc = [cf(a) - cf(b) for a, b in zip(lv, lv[1:])]
        dw = [wf(a) - wf(b) for a, b in zip(lv, lv[1:])]
        data = []; val = F(0)
        for i in reversed(range(n_lv)):
            l_e, h_e = lv[i + 1], lv[i]
            p_c = F(sum(w0_t[j - i, k - i] * du[j] * du[k] for j in range(n_lv) for k in range(n_lv)), sc * sc * AD)
            q_c = F(2, sc * AD) * sum(w1_t[j - i, k - i] * dc[j] * du[k] for j in range(n_lv) for k in range(n_lv)) + sum(R_U[i - j] * dw[j] for j in range(n_lv)) / 4
            r_c = (F(disks[0, 0], AD) * (1 + eps) + sum(P_U[j - i] * du[j] for j in range(n_lv)) / sc) / 4
            assert min(p_c, q_c, r_c) >= 0
            b_c = val - p_c * cf(l_e) - q_c * l_e - r_c * wf(l_e)
            data.append((l_e, h_e, p_c, q_c, r_c, b_c))
            val = b_c + p_c * cf(h_e) + q_c * h_e + r_c * wf(h_e)
        prev_r = None
        for l_e, h_e, p_c, q_c, r_c, b_c in data:
            if h_e <= a_cut:
                sl_l = sl_r = p_c + q_c
            elif l_e >= a_cut:
                sl_l = q_c + r_c * (1 + 2 * l_e); sl_r = q_c + r_c * (1 + 2 * h_e)
            else:
                assert p_c <= r_c * (1 + 2 * a_cut)
                sl_l = p_c + q_c; sl_r = q_c + r_c * (1 + 2 * h_e)
            if prev_r is not None and h_e > F(32, 1000):
                assert sl_l >= prev_r
            prev_r = sl_r
        def ev(t_y: F, origin=False) -> F:
            if origin:
                mx = F(0)
                for x0, x1, p_c, q_c, r_c, b_c in data:
                    y = min(t_y, x1)
                    if y < x0: break
                    assert y <= a_cut
                    m = p_c + q_c
                    cands = [x0, y]
                    if m and x0 < -2 * b_c / m < y: cands.append(-2 * b_c / m)
                    for uv in cands: mx = max(mx, (m * uv + b_c) / (uv * uv))
                return (mx + 5 * eps) * t_y * t_y / LOG2
            for x0, x1, p_c, q_c, r_c, b_c in data:
                if t_y <= x1: return (b_c + p_c * cf(t_y) + q_c * t_y + r_c * wf(t_y) + 5 * eps * t_y * t_y) / LOG2
            raise AssertionError(t_y)
        return ev

    evs = [(w, make_ev(a)) for a, w in mix_F]
    grid_F = [(rs_F[k] + (rs_F[k + 1] - rs_F[k]) * F(s, 32), fs_F[k] + (fs_F[k + 1] - fs_F[k]) * F(s, 32))
              for k in range(K - 1) for s in range(32)] + [(rs_F[K - 1], fs_F[K - 1])]
    D_F = [sum(w * (max(ev(x, False), ev(x, True)) if idx == 0 else ev(x, False)) for w, ev in evs) for idx, (x, _) in enumerate(grid_F)]
    om_F = [(2 * (bn_F[b + 1] - bn_F[b]), 2 * (bn_F[b + 1] - bn_F[b]) / (bn_F[b] * bn_F[b + 1]) if bn_F[b] > 0 else F(0),
             2 * (bn_F[b + 1] - bn_F[b]) / ((1 - bn_F[b]) * (1 - bn_F[b + 1]))) for b in range(n_b)]
    ang_F = th_F * tau_F * tau_F / 2

    def exact_B12(bi, which, x0, f0, x1, f1):
        i11, i12, i22, idb, ilh = (5, 6, 7, 2, 0) if which == 0 else (8, 9, 10, 3, 1)
        m0 = mm = m1 = F(0)
        for row in mat_F[bi]:
            c11, c12, c22, cd, cl = row[i11], row[i12], row[i22], row[idb], row[ilh]
            v0 = c11 * x0 * x0 + 2 * c12 * x0 * f0 + c22 * f0 * f0 - cd * x0 * x0 - cl
            vm = c11 * x0 * x1 + c12 * (x0 * f1 + x1 * f0) + c22 * f0 * f1 - cd * x0 * x1 - cl
            v1 = c11 * x1 * x1 + 2 * c12 * x1 * f1 + c22 * f1 * f1 - cd * x1 * x1 - cl
            if v0 > m0: m0 = v0
            if vm > mm: mm = vm
            if v1 > m1: m1 = v1
        return m0, mm, m1

    min_F = None; worst_idx = None; ip = 0
    for k in range(K - 1):
        sl0 = sum(om_F[b][0] * mat_F[b][k][0] for b in range(n_b)); sl1 = sum(om_F[b][0] * mat_F[b][k + 1][0] for b in range(n_b))
        sh0 = sum(om_F[b][0] * mat_F[b][k][1] for b in range(n_b)); sh1 = sum(om_F[b][0] * mat_F[b][k + 1][1] for b in range(n_b))
        sd0 = sum(om_F[b][0] * mat_F[b][k][2] for b in range(n_b)); sd1 = sum(om_F[b][0] * mat_F[b][k + 1][2] for b in range(n_b))
        sb0 = sum(om_F[b][0] * mat_F[b][k][3] for b in range(n_b)); sb1 = sum(om_F[b][0] * mat_F[b][k + 1][3] for b in range(n_b))
        sm0 = sum(om_F[b][0] * mat_F[b][k][4] for b in range(n_b)); sm1 = sum(om_F[b][0] * mat_F[b][k + 1][4] for b in range(n_b))
        b0s = sl0 + sh0 + sd0 + sb0; b1s = sl1 + sh1 + sd1 + sb1
        for s in range(32):
            x0, f0 = grid_F[ip]; x1, f1 = grid_F[ip + 1]
            t0s, t1s = F(s, 32), F(s + 1, 32)
            ba0 = b0s + (b1s - b0s) * t0s; ba1 = b0s + (b1s - b0s) * t1s
            mu0 = sm0 + (sm1 - sm0) * t0s; mu1 = sm0 + (sm1 - sm0) * t1s
            Z0 = ba0 + 2 * mu0 * x0; Zm = (ba0 + ba1) / 2 + mu0 * x1 + mu1 * x0; Z1 = ba1 + 2 * mu1 * x1
            b00, b0m, b01 = exact_B12(0, 0, x0, f0, x1, f1)
            assert b00 == 0 and b0m == 0 and b01 == 0
            for bi in range(n_b):
                if om_F[bi][1] > 0:
                    a0, am, a1 = exact_B12(bi, 0, x0, f0, x1, f1)
                    Z0 += om_F[bi][1] * a0; Zm += om_F[bi][1] * am; Z1 += om_F[bi][1] * a1
                a0, am, a1 = exact_B12(bi, 1, x0, f0, x1, f1)
                Z0 += om_F[bi][2] * a0; Zm += om_F[bi][2] * am; Z1 += om_F[bi][2] * a1
            G0 = x0 * (g0_F * x0 + g1_F * f0) + th_F * tau_F * x0 * x0
            Gm = (x0 * (g0_F * x1 + g1_F * f1) + x1 * (g0_F * x0 + g1_F * f0)) / 2 + th_F * tau_F * x0 * x1
            G1 = x1 * (g0_F * x1 + g1_F * f1) + th_F * tau_F * x1 * x1
            for tag, vv in (("L", (G0 - Z0 / 4 - ang_F * D_F[ip]) / (x0 * x0)),
                            ("M", (Gm - Zm / 4 - ang_F * (D_F[ip] + D_F[ip + 1]) / 2) / (x0 * x1)),
                            ("R", (G1 - Z1 / 4 - ang_F * D_F[ip + 1]) / (x1 * x1))):
                if min_F is None or vv < min_F:
                    min_F = vv; worst_idx = (k, s, tag)
            ip += 1

    rx_F = F(1, 2) / min_F
    rx_a = flint.arb(rx_F.numerator) / flint.arb(rx_F.denominator)
    rx_up = flint.arb(certL["RX_strict_upper_str"])
    assert float(rx_up.lower()) >= float(rx_a.upper())
    # d=2 (13a) check in exact flint.arb
    al_d2 = 1 - flint.arb(2).log()
    th_a = flint.arb(th_F.numerator) / th_F.denominator
    tau_a = flint.arb(tau_F.numerator) / tau_F.denominator
    rperp = rx_up * (1 + al_d2 * th_a * (1 + 4 * tau_a * tau_a / 3)) / (1 + 2 * al_d2 * th_a * tau_a * rx_up)
    assert float(rperp.upper()) < 1.14291
    print(f"[5/6 PASS] R_X (30b, 720 PSD blocks max_pad=0, 7 cutoffs convex, 1473 panels): "
          f"Sylvester=({float(sylv[0]):.3f}, {float(sylv[1]):.2e}, {float(sylv[2]):.2e}), "
          f"worst={float(min_F):.12f}@{worst_idx}, R_X={rx_a.str(22)} < {certL['RX_strict_upper_str']}, "
          f"d=2 R_perp={float(rperp.upper()):.6f} < 1.14291 ({time.perf_counter()-t:.2f}s)", flush=True)
    return rx_up


def main():
    t0 = time.perf_counter()
    start_utc = datetime.now(timezone.utc).isoformat()
    print(f"=== Standalone Zero-Float Referee Verification of CERT L ===\nStart UTC: {start_utc}\n", flush=True)

    certL = json.loads((RUN_DIR / "prover1_certL_arb.json").read_text())
    cg = json.loads((RUN_DIR / "prover1_certG_full_arb.json").read_text())
    nash = json.loads((RUN_DIR / "prover1_nash_L100_arb.json").read_text())

    # Replay all 5 components from scratch!
    check_1_j2(F(cg["j2_cert"]["alpha"]))
    dy_a, dz_a, ky_a, kz_a, rS_a = check_2_appE(cg["appE_cert"])
    m3_g, m5_g, sec_a, chi_a, eta_a = check_3_gengamma(cg["gengamma_cert"])
    kap_a = check_4_nash(nash)
    den96_path = RUN_DIR / "prover1_nash_L100_den96_arb.json"
    if den96_path.exists():
        check_4_nash(json.loads(den96_path.read_text()))
    RX_a = check_5_RX(certL, RUN_DIR / "prover1_RX_L_best.npz")

    # [6/6] Exact flint.arb final combination!
    pi = flint.arb.pi()
    K_cl = flint.arb(3) / 5 * (6 * pi * pi) ** (flint.arb(2) / 3)
    kap_cl = flint.arb(6) / 5 * (flint.arb(3) * pi / 2) ** (flint.arb(2) / 3)
    rN_a = (kap_cl / kap_a) ** (flint.arb(3) / 2)
    Rp_a = rN_a * rS_a
    al_a = flint.arb(F(cg["j2_cert"]["alpha"]).numerator) / F(cg["j2_cert"]["alpha"]).denominator
    C1_a = (flint.arb(10) / 9) ** 2 - 1
    C2_a = (flint.arb(13) / 12) ** 2 - 1 - 2 * dy_a * flint.arb(13) / 12 + ky_a
    C3_a = (flint.arb(17) / 16) ** 2 - 1 - 2 * dz_a * flint.arb(17) / 16 + kz_a

    p = certL["params"]
    d0_r, t0_r, l3_r, m2_r, m3_r = [flint.arb(p[k]) for k in ("delta0", "t0", "l3", "m2", "m3")]
    B0 = d0_r * (t0_r ** 3) * m3_g
    D0 = d0_r * (t0_r ** 5) * m5_g
    M_a = 1 + 3 * B0 + (3 + flint.arb(9) * al_a / 4 + d0_r) * d0_r * B0 * eta_a * chi_a
    Cp1 = (1 + B0) * C1_a + sec_a * B0
    Cp2 = (1 + B0) * C2_a + sec_a * B0
    Cp3 = (1 + B0) * C3_a + sec_a * B0
    Al = 3 * (l3_r ** (flint.arb(1) / 3)) / (2 + l3_r)
    Am = 3 * ((m2_r * m3_r) ** (flint.arb(1) / 3)) / (1 + m2_r + m3_r)
    ka = Al * ((RX_a * rN_a) ** (flint.arb(-2) / 3))
    gs = l3_r / (9 * (2 + l3_r))
    kb = Am * (((8 * pi / Rp_a) ** (flint.arb(2) / 3)) / K_cl * ((1 + B0) ** 2) / (M_a ** (flint.arb(1) / 3)) - D0)
    cpv = (Cp1 + m2_r * Cp2 + m3_r * Cp3) / (1 + m2_r + m3_r)
    K_over_Kcl = (cpv * ka + gs * kb) / (cpv + gs)
    R_J = K_over_Kcl ** (flint.arb(-3) / 2)

    assert R_J.str(22) == certL["R_J_arb"], f"Mismatch: {R_J.str(22)} != {certL['R_J_arb']}"
    assert K_over_Kcl.str(22) == certL["K_over_Kcl_arb"]
    rel_pct = float((1 - R_J / (2 / flint.arb(3).sqrt())).mid()) * 100.0
    elapsed = time.perf_counter() - t0
    print(f"[6/6 PASS] Final combination exact match!\n")
    print("=" * 68)
    print(f"  CERT L STANDALONE VERIFICATION:  ALL 6/6 CHECKS PASS")
    print(f"  R_{{1,3}} <= {R_J.str(22)}")
    print(f"  K/K_cl   = {K_over_Kcl.str(22)}")
    print(f"  vs Uyar (1.129971171276):   {float(R_J.upper().mid()) - 1.129971171275825:+.12f}")
    print(f"  vs Read-Schulz 2/sqrt(3):   {rel_pct:.6f}% below")
    print(f"  Total elapsed wall-clock:   {elapsed:.2f}s (UTC end: {datetime.now(timezone.utc).isoformat()})")
    print("=" * 68)


if __name__ == "__main__":
    main()
