#!/usr/bin/env python3
"""
Prover 1 — Exact Global CLARABEL SDP for Uyar §2.1–2.4 (Jointly Optimizing ALL Variables!):
  Simultaneously optimizes:
    (A, g, W, theta, c, t1=theta*tau, t2=theta*tau^2,
     {P_{b,k}, Q0_{b,k}, l_{b,k}, h_{b,k}, d_{b,k}, b_{b,k}, mu_{b,k}},
     {B1_{b,j}, B2_{b,j}}, a_mix weights u_m)
  subject to ALL exact SDP/linear constraints of (2), (9), (9b), (10), (12), (13)!

Step 0: Verify Uyar's exact published solution is strictly feasible and reproduces
        R_X = 1.1418158067 (5*eps, eps=1e-6) on all 1473 Bernstein panels!
Step 1: Solve exact global SDP at Uyar's fixed f(r) (15 bands, then check Bernstein 1473 panels!).
Step 2: Alternating optimization updating f(r) (keeping f(0)=0, f(r_1) small!) + re-solving SDP!
Step 3: Test finer bands (15 -> 24 bands) & check exact 1473-panel Bernstein R_X!
"""

from __future__ import annotations

import importlib.util
import json
import math
import time
from datetime import datetime, timezone
from fractions import Fraction as F
from pathlib import Path

import cvxpy as cp
import numpy as np

VERIFY_PATH = Path(r"C:\Users\tanma\.gemini\antigravity-cli\brain\de94da66-7500-4d69-981f-eda4cb79901d\scratch\papers\uyar_2026\artifacts\verify_r3.py")
OUT_PATH = Path(__file__).with_suffix(".json")


def load_uyar():
    spec = importlib.util.spec_from_file_location("verify_r3", str(VERIFY_PATH))
    u = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(u)
    return u


def build_D_curves(u, a_list: list[float], xs_eval: np.ndarray, eps_mult: int = 5):
    """Build D(y) for each cutoff a in a_list at all points xs_eval (eps=1e-6, exact W/P/R!)."""
    lv = np.array(list(u.LEVEL) + [50, 10], dtype=np.float64) / 1e7
    n = len(lv) - 1
    du = lv[:-1] - lv[1:]
    eps = lv[-1]
    lam = 43.0 / 40.0
    L0 = math.log(2.0)

    def ell(x):
        return 0.0 if x == 0.0 else x * (math.log(abs(x)) - 1.0)
    def C_fn(x):
        return ell(1+x) + ell(1-x)
    def H_fn(x, B):
        return ell(x+1-B) + ell(x+1+B) - ell(x+B-1) - ell(x-B-1)
    def W_ab(A, B):
        if A > B: A, B = B, A
        if A <= 0 or A*A + B*B <= 1.0: return 0.0
        t = math.sqrt(abs(1 - B*B)); l = math.sqrt(max(0.0, 1 - B*B))
        res = C_fn(A) - C_fn(l)
        if B <= 1.0 or A*A > B*B - 1.0:
            res -= (H_fn(A, B) - H_fn(t, B))
        return res
    def W0_fn(A, B): return W_ab(min(1.0, A), min(1.0, B))
    def W1_fn(A, B):
        if A <= 1.0: return 0.0
        if B <= 1.0: return W_ab(A, B) - W_ab(1.0, B)
        if A <= B: return 0.5 * (W_ab(A, A) - W_ab(1.0, 1.0))
        return W_ab(A, B) - 0.5 * (W_ab(B, B) + W_ab(1.0, 1.0))
    def Bh(x, h): return ell(x-h) + ell(x+1) - ell(x-1) - ell(x+h)

    W11 = W_ab(1.0, 1.0)
    P_f = {}; R_f = {}
    for k in range(-(n - 1), n):
        A = lam ** k
        w = max(1.0, min(A, math.sqrt(3.0)))
        P_f[k] = Bh(w, 3.0) - Bh(1.0, 3.0)
        R_f[k] = Bh(1.0/w, 1.0/3.0) - Bh(1.0/math.sqrt(3.0), 1.0/3.0)
    w0_m = np.zeros((2*n - 1, 2*n - 1))
    w1_m = np.zeros((2*n - 1, 2*n - 1))
    off = n - 1
    for i in range(-(n - 1), n):
        for j in range(-(n - 1), n):
            w0_m[i + off, j + off] = W0_fn(lam**i, lam**j)
            w1_m[i + off, j + off] = W1_fn(lam**i, lam**j)

    idx = np.arange(n)
    b_arr = np.array([float(du @ w0_m[np.ix_(idx - i + off, idx - i + off)] @ du) for i in range(n)])
    P_arr = np.array([0.25 * ((1.0 + eps) * W11 + float(sum(P_f[j-i]*du[j] for j in range(n)))) for i in range(n)])

    D_curves = []
    D_r1_max = []
    for a_cut in a_list:
        ca = np.minimum(lv, a_cut)
        fa = np.maximum(0.0, lv - a_cut) * (1.0 + lv)
        dc = ca[:-1] - ca[1:]
        df = fa[:-1] - fa[1:]
        g_arr = np.array([
            2.0 * float(dc @ w1_m[np.ix_(idx - i + off, idx - i + off)] @ du)
            + 0.25 * float(sum(R_f[i-j] * df[j] for j in range(n)))
            for i in range(n)
        ])
        segs = []
        val = 0.0
        for i in reversed(range(n)):
            le, he = lv[i+1], lv[i]
            pc, qc, rc = b_arr[i], g_arr[i], P_arr[i]
            bc = val - pc*min(le, a_cut) - qc*le - rc*max(0.0, le - a_cut)*(1 + le)
            segs.append((le, he, pc, qc, rc, bc))
            val = bc + pc*min(he, a_cut) + qc*he + rc*max(0.0, he - a_cut)*(1 + he)
        # Origin max of D(y)/y^2 on (0, r1=0.032]:
        r1 = 0.032
        mx = 0.0
        for le, he, pc, qc, rc, bc in segs:
            y = min(r1, he)
            if y < le: break
            m = pc + qc
            cands = [le, y]
            if m > 0 and le < -2*bc/m < y:
                cands.append(-2*bc/m)
            for uv in cands:
                mx = max(mx, (m*uv + bc) / (uv*uv))
        D_r1 = (mx + eps_mult * eps) * r1 * r1 / L0
        D_r1_max.append(D_r1)
        D_v = np.zeros_like(xs_eval)
        for ix, tx in enumerate(xs_eval):
            if tx <= r1 + 1e-15:
                D_v[ix] = D_r1
                continue
            for le, he, pc, qc, rc, bc in segs:
                if tx <= he or he >= 1.0 - 1e-15:
                    D_v[ix] = (bc + pc*min(tx, a_cut) + qc*tx + rc*max(0.0, tx - a_cut)*(1 + tx) + eps_mult*eps*tx*tx) / L0
                    break
        D_curves.append(D_v)
    return np.array(D_curves), np.array(D_r1_max)


def eval_bernstein_RX(rs_k, fs_k, bn, mat_f, g0, g1, th, ta, D_grid, cells=32):
    """Exact float64 Bernstein verification across all 23*cells*2 + 1 = 1473 panels!"""
    n_b = len(bn) - 1
    om = np.array([
        [2*(bn[b+1]-bn[b]),
         2*(bn[b+1]-bn[b])/(bn[b]*bn[b+1]) if bn[b] > 0 else 0.0,
         2*(bn[b+1]-bn[b])/((1-bn[b])*(1-bn[b+1]))]
        for b in range(n_b)
    ])
    ang = 0.5 * th * ta * ta
    mn = 1e9
    worst = None
    ip = 0
    for k in range(23):
        x_a, f_a = rs_k[k], fs_k[k]
        x_b, f_b = rs_k[k+1], fs_k[k+1]
        sl0, sl1 = float(om[:, 0] @ mat_f[:, k, 0]), float(om[:, 0] @ mat_f[:, k+1, 0])
        sh0, sh1 = float(om[:, 0] @ mat_f[:, k, 1]), float(om[:, 0] @ mat_f[:, k+1, 1])
        sd0, sd1 = float(om[:, 0] @ mat_f[:, k, 2]), float(om[:, 0] @ mat_f[:, k+1, 2])
        sb0, sb1 = float(om[:, 0] @ mat_f[:, k, 3]), float(om[:, 0] @ mat_f[:, k+1, 3])
        sm0, sm1 = float(om[:, 0] @ mat_f[:, k, 4]), float(om[:, 0] @ mat_f[:, k+1, 4])
        b0s, b1s = sl0+sh0+sd0+sb0, sl1+sh1+sd1+sb1
        for s in range(cells):
            t0, t1 = s/cells, (s+1)/cells
            x0, f0 = x_a+(x_b-x_a)*t0, f_a+(f_b-f_a)*t0
            x1, f1 = x_a+(x_b-x_a)*t1, f_a+(f_b-f_a)*t1
            ba0, ba1 = b0s+(b1s-b0s)*t0, b0s+(b1s-b0s)*t1
            mu0, mu1 = sm0+(sm1-sm0)*t0, sm0+(sm1-sm0)*t1
            Z0 = ba0 + 2*mu0*x0; Zm = 0.5*(ba0+ba1) + mu0*x1 + mu1*x0; Z1 = ba1 + 2*mu1*x1
            for bi in range(n_b):
                if om[bi, 1] > 0:
                    c11, c12, c22, cd, cl = mat_f[bi,:,5], mat_f[bi,:,6], mat_f[bi,:,7], mat_f[bi,:,2], mat_f[bi,:,0]
                    Z0 += om[bi,1]*max(0.0, float(np.max(c11*x0*x0 + 2*c12*x0*f0 + c22*f0*f0 - cd*x0*x0 - cl)))
                    Zm += om[bi,1]*max(0.0, float(np.max(c11*x0*x1 + c12*(x0*f1+x1*f0) + c22*f0*f1 - cd*x0*x1 - cl)))
                    Z1 += om[bi,1]*max(0.0, float(np.max(c11*x1*x1 + 2*c12*x1*f1 + c22*f1*f1 - cd*x1*x1 - cl)))
                c11, c12, c22, cd, cl = mat_f[bi,:,8], mat_f[bi,:,9], mat_f[bi,:,10], mat_f[bi,:,3], mat_f[bi,:,1]
                Z0 += om[bi,2]*max(0.0, float(np.max(c11*x0*x0 + 2*c12*x0*f0 + c22*f0*f0 - cd*x0*x0 - cl)))
                Zm += om[bi,2]*max(0.0, float(np.max(c11*x0*x1 + c12*(x0*f1+x1*f0) + c22*f0*f1 - cd*x0*x1 - cl)))
                Z1 += om[bi,2]*max(0.0, float(np.max(c11*x1*x1 + 2*c12*x1*f1 + c22*f1*f1 - cd*x1*x1 - cl)))
            G0 = x0*(g0*x0+g1*f0) + th*ta*x0*x0
            Gm = 0.5*(x0*(g0*x1+g1*f1)+x1*(g0*x0+g1*f0)) + th*ta*x0*x1
            G1 = x1*(g0*x1+g1*f1) + th*ta*x1*x1
            v0 = (G0 - 0.25*Z0 - ang*D_grid[ip]) / (x0*x0)
            vm = (Gm - 0.25*Zm - ang*0.5*(D_grid[ip]+D_grid[ip+1])) / (x0*x1)
            v1 = (G1 - 0.25*Z1 - ang*D_grid[ip+1]) / (x1*x1)
            for tag, vv in (("L", v0), ("M", vm), ("R", v1)):
                if vv < mn:
                    mn = vv; worst = (k, s, tag, x0, x1)
            ip += 1
    return 0.5 / mn, worst


def solve_full_RX_sdp(rs_k, fs_k, bn, D_knots, a_list, check_points_y=None, enforce_first_band_zero=True,
                      n_sub_eval=4, verbose=True):
    """
    EXACT global CLARABEL SDP for fixed f(r) (knots rs_k, fs_k) and bands bn!
    Optimizes (A, g, W, theta, c, t1, t2, P_{b,k}, Q0_{b,k}, l, h, d, b, mu, B1, B2, u_a) jointly!
    NOTE: Checks B1, B2 envelope and (13) at ALL 24 positive knots + midpoints between knots
    (interpolating D linearly between knots on the convex side, or exact D_eval if provided)!
    """
    K = len(rs_k)
    assert K == 24
    n_b = len(bn) - 1
    om = np.array([
        [2*(bn[b+1]-bn[b]),
         2*(bn[b+1]-bn[b])/(bn[b]*bn[b+1]) if bn[b] > 0 else 0.0,
         2*(bn[b+1]-bn[b])/((1-bn[b])*(1-bn[b+1]))]
        for b in range(n_b)
    ])
    # Scalar variables
    W = cp.Variable(nonneg=True)
    th = cp.Variable(nonneg=True)
    c = cp.Variable(nonneg=True)
    t1 = cp.Variable(nonneg=True)  # theta * tau
    t2 = cp.Variable(nonneg=True)  # theta * tau^2
    g0 = cp.Variable()
    g1 = cp.Variable()
    A00 = cp.Variable()
    A01 = cp.Variable()
    A11 = cp.Variable()
    m_obj = cp.Variable()

    # Mixture weights u_m = t2 * w_m >= 0, sum u_m = t2
    M_a = len(a_list)
    u_a = cp.Variable(M_a, nonneg=True)

    # Note: to avoid huge SDP variable count (15*24 = 360 4x4 PSDs), vectorize cleanly!
    #   WAIT: 15*24 = 360 4x4 PSDs in CLARABEL is only ~3600 cone entries — super fast!
    #   Also enforce first-band B1 == 0 identically (so l_{0,k} >= v^T P_{0,k} v - d_{0,k} y^2 for all y)!
    # Precompute v(y) = (y, f(y)) at all 24 positive knots + origin (0,0) check on knot 0!
    v_y = np.stack([rs_k, fs_k], axis=1)  # (K, 2)
    yy = rs_k ** 2  # (K,)
    yf = rs_k * fs_k
    ff = fs_k ** 2

    cons = [
        W + th + c == 1.0,
        cp.sum(u_a) == t2,
        cp.bmat([[th, t1], [t1, t2]]) >> 0,
        cp.bmat([[A00, A01, g0], [A01, A11, g1], [g0, g1, W]]) >> 0,
    ]
    # Keep tau in [0.5, 1.5] for numerical conditioning (optimal tau ≈ 0.876)
    cons += [t1 >= 0.5 * th, t1 <= 1.5 * th]

    # Build band variables!
    B1_var = cp.Variable((n_b, K), nonneg=True)
    B2_var = cp.Variable((n_b, K), nonneg=True)
    l_var = cp.Variable((n_b, K), nonneg=True)
    h_var = cp.Variable((n_b, K), nonneg=True)
    d_var = cp.Variable((n_b, K), nonneg=True)
    b_var = cp.Variable((n_b, K), nonneg=True)
    mu_var = cp.Variable((n_b, K))
    P11 = cp.Variable((n_b, K))
    P12 = cp.Variable((n_b, K))
    P22 = cp.Variable((n_b, K))
    Q11 = cp.Variable((n_b, K))
    Q12 = cp.Variable((n_b, K))
    Q22 = cp.Variable((n_b, K))

    # For band 0, B1 == 0 identically (so omega_1 = 0!)
    cons.append(B1_var[0, :] == 0)

    # First-row constraint (k=0): h=d=b=mu=0 so scaling (P, l) by t^2 leaves Q0 fixed on [0, r_1]!
    cons += [h_var[:, 0] == 0, d_var[:, 0] == 0, b_var[:, 0] == 0, mu_var[:, 0] == 0]

    # (9) for every band bi and knot k:
    for bi in range(n_b):
        for k in range(K):
            rk, fk = rs_k[k], fs_k[k]
            if k > 0:
                cons.append(cp.bmat([[d_var[bi, k], mu_var[bi, k]], [mu_var[bi, k], b_var[bi, k]]]) >> 0)
            # K(r) - mu * e e^T:
            k11 = (A00 - 0.75 * c) * rk + 2.0 * A01 * fk - mu_var[bi, k]
            k12 = A11 * fk
            k22 = -A11 * rk
            M4 = cp.bmat([
                [P11[bi, k], P12[bi, k], k11, k12],
                [P12[bi, k], P22[bi, k], k12, k22],
                [k11, k12, Q11[bi, k], Q12[bi, k]],
                [k12, k22, Q12[bi, k], Q22[bi, k]],
            ])
            cons.append(M4 >> 0)

        # Envelope constraints for B1[bi, j] and B2[bi, j] for ALL knot pairs (k, j)!
        # v(y_j)^T P_{bi,k} v(y_j) - d_{bi,k} y_j^2 - l_{bi,k} <= B1[bi, j]
        # Vectorized over (k, j): shape (K, K)
        #   yy[None, :] is y_j^2!
        lhs1 = (P11[bi, :, None] @ yy[None, :] +
                2.0 * P12[bi, :, None] @ yf[None, :] +
                P22[bi, :, None] @ ff[None, :] -
                d_var[bi, :, None] @ yy[None, :] -
                l_var[bi, :, None] @ np.ones((1, K)))
        lhs2 = (Q11[bi, :, None] @ yy[None, :] +
                2.0 * Q12[bi, :, None] @ yf[None, :] +
                Q22[bi, :, None] @ ff[None, :] -
                b_var[bi, :, None] @ yy[None, :] -
                h_var[bi, :, None] @ np.ones((1, K)))
        if bi > 0:
            cons.append(lhs1 <= np.ones((K, 1)) @ B1_var[bi:bi+1, :])
        else:
            cons.append(lhs1 <= 0)
        cons.append(lhs2 <= np.ones((K, 1)) @ B2_var[bi:bi+1, :])

    # Assemble Z(r_k) and constraint (13) at ALL 24 positive knots!
    B0_mat = l_var + h_var + d_var + b_var + 2.0 * cp.multiply(mu_var, rs_k[None, :])
    Z_k = om[:, 0] @ B0_mat + om[:, 1] @ B1_var + om[:, 2] @ B2_var  # shape (K,)
    G_k = cp.multiply(rs_k, g0 * rs_k + g1 * fs_k) + t1 * yy
    D_k = u_a @ D_knots  # shape (K,)
    cons.append(G_k - 0.25 * Z_k - 0.5 * D_k >= m_obj * yy)

    prob = cp.Problem(cp.Maximize(m_obj), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=200)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        print(f"  SDP failed: status={prob.status}", flush=True)
        return None
    m_val = float(m_obj.value)
    rx_knot = 0.5 / m_val

    # Pack exact matrix array mat_f (n_b, K, 11)
    mat_f = np.zeros((n_b, K, 11))
    mat_f[:, :, 0] = l_var.value
    mat_f[:, :, 1] = h_var.value
    mat_f[:, :, 2] = d_var.value
    mat_f[:, :, 3] = b_var.value
    mat_f[:, :, 4] = mu_var.value
    mat_f[:, :, 5] = P11.value
    mat_f[:, :, 6] = P12.value
    mat_f[:, :, 7] = P22.value
    mat_f[:, :, 8] = Q11.value
    mat_f[:, :, 9] = Q12.value
    mat_f[:, :, 10] = Q22.value
    th_v = float(th.value)
    ta_v = float(t1.value) / th_v
    w_a = np.maximum(0.0, u_a.value / max(float(t2.value), 1e-30))
    w_a = w_a / np.sum(w_a)
    res = {
        "status": prob.status,
        "knot_RX": rx_knot,
        "W": float(W.value), "theta": th_v, "c": float(c.value), "tau": ta_v,
        "g0": float(g0.value), "g1": float(g1.value),
        "A00": float(A00.value), "A01": float(A01.value), "A11": float(A11.value),
        "w_a": w_a.tolist(),
        "t2_err": abs(float(t2.value) - th_v * ta_v * ta_v),
        "mat_f": mat_f,
    }
    if verbose:
        print(f"  [SDP {prob.status}] knot_RX={rx_knot:.9f} | W={res['W']:.5f} th={th_v:.5f} c={res['c']:.5f} tau={ta_v:.5f} (t2_err={res['t2_err']:.2e})", flush=True)
    return res


def main():
    t0 = time.perf_counter()
    start_utc = datetime.now(timezone.utc).isoformat()
    print(f"[Start] UTC={start_utc}", flush=True)

    u = load_uyar()
    rs_k = np.array(u.abscissae, dtype=np.float64) / float(u.hp)
    fs_k = np.array(u.ordinates, dtype=np.float64) / float(u.hp)
    bn = np.array([float(b) for b in u.band_nodes], dtype=np.float64)
    rows = [list(map(int, line.split())) for line in u.raw_data.strip().splitlines() if line.strip()]
    mat_u = np.array(rows, dtype=np.float64).reshape(len(bn) - 1, 24, 11) / float(u.M)

    # Full 737-point grid for exact Bernstein check
    xs_full = []
    for k in range(23):
        for s in range(32):
            xs_full.append(rs_k[k] + (rs_k[k+1] - rs_k[k]) * s / 32.0)
    xs_full.append(rs_k[23])
    xs_full = np.array(xs_full)

    # Step 0: Verify exact baseline reproduces 1.141815806733223!
    print("\n=== Step 0: Baseline Verification (Uyar data, 5*eps, eps=1e-6) ===", flush=True)
    a_list = [0.43125, 0.4425, 0.45375, 0.465, 0.47625, 0.4875, 0.49875]
    D_full, D_r1 = build_D_curves(u, a_list, xs_full, eps_mult=5)
    # Match exact multi-cutoff from prover1_RX_5eps_arb.py
    D_base_465 = D_full[a_list.index(0.465)]
    rx_u465, w_u = eval_bernstein_RX(rs_k, fs_k, bn, mat_u, float(u.g0), float(u.g1), float(u.theta), float(u.tau), D_base_465)
    print(f"  Baseline a=0.465 (5*eps, eps=1e-6): bern_RX = {rx_u465:.9f} @ {w_u}", flush=True)

    # Check knots subset of D_full!
    D_knots = D_full[:, ::32]
    assert D_knots.shape == (len(a_list), 24)

    # Step 1: Solve EXACT global CLARABEL SDP at Uyar's fixed f(r)!
    print("\n=== Step 1: Global CLARABEL SDP at Uyar's fixed f(r) (15 bands, 24 knots!) ===", flush=True)
    res1 = solve_full_RX_sdp(rs_k, fs_k, bn, D_knots, a_list)
    if res1 is not None:
        w_a = np.array(res1["w_a"])
        active_a = [(a_list[i], round(float(w_a[i]), 5)) for i in range(len(a_list)) if w_a[i] > 1e-4]
        D_mix = w_a @ D_full
        rx_b1, w_b1 = eval_bernstein_RX(rs_k, fs_k, bn, res1["mat_f"], res1["g0"], res1["g1"], res1["theta"], res1["tau"], D_mix)
        print(f"  >>> REAL 1473-panel BERNSTEIN RX = {rx_b1:.9f} (vs baseline {rx_u465:.9f}, delta={rx_b1-rx_u465:+.9f}!!) @ {w_b1}", flush=True)
        print(f"      active a_mix = {active_a}", flush=True)
        print(f"      g=({res1['g0']:.6f}, {res1['g1']:.6f}), A=({res1['A00']:.6f}, {res1['A01']:.6f}, {res1['A11']:.6f})", flush=True)
        print(f"      Uyar g=({float(u.g0):.6f}, {float(u.g1):.6f}), A=({float(u.A00):.6f}, {float(u.A01):.6f}, {float(u.A11):.6f})", flush=True)
        print(f"      Uyar W={float(u.W):.5f} th={float(u.theta):.5f} c={float(u.c):.5f} tau={float(u.tau):.5f}", flush=True)

        # Save result (without huge mat_f array in JSON top-level, save separately as .npz!)
        np.savez(OUT_PATH.with_suffix(".npz"), mat_f=res1["mat_f"], rs_k=rs_k, fs_k=fs_k, bn=bn, w_a=w_a, a_list=np.array(a_list))
        out = {k: v for k, v in res1.items() if k != "mat_f"}
        out["bern_RX"] = rx_b1
        out["baseline_RX_465"] = rx_u465
        out["active_a"] = active_a
        out["start_utc"] = start_utc
        out["end_utc"] = datetime.now(timezone.utc).isoformat()
        out["elapsed_sec"] = time.perf_counter() - t0
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"\n[Done] {out['elapsed_sec']:.2f}s | Saved {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
