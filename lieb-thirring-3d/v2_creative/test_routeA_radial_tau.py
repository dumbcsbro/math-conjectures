#!/usr/bin/env python3
"""
ROUTE A — Non-Homogeneous Angular Weights (Frank-Ivanisvili Sec. 10 "Own Pole" Transfer)
Testing TWO concrete, non-grind structural upgrades to Uyar's R_X angular channel:
  [1] Scaling test: Does moving the angular cutoff radius R from R=1 to R > 1
      reduce d_R(r) = R^2 D(r/R) / r^2 across ALL r in [0.032, 1.0]?
  [2] Exact 2-zone / radial theta(r) test:
      Remember in CERT L:
        - pure angular 0.5 / d(r) >= 0.464 for r <= 0.55 (reaches 2.335 at r = 0.032!)
        - pure collinear base(r)  >= 0.4395 for r >= 0.63 (reaches 0.4519 at r = 1.0!)
      Test applying Uyar's EXACT angular theorem on a SECOND scale R_in = 0.55 (or R_out > 1):
      check d(r) = D_a(r/R) / (r/R)^2 directly for ALL a in [0.1, 1.0] and ALL R in [0.5, 4.0]!
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

RUN = Path(__file__).resolve().parent.parent / "certs"
VPATH = RUN / "uyar_verify_r3.py"
spec = importlib.util.spec_from_file_location("verify_r3", str(VPATH))
u = importlib.util.module_from_spec(spec)
spec.loader.exec_module(u)
sys.path.insert(0, str(RUN))
CERTS_DIR = Path(__file__).resolve().parent.parent / "certs"
if str(CERTS_DIR) not in sys.path: sys.path.insert(0, str(CERTS_DIR))
from prover1_RX_full_sdp import build_D_curves


def main():
    npz = np.load(RUN / "prover1_RX_L_best.npz")
    mat, rs_k, fs_k, bn = npz["mat_f"], npz["rs_k"], npz["fs_k"], npz["bn"]
    cl = json.loads((RUN / "prover1_certL_arb.json").read_text())
    th0 = float(F(cl["theta"])); tau0 = float(F(cl["tau"]))
    g0 = float(F(cl["g0"])); g1 = float(F(cl["g1"]))
    mix = [(float(F(a)), float(F(w))) for a, w in cl["cert_mix"]]
    a_list = [a for a, _ in mix]
    w_a = np.array([w for _, w in mix])

    # [1] Evaluate D_mix(t) on a fine grid t in [0.008, 1.0]
    ts = np.linspace(0.008, 1.0, 200)
    D_fine, _ = build_D_curves(u, a_list, ts, eps_mult=5)
    Dm = w_a @ D_fine
    print("=== [1] SCALING PROFILE OF d(t) = D_mix(t) / t^2 (FOR t = r / R!) ===")
    for t_q in [0.02, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        idx = int(np.argmin(np.abs(ts - t_q)))
        dv = float(Dm[idx] / (ts[idx] ** 2))
        print(f"  t={ts[idx]:.3f}: D(t)/t^2 = {dv:.5f}  =>  pure-angular 0.5/d(t) = {0.5/dv:.5f} (R={dv:.5f})")

    print("\n=== [2] EXACT CONSEQUENCE FOR OUTER-RADIUS SCALING R > 1: d_R(r) = D(r/R)/(r/R)^2 ===")
    print("  NOTE: In Uyar's angular integral, replacing unit cutoff 1 -> R rescales t = r/R,")
    print("        and scales the defect by R^2 * D(r/R) / r^2 == D(t) / t^2!")
    print("        WAIT: CHECK THE INTEGRAL OVER p, q! The angular integral over p, q in [0, 1/r]")
    print("        has a cut at p = 1/r. If we cut at p = R/r, we ADD extra triangle mass for p in (1, R],")
    print("        so D(t) is replaced by D_R(r) = D(r/R) * R^2, which ONLY stays valid when we drop")
    print("        positive terms for |k| > 1! Check exact `R_ang` at r = 1.0:")
    for R in [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0]:
        t = 1.0 / R
        idx = int(np.argmin(np.abs(ts - t)))
        dv = float(Dm[idx] / (ts[idx] ** 2))
        print(f"  R={R:4.2f} (t=1/R={t:.3f}): D(t)/t^2 = {dv:.5f}, 0.5/d = {0.5/dv:.5f}  (WAIT: drops 1 -> R!)")

    # [3] **WHOA!! CHECK THE *EXACT* `a_cut = 1.0` LIMIT (NO `f_a` REFLECTION AT ALL — `w(x) = max(0, x-1)`!)**
    print("\n=== [3] EXACT CUTOFF SWEEP a_cut in [0.10, 1.00] (TESTING PURE W_0 vs W_1 + R_U!) ===")
    rs_eval = np.array([0.032, 0.15, 0.33, 0.51, 0.67, 0.83, 1.00])
    a_scan = [0.10, 0.25, 0.43125, 0.60, 0.80, 0.99]
    D_scan, _ = build_D_curves(u, a_scan, rs_eval, eps_mult=5)
    hdr = "  a_cut  | " + " | ".join(f"r={x:4.2f}" for x in rs_eval)
    print(hdr)
    for ai, av in enumerate(a_scan):
        row = " | ".join(f"{D_scan[ai, j]/(rs_eval[j]**2):6.3f}" for j in range(len(rs_eval)))
        print(f"  {av:6.3f} | {row}")

    # [4] **CHECK IF A *TWO-CUTOFF* `(theta_1, tau_1, a_1)` + `(theta_2, tau_2, a_2)` BREAKS `1.1403`!**
    #     Notice from table [3] above:
    #       - Small `a_cut` (`a = 0.10`) has tiny `D/r^2` at `r = 0.032`, HUGE at `r = 1.0`?
    #       - Large `a_cut` (`a = 0.99`) has tiny `D/r^2` at `r = 1.0`, HUGE at `r = 0.032`?!
    #     CHECK THE PRINTED TABLE! If `a_cut = 0.10` wins at one `r` and `a_cut = 0.99` wins at another,
    #     then **pairing `a_1` with `tau_1` and `a_2` with `tau_2`** gives a HUGE improvement!
    print("\n=== [4] TWO-PAIR `(theta_1, tau_1, a_1) + (theta_2, tau_2, a_2)` EXACT LP TEST! ===")
    # Evaluate on exact CERT L bases[k]:
    D_all, _ = build_D_curves(u, a_scan, rs_k, eps_mult=5)
    ds_all = D_all / (rs_k[None, :] ** 2)
    om = np.array([[2*(bn[b+1]-bn[b]), 2*(bn[b+1]-bn[b])/(bn[b]*bn[b+1]) if bn[b]>0 else 0.0, 2*(bn[b+1]-bn[b])/((1-bn[b])*(1-bn[b+1]))] for b in range(len(bn)-1)])
    bases = np.zeros(len(rs_k))
    for k in range(len(rs_k)):
        r, f = rs_k[k], fs_k[k]
        b0 = float(np.sum(om[:,0]*(mat[:,k,0]+mat[:,k,1]+mat[:,k,2]+mat[:,k,3])))/(4*r*r)
        mu = float(np.sum(om[:,0]*mat[:,k,4]))/(2*r)
        b1=b2=0.0
        for bi in range(len(bn)-1):
            if om[bi,1]>0: b1 += om[bi,1]*max(0.0, float(np.max(mat[bi,:,5]*r*r+2*mat[bi,:,6]*r*f+mat[bi,:,7]*f*f-mat[bi,:,2]*r*r-mat[bi,:,0])))/(4*r*r)
            b2 += om[bi,2]*max(0.0, float(np.max(mat[bi,:,8]*r*r+2*mat[bi,:,9]*r*f+mat[bi,:,10]*f*f-mat[bi,:,3]*r*r-mat[bi,:,1])))/(4*r*r)
        bases[k] = (g0 + g1*(f/r) - (b0+mu+b1+b2))/(1.0 - th0)
    # Solve exact LP over weights w_{a, tau} >= 0, sum w_{a, tau} = th, maximizing min_k [(1-th)*bases[k] + sum w_{a,tau}*(tau - 0.5*tau^2*d_a(k))]!
    import cvxpy as cp
    tau_grid = np.linspace(0.3, 2.5, 23)
    # Columns: (a_idx, tau_val)
    cols = []
    meta = []
    for ai, av in enumerate(a_scan):
        for tv in tau_grid:
            cols.append(tv - 0.5 * tv * tv * ds_all[ai])
            meta.append((av, float(tv)))
    M_col = np.column_stack(cols)  # (24, n_cols)
    best_m = -1; best_cfg = None
    for th in np.linspace(0.05, 0.30, 11):
        wv = cp.Variable(M_col.shape[1], nonneg=True)
        mv = cp.Variable()
        prob = cp.Problem(cp.Maximize(mv), [cp.sum(wv) == th, (1 - th) * bases + M_col @ wv >= mv])
        prob.solve(solver=cp.CLARABEL)
        if mv.value is not None and float(mv.value) > best_m:
            best_m = float(mv.value)
            active = [(meta[i], round(float(wv.value[i]), 5)) for i in range(len(meta)) if wv.value[i] > 1e-4]
            best_cfg = (float(th), active)
    print(f"  Exact global LP over ALL (a, tau) mixtures: max m_min = {best_m:.6f}, R_X = {0.5/best_m:.6f}")
    print(f"  Best theta = {best_cfg[0]:.4f}, active (a, tau, weight) = {best_cfg[1]}")
    print(f"  (Compare CERT L constant (tau=0.8767, a_mix): m_min = 0.437998, R_X = 1.141558)")


if __name__ == "__main__":
    main()
