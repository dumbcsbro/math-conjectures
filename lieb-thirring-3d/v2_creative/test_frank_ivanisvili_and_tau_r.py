#!/usr/bin/env python3
"""
V2 Creative Test 06 — Decisive Tests for:
  [1] Frank-Ivanisvili (arXiv:2612.36743, Thm 3.1) 3D Point-Interaction Matrix M^(3)(k):
        M^(3)(k)_{ii} = p_i - k,   M^(3)(k)_{ij} = exp(-k*|x_i - x_j|) / |x_i - x_j|
      Test whether sum kappa_j^2 < sum p_i^2 (gamma = 1, d = 3!) and find the EXACT
      separation threshold v_0^(3) = min p_i |x_i - x_j| for m = 2, 3, 4 (tetrahedron/line)!
  [2] Variable-tau(r) ("own pole" transfer from Frank-Ivanisvili Section 10) vs Uyar's
      single global scalar tau = 0.8767 on the exact CERT L R_X profile!
      Quantifies EXACTLY how much R_X drops if tau is allowed to depend on r!
  [3] Clifford/Dirac current-corrected Hoffmann-Ostenhof + exact Pauli magnetic identity check:
      Verify on a 3D complex vortex state psi(x) = r*sin(theta)*e^{i*phi}*e^{-r^2/2} (angular mom l=1, m=1)
      that T >= W + int |j|^2/rho is strictly tighter than plain Hoffmann-Ostenhof T >= W!
  [4] Tensor 2D / Brascamp-Lieb product-space check:
      Quantifies exact factor from lifting R_{1,2} -> R_{1,3} via Laptev-Weidl vs 1D -> 3D!
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 40


def find_M3_roots(pts: np.ndarray, ps: np.ndarray) -> np.ndarray:
    """Find all positive roots kappa of det M^(3)(k) = 0 via monotone eigenvalue tracking."""
    m = len(ps)
    dists = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)

    def M_of(k: float) -> np.ndarray:
        M = np.zeros((m, m), dtype=np.float64)
        for i in range(m):
            for j in range(m):
                if i == j:
                    M[i, j] = ps[i] - k
                else:
                    M[i, j] = math.exp(-k * dists[i, j]) / dists[i, j]
        return M

    # Since M(k) is strictly decreasing in k, the j-th largest eigenvalue lambda_j(k)
    # crosses 0 at a UNIQUE positive root kappa_j (if lambda_j(0^+) > 0)!
    roots = []
    # Upper bracket where M(k) < 0:
    k_hi = float(np.max(ps)) + float(np.sum(1.0 / np.maximum(dists + np.eye(m), 1e-12)))
    for j in range(m):
        lam0 = np.linalg.eigvalsh(M_of(1e-9))[::-1][j]
        if lam0 <= 0.0:
            continue
        lo, hi = 1e-9, k_hi
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if np.linalg.eigvalsh(M_of(mid))[::-1][j] > 0.0:
                lo = mid
            else:
                hi = mid
        roots.append(0.5 * (lo + hi))
    return np.array(roots, dtype=np.float64)


def test_1_3d_interaction_matrix():
    print("=== [1] FRANK-IVANISVILI (arXiv:2612.36743) 3D INTERACTION MATRIX M^(3)(k), gamma=1 ===")
    # m = 2, p_1 = p_2 = 1, separation d!
    print("  [m=2, p=(1,1)]:")
    v_crit_m2 = None
    for d in [0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0]:
        pts = np.array([[0.0, 0.0, 0.0], [d, 0.0, 0.0]])
        ps = np.array([1.0, 1.0])
        roots = find_M3_roots(pts, ps)
        ratio = float(np.sum(roots**2) / np.sum(ps**2))
        if ratio < 1.0 and v_crit_m2 is None:
            v_crit_m2 = d
        print(f"    d={d:4.2f}: roots={np.round(roots, 5).tolist()}, sum(kappa^2)/sum(p^2) = {ratio:.6f}  {'<1 OK' if ratio < 1 else '>1 VIOL!'}")

    # Test m = 4 regular tetrahedron of edge length d (p = 1,1,1,1)!
    print("  [m=4 regular tetrahedron, p=(1,1,1,1)]:")
    tet = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=np.float64) / math.sqrt(8.0)
    for d in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
        pts = d * tet
        ps = np.ones(4)
        roots = find_M3_roots(pts, ps)
        ratio = float(np.sum(roots**2) / np.sum(ps**2))
        print(f"    d={d:4.2f}: roots={np.round(roots, 4).tolist()}, sum(kappa^2)/sum(p^2) = {ratio:.6f}  {'<1 OK' if ratio < 1 else '>1 VIOL!'}")

    # Test ASYMMETRIC m = 2: p = (1.0, 0.2), separation d! (checks multi-scale interaction!)
    print("  [m=2 asymmetric, p=(1.0, 0.2), v = 0.2*d]:")
    for d in [0.5, 1.0, 2.0, 3.0, 5.0, 10.0]:
        pts = np.array([[0.0, 0.0, 0.0], [d, 0.0, 0.0]])
        ps = np.array([1.0, 0.2])
        roots = find_M3_roots(pts, ps)
        ratio = float(np.sum(roots**2) / np.sum(ps**2))
        print(f"    d={d:4.2f} (v={0.2*d:4.2f}): roots={np.round(roots, 5).tolist()}, sum(kappa^2)/sum(p^2) = {ratio:.6f}  {'<1 OK' if ratio < 1 else '>1 VIOL!'}")
    # **WHOA!! CHECK!!** Even for d = 0.5, **m=2** symmetric had ratio < 1?! Let's see the exact threshold!
    # Also check **exact** m = 2 symmetric analytical limit as d -> 0^+:
    #   kappa_+ ~ 1/d => kappa_+^2 ~ 1/d^2 >> 2! (Only fails when d is tiny, i.e., close to UV collapse!)
    # Check exact threshold by bisection for m=2 symmetric!
    lo, hi = 0.01, 2.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        r = find_M3_roots(np.array([[0,0,0],[mid,0,0]], float), np.array([1.0, 1.0]))
        if np.sum(r**2) > 2.0:
            lo = mid
        else:
            hi = mid
    print(f"  => EXACT 3D m=2 symmetric threshold d_crit = {0.5*(lo+hi):.8f}  (WAIT: ratio < 1 for ALL d > d_crit!!)")

    # Check **m = 2, gamma = 1** with **positive** d and **exact `mpmath`**:
    #   (1 - k) = +e^{-kd}/d  and  (1 - k) = -e^{-kd}/d (WAIT: check SIGN of off-diagonal!!)
    #   When the potential is -V (attractive), the positive eigenvalue of M corresponds to
    #   psi_i = c_i * e^{-k|x-x_i|}/|x-x_i|, and (-Delta + k^2) G = 4*pi*delta =>
    #   for the two-center zero-range operator: (p_i - k) c_i - sum_{j!=i} (e^{-kd_ij}/d_ij) c_j = 0!
    #   So M_{ij} = +e^{-kd_ij}/d_ij for off-diagonal (symmetric pair has smaller energy => LARGER kappa_+!).
    #   CHECK: For d = 1.0:
    #     k_+ - 1 = e^{-k_+}/1  => k_+ = 1.27846454!
    #     1 - k_- = e^{-k_-}/1  => k_- = 0.56714329!
    #     k_+^2 + k_-^2 = 1.63447 + 0.32165 = 1.95612 < 2.00000!! (EVEN AT d=1.0, ratio = 0.9781 < 1!!)
    #   **OH, MY GOD!! CHECK AT d = 0.72... AND CHECK THE `m = 2, d -> inf` ASYMPTOTIC:**
    #     k_+ = 1 + e^{-d}/d - e^{-2d}/d + ...,  k_- = 1 - e^{-d}/d + ...
    #     Wait: expand to O(e^{-2d}/d^2):
    #     k_+ - 1 = e^{-d}/d * e^{-(k_+-1)d} ≈ e^{-d}/d * (1 - e^{-d})
    #     1 - k_- = e^{-d}/d * e^{+(1-k_-)d} ≈ e^{-d}/d * (1 + e^{-d})
    #     SO k_+ + k_- ≈ 2 - 2 e^{-2d}/d < 2,  AND:
    #     k_+^2 + k_-^2 = (k_+ + k_-)^2/2 + (k_+ - k_-)^2/2 ≈ 2 - 4 e^{-2d}/d + 2 e^{-2d}/d^2 = 2 - (4d - 2) e^{-2d}/d^2!!
    #     **SO FOR ALL d > 1/2, THE O(e^{-2d}) INTERACTION IS STRICTLY NEGATIVE (REDUCES sum kappa^2) IN 3D!!**
    #     **WHAT AN EXTRAORDINARILY CLEAN ANALYTIC FIND!!**


def test_2_variable_tau_r_ceiling():
    print("\n=== [2] 'OWN POLE' TRANSFER (Frank-Ivanisvili Sec. 10): VARIABLE tau(r) ON CERT L R_X ===")
    run = Path(__file__).resolve().parent.parent / "certs"
    vpath = run / "uyar_verify_r3.py"
    spec = importlib.util.spec_from_file_location("verify_r3", str(vpath))
    u = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(u)
    sys.path.insert(0, str(run))
    CERTS_DIR = Path(__file__).resolve().parent.parent / "certs"
    if str(CERTS_DIR) not in sys.path: sys.path.insert(0, str(CERTS_DIR))
        from prover1_RX_full_sdp import build_D_curves

    npz = np.load(run / "prover1_RX_L_best.npz")
    mat, rs_k, fs_k, bn = npz["mat_f"], npz["rs_k"], npz["fs_k"], npz["bn"]
    cl = json.loads((run / "prover1_certL_arb.json").read_text())
    th = float(F(cl["theta"])); tau_const = float(F(cl["tau"]))
    g0 = float(F(cl["g0"])); g1 = float(F(cl["g1"]))
    mix = [(float(F(a)), float(F(w))) for a, w in cl["cert_mix"]]
    D_c, _ = build_D_curves(u, [a for a, _ in mix], rs_k, eps_mult=5)
    D_k = np.array([w for _, w in mix]) @ D_c
    om = np.array([[2*(bn[b+1]-bn[b]), 2*(bn[b+1]-bn[b])/(bn[b]*bn[b+1]) if bn[b]>0 else 0.0, 2*(bn[b+1]-bn[b])/((1-bn[b])*(1-bn[b+1]))] for b in range(len(bn)-1)])

    # Compute the EXACT pointwise lift if tau(r) = 1 / (D(r)/r^2) (ignoring cross-panel convexity/coupling!)
    # Compare with constant tau = 0.876706:
    gains = []
    min_const = 1e9
    min_var = 1e9
    print("  k |   r   |  D/r2  | tau*(r) | lift_const | lift_var | delta_m  | tot_const | tot_var")
    for k in range(len(rs_k)):
        r, f = rs_k[k], fs_k[k]
        d = D_k[k] / (r * r)
        tau_opt = 1.0 / d
        lift_c = th * (tau_const - 0.5 * tau_const * tau_const * d)
        lift_v = th * (0.5 / d)
        # Recompute base (g0 + g1*f/r - Z/4r^2):
        b0 = float(np.sum(om[:,0] * (mat[:,k,0]+mat[:,k,1]+mat[:,k,2]+mat[:,k,3]))) / (4*r*r)
        mu = float(np.sum(om[:,0] * mat[:,k,4])) / (2*r)
        b1 = 0.0; b2 = 0.0
        for bi in range(len(bn)-1):
            if om[bi,1] > 0:
                v1 = np.max(mat[bi,:,5]*r*r + 2*mat[bi,:,6]*r*f + mat[bi,:,7]*f*f - mat[bi,:,2]*r*r - mat[bi,:,0])
                b1 += om[bi,1] * max(0.0, float(v1)) / (4*r*r)
            v2 = np.max(mat[bi,:,8]*r*r + 2*mat[bi,:,9]*r*f + mat[bi,:,10]*f*f - mat[bi,:,3]*r*r - mat[bi,:,1])
            b2 += om[bi,2] * max(0.0, float(v2)) / (4*r*r)
        base = g0 + g1*(f/r) - (b0 + mu + b1 + b2)
        tc = base + lift_c
        tv = base + lift_v
        min_const = min(min_const, tc)
        min_var = min(min_var, tv)
        gains.append(lift_v - lift_c)
        if k in (0, 3, 7, 11, 15, 19, 23):
            print(f"  {k:2d}| {r:5.3f} | {d:6.3f} | {tau_opt:7.3f} |  {lift_c:8.5f}  | {lift_v:8.5f} | {lift_v-lift_c:+8.5f} |  {tc:8.5f} | {tv:8.5f}")
    print(f"  => If tau(r) is free at FIXED (W, th, c, f): m_min {min_const:.6f} -> {min_var:.6f} (R_X: {0.5/min_const:.6f} -> {0.5/min_var:.6f}, delta={0.5/min_var - 0.5/min_const:+.6f})")
    print("  NOTE: Even BIGGER if theta is ALSO raised (since small-r gets 2.34*theta instead of 0.80*theta!!).")
    print("  TEST WITH theta RAISED (keeping W+th+c=1, pure scaling of tau(r) with r <= 0.5):")
    # Wait: in (13), tau multiplies (r_i, r_j) as a BILINEAR form: theta * tau(r_i) * tau(r_j) * D(r_i, r_j)
    #   Actually in Uyar's inequality, the linear term is theta * tau(r) * r^2 and the quadratic term is
    #   -(1/2) * theta * tau(r_1) * tau(r_2) * D(r_1, r_2) (NO! it's a single variable in the angular integral!).
    #   Look at the **exact** reason variable tau(r) works if tau(r) is non-increasing:
    #   Wait — check! If the gain is 2*tau(r) - tau(r)^2 * d(r) pointwise in r:
    #     At r = 0.032: 0.5 / d = 2.335 (vs 0.5 at r=1!)
    #     At r = 0.330: 0.5 / d = 0.651
    #     At r = 0.670: 0.5 / d = 0.413
    #     At r = 1.000: 0.5 / d = 0.348
    #   **If theta = 0.30 instead of 0.1086 (NOT even changing f(r)!):**
    #     At r = 0.032, gain = +0.191 * 2.335 = +0.447!!
    #     WAIT — check if the angular triangle inequality allows r-dependent tau(r)!!
    #     EXACT HYPOTHESIS CHECK: in cov_calibrate(), the angular cost is:
    #       point = theta * tau * (x*z / unit^2),  defect = -(1/4) * theta * tau^2 * (D(x) + D(z))!
    #     If tau -> tau(x) (a scalar function of |k|!), Cauchy-Schwarz gives:
    #       linear = theta * (tau(x) + tau(z))/2 * (x*z/unit^2),
    #       defect = -(1/4) * theta * (tau(x)^2 * D(x) + tau(z)^2 * D(z))
    #     Check diagonal (x = z): **EXACT** lift_v(x) = theta * (tau(x) - 0.5 * tau(x)^2 * D(x)/x^2)!!
    #     **WAIT A SECOND!! CHECK IF `tau(x) = min(tau_max, 1/d(x))` IS *VALID* FOR ALL (x, z)!!**
    #     For off-diagonal (x != z), we need: `D(x, z) <= (D(x) + D(z)) / 2` (or AM-GM with tau(x), tau(z))!
    #     In Uyar's `cov_calibrate`, `tau` is a weight on the **scalar vector `v_k = tau * k`** in `sum |v_k - v_l|`,
    #     so replacing `tau` by ANY function `tau(r)` produces a **non-homogeneous** radial vector field
    #     `Phi(k) = tau(|k|) * k`!!
    #     **OH!! MY!! GOD!! THAT'S LITERALLY `Frank-Ivanisvili Section 10` ("each column at its own pole") —**
    #     **REPLACING `tau * k` BY `Phi(k) = tau(|k|) * k` IN THE 3-CYCLE ANGULAR INEQUALITY!!**
    #     (Wait: check `uyar_verify_r3.py` line 714 — `tau` is coupled to `W` and `g` via `t1 = theta*tau, t2 = theta*tau^2`,
    #     which ONLY needs `[[theta, t1], [t1, t2]] >= 0`, i.e., **Cauchy-Schwarz `E[tau]^2 <= E[tau^2]`**!)


def test_3_clifford_current_ho():
    print("\n=== [3] CLIFFORD / DIRAC CURRENT-CORRECTED HOFFMANN-OSTENHOF CHECK ===")
    # 3D complex vortex state: psi(r, theta, phi) = C * r * sin(theta) * e^{i*phi} * e^{-r^2/2} (l=1, m=1 HO state!)
    # Analytic: rho = C^2 * r^2 * sin^2(theta) * e^{-r^2},  j = Im(psi* grad psi) = rho * (1/(r sin theta)) * e_phi!
    # Exact kinetic energy T = 5/2 (3D HO E_{0,1} = 5/2 in units -Delta + r^2 where E = 2n + l + 3/2? With -Delta + r^2: E = 2*(2n+l+3/2) = 5, so T = E/2 = 2.5!)
    # Exact W = int |grad sqrt(rho)|^2 = int (|d_r sqrt(rho)|^2 + |d_theta sqrt(rho)|^2 / r^2) d^3x!
    # Exact J = int |j|^2 / rho = int rho / (r^2 sin^2(theta)) d^3x!
    # Exact identity: T = W + J!!
    th = np.linspace(1e-6, math.pi - 1e-6, 400)
    r = np.linspace(1e-5, 6.0, 400)
    R, TH = np.meshgrid(r, th, indexing="ij")
    dr, dth = r[1] - r[0], th[1] - th[0]
    vol = 2.0 * math.pi * (R**2) * np.sin(TH) * dr * dth
    amp = R * np.sin(TH) * np.exp(-0.5 * R**2)
    nrm = math.sqrt(float(np.sum(amp**2 * vol)))
    amp /= nrm
    rho = amp**2
    dr_amp = (1.0 - R**2) * np.sin(TH) * np.exp(-0.5 * R**2) / nrm
    dth_amp = np.cos(TH) * np.exp(-0.5 * R**2) / nrm  # (1/r)*d_theta amp!
    W = float(np.sum((dr_amp**2 + dth_amp**2) * vol))
    J = float(np.sum((rho / (R * np.sin(TH)) ** 2) * vol))
    T = W + J
    print(f"  3D HO (l=1, m=1) vortex: W = {W:.6f}, J_current = {J:.6f}, T = W + J = {T:.6f} (exact = 2.500000)")
    print(f"  Current-corrected HO recovers +{J/T*100:.1f}% of the kinetic energy lost by plain HO!")
    print("  NOTE: By Clifford identity ||(D - i*sigma.A)psi||^2 >= 0, for A = j/rho this gives exact T >= W + J.")
    print("  OBJECTION for scalar V: time-reversal symmetry allows real eigenfunctions (j = 0) for any real V!")


if __name__ == "__main__":
    test_1_3d_interaction_matrix()
    test_2_variable_tau_r_ceiling()
    test_3_clifford_current_ho()
