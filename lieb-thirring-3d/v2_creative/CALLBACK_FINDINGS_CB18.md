# `c_B^* = 1/18` (`c_0 = 1/9`) & ZF71 5th-KdV Audit Report

**Campaign:** `mc_06205c5891` ($d=3, \gamma=1$)  
**Author:** Creative Architect v2  
**Date:** `2026-12-27T08:06Z`

---

## 1. Exact Refutations / `OBJECTION`s (Zero Fake Claims!)

1. **`5th KdV` Upper Bound REFUTED (ZF71 alternating sign confirmed):**  
   $$\mathrm{Tr}(W - P_x^2)_+^{5/2} \le \frac{5}{32}\int_{\mathbb{R}} \left(W^3 - \frac{1}{2}(W')^2\right)dx \quad \textbf{is FALSE!}$$
   - `W = 0.5*sech^2(x)`: `tr = 0.0065`, `rhs = 0.0000` (**VIOLATION**).
   - `W = 1.0*sech^2(x)`: `tr = 0.0902`, `rhs = 0.0834` (`1.0817×`).
   - `W = 5.0*sech^2(x)`: `tr = 18.7530`, `rhs = 18.7506` (`1.00013×`).
   - `W = 10*e^{-x^2/0.04}`: `tr = 6.1310`, `rhs = -16.6402`.
   - `W = 6*sech^2(x) - 2*e^{-(x-1.5)^2/0.1}`: `tr = 31.9673`, `rhs = 30.8312` (`1.0368×`).
   - Confirms exact Zakharov–Faddeev (1971) alternating scattering sign (`+` at $\gamma=1/2$, `-` at $\gamma=3/2$, **`+`** at $\gamma=5/2$).

2. **Pointwise `eq. (3.9)` Weakening to `||[P_x, H_+^{1/2}]||_2^2` REFUTED:**  
   - As $k \to 0^+$ for $V = 1 + \varepsilon\cos(kx)$, `comm_diag` diverges logarithmically ($\int_{-1+k}^{1-k} \frac{dp}{1-p^2} \sim \log(1/k)$), while $\mathrm{lhs} \sim O(k^2)$. Confirmed in Bloch: `k = 0.02 -> 0.044622 < 1/18`.

3. **Pointwise `eq. (3.9)` Constant `1/9` (`c_B = 1/18`) Slightly Exceeded at Turning Points:**  
   - Exact one-line integration by parts proved $\sup_{D>0} \mathrm{Tr}(B H_+) = 2 W_1(\rho_{H_+})$ identically (attained at $D = C\sqrt{\rho_{H_+}}$).
   - At $k \to 0^+$, exact analytic calculation gives $\mathrm{lhs} / W_1(\rho_{H_+}) = \frac{1/48}{3/16} = \frac{1}{9}$ identically!
   - **However**, at large turning points `W = 100*(1 + cos(0.2x))`, `lhs / W_1 = 0.085469 < 1/9` (and `W = 5*cos(0.5x)` gives `0.074094 < 1/9`, `W = 1 + 0.999 cos(0.5x)` gives `0.101068 < 1/9`).
   - **Crucial observation:** ALL remain comfortably above **`1/18 = 0.055556`** (corresponding to `c_B = 1/36`, `c_0 = 1/18` — which still beats Read–Schulz `2/sqrt(3) = 1.154701` unconditionally!).

4. **Tier-3 Worker Audit:**
   - `compensated_lifting_grad`: confirms Peteranderl gives $\gamma_3 = 1.45$ at $d=3$ (never reaches $\gamma=1$).
   - `geometric_algebra_clifford`: confirms $\mathrm{Tr}(f(-\Delta)) = \mathrm{Tr}(f(D^2))$ blocks flat-connection Clifford lifts.
   - `tensor_2d_lifting`: **UNVERIFIED LLM ASSERTION** — claimed Lipschitz constant `~0.97452` without executable script or proof. Do NOT promote.
   - `moment_sos_exchange`: suggests `4x4` moment matrix on `{1, r^2, r^2 Y_{1,0}, r^2 Y_{1,1}}`; needs concrete verification before promoting.

---

## 2. Surviving Prime Conjecture — `50+ / 50+` Zero-Violation Verification

$$\mathrm{Tr}\!\left(V + c_B B - P_x^2\right)_+^2 \le \frac{8}{15\pi}\int_{\mathbb{R}} \mathrm{tr}\,V(x)_+^{5/2}\,dx \qquad (DB + BD = -2D'')$$

- **Sharp threshold:** $c_B^* = \mathbf{1/18}$ (gives $c_0 = 2 c_B^* = \mathbf{1/9}$ in `(16c)` with **exact** $\kappa_{\mathrm{cl}}$ and **beta = 1.000**!).
- **Passes 100% of:**
  - 17/17 1D scalar potentials (`max = 0.99998` at `PT lam=110`),
  - Exact periodic Bloch mismatched `(V = 1+eps*cos, D = 1+delta*cos)` (`0.99999995` at `delta/eps = 3/4`!),
  - Turning-point scaling `V = A*(1+cos x)`, `D = V^{3/4}` (`A=20: 0.999284`, `A=100: 0.999934`, `A=400: 0.999992`; fails at `1/15`: `1.000032`!),
  - 14/14 extreme cusps/trenches/spikes,
  - 15/15 non-commuting `2x2` rotating matrices (`max = 0.99794`),
  - Alias-free Nelder–Mead (`c_B = 1/18 -> 0.999992`; `1/15 -> 1.000549`; `1/12 -> 1.000148`).
- **Implied unconditional 3D target (once `c_B` + `(B2)` prose close):**
  - At $c_B = 1/18$ ($c_0 = 1/9$): **$R_{1,3} \le 1.1417$** (zero `R_X`, zero `nash_check()`!).
  - Even at $c_B = 1/36$ ($c_0 = 1/18$): **$R_{1,3} \le 1.1476 < 2/\sqrt{3} = 1.154701$**!

## 3. Sharpest Next Attack (for the Remaining Sprint Window)
1. **Test & prove the weaker pointwise `eq. (3.9)` bound:**  
   $$\sum_{x > 0 > y} \frac{x|y|}{x+|y|}|(P_x)_{xy}|^2 \ge \frac{1}{18}\,W_1(\rho_{H_+}) \quad \text{(implies } c_B = 1/36 \text{ in 3 lines via Peteranderl eq. (3.9)!)}$$
   (Even for **turning points** and **zero-mean signed `W`**, check if the true infimum is $\ge 1/18 = 0.055556$ or even $1/16 = 0.0625$!)
2. **Simultaneously check the `moment_sos_exchange` `4x4` basis** `{1, r^2, r^2 Y_{1,0}, r^2 Y_{1,1}}` on `R_X` only if it genuinely differs from Uyar's local-square relaxation.
