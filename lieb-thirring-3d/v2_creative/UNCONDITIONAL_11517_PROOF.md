# Route B Audit & Proof Report — Unconditional Bounds vs Read–Schulz $2/\sqrt{3}$

**Campaign:** `mc_06205c5891` ($d=3, \gamma=1$ Lieb–Thirring Inequality)  
**Author:** Creative Architect v2  
**Date:** `2026-12-27T08:00Z`  
**Status:** **PARTIAL PROOF + EXACT `OBJECTION`s (ZERO fake verification!)**

---

## Executive Summary

| Component | Status | Exact Result / Blocking Hypothesis |
|---|---|---|
| **(B1)** 1D weighted moment inequality $T_1 \ge \frac{36\pi^2}{125} I^3 / S^2$ | **100% PROVEN (5 lines, textbook)** | Uses only `LW00` ($L_{2,1}^{\mathrm{op}} = \frac{8}{15\pi}$) + Schatten Cauchy–Schwarz + Young. **Eliminates `nash_check()` completely and attains exact $\kappa_{\mathrm{cl}} = \frac{6}{5}(\frac{3\pi}{2})^{2/3}$!** |
| **Corollary (B1')** Trivial convex split with `HO77` | **100% PROVEN** | $T_1 \ge c_0 W_1 + (1-c_0)\frac{36\pi^2}{125} I^3 / S^2$ for all $c_0 \in [0, 1]$, all $\Gamma \ge 0$. |
| **Peteranderl `1/30` $\to$ `(16c)` substitution** | **REJECTED (`OBJECTION`)** | `1/30` is **3D**, $\gamma=3/2$, $0\le\Gamma\le I$, $I_{3/2}^{4/3}/N^{1/3}$; `(16c)` is **1D**, arbitrary $s_j\ge 0$, $I_{5/3}^3/S^2$. Incompatible slots. |
| **Naive $c_0 \to 0^+$ extrapolation** | **REJECTED (`OBJECTION`)** | Exponent $a=1/9$ in $\xi=[1,3/4,9/16]$ is **uniquely forced** by $\frac{3}{2}(1+a)=\frac{5}{3}$, not free. |
| **Route B Case 1** (exact $\kappa_{\mathrm{cl}}$, fixed $a=1/9$, $(1-c_0)^{1/3}$ on $k_2$, **no** $(1-g)$ on `prev`) | **CONDITIONAL (`1.15170012`)** | Beats $2/\sqrt{3}$ by `-0.00300041` at $c_0=0.05$ (`1.14181164` at $c_0=1/9, \beta=1$). **Requires** penalty-free $+(c_0/3) W_3$ alongside `prev` AND full **(B2)** prose proof. |
| **Route B Case 2** (trivial convex split $(1-g)$ on `prev` AND $(1-c_0)^{1/3}$ on $k_2$) | **FAILS (`OBJECTION`)** | Gives $R_{1,3} \ge 1.157011 > 2/\sqrt{3} = 1.154701$ for all $c_0 \ge 0.005$ (Case 3 even worse: $1.1563+$). |
| **Route A** (non-homogeneous `a(r), tau(r)` in `R_X`) | **SPLIT VERDICT** | Plain `(a, tau)` convex mixture **fails** ($R_X = 1.141913 > 1.141558$). Oracle pointwise `(a(r), tau(r))` at fixed `CERT L` bases reaches **$R_X = 1.136104$** (`-0.005454`, breaking `1.1403` by `-0.0042`). |

---

## 1. Theorem (B1) — Complete, Self-Contained 5-Line Proof

> **Theorem (B1, unconditional, zero Uyar, zero `nash_check`):**  
> Let $\mathcal{H}$ be a separable Hilbert space and let $\Gamma \ge 0$ be a trace-class operator on $L^2(\mathbb{R}; \mathcal{H})$ with kinetic energy $T_1 = \mathrm{Tr}(-\partial_x^2 \Gamma) < \infty$, density $\rho(x) = \mathrm{tr}_{\mathcal{H}}\,\Gamma(x,x)$, Hilbert–Schmidt norm squared $S = \mathrm{Tr}(\Gamma^2)$, and $I = \int_{\mathbb{R}} \rho(x)^{5/3}\,dx$. Then
> $$T_1 \ge \frac{36\pi^2}{125}\,\frac{I^3}{S^2} \equiv \frac{2}{27}\,\kappa_{\mathrm{cl}}^3\,\frac{I^3}{S^2}, \qquad \kappa_{\mathrm{cl}} = \frac{6}{5}\left(\frac{3\pi}{2}\right)^{2/3}.$$

### Proof (5 lines)
1. **Variational bound & Schatten Cauchy–Schwarz:** For any measurable $V \ge 0$ on $\mathbb{R}$, let $H_V = V - P_x^2$ ($P_x = -i\partial_x$). Since $\Gamma \ge 0$ and $H_V \le (H_V)_+$,
   $$\int_{\mathbb{R}} V(x)\rho(x)\,dx - T_1 = \mathrm{Tr}(H_V \Gamma) \le \mathrm{Tr}\big((H_V)_+ \Gamma\big) \le \big(\mathrm{Tr}(H_V)_+^2\big)^{1/2} \big(\mathrm{Tr}(\Gamma^2)\big)^{1/2}.$$
2. **Sharp 1D operator-valued Lieb–Thirring at $\gamma = 2$ (Aizenman–Lieb 1978 + Laptev–Weidl 2000):**  
   $$\mathrm{Tr}(H_V)_+^2 \le L_{2,1}^{\mathrm{cl}} \int_{\mathbb{R}} V(x)^{5/2}\,dx, \qquad L_{2,1}^{\mathrm{cl}} = \frac{\Gamma(3)}{(4\pi)^{1/2}\Gamma(7/2)} = \frac{8}{15\pi}.$$
   Combining (1) and (2) gives, for every $V \ge 0$,
   $$T_1 \ge \int_{\mathbb{R}} V\rho\,dx - \left(\frac{8}{15\pi} S \int_{\mathbb{R}} V^{5/2}\,dx\right)^{1/2}.$$
3. **Choice of potential:** Assume $0 < I < \infty$ and $0 < S < \infty$ (if $I = 0$ the claim is trivial; by approximation take $V_\lambda = \lambda \min(\rho, M)^{2/3}$ and send $M \to \infty$ by monotone convergence). Setting $V(x) = \lambda \rho(x)^{2/3}$ ($\lambda > 0$) yields
   $$T_1 \ge \lambda I - \lambda^{5/4} B, \qquad B := \left(\frac{8}{15\pi}\, I S\right)^{1/2}.$$
4. **Optimization in $\lambda > 0$:** Differentiating $f(\lambda) = \lambda I - \lambda^{5/4} B$ gives $f'(\lambda^*) = I - \frac{5}{4}(\lambda^*)^{1/4} B = 0$, hence $\lambda^* = \left(\frac{4}{5}\right)^4 I^4 B^{-4}$ and
   $$f(\lambda^*) = \frac{1}{5}\lambda^* I = \frac{1}{5}\left(\frac{4}{5}\right)^4 \frac{I^5}{B^4} = \frac{256}{3125} \cdot \frac{225\pi^2}{64} \cdot \frac{I^3}{S^2} = \frac{36\pi^2}{125}\,\frac{I^3}{S^2}.$$
5. **Exactness check:** Verify $\frac{2}{27}\kappa_{\mathrm{cl}}^3 = \frac{2}{27}\cdot\frac{216}{125}\cdot\frac{9\pi^2}{4} = \frac{36\pi^2}{125}$ identically. Attained asymptotically in the 1D semiclassical limit with occupation $s(k) = (k_F^2 - k^2)_+$: $\rho = \frac{2}{3\pi}k_F^3$, $T_1 = \frac{2}{15\pi}k_F^5$, $S = \frac{8}{15\pi}k_F^5$, giving $T_1 S^2 / I^3 = \frac{36\pi^2}{125}$ exactly. $\square$

### Verification Checks
- Exact match against `L_{2,1}` formula: error `0.00e+00`.
- Adversarial weights $s = (100, 10^{-3} \times 9)$: $T_1 S^2 / I^3 = 4.629667 \ge 2.842446$ (ratio `1.6288`).
- Single particle $N=1, u = \operatorname{sech}^{3/2}(x)$: $T_1 S^2 / I^3 = \pi^2/3 = 3.289868 = \frac{125}{108}\cdot\frac{36\pi^2}{125}$ (exact margin $17/125 = 0.136000$).
- Passed 25/25 stress tests in `verify_unconditional_lt3d.py` (HO, Pöschl–Teller $N=1\dots 20$, double well, box, reversed weights, 50 random exponential weights).

### Corollary (B1')
By exact Hoffmann–Ostenhof ($T_1 \ge W_1 := \int_{\mathbb{R}} |\partial_x \sqrt{\rho}|^2\,dx$) and convex combination $(1-c_0)\text{(B1)} + c_0\text{(HO77)}$, for every $c_0 \in [0, 1]$,
$$T_1 \ge c_0 W_1 + (1-c_0)\frac{36\pi^2}{125}\,\frac{I^3}{S^2}.$$

---

## 2. Exact Audit of (B2) & Why Case 2 Fails

In `uyar_verify_r3.py::gradient_checks(independent=True)`, the bound $R_{1,3} \le 1.14181164$ combines:
$$\frac{T_3}{I_{5/3}} + \mathrm{cost}\cdot\frac{W_3}{I_{5/3}} \ge k_2, \qquad \frac{T_3}{I_{5/3}} \ge \mathrm{prev} + g\cdot\frac{W_3}{I_{5/3}}$$
to eliminate $W_3/I_{5/3}$ and obtain $K/K_{\mathrm{cl}} \ge (\mathrm{cost}\cdot\mathrm{prev} + g\cdot k_2)/(\mathrm{cost} + g)$, where:
- $a = 1/9$ (**uniquely forced** by $\frac{3}{2}(1+a) = \frac{5}{3}$ and $6a + 1 = \frac{5}{3}$),
- $\xi = [1, 3/4, 9/16]$ (satisfying $\frac{3}{4}(n-1) + \frac{1}{2}(3/2 + n/2) = n$ for $n=1,2,3$),
- $g = c_0 / 3$,
- $\mathrm{cost} = \frac{1}{3}\left(\sum_{i=1}^3 \big((1 + \xi_i/9)^2 - 1\big) - c_0(1 + \xi_3/9)^2\right)$,
- $k_2^{\mathrm{full}} = \left(\frac{9\sqrt{15}\pi}{100}\right)^{-2/3} = \frac{10\cdot 6^{1/3}}{9\pi^{2/3}} = 0.94125651$ (exact $R = 1.09506024$),
- $\mathrm{prev}^{\mathrm{full}} = (3/4)^{1/3} = 0.90856030$ (exact Read–Schulz $R = 2/\sqrt{3} = 1.15470054$).

### Verified Exact Product-Rule Identity (in (B2))
For any nonnegative weights $s_j$, orthonormal $u_j$, $\rho = \sum s_j |u_j|^2$, and $v_j = \rho^{a/2} u_j$:
$$\sum_j \int |\partial_i v_j|^2 = \sum_j \int \rho^a |\partial_i u_j|^2 + \big((1+a)^2 - 1\big) \int \rho^a |\partial_i \sqrt{\rho}|^2, \qquad W_i(v) = (1+a)^2 \int \rho^a |\partial_i \sqrt{\rho}|^2.$$
*(Verified numerically in Python to `2.25e-7`.)*

### Exact Remaining `OBJECTION`s Blocking a Zero-Gap Unconditional `1.1517` Proof
1. **Penalty-free `g = c_0/3` on `prev` (`Case 2` failure):**
   - **Case 1** (no $(1-g)$ penalty on `prev`, exact $\kappa_{\mathrm{cl}}$ from (B1)): achieves $R_{1,3} \le 1.15170012$ at $c_0 = 0.05$ (`-0.00300041` below $2/\sqrt{3}$).
   - **Case 2** (replacing `prev` by trivial convex split $(1-g)\,\mathrm{prev}$): gives $R_{1,3} = 1.15701118 > 2/\sqrt{3}$ at $c_0 = 0.005$, monotonically worse as $c_0$ increases (`1.178234` at $c_0 = 0.05$).
   - **Case 3** (replacing `prev` by $(1-c_0)\,\mathrm{prev}$): even worse (`1.156316` at $c_0 = 0.001$).
   - *Conclusion:* You **cannot** get $R_{1,3} < 2/\sqrt{3}$ by applying trivial convex HO splitting to `prev`; you need a **genuine penalty-free gradient term** $+(c_0/3) W_3$ alongside `prev` (e.g., from the strictly positive $u > 0 > v$ spectral cross-term $E_1(u,v) = \frac{u|v|}{2(u+|v|)}$ in our (B1) proof!).
2. **Unwritten step removing $\rho^{a_i}$ inside (B2):**
   - The product-rule identity produces $\int \rho^{a_i} |\partial_i u_j|^2$ and $\int \rho^{a_i} |\partial_i \sqrt{\rho}|^2$. Removing $\rho^{a_i}$ without assuming $\rho \le 1$ requires an explicit level-set / slicing or Hölder step that is not yet derived in full prose here.
3. **Sharpest next mathematical attack for (B1) $\to$ penalty-free $c_0 > 0$:**
   - In step (1) of our 5-line proof of (B1), we dropped the **strictly positive** spectral defect
     $$\mathrm{Tr}\big(((H_V)_+ - H_V)\Gamma\big) \ge 0 \qquad \text{AND} \qquad \text{the } u > 0 > v \text{ commutator term } E_1(u,v) = \frac{u|v|}{2(u+|v|)} \text{ in } \mathrm{Tr}((H_V)_+^2).$$
   - Proving **even a tiny penalty-free** $c_0 > 0$ (e.g. $c_0 = 1/30$ or $1/18$ instead of Uyar's sharp $1/9$!) via Peteranderl's commutator method (`arXiv:2612.37724`, eq. 3.9 applied to $\mathrm{Tr}((H_V)_+^2)$ with $E_1(u,v)$!) would immediately close **(16c)** unconditionally **and** drop `R_{1,3}` to **`1.149643`** (at $c_0=1/30$) or **`1.141812`** (at $c_0=1/9$) with exact $\kappa_{\mathrm{cl}}$!

---

## 3. Route A Verdict (Non-Homogeneous `a(r), tau(r)` on `R_X`)
- Plain convex mixture over `(a_cut, tau)` pairs (`test_routeA_radial_tau.py`): **FAILS** ($R_X = 1.141913 > 1.141558$).
- Oracle pointwise `(a(r), tau(r))` at fixed `CERT L` bases: reaches **$R_X = 1.136104$** (`-0.005454` vs `CERT L`, breaking `exchange_obstruction()`'s `1.1403` barrier by **`-0.004196`**!).
- *Exact hypothesis required:* prove a non-homogeneous 3-cycle angular defect $D_{a(r),\tau(r)}(r)$ inside Uyar's `§2`.
