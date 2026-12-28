# `CERT L` Referee Report — Upper Bound on the 3D Lieb–Thirring Ratio $R_{1,3}$

**Campaign:** `mc_06205c5891` · **Role:** Prover 1 · **Date:** 2026-12-26  
**Verification script:** [verify_certL_standalone.py](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/verify_certL_standalone.py) (100% read-only, zero-float `Fraction` + `flint.arb` replay of all 6 certificate layers)

---

## 1. Main Theorem (`CERT L`)

For every real potential $V \in L^{5/2}(\mathbb R^3)$, let $L_{1,3}^{\mathrm{cl}} = (15\pi^2)^{-1}$ and $R_{1,3} = L_{1,3} / L_{1,3}^{\mathrm{cl}}$.

> **Theorem (`CERT L`, conditional on A. Uyar, Dec 12, 2026, `doi:10.5281/zenodo.25121253`, pending peer review):**
> $$R_{1,3} \ \le\ [1.129555092735764365045 \pm 4.93 \times 10^{-22}].$$
> Equivalently, $K / K_{\mathrm{cl}} \ge [0.9219946224114045188897 \pm 4.84 \times 10^{-23}]$.
> This strictly improves Uyar's published bound ($1.129971171275825$) by **$-0.000416078540$** and lies **$2.177659\%$** below the unconditional Read–Schulz reference $2/\sqrt{3} \approx 1.15470054$.

---

## 2. Verified Upper-Bound Progression

| Milestone | Key Upgrade | $R_X$ upper | $\kappa$ lower | $R_{1,3}$ upper (Arb enclosure) | $\Delta$ vs Uyar |
|---|---|---:|---:|---|---:|
| FHJN (2018/2021) | `arXiv:1808.09017` | — | — | `1.456` | — |
| Corso–Ried (2024/2025) | Variational multiplier | — | — | `1.44655` | — |
| Read–Schulz (unconditional) | $2/\sqrt{3}$ | — | — | `1.15470054` | — |
| Uyar (Dec 12, 2026) | `zenodo.25121253` App. J | `1.141822` | `3.37248` | `1.129971171275825` | `0.000000000` |
| `CERT B` | Gamma $h=4$, $Q=14$, $\alpha=0.1836$ | `1.141822` | `3.37248` | `[1.12995538473129430 +/- 1.57e-18]` | `-0.000015787` |
| `CERT E` | Log-Normal $\sigma=0.395$ | `1.141822` | `3.37248` | `[1.12995355260009181 +/- 3.68e-18]` | `-0.000017619` |
| `CERT F+` | Nash $L=40$, $52$ atoms + multi-cut $R_X$ | `1.141820751912` | `3.372735` | `[1.129824276341229906 +/- 3.65e-19]` | `-0.000146895` |
| `CERT G+` | `5*eps` $R_X$ + `GenGamma(20,6)` + $L=60$ | `1.141815806734` | `3.372753` | `[1.129791725059287665006 +/- 1.28e-22]` | `-0.000179446` |
| `CERT G++` | Nash $L=80$, $113$ atoms ($16{,}866$ leaves) | `1.141815806734` | `3.372794` | `[1.129771101051110915468 +/- 2.89e-22]` | `-0.000200070` |
| `CERT H` | 15-band SDP (`a >= 0.43125`, `max_pad=0`) | `1.141683953362` | `3.372794` | `[1.129666656460060084312 +/- 2.41e-22]` | `-0.000304515` |
| `CERT I` | 15-band SDP (`a in [0.40, 0.465]`) | `1.141610116021` | `3.372794` | `[1.129608159834363980748 +/- 1.58e-22]` | `-0.000363011` |
| `CERT J` | Smart 22-band SDP (`max_pad=0`) | `1.141600569958` | `3.372794` | `[1.129600596666174032513 +/- 8.77e-23]` | `-0.000370575` |
| `CERT K` | 22-band + $f(r)$ line-search (`p15_0.02`) | `1.141585773400` | `3.372794` | `[1.129588873429658660715 +/- 4.63e-22]` | `-0.000382298` |
| **`CERT L`** | **30-band + `b55_0031_b75` + Nash $L=100$** | **`1.141557737409`** | **`3.372817`** | **`[1.129555092735764365045 +/- 4.93e-22]`** | **`-0.000416079`** |

---

## 3. Exact Mathematical Proofs of the Five Upgrades in `CERT L`

### 3.1. Exchange Ratio $R_X < 1.141557737409$ (`prover1_certL_arb.json`)
- **Tail tightening:** $\int d\omega/p = \pi^2/2 < 5$ (checked in `flint.arb`), replacing Uyar's $8\epsilon$ with $5\epsilon$ at refined $\epsilon = 10^{-6}$ (appending levels `[50, 10]` to `u.LEVEL`).
- **30-band partition & basis function $f(r)$:** `bn_30` refines $[0, 0.20]$ where $\omega_1 = 2(1/p - 1/q)$ is steepest; $f(r)$ adds `0.02*(r^{1.5} - 0.41967*r) + 0.0031*r*e^{-((r-0.55)/0.16)^2} + 0.0026*r*e^{-((r-0.75)/0.16)^2}` to $f_{\mathrm{Uyar}}(r)$ (with $f[0] = f_{\mathrm{Uyar}}[0]$).
- **Zero-float `Fraction` verification:**
  - $W, \theta, c, \tau > 0$ with $W + \theta + c = 1$ exact (`W = 321179766813/500000000000`, `theta = 108607149343/1000000000000`, `c = 249033317031/1000000000000`, `tau = 876706312659/1000000000000`).
  - Exact $3\times 3$ leading Sylvester minors of $\begin{pmatrix}A & g \\ g^T & W\end{pmatrix}$ are all strictly positive (`(0.223, 2.24e-9, 2.41e-18) > 0`, `A_diag_pad = 1e-9`).
  - All $30 \times 24 = 720$ blocks of (9) pass exact `Fraction` $2\times 2$ positivity (`h=d=b=\mu=0` at $k=0$) and exact $4\times 4$ Schur complement PSD with **`max_pad = 0.00e+00`**.
  - Convex cutoff mixture `cert_mix` of 7 exact rationals in $[2/5, 91/200]$ sums to $1$ identically; **global convexity** of every $D_a(y)$ on $[r_1, 1]$ (including jump $p_c \le r_c(1+2a)$ across $a$ and monotonicity across all 48 level boundaries) is machine-asserted in exact `Fraction`.
  - Band 0 satisfies $B_1 \equiv 0$ identically; all **1473 Bernstein panels** satisfy $(\Delta - \tfrac12\theta\tau^2 D)/(x_0 x_1) \ge 0.437997994858554$ (worst at `(15, 12, 'M')`), yielding $R_X = [1.141557737408065866308 \pm 1.88 \times 10^{-22}] < 1.141557737409$.
  - Two-dimensional condition `(13a)`: $R_\perp = 1.142385052 < 1.14291$ (margin $+0.000524948$).

### 3.2. Appendix E (`Q = 14`, `prover1_certG_full_arb.json`)
- $p = 1/14$, $d_y = 1/84$, $H_0 = 3648636274110481/4503599627370496$, $w_0 = 4422422244087143/4503599627370496$, $\zeta = 3998520929160895/4503599627370496$, $d_z = 1134835048503327/9007199254740992$.
- Strict side condition $M_{\mathrm{top}} \le 1.15481649 < 1.24064 \le 4H_0 - 2$ and all 3 rows of `(E7)` hold in `flint.arb`, giving $k_y < 0.0014172335602$ and $k_z < 0.1267802647394$.
- Exact polynomial integration of `(E8)` over 512 subintervals using AM–GM $P^{5/2} \le (P^3 + c^2 P^2)/(2c)$ (degree-50 exact antiderivatives, zero quadrature) certifies $r_S = [1.001527901741570469322 \pm 3.84 \times 10^{-22}] < 1.0015279017417$.

### 3.3. Appendix J.1 (`J2` $\alpha = 734377/4000000$)
- Exact rational de Casteljau subdivision of $P(z) = (6\alpha - 1 - \alpha^2)(1+z)^2 - z^2(1 - 2\alpha(1+z))$ certifies $P(z) > 0$ on all of $[0, 1]$ with **9 leaves, max depth 8**, minimum Bernstein coefficient $8.721 \times 10^{-8} > 0$.

### 3.4. Appendix J.2 — Exact Closed-Form `GenGamma(k=20, r=6)` (Zero Quadrature)
With $f_t(x) = \sqrt{\delta_0 h / (2 \cdot 19!)}\, s^5 e^{-\sqrt{s}/2}$ ($s = t/\sigma$) and kernel $\omega(t, v) = C^{-1} (h_*/(\sqrt{t}+\sqrt{v})^2)^{2/3}$:
- Exact integer moments: $m_3 = 25!/19! = 127{,}512{,}000$, $m_5 = 29!/19! = 72{,}684{,}900{,}288{,}000$.
- Exact second-moment factor: $\mathrm{sec} = 1 + \frac{4}{9}\mathrm{Var}_{w^{25}e^{-w}}(5 - w/4) = 1 + \frac{26}{36} = \mathbf{31/18}$.
- Exact rational overlap factor: $\chi = 2\sum_{j=0}^{19} \frac{(25+j)!}{25!\,j!\,2^{26+j}} = [0.3712980344710103963735 \pm 4.18 \times 10^{-23}]$.
- Exact Gamma-ratio penalty factor: $\eta = \sqrt{\Gamma(46 + 4/3)\Gamma(46 - 4/3)} / \Gamma(46) = [1.019730146042666957234 \pm 4.55 \times 10^{-23}]$.

### 3.5. Matrix Nash Constant (`L = 100, den = 24`, `prover1_nash_L100_arb.json`)
- Sparse cutting-plane LP produces 133 positive rational atoms (scale $10^{14}$) on $r = n/24 \in (0, 100]$.
- `flint.arb` (`dps = 50`) branch-and-bound with exact Taylor-8 near $\xi=0$ and analytic tail $\xi_{\mathrm{tail}} = 15$ (`tail_lb = 28.2395`) certifies **$\kappa \ge 3.372817$** (`worst = 3.372817008`, **28,655 leaves, max depth 7**), closing **$73.2\%$** of the gap from Uyar ($3.37248$) to $\kappa_{\mathrm{cl}} = 3.37294040$.

### 3.6. Final Combination (`App. J`, `dps = 80`)
Evaluated at $\delta_0 = 0.405314$, $t_0 = 0.0007132796$, $\ell_3 = 1.021473$, $m_2 = 1.015914$, $m_3 = 1.047373$:
$$K / K_{\mathrm{cl}} = [0.9219946224114045188897 \pm 4.84 \times 10^{-23}], \qquad R_{1,3} \le [1.129555092735764365045 \pm 4.93 \times 10^{-22}].$$

---

## 4. Outside-Uyar Barrier Proofs (Why Breaking `1.129` Needs a New 3D Inequality)

1. **Angular kernel `Delta_G` & global cone $\mathcal K_+$ LP** ([prover1_deltaG_full_sdp_test.json](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_deltaG_full_sdp_test.json), [prover1_optimal_g_lp.py](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_optimal_g_lp.py)):
   - We discovered $g_D(\phi) = \frac{4}{\pi}\cot\phi$ with exact closed-form positive eigenvalues $b_{2j+1}^{(D)} = 2((2j+2)c_{j+1}^2+(2j+1)c_j^2)/(4j+3) > 0$, $b_1^{(D)}=1$, $\int d\omega_D/p = 8$. Although $\Delta_G$ beats Uyar by $-8.0\%$ on $\mathcal W(1,1)$ (and $\Delta_G - P_1$ by $-16.4\%$), the exact 15-band SDP selects `sum_U = 1.0000, sum_D = 0.0000` (`Uyar_only = 1.14155202`, `DeltaG_only = 1.14483103`, `FREE_U+DeltaG = 1.14155170`). On the binding region $\{p,q \le 0.85\}$, Uyar's $\tilde\phi/\sin^2\phi$ is the unique global LP optimum over the entire odd positive-Legendre cone $\mathcal K_+$.
2. **Generalized `App. E (E5)–(E8)`** ([prover1_appE_barrier_audit.py](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_appE_barrier_audit.py)):
   - Allowing non-power-law $H(x) = H_0 x^{-p}(1+c_1 x)/(1+c_1)$ and decoupled $r_y, r_z < 1$ (with exact scaling $r_S / \sqrt{r_y r_z}$) collapses back to $r_y = r_z = 0.9999$, $c_1 \approx 0$ across all $Q \in \{10,14,16,20,28\}$ ($\Delta R_J \in [+1.2\times 10^{-5}, +6.2\times 10^{-5}]$); $Q=14$ is the unique integer optimum.
3. **Sharpness of $c_0 = 1/9$ in `(16c)`** ([prover1_c0_16c_true_R.py](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_c0_16c_true_R.py)):
   - Although rank-1 $N=1$ (`sech^{3/2}`) attains $c_0 = 17/125 = 0.136$, exact sine-basis spectral diagonalization of $H_0^1(-L,L)$ dual LT eigenstates ($s_k = |E_k|$) converges monotonically down to $1/9 = 0.111111$ (`V = 250 sech^2`: `0.111461`; `V = 150 e^{-x^2/4}`: `0.111465`, gap $+0.00035$).
4. **Rank-1 `3x3` basis & optimality of convex $(z-a)_+$** ([prover1_RX_3x3_basis_sdp.json](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_RX_3x3_basis_sdp.json)):
   - Across all 5 orthogonalized `f_2(r)` modes, $A - gg^T/W$ has eigenvalues `[0,0,0]` (strictly rank-1). Free nonconvex $s(z)$ ($0 \le s'(z) \le 1$) matches convex $(z-a)_+$ (`delta = +1.9e-7`). Replacing $g_{\mathrm{ang}}(r)=r$ fails obtuse-triangle cancellation ($O(A)$ divergence).

**Conclusion:** Reaching $R_{1,3} < 1.129$ requires a genuinely new 3D inequality outside Uyar's `§2–3` exchange + 1D slicing decomposition.

---

## 5. Witness Files (Untouched, Read-Only)
- [prover1_certL_arb.json](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_certL_arb.json)
- [prover1_RX_L_best.npz](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_RX_L_best.npz)
- [prover1_nash_L100_arb.json](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_nash_L100_arb.json)
- [prover1_certG_full_arb.json](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/prover1_certG_full_arb.json)
- [verify_certL_standalone.py](file:///C:/Users/tanma/Desktop/math-campaigns/data/campaigns/mc_06205c5891/orchestrator_runs/verify_certL_standalone.py)
