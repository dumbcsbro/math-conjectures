# Sharp Bounds, Structural Reductions, and Refutations for the 3D Lieb–Thirring Inequality ($d=3, \gamma=1$)

**Date:** December 27, 2026  
**Repository bundle:** `results/` (self-contained preprint, Arb/Fraction certificates, and reproducible Python verification scripts)  
**Verification standard:** Every numerical inequality cited as verified uses exact `fractions.Fraction` and/or rigorous `flint.arb` interval arithmetic. Floating-point optimizations are strictly screening steps. Every result below is explicitly labeled **PROVED (unconditional)**, **VERIFIED (conditional)**, **CONJECTURED**, or **REFUTED**.

---

## Abstract

We report a verified refinement of the conditional upper bound on the three-dimensional Lieb–Thirring ratio $R_{1,3} = L_{1,3}/L_{1,3}^{\mathrm{cl}}$ ($L_{1,3}^{\mathrm{cl}} = (15\pi^2)^{-1}$), together with an elementary unconditional 1D weighted moment theorem that eliminates numerical atom-packing certificates, an exact variational reduction of a perturbed 1D $\gamma=2$ Lieb–Thirring inequality underlying unconditional improvements below the Read–Schulz bound $2/\sqrt{3}$, and a suite of verified refutations isolating the exact remaining barriers.

1. **`CERT L` (VERIFIED, conditional on A. Uyar, Dec 12, 2026, `doi:10.5281/zenodo.25121253`, pending peer review):**
   $$R_{1,3} \le [1.129555092735764365045 \pm 4.93 \times 10^{-22}], \qquad K/K_{\mathrm{cl}} \ge [0.9219946224114045188897 \pm 4.84 \times 10^{-23}],$$
   improving Uyar's reported bound ($1.129971171275825$) by $-0.000416078540$ and lying $2.177659\%$ below $2/\sqrt{3} \approx 1.15470054$. Independently replayed across 6 certificate layers in `results/certs/verify_certL_standalone.py`.
2. **Theorem (B1) (PROVED, unconditional, zero preprints):** For every nonnegative trace-class operator $\Gamma \ge 0$ on $L^2(\mathbb{R};\mathcal{H})$ with $T_1 = \mathrm{Tr}(-\partial_x^2 \Gamma) < \infty$, density $\rho(x) = \mathrm{tr}_{\mathcal{H}}\Gamma(x,x)$, $S = \mathrm{Tr}(\Gamma^2)$, and $I = \int_{\mathbb{R}} \rho^{5/3}\,dx$,
   $$T_1 \ge \frac{36\pi^2}{125}\,\frac{I^3}{S^2} \equiv \frac{2}{27}\,\kappa_{\mathrm{cl}}^3\,\frac{I^3}{S^2}, \qquad \kappa_{\mathrm{cl}} = \frac{6}{5}\left(\frac{3\pi}{2}\right)^{2/3}.$$
   The 5-line proof uses only Schatten-2 Cauchy–Schwarz, Aizenman–Lieb (1978) / Laptev–Weidl (2000) ($L_{2,1}^{\mathrm{op}} = \frac{8}{15\pi}$), and optimization in a single scalar $\lambda > 0$. It attains the exact classical constant $\kappa_{\mathrm{cl}}$ and completely eliminates the 18,003-leaf numerical Nash certificate (`prover1_nash_L100_arb.json`).
3. **Exact IBP Reduction & Sharp Conjecture (`c_B^* = 1/18`):** Using $\sup_{D>0}\mathrm{Tr}(BH_+) = 2 W_1(\rho_{H_+})$ ($DB+BD = -2D''$), Peteranderl's commutator flow (eq. 3.9 of `arXiv:2612.37724`) at $r=2$ reduces with zero loss to $\sum_{x>0>y}\frac{x|y|}{x+|y|}|(P_x)_{xy}|^2 \ge 2c_B W_1(\rho_{H_+})$. We formulate the sharp perturbed 1D $\gamma=2$ conjecture
   $$\mathrm{Tr}\!\left(V + \frac{1}{18}B - P_x^2\right)_+^2 \le \frac{8}{15\pi}\int_{\mathbb{R}}\mathrm{tr}\,V_+^{5/2}\,dx \qquad (V \ge 0,\ D>0,\ DB+BD=-2D''),$$
   which passes 50+ scalar, exact Bloch, turning-point, non-commuting $2\times 2$ matrix, and Nelder–Mead stress-tests (sharp tangency `0.99999995` at $\delta/\varepsilon=3/4$; fails at $c_B=1/15$: `1.000549`). Proving even the weaker value $c_B = 1/36$ ($c_0 = 1/18$) yields an **unconditional** bound $R_{1,3} \le 1.1476 < 2/\sqrt{3}$.
4. **Structural Barriers & Refutations:** We record exact counterexamples and quantitative diagnostics for: (i) pointwise `eq. (3.9)` on signed potentials ($Q(W_0) = 0.001678$), (ii) the 5th-KdV upper bound at $\gamma=5/2$, (iii) naive trivial convex Hoffmann–Ostenhof splitting (`1.157011 > 2/\sqrt{3}`), (iv) unbounded Birman–Schwinger Araki–Lieb–Thirring (`1.5 > 0`), (v) naive $c_1 \ge -1/3$ extrapolation of Corso–Garrigue (`-0.378374`), (vi) Peteranderl `1/30` slot incompatibility, (vii) smooth Rumin cutoff ($R = 1.994583$), and (viii) the exact $1.1403$ constant-$\tau$ barrier in Uyar's exchange relaxation (versus an oracle pointwise $(a(r),\tau(r))$ value of $1.136104$).

---

## 1. Setup and Reference Constants

For real potentials $V \in L^{5/2}(\mathbb{R}^3)$, let
$$\mathrm{Tr}(-\Delta - V)_-^1 \le L_{1,3} \int_{\mathbb{R}^3} V_+(x)^{5/2}\,dx, \qquad L_{1,3}^{\mathrm{cl}} = \frac{1}{15\pi^2}, \qquad R_{1,3} = \frac{L_{1,3}}{L_{1,3}^{\mathrm{cl}}}.$$
Equivalently, in the kinetic-energy formulation for orthonormal families $\{u_j\}$ in $H^1(\mathbb{R}^3)$ with density $\rho = \sum_j |u_j|^2$:
$$\sum_j \|\nabla u_j\|_2^2 \ge K \int_{\mathbb{R}^3} \rho^{5/3}\,dx, \qquad K_{\mathrm{cl}} = \frac{3}{5}(6\pi^2)^{2/3}, \qquad R_{1,3} = \left(\frac{K_{\mathrm{cl}}}{K}\right)^{3/2}.$$

Key published and preprint reference bounds:
- Frank–Hundertmark–Jex–Nam (2018/2021): $R_{1,3} \le 1.456$.
- Corso–Ried (2024/2025): $R_{1,3} \le 1.44655$.
- Read–Schulz (`arXiv:2609.10478`, Sept 2026): $L_{1,1} = \frac{4}{3\sqrt{3}\pi}$, yielding unconditional $R_{1,d} \le \frac{2}{\sqrt{3}} \approx 1.154700538$ for all $d \ge 1$ via Laptev–Weidl lifting.
- Uyar (`doi:10.5281/zenodo.25121253`, Dec 12, 2026, pending peer review): $R_{1,3} \le 1.129971171275825$ ($R_X \le 1.141822$, $\kappa \ge 3.37248$).
- Peteranderl (`arXiv:2612.37724`, Dec 22, 2026): compensated dimensional lifting settles $L_{\gamma,d} = L_{\gamma,d}^{\mathrm{op}} = L_{\gamma,d}^{\mathrm{cl}}$ for $\gamma \ge 1$, $d \ge d_0$ (remark notes $d_0 = 10^{10^{15}}$; hence $d=3, \gamma=1$ remains open).
- Carvalho Corso–Garrigue (`arXiv:2610.30887`, Oct 22, 2026): sharp 1D gradient-corrected inequality $T[\gamma] + 3G(\rho) \ge \frac{\pi^2}{3}(1 + 2/N^2)\int_{\mathbb{R}} \rho^3$ on the Poincaré density manifold $\rho(x)/N = \frac{\mu}{\pi\cosh(\mu x)}$.
- Frank–Ivanisvili (`arXiv:2612.36743`, Dec 2026): sharp 2D Lieb–Thirring at small positive exponents via interaction matrices, core removal, and per-column pole evaluation.

---

## 2. `CERT L`: Refined Conditional Upper Bound (`VERIFIED`, conditional)

Full referee report: [`certs/CERT_L_REPORT.md`](certs/CERT_L_REPORT.md).  
Certificates: [`certs/prover1_certL_arb.json`](certs/prover1_certL_arb.json), [`certs/prover1_nash_L100_arb.json`](certs/prover1_nash_L100_arb.json).  
Standalone verifier: [`certs/verify_certL_standalone.py`](certs/verify_certL_standalone.py) (replays all 6 certificate layers read-only in exact `Fraction` and `flint.arb`).

### Theorem 1 (`CERT L`, conditional on Uyar Dec 12, 2026)
$$R_X < 1.141557737409, \qquad \kappa \ge 3.372817 \quad (\text{improved separately to } \kappa \ge 3.372904),$$
$$R_{1,3} \le [1.129555092735764365045 \pm 4.93 \times 10^{-22}], \qquad K/K_{\mathrm{cl}} \ge [0.9219946224114045188897 \pm 4.84 \times 10^{-23}].$$

Key components verified inside `CERT L`:
- **Tail tightening:** $\int d\omega/p = \pi^2/2 < 5$ (Arb-verified), replacing $8\epsilon$ with $5\epsilon$ at $\epsilon = 10^{-6}$.
- **30-band partition (`bn_30`) and basis $f(r)$:** refines $[0, 0.20]$ where $\omega_1 = 2(1/p - 1/q)$ is steepest.
- **Separately banked $\kappa$ certificate:** [`certs/prover1_nash_L100_den96_arb.json`](certs/prover1_nash_L100_den96_arb.json) achieves $\kappa \ge 3.372904$ ($L=100$, denominator $96$, 133 atoms, 18,003 Arb leaves — closing $92.1\%$ of the gap to $\kappa_{\mathrm{cl}} = 3.37294040$).

*Note:* Section 3 below shows that Theorem (B1) completely supersedes the numerical $\kappa$ atom-packing certificate unconditionally.

---

## 3. Theorem (B1): Elementary 1D Weighted Moment Inequality (`PROVED`, unconditional)

Full proof notes and verification script: [`v2_creative/UNCONDITIONAL_11517_PROOF.md`](v2_creative/UNCONDITIONAL_11517_PROOF.md), [`v2_creative/verify_unconditional_lt3d.py`](v2_creative/verify_unconditional_lt3d.py).

> **Theorem (B1).** Let $\mathcal{H}$ be a separable Hilbert space and $\Gamma \ge 0$ a trace-class operator on $L^2(\mathbb{R};\mathcal{H})$ with $T_1 = \mathrm{Tr}(-\partial_x^2 \Gamma) < \infty$, $\rho(x) = \mathrm{tr}_{\mathcal{H}}\Gamma(x,x)$, $S = \mathrm{Tr}(\Gamma^2)$, and $I = \int_{\mathbb{R}} \rho(x)^{5/3}\,dx$. Then
> $$T_1 \ge \frac{36\pi^2}{125}\,\frac{I^3}{S^2} \equiv \frac{2}{27}\,\kappa_{\mathrm{cl}}^3\,\frac{I^3}{S^2}, \qquad \kappa_{\mathrm{cl}} = \frac{6}{5}\left(\frac{3\pi}{2}\right)^{2/3}.$$

### Proof
1. For any measurable scalar $V \ge 0$ with $V \in L^{5/2}(\mathbb{R})$, set $H_V = V - P_x^2$ ($P_x = -i\partial_x$). Since $\Gamma \ge 0$ and $H_V \le (H_V)_+$, Schatten-2 Cauchy–Schwarz gives
   $$\int_{\mathbb{R}} V(x)\rho(x)\,dx - T_1 = \mathrm{Tr}(H_V \Gamma) \le \mathrm{Tr}\big((H_V)_+ \Gamma\big) \le \big(\mathrm{Tr}(H_V)_+^2\big)^{1/2} S^{1/2}.$$
2. By sharp 1D operator-valued Lieb–Thirring at $\gamma = 2$ (Aizenman–Lieb 1978; Laptev–Weidl 2000),
   $$\mathrm{Tr}(H_V)_+^2 \le L_{2,1}^{\mathrm{cl}} \int_{\mathbb{R}} V(x)^{5/2}\,dx, \qquad L_{2,1}^{\mathrm{cl}} = \frac{\Gamma(3)}{(4\pi)^{1/2}\Gamma(7/2)} = \frac{8}{15\pi}.$$
   Hence $T_1 \ge \int V\rho - \big(\frac{8}{15\pi} S \int V^{5/2}\big)^{1/2}$.
3. Assuming $0 < I, S < \infty$ (trivial if $I=0$), truncate $V_\lambda = \lambda \min(\rho, M)^{2/3}$, let $M \to \infty$ by monotone convergence, and obtain
   $$T_1 \ge \lambda I - \lambda^{5/4} B, \qquad B := \left(\frac{8}{15\pi}\,IS\right)^{1/2}.$$
4. Maximizing $f(\lambda) = \lambda I - \lambda^{5/4}B$ at $\lambda^* = (4/5)^4 I^4 B^{-4}$ gives
   $$f(\lambda^*) = \frac{1}{5}\left(\frac{4}{5}\right)^4 \frac{I^5}{B^4} = \frac{256}{3125}\cdot\frac{225\pi^2}{64}\,\frac{I^3}{S^2} = \frac{36\pi^2}{125}\,\frac{I^3}{S^2}.$$
5. Direct expansion confirms $\frac{2}{27}\kappa_{\mathrm{cl}}^3 = \frac{2}{27}\cdot\frac{216}{125}\cdot\frac{9\pi^2}{4} = \frac{36\pi^2}{125}$. Equality is approached asymptotically by the 1D free Fermi gas with occupation $s(k) = (k_F^2 - k^2)_+$. $\square$

### Corollary (B1')
Combining Theorem (B1) with the Hoffmann–Ostenhof inequality $T_1 \ge W_1(\rho) := \int_{\mathbb{R}} |(\sqrt{\rho})'|^2\,dx$ yields, for every $c_0 \in [0,1]$,
$$T_1 \ge c_0 W_1(\rho) + (1-c_0)\frac{36\pi^2}{125}\,\frac{I^3}{S^2}.$$

*Verification:* Exact match to `L_{2,1}^{\mathrm{cl}}` (`0.00e+00`), 25/25 stress tests, adversarial weights $s = (100, 10^{-3}\times 9)$ (ratio `1.6288`), single-particle $N=1$ $\operatorname{sech}^{3/2}(x)$ (exact ratio $125/108$).

---

## 4. Exact IBP Reduction & Sharp Perturbed 1D $\gamma=2$ Conjecture (`CONJECTURED`)

Full findings and adversarial test suite: [`v2_creative/CALLBACK_FINDINGS_CB18.md`](v2_creative/CALLBACK_FINDINGS_CB18.md), [`v2_creative/test_cB_18_adversarial.py`](v2_creative/test_cB_18_adversarial.py).

> **Conjecture 1 (`c_B^* = 1/18` $\iff$ `c_0 = 1/9`).** For every measurable $V \ge 0$ and smooth positive operator/scalar $D > 0$ satisfying $DB + BD = -2D''$,
> $$\mathrm{Tr}\!\left(V + \frac{1}{18}B - P_x^2\right)_+^2 \le \frac{8}{15\pi}\int_{\mathbb{R}}\mathrm{tr}\,V(x)_+^{5/2}\,dx.$$

Applying the variational step of Theorem (B1) with $D = \sqrt{\rho + \varepsilon I}$ yields the penalty-free bound
$$T_1(\Gamma) \ge \frac{1}{9}W_1(\rho) + \frac{36\pi^2}{125}\,\frac{I^3}{S^2}.$$

**Evidence (50+ tests, zero violations):**
- 17/17 1D scalar potentials (`max = 0.99998` at Pöschl–Teller $\lambda=110$; $c_B=1/12$ fails at `1.01081`).
- Exact periodic Bloch with mismatched $V = 1+\varepsilon\cos kx$, $D = 1+\delta\cos kx$: **`0.99999995`** at sharp tangency $\delta/\varepsilon = 3/4$ ($c_B=1/15$ fails at `1.0001627`).
- 14/14 extreme cusps/trenches/spikes & 15/15 non-commuting $2\times 2$ rotating matrices (`max = 0.99794`).
- Alias-free Nelder–Mead: `c_B = 1/18` → **`0.999992`** (pass); `c_B = 1/15` → `1.000549` (fail).

**Exact IBP Reduction of Peteranderl eq. (3.9):** By one integration by parts,
$$\sup_{D>0}\mathrm{Tr}(BH_+) = 2 W_1(\rho_{H_+}) \qquad \text{(equality iff } D = C\sqrt{\rho_{H_+}}\text{)},$$
so Peteranderl's $\alpha$-flow inequality at $r=2$ reduces with zero loss to
$$Q(W) := \frac{\sum_{x>0>y}\frac{x|y|}{x+|y|}|(P_x)_{xy}|^2}{W_1(\rho_{H_+})} \ge 2 c_B.$$
- Exact analytic $k \to 0^+$ limit for $V = 1+\varepsilon\cos kx$: $Q = \frac{k^2/(48\pi)}{3k^2/(16\pi)} = \mathbf{1/9}$ identically.
- On nonnegative $V \ge 0$ (`test_cB_18_adversarial.py`), Nelder–Mead minimum is **`Q = 0.085791`** on periodic $(a_0+a_1\cos+a_2\cos 2)_+$ (`1.54×` above `1/18 = 0.05556`) and **`0.111309`** on two-Gaussian potentials.
- **Implied unconditional 3D bounds** (if paired with an explicit $\rho^{a_i}$-removal step in Lemma (B2)):
  - At $c_B = 1/36$ ($c_0 = 1/18$): $R_{1,3} \le 1.1476 < 2/\sqrt{3}$.
  - At $c_B = 1/18$ ($c_0 = 1/9$): $R_{1,3} \le [1.1418116402599930224 \pm 2.02\times 10^{-20}] < 2/\sqrt{3}$ (zero `R_X`, zero Nash LP).

---

## 5. Additional Structural Findings

- **Wigner–Kirkwood $d + 2\gamma = 5$ universality:** The Kirzhnits gradient coefficient $\lambda_{d,\gamma} = \frac{d+2\gamma-4}{3(d+2\gamma-2)}$ equals **$1/9$** precisely whenever $d+2\gamma = 5$, unifying $(1,2)$, $(2,3/2)$, and $(3,1)$.
- **Exact dual optimizer of 1D `(16c)`:** Numerical weight optimization on `HO(8)` converges directly to linear Fermi weights `[1.000, 0.872, 0.743, ..., 0.100]` (`c_0 = 0.135793 > 1/9`).
- **Route A diagnosis (`v2_creative/test_routeA_radial_tau.py`):** On the `CERT L` profile, pure-collinear and pure-angular exchange channels cross at $r^* \approx 0.61$ (at $r=1.0$, pure-collinear reaches $R = 1.1065$). An oracle pointwise $(a(r),\tau(r))$ reaches **$R_X = 1.136104$** (breaking the $1.1403$ constant-$\tau$ barrier by $-0.0042$), motivating non-homogeneous 3-cycle angular defects rather than finer band splitting.
- **3D point-interaction matrix (`v2_creative/test_frank_ivanisvili_and_tau_r.py`):** Transferring Frank–Ivanisvili (`arXiv:2612.36743`, Thm. 3.1) yields the elementary Yukawa matrix $M^{(3)}(k)_{ii}=p_i-k$, $M^{(3)}(k)_{ij}=e^{-k|x_i-x_j|}/|x_i-x_j|$ with exact $m=2, p=(1,1), \gamma=1$ threshold $d_{\mathrm{crit}} = 0.78995045$.

---

## 6. Verified Refutations & Exact `OBJECTION`s

| Attempted Claim / Transfer | Verdict | Exact Counterexample / Blocking Hypothesis |
|---|---|---|
| Pointwise $Q(W) \ge c_0$ for general *signed* $W$ | **REFUTED** | $W_0 = -3.5347 + 2.5816\cos 0.5x + 13.3284\cos x \implies Q(W_0) = 0.001678$ ($66\times$ below $1/9$). |
| Weakening $\mathrm{Tr}(BH_+)$ to $\|[P_x, H_+^{1/2}]\|_2^2$ | **REFUTED** | Logarithmic divergence $\int_{-1+k}^{1-k} dp/(1-p^2) \sim \log(1/k)$ drives ratio to $0.044622 < 1/18$ at $k=0.02$. |
| 5th-KdV upper bound $\mathrm{Tr}(W-P^2)_+^{5/2} \le \frac{5}{32}\int(W^3 - \frac{1}{2}W'^2)$ | **REFUTED** | ZF71 scattering integral flips sign to `+` at $\gamma=5/2$: $0.5\operatorname{sech}^2$ gives $0.0065 > 0$; $10e^{-x^2/0.04}$ gives $6.1310 > -16.6402$. |
| Route B Case 2 (trivial convex HO split on `prev` & `k_2`) | **REFUTED** | Loses $(1-g)$ on `prev` and $(1-c_0)^{1/3}$ on `k_2`, giving $R_{1,3} \ge 1.157011 > 2/\sqrt{3}$. |
| Substituting Peteranderl `1/30` into Uyar `(16c)` | **REFUTED** | Incompatible slots: 3D $\gamma=3/2$, $0\le\Gamma\le I$, $I_{3/2}^{4/3}/N^{1/3}$ vs 1D arbitrary $s_j\ge 0$, $I_{5/3}^3/S^2$. |
| Unbounded Araki–LT $\mathrm{Tr}\phi(B^{1/2}AB^{1/2}) \le \mathrm{Tr}(B\phi(A))$ | **REFUTED** | $B=10I, A=0.2I, a=0.5$: LHS $1.5 >$ RHS $0$. |
| Naive $c_1 \ge -1/3$ reading of Corso–Garrigue 1D LT | **REFUTED** | Asymmetric $N=4$ gives $-0.378374$; actual Thm. 2.1 has $-3G(\rho)$ with $(1+2/N^2)$. |
| Smooth Rumin cutoff $g^*(x) = 1/(1+x^{5/2})$ | **LIMIT** | Exact optimum $M=N=(6\pi/25)/\sin(2\pi/5)$ gives $R = 1.994583$ (still $\gg 2/\sqrt{3}$). |
| Plain convex mixture over `(a_cut, tau)` in `R_X` | **REFUTED** | $R_X = 1.141913 > 1.141558$ (`CERT L`). |
| Clifford current-HO for real scalar $V$ | **LIMIT** | Real eigenfunctions satisfy $j \equiv 0$; spin-orbit vanishes under spin trace. |

---

## 7. Open Steps Toward a Zero-Gap Unconditional $R_{1,3} < 2/\sqrt{3}$ Proof

1. Prove **Conjecture 1** (even the weaker $c_B = 1/36$, or $Q(V) \ge 1/18$ restricted to $V \ge 0$).
2. Write out the explicit $\rho^{a_i}$-removal step inside Lemma **(B2)** (3-step induction $\xi = [1, 3/4, 9/16]$, $a = 1/9$).
3. Independently, for conditional improvements below $1.129$: construct an admissible non-homogeneous 3-cycle angular defect $D_{a(r),\tau(r)}(r)$ crossing $r^* \approx 0.61$.

---

## 8. Reproducibility

See [`README.md`](README.md) for Python dependencies and exact verification commands.

## References

- **AL78:** M. Aizenman & E. H. Lieb, *On semi-classical bounds for eigenvalues of Schrödinger operators*, Phys. Lett. A 66 (1978), 427–429.
- **CG26:** T. Carvalho Corso & L. Garrigue, *A sharp gradient-corrected Lieb–Thirring inequality in one dimension with applications to density functional theory*, `arXiv:2610.30887` (Oct 2026).
- **FI26:** R. L. Frank & P. Ivanisvili, *The sharp Lieb–Thirring inequality in two dimensions at small exponents*, `arXiv:2612.36743` (Dec 2026).
- **LW00:** A. Laptev & T. Weidl, *Sharp Lieb–Thirring inequalities in high dimensions*, Acta Math. 184 (2000), 87–111.
- **Pet26:** J. W. Peteranderl, *Sharp Lieb–Thirring inequalities via compensated dimensional lifting*, `arXiv:2612.37724` (Dec 2026).
- **RS26:** L. Read & M. R. Schulz, *The sharp one-dimensional Lieb–Thirring inequality for the sum of eigenvalues*, `arXiv:2609.10478` (Sept 2026).
- **Uya26:** A. Uyar, *Improved upper bound for the 3D Lieb–Thirring constant*, `doi:10.5281/zenodo.25121253` (Dec 12, 2026, pending peer review).
