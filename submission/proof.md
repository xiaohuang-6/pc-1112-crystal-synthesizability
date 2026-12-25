# PC-1112: Exact Forensic Audit, Numerical Repairs, and Analytical Kinetic–Thermodynamic Selection Criteria for Competing Crystal Phases

**Problem:** [PC-001112 · Structure-based criteria for the synthesizability of predicted crystal phases](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1112)  
**Claim:** `partial result` (no official checking program for this problem)  
**Lineage disclosure (`fam32`):** The archived C++ driver `solve.cpp` (SHA-256 `36eb8dcf4cf598f24c8f5defed036150d2ce524ed77fac2f024b1d25c5f6954f`) dispatches `pc == 1116 -> tube()`, `pc == 90017 -> fatigue()`, `pc == 2637 -> packing()`, and `pc == 915 / 1438 / else -> cluster()`. Thus **PC-1112 executes `cluster()`'s `else` branch** (a 1D detailed-balance birth–death nucleation chain for 40 competing synthetic phases per replica), *not* `packing()` (which belongs to PC-2637).

---

## 1. Exact Analytical Theorems for Competing-Phase Nucleation Selection

Consider $M$ competing crystal phases $k = 1, \dots, M$ forming from a common parent phase at fixed $(T, P)$ with dimensionless free-energy profile (in units of $k_B T$, matching `cluster()`):
$$v_k(i) = \gamma_k i^{2/3} + \kappa_k i^{1/3} - \Delta\mu_k i, \qquad i \in \{0, 1, 2, \dots\}, \quad v_k(0) = 0,$$
where $\Delta\mu_k = \Delta\mu_0 - \Delta E_k > 0$ is the bulk driving force ($\Delta E_k \ge 0$ is energy above the convex hull), $\gamma_k > 0$ is the structure-dependent interfacial cost, $\kappa_k$ is the curvature/Tolman parameter, and $D_k > 0$ is the structure-dependent attachment mobility.

### Theorem 1 (Closed-Form Barrier, Kramers/Zeldovich Prefactor, and Ostwald–Turnbull Inversion Bound)

Let $x = i^{1/3}$ and define the reduced discriminant $\Delta_k \equiv \gamma_k^2 + 3\Delta\mu_k \kappa_k$.

1. **Regime classification.** For $\Delta\mu_k > 0$ and $\gamma_k > 0$:
   - If $\Delta_k < 0$, then $v_k'(x) = -3\Delta\mu_k x^2 + 2\gamma_k x + \kappa_k < 0$ for all $x > 0$ (`neg_disc`, strictly barrierless / spinodal).
   - If $\Delta_k \ge 0$, the unique local maximum occurs at $x_k^* = \frac{\gamma_k + \sqrt{\Delta_k}}{3\Delta\mu_k}$, $i_k^* = (x_k^*)^3$. If $i_k^* < 1$, the system is sub-monomer spinodal (`sub1`). If $i_k^* > n_0$, any finite absorbing wall at $n_0$ stops before the barrier peak (`gt800`).

2. **Exact barrier height and Zeldovich prefactor.** Using $3\Delta\mu_k (x_k^*)^2 = 2\gamma_k x_k^* + \kappa_k$:
   $$W_k^* = v_k(i_k^*) = \frac{1}{3}\gamma_k (x_k^*)^2 + \frac{2}{3}\kappa_k x_k^*,$$
   $$v_k''(i_k^*) = -\frac{2}{9(x_k^*)^5}(\gamma_k x_k^* + \kappa_k) = -\frac{2\sqrt{\Delta_k}}{9(x_k^*)^4} < 0.$$
   Hence the Zeldovich width is $w_{Z,k} = \sqrt{2/|v_k''(i_k^*)|} = 3(x_k^*)^2 / \Delta_k^{1/4}$, the Zeldovich factor is $Z_k = \Delta_k^{1/4} / (3\sqrt{\pi}(x_k^*)^2)$, and for Becker–Döring attachment $k_{i}^+ = D_k i^{2/3}$, the continuum Kramers/Zeldovich steady-state rate is:
   $$J_{\text{CNT},k} = A_k e^{-W_k^*}, \qquad A_k = D_k (x_k^*)^2 Z_k = \frac{D_k \Delta_k^{1/4}}{3\sqrt{\pi}}.$$
   At $\kappa_k = 0$, $A_k = \frac{D_k\sqrt{\gamma_k}}{3\sqrt{\pi}}$ is independent of $\Delta\mu_k$, and $W_k^* = \frac{4\gamma_k^3}{27\Delta\mu_k^2}$.

3. **Zero-parameter Nucleation Selectivity Index and exact inversion condition.** Define
   $$\mathcal{I}_k^{\text{CNT}} \equiv W_k^* - \ln A_k = -\ln J_{\text{CNT},k}.$$
   In the barrier-controlled regime ($i_k^* \gg 1$), a metastable phase $k$ ($\Delta E_k > 0$) has higher steady-state nucleation rate than the hull ground state $0$ ($\Delta E_0 = 0$) if and only if $\mathcal{I}_k^{\text{CNT}} < \mathcal{I}_0^{\text{CNT}}$. At $\kappa_k = \kappa_0 = 0$, solving $W_k^* - W_0^* < \ln(A_k / A_0)$ gives the exact closed-form energy-above-hull inversion bound:
   $$\Delta E_k < \Delta E_k^{\text{inv}} \equiv \Delta\mu_0 \left\{1 - \left(\frac{\gamma_k}{\gamma_0}\right)^{3/2}\left[1 + \frac{1}{W_0^*}\ln\!\left(\frac{D_0}{D_k}\sqrt{\frac{\gamma_0}{\gamma_k}}\right)\right]^{-1/2}\right\},$$
   which reduces as $W_0^* \to \infty$ to the parameter-free **Turnbull–Ostwald ratio** criterion:
   $$\mathcal{I}_k^{\text{TO}} \equiv \frac{\gamma_k^{3/2}}{\Delta\mu_k} < \frac{\gamma_0^{3/2}}{\Delta\mu_0} \iff \frac{\Delta E_k}{\Delta\mu_0} < 1 - \left(\frac{\gamma_k}{\gamma_0}\right)^{3/2}.$$

4. **Envelope theorem and 3:2 interfacial-to-driving elasticity.** By the envelope theorem on $W^*(\gamma, \kappa, \Delta\mu) = \max_{x>0} [\gamma x^2 + \kappa x - \Delta\mu x^3]$:
   $$\frac{\partial W^*}{\partial \gamma} = (x^*)^2, \qquad \frac{\partial W^*}{\partial \kappa} = x^*, \qquad \frac{\partial W^*}{\partial (\Delta\mu)} = -(x^*)^3.$$
   In particular, at $\kappa = 0$:
   $$\frac{\partial \ln W^*}{\partial \ln \gamma} = 3, \qquad \frac{\partial \ln W^*}{\partial \ln \Delta\mu} = -2.$$
   Thus a given fractional reduction in structure-controlled interfacial energy $\gamma_k$ lowers the barrier 50% more strongly than the same fractional increase in bulk driving force $\Delta\mu_k$, quantitatively explaining why thermodynamic hull ranking fails whenever $\gamma_k$ varies across competing polymorphs.

*(Verified numerically in `submission/summary.json` `analytic_checks.elasticity_and_envelope`: $\partial \ln W^*/\partial \ln \gamma = 2.99999999998$, $\partial \ln W^*/\partial \ln \Delta\mu = -2.00000000006$, $\partial W^*/\partial \kappa = 6.73267967599$ vs exact $x^* = 6.73267967573$, $\partial W^*/\partial \gamma = 45.3289756166$ vs $45.3289756160$, and $\partial W^*/\partial (\Delta\mu) = -305.185472875$ vs $-305.185472851$.)*

### Theorem 2 (Double-Barrier Nucleation–Persistence Window)

In a synthesis protocol with finite observation/hold window corresponding to minimum nucleation rate $J_{\min}$ and maximum tolerable solid–solid decay rate $J_{\text{decay}}$ toward the hull ground state $0$, a metastable phase $k$ ($\Delta E_k > 0$) is both kinetically accessible and isolable only inside the double inequality:
$$\mathcal{I}_k \le \ln(1/J_{\min}) \quad \text{(nucleation)} \qquad \text{AND} \qquad \mathcal{I}_{k \to 0} \ge \ln(1/J_{\text{decay}}) \quad \text{(persistence)},$$
where $\mathcal{I}_{k \to 0}$ uses the smaller solid–solid driving force $\Delta E_k = \mu_k - \mu_0$ and solid–solid mobility $D_{k \to 0} \ll D_k$. Low-$E_{\text{hull}}$ phases fail the left inequality when interfacial/mobility barriers suppress nucleation, whereas high-$E_{\text{hull}}$ phases fail the right inequality unless the solid–solid barrier remains large.

### Exact Discrete-to-Continuum Steady-State Rate

For the continuous-time birth–death chain with reflecting origin, detailed balance $\pi_i k_i^+ = \pi_{i+1} k_{i+1}^-$ ($\pi_i \propto e^{-v_i}$), and absorbing state $n$:
$$\tau_{0 \to n} = \sum_{i=0}^{n-1} \frac{e^{v_i}}{k_i^+} \sum_{j=0}^{i} e^{-v_j}, \qquad J_{\text{SS}}^{-1} = \sum_{i=0}^{n-1} \frac{e^{v_i}}{k_i^+}.$$
When $i^* \gg 1$ and $n \gg i^* + w_Z$, Laplace evaluation around $i^*$ yields $J_{\text{SS}} \to J_{\text{CNT}}$ as $O(1/i^*)$. Verified across $\gamma_k \in \{1.0, 1.5, 2.0, 2.5, 3.0, 4.0\}$ at $\Delta\mu = 0.15, \kappa = 0, D = 1$:

| $\gamma_k$ | $i^*$ | $W^*$ | $\ln J_{\text{SS}}$ | $\ln J_{\text{CNT}}$ | $\ln J_{\text{SS}} - \ln J_{\text{CNT}}$ |
|---:|---:|---:|---:|---:|---:|
| 1.0 | 87.79 | 6.5844 | $-8.27020$ | $-8.25534$ | $-1.486 \times 10^{-2}$ |
| 1.5 | 296.30 | 22.2222 | $-23.69461$ | $-23.69047$ | $-4.143 \times 10^{-3}$ |
| 2.0 | 702.33 | 52.6749 | $-54.00101$ | $-53.99930$ | $-1.712 \times 10^{-3}$ |
| 2.5 | 1371.74 | 102.8807 | $-104.09436$ | $-104.09349$ | $-8.703 \times 10^{-4}$ |
| 3.0 | 2370.37 | 177.7778 | $-178.89995$ | $-178.89945$ | $-5.021 \times 10^{-4}$ |
| 4.0 | 5618.66 | 421.3992 | $-422.37722$ | $-422.37701$ | $-2.113 \times 10^{-4}$ |

---

## 2. Line-by-Line Forensic Audit & Repairs of `PC-1112` (`solve.cpp` `cluster()` else branch)

All 4 shards (`results_0..3.json`, $4 \times 256 = 1{,}024$ replicas, $40{,}960$ candidate phases, $\gamma_0 \in \{0.70, 0.95, 1.20, 1.45\}$) were replayed exactly from seed `1112000000000 + sh*1000000 + i`. Maximum discrepancies against archived JSONs match `std::setprecision(9)` rounding (`max_abs_dg = 5.000e-10`, `max_abs_dist = 5.000e-10`, `max_abs_bend = 4.998e-10`, `max_rel_J = 4.967e-09`, `max_abs_dom_frac = 4.998e-10`, `lowest_mismatch = 0`, `fastest_mismatch = 0`). Linear-space vs log-sum-exp agrees to `1.71e-13` across all 40,960 candidates at $n = 800$.

Five bugs/hazards were identified and fixed in `src/solve_fixed.cpp` (compiled cleanly with `-O3 -std=c++17 -Wall -Wextra -Werror -fopenmp`):

1. **Subcritical absorbing-wall truncation ($i^* > n = 800$).** Across the archive, **459 / 40,960 (1.12%)** candidates have $i^* > 800$ (up to **$i^* = 5{,}951.75$**), distributed as `[0, 19, 115, 325]` across shards 0–3 (`3.17%` of shard 3). At $\gamma_0 = 2.00$ and $3.00$, truncation hits `10.20%` and `30.54%`. Stopping at $n = 800$ produces up to **116.56 nats** (`50.6` decades) error in both $\ln J_{\text{SS}}$ and $\ln \tau_{0 \to n}$. *Fix:* adaptive cutoff $n_{\text{adapt}} = \max(n_0, \min(10^5, \lceil i^* + 8 w_Z + 16 \rceil))$, with `count_n_adapt_capped = 0` across all 40,960 archived candidates. (Note: `mfpt800_to_adapt` flips `0/1024` `fastest` winners because barrierless phases dominate the top rank; the fix corrects the severe slow-tail rate errors.)
2. **Barrierless / spinodal saturation (`49.51%` of original winners).** Across the archive, **3,152 / 40,960 (7.70%)** candidates lack a classical barrier (`2,806` `sub1`, `346` `neg_disc`; `1,148` have $v(1) < 0$). Among the original 1,024 `fastest` winners, **507 (49.51%)** are barrierless (`419` `sub1`, `88` `neg_disc`). Because $\tau_{0 \to 800}^{-1}$ saturates at the deterministic growth-drift time ($\approx 3 n^{1/3} / (D(1 - e^{-\Delta\mu}))$), every shard caps at $J_{\max} \in [0.01607, 0.01734]$, whereas steady-state `max(J_SS)` spans `[0.3398, 0.5485]`. *Fix:* explicit regime classification plus exact steady-state $J_{\text{SS}}$ (`64/1024` winners change from $\tau_{0\to 800}^{-1}$ to $J_{\text{SS}}$; subcritical local minimum check finds `max i_minus = 0.2293 < 1`, zero unphysical wells in this archive).
3. **Linear-space `exp(±v)` overflow hazard.** In the archive, $v(800) \in [-489.77, +122.99]$ (`exp(-v)` reaches $\sim 5 \times 10^{212}$). At `n = 2000, cost = 0.7, bend = 0, dg = 0.6` ($v(2000) = -1088.88$), original `solve.cpp` returns **`NaN`** (IEEE-754 `inf * 0`), while `solve_fixed.cpp` returns exact finite $\ln \tau = 4.47712062875$, $\ln J_{\text{SS}} = -1.07374238388$. *Fix:* exact log-sum-exp accumulation everywhere.
4. **Transition-rate kernel & surface-area sensitivity.** Relative to fixed-cutoff Becker–Döring $J_{\text{SS}}$ with $k_i^+ = D(i+1)^{2/3}$, using physical area $D\max(1, i)^{2/3}$ (`bd_i`) flips **`19/1024`** winners, symmetric Kramers $D(i+1)^{2/3} e^{-\Delta v_i/2}$ flips **`14/1024`**, and Metropolis $D(i+1)^{2/3}\min(1, e^{-\Delta v_i})$ flips **`10/1024`**. *Fix:* explicit kernel switch in `solve_fixed.cpp`.
5. **Wrapper & precision bugs.** Line 28 checks `":nan"` and `":inf"` but omits `":-inf"`; `emin = 0` assumes $\Delta\mu > 0$ (fixed to $-\infty$); unused `rate` vectors (lines 110, 123); `setprecision(9)` truncation (fixed to `setprecision(17)`).

---

## 3. Blind Zero-Parameter Benchmark Across Coupling and Barrier Regimes

None of the selection rules ($\Delta E_{\text{hull}}$, $d$, $\mathcal{I}^{\text{TO}}$, $\mathcal{I}^{\text{CNT}}$) uses any fitted parameters. True rank is the exact adaptive steady-state flux $J_{\text{SS}}$ (with `n_adapt`).

### A. Entering the Classical Nucleation Regime ($\gamma_0$ Sweep, 256 Replicas Each, $\alpha=3, \beta=1, \rho=0$)

| $\gamma_0$ | Winner barrierless | Trunc $>800$ | Top-1 $\Delta E_{\text{hull}}$ | Top-1 $d$ | Top-1 $\mathcal{I}^{\text{TO}}$ | Top-1 $\mathcal{I}^{\text{CNT}}$ | Barrier Top-1 $\mathcal{I}^{\text{TO}} / \mathcal{I}^{\text{CNT}}$ | Spearman $\Delta E_{\text{hull}} / \mathcal{I}^{\text{CNT}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.70 | 76.95% | 0.00% | 7.03% | 36.33% | 85.16% | 65.23% | 75.00% / 80.08% | 0.3510 / 0.9894 |
| 0.95 | 60.55% | 0.27% | 7.81% | 46.88% | 87.89% | 76.56% | 75.00% / 80.86% | 0.3993 / 0.9948 |
| 1.20 | 34.38% | 1.04% | 7.81% | 40.23% | 88.28% | 86.72% | 82.03% / 85.16% | 0.4466 / 0.9986 |
| 1.45 | 14.06% | 3.32% | 8.98% | 39.84% | 93.36% | 92.58% | 92.58% / 93.36% | 0.4804 / 0.9995 |
| 2.00 | 0.00% | 10.20% | 11.72% | 34.77% | 95.70% | 96.88% | 95.70% / 96.88% | 0.4980 / 0.9999 |
| 3.00 | 0.00% | 30.54% | 11.72% | 32.42% | 98.44% | **99.61%** | 98.44% / **99.61%** | 0.5183 / **1.0000** |

*Honest note:* At $\gamma_0 \le 1.20$, $\mathcal{I}^{\text{CNT}}$ trails $\mathcal{I}^{\text{TO}}$ on overall top-1 solely because applying the continuum saddle $x^* < 1$ inside the sub-monomer spinodal region underestimates the discrete barrier; on barrier-only candidates (`i* >= 1`) and on Spearman $\rho$ across every row, $\mathcal{I}^{\text{CNT}}$ strictly outperforms $\mathcal{I}^{\text{TO}}$.

### B. Structural–Thermodynamic Coupling Controls (512 Replicas Each; Archive = 1,024)

| Regime | Inv. rate | Top-1 $\Delta E_{\text{hull}}$ | Top-1 $d$ | Top-1 $\mathcal{I}^{\text{TO}}$ | Top-1 $\mathcal{I}^{\text{CNT}}$ | Winner AUROC $\Delta E_{\text{hull}} / \mathcal{I}^{\text{CNT}}$ | Spearman $\Delta E_{\text{hull}} / \mathcal{I}^{\text{CNT}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `archive_uncorrelated` | 91.80% | 8.20% | 42.38% | 89.75% | 79.59% | 0.8052 / 0.9895 | 0.4237 / 0.9953 |
| `uncorrelated_g1.2` | 91.60% | 8.40% | 45.70% | 91.41% | 83.79% | 0.8054 / 0.9921 | 0.4460 / 0.9984 |
| `ostwald_anti_g1.2` ($\rho=+0.8$) | 99.80% | 0.20% | 16.60% | 79.30% | 83.79% | **0.4128** / 0.9939 | **$-0.3607$** / 0.9987 |
| `thermo_aligned_g1.2` ($\rho=-0.8$) | 56.64% | 43.36% | 80.66% | 94.73% | 85.74% | 0.9609 / 0.9882 | 0.8904 / 0.9985 |
| `mobility_dom_g1.2` ($\alpha=6,\beta=0.25$) | 91.80% | 8.20% | 41.41% | 51.95% | **78.13%** | 0.7871 / 0.9902 | 0.3405 / 0.9936 |
| `barrier_dom_g2.0` ($\alpha=0.5,\beta=1.5$) | 91.02% | 8.98% | 38.48% | 98.44% | **99.41%** | 0.8227 / 0.9998 | 0.4451 / 1.0000 |
| `barrier_dom_ostwald_g2.0` ($\rho=+0.8$) | **100.0%** | **0.00%** | 18.16% | 97.46% | **99.80%** | **0.3942** / **0.9999** | **$-0.3645$** / **1.0000** |

In the Ostwald-step regime (stable phases require larger structural reconstruction), energy above the hull drops **below random guessing** (`AUROC = 0.394–0.413`, `top-1 = 0.0–0.2%`), while $\mathcal{I}^{\text{CNT}}$ reaches `AUROC = 0.994–0.9999` and `top-1 = 99.8%` in the barrier-dominated regime. Conversely, in `mobility_dom_g1.2`, omitting mobility causes $\mathcal{I}^{\text{TO}}$ to drop from `78.1%` to `52.0%` top-1 (Spearman `0.739` vs `0.994`), demonstrating that *both* the interfacial nucleation barrier and structural attachment mobility are required.

### C. Double-Barrier Persistence Window on the Archive (`Theorem 2`)

With illustrative thresholds $\ln J_{\min} = -10$, $\ln J_{\text{decay},\max} = -20$, $\gamma_{\text{ss}} = 0.9$, $D_{\text{ss}} = e^{-5}$:
- Total phases: `40,960`; accessible: `31,824`; persistent: `14,533`; **both accessible and persistent: `12,520`**.
- Metastable phases isolated inside the window: `11,555`, of which **`4,965` (43.0%)** lie above $\Delta E_{\text{hull}} = 0.05$ (up to `0.0902`).
- Low-hull phases ($\Delta E_{\text{hull}} \le 0.05$): `8,542`, of which **`987` (11.6%)** fail the kinetic accessibility condition.

---

## 4. Honest Limitations & What Remains Open

This is strictly a **partial result**. The archived PC-1112 model is a synthetic 1D dimensionless Becker–Döring chain where interfacial energy $\gamma_k$ and mobility $D_k$ are parametrized by an abstract scalar structural distance $d_k$. Consequently:
- Theorems 1–2 establish exact analytical selection rules, the `3:2` interfacial-to-driving elasticity, the exact Turnbull–Ostwald inversion bound, and the double-barrier persistence window *given* $(\Delta\mu_k, \gamma_k, \kappa_k, D_k)$.
- They do **not** construct or calibrate a first-principles map from atomic crystal coordinates + synthesis conditions $(T, P, \text{precursors})$ to $(\gamma_k, \kappa_k, D_k)$.
- Blind experimental validation on real inorganic/organic polymorph benchmarks (e.g., DFT/MLIP hulls paired with ICSD/CCDC synthesis outcomes and heterogeneous/defect nucleation pathways) remains open.
