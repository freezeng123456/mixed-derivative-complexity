# `v7_experiments` Benchmark Report — True Mixed-Derivative Query Complexity

**Date**: 2026-12-16  
**Repository**: `mixed-derivative-complexity` (`v7_experiments/`, zero modifications to frozen `v2`–`v6`, `Saddle/`, or `Fiber/`)  
**Reproducibility Command**:  
```bash
cd v7_experiments && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmark.py
```  
**Runtime**: `181.38s` (Run 6, single-threaded BLAS, pure Python `Fraction` + `numpy`, zero SciPy/SymPy dependency)  
**Certification Gates**: `G1 = PASS`, `G2 = PASS`, `G3 = PASS`, `G4 = PASS`  
**Independent Audits**: Passed Run 5 Red-Team Audit (`PASS`) and closed all Run 6 Forensic Audit Must-Fix items (`solve_H` dynamic bracketing + `actual_total_peak_frac` assertion, `B2` heap `continue` & init budget cap, `v7_solver` probe index alignment & macroscopic curvature formula).

---

## 1. Anti-Drift & Experimental Design

This suite evaluates the **true multivariate mixed-derivative problem**
$$D_N = \left.\partial^N g(c + P(z))\right|_{z=0} = \sum_{s \in \mathcal{S}_N} W_N(s)\, G_s, \quad G_s = g^{(s)}(c) > 0,$$
under the discrete one-sided log-curvature promise $s\,(\exp(\Delta^2 \log G_s) - 1) \le C$, retiring the drifted 1D log-sum-exp quadrature proxy of `v5.1`/`v6.1`.

- **Strict Same-Oracle Protocol (`CountingOracle`)**: All 6 baselines (`B0`–`B5`) and the candidate solver (`B6: v7_general`) access $G_s$ exclusively through `query_log_G(s)` / `query_log_term(s)`. `_C_true`, peak locations, and generator closures are private and never exposed.
- **Zero Hardcoding**: `compute_C_star(poly)` dynamically computes $C_*(V, w) = \inf_{\xi>0} (\sum a_i) \min_{Vh=0, 1^\top h=1} \sum h_i^2 / a_i$ for arbitrary positive polynomials $P(z)$ (`d` variables, `r` monomials, arbitrary progression strides).
- **Fair Baseline Suite**:
  - `B0_exact`: Full Faà di Bruno enumeration ($\Theta(L)$ ceiling & ground truth).
  - `B1_fixed_grid`: Non-adaptive equispaced grid + log-linear sum (also evaluated at `B6`'s exact iso-budget `B1_iso`).
  - `B2_adaptive_quad`: Strong deterministic max-heap adaptive quadratic/Simpson quadrature with budget-scaled initial grid `n_init = min(max(17, budget // 3), max(5, budget - 2), 65)` (evaluated unconstrained and at `B6`'s exact iso-budget `B2_iso`).
  - `B3_log_concave`: Optimal $O(\log L)$ deterministic golden-section + outward dyadic panels (assumes $C \le C_*$).
  - `B4_stratified_mc`: Stratified uniform Horvitz-Thompson Monte Carlo over all feasible orders (100% distinct-query utilization, evaluated at `B6`'s exact iso-budget `B4_iso`).
  - `B5_v3_scalar`: Adapter to frozen `v3_experiments/improved_algo.py` (strictly restricted to 1D $x + \frac{1}{2}x^2$; returns `N/A` on cubic, toric, $p=6$, and multivariate instances).
  - `B6_v7_general`: Zero-hardcoding general multivariate solver (`v7_solver.py`).

---

## 2. Tier 1 — Exact Rational Faà di Bruno, Dynamic $C_*$, & Positivity Boundary (`G1 = PASS`)

- **Exact Rational Verification (`Fraction`)**: Production `estimate_v7_general` matches exact rational Faà di Bruno sums to $< 10^{-12}$ relative error across 1D quadratic (`n=12`), 1D cubic (`n=10`), 2D coupled (`N=(3,3)`), and 3D (`N=(2,2,2)`).
- **Dynamic $C_*(V, w)$ Verification**: Matches exact analytical thresholds to $< 10^{-4}$ relative error without hardcoding:
  - 1D quadratic $x + \frac{1}{2}x^2$: `9.0`
  - 1D cubic $x + 2x^2 + x^3$: `7.0`
  - High-contact $p=6$ ($572z^3 + 297z^{13} + 13z^{33}$): `2.43`
  - 2D coupled $z_1 + z_2 + \frac{1}{2}z_1 z_2$: `9.0`
  - Toric obstruction $x^2 + x^5 + \eta x^3$: `49/9` (`5.444444`)
- **Infeasible Zero Detection**: `P(x) = x^2 + 0.5 x^4`, `N = (7,)` returns $-\infty$ (`0` exact value) using **`0` oracle queries**.
- **Sign-Cancellation Witnesses (Positivity Boundary)**:
  - Signed jet on $x + \frac{1}{2}x^2$ (`n=6`): exact $D_6 = 0$, $\sum |T_s| = 90$ ($\kappa = \infty$).
  - $g(t) = \cos(t)$ on $x + \frac{1}{2}x^2$ (`n=8`): exact $D_8 = -104$, $\sum |T_s| = 316$ ($\kappa = 3.0385\times$).

---

## 3. Tier 2 — Multivariate, Toric Lattice Obstruction, & 300-Variable Statistical Physics (`G2 = PASS`)

All three supercritical Tier 2 problems genuinely break `B3_log_concave` (`err ~ 0.50`) while `B6_v7_general` passes `100%` (20 seeds each, $\varepsilon = 0.05$). `B5_v3_scalar` is `N/A` on every Tier 2 problem.

| Instance | $n_{\text{feas}}$ (`B0`) | `B2` err (q) | `B3` err (q) | `B6` pass / err_med (q_med) |
| :--- | :---: | :---: | :---: | :---: |
| `toric_subcritical_C4` ($n=2400$) | 721 | 0.0 (301) | 7e-6 (54) | 1.00 / 7e-6 (54.0) |
| `toric_supercritical_C36` ($n=2400$) | 721 | 0.0 (284) | **0.500019 (81)** | **1.00 / 6.3e-5 (199.0)** |
| `multivar_2d_sub_C5` ($N=(1000,1000)$) | 1001 | 0.0 (353) | 0.0 (66) | 1.00 / 0.0 (66.0) |
| `multivar_2d_sup_C36` ($N=(1000,1000)$) | 1001 | 0.0 (354) | **0.500309 (90)** | **1.00 / 0.00350 (117.5)** |
| `monomer_dimer_2x150_sub` ($d=300$, blind) | 151 | 0.0 (98) | 2e-6 (17) | 1.00 / 2e-6 (36.0) |
| `monomer_dimer_2x150_sup` ($d=300$, blind) | 151 | 0.0 (135) | **0.499999 (40)** | **1.00 / 1e-6 (100.0)** |

*Real-world statistical physics note*: `monomer_dimer_2x150_sup` evaluates the exact superstatistical monomer-dimer partition function on a $2 \times 150$ ladder graph ($d = 300$ variables, 748 monomials) under bimodal inverse-temperature disorder ($\beta_1 = 0.12, \beta_2 = 3.5$), creating genuine two-phase coexistence with local maxima at $s = 164$ and $s = 232$. Running **blind** (`C_hint = None`), `B6_v7_general` discovers both thermodynamic phases with `err_med = 1e-6`, whereas `B3` locks onto one phase (`err = 0.50`).

---

## 4. Tier 3 — Phase Transition, Iso-Budget Comparisons, Minimax Separation, & Scaling Laws (`G3 = PASS`)

### 4.1 Phase Transition Across $C < C_*$, $C = C_*$, $C > C_*$ (30 seeds, $\varepsilon = 0.05$)

| Instance | `B2` err (q) | `B3` err | `B5` pass (q) | `B6` pass / err_med (q_med) |
| :--- | :---: | :---: | :---: | :---: |
| `quad_L4000_sub_C4` | 0.0 (570) | 0.0 | 1.00 (68.0) | 1.00 / 0.0 (70.0) |
| `quad_L4000_crit_C9` | 0.0 (707) | 2.4e-5 | 1.00 (91.0) | 1.00 / 2.4e-5 (93.0) |
| `quad_L4000_sup_C16_1pk50` | 0.0 (708) | **0.500025** | 1.00 (116.0) | 1.00 / 0.00707 (115.0) |
| `quad_L4000_sup_C36_1pk50` | 1e-6 (707) | **0.500006** | 1.00 (141.5) | 1.00 / 0.00200 (146.0) |
| `quad_L4000_sup_C36_3pk25` | 0.0 (708) | **0.750003** | 1.00 (232.5) | 1.00 / 0.00100 (233.5) |
| `cubic_n4000_sub_C4` ($C_*=7$) | 0.0 (505) | 0.0 | N/A | 1.00 / 0.0 (70.0) |
| `cubic_n4000_crit_C7` ($C_*=7$) | 0.0 (577) | 2.9e-5 | N/A | 1.00 / 2.9e-5 (95.0) |
| `cubic_n4000_sup_C28_1pk50` | 0.0 (577) | **0.500001** | N/A | 1.00 / 0.00507 (123.5) |

### 4.2 Iso-Budget Head-to-Head: Both Sides of `B2_iso` vs `B6_v7_general`

1. **Random-Position Hidden Spikes (30 independent placements, CRN, `L=16000, C=36`, exact iso-budget `q_med = 212`)**:
   - `B1_iso` (fixed grid): `pass = 0.00`, `err_med = 0.174641` (Holm-Bonferroni $p = 9\times 10^{-6}$ vs `B6`).
   - `B3_log_concave`: `pass = 0.23`, `err_med = 0.500015` ($p = 8.2\times 10^{-5}$ vs `B6`).
   - `B4_iso` (full-budget stratified HT-MC): `pass = 0.23`, `err_med = 0.121036` ($p = 9\times 10^{-6}$ vs `B6`).
   - `B5_v3_scalar`: `pass = 1.00`, `err_med = 0.000848`, `q_med = 212` (statistically indistinguishable from `B6`, confirming zero-overhead parity on 1D quadratic).
   - `B6_v7_general`: **`pass = 1.00`**, `err_med = 0.000884`, `err_p90 = 0.001232`, `q_med = 212`.
   - **`B2_iso` honest disclosure (`n_init` sensitivity ablation at `L=16000, C=36`)**: With `n_init = 9` or `17`, `B2_iso` drops to `pass = 0.33` and `0.57` (`err_p90 = 0.500`); however, with budget-scaled `n_init = 33` or `65`, `B2_iso` achieves **`pass = 1.00`, `err_med = 3e-6..1.5e-5`**, outperforming `B6` by ~60×–300× in median error whenever its deterministic grid happens to land inside a wide benign spike.
2. **Adversarial Minimax Separation (`quad_L16000_sup_C144_b2_adversarial`, exact iso-budget `q ~ 400`)**:
   - Planting a curvature-legal 50%-mass spike (`W = 120`, `max_curv = 143.84 <= 144`, zero tail leakage) at the midpoint of the largest unqueried gap of deterministic `B2_iso` (budget `400`, `n_init = 65`):
     - `B2_iso (budget=400, n_init=65)`: **`pass = False`, `rel_err = 0.500000`, `queries = 399`**.
     - `B6_v7_general` (25 seeds): **`pass = 1.00` (25/25), `err_med = 0.000352`, `err_p90 = 0.000420`, `err_max = 0.000450`, `q_med = 403.0`**.
   - **Takeaway**: `B6` trades ~2 orders of magnitude of benign-case accuracy against `B2_iso` in exchange for (a) **100% vs 0% worst-case minimax reliability**, (b) **7×–8× fewer queries in the subcritical regime** ($\Theta(\log L)$ vs $\Theta(\sqrt{L})$), and (c) **zero need to hand-tune `n_init` across $(L, C)$**.

### 4.3 Asymptotic Scaling Laws (`L = 1000..64000`) & Budget-Tightness Ablation

- **Subcritical (`C = 4 < 9`)**: `q` grows slowly from `62` (`L=1000`) to `87` (`L=64000`), exact `err = 0.0`, slope `5.822 / ln(L)` ($\Theta(\log L)$).
- **Supercritical (`C = 36 > 9`)**: `q_med` grows `117.0 -> 128.5 -> 143.5 -> 162.5 -> 213.5 -> 277.5 -> 357.5` (`pass = 1.00` at every $L$), with $q / \sqrt{L/\log L}$ monotonically stabilizing from `9.724` down to `4.701`.
  - After restoring $H_{\min} = \log(M / (2\sqrt{M})) = \Theta(\log M)$ in Stage 2, the affine fit $q_{\text{sup}}(L) = a + b\sqrt{L/\log L}$ yields `a = 61.67`, `b = 3.838`, **`R^2 = 0.99289`**.
- **Budget-Tightness Ablation (`L=16000, C=144`, 25 random spikes)**:
  - `m1_scale = 0.15`: `pass = 0.76`, `err_p90 = 0.501504`, `q_med = 227.0` (confirms $\Theta(\sqrt{L/\log L})$ budget is non-tautological).
  - `m1_scale = 0.35`: `pass = 1.00`, `err_med = 0.000540`, `q_med = 336.0` (Stage-2 gap-splitting partially compensates down to ~0.35×, showing default `1.0` carries a ~1.2× total-query safety margin).
  - `m1_scale = 1.00`: `pass = 1.00`, `err_med = 0.000358`, `err_p90 = 0.000491`, `q_med = 407.0`.

---

## 5. Tier 4 — High-Contact $p=6$ & Blind Unknown-$C$ OOD Boundaries (`G4 = PASS`)

- **High-Contact $p=6$ ($572z^3 + 297z^{13} + 13z^{33}$, $C_* = 2.43$, stride $g=10$, $n=19800$, $n_{\text{feas}}=601$)**:
  - `p6_sub_C2`: `B6` `pass = 1.00`, `err_med = 0.0`, `q_med = 58.0` vs `B2` `q = 227`.
  - `p6_crit_C243`: `B6` `pass = 1.00`, `err_med = 0.000174`, `q_med = 79.0` vs `B2` `q = 274`.
  - `p6_sup_C16`: **`B3` FAILS (`err = 0.499649`)**; with first-principles stride scaling $\sqrt{g \cdot M / \log M}$ in `M1`, **`B6` PASSES `100%` (`err_med = 2e-6`, `q_med = 212.0`)**, beating `B2`'s `274` queries.
- **Blind Unknown-$C$ (`C_hint = None`, 25 seeds, feasible-only probing)**:
  - `blind_quad_sub_C4`: `reg_acc = 1.00`, `pass = 1.00`, `err_max = 0.0`, `q_med = 86.0`.
  - `blind_quad_sup_C36_1pk`: `reg_acc = 1.00`, `pass = 1.00`, `err_med = 0.00297`, `err_max = 0.00708`, `q_med = 160.0`.
  - `blind_cubic_sup_C28_1pk`: `reg_acc = 1.00`, `pass = 1.00`, `err_med = 0.00644`, `err_max = 0.01271`, `q_med = 135.0`.
- **Honest OOD & Identifiability Failure Boundaries**:
  - `blind_quad_OOD_extreme_C80_3pk` (near `est_C <= 10 * C_* = 90` blind cap): `reg_acc = 1.00`, `pass = 0.96`, `err_med = 0.01025`, `err_max = 0.21435`, `q_med = 270.0` (4% tail risk of missing 1 of 3 peaks; at extreme $C = 16 C_* = 144$, blind mode degrades to `pass = 0.64` due to the `10 * C_*` cap).
  - `blind_quad_strict_bulk_narrow_spike` (strictly log-concave bulk + verified 50%-mass narrow spike at $C = 64$, zero `H`-truncation): Note that the original `README.md` theorem assumes **known $C$**. Under blind $O(1)$-probe detection (`C_hint = None`), at $C_{\text{bg}} = 8.5$ (`H = 19.9079`, `actual_total_peak_frac = 0.500000`) **`reg_acc = 0.24`**; `pass = 1.00` (`err_max = 2e-5`, `q_med = 145.0`) occurs only because the near-critical bulk keeps `log T = -11.90` at the spike skirt above `B3`'s outward `tail_cutoff = -16.79`, so `B3` sweeps across the single spike by chance. On a steeper subcritical bulk ($C_{\text{bg}} = 4.0$, `H = 53.7569`, `actual_total_peak_frac = 0.500000`, `curv = 63.46 <= 64.0`), `B3` stops before the spike and blind **`pass` collapses to `0.36`** (`err_med = 0.5000`, failing on 100% of subcritical misclassifications), confirming the information-theoretic limit of $O(1)$-probe blind detection on steep subcritical bulks.
- **Additional Honest Scope Notes**:
  - At `n = 2400`, `toric_subcritical_C4` / `toric_supercritical_C36` (`x^2 + x^5 + 0.05 x^3`) have exact $C_* = 5.571522$ (approaching the $z^2 + z^5$ limit $49/9 \approx 5.4444$ as $\eta \to 0^+$) and `n_missing = 0` (the $\eta = 0.05$ term fills intermediate lattice orders), so they test near-singular perturbed 3-term toric geometry while `p6` (`stride = 10`, `5400` missing intermediate integers in `[600, 6600]`) and `even_only` (`N = (7,)`) test missing-order and non-unit stride behavior.
  - `monomer_dimer_2x150` ($d = 300$, $r = 748$, $n_{\text{feas}} = 151$) matches $\partial^{(1,\dots,1)} g(c + P_{\text{ladder}}(z))|_{z=0}$ identically; because $P$ grows with ladder length $M_{\text{cols}}$, it serves as a finite-size high-dimensional physical application rather than a fixed-$P$ asymptotic scaling test. Single-threaded `compute_C_star` dominates its wall-clock time (`~82s`–`99s`) and returns `~9.24` (vs. `9.0` for symmetric degree-1/2 weights).

---

## 6. Calibration Constants Disclosure & Red-Team Audit Trail

- **Heuristic Constants in `v7_solver.py`**: Exact enumeration cutoff `M <= 48`; blind regime detector `n_probes <= 7` in `[0.15 M, 0.85 M]`, `est_C` capped at `10 * C_*`; supercritical probing `1.40 * c_factor * win_frac * sqrt(g * M / log M) * (0.05/eps)^0.25`; Stage-2 `gap_max = max(16, 0.82 * W_target)`; MoM `B = 5`, `m_res = ceil(0.85 / sqrt(eps))`, outlier promotion `+0.35`.
- **Red-Team Audit Resolution (Run 2 $\to$ Run 5)**:
  1. Upgraded `B2_iso` to fair budget-scaled `n_init <= 65` and added `quad_L16000_sup_C144_b2_adversarial` (exposing 0% vs 100% minimax separation while honestly disclosing `B2_iso`'s benign-case accuracy advantage).
  2. Upgraded `B4_iso` to 100% distinct-query stratified uniform Horvitz-Thompson MC.
  3. Scaled Tier 2 (`toric n=2400`, `2D N=(1000,1000)`, `monomer-dimer 2x150` two-phase coexistence) and fixed stride-10 `p6_sup_C16` + $\sqrt{g}$ scaling so `B3` genuinely fails on every supercritical instance.
  4. Reconciled Stage-2 $H_{\min} = \Theta(\log M)$ (`R^2 = 0.99289` across $L = 1000..64000$), added `m1_tightness_ablation`, restricted `detect_regime_general` to strictly feasible orders, and added `blind_quad_strict_bulk_narrow_spike` to expose the $O(1)$-probe blind identifiability boundary.
