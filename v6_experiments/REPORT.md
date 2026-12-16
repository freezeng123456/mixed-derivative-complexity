# mixed-derivative-complexity — 原混合偏导符号核对与 1D 积分分离复核报告

## 1. 复核范围与冻结约束

- **算法与门槛冻结**：未修改 `v6_experiments/improved_algo.py`、`v5_experiments/` 及仓库根目录原有代码；完整保留 `benchmark.py` 原有 312 项冻结断言与 16 项基线审计门槛，并新增 4 项原问题 SymPy 符号核对检查，全部写入 `v6_experiments/results.json`。
- **结果分离原则**：因冻结的 `v5.1` 与 `v6.1` 实际求解的是偏移后的 1D log-sum-exp 多峰数值积分，而非仓库原定的复合函数混合偏导问题 $\partial^N g(c + P(z))|_{z=0}$，本报告及 `results.json`（`separated_summaries`）将**原混合偏导符号核对（Track A）**与**偏移后的 1D 积分结果（Track B）**严格分开列示。
- **运行环境**：单线程 BLAS（`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1`），SymPy 符号求导精确核对，单次总审计耗时 `2.8314s`（其中符号核对 `0.8039s`）。

## 2. 分离汇总总览

| 轨道 | 对应对象 | 通过 / 总计 | 失败项 | 说明 |
| --- | --- | --- | --- | --- |
| **Track A：原混合偏导问题** | $\partial^N g(c+P(z))\|_{z=0}$ 符号核对与对齐 | **5 / 6** | `original_problem_alignment` | `v6_solves_original = false`；符号恒等式、阈值两侧与抵消反例 5 项核对全部通过 |
| **Track B：偏移后的 1D 积分（独立列示）** | 冻结 1D log-sum-exp 断言与强基线对比 | 冻结 **312 / 312**；审计 **11 / 12** | `hidden_peak_C250__vs_base` | 与原问题无等价关系，仅保留作既有冻结积分代码回归记录 |
| **环境与耗时** | 模块加载与总耗时 | **2 / 2** | 无 | `load_frozen_v6_and_v5` 通过；总审计耗时 `2.8314s < 5.0s` |

## 3. Track A：原混合偏导问题符号核对（SymPy）

### 3.1 问题对齐判定

- **仓库原问题**：给定非负系数多项式 $P(z)$（$P(0)=0$）与外层导数预言机 $G_s = g^{(s)}(c)$，在曲率条件 $G_{s-1}G_{s+1} \le (1 + C/s)G_s^2$ 下，研究以最少外层导数查询次数估计高阶混合偏导 $\partial^N g(c + P(z))|_{z=0}$ 的复杂度及阈值 $C_*$。
- **冻结 `v6.1` 对齐状态**：**失败**（`original_problem_alignment`）。`v5.1` 与 `v6.1` 仅实现了 1D 区间积分，未求解原混合偏导问题。

### 3.2 Faà di Bruno 符号恒等式核对（`orig_sym_faa_di_bruno`：3/3 通过）

使用 SymPy 精确展开并求偏导，对比按外层导数阶数 $s$ 分解的加权和 $\sum_s m_s G_s$，以下三例均验证差值恒为精确零：

- 二维：$P(z_1, z_2) = z_1 + z_2 + \frac{1}{2}z_1 z_2$，导数指标 $N=(2,2)$，符号展开与组合公式差值为 `0`。
- 三维：$P(z_1, z_2, z_3) = z_1 + z_2 + z_3 + z_1 z_2 + z_1 z_2 z_3$，导数指标 $N=(1,1,1)$，符号展开与组合公式差值为 `0`。
- 一维二次多项式：$P(x) = x + \frac{1}{2}x^2$，$n=12$，符号求导与 $T_s = m_{12-s} G_s$ 求和差值为 `0`。

### 3.3 阈值 $C_* = 9$ 两侧符号核对

对标量二次内层 $P(x) = x + \frac{1}{2}x^2$，SymPy 精确求极限验证临界曲率常数 $\lim_{n\to\infty} C_{\text{crit}}(n) = 9$（`verified_equals_9 = true`）。在 $n=32$ 上分别核对阈值两侧：

- **阈值以下（`orig_sym_threshold_below_C9`：通过）**：取 $C=0$ 与 $C=8 < 9$（实测 `C8_max_C = 8.0`），在窗口 $s \in [18, 30]$ 上乘积项序列 $T_s = m_{n-s} G_s$ 均满足严格对数凹性（`C0_strictly_log_concave = true`、`C8_strictly_log_concave = true`），对应单峰可二分/对数级查询区间。
- **阈值以上（`orig_sym_threshold_above_C9_twin`：通过）**：在 $n=32$、窗口 $s \in [21, 27]$ 上构造两组正有理数外层喷流 $G^{(A)}, G^{(B)}$，实测曲率分别为 $C_A = 11.3667 > 9$、$C_B = 23.1719 > 9$。二者在步长为 3 的采样格点 $\{21, 24, 27\}$ 上取值完全一致（`grid_agree = true`），但经 SymPy 精确符号求导得到的总导数值分别为 `7` 与 `6`，相对差异达 `14.29%`（`0.142857`），且 $T^{(B)}$ 破坏对数凹性（`T_B_non_log_concave = true`），直接印证 $C > 9$ 后稀疏格点无法区分双生喷流。

### 3.4 符号抵消反例核对（`orig_sym_cancellation_witnesses`：3/3 通过）

当破坏内层非负系数或外层正喷流假设时，SymPy 精确求导验证以下三类显著或完全抵消反例：

| 反例标识 | 内层 $P$ | 阶数 / 外层 $g$ 或 $G$ | SymPy 精确导数 | $\sum \|T_s\|$ | 抵消倍数 / 条件数 |
| --- | --- | --- | --- | --- | --- |
| `neg_coeff_P_exp` | $z_1 + z_2 - z_1 z_2$ | $N=(1,1)$，$g(t)=e^t$ | `0` | `2` | $\kappa = \infty$（完全抵消） |
| `pos_P_signed_jet_n6` | $x + \frac{1}{2}x^2$ | $n=6$，$G=\{3:1, 4:-1, 5:1, 6:15\}$ | `0` | `90` | $\kappa = \infty$（完全抵消） |
| `pos_P_cos_n8` | $x + \frac{1}{2}x^2$ | $n=8$，$g(t)=\cos(t)$ | `-104` | `316` | `3.0385x`（强正负抵消） |

## 4. Track B：偏移后的 1D log-sum-exp 积分结果（与原问题分开）

以下结果仅对应既有冻结代码在 1D 数值积分任务上的表现，不代表对原混合偏导问题的求解能力。

- **冻结基准断言**：`benchmark.py` 全部 **312 / 312** 通过（耗时 `0.080s`）。
- **与旧版 `v5.1` 及经典 1D 积分基线对比（预算上限 96 次求值）**：

| 算例 | 预算 | `v6.1` 误差（求值） | `v5.1` 误差（求值） | `gauss_legendre_96` 误差 | `adaptive_gk_quad96` 误差 | `adaptive_simpson_96` 误差（求值） | `v6.1` 对比最强基线 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `five_peak_C100` | 96 | `5.829e-06` (95) | `3.247e-02` (325) | `2.112e-02` | `1.936e-01` | `2.827e-05` (95) | 通过 |
| `sharp_peak_C400` | 96 | `1.865e-14` (67) | `1.317e-01` (541) | `3.415e-01` | `9.595e-01` | `5.878e-05` (95) | 通过 |
| `hidden_peak_C250` | 96 | `6.245e-04` (95) | `5.556e-02` (465) | `6.026e-01` | `5.114e-01` | `1.609e-04` (95) | **失败**（劣于 `adaptive_simpson_96`） |

## 5. 全部 20 项审计检查明细

| 检查项 | 类别 | 门槛 | 实测结果 | 状态 |
| --- | --- | --- | --- | --- |
| `original_problem_alignment` | orig | solves d^N g(c+P(z))\|_{z=0} | 1D quadrature | **失败** |
| `restored_original_microcheck` | orig | 3/3 witnesses | 3/3 | 通过 |
| `orig_sym_faa_di_bruno` | orig_symbolic | 3/3 exact | 3/3 | 通过 |
| `orig_sym_threshold_below_C9` | orig_symbolic | C*=9 & log-concave for C<=8 | C*=9, C0=True, C8=True | 通过 |
| `orig_sym_threshold_above_C9_twin` | orig_symbolic | grid_agree & rel_diff>=0.10 | 0.1429 (7 vs 6) | 通过 |
| `orig_sym_cancellation_witnesses` | orig_symbolic | exact 0 & >=3x cancel | neg_P=0, signed_G=0, cos8=3.04x | 通过 |
| `load_frozen_v6_and_v5` | env | v6&v5 load | v6=True, v5=True | 通过 |
| `five_peak_C100__budget` | budget | <=96 | 95 | 通过 |
| `five_peak_C100__acc` | accuracy | <=0.10 | 5.829e-06 | 通过 |
| `five_peak_C100__vs_v5` | vs_v5 | v6<=v5 | 5.829e-06 vs 3.247e-02 | 通过 |
| `five_peak_C100__vs_base` | vs_base | v6<=best | 5.829e-06 vs 2.827e-05 | 通过 |
| `sharp_peak_C400__budget` | budget | <=96 | 67 | 通过 |
| `sharp_peak_C400__acc` | accuracy | <=0.10 | 1.865e-14 | 通过 |
| `sharp_peak_C400__vs_v5` | vs_v5 | v6<=v5 | 1.865e-14 vs 1.317e-01 | 通过 |
| `sharp_peak_C400__vs_base` | vs_base | v6<=best | 1.865e-14 vs 5.878e-05 | 通过 |
| `hidden_peak_C250__budget` | budget | <=96 | 95 | 通过 |
| `hidden_peak_C250__acc` | accuracy | <=0.10 | 6.245e-04 | 通过 |
| `hidden_peak_C250__vs_v5` | vs_v5 | v6<=v5 | 6.245e-04 vs 5.556e-02 | 通过 |
| `hidden_peak_C250__vs_base` | vs_base | v6<=best | 6.245e-04 vs 1.609e-04 | **失败** |
| `runtime_under_5s` | perf | <5.0s | 2.8314s | 通过 |

## 6. 原始数据索引

- 结构化结果与分离汇总见同目录 `results.json`（字段：`verification_summary`、`original_baseline_audit.separated_summaries`、`original_baseline_audit.original_mixed_derivative_symbolic`、`original_baseline_audit.drifted_1d_quadrature_comparisons`）。
- 复核脚本见同目录 `original_baseline_audit.py`，主验收入口见 `benchmark.py`。
