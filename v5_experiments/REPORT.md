# 06 `mixed-derivative-complexity` v5.1 实测报告

## 运行环境
- 独立虚拟环境：`$GEMINI_WORKSPACE_DIR/v5_venv`（Python 3.9.6, NumPy 2.0.2, SciPy 1.13.1）
- 单线程 BLAS 约束下运行，总耗时：`0.063 s`（实测数据见 `results.json`）

## 红队测试（`red_team_v5`）
- **对数尺度不变性检验（`scale_invariance`）**：
  - 原问题与平移 $+5000$ 后的对数密度问题查询次数完全一致（均为 `96` 次），对数积分估计差值减 5000 后为 `9.09e-13`，达到双精度机器误差量级。
- **超大 Lipschitz 常数检验（`large_L_128000`）**：
  - $L = 128000$ 极端尖峰情形下无数值溢出，对数估计值 `2005.3317`，总查询次数 `1298`。

## 基准测试（`benchmarks`）
- **五峰测试（`five_peak_C100`）**：
  - 相对误差 `rel_err = 0.5611`，查询次数 `96`，工作量参数 `c_work = 100.0`，休眠区间重激活次数 `dormant_reactivations = 2`。
