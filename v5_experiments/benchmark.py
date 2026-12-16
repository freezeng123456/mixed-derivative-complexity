"""
06_mixed-derivative-complexity (v5.1) reproducible benchmark & red-team suite.
"""

from __future__ import annotations

import json
import math
import time

import numpy as np

from improved_algo import estimate_adaptive_v51, logsumexp_1d


def make_five_peak_logf(n: int, C: float = 100.0):
    centers = [int(n * f) for f in (0.12, 0.28, 0.50, 0.72, 0.88)]

    def log_f(s: int) -> float:
        best = 0.0
        for c in centers:
            se = max(1.0, float(min(c, n - c)))
            val = 8.0 - 0.5 * C * ((s - c) ** 2) / se
            if val > best:
                best = val
        return best

    return log_f


def main() -> None:
    t0 = time.perf_counter()
    results = {"red_team_v5": {}, "benchmarks": {}}

    # Red-Team 1: Scale invariance (adding +5000.0 to log_f must give identical queries & +5000 shift)
    n1 = 2000
    lf = make_five_peak_logf(n1, C=100.0)
    r_base = estimate_adaptive_v51(lf, n1, eps=0.05, seed=7)
    r_shift = estimate_adaptive_v51(lambda s: lf(s) + 5000.0, n1, eps=0.05, seed=7)
    assert r_base.queries == r_shift.queries, "Scale invariance violated!"
    assert abs((r_shift.log_estimate - r_base.log_estimate) - 5000.0) < 1e-9
    results["red_team_v5"]["scale_invariance"] = {
        "queries_base": r_base.queries,
        "queries_shifted": r_shift.queries,
        "log_diff_minus_5000": abs((r_shift.log_estimate - r_base.log_estimate) - 5000.0),
    }

    # Red-Team 2: Large L = 128000 zero overflow check
    n_big = 256000
    lf_big = lambda s: 2000.0 - 0.5 * 16.0 * ((s - n_big // 2) ** 2) / (n_big // 2)
    r_big = estimate_adaptive_v51(lf_big, n_big, eps=0.05, C_known=16.0, seed=11)
    assert math.isfinite(r_big.log_estimate), "Overflow at L=128000!"
    results["red_team_v5"]["large_L_128000"] = {
        "log_estimate": r_big.log_estimate,
        "queries": r_big.queries,
    }

    # Benchmark: 5-peak C=100 accuracy & query count
    exact_vals = np.array([lf(s) for s in range(n1 + 1)], dtype=np.float64)
    log_z_exact = logsumexp_1d(exact_vals)
    rel_err = abs(math.expm1(r_base.log_estimate - log_z_exact))
    results["benchmarks"]["five_peak_C100"] = {
        "rel_err": rel_err,
        "queries": r_base.queries,
        "c_work": r_base.c_work,
        "dormant_reactivations": r_base.dormant_reactivations,
    }

    results["elapsed_s"] = round(time.perf_counter() - t0, 3)
    with open("results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
