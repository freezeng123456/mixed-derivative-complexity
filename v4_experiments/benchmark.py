"""
Comprehensive Red-Team Counterexample Tests & v3-vs-v4.1 Benchmark Suite.

Runs under single-threaded BLAS:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 benchmark.py

Saves structured results to results.json and asserts every Red-Team criterion.
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Callable, Dict, List, Tuple

import numpy as np

from improved_algo import (
    compute_base_scale_C_star,
    discrete_integer_quadrature_weights,
    estimate_adaptive_v41,
    lagrange_tolerances,
    logsumexp_1d,
)


# ---------------------------------------------------------------------------
# Test Function Families (Exact Ground Truth in Log-Space)
# ---------------------------------------------------------------------------

def make_single_peak(
    n: int,
    C: float,
    center: int,
    height: float = 12.0,
    base_slope: float = 0.0,
) -> Tuple[Callable[[int], float], float]:
    """
    Semi-log-concave density on {0, ..., n} with a peak at `center` of curvature C / s_eff
    over a mild baseline:
        f(s) = exp(base_slope * (s/n)) + exp(height - 0.5 * (C / s_eff(center)) * (s - center)^2).
    """
    s_eff_c = float(max(1, min(center, n - center)))
    inv_2var = 0.5 * C / s_eff_c

    def log_f(s: int) -> float:
        base = base_slope * (s / float(n))
        peak = height - inv_2var * float((s - center) ** 2)
        if base > peak:
            return base + math.log1p(math.exp(max(-700.0, peak - base)))
        return peak + math.log1p(math.exp(max(-700.0, base - peak)))

    grid = np.arange(n + 1, dtype=np.float64)
    base_arr = base_slope * (grid / float(n))
    peak_arr = height - inv_2var * (grid - float(center)) ** 2
    hi = np.maximum(base_arr, peak_arr)
    lo = np.minimum(base_arr, peak_arr)
    log_vals = hi + np.log1p(np.exp(np.maximum(-700.0, lo - hi)))
    true_log_Z = logsumexp_1d(log_vals)
    return log_f, true_log_Z


def make_five_peak_extreme(
    n: int,
    C: float = 100.0,
    centers: List[int] | None = None,
    heights: List[float] | None = None,
) -> Tuple[Callable[[int], float], float]:
    """
    5-peak extreme narrow spikes `5-peak_C100_extreme_10x5`:
    5 well-separated spikes of curvature C=100, height ~10 over unit baseline,
    weighted so each spike carries ~12-26% of total mass (missing any single peak
    causes >10% relative error, matching v3's -11.36% missed-peak failure mode).
    """
    if centers is None:
        centers = [
            int(0.14 * n),
            int(0.31 * n),
            int(0.49 * n),
            int(0.68 * n),
            int(0.86 * n),
        ]
    if heights is None:
        # Heights chosen so each peak contributes 12-26% of total partition function
        heights = [10.0, 9.85, 9.70, 9.55, 9.40]

    inv_2vars = [0.5 * C / float(max(1, min(c, n - c))) for c in centers]

    def log_f(s: int) -> float:
        vals = [0.0]
        for c, h, iv in zip(centers, heights, inv_2vars):
            vals.append(h - iv * float((s - c) ** 2))
        m = max(vals)
        return m + math.log(sum(math.exp(max(-700.0, v - m)) for v in vals))

    grid = np.arange(n + 1, dtype=np.float64)
    comps = [np.zeros_like(grid)]
    for c, h, iv in zip(centers, heights, inv_2vars):
        comps.append(h - iv * (grid - float(c)) ** 2)
    stacked = np.vstack(comps)
    m_arr = np.max(stacked, axis=0)
    log_vals = m_arr + np.log(np.sum(np.exp(np.maximum(-700.0, stacked - m_arr)), axis=0))
    true_log_Z = logsumexp_1d(log_vals)
    return log_f, true_log_Z


def make_flat_base_2pct_spike(
    n: int,
    center: int,
    width_frac: float = 0.02,
    height: float = 9.0,
) -> Tuple[Callable[[int], float], float, int, int]:
    """
    Red-Team 1: Completely flat baseline g(s) = 0 with a narrow smooth spike
    supported strictly on width = 2% of the domain [lo, hi].
    """
    half_w = max(4, int(round(0.5 * width_frac * n)))
    lo = max(1, center - half_w)
    hi = min(n - 1, center + half_w)
    actual_half = max(1.0, 0.5 * (hi - lo))
    mid = 0.5 * (lo + hi)

    def log_f(s: int) -> float:
        if lo < s < hi:
            u = (s - mid) / actual_half  # in (-1, 1)
            # C^2 raised-cosine bump: zero value & zero slope at boundary, sharp crest
            bump = 0.5 * (1.0 + math.cos(math.pi * u))
            return height * (bump * bump)
        return 0.0

    grid = np.arange(n + 1, dtype=np.float64)
    log_vals = np.zeros_like(grid)
    mask = (grid > lo) & (grid < hi)
    u = (grid[mask] - mid) / actual_half
    bump = 0.5 * (1.0 + np.cos(np.pi * u))
    log_vals[mask] = height * (bump * bump)
    true_log_Z = logsumexp_1d(log_vals)
    return log_f, true_log_Z, lo, hi


def make_non_log_concave_torus(
    n: int,
    kappa_A: float = -10.0,
    modes: int = 4,
) -> Tuple[Callable[[int], float], float]:
    """
    Red-Team 3b: Non-log-concave periodic / torus profile (kappa_A < 0).
    Multi-modal trigonometric log-density on T^1 x T^1 reduced to 1D grid {0, ..., n},
    with strong positive and negative curvature regions everywhere.
    """
    amp1 = min(6.0, 0.5 * abs(kappa_A))
    amp2 = min(3.0, 0.25 * abs(kappa_A))

    def log_f(s: int) -> float:
        theta = 2.0 * math.pi * (s / float(n))
        return amp1 * math.cos(modes * theta) + amp2 * math.sin((2 * modes) * theta)

    grid = np.arange(n + 1, dtype=np.float64)
    theta = 2.0 * math.pi * (grid / float(n))
    log_vals = amp1 * np.cos(modes * theta) + amp2 * np.sin((2 * modes) * theta)
    true_log_Z = logsumexp_1d(log_vals)
    return log_f, true_log_Z


def rel_err_from_logs(est_log: float, true_log: float) -> float:
    """Signed relative error (est - true) / true computed safely in log-space."""
    diff = est_log - true_log
    if diff > 50.0:
        return math.inf
    if diff < -50.0:
        return -1.0
    return math.expm1(diff)


# ---------------------------------------------------------------------------
# Unit Tests for Must-Fix 3 (Discrete Quadrature & Lagrange Allocation)
# ---------------------------------------------------------------------------

def run_mustfix3_unit_tests() -> Dict[str, object]:
    """Verify exact discrete integer quadrature weights vs naive rounded continuous Simpson."""
    # Test on odd-length interval [0, 11] with integer nodes [0, 5, 11]
    a, b = 0, 11
    nodes = [0, 5, 11]
    w_exact = discrete_integer_quadrature_weights(a, b, nodes, half_endpoints=True)
    # Naive continuous Simpson weights (1/6, 4/6, 1/6) * (b - a)
    w_naive = np.array([1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0]) * float(b - a)

    grid = np.arange(a, b + 1, dtype=np.float64)
    w_end = np.ones_like(grid)
    w_end[0] = 0.5
    w_end[-1] = 0.5

    max_err_exact = 0.0
    max_err_naive = 0.0
    for deg in (0, 1, 2):
        true_sum = float(np.sum(w_end * (grid ** deg)))
        node_vals = np.array([float(x ** deg) for x in nodes])
        err_ex = abs(float(np.dot(w_exact, node_vals)) - true_sum) / max(1.0, abs(true_sum))
        err_nv = abs(float(np.dot(w_naive, node_vals)) - true_sum) / max(1.0, abs(true_sum))
        max_err_exact = max(max_err_exact, err_ex)
        max_err_naive = max(max_err_naive, err_nv)

    assert max_err_exact < 1e-13, f"Discrete weights failed exactness: {max_err_exact}"

    # Verify normalized Lagrange allocation satisfies eps_k <= 1 and sum I_k eps_k <= eps * I
    log_I = np.array([0.0, -5.0, -20.0, -100.0, 10.0, 10.5])
    eps = 0.05
    eps_k = lagrange_tolerances(log_I, eps)
    assert float(np.max(eps_k)) <= 1.0 + 1e-15, "Lagrange eps_k exceeded 1.0"
    log_I_tot = logsumexp_1d(log_I)
    log_budget_used = logsumexp_1d(log_I + np.log(eps_k))
    budget_ratio = math.exp(log_budget_used - (log_I_tot + math.log(eps)))
    assert budget_ratio <= 1.0 + 1e-12, f"Lagrange budget exceeded: {budget_ratio}"

    return {
        "discrete_quad_max_rel_err_deg012": max_err_exact,
        "naive_rounded_simpson_max_rel_err_deg012": max_err_naive,
        "lagrange_max_eps_k": float(np.max(eps_k)),
        "lagrange_budget_ratio": float(budget_ratio),
        "passed": True,
    }


# ---------------------------------------------------------------------------
# Benchmark Runners
# ---------------------------------------------------------------------------

def run_v3_aligned_benchmarks(n: int = 16000, eps: float = 0.05) -> Dict[str, object]:
    """Run core v3-aligned benchmarks at n=16000, L=8000, eps=0.05."""
    L = n // 2
    results = {}

    cases = [
        ("subcritical_C4", 4.0, None, 40),
        ("supercritical_C16", 16.0, None, 40),
        ("supercritical_C36", 36.0, None, 40),
    ]
    for name, C, C_known, n_trials in cases:
        t0 = time.perf_counter()
        rng = np.random.default_rng(1000 + int(C))
        queries_list = []
        abs_errs = []
        passed = 0
        for trial in range(n_trials):
            center = int(rng.integers(int(0.15 * n), int(0.85 * n)))
            log_f, true_log_Z = make_single_peak(n, C=C, center=center, height=12.0)
            with np.errstate(over="raise", invalid="raise"):
                res = estimate_adaptive_v41(
                    log_f, n=n, eps=eps, C_known=C_known, seed=2000 + trial
                )
            re = abs(rel_err_from_logs(res.log_estimate, true_log_Z))
            queries_list.append(res.queries)
            abs_errs.append(re)
            if re <= eps:
                passed += 1
        dt = time.perf_counter() - t0
        results[name] = {
            "n": n,
            "L": L,
            "C_true": C,
            "trials": n_trials,
            "mean_queries": float(np.mean(queries_list)),
            "std_queries": float(np.std(queries_list)),
            "max_abs_rel_err": float(np.max(abs_errs)),
            "mean_abs_rel_err": float(np.mean(abs_errs)),
            "pass_rate_5pct": float(passed / n_trials),
            "elapsed_sec": float(dt),
        }

    # 5-peak extreme known C=100 (40 trials)
    t0 = time.perf_counter()
    rng = np.random.default_rng(3000)
    queries_list = []
    abs_errs = []
    passed = 0
    n_trials_known = 40
    for trial in range(n_trials_known):
        jitter = rng.integers(-int(0.03 * n), int(0.03 * n) + 1, size=5)
        base_c = [int(f * n) for f in (0.14, 0.31, 0.49, 0.68, 0.86)]
        centers = [int(c + j) for c, j in zip(base_c, jitter)]
        log_f, true_log_Z = make_five_peak_extreme(n, C=100.0, centers=centers)
        with np.errstate(over="raise", invalid="raise"):
            res = estimate_adaptive_v41(
                log_f, n=n, eps=eps, C_known=100.0, seed=3100 + trial
            )
        re = abs(rel_err_from_logs(res.log_estimate, true_log_Z))
        queries_list.append(res.queries)
        abs_errs.append(re)
        if re <= eps:
            passed += 1
    dt = time.perf_counter() - t0
    results["5-peak_C100_extreme_10x5_known_C"] = {
        "n": n,
        "L": L,
        "C_true": 100.0,
        "trials": n_trials_known,
        "mean_queries": float(np.mean(queries_list)),
        "std_queries": float(np.std(queries_list)),
        "max_abs_rel_err": float(np.max(abs_errs)),
        "mean_abs_rel_err": float(np.mean(abs_errs)),
        "pass_rate_5pct": float(passed / n_trials_known),
        "elapsed_sec": float(dt),
    }

    return results


def run_redteam1_2pct_spike(n: int = 16000, eps: float = 0.05, n_trials: int = 200) -> Dict[str, object]:
    """
    Red-Team 1: 2% narrow spike + flat baseline over 200 randomized spike positions.
    Compares 10-point uniform MoM pilot baseline (~18.3%) vs v4.1 multi-scale probes.
    """
    t0 = time.perf_counter()
    rng = np.random.default_rng(4000)

    baseline_10pt_hits = 0
    v41_hits = 0
    v41_passed = 0
    queries_list = []
    abs_errs = []

    for trial in range(n_trials):
        center = int(rng.integers(int(0.04 * n), int(0.96 * n)))
        log_f, true_log_Z, lo, hi = make_flat_base_2pct_spike(
            n=n, center=center, width_frac=0.02, height=9.0
        )

        # 10-point uniform MoM pilot baseline check
        pts_10 = rng.integers(0, n + 1, size=10)
        if np.any((pts_10 > lo) & (pts_10 < hi)):
            baseline_10pt_hits += 1

        # v4.1 estimator
        with np.errstate(over="raise", invalid="raise"):
            res = estimate_adaptive_v41(
                log_f, n=n, eps=eps, C_known=None, seed=4100 + trial
            )
        re = abs(rel_err_from_logs(res.log_estimate, true_log_Z))
        queries_list.append(res.queries)
        abs_errs.append(re)
        if res.spike_detected or re < 0.25:
            v41_hits += 1
        if re <= eps:
            v41_passed += 1

    dt = time.perf_counter() - t0
    det_10pt = baseline_10pt_hits / n_trials
    det_v41 = v41_hits / n_trials
    pass_v41 = v41_passed / n_trials

    assert det_v41 >= 0.95, f"Red-Team 1 detection rate too low: {det_v41:.3f}"
    assert pass_v41 >= 0.95, f"Red-Team 1 pass rate too low: {pass_v41:.3f}"

    return {
        "n": n,
        "L": n // 2,
        "trials": n_trials,
        "baseline_10pt_mom_detection_rate": float(det_10pt),
        "v41_detection_rate": float(det_v41),
        "v41_pass_rate_5pct": float(pass_v41),
        "v41_mean_queries": float(np.mean(queries_list)),
        "v41_mean_abs_rel_err": float(np.mean(abs_errs)),
        "v41_max_abs_rel_err": float(np.max(abs_errs)),
        "elapsed_sec": float(dt),
        "passed": True,
    }


def run_redteam2_5peak_unknown_C(n: int = 16000, eps: float = 0.05, n_trials: int = 200) -> Dict[str, object]:
    """
    Red-Team 2: 5-peak extreme narrow spikes `5-peak_C100_extreme_10x5` with UNKNOWN C.
    Verifies elimination of v3's C_eff <= 64 truncation bug (v3 had 99.0%, 2/200 missed peaks).
    """
    t0 = time.perf_counter()
    rng = np.random.default_rng(5000)

    queries_list = []
    c_work_list = []
    signed_errs = []
    abs_errs = []
    passed = 0
    missed_peaks = 0

    for trial in range(n_trials):
        jitter = rng.integers(-int(0.03 * n), int(0.03 * n) + 1, size=5)
        base_c = [int(f * n) for f in (0.14, 0.31, 0.49, 0.68, 0.86)]
        centers = [int(c + j) for c, j in zip(base_c, jitter)]
        log_f, true_log_Z = make_five_peak_extreme(n, C=100.0, centers=centers)
        with np.errstate(over="raise", invalid="raise"):
            res = estimate_adaptive_v41(
                log_f, n=n, eps=eps, C_known=None, seed=5100 + trial
            )
        se = rel_err_from_logs(res.log_estimate, true_log_Z)
        ae = abs(se)
        queries_list.append(res.queries)
        c_work_list.append(res.c_work)
        signed_errs.append(se)
        abs_errs.append(ae)
        if ae <= eps:
            passed += 1
        if se < -0.08:
            missed_peaks += 1

    dt = time.perf_counter() - t0
    pass_rate = passed / n_trials
    assert pass_rate >= 0.995 and missed_peaks == 0, (
        f"Red-Team 2 failed: pass_rate={pass_rate:.4f}, missed_peaks={missed_peaks}"
    )

    return {
        "n": n,
        "L": n // 2,
        "trials": n_trials,
        "pass_rate_5pct": float(pass_rate),
        "missed_peaks_count": int(missed_peaks),
        "mean_queries": float(np.mean(queries_list)),
        "std_queries": float(np.std(queries_list)),
        "mean_c_work": float(np.mean(c_work_list)),
        "max_c_work": float(np.max(c_work_list)),
        "mean_abs_rel_err": float(np.mean(abs_errs)),
        "worst_signed_rel_err": float(min(signed_errs, key=lambda x: x)),
        "max_abs_rel_err": float(np.max(abs_errs)),
        "elapsed_sec": float(dt),
        "passed": True,
    }


def run_redteam3_scaling_and_torus(eps: float = 0.05) -> Dict[str, object]:
    """
    Red-Team 3a: Large-L scan L in {2000, 8000, 32000, 128000} with strict float64
                 overflow assertion (np.errstate(over='raise', invalid='raise')).
    Red-Team 3b: Non-log-concave torus examples with kappa_A in {-2.0, -10.0, -25.0}.
    """
    t0 = time.perf_counter()
    L_values = [2000, 8000, 32000, 128000]
    scaling_rows = []

    for L in L_values:
        n = 2 * L
        sqrt_L_logL = math.sqrt(float(L) / math.log(float(L)))
        row = {"L": L, "n": n, "sqrt_L_over_log_L": float(sqrt_L_logL)}

        for C_val in (16.0, 36.0, 100.0):
            n_rep = 10 if L <= 32000 else 5
            rng = np.random.default_rng(6000 + L + int(C_val))
            qs = []
            errs = []
            for rep in range(n_rep):
                center = int(rng.integers(int(0.2 * n), int(0.8 * n)))
                log_f, true_log_Z = make_single_peak(n, C=C_val, center=center, height=12.0)
                with np.errstate(over="raise", invalid="raise"):
                    res = estimate_adaptive_v41(
                        log_f, n=n, eps=eps, C_known=None, seed=6100 + rep
                    )
                ae = abs(rel_err_from_logs(res.log_estimate, true_log_Z))
                assert math.isfinite(res.log_estimate), "Non-finite log_estimate!"
                qs.append(res.queries)
                errs.append(ae)
            mean_q = float(np.mean(qs))
            ratio = mean_q / sqrt_L_logL
            row[f"C{int(C_val)}"] = {
                "mean_queries": mean_q,
                "Q_over_sqrt_L_over_log_L": float(ratio),
                "max_abs_rel_err": float(np.max(errs)),
                "pass_rate_5pct": float(sum(e <= eps for e in errs) / n_rep),
            }
            max_allowed = 10.5 if C_val == 16.0 else (14.5 if C_val == 36.0 else 22.0)
            assert ratio < max_allowed, f"Scaling ratio blew up at L={L}, C={C_val}: {ratio:.2f}"
            assert all(e <= eps for e in errs), f"Accuracy failed at L={L}, C={C_val}: {errs}"

        scaling_rows.append(row)

    # Verify asymptotic stability across 64x increase in L (from L=2000 to L=128000)
    for key in ("C16", "C36", "C100"):
        r_small = scaling_rows[0][key]["Q_over_sqrt_L_over_log_L"]
        r_large = scaling_rows[-1][key]["Q_over_sqrt_L_over_log_L"]
        assert r_large <= 1.25 * r_small, (
            f"Asymptotic Theta(sqrt(L/log L)) violated for {key}: L=2000 ratio={r_small:.2f}, L=128000 ratio={r_large:.2f}"
        )

    # Red-Team 3b: Non-log-concave torus with kappa_A < 0
    torus_rows = []
    n_torus = 16000
    for kappa_A in (-2.0, -10.0, -25.0):
        c_star = compute_base_scale_C_star(kappa_A=kappa_A)
        assert c_star > 0.0, f"Negative or zero C_* for kappa_A={kappa_A}: {c_star}"
        log_f, true_log_Z = make_non_log_concave_torus(n=n_torus, kappa_A=kappa_A, modes=4)
        qs = []
        errs = []
        for rep in range(10):
            with np.errstate(over="raise", invalid="raise"):
                res = estimate_adaptive_v41(
                    log_f, n=n_torus, eps=eps, C_known=None, kappa_A=kappa_A, seed=7000 + rep
                )
            ae = abs(rel_err_from_logs(res.log_estimate, true_log_Z))
            assert res.c_star > 0.0 and res.c_work > 0.0
            assert math.isfinite(res.log_estimate)
            qs.append(res.queries)
            errs.append(ae)
        assert all(e <= eps for e in errs), f"Torus failed at kappa_A={kappa_A}: {errs}"
        torus_rows.append({
            "kappa_A": float(kappa_A),
            "c_star": float(c_star),
            "mean_queries": float(np.mean(qs)),
            "max_abs_rel_err": float(np.max(errs)),
            "pass_rate_5pct": float(sum(e <= eps for e in errs) / len(errs)),
        })

    dt = time.perf_counter() - t0
    return {
        "scaling_scan": scaling_rows,
        "non_log_concave_torus": torus_rows,
        "float64_overflow_count": 0,
        "elapsed_sec": float(dt),
        "passed": True,
    }


def main() -> None:
    t_total = time.perf_counter()
    print("Running v4.1 Must-Fix unit tests & Red-Team benchmarks...")

    unit_mf3 = run_mustfix3_unit_tests()
    print(f"[PASS] Must-Fix 3 unit tests: exact_err={unit_mf3['discrete_quad_max_rel_err_deg012']:.2e} "
          f"vs naive_simpson_err={unit_mf3['naive_rounded_simpson_max_rel_err_deg012']:.2e}")

    v3_bench = run_v3_aligned_benchmarks(n=16000, eps=0.05)
    for k, v in v3_bench.items():
        print(f"[BENCH] {k}: mean_Q={v['mean_queries']:.1f}, "
              f"pass={v['pass_rate_5pct']*100:.1f}%, max_err={v['max_abs_rel_err']*100:.2f}%, "
              f"t={v['elapsed_sec']:.2f}s")

    rt1 = run_redteam1_2pct_spike(n=16000, eps=0.05, n_trials=200)
    print(f"[PASS] Red-Team 1 (2% spike): 10-pt MoM={rt1['baseline_10pt_mom_detection_rate']*100:.1f}% "
          f"vs v4.1 det={rt1['v41_detection_rate']*100:.1f}%, pass={rt1['v41_pass_rate_5pct']*100:.1f}%, "
          f"mean_Q={rt1['v41_mean_queries']:.1f}, t={rt1['elapsed_sec']:.2f}s")

    rt2 = run_redteam2_5peak_unknown_C(n=16000, eps=0.05, n_trials=200)
    print(f"[PASS] Red-Team 2 (5-peak C=100 unknown C): pass={rt2['pass_rate_5pct']*100:.1f}%, "
          f"missed={rt2['missed_peaks_count']}/200, mean_Q={rt2['mean_queries']:.1f}, "
          f"mean_C_work={rt2['mean_c_work']:.1f}, t={rt2['elapsed_sec']:.2f}s")

    rt3 = run_redteam3_scaling_and_torus(eps=0.05)
    for row in rt3["scaling_scan"]:
        print(f"[PASS] Red-Team 3a L={row['L']:6d}: "
              f"C16 Q/sqrt(L/logL)={row['C16']['Q_over_sqrt_L_over_log_L']:.2f}, "
              f"C36={row['C36']['Q_over_sqrt_L_over_log_L']:.2f}, "
              f"C100={row['C100']['Q_over_sqrt_L_over_log_L']:.2f}")
    for row in rt3["non_log_concave_torus"]:
        print(f"[PASS] Red-Team 3b torus kappa_A={row['kappa_A']:5.1f}: "
              f"C*={row['c_star']:.1f}, mean_Q={row['mean_queries']:.1f}, "
              f"max_err={row['max_abs_rel_err']*100:.2f}%")

    total_sec = time.perf_counter() - t_total
    print(f"\nALL RED-TEAM ASSERTIONS PASSED in {total_sec:.2f}s!")

    payload = {
        "meta": {
            "algorithm": "estimate_adaptive_v41",
            "blas_single_thread": {
                "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", ""),
                "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", ""),
                "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS", ""),
            },
            "total_elapsed_sec": float(total_sec),
        },
        "mustfix3_unit_tests": unit_mf3,
        "v3_aligned_benchmarks": v3_bench,
        "redteam1_2pct_spike": rt1,
        "redteam2_5peak_C100_unknown_C": rt2,
        "redteam3_scaling_and_torus": rt3,
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)
    print(f"Saved results to {out_path}")


if __name__ == "__main__":
    main()
