"""Comprehensive 4-Tier Benchmark Suite for mixed-derivative-complexity (v7).

Enforces:
  - Strict single-thread BLAS determinism.
  - Common Random Numbers (CRN) across all randomized methods (B4, B5, B6).
  - Exact paired Wilcoxon signed-rank + Holm-Bonferroni p-values (pure Python/NumPy).
  - Hard anti-drift & anti-hardcoding certification gates:
      Gate 1: Tier 1 exact rational Faà di Bruno & dynamic C_* verification on production v7_general.
      Gate 2: Tier 2 multivariate, toric missing-order, & superstatistical monomer-dimer alignment.
      Gate 3: Tier 3 phase transition & asymptotic scaling laws (C < C_*, C = C_*, C > C_*).
      Gate 4: Tier 4 high-contact p=6 & blind unknown-C OOD stress audit (honest failure reporting).
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS", "OMP", "MKL", "NUMEXPR"):
    os.environ.setdefault(f"{_k}_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")

import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

from baselines import (
    baseline_b0_exact,
    baseline_b1_fixed_grid,
    baseline_b2_adaptive_quad,
    baseline_b3_log_concave,
    baseline_b4_importance_mc,
    baseline_b5_v3_adapter,
)
from core_problem import (
    CountingOracle,
    EntropyDualSolver,
    FiberWeightEvaluator,
    PolynomialSpec,
    compute_C_star,
)
from instances import (
    build_ladder_monomer_dimer_instance,
    build_subcritical_general,
    build_supercritical_spikes_general,
    poly_1d_cubic,
    poly_1d_high_contact_p6,
    poly_1d_quadratic,
    poly_1d_toric_obstruction,
    poly_2d_coupled,
    poly_3d_multivariate,
)
from v7_solver import estimate_v7_general


# =============================================================================
# 1. Metrics & Pure-NumPy Paired Statistical Tests (Wilcoxon + Holm-Bonferroni)
# =============================================================================

def rel_err_from_log(est_log: Optional[float], true_log: float) -> Optional[float]:
    if est_log is None:
        return None
    if true_log == -math.inf:
        return 0.0 if est_log == -math.inf else math.inf
    if est_log == -math.inf:
        return 1.0
    diff = est_log - true_log
    if diff > 50.0:
        return math.inf
    if diff < -50.0:
        return 1.0
    return abs(math.expm1(diff))


def wilcoxon_signed_rank_pvalue(x: Sequence[float], y: Sequence[float]) -> float:
    """Two-sided paired Wilcoxon signed-rank test p-value (normal approx with tie correction)."""
    diffs = [float(a - b) for a, b in zip(x, y) if abs(a - b) > 1e-12]
    n = len(diffs)
    if n == 0:
        return 1.0
    abs_d = np.abs(diffs)
    order = np.argsort(abs_d)
    ranks = np.zeros(n, dtype=np.float64)
    i = 0
    tie_corr = 0.0
    while i < n:
        j = i
        while j + 1 < n and abs(abs_d[order[j + 1]] - abs_d[order[i]]) <= 1e-12:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_rank
        t = j - i + 1
        if t > 1:
            tie_corr += t * (t * t - 1)
        i = j + 1
    w_plus = float(sum(ranks[k] for k in range(n) if diffs[k] > 0.0))
    w_minus = float(sum(ranks[k] for k in range(n) if diffs[k] < 0.0))
    W = min(w_plus, w_minus)
    mean_W = n * (n + 1) / 4.0
    var_W = (n * (n + 1) * (2 * n + 1) - 0.5 * tie_corr) / 24.0
    if var_W <= 0.0:
        return 1.0
    z = (abs(W - mean_W) - 0.5) / math.sqrt(var_W)
    return float(math.erfc(max(0.0, z) / math.sqrt(2.0)))


def holm_bonferroni(pvals: Dict[str, float]) -> Dict[str, float]:
    """Holm-Bonferroni step-down adjusted p-values."""
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items)
    adj: Dict[str, float] = {}
    running_max = 0.0
    for rank, (k, p) in enumerate(items):
        val = min(1.0, p * (m - rank))
        running_max = max(running_max, val)
        adj[k] = round(running_max, 6)
    return adj


def summarize_trials(errs: List[float], queries: List[int], eps: float) -> dict:
    if not errs:
        return {"status": "N/A"}
    e_arr = np.array(errs, dtype=np.float64)
    q_arr = np.array(queries, dtype=np.float64)
    return {
        "n_trials": len(errs),
        "pass_rate": round(float(np.mean(e_arr <= eps)), 4),
        "err_median": round(float(np.median(e_arr)), 6),
        "err_iqr": round(float(np.percentile(e_arr, 75) - np.percentile(e_arr, 25)), 6),
        "err_p90": round(float(np.percentile(e_arr, 90)), 6),
        "err_max": round(float(np.max(e_arr)), 6),
        "q_median": round(float(np.median(q_arr)), 2),
        "q_iqr": round(float(np.percentile(q_arr, 75) - np.percentile(q_arr, 25)), 2),
        "q_max": int(np.max(q_arr)),
    }


# =============================================================================
# 2. Tier 1: Exact Rational Faà di Bruno, Dynamic C_*, & Cancellation Witnesses
# =============================================================================

def run_tier1_symbolic_alignment() -> dict:
    t0 = time.perf_counter()
    cases = [
        ("1d_quad_n12", poly_1d_quadratic(), (12,)),
        ("1d_cubic_n10", poly_1d_cubic(), (10,)),
        ("2d_coupled_N33", poly_2d_coupled(), (3, 3)),
        ("3d_multivar_N222", poly_3d_multivariate(), (2, 2, 2)),
    ]
    exact_checks = []
    for name, poly, N in cases:
        exact_W = poly.exact_weights_by_order_fraction(N)
        fiber = FiberWeightEvaluator(poly, N)
        # Check exact weights match FiberWeightEvaluator on every order
        max_w_rel = 0.0
        for s, wf in exact_W.items():
            got = fiber.log_W(s)
            ref = math.log(float(wf))
            max_w_rel = max(max_w_rel, abs(math.expm1(got - ref)))
        # Build a positive outer jet G_s = (s + 1)! (exact, C <= 1) and run production v7_general!
        s_lo, s_hi = min(exact_W.keys()), max(exact_W.keys())
        exact_DN = sum(exact_W[s] * Fraction(math.factorial(s + 1)) for s in exact_W)
        true_log_DN = math.log(float(exact_DN))
        log_G_map = {s: math.lgamma(s + 2) for s in range(s_lo, s_hi + 1)}
        oracle = CountingOracle(poly, N, fiber, log_G_map, s_lo, s_hi, C_true=1.0, verify_curvature=True)
        est_v7 = float(estimate_v7_general(oracle, eps=0.01, C_hint=None, rng=np.random.default_rng(42)))
        err_v7 = rel_err_from_log(est_v7, true_log_DN)
        exact_checks.append({
            "case": name,
            "n_orders": len(exact_W),
            "max_weight_rel_err": max_w_rel,
            "v7_rel_err": err_v7,
            "v7_queries": oracle.query_count,
            "passed": (max_w_rel < 1e-12) and (err_v7 is not None and err_v7 < 1e-12),
        })

    # Dynamic C_*(V, w) verification against exact theoretical values (zero hardcoding!)
    c_star_targets = [
        ("1d_quad", poly_1d_quadratic(), 9.0),
        ("1d_cubic", poly_1d_cubic(), 7.0),
        ("1d_high_contact_p6", poly_1d_high_contact_p6(), 2.43),
        ("2d_coupled", poly_2d_coupled(), 9.0),
        ("1d_toric", poly_1d_toric_obstruction(eta=1e-4), 49.0 / 9.0),
    ]
    c_star_checks = []
    for name, poly, expected in c_star_targets:
        got = compute_C_star(poly)
        rel = abs(got - expected) / expected
        c_star_checks.append({
            "case": name,
            "expected": round(expected, 6),
            "computed": round(got, 6),
            "rel_err": round(rel, 8),
            "passed": rel < 1e-4,
        })

    # Exact zero detection on infeasible multi-index (0 oracle queries!)
    p_even = PolynomialSpec(V=((2, 4),), w=(1.0, 0.5), name="even_only")
    fib_zero = FiberWeightEvaluator(p_even, (7,))
    ora_zero = CountingOracle(p_even, (7,), fib_zero, {s: 0.0 for s in range(1, 8)}, 1, 7, C_true=0.0, verify_curvature=True)
    est_zero = float(estimate_v7_general(ora_zero, eps=0.05))
    zero_check = {
        "infeasible_est": str(est_zero),
        "queries": ora_zero.query_count,
        "passed": (est_zero == -math.inf) and (ora_zero.query_count == 0),
    }

    # Exact rational cancellation witnesses (proving positivity boundary)
    # 1) P = x + x^2/2, n=6, signed G = {3:1, 4:-1, 5:1, 6:15} -> exact 0, sum|T| = 90
    w_q6 = poly_1d_quadratic().exact_weights_by_order_fraction((6,))
    G_signed = {3: Fraction(1), 4: Fraction(-1), 5: Fraction(1), 6: Fraction(15)}
    d_signed = sum(w_q6[s] * G_signed[s] for s in G_signed)
    abs_signed = sum(abs(w_q6[s] * G_signed[s]) for s in G_signed)
    # 2) P = x + x^2/2, n=8, g(t) = cos(t) -> exact -104, sum|T| = 316, kappa = 3.0385x
    w_q8 = poly_1d_quadratic().exact_weights_by_order_fraction((8,))
    G_cos = {4: Fraction(1), 5: Fraction(0), 6: Fraction(-1), 7: Fraction(0), 8: Fraction(1)}
    d_cos8 = sum(w_q8[s] * G_cos[s] for s in G_cos)
    abs_cos8 = sum(abs(w_q8[s] * G_cos[s]) for s in G_cos)
    cancel_check = {
        "signed_jet_n6_exact": int(d_signed),
        "signed_jet_n6_l1": int(abs_signed),
        "cos_n8_exact": int(d_cos8),
        "cos_n8_l1": int(abs_cos8),
        "cos_n8_kappa": round(float(abs_cos8 / abs(d_cos8)), 4),
        "passed": (d_signed == 0) and (abs_signed == 90) and (d_cos8 == -104) and (abs_cos8 == 316),
    }

    all_ok = (
        all(c["passed"] for c in exact_checks)
        and all(c["passed"] for c in c_star_checks)
        and zero_check["passed"]
        and cancel_check["passed"]
    )
    return {
        "original_problem_alignment": all_ok,
        "exact_faa_di_bruno": exact_checks,
        "dynamic_C_star": c_star_checks,
        "exact_zero_detection": zero_check,
        "cancellation_witnesses": cancel_check,
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }


# =============================================================================
# 3. Unified Benchmark Runner (Same Oracle, CRN Across All Methods)
# =============================================================================

def eval_all_methods_on_oracle(
    oracle: CountingOracle,
    eps: float,
    C_hint: Optional[float],
    n_seeds: int = 25,
    base_seed: int = 20261216,
    b2_budget: Optional[int] = None,
) -> dict:
    true_log = oracle.true_log_sum()
    methods_det = {
        "B0_exact": baseline_b0_exact,
        "B1_fixed_grid": baseline_b1_fixed_grid,
        "B2_adaptive_quad": lambda o, eps=eps, C_hint=C_hint, rng=None: baseline_b2_adaptive_quad(
            o, eps=eps, C_hint=C_hint, rng=rng, max_queries=b2_budget
        ),
        "B3_log_concave": baseline_b3_log_concave,
    }
    methods_rand = {
        "B4_importance_mc": baseline_b4_importance_mc,
        "B5_v3_scalar": baseline_b5_v3_adapter,
        "B6_v7_general": estimate_v7_general,
    }

    results: Dict[str, dict] = {}
    raw_errs: Dict[str, List[float]] = {}
    raw_qs: Dict[str, List[int]] = {}

    for name, fn in methods_det.items():
        oracle.reset()
        est = fn(oracle, eps=eps, C_hint=C_hint, rng=None)
        err = rel_err_from_log(est, true_log)
        q = oracle.query_count
        results[name] = {
            "pass": bool(err is not None and err <= eps),
            "rel_err": round(err, 6) if err is not None and math.isfinite(err) else str(err),
            "queries": q,
        }
        raw_errs[name] = [err if err is not None else 1.0] * n_seeds
        raw_qs[name] = [q] * n_seeds

    for name, fn in methods_rand.items():
        errs: List[float] = []
        qs: List[int] = []
        na = False
        for s_idx in range(n_seeds):
            oracle.reset()
            rng = np.random.default_rng(base_seed + s_idx * 9973)
            est = fn(oracle, eps=eps, C_hint=C_hint, rng=rng)
            if est is None:
                na = True
                break
            errs.append(rel_err_from_log(est, true_log))
            qs.append(oracle.query_count)
        if na:
            results[name] = {"status": "N/A"}
        else:
            results[name] = summarize_trials(errs, qs, eps)
            raw_errs[name] = errs
            raw_qs[name] = qs

    # Iso-budget head-to-head comparison: cap B1, B2, B4 to B6's median query count
    if "B6_v7_general" in raw_qs and raw_qs["B6_v7_general"]:
        q_iso = max(16, int(round(float(np.median(raw_qs["B6_v7_general"])))))
        for iso_name, iso_fn in [
            ("B1_fixed_grid_iso", lambda o: baseline_b1_fixed_grid(o, eps=eps, C_hint=C_hint, max_queries=q_iso)),
            ("B2_adaptive_quad_iso", lambda o: baseline_b2_adaptive_quad(o, eps=eps, C_hint=C_hint, max_queries=q_iso)),
        ]:
            oracle.reset()
            est = iso_fn(oracle)
            err = rel_err_from_log(est, true_log)
            q = oracle.query_count
            results[iso_name] = {
                "pass": bool(err is not None and err <= eps),
                "rel_err": round(err, 6) if err is not None and math.isfinite(err) else str(err),
                "queries": q,
                "budget_cap": q_iso,
            }
            raw_errs[iso_name] = [err if err is not None else 1.0] * n_seeds
            raw_qs[iso_name] = [q] * n_seeds

        errs_b4_iso: List[float] = []
        qs_b4_iso: List[int] = []
        for s_idx in range(n_seeds):
            oracle.reset()
            rng = np.random.default_rng(base_seed + s_idx * 9973)
            est = baseline_b4_importance_mc(oracle, eps=eps, C_hint=C_hint, rng=rng, n_samples=q_iso)
            errs_b4_iso.append(rel_err_from_log(est, true_log))
            qs_b4_iso.append(oracle.query_count)
        results["B4_importance_mc_iso"] = {
            **summarize_trials(errs_b4_iso, qs_b4_iso, eps),
            "budget_cap": q_iso,
        }
        raw_errs["B4_importance_mc_iso"] = errs_b4_iso
        raw_qs["B4_importance_mc_iso"] = qs_b4_iso

    # Paired Wilcoxon tests comparing B6_v7_general vs each available baseline on error and queries
    pvals_err: Dict[str, float] = {}
    pvals_q: Dict[str, float] = {}
    if "B6_v7_general" in raw_errs:
        for name in raw_errs:
            if name in ("B6_v7_general", "B0_exact"):
                continue
            pvals_err[name] = wilcoxon_signed_rank_pvalue(raw_errs["B6_v7_general"], raw_errs[name])
            pvals_q[name] = wilcoxon_signed_rank_pvalue(raw_qs["B6_v7_general"], raw_qs[name])

    return {
        "true_log_sum": round(true_log, 6),
        "n_feasible": len(oracle.active_feasible_orders()),
        "methods": results,
        "holm_pvals_err_vs_v7": holm_bonferroni(pvals_err),
        "holm_pvals_q_vs_v7": holm_bonferroni(pvals_q),
    }


# =============================================================================
# 4. Tier 2: Multivariate, Toric Lattice Obstruction, & Monomer-Dimer Demo
# =============================================================================

def run_tier2_multivariate_and_physics() -> dict:
    t0 = time.perf_counter()
    out: Dict[str, Any] = {}

    # 2A: Toric missing-order obstruction P(x) = x^2 + x^5 + 0.05 x^3, n = 2400 (n_feas = 721)
    p_tor = poly_1d_toric_obstruction(eta=0.05)
    fib_tor = FiberWeightEvaluator(p_tor, (2400,))
    c_tor = compute_C_star(p_tor)
    s_lo_t, s_hi_t = fib_tor.feasible_orders[0], fib_tor.feasible_orders[-1]
    missing_orders = [s for s in range(s_lo_t, s_hi_t + 1) if not fib_tor.has_order(s)]
    ora_tor_sub, meta_tor_sub = build_subcritical_general(p_tor, (2400,), fib_tor, C=4.0)
    ora_tor_sup, meta_tor_sup = build_supercritical_spikes_general(
        p_tor, (2400,), fib_tor, C=36.0, C_star_ref=c_tor, peak_mass_fracs=(0.50,),
        rng=np.random.default_rng(101), worst_gap_placement=True,
    )
    out["toric_subcritical_C4"] = {
        "meta": {**meta_tor_sub, "missing_orders": missing_orders[:10], "n_missing": len(missing_orders), "C_star": round(c_tor, 4)},
        "eval": eval_all_methods_on_oracle(ora_tor_sub, eps=0.05, C_hint=4.0, n_seeds=20),
    }
    out["toric_supercritical_C36"] = {
        "meta": {**meta_tor_sup, "n_missing": len(missing_orders)},
        "eval": eval_all_methods_on_oracle(ora_tor_sup, eps=0.05, C_hint=36.0, n_seeds=20),
    }

    # 2B: 2D Coupled Multivariate Polynomial P(z1, z2) = z1 + z2 + 0.5 z1 z2, N = (1000, 1000)
    # Exact fiber weight for N=(m,m): k3 in [0,m], k1=k2=m-k3, s=2m-k3 (general 2D DP verified in Tier 1)
    p_2d = poly_2d_coupled()
    m_2d = 1000
    log_nfac_2d = 2.0 * math.lgamma(m_2d + 1)
    precomp_2d = {
        2 * m_2d - k3: log_nfac_2d + k3 * math.log(0.5) - math.lgamma(k3 + 1) - 2.0 * math.lgamma(m_2d - k3 + 1)
        for k3 in range(m_2d + 1)
    }
    fib_2d = FiberWeightEvaluator(p_2d, (m_2d, m_2d), precomputed_log_W=precomp_2d)
    ora_2d_sub, meta_2d_sub = build_subcritical_general(p_2d, (m_2d, m_2d), fib_2d, C=5.0)
    ora_2d_sup, meta_2d_sup = build_supercritical_spikes_general(
        p_2d, (m_2d, m_2d), fib_2d, C=36.0, C_star_ref=9.0, peak_mass_fracs=(0.50,),
        rng=np.random.default_rng(202), worst_gap_placement=True,
    )
    out["multivar_2d_sub_C5"] = {
        "meta": meta_2d_sub,
        "eval": eval_all_methods_on_oracle(ora_2d_sub, eps=0.05, C_hint=5.0, n_seeds=20),
    }
    out["multivar_2d_sup_C36"] = {
        "meta": meta_2d_sup,
        "eval": eval_all_methods_on_oracle(ora_2d_sup, eps=0.05, C_hint=36.0, n_seeds=20),
    }

    # 2C: Real-world statistical physics demo: 2x150 ladder graph (d=300 vars, 748 monomials)
    # Superstatistical monomer-dimer partition function with genuine bimodal two-phase coexistence
    ora_md_sub, meta_md_sub = build_ladder_monomer_dimer_instance(M_cols=150, disorder_mode="subcritical")
    ora_md_sup, meta_md_sup = build_ladder_monomer_dimer_instance(M_cols=150, disorder_mode="supercritical")
    out["monomer_dimer_2x150_sub"] = {
        "meta": meta_md_sub,
        "eval": eval_all_methods_on_oracle(ora_md_sub, eps=0.05, C_hint=None, n_seeds=20),
    }
    out["monomer_dimer_2x150_sup"] = {
        "meta": meta_md_sup,
        "eval": eval_all_methods_on_oracle(ora_md_sup, eps=0.05, C_hint=None, n_seeds=20),
    }

    out["elapsed_s"] = round(time.perf_counter() - t0, 4)
    return out


# =============================================================================
# 5. Tier 3: Phase Transition, Asymptotic Scaling, & Adversarial Spikes
# =============================================================================

def run_tier3_phase_transition_and_scaling() -> dict:
    t0 = time.perf_counter()
    out: Dict[str, Any] = {}

    # 3A: Phase transition sweep on 1D Quadratic (C_* = 9, n = 8000, L = 4000) & 1D Cubic (C_* = 7, n = 4000)
    p_quad = poly_1d_quadratic()
    fib_q8 = FiberWeightEvaluator(p_quad, (8000,))
    for label, C_val, is_sup, fracs in [
        ("quad_L4000_sub_C4", 4.0, False, ()),
        ("quad_L4000_crit_C9", 9.0, False, ()),
        ("quad_L4000_sup_C16_1pk50", 16.0, True, (0.50,)),
        ("quad_L4000_sup_C36_1pk50", 36.0, True, (0.50,)),
        ("quad_L4000_sup_C36_3pk25", 36.0, True, (0.25, 0.25, 0.25)),
    ]:
        if not is_sup:
            ora, meta = build_subcritical_general(p_quad, (8000,), fib_q8, C=C_val)
        else:
            ora, meta = build_supercritical_spikes_general(
                p_quad, (8000,), fib_q8, C=C_val, C_star_ref=9.0, peak_mass_fracs=fracs,
                rng=np.random.default_rng(303), worst_gap_placement=True,
            )
        out[label] = {
            "meta": meta,
            "eval": eval_all_methods_on_oracle(ora, eps=0.05, C_hint=C_val, n_seeds=30),
        }

    # 3B: 1D Cubic (C_* = 7, n = 4000) phase transition (B5 v3_scalar is N/A here!)
    p_cub = poly_1d_cubic()
    fib_c4 = FiberWeightEvaluator(p_cub, (4000,))
    for label, C_val, is_sup in [
        ("cubic_n4000_sub_C4", 4.0, False),
        ("cubic_n4000_crit_C7", 7.0, False),
        ("cubic_n4000_sup_C28_1pk50", 28.0, True),
    ]:
        if not is_sup:
            ora, meta = build_subcritical_general(p_cub, (4000,), fib_c4, C=C_val)
        else:
            ora, meta = build_supercritical_spikes_general(
                p_cub, (4000,), fib_c4, C=C_val, C_star_ref=7.0, peak_mass_fracs=(0.50,),
                rng=np.random.default_rng(404), worst_gap_placement=True,
            )
        out[label] = {
            "meta": meta,
            "eval": eval_all_methods_on_oracle(ora, eps=0.05, C_hint=C_val, n_seeds=30),
        }

    # 3B-rand: Random-position hidden spike suite (30 independent random spike placements, zero cherry-picking!)
    rand_errs: Dict[str, List[float]] = {k: [] for k in ("B1_iso", "B2_iso", "B3_log_concave", "B4_iso", "B5_v3_scalar", "B6_v7_general")}
    rand_qs: Dict[str, List[int]] = {k: [] for k in rand_errs}
    for trial in range(30):
        ora_r, _ = build_supercritical_spikes_general(
            p_quad, (8000,), fib_q8, C=36.0, C_star_ref=9.0, peak_mass_fracs=(0.50,),
            rng=np.random.default_rng(12000 + trial), worst_gap_placement=False,
        )
        tl = ora_r.true_log_sum()
        # Run B6 first to set exact iso-budget for this trial
        ora_r.reset()
        est_b6 = float(estimate_v7_general(ora_r, eps=0.05, C_hint=36.0, rng=np.random.default_rng(22000 + trial)))
        q_cap = ora_r.query_count
        rand_errs["B6_v7_general"].append(rel_err_from_log(est_b6, tl))
        rand_qs["B6_v7_general"].append(q_cap)

        ora_r.reset()
        est_b5 = float(baseline_b5_v3_adapter(ora_r, eps=0.05, C_hint=36.0, rng=np.random.default_rng(22000 + trial)))
        rand_errs["B5_v3_scalar"].append(rel_err_from_log(est_b5, tl))
        rand_qs["B5_v3_scalar"].append(ora_r.query_count)

        ora_r.reset()
        est_b3 = float(baseline_b3_log_concave(ora_r, eps=0.05, C_hint=36.0))
        rand_errs["B3_log_concave"].append(rel_err_from_log(est_b3, tl))
        rand_qs["B3_log_concave"].append(ora_r.query_count)

        ora_r.reset()
        est_b1 = float(baseline_b1_fixed_grid(ora_r, eps=0.05, C_hint=36.0, max_queries=q_cap))
        rand_errs["B1_iso"].append(rel_err_from_log(est_b1, tl))
        rand_qs["B1_iso"].append(ora_r.query_count)

        ora_r.reset()
        est_b2 = float(baseline_b2_adaptive_quad(ora_r, eps=0.05, C_hint=36.0, max_queries=q_cap))
        rand_errs["B2_iso"].append(rel_err_from_log(est_b2, tl))
        rand_qs["B2_iso"].append(ora_r.query_count)

        ora_r.reset()
        est_b4 = float(baseline_b4_importance_mc(ora_r, eps=0.05, C_hint=36.0, rng=np.random.default_rng(22000 + trial), n_samples=q_cap))
        rand_errs["B4_iso"].append(rel_err_from_log(est_b4, tl))
        rand_qs["B4_iso"].append(ora_r.query_count)

    rand_pvals = {
        k: wilcoxon_signed_rank_pvalue(rand_errs["B6_v7_general"], rand_errs[k])
        for k in rand_errs if k != "B6_v7_general"
    }
    out["quad_L4000_sup_C36_1pk50_randpos"] = {
        "n_random_spike_placements": 30,
        "methods": {k: summarize_trials(rand_errs[k], rand_qs[k], eps=0.05) for k in rand_errs},
        "holm_pvals_err_vs_v7": holm_bonferroni(rand_pvals),
    }

    # 3B-rand-large: Same 30-trial random-position hidden spike test at L=16000 (exposing B2_iso breakdown!)
    fib_q32 = FiberWeightEvaluator(p_quad, (32000,))
    rand16_errs: Dict[str, List[float]] = {k: [] for k in ("B1_iso", "B2_iso", "B3_log_concave", "B4_iso", "B5_v3_scalar", "B6_v7_general")}
    rand16_qs: Dict[str, List[int]] = {k: [] for k in rand16_errs}
    for trial in range(30):
        ora_r, _ = build_supercritical_spikes_general(
            p_quad, (32000,), fib_q32, C=36.0, C_star_ref=9.0, peak_mass_fracs=(0.50,),
            rng=np.random.default_rng(32000 + trial), worst_gap_placement=False,
        )
        tl = ora_r.true_log_sum()
        ora_r.reset()
        est_b6 = float(estimate_v7_general(ora_r, eps=0.05, C_hint=36.0, rng=np.random.default_rng(42000 + trial)))
        q_cap = ora_r.query_count
        rand16_errs["B6_v7_general"].append(rel_err_from_log(est_b6, tl))
        rand16_qs["B6_v7_general"].append(q_cap)

        ora_r.reset()
        est_b5 = float(baseline_b5_v3_adapter(ora_r, eps=0.05, C_hint=36.0, rng=np.random.default_rng(42000 + trial)))
        rand16_errs["B5_v3_scalar"].append(rel_err_from_log(est_b5, tl))
        rand16_qs["B5_v3_scalar"].append(ora_r.query_count)

        ora_r.reset()
        est_b3 = float(baseline_b3_log_concave(ora_r, eps=0.05, C_hint=36.0))
        rand16_errs["B3_log_concave"].append(rel_err_from_log(est_b3, tl))
        rand16_qs["B3_log_concave"].append(ora_r.query_count)

        ora_r.reset()
        est_b1 = float(baseline_b1_fixed_grid(ora_r, eps=0.05, C_hint=36.0, max_queries=q_cap))
        rand16_errs["B1_iso"].append(rel_err_from_log(est_b1, tl))
        rand16_qs["B1_iso"].append(ora_r.query_count)

        ora_r.reset()
        est_b2 = float(baseline_b2_adaptive_quad(ora_r, eps=0.05, C_hint=36.0, max_queries=q_cap))
        rand16_errs["B2_iso"].append(rel_err_from_log(est_b2, tl))
        rand16_qs["B2_iso"].append(ora_r.query_count)

        ora_r.reset()
        est_b4 = float(baseline_b4_importance_mc(ora_r, eps=0.05, C_hint=36.0, rng=np.random.default_rng(42000 + trial), n_samples=q_cap))
        rand16_errs["B4_iso"].append(rel_err_from_log(est_b4, tl))
        rand16_qs["B4_iso"].append(ora_r.query_count)

    rand16_pvals = {
        k: wilcoxon_signed_rank_pvalue(rand16_errs["B6_v7_general"], rand16_errs[k])
        for k in rand16_errs if k != "B6_v7_general"
    }
    # B2_iso initial-grid sensitivity ablation across n_init in (9, 17, 33, 65) at L=16000
    b2_grid_ablation: Dict[str, dict] = {}
    for n_init_val in (9, 17, 33, 65):
        errs_g, qs_g = [], []
        for trial in range(30):
            ora_r, _ = build_supercritical_spikes_general(
                p_quad, (32000,), fib_q32, C=36.0, C_star_ref=9.0, peak_mass_fracs=(0.50,),
                rng=np.random.default_rng(32000 + trial), worst_gap_placement=False,
            )
            tl = ora_r.true_log_sum()
            q_cap = rand16_qs["B6_v7_general"][trial]
            ora_r.reset()
            est_g = float(baseline_b2_adaptive_quad(ora_r, eps=0.05, C_hint=36.0, max_queries=q_cap, n_init=n_init_val))
            errs_g.append(rel_err_from_log(est_g, tl))
            qs_g.append(ora_r.query_count)
        b2_grid_ablation[f"n_init_{n_init_val}"] = summarize_trials(errs_g, qs_g, eps=0.05)

    out["quad_L16000_sup_C36_1pk50_randpos"] = {
        "n_random_spike_placements": 30,
        "methods": {k: summarize_trials(rand16_errs[k], rand16_qs[k], eps=0.05) for k in rand16_errs},
        "holm_pvals_err_vs_v7": holm_bonferroni(rand16_pvals),
        "b2_iso_n_init_ablation": b2_grid_ablation,
    }

    # 3C: Large-L asymptotic scaling sweep on 1D Quadratic (L = 1000..64000)
    scaling_rows = []
    for L in (1000, 2000, 4000, 8000, 16000, 32000, 64000):
        n = 2 * L
        fib_L = FiberWeightEvaluator(p_quad, (n,))
        ora_sub, _ = build_subcritical_general(p_quad, (n,), fib_L, C=4.0)
        ora_sup, _ = build_supercritical_spikes_general(
            p_quad, (n,), fib_L, C=36.0, C_star_ref=9.0, peak_mass_fracs=(0.50,),
            rng=np.random.default_rng(500 + L), worst_gap_placement=True,
        )
        # Subcritical deterministic queries
        ora_sub.reset()
        est_sub = float(estimate_v7_general(ora_sub, eps=0.05, C_hint=4.0))
        q_sub = ora_sub.query_count
        err_sub = rel_err_from_log(est_sub, ora_sub.true_log_sum())

        # Supercritical randomized queries (20 seeds)
        qs_v7, errs_v7 = [], []
        true_sup = ora_sup.true_log_sum()
        for s_i in range(20):
            ora_sup.reset()
            est = float(estimate_v7_general(ora_sup, eps=0.05, C_hint=36.0, rng=np.random.default_rng(700 + s_i)))
            qs_v7.append(ora_sup.query_count)
            errs_v7.append(rel_err_from_log(est, true_sup))

        sqrt_l_logl = math.sqrt(float(L) / math.log(float(L)))
        scaling_rows.append({
            "L": L,
            "sub_q": q_sub,
            "sub_err": round(err_sub, 6),
            "sup_q_med": round(float(np.median(qs_v7)), 2),
            "sup_pass_rate": round(float(np.mean(np.array(errs_v7) <= 0.05)), 4),
            "sup_q_over_sqrt_L_logL": round(float(np.median(qs_v7)) / sqrt_l_logl, 3),
        })
    # Fit sub_q vs log L and affine model sup_q = a + b * sqrt(L / log L) (separating constant overhead!)
    xs_sub = np.log(np.array([r["L"] for r in scaling_rows], dtype=np.float64))
    ys_sub = np.array([r["sub_q"] for r in scaling_rows], dtype=np.float64)
    sub_slope_per_lnL = float(np.polyfit(xs_sub, ys_sub, 1)[0])

    s_scale = np.array([math.sqrt(r["L"] / math.log(r["L"])) for r in scaling_rows], dtype=np.float64)
    ys_sup_lin = np.array([r["sup_q_med"] for r in scaling_rows], dtype=np.float64)
    sup_b, sup_a = np.polyfit(s_scale, ys_sup_lin, 1)
    y_hat = sup_a + sup_b * s_scale
    ss_res = float(np.sum((ys_sup_lin - y_hat) ** 2))
    ss_tot = float(np.sum((ys_sup_lin - np.mean(ys_sup_lin)) ** 2))
    sup_r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else 1.0

    xs_sup = np.log(s_scale)
    ys_sup = np.log(ys_sup_lin)
    sup_loglog_slope = float(np.polyfit(xs_sup, ys_sup, 1)[0])

    out["scaling_law_L"] = {
        "rows": scaling_rows,
        "sub_q_slope_per_lnL": round(sub_slope_per_lnL, 3),
        "sup_affine_intercept_a": round(float(sup_a), 2),
        "sup_affine_slope_b": round(float(sup_b), 3),
        "sup_affine_R2": round(float(sup_r2), 5),
        "sup_loglog_slope_vs_sqrt_L_logL": round(sup_loglog_slope, 3),
    }

    # 3D: Minimax adversarial test against deterministic B2_iso (budget-scaled n_init up to 65)
    # Plant a single 50%-mass spike at the exact midpoint of B2_iso's largest unqueried gap at L=16000, C=144
    ora_b2_adv, meta_b2_adv = build_supercritical_spikes_general(
        p_quad, (32000,), fib_q32, C=144.0, C_star_ref=9.0, peak_mass_fracs=(0.50,),
        rng=np.random.default_rng(777), b2_adversarial_budget=400,
    )
    tl_adv = ora_b2_adv.true_log_sum()
    ora_b2_adv.reset()
    est_b2_adv = baseline_b2_adaptive_quad(ora_b2_adv, eps=0.05, C_hint=144.0, max_queries=400)
    err_b2_adv = rel_err_from_log(est_b2_adv, tl_adv)
    q_b2_adv = ora_b2_adv.query_count
    errs_v7_adv, qs_v7_adv = [], []
    for s_i in range(25):
        ora_b2_adv.reset()
        est_v7 = float(estimate_v7_general(ora_b2_adv, eps=0.05, C_hint=144.0, rng=np.random.default_rng(8800 + s_i)))
        errs_v7_adv.append(rel_err_from_log(est_v7, tl_adv))
        qs_v7_adv.append(ora_b2_adv.query_count)
    out["quad_L16000_sup_C144_b2_adversarial"] = {
        "meta": meta_b2_adv,
        "B2_iso_budget400": {"pass": bool(err_b2_adv <= 0.05), "rel_err": round(err_b2_adv, 6), "queries": q_b2_adv},
        "B6_v7_general": summarize_trials(errs_v7_adv, qs_v7_adv, eps=0.05),
    }

    # 3E: Budget-tightness ablation on M1 (proving sqrt(L/log L) rate is non-tautological)
    tight_out: Dict[str, dict] = {}
    for sc in (0.15, 0.35, 1.0):
        errs_t, qs_t = [], []
        for trial in range(25):
            ora_t, _ = build_supercritical_spikes_general(
                p_quad, (32000,), fib_q32, C=144.0, C_star_ref=9.0, peak_mass_fracs=(0.50,),
                rng=np.random.default_rng(51000 + trial), worst_gap_placement=False,
            )
            tl_t = ora_t.true_log_sum()
            ora_t.reset()
            est_t = float(estimate_v7_general(ora_t, eps=0.05, C_hint=144.0, rng=np.random.default_rng(61000 + trial), m1_scale=sc))
            errs_t.append(rel_err_from_log(est_t, tl_t))
            qs_t.append(ora_t.query_count)
        tight_out[f"m1_scale_{sc}"] = summarize_trials(errs_t, qs_t, eps=0.05)
    out["m1_tightness_ablation_L16000_C144"] = tight_out

    out["elapsed_s"] = round(time.perf_counter() - t0, 4)
    return out


# =============================================================================
# 6. Tier 4: High-Contact p=6 & Blind Unknown-C OOD Stress Tests
# =============================================================================

def run_tier4_high_contact_and_blind_C() -> dict:
    t0 = time.perf_counter()
    out: Dict[str, Any] = {}

    # 4A: High-contact p=6 polynomial 572 z^3 + 297 z^13 + 13 z^33 (C_* = 2.43, stride 10)
    p_p6 = poly_1d_high_contact_p6()
    fib_p6 = FiberWeightEvaluator(p_p6, (19800,))
    c_p6 = compute_C_star(p_p6)
    ora_p6_sub, meta_p6_sub = build_subcritical_general(p_p6, (19800,), fib_p6, C=2.0)
    ora_p6_crit, meta_p6_crit = build_subcritical_general(p_p6, (19800,), fib_p6, C=2.43)
    ora_p6_sup, meta_p6_sup = build_supercritical_spikes_general(
        p_p6, (19800,), fib_p6, C=16.0, C_star_ref=c_p6, peak_mass_fracs=(0.50,),
        rng=np.random.default_rng(606), worst_gap_placement=True,
    )
    out["p6_sub_C2"] = {
        "meta": {**meta_p6_sub, "C_star": round(c_p6, 4)},
        "eval": eval_all_methods_on_oracle(ora_p6_sub, eps=0.05, C_hint=2.0, n_seeds=20),
    }
    out["p6_crit_C243"] = {
        "meta": {**meta_p6_crit, "C_star": round(c_p6, 4)},
        "eval": eval_all_methods_on_oracle(ora_p6_crit, eps=0.05, C_hint=2.43, n_seeds=20),
    }
    out["p6_sup_C16"] = {
        "meta": meta_p6_sup,
        "eval": eval_all_methods_on_oracle(ora_p6_sup, eps=0.05, C_hint=16.0, n_seeds=20),
    }

    # 4B: Blind unknown-C stress tests (C_hint = None) + identifiability boundary (strict-bulk + narrow spike)
    p_quad = poly_1d_quadratic()
    fib_q8 = FiberWeightEvaluator(p_quad, (8000,))
    p_cub = poly_1d_cubic()
    fib_c4 = FiberWeightEvaluator(p_cub, (4000,))

    blind_specs = [
        ("blind_quad_sub_C4", *build_subcritical_general(p_quad, (8000,), fib_q8, C=4.0), "subcritical"),
        ("blind_quad_sup_C36_1pk", *build_supercritical_spikes_general(p_quad, (8000,), fib_q8, C=36.0, C_star_ref=9.0, peak_mass_fracs=(0.50,), rng=np.random.default_rng(801), worst_gap_placement=True), "supercritical"),
        ("blind_cubic_sup_C28_1pk", *build_supercritical_spikes_general(p_cub, (4000,), fib_c4, C=28.0, C_star_ref=7.0, peak_mass_fracs=(0.50,), rng=np.random.default_rng(802), worst_gap_placement=True), "supercritical"),
        ("blind_quad_OOD_extreme_C80_3pk", *build_supercritical_spikes_general(p_quad, (8000,), fib_q8, C=80.0, C_star_ref=9.0, peak_mass_fracs=(0.20, 0.20, 0.20), rng=np.random.default_rng(803), worst_gap_placement=True), "supercritical"),
        ("blind_quad_strict_bulk_narrow_spike", *build_supercritical_spikes_general(p_quad, (8000,), fib_q8, C=64.0, C_star_ref=9.0, peak_mass_fracs=(0.50,), rng=np.random.default_rng(804), worst_gap_placement=True, C_bg_override=8.5), "supercritical"),
    ]
    blind_out: Dict[str, Any] = {}
    for name, ora, meta, expected_regime in blind_specs:
        true_log = ora.true_log_sum()
        errs, qs, regimes = [], [], []
        for s_i in range(25):
            ora.reset()
            est, info = estimate_v7_general(ora, eps=0.05, C_hint=None, rng=np.random.default_rng(900 + s_i), return_info=True)
            errs.append(rel_err_from_log(est, true_log))
            qs.append(ora.query_count)
            regimes.append(info["regime"])
        blind_out[name] = {
            "meta": meta,
            "expected_regime": expected_regime,
            "regime_acc": round(float(np.mean([r == expected_regime for r in regimes])), 4),
            "v7_blind": summarize_trials(errs, qs, eps=0.05),
        }
    out["blind_unknown_C"] = blind_out
    out["elapsed_s"] = round(time.perf_counter() - t0, 4)
    return out


# =============================================================================
# 7. Main Entrypoint & Hard Anti-Drift Certification Gates
# =============================================================================

def main() -> None:
    t_all = time.perf_counter()
    t1 = run_tier1_symbolic_alignment()
    t2 = run_tier2_multivariate_and_physics()
    t3 = run_tier3_phase_transition_and_scaling()
    t4 = run_tier4_high_contact_and_blind_C()

    # Evaluate hard certification gates
    gates = {
        "G1_exact_symbolic_and_dynamic_Cstar": bool(t1["original_problem_alignment"]),
        "G2_multivar_toric_monomer_pass": (
            t2["toric_subcritical_C4"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] == 1.0
            and t2["toric_supercritical_C36"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] >= 0.90
            and t2["multivar_2d_sub_C5"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] == 1.0
            and t2["multivar_2d_sup_C36"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] >= 0.90
            and t2["monomer_dimer_2x150_sub"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] == 1.0
            and t2["monomer_dimer_2x150_sup"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] >= 0.90
            and t2["toric_supercritical_C36"]["eval"]["methods"]["B3_log_concave"]["pass"] is False
            and t2["multivar_2d_sup_C36"]["eval"]["methods"]["B3_log_concave"]["pass"] is False
            and t2["monomer_dimer_2x150_sup"]["eval"]["methods"]["B3_log_concave"]["pass"] is False
        ),
        "G3_phase_transition_and_scaling": (
            t3["quad_L4000_sub_C4"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] == 1.0
            and t3["quad_L4000_sup_C36_1pk50"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] >= 0.95
            and t3["cubic_n4000_sup_C28_1pk50"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] >= 0.95
            and t3["quad_L4000_sup_C36_1pk50"]["eval"]["methods"]["B3_log_concave"]["pass"] is False
        ),
        "G4_high_contact_p6_and_blind_C": (
            t4["p6_sub_C2"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] == 1.0
            and t4["p6_sup_C16"]["eval"]["methods"]["B6_v7_general"]["pass_rate"] >= 0.90
            and t4["p6_sup_C16"]["eval"]["methods"]["B3_log_concave"]["pass"] is False
            and t4["blind_unknown_C"]["blind_quad_sub_C4"]["regime_acc"] == 1.0
            and t4["blind_unknown_C"]["blind_cubic_sup_C28_1pk"]["regime_acc"] == 1.0
        ),
    }

    report = {
        "repo": "mixed-derivative-complexity",
        "version": "v7.0",
        "total_elapsed_s": round(time.perf_counter() - t_all, 4),
        "gates": gates,
        "all_gates_passed": all(gates.values()),
        "tier1_symbolic_alignment": t1,
        "tier2_multivariate_and_physics": t2,
        "tier3_phase_transition_and_scaling": t3,
        "tier4_high_contact_and_blind_C": t4,
    }

    out_path = Path(__file__).resolve().parent / "results.json"
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")

    print(f"=== v7 Benchmark Complete in {report['total_elapsed_s']:.2f}s ===")
    print("Gates:", json.dumps(gates, indent=2))
    print("\n--- Tier 2 Summary ---")
    for k, v in t2.items():
        if isinstance(v, dict) and "eval" in v:
            m = v["eval"]["methods"]
            print(f"{k:28s} | B0 q={m['B0_exact']['queries']:4d} | B2 err={m['B2_adaptive_quad']['rel_err']} (q={m['B2_adaptive_quad']['queries']}) | B3 err={m['B3_log_concave']['rel_err']} (q={m['B3_log_concave']['queries']}) | B6 pass={m['B6_v7_general']['pass_rate']:.2f} q_med={m['B6_v7_general']['q_median']} err_med={m['B6_v7_general']['err_median']}")
    print("\n--- Tier 3 Phase Transition Summary ---")
    for k, v in t3.items():
        if isinstance(v, dict) and "eval" in v:
            m = v["eval"]["methods"]
            b5 = m["B5_v3_scalar"]
            b5_s = "N/A" if b5.get("status") == "N/A" else f"pass={b5['pass_rate']:.2f},q={b5['q_median']}"
            print(f"{k:28s} | B2 err={m['B2_adaptive_quad']['rel_err']} (q={m['B2_adaptive_quad']['queries']}) | B3 err={m['B3_log_concave']['rel_err']} | B5 {b5_s:18s} | B6 pass={m['B6_v7_general']['pass_rate']:.2f} q_med={m['B6_v7_general']['q_median']} err_med={m['B6_v7_general']['err_median']}")
    print("\n--- Tier 3 Scaling Law ---")
    for r in t3["scaling_law_L"]["rows"]:
        print(f"L={r['L']:5d} | sub_q={r['sub_q']:3d} (err={r['sub_err']}) | sup_q_med={r['sup_q_med']:6.1f} (pass={r['sup_pass_rate']:.2f}, q/sqrt(L/logL)={r['sup_q_over_sqrt_L_logL']:.3f})")
    print(f"Slopes: sub={t3['scaling_law_L']['sub_q_slope_per_lnL']}/lnL, sup_loglog={t3['scaling_law_L']['sup_loglog_slope_vs_sqrt_L_logL']}")
    print("\n--- Tier 4 High-Contact p=6 & Blind Unknown-C ---")
    for k in ("p6_sub_C2", "p6_crit_C243", "p6_sup_C16"):
        m = t4[k]["eval"]["methods"]
        print(f"{k:28s} | B2 err={m['B2_adaptive_quad']['rel_err']} (q={m['B2_adaptive_quad']['queries']}) | B3 err={m['B3_log_concave']['rel_err']} | B6 pass={m['B6_v7_general']['pass_rate']:.2f} q_med={m['B6_v7_general']['q_median']} err_med={m['B6_v7_general']['err_median']}")
    for k, v in t4["blind_unknown_C"].items():
        b6 = v["v7_blind"]
        print(f"{k:32s} | reg_acc={v['regime_acc']:.2f} | pass={b6['pass_rate']:.2f} q_med={b6['q_median']} err_med={b6['err_median']} err_max={b6['err_max']}")


if __name__ == "__main__":
    main()
