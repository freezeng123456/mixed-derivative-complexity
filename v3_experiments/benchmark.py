"""
Comprehensive Reproducible Benchmark Suite for Mixed-Derivative Complexity (v3).

Single-threaded (OPENBLAS_NUM_THREADS=1) head-to-head comparison of:
  - Deterministic Baseline (v2) & Deterministic Quadratic Upgrade (v3)
  - v2 Randomized Supercritical MoM
  - v3 Adaptive Multi-Peak MoM (known C)
  - v3 Adaptive Multi-Peak MoM (unknown C, auto-detected via 2nd-difference probe)

Covers:
  Exp 1: Phase transition C in {4, 9, 16, 36} + unknown-C regime detection accuracy
  Exp 2: Deterministic eps convergence (v2 vs v3 quadratic)
  Exp 3: Single-peak compactly supported hidden spikes (50% / 80%, worst & random)
  Exp 4: Non-flat-bottom curvature-legal bimodal (50/50 & 18/82)
  Exp 5: Adversarial 3-peak & 5-peak hidden spikes (C=16, 36, 64, and extreme C=100 boundary)
  Exp 6: eps parameter sensitivity (v2 vs v3)
  Exp 7: Larger-scale L query complexity scaling law up to L=128,000 (n=256,000)

Outputs: results.json
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Dict, List

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

import improved_algo as algo


def rel_err(est_log: float, true_log: float) -> float:
    return math.expm1(est_log - true_log)


def summarize_trials(errs: List[float], queries: List[int]) -> Dict[str, float]:
    e = np.asarray(errs, dtype=np.float64)
    ae = np.abs(e)
    q = np.asarray(queries, dtype=np.float64)
    return {
        "n_trials": int(len(e)),
        "pass_rate_10pct": float(np.mean(ae < 0.10)),
        "pass_rate_5pct": float(np.mean(ae < 0.05)),
        "median_abs_err": float(np.median(ae)),
        "p90_abs_err": float(np.percentile(ae, 90)),
        "p95_abs_err": float(np.percentile(ae, 95)),
        "max_overestimate": float(np.max(e)),
        "max_underestimate": float(np.min(e)),
        "mean_queries": float(np.mean(q)),
        "median_queries": float(np.median(q)),
        "max_queries": int(np.max(q)),
    }


def eval_v2_v3_on_oracle(
    oracle: algo.OuterDerivativeOracle,
    C: float,
    rng: np.random.Generator,
    n_trials: int = 200,
    eps: float = 0.05,
    run_unknown_C: bool = True,
) -> Dict:
    tv = oracle.true_log_sum()

    oracle.reset_queries()
    det_v2_est = algo.estimate_deterministic(oracle, eps=eps)
    det_v2_err = rel_err(det_v2_est, tv)
    det_v2_q = oracle.query_count

    e2, q2 = [], []
    e3, q3 = [], []
    e3u, q3u = [], []
    regimes: List[str] = []

    for _ in range(n_trials):
        oracle.reset_queries()
        est2 = algo.estimate_randomized_supercritical(oracle, eps=eps, C=C, rng=rng)
        e2.append(rel_err(est2, tv))
        q2.append(oracle.query_count)

        oracle.reset_queries()
        est3 = algo.estimate_adaptive_v3(oracle, eps=eps, C=C, rng=rng)
        e3.append(rel_err(est3, tv))
        q3.append(oracle.query_count)

        if run_unknown_C:
            oracle.reset_queries()
            est3u, info = algo.estimate_adaptive_v3(
                oracle, eps=eps, C=None, rng=rng, return_info=True
            )
            e3u.append(rel_err(est3u, tv))
            q3u.append(oracle.query_count)
            regimes.append(info["regime"])

    s2 = summarize_trials(e2, q2)
    s3 = summarize_trials(e3, q3)
    out = {
        "det_rel_err": det_v2_err,
        "det_queries": det_v2_q,
        "v2": s2,
        "v3": s3,
        "query_reduction_v3_vs_v2_pct": float(
            (1.0 - s3["mean_queries"] / max(1e-9, s2["mean_queries"])) * 100.0
        ),
    }
    if run_unknown_C:
        s3u = summarize_trials(e3u, q3u)
        expected_reg = "subcritical" if C <= 9.0 else "supercritical"
        out["v3_unknown_C"] = s3u
        out["regime_detect_acc"] = float(
            sum(r == expected_reg for r in regimes) / max(1, len(regimes))
        )
        out["query_reduction_v3_unkC_vs_v2_pct"] = float(
            (1.0 - s3u["mean_queries"] / max(1e-9, s2["mean_queries"])) * 100.0
        )
    return out


def run_all_benchmarks(seed: int = 20261215) -> Dict:
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    results: Dict = {
        "meta": {
            "version": "v3",
            "date": "2026-12-15",
            "seed": seed,
            "n_trials_main": 200,
            "openblas_num_threads": os.environ.get("OPENBLAS_NUM_THREADS", "unset"),
        }
    }

    # -------------------------------------------------------------------------
    # Exp 1: Critical Threshold & Full Phase Transition C in {4, 9, 16, 36}
    # -------------------------------------------------------------------------
    n_main = 16000
    L_main = n_main // 2
    lm_main = algo.log_matching_count_array(n_main)
    d2_lm = lm_main[2:] - 2.0 * lm_main[1:-1] + lm_main[:-2]
    ks_mid = np.arange(1, L_main, dtype=np.float64)
    neg_scaled = -(n_main - ks_mid) * d2_lm
    c_crit_num = float(np.min(neg_scaled))
    k_crit_num = int(ks_mid[int(np.argmin(neg_scaled))])

    phase_scan = []
    for C in [4.0, 9.0, 16.0, 36.0]:
        if C <= 9.0:
            oracle, meta = algo.build_subcritical_instance(n_main, C=C)
            scenario = "subcritical_unimodal" if C < 9.0 else "critical_unimodal"
        else:
            gc, gw = algo.find_largest_deterministic_gap_center(n_main, C=C, eps=0.05)
            oracle, meta = algo.build_supercritical_spike_instance(
                n_main, C=C, target_mass_frac=0.50, k0=gc
            )
            meta["det_gap_width"] = gw
            scenario = "supercritical_50pct_worst_spike"

        comp = eval_v2_v3_on_oracle(oracle, C=C, rng=rng, n_trials=200, eps=0.05)
        phase_scan.append(
            {
                "C": C,
                "scenario": scenario,
                "max_curvature": meta["max_curvature"],
                **comp,
                "instance_meta": meta,
            }
        )

    results["phase_transition"] = {
        "n": n_main,
        "L": L_main,
        "numerical_C_crit": c_crit_num,
        "k_crit": k_crit_num,
        "scan": phase_scan,
    }

    # -------------------------------------------------------------------------
    # Exp 2: Deterministic eps Convergence on Subcritical C=4 (v2 vs v3)
    # -------------------------------------------------------------------------
    oracle_sub, meta_sub = algo.build_subcritical_instance(n_main, C=4.0)
    tv_sub = oracle_sub.true_log_sum()
    det_eps_sweep = []
    for eps in [0.10, 0.05, 0.02, 0.01, 0.005, 0.002]:
        oracle_sub.reset_queries()
        est_v2 = algo.estimate_deterministic(oracle_sub, eps=eps)
        q_v2 = oracle_sub.query_count

        oracle_sub.reset_queries()
        est_v3 = algo.estimate_deterministic_v3(oracle_sub, eps=eps)
        q_v3 = oracle_sub.query_count

        det_eps_sweep.append(
            {
                "eps": eps,
                "v2_rel_err": rel_err(est_v2, tv_sub),
                "v2_queries": q_v2,
                "v3_rel_err": rel_err(est_v3, tv_sub),
                "v3_queries": q_v3,
            }
        )
    results["deterministic_eps_convergence"] = {
        "n": n_main,
        "C": 4.0,
        "max_curvature": meta_sub["max_curvature"],
        "sweep": det_eps_sweep,
    }

    # -------------------------------------------------------------------------
    # Exp 3: Single-Peak Supercritical Hidden Spikes (50% & 80%, Worst & Random)
    # -------------------------------------------------------------------------
    spike_benchmarks = []
    for C in [16.0, 36.0]:
        gc, gw = algo.find_largest_deterministic_gap_center(n_main, C=C, eps=0.05)
        _, _, f0, f1 = algo.build_flat_background(n_main, C=C)
        for frac in [0.50, 0.80]:
            oracle_w, meta_w = algo.build_supercritical_spike_instance(
                n_main, C=C, target_mass_frac=frac, k0=gc
            )
            assert meta_w["max_tail_leakage"] == 0.0
            comp_w = eval_v2_v3_on_oracle(oracle_w, C=C, rng=rng, n_trials=200, eps=0.05)
            spike_benchmarks.append(
                {
                    "C": C,
                    "mass_frac": frac,
                    "placement": "worst_case_det_gap_center",
                    "k0": meta_w["k0"],
                    "R": meta_w["R"],
                    "W": meta_w["W"],
                    "H": meta_w["H"],
                    "actual_mass_frac": meta_w["actual_mass_frac"],
                    "max_curvature": meta_w["max_curvature"],
                    "max_tail_leakage": meta_w["max_tail_leakage"],
                    "det_gap_width": gw,
                    **comp_w,
                }
            )

            # Random placement: 20 distinct random locations x 10 trials = 200 total
            R_margin = meta_w["R"] + 15
            lo_pos = f0 + R_margin
            hi_pos = f1 - R_margin
            n_locs = 20
            trials_per_loc = 10
            loc_k0s = [int(rng.integers(lo_pos, hi_pos + 1)) for _ in range(n_locs)]
            det_r_errs, det_r_qs = [], []
            v2_r_errs, v2_r_qs = [], []
            v3_r_errs, v3_r_qs = [], []
            v3u_r_errs, v3u_r_qs = [], []
            reg_ok = 0
            for k0_rand in loc_k0s:
                oracle_r, meta_r = algo.build_supercritical_spike_instance(
                    n_main, C=C, target_mass_frac=frac, k0=k0_rand
                )
                assert meta_r["max_tail_leakage"] == 0.0
                tv_r = oracle_r.true_log_sum()
                oracle_r.reset_queries()
                det_r_errs.append(rel_err(algo.estimate_deterministic(oracle_r, eps=0.05), tv_r))
                det_r_qs.append(oracle_r.query_count)
                for _ in range(trials_per_loc):
                    oracle_r.reset_queries()
                    v2_r_errs.append(
                        rel_err(
                            algo.estimate_randomized_supercritical(oracle_r, eps=0.05, C=C, rng=rng),
                            tv_r,
                        )
                    )
                    v2_r_qs.append(oracle_r.query_count)

                    oracle_r.reset_queries()
                    v3_r_errs.append(
                        rel_err(
                            algo.estimate_adaptive_v3(oracle_r, eps=0.05, C=C, rng=rng),
                            tv_r,
                        )
                    )
                    v3_r_qs.append(oracle_r.query_count)

                    oracle_r.reset_queries()
                    est_u, info_u = algo.estimate_adaptive_v3(
                        oracle_r, eps=0.05, C=None, rng=rng, return_info=True
                    )
                    v3u_r_errs.append(rel_err(est_u, tv_r))
                    v3u_r_qs.append(oracle_r.query_count)
                    if info_u["regime"] == "supercritical":
                        reg_ok += 1

            det_r_arr = np.asarray(det_r_errs, dtype=np.float64)
            s2_r = summarize_trials(v2_r_errs, v2_r_qs)
            s3_r = summarize_trials(v3_r_errs, v3_r_qs)
            s3u_r = summarize_trials(v3u_r_errs, v3u_r_qs)
            spike_benchmarks.append(
                {
                    "C": C,
                    "mass_frac": frac,
                    "placement": "random_in_flat_window",
                    "n_random_locations": n_locs,
                    "trials_per_location": trials_per_loc,
                    "det_pass_rate_10pct": float(np.mean(np.abs(det_r_arr) < 0.10)),
                    "det_median_abs_err": float(np.median(np.abs(det_r_arr))),
                    "det_mean_queries": float(np.mean(det_r_qs)),
                    "v2": s2_r,
                    "v3": s3_r,
                    "v3_unknown_C": s3u_r,
                    "regime_detect_acc": float(reg_ok / (n_locs * trials_per_loc)),
                    "query_reduction_v3_vs_v2_pct": float(
                        (1.0 - s3_r["mean_queries"] / max(1e-9, s2_r["mean_queries"])) * 100.0
                    ),
                }
            )

    results["supercritical_spikes"] = spike_benchmarks

    # -------------------------------------------------------------------------
    # Exp 4: Non-Flat-Bottom Curvature-Legal Bimodal Benchmarks (50/50 & 18/82)
    # -------------------------------------------------------------------------
    bimodal_benchmarks = []
    for C in [16.0, 36.0]:
        for lfrac in [0.50, 0.18]:
            oracle_bi, meta_bi = algo.build_nonflat_bimodal_instance(
                n_main, C=C, left_mass_frac=lfrac
            )
            comp_bi = eval_v2_v3_on_oracle(oracle_bi, C=C, rng=rng, n_trials=200, eps=0.05)
            bimodal_benchmarks.append(
                {
                    "C": C,
                    "split": f"{int(round(lfrac * 100))}/{int(round((1 - lfrac) * 100))}",
                    "actual_left_frac": meta_bi["actual_left_frac"],
                    "valley_depth_log": meta_bi["valley_depth_log"],
                    "valley_min_abs_d2": meta_bi["valley_min_abs_d2"],
                    "max_curvature": meta_bi["max_curvature"],
                    **comp_bi,
                }
            )

    results["nonflat_bimodal"] = bimodal_benchmarks

    # -------------------------------------------------------------------------
    # Exp 5: Adversarial 3-Peak & 5-Peak Multi-Spike Benchmarks (Zero Tail Leakage)
    # -------------------------------------------------------------------------
    multipeak_configs = [
        ("3-peak_C16_25x3", 16.0, [0.25, 0.25, 0.25]),
        ("3-peak_C36_25x3", 36.0, [0.25, 0.25, 0.25]),
        ("5-peak_C36_15x5", 36.0, [0.15, 0.15, 0.15, 0.15, 0.15]),
        ("5-peak_C36_asym", 36.0, [0.20, 0.15, 0.12, 0.10, 0.08]),
        ("5-peak_C64_narrow_12x5", 64.0, [0.12, 0.12, 0.12, 0.12, 0.12]),
        ("5-peak_C100_extreme_10x5", 100.0, [0.10, 0.10, 0.10, 0.10, 0.10]),
    ]
    multipeak_benchmarks = []
    for label, C_mp, fracs in multipeak_configs:
        oracle_mp, meta_mp = algo.build_multipeak_spike_instance(
            n_main, C=C_mp, peak_mass_fracs=fracs
        )
        assert meta_mp["max_tail_leakage"] == 0.0
        assert meta_mp["max_curvature"] <= C_mp + 1e-9
        comp_mp = eval_v2_v3_on_oracle(oracle_mp, C=C_mp, rng=rng, n_trials=200, eps=0.05)
        multipeak_benchmarks.append(
            {
                "label": label,
                "C": C_mp,
                "K": len(fracs),
                "peak_mass_fracs": fracs,
                "min_W": meta_mp["min_W"],
                "max_W": meta_mp["max_W"],
                "peak_widths": [p["W"] for p in meta_mp["peaks"]],
                "actual_total_spike_frac": meta_mp["actual_total_spike_frac"],
                "max_curvature": meta_mp["max_curvature"],
                "max_tail_leakage": meta_mp["max_tail_leakage"],
                **comp_mp,
            }
        )

    results["multipeak_adversarial"] = multipeak_benchmarks

    # -------------------------------------------------------------------------
    # Exp 6: eps Parameter Sensitivity (v2 vs v3, C=36, 80% worst spike)
    # -------------------------------------------------------------------------
    gc36, _ = algo.find_largest_deterministic_gap_center(n_main, C=36.0, eps=0.05)
    oracle_eps36, _ = algo.build_supercritical_spike_instance(
        n_main, C=36.0, target_mass_frac=0.80, k0=gc36
    )
    tv_eps36 = oracle_eps36.true_log_sum()
    rand_eps_sweep = []
    for eps in [0.10, 0.05, 0.02, 0.01]:
        e2, q2, e3, q3 = [], [], [], []
        for _ in range(200):
            oracle_eps36.reset_queries()
            e2.append(
                rel_err(
                    algo.estimate_randomized_supercritical(
                        oracle_eps36, eps=eps, C=36.0, rng=rng
                    ),
                    tv_eps36,
                )
            )
            q2.append(oracle_eps36.query_count)

            oracle_eps36.reset_queries()
            e3.append(
                rel_err(
                    algo.estimate_adaptive_v3(oracle_eps36, eps=eps, C=36.0, rng=rng),
                    tv_eps36,
                )
            )
            q3.append(oracle_eps36.query_count)
        s2_e = summarize_trials(e2, q2)
        s3_e = summarize_trials(e3, q3)
        rand_eps_sweep.append(
            {
                "eps": eps,
                "v2": s2_e,
                "v3": s3_e,
                "query_reduction_pct": float(
                    (1.0 - s3_e["mean_queries"] / max(1e-9, s2_e["mean_queries"])) * 100.0
                ),
            }
        )
    results["randomized_eps_sensitivity"] = {
        "n": n_main,
        "C": 36.0,
        "mass_frac": 0.80,
        "sweep": rand_eps_sweep,
    }

    # -------------------------------------------------------------------------
    # Exp 7: Larger-Scale Query Complexity Scaling Law up to L=128,000 (n=256,000)
    # -------------------------------------------------------------------------
    Ls = [2000, 4000, 8000, 16000, 32000, 64000, 128000]
    scaling_rows = []
    for L in Ls:
        n_cur = 2 * L
        # Subcritical deterministic (v2 & v3)
        o_sub, _ = algo.build_subcritical_instance(n_cur, C=4.0)
        tv_s = o_sub.true_log_sum()
        o_sub.reset_queries()
        d2_sub_err = rel_err(algo.estimate_deterministic(o_sub, eps=0.05), tv_s)
        d2_sub_q = o_sub.query_count
        o_sub.reset_queries()
        d3_sub_err = rel_err(algo.estimate_deterministic_v3(o_sub, eps=0.05), tv_s)
        d3_sub_q = o_sub.query_count

        # Supercritical single-peak (C=36, 50% worst-case, 100 trials)
        gc_cur, _ = algo.find_largest_deterministic_gap_center(n_cur, C=36.0, eps=0.05)
        o_sup, m_sup = algo.build_supercritical_spike_instance(
            n_cur, C=36.0, target_mass_frac=0.50, k0=gc_cur
        )
        tv_sup = o_sup.true_log_sum()
        o_sup.reset_queries()
        d_sup_err = rel_err(algo.estimate_deterministic(o_sup, eps=0.05), tv_sup)

        # Supercritical 3-peak (C=36, 25x3, 100 trials)
        o_mp3, m_mp3 = algo.build_multipeak_spike_instance(
            n_cur, C=36.0, peak_mass_fracs=[0.25, 0.25, 0.25]
        )
        tv_mp3 = o_mp3.true_log_sum()

        e2_s, q2_s, e3_s, q3_s = [], [], [], []
        e3_mp, q3_mp = [], []
        for _ in range(100):
            o_sup.reset_queries()
            e2_s.append(
                rel_err(
                    algo.estimate_randomized_supercritical(o_sup, eps=0.05, C=36.0, rng=rng),
                    tv_sup,
                )
            )
            q2_s.append(o_sup.query_count)

            o_sup.reset_queries()
            e3_s.append(
                rel_err(
                    algo.estimate_adaptive_v3(o_sup, eps=0.05, C=36.0, rng=rng),
                    tv_sup,
                )
            )
            q3_s.append(o_sup.query_count)

            o_mp3.reset_queries()
            e3_mp.append(
                rel_err(
                    algo.estimate_adaptive_v3(o_mp3, eps=0.05, C=36.0, rng=rng),
                    tv_mp3,
                )
            )
            q3_mp.append(o_mp3.query_count)

        st2 = summarize_trials(e2_s, q2_s)
        st3 = summarize_trials(e3_s, q3_s)
        st3_mp = summarize_trials(e3_mp, q3_mp)
        th_L = math.sqrt(L / math.log(L))
        scaling_rows.append(
            {
                "L": L,
                "n": n_cur,
                "spike_W": m_sup["W"],
                "W_over_sqrt_L_log_L": m_sup["W"] / math.sqrt(L * math.log(L)),
                "subcritical_det_v2_q": d2_sub_q,
                "subcritical_det_v3_q": d3_sub_q,
                "subcritical_det_v3_rel_err": d3_sub_err,
                "supercritical_det_rel_err": d_sup_err,
                "v2_mean_q": st2["mean_queries"],
                "v2_q_over_th": st2["mean_queries"] / th_L,
                "v2_pass_10pct": st2["pass_rate_10pct"],
                "v3_mean_q": st3["mean_queries"],
                "v3_q_over_th": st3["mean_queries"] / th_L,
                "v3_pass_10pct": st3["pass_rate_10pct"],
                "v3_pass_5pct": st3["pass_rate_5pct"],
                "v3_3peak_mean_q": st3_mp["mean_queries"],
                "v3_3peak_q_over_th": st3_mp["mean_queries"] / th_L,
                "v3_3peak_pass_10pct": st3_mp["pass_rate_10pct"],
                "v3_3peak_pass_5pct": st3_mp["pass_rate_5pct"],
                "query_reduction_pct": float(
                    (1.0 - st3["mean_queries"] / max(1e-9, st2["mean_queries"])) * 100.0
                ),
            }
        )

    Ls_arr = np.array([r["L"] for r in scaling_rows], dtype=np.float64)
    th_arr = np.sqrt(Ls_arr / np.log(Ls_arr))
    q2_arr = np.array([r["v2_mean_q"] for r in scaling_rows], dtype=np.float64)
    q3_arr = np.array([r["v3_mean_q"] for r in scaling_rows], dtype=np.float64)
    q3mp_arr = np.array([r["v3_3peak_mean_q"] for r in scaling_rows], dtype=np.float64)
    sub_v3_qs = np.array([r["subcritical_det_v3_q"] for r in scaling_rows], dtype=np.float64)

    asym_mask = Ls_arr >= 8000
    results["scaling_law"] = {
        "rows": scaling_rows,
        "v2_slope_vs_L_asym_Lge8000": float(np.polyfit(np.log(Ls_arr[asym_mask]), np.log(q2_arr[asym_mask]), 1)[0]),
        "v2_slope_vs_th_asym_Lge8000": float(np.polyfit(np.log(th_arr[asym_mask]), np.log(q2_arr[asym_mask]), 1)[0]),
        "v3_slope_vs_L_asym_Lge8000": float(np.polyfit(np.log(Ls_arr[asym_mask]), np.log(q3_arr[asym_mask]), 1)[0]),
        "v3_slope_vs_th_asym_Lge8000": float(np.polyfit(np.log(th_arr[asym_mask]), np.log(q3_arr[asym_mask]), 1)[0]),
        "v3_3peak_slope_vs_L_asym_Lge8000": float(np.polyfit(np.log(Ls_arr[asym_mask]), np.log(q3mp_arr[asym_mask]), 1)[0]),
        "v3_3peak_slope_vs_th_asym_Lge8000": float(np.polyfit(np.log(th_arr[asym_mask]), np.log(q3mp_arr[asym_mask]), 1)[0]),
        "det_v3_subcritical_slope_vs_lnL": float(np.polyfit(np.log(Ls_arr), sub_v3_qs, 1)[0]),
    }

    results["meta"]["elapsed_seconds"] = round(time.perf_counter() - t0, 2)
    return results


def main() -> None:
    res = run_all_benchmarks(seed=20261215)
    out_path = Path(__file__).resolve().parent / "results.json"
    out_path.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Benchmark v3 completed in {res['meta']['elapsed_seconds']}s -> {out_path}")

    print("\n=== Phase Transition & Unknown-C Regime Detection (200 trials) ===")
    for row in res["phase_transition"]["scan"]:
        v2, v3, v3u = row["v2"], row["v3"], row["v3_unknown_C"]
        print(
            f"C={row['C']:4.1f} {row['scenario']:31s} | DET={row['det_rel_err']:+6.2%}({row['det_queries']:3d}) | "
            f"V2 q={v2['mean_queries']:5.1f} (<5%={v2['pass_rate_5pct']:5.1%}) | "
            f"V3 q={v3['mean_queries']:5.1f} ({row['query_reduction_v3_vs_v2_pct']:+5.1f}%, <5%={v3['pass_rate_5pct']:5.1%}) | "
            f"V3_unkC q={v3u['mean_queries']:5.1f} reg_acc={row['regime_detect_acc']:5.1%}"
        )

    print("\n=== Single-Peak Supercritical Hidden Spikes (200 trials) ===")
    for row in res["supercritical_spikes"]:
        v2, v3 = row["v2"], row["v3"]
        tag = "WORST " if row["placement"] == "worst_case_det_gap_center" else "RANDOM"
        print(
            f"C={row['C']:4.1f} {row['mass_frac']:.0%} {tag} | "
            f"V2: <10%={v2['pass_rate_10pct']:5.1%} <5%={v2['pass_rate_5pct']:5.1%} q={v2['mean_queries']:5.1f} | "
            f"V3: <10%={v3['pass_rate_10pct']:5.1%} <5%={v3['pass_rate_5pct']:5.1%} med={v3['median_abs_err']:4.2%} q={v3['mean_queries']:5.1f} ({row['query_reduction_v3_vs_v2_pct']:+5.1f}%)"
        )

    print("\n=== Non-Flat-Bottom Bimodal (200 trials) ===")
    for row in res["nonflat_bimodal"]:
        v2, v3 = row["v2"], row["v3"]
        print(
            f"C={row['C']:4.1f} {row['split']} | DET={row['det_rel_err']:+6.2%} | "
            f"V2 q={v2['mean_queries']:5.1f} (<5%={v2['pass_rate_5pct']:5.1%}) | "
            f"V3 q={v3['mean_queries']:5.1f} (<5%={v3['pass_rate_5pct']:5.1%}, med={v3['median_abs_err']:4.2%}, {row['query_reduction_v3_vs_v2_pct']:+5.1f}%)"
        )

    print("\n=== Adversarial 3-Peak & 5-Peak Multi-Spike (200 trials) ===")
    for row in res["multipeak_adversarial"]:
        v2, v3, v3u = row["v2"], row["v3"], row["v3_unknown_C"]
        print(
            f"{row['label']:26s} W=[{row['min_W']:3d},{row['max_W']:3d}] | DET={row['det_rel_err']:+6.1%} | "
            f"V2: <10%={v2['pass_rate_10pct']:5.1%} <5%={v2['pass_rate_5pct']:5.1%} q={v2['mean_queries']:5.1f} | "
            f"V3: <10%={v3['pass_rate_10pct']:5.1%} <5%={v3['pass_rate_5pct']:5.1%} q={v3['mean_queries']:5.1f} ({row['query_reduction_v3_vs_v2_pct']:+5.1f}%) | "
            f"V3_unkC: <10%={v3u['pass_rate_10pct']:5.1%} <5%={v3u['pass_rate_5pct']:5.1%} q={v3u['mean_queries']:5.1f} reg={row['regime_detect_acc']:5.1%}"
        )

    sl = res["scaling_law"]
    print("\n=== Scaling Law up to L=128,000 ===")
    for r in sl["rows"]:
        print(
            f"L={r['L']:6d} W={r['spike_W']:3d} | Sub_V3 q={r['subcritical_det_v3_q']:3d} | "
            f"V2 q={r['v2_mean_q']:6.1f} | V3 q={r['v3_mean_q']:6.1f} ({r['query_reduction_pct']:+5.1f}%, <5%={r['v3_pass_5pct']:5.1%}) | "
            f"V3_3pk q={r['v3_3peak_mean_q']:6.1f} (<5%={r['v3_3peak_pass_5pct']:5.1%})"
        )
    print(
        f"Asym slopes (L>=8000): V3 vs L={sl['v3_slope_vs_L_asym_Lge8000']:.4f} "
        f"(vs sqrt(L/log L)={sl['v3_slope_vs_th_asym_Lge8000']:.4f}) | "
        f"V3_3pk vs sqrt(L/log L)={sl['v3_3peak_slope_vs_th_asym_Lge8000']:.4f} | "
        f"Det_V3 vs lnL={sl['det_v3_subcritical_slope_vs_lnL']:.2f}"
    )


if __name__ == "__main__":
    main()
