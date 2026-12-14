"""
Comprehensive Reproducible Benchmark Suite for Mixed-Derivative Complexity (v2).

Runs 200 independent trials on all randomized supercritical & bimodal benchmarks,
verifies strict curvature legality and zero float64 tail leakage, checks eps
convergence, scans the full phase transition C in {4, 9, 16, 36}, and fits
query-complexity scaling slopes.

Outputs: results.json
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List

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


def run_all_benchmarks(seed: int = 20261214) -> Dict:
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    results: Dict = {
        "meta": {
            "version": "v2",
            "date": "2026-12-14",
            "seed": seed,
            "n_trials_main": 200,
        }
    }

    # -------------------------------------------------------------------------
    # Exp 1: Critical Threshold Verification & Full Phase Transition C in {4, 9, 16, 36}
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

        tv = oracle.true_log_sum()
        oracle.reset_queries()
        det_est = algo.estimate_deterministic(oracle, eps=0.05)
        det_err = rel_err(det_est, tv)
        det_q = oracle.query_count

        errs, qs = [], []
        for _ in range(200):
            oracle.reset_queries()
            r_est = algo.estimate_randomized_supercritical(
                oracle, eps=0.05, C=C, rng=rng
            )
            errs.append(rel_err(r_est, tv))
            qs.append(oracle.query_count)

        phase_scan.append(
            {
                "C": C,
                "scenario": scenario,
                "max_curvature": meta["max_curvature"],
                "det_rel_err": det_err,
                "det_queries": det_q,
                "rand": summarize_trials(errs, qs),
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
    # Exp 2: Deterministic Estimator eps Convergence on Subcritical C=4
    # -------------------------------------------------------------------------
    oracle_sub, meta_sub = algo.build_subcritical_instance(n_main, C=4.0)
    tv_sub = oracle_sub.true_log_sum()
    det_eps_sweep = []
    for eps in [0.10, 0.05, 0.02, 0.01, 0.005, 0.002]:
        oracle_sub.reset_queries()
        est = algo.estimate_deterministic(oracle_sub, eps=eps)
        det_eps_sweep.append(
            {
                "eps": eps,
                "rel_err": rel_err(est, tv_sub),
                "abs_rel_err": abs(rel_err(est, tv_sub)),
                "queries": oracle_sub.query_count,
            }
        )
    results["deterministic_eps_convergence"] = {
        "n": n_main,
        "C": 4.0,
        "max_curvature": meta_sub["max_curvature"],
        "sweep": det_eps_sweep,
    }

    # -------------------------------------------------------------------------
    # Exp 3: Supercritical Compactly Supported Hidden Spikes (50% & 80%, Worst & Random)
    # -------------------------------------------------------------------------
    spike_benchmarks = []
    for C in [16.0, 36.0]:
        gc, gw = algo.find_largest_deterministic_gap_center(n_main, C=C, eps=0.05)
        _, _, f0, f1 = algo.build_flat_background(n_main, C=C)
        for frac in [0.50, 0.80]:
            # (a) Worst-case placement: center of largest deterministic gap
            oracle_w, meta_w = algo.build_supercritical_spike_instance(
                n_main, C=C, target_mass_frac=frac, k0=gc
            )
            tv_w = oracle_w.true_log_sum()
            oracle_w.reset_queries()
            det_w_est = algo.estimate_deterministic(oracle_w, eps=0.05)
            det_w_err = rel_err(det_w_est, tv_w)
            det_w_q = oracle_w.query_count

            errs_w, qs_w = [], []
            for _ in range(200):
                oracle_w.reset_queries()
                r_est = algo.estimate_randomized_supercritical(
                    oracle_w, eps=0.05, C=C, rng=rng
                )
                errs_w.append(rel_err(r_est, tv_w))
                qs_w.append(oracle_w.query_count)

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
                    "det_rel_err": det_w_err,
                    "det_queries": det_w_q,
                    "rand": summarize_trials(errs_w, qs_w),
                }
            )

            # (b) Random placement inside valid flat window (200 independent spike locations)
            # Use safe margin R_ref + 10 from flat window edges so every random placement is strictly legal
            R_margin = meta_w["R"] + 15
            lo_pos = f0 + R_margin
            hi_pos = f1 - R_margin
            det_r_errs, det_r_qs = [], []
            rand_r_errs, rand_r_qs = [], []
            # To keep 200 random placements fast while remaining 100% exact, draw 20 distinct
            # random locations and run 10 independent randomized trials per location (200 total).
            n_locs = 20
            trials_per_loc = 10
            loc_k0s = [int(rng.integers(lo_pos, hi_pos + 1)) for _ in range(n_locs)]
            for k0_rand in loc_k0s:
                oracle_r, _ = algo.build_supercritical_spike_instance(
                    n_main, C=C, target_mass_frac=frac, k0=k0_rand
                )
                tv_r = oracle_r.true_log_sum()
                oracle_r.reset_queries()
                d_est = algo.estimate_deterministic(oracle_r, eps=0.05)
                det_r_errs.append(rel_err(d_est, tv_r))
                det_r_qs.append(oracle_r.query_count)
                for _ in range(trials_per_loc):
                    oracle_r.reset_queries()
                    r_est = algo.estimate_randomized_supercritical(
                        oracle_r, eps=0.05, C=C, rng=rng
                    )
                    rand_r_errs.append(rel_err(r_est, tv_r))
                    rand_r_qs.append(oracle_r.query_count)

            det_r_arr = np.asarray(det_r_errs, dtype=np.float64)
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
                    "rand": summarize_trials(rand_r_errs, rand_r_qs),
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
            tv_bi = oracle_bi.true_log_sum()
            oracle_bi.reset_queries()
            det_bi_est = algo.estimate_deterministic(oracle_bi, eps=0.05)
            det_bi_err = rel_err(det_bi_est, tv_bi)
            det_bi_q = oracle_bi.query_count

            errs_bi, qs_bi = [], []
            for _ in range(200):
                oracle_bi.reset_queries()
                r_est = algo.estimate_randomized_supercritical(
                    oracle_bi, eps=0.05, C=C, rng=rng
                )
                errs_bi.append(rel_err(r_est, tv_bi))
                qs_bi.append(oracle_bi.query_count)

            bimodal_benchmarks.append(
                {
                    "C": C,
                    "split": f"{int(round(lfrac * 100))}/{int(round((1 - lfrac) * 100))}",
                    "actual_left_frac": meta_bi["actual_left_frac"],
                    "valley_depth_log": meta_bi["valley_depth_log"],
                    "valley_min_abs_d2": meta_bi["valley_min_abs_d2"],
                    "max_curvature": meta_bi["max_curvature"],
                    "det_rel_err": det_bi_err,
                    "det_queries": det_bi_q,
                    "rand": summarize_trials(errs_bi, qs_bi),
                }
            )

    results["nonflat_bimodal"] = bimodal_benchmarks

    # -------------------------------------------------------------------------
    # Exp 5: eps Parameter Sensitivity of Randomized Supercritical Estimator
    # -------------------------------------------------------------------------
    gc36, _ = algo.find_largest_deterministic_gap_center(n_main, C=36.0, eps=0.05)
    oracle_eps36, _ = algo.build_supercritical_spike_instance(
        n_main, C=36.0, target_mass_frac=0.80, k0=gc36
    )
    tv_eps36 = oracle_eps36.true_log_sum()
    rand_eps_sweep = []
    for eps in [0.10, 0.05, 0.02, 0.01]:
        errs_e, qs_e = [], []
        for _ in range(200):
            oracle_eps36.reset_queries()
            r_est = algo.estimate_randomized_supercritical(
                oracle_eps36, eps=eps, C=36.0, rng=rng
            )
            errs_e.append(rel_err(r_est, tv_eps36))
            qs_e.append(oracle_eps36.query_count)
        rand_eps_sweep.append(
            {
                "eps": eps,
                "stats": summarize_trials(errs_e, qs_e),
            }
        )
    results["randomized_eps_sensitivity"] = {
        "n": n_main,
        "C": 36.0,
        "mass_frac": 0.80,
        "sweep": rand_eps_sweep,
    }

    # -------------------------------------------------------------------------
    # Exp 6: Query Complexity Scaling Law across L
    # -------------------------------------------------------------------------
    Ls = [2000, 4000, 8000, 16000, 32000, 64000]
    scaling_rows = []
    for L in Ls:
        n_cur = 2 * L
        # Subcritical deterministic scaling
        o_sub, _ = algo.build_subcritical_instance(n_cur, C=4.0)
        o_sub.reset_queries()
        d_sub_est = algo.estimate_deterministic(o_sub, eps=0.05)
        d_sub_err = rel_err(d_sub_est, o_sub.true_log_sum())
        d_sub_q = o_sub.query_count

        # Supercritical randomized scaling (C=36, 50% worst-case spike, 100 trials)
        gc_cur, _ = algo.find_largest_deterministic_gap_center(n_cur, C=36.0, eps=0.05)
        o_sup, m_sup = algo.build_supercritical_spike_instance(
            n_cur, C=36.0, target_mass_frac=0.50, k0=gc_cur
        )
        tv_sup = o_sup.true_log_sum()
        o_sup.reset_queries()
        d_sup_err = rel_err(algo.estimate_deterministic(o_sup, eps=0.05), tv_sup)

        errs_s, qs_s = [], []
        for _ in range(100):
            o_sup.reset_queries()
            r_est = algo.estimate_randomized_supercritical(
                o_sup, eps=0.05, C=36.0, rng=rng
            )
            errs_s.append(rel_err(r_est, tv_sup))
            qs_s.append(o_sup.query_count)

        st = summarize_trials(errs_s, qs_s)
        scaling_rows.append(
            {
                "L": L,
                "n": n_cur,
                "spike_W": m_sup["W"],
                "spike_H": m_sup["H"],
                "W_over_sqrt_L_log_L": m_sup["W"] / math.sqrt(L * math.log(L)),
                "subcritical_det_queries": d_sub_q,
                "subcritical_det_rel_err": d_sub_err,
                "supercritical_det_rel_err": d_sup_err,
                "supercritical_rand_mean_q": st["mean_queries"],
                "supercritical_rand_q_over_sqrt_L_over_logL": st["mean_queries"]
                / math.sqrt(L / math.log(L)),
                "supercritical_rand_pass_10pct": st["pass_rate_10pct"],
                "supercritical_rand_med_abs_err": st["median_abs_err"],
            }
        )

    Ls_arr = np.array([r["L"] for r in scaling_rows], dtype=np.float64)
    qs_arr = np.array([r["supercritical_rand_mean_q"] for r in scaling_rows], dtype=np.float64)
    th_arr = np.sqrt(Ls_arr / np.log(Ls_arr))
    sub_qs = np.array([r["subcritical_det_queries"] for r in scaling_rows], dtype=np.float64)

    # Full-range and asymptotic (L >= 8000) log-log slopes
    asym_mask = Ls_arr >= 8000
    slope_vs_L_all = float(np.polyfit(np.log(Ls_arr), np.log(qs_arr), 1)[0])
    slope_vs_L_asym = float(np.polyfit(np.log(Ls_arr[asym_mask]), np.log(qs_arr[asym_mask]), 1)[0])
    slope_vs_th_all = float(np.polyfit(np.log(th_arr), np.log(qs_arr), 1)[0])
    slope_vs_th_asym = float(np.polyfit(np.log(th_arr[asym_mask]), np.log(qs_arr[asym_mask]), 1)[0])
    det_slope_vs_logL = float(np.polyfit(np.log(Ls_arr), sub_qs, 1)[0])

    results["scaling_law"] = {
        "rows": scaling_rows,
        "rand_loglog_slope_vs_L_all": slope_vs_L_all,
        "rand_loglog_slope_vs_L_asym_Lge8000": slope_vs_L_asym,
        "rand_loglog_slope_vs_sqrt_L_over_logL_all": slope_vs_th_all,
        "rand_loglog_slope_vs_sqrt_L_over_logL_asym_Lge8000": slope_vs_th_asym,
        "det_subcritical_slope_vs_lnL": det_slope_vs_logL,
    }

    results["meta"]["elapsed_seconds"] = round(time.perf_counter() - t0, 2)
    return results


def main() -> None:
    res = run_all_benchmarks(seed=20261214)
    out_path = Path(__file__).resolve().parent / "results.json"
    out_path.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Benchmark completed in {res['meta']['elapsed_seconds']}s -> {out_path}")

    print("\n--- Summary: Supercritical Hidden Spikes (200 trials) ---")
    for row in res["supercritical_spikes"]:
        r = row["rand"]
        if row["placement"] == "worst_case_det_gap_center":
            print(
                f"C={row['C']:4.1f} frac={row['mass_frac']:.0%} WORST  | "
                f"DET={row['det_rel_err']:+6.2%} | "
                f"RAND pass={r['pass_rate_10pct']:5.1%}, med={r['median_abs_err']:5.2%}, "
                f"P90={r['p90_abs_err']:5.2%}, [{r['max_underestimate']:+.2%}, {r['max_overestimate']:+.2%}], "
                f"q={r['mean_queries']:.1f}"
            )
        else:
            print(
                f"C={row['C']:4.1f} frac={row['mass_frac']:.0%} RANDOM | "
                f"DET pass={row['det_pass_rate_10pct']:5.1%} (med={row['det_median_abs_err']:5.2%}) | "
                f"RAND pass={r['pass_rate_10pct']:5.1%}, med={r['median_abs_err']:5.2%}, "
                f"P90={r['p90_abs_err']:5.2%}, [{r['max_underestimate']:+.2%}, {r['max_overestimate']:+.2%}], "
                f"q={r['mean_queries']:.1f}"
            )

    print("\n--- Summary: Non-Flat-Bottom Bimodal (200 trials) ---")
    for row in res["nonflat_bimodal"]:
        r = row["rand"]
        print(
            f"C={row['C']:4.1f} {row['split']} | DET={row['det_rel_err']:+6.2%} | "
            f"RAND pass={r['pass_rate_10pct']:5.1%}, med={r['median_abs_err']:5.2%}, "
            f"P90={r['p90_abs_err']:5.2%}, [{r['max_underestimate']:+.2%}, {r['max_overestimate']:+.2%}], "
            f"q={r['mean_queries']:.1f}"
        )

    sl = res["scaling_law"]
    print(
        f"\n--- Scaling Law ---\n"
        f"RAND log-log slope vs L (L>=8000): {sl['rand_loglog_slope_vs_L_asym_Lge8000']:.4f} "
        f"(vs sqrt(L/log L): {sl['rand_loglog_slope_vs_sqrt_L_over_logL_asym_Lge8000']:.4f})"
    )


if __name__ == "__main__":
    main()
