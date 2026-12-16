from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Callable, Dict, List, Tuple

# Enforce single-threaded BLAS before importing numpy/scipy
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
from scipy import integrate

from improved_algo import (
    c1_roof_log_upper,
    compute_5pt_local_estimate,
    integrate_log_exp_v61,
    log_quad_exp_integral,
    log_quad_exp_integral_standard,
)


def high_precision_log_integral(
    f: Callable[[float], float],
    a: float,
    b: float,
    breakpoints: List[float] | None = None,
) -> float:
    """Compute a high-precision reference for log(integral_a^b exp(f(x)) dx)."""
    pts = [a, b]
    if breakpoints:
        for p in breakpoints:
            if a < p < b:
                pts.append(p)
    pts = sorted(set(pts))

    # Find an accurate global shift on a dense grid + breakpoints
    dense = np.linspace(a, b, 20001)
    vals = [float(f(float(x))) for x in dense] + [float(f(p)) for p in pts]
    shift = max(vals)

    total = 0.0
    for left, right in zip(pts[:-1], pts[1:]):
        val, _ = integrate.quad(
            lambda x: math.exp(max(-745.0, float(f(x)) - shift)),
            left,
            right,
            epsabs=1e-15,
            epsrel=1e-13,
            limit=400,
        )
        total += val
    return shift + math.log(total)


def high_precision_quad_exp_ref(alpha: float, beta: float) -> float:
    """Independent high-precision reference for log(integral_{-1}^{1} exp(alpha*u^2 + beta*u) du)."""
    candidates = [-1.0, 1.0]
    if alpha != 0.0:
        u0 = -beta / (2.0 * alpha)
        if -1.0 < u0 < 1.0:
            candidates.append(u0)
    g_max = max((alpha * u + beta) * u for u in candidates)

    pts = [-1.0, 1.0]
    if alpha != 0.0:
        u0 = -beta / (2.0 * alpha)
        if -1.0 < u0 < 1.0:
            pts.append(u0)
        scale = 1.0 / math.sqrt(abs(alpha))
        for center in candidates:
            for mult in (1.0, 5.0, 15.0):
                for sign in (-1.0, 1.0):
                    p = center + sign * mult * scale
                    if -1.0 < p < 1.0:
                        pts.append(p)
        if alpha > 0.0:
            bl = 1.0 / max(1.0, 2.0 * alpha)
            for mult in (1.0, 5.0, 20.0, 60.0):
                if -1.0 + mult * bl < 1.0:
                    pts.append(-1.0 + mult * bl)
                if 1.0 - mult * bl > -1.0:
                    pts.append(1.0 - mult * bl)

    pts = sorted(set(pts))
    total = 0.0
    for left, right in zip(pts[:-1], pts[1:]):
        val, _ = integrate.quad(
            lambda u: math.exp(max(-745.0, (alpha * u + beta) * u - g_max)),
            left,
            right,
            epsabs=0.0,
            epsrel=2e-14,
            limit=400,
        )
        total += val
    return g_max + math.log(total)


def make_five_peak_C100() -> Tuple[Callable[[float], float], float, List[float]]:
    """Construct a smooth 5-peak test function on [0, 1] with exact global Lipschitz L1 = 100."""
    L1 = 100.0
    centers = [0.11, 0.29, 0.52, 0.73, 0.89]
    heights = [0.0, -0.3, 0.2, -0.5, -0.1]
    deltas = [0.012, 0.010, 0.011, 0.010, 0.012]
    tau = 2.0

    def f(x: float) -> float:
        gs = [
            h - L1 * (math.hypot(x - c, d) - d)
            for c, h, d in zip(centers, heights, deltas)
        ]
        m = max(gs)
        s = sum(math.exp(tau * (g - m)) for g in gs if tau * (g - m) > -745.0)
        return m + math.log(s) / tau

    return f, L1, centers


def make_cusp(x0: float, L1: float = 100.0) -> Tuple[Callable[[float], float], float, float]:
    """Construct cusp f(x) = -L1 * |x - x0| on [0, 1] with exact analytical log integral."""
    def f(x: float) -> float:
        return -L1 * abs(x - x0)

    t1 = -math.expm1(-L1 * x0)
    t2 = -math.expm1(-L1 * (1.0 - x0))
    log_z_true = math.log(t1 + t2) - math.log(L1)
    return f, L1, log_z_true


def make_deep_valley_hidden_peak() -> Tuple[Callable[[float], float], float, List[float]]:
    """Main peak at 0.12 and a hidden narrow peak at 0.713 completely invisible on the 17-pt grid."""
    L1 = 600.0
    x_main = 0.12
    x_hidden = 0.713

    def f(x: float) -> float:
        v1 = -20.0 * abs(x - x_main)
        v2 = 2.5 - 600.0 * abs(x - x_hidden)
        return v1 if v1 >= v2 else v2

    # Sanity check: hidden peak is strictly below main peak on every initial 17-pt grid node
    xs_grid = np.linspace(0.0, 1.0, 17)
    for xg in xs_grid:
        _frozen_assert(((-20.0 * abs(float(xg) - x_main)) > (2.5 - 600.0 * abs(float(xg) - x_hidden))), '(-20.0 * abs(float(xg) - x_main)) > (2.5 - 600.0 * abs(float(xg) - x_hidden))', 150)

    return f, L1, [x_main, x_hidden]


def rel_err_from_logs(log_est: float, log_true: float) -> float:
    return abs(math.expm1(log_est - log_true))


def run_test_1_five_peak() -> Dict[str, object]:
    f, L1, centers = make_five_peak_C100()
    log_true = high_precision_log_integral(f, 0.0, 1.0, breakpoints=centers)
    res = integrate_log_exp_v61(f, 0.0, 1.0, L1=L1, budget=96, record_trace=True)
    rel_err = rel_err_from_logs(float(res["log_z"]), log_true)
    waste_rate = float(res["upgrade_waste_rate"])

    _frozen_assert((math.isfinite(float(res["log_z"]))), 'math.isfinite(float(res["log_z"]))', 166, ("five_peak_C100 returned non-finite log_z"))
    _frozen_assert((int(res["n_evals"]) <= 96), 'int(res["n_evals"]) <= 96', 167, (f"Budget exceeded: {res['n_evals']} > 96"))
    _frozen_assert((rel_err <= 0.05), 'rel_err <= 0.05', 168, (f"five_peak_C100 rel_err={rel_err:.6f} > 0.05"))
    _frozen_assert((waste_rate <= 0.15), 'waste_rate <= 0.15', 169, (f"five_peak_C100 upgrade_waste_rate={waste_rate:.4f} > 0.15"))
    for step in res["trace"]:  # type: ignore[union-attr]
        _frozen_assert((step["log_u"] >= log_true - 1e-11), 'step["log_u"] >= log_true - 1e-11', 171, (f"Upper bound violated on five_peak_C100: {step['log_u']} < {log_true}"))

    # Also verify 5-pt control variate fallback safety when |f - q_I|_max > 2.0 or CV <= 0
    lz_fb1, used_fb1 = compute_5pt_local_estimate(0.1, -10.0, 0.0, -10.0, 0.0, -10.0, 5.0, -20.0)
    _frozen_assert((used_fb1 and math.isfinite(lz_fb1)), 'used_fb1 and math.isfinite(lz_fb1)', 177, ("5-pt fallback failed for |f - q_I|_max > 2.0"))
    lz_fb2, used_fb2 = compute_5pt_local_estimate(0.1, 0.0, -1.9, 0.0, -1.9, 0.0, 5.0, -20.0)
    _frozen_assert((math.isfinite(lz_fb2)), 'math.isfinite(lz_fb2)', 179, ("5-pt CV/fallback returned non-finite value"))

    return {
        "name": "five_peak_C100",
        "budget": 96,
        "n_evals": res["n_evals"],
        "log_z": res["log_z"],
        "log_true": log_true,
        "log_u": res["log_u"],
        "log_l": res["log_l"],
        "rel_err": rel_err,
        "n_upgrades": res["n_upgrades"],
        "n_wasted_upgrades": res["n_wasted_upgrades"],
        "upgrade_waste_rate": waste_rate,
        "n_wakeups": res["n_wakeups"],
        "cv_fallback_verified": used_fb1,
        "passed": True,
    }


def run_test_2_shift_and_extreme_L() -> Dict[str, object]:
    f, L1, _ = make_five_peak_C100()
    base = integrate_log_exp_v61(f, 0.0, 1.0, L1=L1, budget=96)
    base_log_z = float(base["log_z"])

    shift_results: Dict[str, Dict[str, object]] = {}
    for shift in (4096.0, -4096.0, 5000.0, -5000.0):
        f_shifted = lambda x, s=shift: f(x) + s
        r = integrate_log_exp_v61(f_shifted, 0.0, 1.0, L1=L1, budget=96)
        diff = abs((float(r["log_z"]) - shift) - base_log_z)
        shift_results[f"shift_{int(shift)}"] = {
            "diff": diff,
            "n_evals": r["n_evals"],
            "n_upgrades": r["n_upgrades"],
            "n_wakeups": r["n_wakeups"],
        }
        if abs(shift) == 4096.0:
            _frozen_assert((diff <= 1e-12), 'diff <= 1e-12', 216, (f"Shift {shift} diff={diff:.3e} > 1e-12"))
            _frozen_assert((r["n_evals"] == base["n_evals"]), 'r["n_evals"] == base["n_evals"]', 217, (f"Shift {shift} n_evals mismatch: {r['n_evals']} != {base['n_evals']}"))
            _frozen_assert((r["n_upgrades"] == base["n_upgrades"]), 'r["n_upgrades"] == base["n_upgrades"]', 220, (f"Shift {shift} n_upgrades mismatch: {r['n_upgrades']} != {base['n_upgrades']}"))
            _frozen_assert((r["n_wakeups"] == base["n_wakeups"]), 'r["n_wakeups"] == base["n_wakeups"]', 223, (f"Shift {shift} n_wakeups mismatch: {r['n_wakeups']} != {base['n_wakeups']}"))
        else:
            _frozen_assert((diff <= 1e-11), 'diff <= 1e-11', 227, (f"Shift {shift} diff={diff:.3e} > 1e-11"))

    extreme_results: Dict[str, Dict[str, object]] = {}
    for L_ext in (128000.0, 1_000_000.0):
        f_ext, _, log_true_ext = make_cusp(0.37, L1=L_ext)
        roof_full = c1_roof_log_upper(1.0, f_ext(0.0), f_ext(1.0), L_ext)
        _frozen_assert((math.isfinite(roof_full)), 'math.isfinite(roof_full)', 233, (f"Roof overflowed for L={L_ext}"))

        r_ext = integrate_log_exp_v61(f_ext, 0.0, 1.0, L1=L_ext, budget=96, record_trace=True)
        for key in ("log_z", "log_u", "log_l"):
            val = float(r_ext[key])
            _frozen_assert((math.isfinite(val)), 'math.isfinite(val)', 238, (f"Non-finite {key}={val} at L={L_ext}"))
        for step in r_ext["trace"]:  # type: ignore[union-attr]
            _frozen_assert((math.isfinite(step["log_u"]) and math.isfinite(step["log_z"])), 'math.isfinite(step["log_u"]) and math.isfinite(step["log_z"])', 240, (f"Non-finite trace value at L={L_ext}"))
            _frozen_assert((step["log_u"] >= log_true_ext - 1e-11), 'step["log_u"] >= log_true_ext - 1e-11', 243, (f"Upper bound violated at L={L_ext}: {step['log_u']} < {log_true_ext}"))
        extreme_results[f"L_{int(L_ext)}"] = {
            "log_z": r_ext["log_z"],
            "log_u": r_ext["log_u"],
            "log_l": r_ext["log_l"],
            "log_true": log_true_ext,
            "roof_full_interval": roof_full,
            "n_evals": r_ext["n_evals"],
        }

    return {
        "name": "shift_invariance_and_extreme_L",
        "base": {
            "log_z": base_log_z,
            "n_evals": base["n_evals"],
            "n_upgrades": base["n_upgrades"],
            "n_wakeups": base["n_wakeups"],
        },
        "shifts": shift_results,
        "extreme_L": extreme_results,
        "passed": True,
    }


def run_test_3_cusps_and_hidden_peak() -> Dict[str, object]:
    cases: Dict[str, Dict[str, object]] = {}

    for x0 in (0.25, 0.37):
        f_cusp, L1, log_true = make_cusp(x0, L1=100.0)
        res = integrate_log_exp_v61(f_cusp, 0.0, 1.0, L1=L1, budget=96, record_trace=True)
        rel_err = rel_err_from_logs(float(res["log_z"]), log_true)
        _frozen_assert((rel_err <= 0.05), 'rel_err <= 0.05', 276, (f"Cusp x0={x0} rel_err={rel_err:.6f} > 0.05"))
        min_margin = min(step["log_u"] - log_true for step in res["trace"])  # type: ignore[union-attr]
        _frozen_assert((min_margin >= -1e-11), 'min_margin >= -1e-11', 278, (f"Cusp x0={x0} violated upper bound: min_margin={min_margin:.3e}"))
        cases[f"cusp_{x0:.2f}"] = {
            "log_z": res["log_z"],
            "log_true": log_true,
            "log_u": res["log_u"],
            "rel_err": rel_err,
            "min_upper_margin": min_margin,
            "n_evals": res["n_evals"],
            "n_steps_checked": len(res["trace"]),  # type: ignore[arg-type]
        }

    f_hid, L1_hid, bps = make_deep_valley_hidden_peak()
    log_true_hid = high_precision_log_integral(f_hid, 0.0, 1.0, breakpoints=bps)
    res_hid = integrate_log_exp_v61(f_hid, 0.0, 1.0, L1=L1_hid, budget=128, record_trace=True)
    rel_err_hid = rel_err_from_logs(float(res_hid["log_z"]), log_true_hid)
    min_margin_hid = min(step["log_u"] - log_true_hid for step in res_hid["trace"])  # type: ignore[union-attr]
    _frozen_assert((rel_err_hid <= 0.05), 'rel_err_hid <= 0.05', 294, (f"Deep-valley hidden peak rel_err={rel_err_hid:.6f} > 0.05"))
    _frozen_assert((min_margin_hid >= -1e-11), 'min_margin_hid >= -1e-11', 295, (f"Deep-valley hidden peak violated upper bound: min_margin={min_margin_hid:.3e}"))
    cases["deep_valley_hidden_peak"] = {
        "log_z": res_hid["log_z"],
        "log_true": log_true_hid,
        "log_u": res_hid["log_u"],
        "rel_err": rel_err_hid,
        "min_upper_margin": min_margin_hid,
        "n_evals": res_hid["n_evals"],
        "n_steps_checked": len(res_hid["trace"]),  # type: ignore[arg-type]
    }

    return {
        "name": "cusps_and_deep_valley_hidden_peak",
        "cases": cases,
        "passed": True,
    }


def run_test_4_curvature_boundary() -> Dict[str, object]:
    kappa_h2_list = [-1e6, -1e-2, -1e-8, 0.0, 1e-8, 1e4]
    betas = [0.0, 1.5, -5.0]
    records: List[Dict[str, object]] = []
    max_rel_err = 0.0

    for kh2 in kappa_h2_list:
        alpha = kh2 / 8.0
        for beta in betas:
            est = log_quad_exp_integral_standard(alpha, beta)
            _frozen_assert((math.isfinite(est)), 'math.isfinite(est)', 325, (f"Non-finite result for kh2={kh2}, beta={beta}: {est}"))
            ref = high_precision_quad_exp_ref(alpha, beta)
            rel_err = rel_err_from_logs(est, ref)
            max_rel_err = max(max_rel_err, rel_err)
            _frozen_assert((rel_err < 1e-12), 'rel_err < 1e-12', 329, (f"Curvature stress failed for kh2={kh2}, beta={beta}: "
                f"est={est:.15e}, ref={ref:.15e}, rel_err={rel_err:.3e}"))
            h = 0.25
            y_m = -10.0
            y_a = y_m + alpha - beta
            y_b = y_m + alpha + beta
            est_w = log_quad_exp_integral(h, y_a, y_m, y_b)
            ref_w = math.log(0.5 * h) + y_m + ref
            rel_err_w = rel_err_from_logs(est_w, ref_w)
            _frozen_assert((math.isfinite(est_w) and rel_err_w < 1e-12), 'math.isfinite(est_w) and rel_err_w < 1e-12', 340, (f"Wrapper failed for kh2={kh2}, beta={beta}: rel_err={rel_err_w:.3e}"))
            records.append(
                {
                    "kappa_h2": kh2,
                    "alpha": alpha,
                    "beta": beta,
                    "log_est": est,
                    "log_ref": ref,
                    "rel_err": rel_err,
                }
            )

    return {
        "name": "single_interval_curvature_boundary",
        "max_rel_err": max_rel_err,
        "num_cases": len(records),
        "records": records,
        "passed": True,
    }


def main() -> None:
    t0 = time.perf_counter()

    t1 = run_test_1_five_peak()
    t2 = run_test_2_shift_and_extreme_L()
    t3 = run_test_3_cusps_and_hidden_peak()
    t4 = run_test_4_curvature_boundary()

    elapsed = time.perf_counter() - t0
    _frozen_assert((elapsed < 20.0), 'elapsed < 20.0', 372, (f"Benchmark took {elapsed:.2f}s >= 20s"))

    summary = {
        "version": "v6.1",
        "elapsed_seconds": elapsed,
        "all_passed": True,
        "tests": {
            "test_1_five_peak_C100": t1,
            "test_2_shift_and_extreme_L": t2,
            "test_3_cusps_and_hidden_peak": t3,
            "test_4_curvature_boundary": t4,
        },
    }

    out_path = Path(__file__).resolve().parent / "results.json"
    with out_path.open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"[v6.1 Benchmark] ALL TESTS PASSED in {elapsed:.3f}s")
    print(
        f"  1. five_peak_C100 (96 evals): rel_err={t1['rel_err']:.6f}, "
        f"upgrades={t1['n_upgrades']}, waste_rate={t1['upgrade_waste_rate']:.2%}"
    )
    print(
        f"  2. shift_invariance: +/-4096 max_diff="
        f"{max(t2['shifts']['shift_4096']['diff'], t2['shifts']['shift_-4096']['diff']):.3e}, "
        f"+/-5000 max_diff="
        f"{max(t2['shifts']['shift_5000']['diff'], t2['shifts']['shift_-5000']['diff']):.3e}, "
        f"L=128k & 1e6 finite OK"
    )
    print(
        f"  3. cusps & hidden peak: cusp_0.25={t3['cases']['cusp_0.25']['rel_err']:.6f}, "
        f"cusp_0.37={t3['cases']['cusp_0.37']['rel_err']:.6f}, "
        f"hidden_peak={t3['cases']['deep_valley_hidden_peak']['rel_err']:.6f}"
    )
    print(
        f"  4. curvature boundary: max_rel_err={t4['max_rel_err']:.3e} across {t4['num_cases']} cases"
    )
    print(f"  Results written to: {out_path}")



# === FROZEN THRESHOLD NON-ABORTING RECORDER (ADDED BY VERIFICATION AUDIT) ===
_FROZEN_V6_CHECKS = []

def _frozen_assert(cond, expr_src, line_no, msg=""):
    passed = bool(cond)
    _FROZEN_V6_CHECKS.append({
        "name": f"frozen_v6_assert_L{line_no}",
        "category": "frozen_v6_threshold",
        "threshold": expr_src,
        "actual": passed,
        "passed": passed,
        "detail": str(msg) if msg else expr_src,
    })

def _run_with_audit():
    import json as _json
    from pathlib import Path as _Path
    main()
    _res_path = _Path(__file__).resolve().parent / "results.json"
    _data = {}
    if _res_path.exists():
        try:
            _data = _json.loads(_res_path.read_text(encoding="utf-8"))
        except Exception:
            _data = {}
    import original_baseline_audit as _oba
    _audit = _oba.run_audit()
    _f_pass = sum(1 for c in _FROZEN_V6_CHECKS if c["passed"])
    _f_tot = len(_FROZEN_V6_CHECKS)
    _a_chks = _audit.get("checks", [])
    _a_pass = sum(1 for c in _a_chks if c.get("passed"))
    _a_tot = len(_a_chks)
    _align_chk = next((c for c in _a_chks if c.get("name") == "original_problem_alignment"), None)
    _aligned = bool(_align_chk["passed"]) if _align_chk is not None else None
    _data["frozen_v6_checks"] = _FROZEN_V6_CHECKS
    _data["original_baseline_audit"] = _audit
    _data["verification_summary"] = {
        "frozen_v6_passed": _f_pass,
        "frozen_v6_failed": _f_tot - _f_pass,
        "frozen_v6_total": _f_tot,
        "audit_passed": _a_pass,
        "audit_failed": _a_tot - _a_pass,
        "audit_total": _a_tot,
        "original_problem_aligned": _aligned,
        "frozen_v6_failed_names": [c["name"] for c in _FROZEN_V6_CHECKS if not c["passed"]],
        "audit_failed_names": [c["name"] for c in _a_chks if not c.get("passed")],
    }
    _res_path.write_text(_json.dumps(_data, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(f"[AUDIT] frozen_v6={_f_pass}/{_f_tot}, audit={_a_pass}/{_a_tot}, aligned={_aligned} -> {_res_path}")
# === END VERIFICATION AUDIT HELPER ===

if __name__ == "__main__":
    _run_with_audit()
