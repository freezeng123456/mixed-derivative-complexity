"""Zero-hardcoding general multivariate mixed-derivative estimator (v7_general / B6).

Solves D_N = partial^N g(c + P(z))|_{z=0} for ANY positive multivariate polynomial P(z)
and multi-index N using strictly opaque single-order outer derivative queries G_s = g^{(s)}(c).

Key zero-hardcoding guarantees:
  1. Dynamically computes C_*(V, w) and fiber curvature profile s * F''(s) via EntropyDualSolver
     (never hardcodes C_* = 9 or closed-form matching counts).
  2. Operates on the exact feasible integer order list (handling arbitrary progression strides,
     missing orders / toric lattice obstructions, and multivariate fibers).
  3. Automatic blind regime detection (when C_hint is None) comparing empirical scaled
     2nd differences of log G_s against the dynamically computed C_*(V, w) and testing log T_s
     log-concavity / unimodality.
  4. Subcritical/critical path (C <= C_*): O(log L) discrete golden-section + outward dyadic
     quadratic-log panel integration.
  5. Supercritical path (C > C_*): analytical supercritical window from s * F''(s) <= C + margin,
     stratified probing + peak refinement + curvature-budgeted gap-aware resampling + unbiased
     control-variate Median-of-Means on the residual domain.
"""

from __future__ import annotations

import math
from bisect import bisect_right
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from baselines import (
    _discrete_golden_section_max_orders,
    baseline_b3_log_concave,
    integrate_dyadic_outward_orders,
    log_linear_discrete_sum_idx,
)
from core_problem import (
    CountingOracle,
    EntropyDualSolver,
    log_sum_exp_list,
    log_sum_exp_pair,
)


# =============================================================================
# 1. Dynamic Regime Detection (Unknown C, Arbitrary (V, w))
# =============================================================================

@dataclass
class GeneralRegimeResult:
    regime: str                  # "subcritical" or "supercritical"
    C_star: float                # dynamically computed C_*(V, w)
    estimated_C: float           # estimated effective C
    max_observed_kappa: float    # max observed s * (exp(Delta^2 log G_s) - 1)
    probe_terms: Dict[int, float]  # index i in orders -> log T(orders[i])
    best_bracket: Tuple[int, int]  # narrowed index bracket for subcritical fast path


def detect_regime_general(
    oracle: CountingOracle,
    orders: Sequence[int],
    dual: EntropyDualSolver,
    rng: Optional[np.random.Generator] = None,
) -> GeneralRegimeResult:
    """Stratified 2nd-difference probe over feasible orders to classify subcritical vs
    supercritical regimes without prior knowledge of C or hardcoded C_*.
    """
    M = len(orders)
    C_star = dual.C_star
    n_probes = min(7, max(3, M // 6))
    lo_i = max(1, int(0.15 * M))
    hi_i = min(M - 2, int(0.85 * M))
    if hi_i <= lo_i + n_probes:
        lo_i, hi_i = 1, M - 2

    edges = np.linspace(lo_i, hi_i + 1, n_probes + 1, dtype=np.int64)
    centers: List[int] = []
    for j in range(n_probes):
        a_j, b_j = int(edges[j]), int(edges[j + 1])
        if b_j <= a_j:
            c_j = a_j
        elif rng is None:
            c_j = (a_j + b_j) // 2
        else:
            c_j = int(rng.integers(a_j, b_j))
        c_j = max(1, min(M - 2, c_j))
        if not centers or c_j > centers[-1]:
            centers.append(c_j)

    kappas: List[float] = []
    d2_Ts_indexed: List[Tuple[int, float]] = []
    g_vals: List[float] = []
    s_vals: List[int] = []
    center_Ts: List[float] = []
    probe_terms: Dict[int, float] = {}

    for j_idx, ic in enumerate(centers):
        s_m, s_c, s_p = orders[ic - 1], orders[ic], orders[ic + 1]
        # Query strictly on feasible orders (never query infeasible orders where W_N(s) == 0!)
        g_m = oracle.query_log_G(s_m)
        g_0 = oracle.query_log_G(s_c)
        g_p = oracle.query_log_G(s_p)
        g_vals.append(g_0)
        s_vals.append(s_c)

        h1 = float(s_c - s_m)
        h2 = float(s_p - s_c)
        if math.isfinite(g_m) and math.isfinite(g_0) and math.isfinite(g_p):
            dd2_g = 2.0 * ((g_p - g_0) / h2 - (g_0 - g_m) / h1) / (h1 + h2)
            kappas.append(float(s_c) * math.expm1(min(dd2_g, 50.0)))

        t_m = oracle.query_log_term(s_m)
        t_0 = oracle.query_log_term(s_c)
        t_p = oracle.query_log_term(s_p)
        probe_terms[ic - 1] = t_m
        probe_terms[ic] = t_0
        probe_terms[ic + 1] = t_p
        center_Ts.append(t_0)

        if math.isfinite(t_m) and math.isfinite(t_0) and math.isfinite(t_p):
            dd2_t = 2.0 * ((t_p - t_0) / h2 - (t_0 - t_m) / h1) / (h1 + h2)
            d2_Ts_indexed.append((j_idx, dd2_t))

    # Conservative macroscopic 2nd divided difference on log G across centers
    macro_kappas: List[float] = []
    for j in range(1, len(centers) - 1):
        if all(math.isfinite(g_vals[k]) for k in (j - 1, j, j + 1)):
            s0, s1, s2 = float(s_vals[j - 1]), float(s_vals[j]), float(s_vals[j + 1])
            dd2_g = 2.0 * (
                (g_vals[j + 1] - g_vals[j]) / (s2 - s1)
                - (g_vals[j] - g_vals[j - 1]) / (s1 - s0)
            ) / (s2 - s0)
            macro_kappas.append(s1 * math.expm1(min(dd2_g, 50.0)))

    max_loc_k = max(kappas) if kappas else 0.0
    max_mac_k = max(macro_kappas) if macro_kappas else max_loc_k
    max_kappa = max(max_loc_k, max_mac_k)

    # Check unimodality of center_Ts
    is_unimodal = True
    seen_down = False
    for j in range(1, len(center_Ts)):
        if center_Ts[j] < center_Ts[j - 1] - 1e-7:
            seen_down = True
        elif seen_down and center_Ts[j] > center_Ts[j - 1] + 1e-7:
            is_unimodal = False
            break

    # Flatness/convexity check on off-peak probes (strictly aligned by center index)
    best_j = int(np.argmax(center_Ts))
    off_peak_d2 = [d for j_idx, d in d2_Ts_indexed if j_idx != best_j]
    all_d2 = [d for _, d in d2_Ts_indexed]
    has_flat_or_convex = any(d >= -1e-6 for d in off_peak_d2) or (max(all_d2, default=-1.0) > 1e-5)

    b_lo = 0 if best_j == 0 else centers[best_j - 1]
    b_hi = M - 1 if best_j == len(centers) - 1 else centers[best_j + 1]

    # Classify using dynamically computed C_*(V, w)
    if (not math.isfinite(C_star)) or (
        max_kappa <= C_star + 0.05 * max(1.0, C_star)
        and (not has_flat_or_convex)
        and is_unimodal
    ):
        return GeneralRegimeResult(
            regime="subcritical",
            C_star=C_star,
            estimated_C=max(0.0, max_loc_k),
            max_observed_kappa=max_kappa,
            probe_terms=probe_terms,
            best_bracket=(b_lo, b_hi),
        )

    # Supercritical: infer conservative C_eff from observed excess curvature above C_*
    excess = max(0.25 * C_star, max_kappa - C_star)
    inferred_C = C_star + 3.5 * excess
    est_C = max(C_star * 1.5, min(C_star * 10.0, inferred_C))
    return GeneralRegimeResult(
        regime="supercritical",
        C_star=C_star,
        estimated_C=est_C,
        max_observed_kappa=max_kappa,
        probe_terms=probe_terms,
        best_bracket=(b_lo, b_hi),
    )


# =============================================================================
# 2. Analytical Supercritical Window via EntropyDualSolver (0 Oracle Queries)
# =============================================================================

def compute_supercritical_window_indices(
    orders: Sequence[int],
    dual: EntropyDualSolver,
    C_eff: float,
    margin: float = 1.0,
) -> Tuple[int, int]:
    """Find index interval [w_lo, w_hi] in `orders` where s * F''(s) <= C_eff + margin.

    Outside this window, log T(s) is strictly log-concave for any curvature-legal G.
    Uses 0 oracle queries!
    """
    M = len(orders)
    if M <= 8 or not math.isfinite(dual.C_star) or C_eff <= dual.C_star:
        return 0, M - 1

    # Evaluate s * F''(s) on a coarse grid of 65 points (0 oracle queries)
    grid = np.unique(np.round(np.linspace(0, M - 1, min(65, M))).astype(np.int64))
    thresh = C_eff + margin
    inside = [int(i) for i in grid if dual.scaled_fiber_curvature(orders[int(i)]) <= thresh]
    if not inside:
        # Fallback: find minimum of s * F''(s)
        best_i = min(grid, key=lambda idx: dual.scaled_fiber_curvature(orders[int(idx)]))
        return max(0, int(best_i) - 4), min(M - 1, int(best_i) + 4)

    # Expand by one grid step on each side for safety
    step_pad = max(4, (M // len(grid)) + 2)
    w_lo = max(0, inside[0] - step_pad)
    w_hi = min(M - 1, inside[-1] + step_pad)
    return w_lo, w_hi


# =============================================================================
# 3. Region Tracking, Local Peak Refinement, & Control-Variate Baseline
# =============================================================================

@dataclass
class RefinedRegion:
    left: int
    right: int
    peak_i: int
    log_peak: float
    log_mass: float
    hit_flat: bool = False


def _is_inside_regions(regions: List[RefinedRegion], idx: int) -> bool:
    return any(r.left <= idx <= r.right for r in regions)


def _neighbor_bounds(regions: List[RefinedRegion], idx: int, M: int) -> Tuple[int, int]:
    lb, rb = 0, M - 1
    for r in regions:
        if r.right < idx:
            lb = max(lb, r.right + 1)
        elif r.left > idx:
            rb = min(rb, r.left - 1)
    return lb, rb


def _local_peak_ascent_orders(
    oracle: CountingOracle,
    orders: Sequence[int],
    i0: int,
    lb: int,
    rb: int,
    init_step: int,
) -> Tuple[int, float]:
    cur = i0
    l_cur = oracle.query_log_term(orders[cur])
    step = max(1, min(init_step, (rb - lb) // 4 if rb - lb >= 4 else 1))
    li = max(lb, cur - step)
    ri = min(rb, cur + step)
    ll = oracle.query_log_term(orders[li]) if li != cur else -math.inf
    lr = oracle.query_log_term(orders[ri]) if ri != cur else -math.inf

    if ll <= l_cur and lr <= l_cur:
        return _discrete_golden_section_max_orders(oracle, orders, li, ri)

    direction = -1 if ll > lr else +1
    best_i = li if direction == -1 else ri
    best_l = ll if direction == -1 else lr
    prev_i = cur

    while True:
        step = min(step * 2, max(1, rb - lb))
        nxt = max(lb, min(rb, best_i + direction * step))
        if nxt == best_i:
            return _discrete_golden_section_max_orders(
                oracle, orders, min(prev_i, best_i), max(prev_i, best_i)
            )
        l_nxt = oracle.query_log_term(orders[nxt])
        if l_nxt <= best_l:
            return _discrete_golden_section_max_orders(
                oracle, orders, min(prev_i, nxt), max(prev_i, nxt)
            )
        prev_i = best_i
        best_i = nxt
        best_l = l_nxt


def _refine_peak_general(
    oracle: CountingOracle,
    orders: Sequence[int],
    i_hit: int,
    regions: List[RefinedRegion],
    known: Dict[int, float],
    init_step: int,
    eps: float,
) -> Optional[RefinedRegion]:
    M = len(orders)
    if _is_inside_regions(regions, i_hit):
        return None
    lb, rb = _neighbor_bounds(regions, i_hit, M)
    if lb > rb:
        return None

    i_peak, l_peak = _local_peak_ascent_orders(oracle, orders, i_hit, lb, rb, init_step=init_step)
    known[i_peak] = l_peak
    if _is_inside_regions(regions, i_peak):
        return None
    lb, rb = _neighbor_bounds(regions, i_peak, M)

    # Reject flat-floor degenerate points
    l_m1 = oracle.query_log_term(orders[i_peak - 1]) if i_peak > lb else -math.inf
    l_p1 = oracle.query_log_term(orders[i_peak + 1]) if i_peak < rb else -math.inf
    if i_peak > lb:
        known[i_peak - 1] = l_m1
    if i_peak < rb:
        known[i_peak + 1] = l_p1
    if (
        (i_peak > lb and abs(l_peak - l_m1) <= 1e-5)
        and (i_peak < rb and abs(l_peak - l_p1) <= 1e-5)
    ):
        return None

    left_log, left_end, flat_l = integrate_dyadic_outward_orders(
        oracle, orders, i_peak, l_peak, direction=-1, bound=lb, eps=eps,
        stop_on_valley=True, stop_on_flat=True, flat_tol=1e-4,
    )
    right_log, right_end, flat_r = integrate_dyadic_outward_orders(
        oracle, orders, i_peak, l_peak, direction=+1, bound=rb, eps=eps,
        stop_on_valley=True, stop_on_flat=True, flat_tol=1e-4,
    )
    if left_end == i_peak and right_end == i_peak:
        return None

    known[left_end] = oracle.query_log_term(orders[left_end])
    known[right_end] = oracle.query_log_term(orders[right_end])

    total_log = log_sum_exp_list([l_peak, left_log, right_log])
    reg = RefinedRegion(
        left=left_end,
        right=right_end,
        peak_i=i_peak,
        log_peak=l_peak,
        log_mass=total_log,
        hit_flat=(flat_l or flat_r),
    )
    regions.append(reg)
    regions.sort(key=lambda r: r.left)
    return reg


def _residual_intervals(M: int, regions: List[RefinedRegion]) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    cur = 0
    for r in sorted(regions, key=lambda x: x.left):
        if r.left > cur:
            out.append((cur, r.left - 1))
        cur = max(cur, r.right + 1)
    if cur <= M - 1:
        out.append((cur, M - 1))
    return out


def _intersect_intervals(ivs: List[Tuple[int, int]], w_lo: int, w_hi: int) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    for a, b in ivs:
        lo, hi = max(a, w_lo), min(b, w_hi)
        if lo <= hi:
            out.append((lo, hi))
    return out


class _PiecewiseLogLinearControlVariate:
    """Zero-query deterministic control-variate baseline built from already-queried points."""

    def __init__(self, resid_ivs: List[Tuple[int, int]], known: Dict[int, float]) -> None:
        self.resid_ivs = resid_ivs
        self.iv_knots_x: List[List[int]] = []
        self.iv_knots_l: List[List[float]] = []

        all_x = sorted(k for k, v in known.items() if math.isfinite(v))
        all_l = [known[k] for k in all_x]

        def interp_global(k: int) -> float:
            if not all_x:
                return -math.inf
            pos = bisect_right(all_x, k)
            if pos == 0:
                return all_l[0]
            if pos >= len(all_x):
                return all_l[-1]
            x0, x1 = all_x[pos - 1], all_x[pos]
            l0, l1 = all_l[pos - 1], all_l[pos]
            return l0 if x1 == x0 else l0 + ((k - x0) / float(x1 - x0)) * (l1 - l0)

        seg_logs: List[float] = []
        for a, b in resid_ivs:
            lo_idx = bisect_right(all_x, a - 1)
            hi_idx = bisect_right(all_x, b)
            xs = list(all_x[lo_idx:hi_idx])
            ls = list(all_l[lo_idx:hi_idx])
            if not xs or xs[0] > a:
                xs.insert(0, a)
                ls.insert(0, interp_global(a))
            if xs[-1] < b:
                xs.append(b)
                ls.append(interp_global(b))
            self.iv_knots_x.append(xs)
            self.iv_knots_l.append(ls)
            if len(xs) == 1:
                seg_logs.append(ls[0])
            else:
                n_seg = len(xs) - 1
                for j in range(n_seg):
                    seg_logs.append(
                        log_linear_discrete_sum_idx(
                            xs[j], xs[j + 1], ls[j], ls[j + 1], include_right=(j == n_seg - 1)
                        )
                    )
        self.log_total_base = log_sum_exp_list(seg_logs)

    def eval_log_base(self, iv_idx: int, k: int) -> float:
        xs = self.iv_knots_x[iv_idx]
        ls = self.iv_knots_l[iv_idx]
        if len(xs) == 1 or k <= xs[0]:
            return ls[0]
        if k >= xs[-1]:
            return ls[-1]
        pos = bisect_right(xs, k)
        if pos >= len(xs):
            return ls[-1]
        x0, x1 = xs[pos - 1], xs[pos]
        l0, l1 = ls[pos - 1], ls[pos]
        return l0 if x1 == x0 else l0 + ((k - x0) / float(x1 - x0)) * (l1 - l0)


# =============================================================================
# 4. Main Entrypoint: estimate_v7_general (B6)
# =============================================================================

def estimate_v7_general(
    oracle: CountingOracle,
    eps: float = 0.05,
    C_hint: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
    num_mom_blocks: int = 5,
    return_info: bool = False,
    m1_scale: float = 1.0,
) -> Union[float, Tuple[float, dict]]:
    """Zero-hardcoding general multivariate mixed-derivative estimator."""
    if rng is None:
        rng = np.random.default_rng(0)
    eps_eff = max(1e-4, min(0.5, float(eps)))

    # Step 0: Exact feasible integer orders (0 oracle queries)
    orders = oracle.active_feasible_orders()
    M = len(orders)
    if M == 0:
        info = {"regime": "infeasible_zero", "C_star": None, "estimated_C": 0.0, "n_regions": 0}
        return (-math.inf, info) if return_info else -math.inf

    if M <= 48:
        est = log_sum_exp_list([oracle.query_log_term(s) for s in orders])
        info = {"regime": "exact_small", "C_star": None, "estimated_C": C_hint, "n_regions": 0}
        return (est, info) if return_info else est

    # Step 1: Dynamic entropy dual & C_*(V, w) (0 oracle queries)
    dual = EntropyDualSolver(oracle.poly, oracle.N)
    C_star = dual.C_star

    known: Dict[int, float] = {}
    if C_hint is None:
        det = detect_regime_general(oracle, orders, dual, rng=rng)
        known.update(det.probe_terms)
        if det.regime == "subcritical":
            est = baseline_b3_log_concave(oracle, eps=eps_eff, bracket=det.best_bracket)
            info = {
                "regime": "subcritical",
                "C_star": C_star,
                "estimated_C": det.estimated_C,
                "max_observed_kappa": det.max_observed_kappa,
                "n_regions": 1,
            }
            return (est, info) if return_info else est
        C_eff = det.estimated_C
    else:
        C_eff = float(C_hint)
        if (not math.isfinite(C_star)) or C_eff <= C_star + 1e-9:
            est = baseline_b3_log_concave(oracle, eps=eps_eff)
            info = {
                "regime": "subcritical",
                "C_star": C_star,
                "estimated_C": C_eff,
                "n_regions": 1,
            }
            return (est, info) if return_info else est

    # Step 2: Analytical supercritical window from s * F''(s) <= C_eff + 1 (0 oracle queries)
    w_lo, w_hi = compute_supercritical_window_indices(orders, dual, C_eff, margin=1.0)
    M_sup = max(1, w_hi - w_lo + 1)

    avg_stride_win = max(1.0, float(orders[w_hi] - orders[w_lo]) / max(1.0, float(w_hi - w_lo)))
    sqrt_scale = math.sqrt(avg_stride_win * float(M) / max(1.0, math.log(float(M))))
    c_ratio = max(1.0, (C_eff - C_star) / max(1.0, 0.78 * C_star))
    c_factor = math.sqrt(c_ratio)
    eps_factor = (0.05 / eps_eff) ** 0.25
    win_frac = M_sup / float(M)
    M1 = int(math.ceil(float(m1_scale) * 1.40 * c_factor * win_frac * sqrt_scale * eps_factor))
    M1 = max(8 if m1_scale < 0.99 else 20, min(M1, M_sup))

    # Stratified probing inside supercritical window + coarse wing probes
    edges = np.linspace(w_lo, w_hi + 1, M1 + 1, dtype=np.int64)
    probe_is: List[int] = []
    for j in range(M1):
        lo_j, hi_j = int(edges[j]), int(edges[j + 1])
        if hi_j > lo_j:
            probe_is.append(int(rng.integers(lo_j, hi_j)))
    if w_lo > 20:
        probe_is.append(int(rng.integers(0, w_lo // 2)))
        probe_is.append(int(rng.integers(w_lo // 2, w_lo)))
    if w_hi < M - 21:
        mid_r = (w_hi + 1 + M - 1) // 2
        probe_is.append(int(rng.integers(w_hi + 1, max(w_hi + 2, mid_r))))
        probe_is.append(int(rng.integers(mid_r, M)))

    for idx in probe_is:
        if idx not in known:
            known[idx] = oracle.query_log_term(orders[idx])

    xs = sorted(known.keys())
    ls = [known[i] for i in xs]
    n_p = len(xs)
    l_max = max(ls)
    sup_ls = [known[i] for i in xs if w_lo <= i <= w_hi and math.isfinite(known[i])]
    bg_ref = float(np.median(sup_ls)) if sup_ls else float(np.median([v for v in ls if math.isfinite(v)] or [-math.inf]))
    sig_floor = l_max - math.log(float(M) / eps_eff) - 4.0

    candidates: List[Tuple[float, int]] = []
    for j in range(n_p):
        lj = ls[j]
        if lj < sig_floor:
            continue
        left_ok = (j == 0) or (lj > ls[j - 1] + 1e-4)
        right_ok = (j == n_p - 1) or (lj > ls[j + 1] + 1e-4)
        strict_local_max = left_ok and right_ok
        rise_above_bg = (
            (j == 0 or lj >= ls[j - 1])
            and (j == n_p - 1 or lj >= ls[j + 1])
            and (lj > bg_ref + 0.05)
            and ((j > 0 and lj > ls[j - 1] + 1e-4) or (j < n_p - 1 and lj > ls[j + 1] + 1e-4))
        )
        if strict_local_max or rise_above_bg:
            candidates.append((lj, xs[j]))

    best_idx = int(np.argmax(ls))
    if ls[best_idx] > bg_ref + 1e-3 or not candidates:
        candidates.append((ls[best_idx], xs[best_idx]))
    candidates.sort(key=lambda pair: pair[0], reverse=True)

    stratum_w = max(1, M_sup // max(1, M1))
    regions: List[RefinedRegion] = []
    max_peaks = max(10, int(math.ceil(2.5 * math.log(float(M)))))
    for _, i_hit in candidates:
        if len(regions) >= max_peaks:
            break
        _refine_peak_general(
            oracle, orders, i_hit, regions, known,
            init_step=max(2, min(32, stratum_w // 3)),
            eps=eps_eff,
        )

    # Step 3: Remaining-mass upper bound + curvature-budgeted gap-aware resampling
    stage2_probes = 0
    resid_ivs = _residual_intervals(M, regions)
    base_pre = _PiecewiseLogLinearControlVariate(resid_ivs, known)
    log_M_R = log_sum_exp_list([r.log_mass for r in regions])
    log_M_bg = base_pre.log_total_base

    need_stage2 = (
        (not regions)
        or (log_M_bg > log_M_R + math.log(0.02 * eps_eff))
        or any(r.hit_flat for r in regions)
    )
    if need_stage2 and resid_ivs:
        log_M_est = log_sum_exp_pair(log_M_R, log_M_bg)
        sup_res_ivs = _intersect_intervals(resid_ivs, w_lo, w_hi)
        res_sup_ls = [known[i] for a, b in sup_res_ivs for i in known if a <= i <= b and math.isfinite(known[i])]
        l_bg_est = float(np.median(res_sup_ls)) if res_sup_ls else bg_ref

        log_min_extra = max(log_M_est + math.log(0.06), log_M_bg + math.log(0.08))
        H_min = max(2.2, log_min_extra - l_bg_est - math.log(max(20.0, 2.0 * math.sqrt(float(M)))))
        # Dynamic curvature budget from C_eff - C_star (zero hardcoded 9.0!)
        curv_budget = max(1.0, 0.75 * (C_eff - C_star))
        s_mid = float(orders[(w_lo + w_hi) // 2])
        avg_stride = max(1.0, float(orders[w_hi] - orders[w_lo]) / max(1.0, float(w_hi - w_lo)))
        W_th = (2.0 * math.sqrt(4.0 * H_min * s_mid / curv_budget)) / avg_stride

        compact_widths = [r.right - r.left for r in regions if r.hit_flat and (r.right - r.left) >= 16]
        W_target = min(W_th, 0.92 * float(min(compact_widths))) if compact_widths else W_th
        gap_max = max(16, int(0.82 * W_target))
        active_floor = l_bg_est - 2.5

        for _s2_pass in range(2):
            resid_ivs = _residual_intervals(M, regions)
            sup_res_ivs = _intersect_intervals(resid_ivs, w_lo, w_hi)
            if not sup_res_ivs:
                break
            new_hits: List[Tuple[float, int]] = []
            any_split = False
            for a, b in sup_res_ivs:
                pts_in = sorted([i for i in known if a <= i <= b])
                if not pts_in or pts_in[0] > a:
                    pts_in.insert(0, a)
                if pts_in[-1] < b:
                    pts_in.append(b)
                for u_g, v_g in zip(pts_in[:-1], pts_in[1:]):
                    gap = v_g - u_g
                    if gap <= gap_max:
                        continue
                    lu_g = known.get(u_g, l_bg_est)
                    lv_g = known.get(v_g, l_bg_est)
                    if max(lu_g, lv_g) < active_floor:
                        continue
                    any_split = True
                    margin_g = max(1, int(0.28 * gap))
                    lo_p = u_g + margin_g
                    hi_p = max(lo_p + 1, v_g - margin_g + 1)
                    i_new = int(rng.integers(lo_p, hi_p))
                    l_new = oracle.query_log_term(orders[i_new])
                    known[i_new] = l_new
                    stage2_probes += 1
                    if l_new > max(lu_g, lv_g) + 0.06 and l_new > sig_floor:
                        new_hits.append((l_new, i_new))
            if new_hits:
                new_hits.sort(key=lambda pair: pair[0], reverse=True)
                for _, i_hit in new_hits:
                    if len(regions) >= max_peaks:
                        break
                    _refine_peak_general(
                        oracle, orders, i_hit, regions, known,
                        init_step=max(2, min(24, gap_max // 4)),
                        eps=eps_eff,
                    )
            if not any_split:
                break

    # Step 4: Unbiased Control-Variate Median-of-Means on Residual Domain
    B = max(3, int(num_mom_blocks) | 1)
    m_res_base = max(4, int(math.ceil(0.85 / math.sqrt(eps_eff))))

    for _pass in range(3):
        resid_ivs = _residual_intervals(M, regions)
        if not resid_ivs:
            est = log_sum_exp_list([r.log_mass for r in regions])
            info = {"regime": "supercritical", "C_star": C_star, "estimated_C": C_eff, "n_regions": len(regions), "stage2_probes": stage2_probes}
            return (est, info) if return_info else est

        lens = [b - a + 1 for a, b in resid_ivs]
        N_resid = sum(lens)
        cum_lens: List[int] = []
        acc = 0
        for ln in lens:
            acc += ln
            cum_lens.append(acc)

        if N_resid <= m_res_base * 2:
            exact_vals = [oracle.query_log_term(orders[i]) for a, b in resid_ivs for i in range(a, b + 1)]
            resid_log = log_sum_exp_list(exact_vals)
            est = log_sum_exp_list([r.log_mass for r in regions] + [resid_log])
            info = {"regime": "supercritical", "C_star": C_star, "estimated_C": C_eff, "n_regions": len(regions), "stage2_probes": stage2_probes}
            return (est, info) if return_info else est

        baseline = _PiecewiseLogLinearControlVariate(resid_ivs, known)
        log_M_R = log_sum_exp_list([r.log_mass for r in regions])
        if regions and baseline.log_total_base < log_M_R + math.log(0.01 * eps_eff):
            m_res = min(3, N_resid)
        else:
            m_res = min(m_res_base, N_resid)

        block_edges = np.linspace(0, N_resid, m_res + 1, dtype=np.int64)
        l_global_max = max(l_max, max((r.log_peak for r in regions), default=-math.inf))
        promoted = False
        best_out_i = -1
        best_out_l = -math.inf

        block_records: List[List[Tuple[int, int, float, float, float]]] = []
        for _b in range(B):
            rec_b: List[Tuple[int, int, float, float, float]] = []
            for j in range(m_res):
                lo_j, hi_j = int(block_edges[j]), int(block_edges[j + 1])
                w_j = float(hi_j - lo_j)
                if w_j <= 0:
                    continue
                idx_j = int(rng.integers(lo_j, hi_j))
                lo_i, hi_i = 0, len(resid_ivs) - 1
                while lo_i < hi_i:
                    mid_i = (lo_i + hi_i) // 2
                    if cum_lens[mid_i] <= idx_j:
                        lo_i = mid_i + 1
                    else:
                        hi_i = mid_i
                prev = cum_lens[lo_i - 1] if lo_i > 0 else 0
                i_j = resid_ivs[lo_i][0] + (idx_j - prev)
                l_j = oracle.query_log_term(orders[i_j])
                l_base_j = baseline.eval_log_base(lo_i, i_j)
                rec_b.append((lo_i, i_j, l_j, l_base_j, w_j))
                if (
                    _pass < 2
                    and l_j > l_base_j + 0.35
                    and l_j > l_global_max - math.log(float(M) / eps_eff) - 3.0
                    and l_j > best_out_l
                ):
                    best_out_l = l_j
                    best_out_i = i_j
            block_records.append(rec_b)

        if best_out_i >= 0 and not _is_inside_regions(regions, best_out_i):
            known[best_out_i] = best_out_l
            reg_new = _refine_peak_general(
                oracle, orders, best_out_i, regions, known,
                init_step=max(2, min(24, N_resid // (4 * m_res))),
                eps=eps_eff,
            )
            if reg_new is not None:
                promoted = True
        if promoted:
            continue

        block_log_ests: List[float] = []
        for rec_b in block_records:
            l_shift = baseline.log_total_base
            for _, _, l_j, l_base_j, w_j in rec_b:
                lw = math.log(w_j)
                if l_j + lw > l_shift:
                    l_shift = l_j + lw
                if l_base_j + lw > l_shift:
                    l_shift = l_base_j + lw
            if l_shift == -math.inf:
                block_log_ests.append(-math.inf)
                continue
            val = math.exp(baseline.log_total_base - l_shift) if baseline.log_total_base > -math.inf else 0.0
            for _, _, l_j, l_base_j, w_j in rec_b:
                lw = math.log(w_j)
                t_true = math.exp(l_j + lw - l_shift) if l_j > -math.inf else 0.0
                t_base = math.exp(l_base_j + lw - l_shift) if l_base_j > -math.inf else 0.0
                val += (t_true - t_base)
            block_log_ests.append(-math.inf if val <= 0.0 else l_shift + math.log(val))

        resid_log_mom = float(np.median(np.array(block_log_ests, dtype=np.float64)))
        est = log_sum_exp_list([r.log_mass for r in regions] + [resid_log_mom])
        info = {"regime": "supercritical", "C_star": C_star, "estimated_C": C_eff, "n_regions": len(regions), "stage2_probes": stage2_probes}
        return (est, info) if return_info else est

    est = log_sum_exp_list([r.log_mass for r in regions])
    info = {"regime": "supercritical", "C_star": C_star, "estimated_C": C_eff, "n_regions": len(regions), "stage2_probes": stage2_probes}
    return (est, info) if return_info else est
