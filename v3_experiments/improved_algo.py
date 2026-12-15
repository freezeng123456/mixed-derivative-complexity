"""
Mixed-Derivative Complexity (v3):
- Genuine OuterDerivativeOracle with log_matching_count(n, k) and automated curvature assertion
  max_k (n - k) * Delta^2 log G_{n-k} <= C.
- Compactly supported (zero float64 tail leakage) supercritical hidden spikes:
  single-peak (50% / 80%), non-flat-bottom bimodal (50/50 & 18/82), and
  adversarial 3-peak & 5-peak multi-spike instances (including narrow-spike extreme regime).
- Preserved v2 baselines: estimate_deterministic, estimate_randomized_supercritical.
- Upgraded v3 algorithms:
  1. estimate_deterministic_v3: zero-waste quadratic log-panel outward dyadic quadrature
     (eliminates extra curr+1 queries and upgrades panel accuracy to O(h^4)).
  2. detect_regime_and_C: initial 2nd-difference probe (5 triplets = 15 queries) to
     automatically classify subcritical/critical (deterministic O(log L) fast path) vs
     supercritical (randomized multi-peak path) when C is unknown.
  3. estimate_adaptive_v3: Adaptive Multi-Peak MoM with:
     - Analytical supercritical search window [w_lo, w_hi] from matching-count curvature;
     - Clean peak filtering (eliminates v2's spurious concave-shoulder refinements);
     - Remaining-mass upper bound + gap-aware randomized re-probing to capture 2-5 hidden spikes;
     - Unbiased control-variate Median-of-Means on the residual domain Omega_resid.
"""

from __future__ import annotations

import math
from bisect import bisect_right
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy.special import gammaln


# =============================================================================
# 1. Exact Matching Count & Curvature-Verified Oracle
# =============================================================================

def log_matching_count(n: int, k: int) -> float:
    """Log of the k-matching count m(n, k) = n! / (2^k * k! * (n - 2k)!)."""
    if k < 0 or 2 * k > n:
        return -math.inf
    return (
        math.lgamma(n + 1)
        - k * math.log(2.0)
        - math.lgamma(k + 1)
        - math.lgamma(n - 2 * k + 1)
    )


def log_matching_count_array(n: int) -> np.ndarray:
    """Vectorized log m(n, k) for k = 0, ..., n // 2."""
    L = n // 2
    ks = np.arange(L + 1, dtype=np.float64)
    return (
        gammaln(n + 1.0)
        - ks * math.log(2.0)
        - gammaln(ks + 1.0)
        - gammaln(n - 2.0 * ks + 1.0)
    )


def max_scaled_curvature(n: int, log_G: np.ndarray) -> float:
    """Compute max_{1 <= k <= L-1} (n - k) * Delta^2 log G_{n-k}."""
    L = len(log_G) - 1
    if L < 2:
        return -math.inf
    ks = np.arange(1, L, dtype=np.float64)
    d2 = log_G[2:] - 2.0 * log_G[1:-1] + log_G[:-2]
    return float(np.max((n - ks) * d2))


def supercritical_window_bounds(n: int, C: float, margin: float = 1.0) -> Tuple[int, int]:
    """Analytical supercritical window where -(n-k) Delta^2 log m(n, k) <= C + margin.

    Outside [w_lo, w_hi], log T_k is strictly log-concave for any curvature-legal G.
    Uses exact analytical formula with 0 oracle queries.
    """
    L = n // 2
    if L < 4 or C <= 9.0:
        return 0, L
    # Asymptotic exact formula: -(n-k) Delta^2 log m(n,k) ~ 1 + 1/(x(1-2x)), x = k/n.
    # Solve x(1-2x) >= 1 / (C + margin - 1) => 2x^2 - x + 1/(C + margin - 1) <= 0.
    denom = max(8.0, float(C) + float(margin) - 1.0)
    disc = 1.0 - 8.0 / denom
    if disc <= 0.0:
        return max(0, L // 2 - 4), min(L, L // 2 + 4)
    sq = math.sqrt(disc)
    x_lo = 0.25 * (1.0 - sq)
    x_hi = 0.25 * (1.0 + sq)
    w_lo = max(0, int(math.floor(x_lo * n)) - 4)
    w_hi = min(L, int(math.ceil(x_hi * n)) + 4)
    return w_lo, w_hi


class OuterDerivativeOracle:
    """Oracle for T_k = m(n, k) * G_{n-k}, k = 0, ..., floor(n/2).

    Enforces the curvature promise max_k (n - k) Delta^2 log G_{n-k} <= C
    and tracks exact query counts.
    """

    def __init__(
        self,
        n: int,
        log_G: np.ndarray,
        C: float,
        verify_curvature: bool = True,
        curvature_tol: float = 1e-9,
    ) -> None:
        self.n = int(n)
        self.L = self.n // 2
        self.C = float(C)
        self.log_G = np.asarray(log_G, dtype=np.float64)
        if self.log_G.shape != (self.L + 1,):
            raise ValueError(
                f"Expected log_G of shape ({self.L + 1},), got {self.log_G.shape}"
            )
        self.max_curvature = max_scaled_curvature(self.n, self.log_G)
        if verify_curvature and self.max_curvature > self.C + curvature_tol:
            raise AssertionError(
                f"Curvature promise violated: max (n-k) Delta^2 log G = "
                f"{self.max_curvature:.8f} > C = {self.C:.8f}"
            )
        self._cache: Dict[int, float] = {}
        self.query_count: int = 0
        self.total_calls: int = 0

    def reset_queries(self) -> None:
        self._cache.clear()
        self.query_count = 0
        self.total_calls = 0

    def eval_log_G(self, k: int) -> float:
        """Query log G_{n-k} at index k (cached per distinct k for query counting)."""
        k = int(k)
        if k < 0 or k > self.L:
            return -math.inf
        self.total_calls += 1
        if k not in self._cache:
            self._cache[k] = float(self.log_G[k])
            self.query_count += 1
        return self._cache[k]

    def eval_log_term(self, k: int) -> float:
        """Return log T_k = log m(n, k) + log G_{n-k}."""
        k = int(k)
        if k < 0 or k > self.L:
            return -math.inf
        return log_matching_count(self.n, k) + self.eval_log_G(k)

    @property
    def queried_points(self) -> List[int]:
        return sorted(self._cache.keys())

    def true_log_terms(self) -> np.ndarray:
        return log_matching_count_array(self.n) + self.log_G

    def true_log_sum(self) -> float:
        lt = self.true_log_terms()
        m = float(np.max(lt))
        return m + math.log(float(np.sum(np.exp(lt - m))))


# =============================================================================
# 2. Exact Discrete Log-Linear & Log-Quadratic Panel Quadrature
# =============================================================================

def _log_sum_exp_pair(a: float, b: float) -> float:
    if a == -math.inf:
        return b
    if b == -math.inf:
        return a
    if a >= b:
        return a + math.log1p(math.exp(b - a))
    return b + math.log1p(math.exp(a - b))


def _log_sum_exp_list(vals: Sequence[float]) -> float:
    if not vals:
        return -math.inf
    m = max(vals)
    if m == -math.inf:
        return -math.inf
    return m + math.log(sum(math.exp(v - m) for v in vals))


def _log_linear_discrete_sum(
    u: int, v: int, lu: float, lv: float, include_right: bool = False
) -> float:
    """Exact log of sum_{k=u}^{v-1} exp(linear_interp(k)) (or up to v if include_right)."""
    n_pts = (v - u + 1) if include_right else (v - u)
    if n_pts <= 0:
        return -math.inf
    if n_pts == 1:
        return lu
    slope = (lv - lu) / float(v - u)
    if abs(slope) < 1e-12:
        return lu + math.log(float(n_pts)) + 0.5 * slope * (n_pts - 1)
    if slope > 0.0:
        top = lu + (n_pts - 1) * slope
        num = -math.expm1(-n_pts * slope)
        den = -math.expm1(-slope)
        return top + math.log(num / den)
    num = -math.expm1(n_pts * slope)
    den = -math.expm1(slope)
    return lu + math.log(num / den)


def _log_quad_discrete_sum(
    u: int,
    m: int,
    v: int,
    lu: float,
    lm: float,
    lv: float,
    exclude_left: bool = False,
) -> float:
    """Exact log-sum of exp(q(k)) for quadratic q through (u, lu), (m, lm), (v, lv).

    Covers k in [u+1, v] if exclude_left else [u, v-1], using 0 extra oracle queries.
    """
    start = u + 1 if exclude_left else u
    end = v if exclude_left else v - 1
    n_pts = end - start + 1
    if n_pts <= 0:
        return -math.inf
    if n_pts == 1:
        return lv if exclude_left else lu

    x0 = float(u - m)
    x2 = float(v - m)
    d0 = (lu - lm) / x0
    d2 = (lv - lm) / x2
    a = (d2 - d0) / (x2 - x0)
    b = d0 - a * x0

    if n_pts <= 64:
        xs = np.arange(start - m, end - m + 1, dtype=np.float64)
        qs = (a * xs + b) * xs + lm
        mx = float(np.max(qs))
        return mx + math.log(float(np.sum(np.exp(qs - mx))))

    # 32-segment exact log-linear sub-quadrature on the quadratic polynomial (0 oracle queries)
    iknots = np.unique(np.round(np.linspace(start, end, 33)).astype(np.int64))
    xs = (iknots - m).astype(np.float64)
    qs = (a * xs + b) * xs + lm
    acc = -math.inf
    n_seg = len(iknots) - 1
    for i in range(n_seg):
        seg = _log_linear_discrete_sum(
            int(iknots[i]),
            int(iknots[i + 1]),
            float(qs[i]),
            float(qs[i + 1]),
            include_right=(i == n_seg - 1),
        )
        acc = _log_sum_exp_pair(acc, seg)
    return acc


def _adaptive_panel_log_sum(
    oracle: OuterDerivativeOracle,
    u: int,
    v: int,
    lu: float,
    lv: float,
    eps: float,
    log_ref_scale: float,
    max_depth: int = 24,
) -> float:
    """v2 adaptive panel integrator via midpoint subdivision (log-linear)."""
    if v <= u:
        return -math.inf
    if v == u + 1:
        return lu
    if v == u + 2:
        lm = oracle.eval_log_term(u + 1)
        return _log_sum_exp_pair(lu, lm)

    m = (u + v) // 2
    lm = oracle.eval_log_term(m)
    t = (m - u) / float(v - u)
    lin_m = lu + t * (lv - lu)
    curv_err = abs(lm - lin_m)

    left_est = _log_linear_discrete_sum(u, m, lu, lm, include_right=False)
    right_est = _log_linear_discrete_sum(m, v, lm, lv, include_right=False)
    two_half = _log_sum_exp_pair(left_est, right_est)

    panel_tol = max(1e-4, 0.75 * eps)
    is_significant = two_half > log_ref_scale + math.log(max(1e-12, eps)) - 5.5

    if max_depth <= 0 or curv_err <= panel_tol or not is_significant:
        return two_half

    s_left = _adaptive_panel_log_sum(
        oracle, u, m, lu, lm, eps, log_ref_scale, max_depth - 1
    )
    s_right = _adaptive_panel_log_sum(
        oracle, m, v, lm, lv, eps, log_ref_scale, max_depth - 1
    )
    return _log_sum_exp_pair(s_left, s_right)


def _adaptive_panel_log_sum_v3(
    oracle: OuterDerivativeOracle,
    u: int,
    v: int,
    lu: float,
    lv: float,
    eps: float,
    log_ref_scale: float,
    exclude_left: bool = False,
    max_depth: int = 20,
) -> float:
    """v3 adaptive panel integrator: quadratic log-quadrature + zero extra endpoint queries."""
    if v <= u:
        return -math.inf
    if v == u + 1:
        return lv if exclude_left else lu
    if v == u + 2:
        lm = oracle.eval_log_term(u + 1)
        return _log_sum_exp_pair(lm, lv) if exclude_left else _log_sum_exp_pair(lu, lm)

    m = (u + v) // 2
    lm = oracle.eval_log_term(m)
    t = (m - u) / float(v - u)
    lin_m = lu + t * (lv - lu)
    curv_err = abs(lm - lin_m)

    quad_est = _log_quad_discrete_sum(u, m, v, lu, lm, lv, exclude_left=exclude_left)

    panel_tol = max(2e-4, 1.5 * eps)
    is_significant = quad_est > log_ref_scale + math.log(max(1e-12, eps)) - 5.0

    if max_depth <= 0 or curv_err <= panel_tol or not is_significant:
        return quad_est

    s_left = _adaptive_panel_log_sum_v3(
        oracle, u, m, lu, lm, eps, log_ref_scale, exclude_left=exclude_left, max_depth=max_depth - 1
    )
    s_right = _adaptive_panel_log_sum_v3(
        oracle, m, v, lm, lv, eps, log_ref_scale, exclude_left=exclude_left, max_depth=max_depth - 1
    )
    return _log_sum_exp_pair(s_left, s_right)


def _discrete_golden_section_max(
    oracle: OuterDerivativeOracle,
    lo: int,
    hi: int,
) -> Tuple[int, float]:
    """Exact discrete golden-section search for a maximum on [lo, hi]."""
    inv_phi = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = int(lo), int(hi)
    if a >= b:
        return a, oracle.eval_log_term(a)

    c = b - int(round(inv_phi * (b - a)))
    d = a + int(round(inv_phi * (b - a)))
    if c == d:
        c = max(a, c - 1)
        d = min(b, d + 1)
    fc = oracle.eval_log_term(c)
    fd = oracle.eval_log_term(d)

    while b - a > 3:
        if fc < fd:
            a = c
            c = d
            fc = fd
            d = a + int(round(inv_phi * (b - a)))
            if d == c:
                d = min(b, c + 1)
            fd = oracle.eval_log_term(d)
        else:
            b = d
            d = c
            fd = fc
            c = b - int(round(inv_phi * (b - a)))
            if c == d:
                c = max(a, d - 1)
            fc = oracle.eval_log_term(c)

    best_k = a
    best_v = oracle.eval_log_term(a)
    for k in range(a + 1, b + 1):
        vk = oracle.eval_log_term(k)
        if vk > best_v:
            best_v = vk
            best_k = k
    return best_k, best_v


# =============================================================================
# 3. Deterministic Estimators (v2 Baseline & v3 Quadratic Upgrade)
# =============================================================================

def _integrate_dyadic_outward(
    oracle: OuterDerivativeOracle,
    k_peak: int,
    l_peak: float,
    direction: int,
    bound: int,
    eps: float,
    stop_on_valley: bool = False,
    stop_on_flat: bool = False,
    flat_tol: float = 1e-4,
    bg_log_level: Optional[float] = None,
) -> Tuple[float, int]:
    """v2 outward dyadic integrator."""
    L = oracle.L
    tail_cutoff = l_peak - math.log(max(2.0, float(L)) / max(1e-6, eps)) - 5.0
    panels: List[float] = []

    curr = k_peak
    l_curr = l_peak
    step = 1
    furthest = k_peak

    while curr != bound:
        nxt = curr + direction * step
        nxt = min(nxt, bound) if direction > 0 else max(nxt, bound)
        l_nxt = oracle.eval_log_term(nxt)

        if stop_on_valley and l_nxt > l_curr + 1e-9:
            a_v, b_v = (curr, nxt) if direction > 0 else (nxt, curr)
            while b_v - a_v > 2:
                m1 = a_v + (b_v - a_v) // 3
                m2 = b_v - (b_v - a_v) // 3
                if oracle.eval_log_term(m1) <= oracle.eval_log_term(m2):
                    b_v = m2
                else:
                    a_v = m1
            valley_k = min(range(a_v, b_v + 1), key=oracle.eval_log_term)
            if valley_k != curr:
                l_val = oracle.eval_log_term(valley_k)
                if direction > 0 and valley_k > curr:
                    if valley_k == curr + 1:
                        panels.append(l_val)
                    else:
                        l_c1 = oracle.eval_log_term(curr + 1)
                        panels.append(
                            _log_sum_exp_pair(
                                _adaptive_panel_log_sum(
                                    oracle, curr + 1, valley_k, l_c1, l_val, eps, l_peak
                                ),
                                l_val,
                            )
                        )
                elif direction < 0 and valley_k < curr:
                    panels.append(
                        _adaptive_panel_log_sum(
                            oracle, valley_k, curr, l_val, l_curr, eps, l_peak
                        )
                    )
                furthest = valley_k
            break

        if stop_on_flat and abs(l_nxt - l_curr) <= flat_tol:
            if bg_log_level is None or l_nxt <= bg_log_level + 0.15:
                mid = (curr + nxt) // 2
                l_mid = oracle.eval_log_term(mid) if (mid != curr and mid != nxt) else l_nxt
                if abs(l_mid - l_curr) <= flat_tol and abs(l_nxt - l_mid) <= flat_tol:
                    break

        if direction > 0:
            if nxt == curr + 1:
                panels.append(l_nxt)
            else:
                l_c1 = oracle.eval_log_term(curr + 1)
                sub = _adaptive_panel_log_sum(
                    oracle, curr + 1, nxt, l_c1, l_nxt, eps, l_peak
                )
                panels.append(_log_sum_exp_pair(sub, l_nxt))
        else:
            sub = _adaptive_panel_log_sum(
                oracle, nxt, curr, l_nxt, l_curr, eps, l_peak
            )
            panels.append(sub)

        furthest = nxt
        curr = nxt
        l_curr = l_nxt

        if l_curr < tail_cutoff and (not stop_on_valley or l_curr < l_peak - 2.0):
            break

        step *= 2

    return _log_sum_exp_list(panels), furthest


def _integrate_dyadic_outward_v3(
    oracle: OuterDerivativeOracle,
    k_peak: int,
    l_peak: float,
    direction: int,
    bound: int,
    eps: float,
    stop_on_valley: bool = False,
    stop_on_flat: bool = False,
    flat_tol: float = 1e-4,
) -> Tuple[float, int, bool]:
    """v3 outward dyadic integrator: zero extra curr+1 queries, quadratic panels,
    and robust local flatness detection (no fragile global bg_log_level).

    Returns (log_sum_excluding_k_peak, furthest_included_index, hit_flat_floor).
    """
    L = oracle.L
    tail_cutoff = l_peak - math.log(max(2.0, float(L)) / max(1e-6, eps)) - 5.0
    panels: List[float] = []

    curr = k_peak
    l_curr = l_peak
    step = 1
    furthest = k_peak
    hit_flat = False

    while curr != bound:
        nxt = min(curr + step, bound) if direction > 0 else max(curr - step, bound)
        l_nxt = oracle.eval_log_term(nxt)

        if stop_on_valley and l_nxt > l_curr + 1e-9:
            a_v, b_v = (curr, nxt) if direction > 0 else (nxt, curr)
            while b_v - a_v > 2:
                m1 = a_v + (b_v - a_v) // 3
                m2 = b_v - (b_v - a_v) // 3
                if oracle.eval_log_term(m1) <= oracle.eval_log_term(m2):
                    b_v = m2
                else:
                    a_v = m1
            valley_k = min(range(a_v, b_v + 1), key=oracle.eval_log_term)
            if valley_k != curr:
                l_val = oracle.eval_log_term(valley_k)
                if direction > 0 and valley_k > curr:
                    panels.append(
                        _adaptive_panel_log_sum_v3(
                            oracle, curr, valley_k, l_curr, l_val, eps, l_peak, exclude_left=True
                        )
                    )
                elif direction < 0 and valley_k < curr:
                    panels.append(
                        _adaptive_panel_log_sum_v3(
                            oracle, valley_k, curr, l_val, l_curr, eps, l_peak, exclude_left=False
                        )
                    )
                furthest = valley_k
            break

        # Robust local flatness check: must have descended from peak before stopping on flat floor
        if stop_on_flat and l_curr < l_peak - 0.35 and abs(l_nxt - l_curr) <= flat_tol:
            mid = (curr + nxt) // 2
            l_mid = oracle.eval_log_term(mid) if (mid != curr and mid != nxt) else l_nxt
            if abs(l_mid - l_curr) <= flat_tol and abs(l_nxt - l_mid) <= flat_tol:
                hit_flat = True
                break

        if direction > 0:
            panels.append(
                _adaptive_panel_log_sum_v3(
                    oracle, curr, nxt, l_curr, l_nxt, eps, l_peak, exclude_left=True
                )
            )
        else:
            panels.append(
                _adaptive_panel_log_sum_v3(
                    oracle, nxt, curr, l_nxt, l_curr, eps, l_peak, exclude_left=False
                )
            )

        furthest = nxt
        curr = nxt
        l_curr = l_nxt

        if l_curr < tail_cutoff and (not stop_on_valley or l_curr < l_peak - 2.0):
            break

        step *= 2

    return _log_sum_exp_list(panels), furthest, hit_flat


def estimate_deterministic(
    oracle: OuterDerivativeOracle,
    eps: float = 0.05,
) -> float:
    """v2 deterministic unimodal estimator (preserved as baseline)."""
    L = oracle.L
    k_star, l_star = _discrete_golden_section_max(oracle, 0, L)
    left_log, _ = _integrate_dyadic_outward(
        oracle, k_star, l_star, direction=-1, bound=0, eps=eps
    )
    right_log, _ = _integrate_dyadic_outward(
        oracle, k_star, l_star, direction=+1, bound=L, eps=eps
    )
    return _log_sum_exp_list([l_star, left_log, right_log])


def estimate_deterministic_v3(
    oracle: OuterDerivativeOracle,
    eps: float = 0.05,
    bracket: Optional[Tuple[int, int]] = None,
) -> float:
    """v3 deterministic unimodal estimator with quadratic log-panel quadrature."""
    L = oracle.L
    lo, hi = (0, L) if bracket is None else (max(0, bracket[0]), min(L, bracket[1]))
    k_star, l_star = _discrete_golden_section_max(oracle, lo, hi)
    left_log, _, _ = _integrate_dyadic_outward_v3(
        oracle, k_star, l_star, direction=-1, bound=0, eps=eps
    )
    right_log, _, _ = _integrate_dyadic_outward_v3(
        oracle, k_star, l_star, direction=+1, bound=L, eps=eps
    )
    return _log_sum_exp_list([l_star, left_log, right_log])


# =============================================================================
# 4. Shared Region Helpers & Preserved v2 Randomized Estimator
# =============================================================================

@dataclass
class RefinedRegion:
    left: int       # inclusive
    right: int      # inclusive
    peak_k: int
    log_peak: float
    log_mass: float
    hit_flat: bool = False


def _merge_and_check_inside(regions: List[RefinedRegion], k: int) -> bool:
    for r in regions:
        if r.left <= k <= r.right:
            return True
    return False


def _neighbor_bounds(regions: List[RefinedRegion], k: int, L: int) -> Tuple[int, int]:
    lb = 0
    rb = L
    for r in regions:
        if r.right < k:
            lb = max(lb, r.right + 1)
        elif r.left > k:
            rb = min(rb, r.left - 1)
    return lb, rb


def _local_peak_ascent(
    oracle: OuterDerivativeOracle,
    x0: int,
    lb: int,
    rb: int,
    init_step: int,
) -> Tuple[int, float]:
    """Ascend from x0 within [lb, rb] to bracket and locate the local maximum."""
    cur = x0
    l_cur = oracle.eval_log_term(cur)

    step = max(1, min(init_step, (rb - lb) // 4 if rb - lb >= 4 else 1))
    left_k = max(lb, cur - step)
    right_k = min(rb, cur + step)
    l_left = oracle.eval_log_term(left_k) if left_k != cur else -math.inf
    l_right = oracle.eval_log_term(right_k) if right_k != cur else -math.inf

    if l_left <= l_cur and l_right <= l_cur:
        return _discrete_golden_section_max(oracle, left_k, right_k)

    direction = -1 if l_left > l_right else +1
    best_k = left_k if direction == -1 else right_k
    best_l = l_left if direction == -1 else l_right
    prev_k = cur

    while True:
        step = min(step * 2, max(1, rb - lb))
        nxt = max(lb, min(rb, best_k + direction * step))
        if nxt == best_k:
            return _discrete_golden_section_max(
                oracle, min(prev_k, best_k), max(prev_k, best_k)
            )
        l_nxt = oracle.eval_log_term(nxt)
        if l_nxt <= best_l:
            return _discrete_golden_section_max(
                oracle, min(prev_k, nxt), max(prev_k, nxt)
            )
        prev_k = best_k
        best_k = nxt
        best_l = l_nxt


def _refine_peak_from_hit(
    oracle: OuterDerivativeOracle,
    x_hit: int,
    regions: List[RefinedRegion],
    init_step: int,
    eps: float,
    bg_log_level: Optional[float],
) -> Optional[RefinedRegion]:
    """v2 peak refinement."""
    if _merge_and_check_inside(regions, x_hit):
        return None
    lb, rb = _neighbor_bounds(regions, x_hit, oracle.L)
    if lb > rb:
        return None

    k_peak, l_peak = _local_peak_ascent(oracle, x_hit, lb, rb, init_step=init_step)
    if _merge_and_check_inside(regions, k_peak):
        return None
    lb, rb = _neighbor_bounds(regions, k_peak, oracle.L)

    left_log, left_end = _integrate_dyadic_outward(
        oracle,
        k_peak,
        l_peak,
        direction=-1,
        bound=lb,
        eps=eps,
        stop_on_valley=True,
        stop_on_flat=True,
        flat_tol=1e-4,
        bg_log_level=bg_log_level,
    )
    right_log, right_end = _integrate_dyadic_outward(
        oracle,
        k_peak,
        l_peak,
        direction=+1,
        bound=rb,
        eps=eps,
        stop_on_valley=True,
        stop_on_flat=True,
        flat_tol=1e-4,
        bg_log_level=bg_log_level,
    )
    total_log = _log_sum_exp_list([l_peak, left_log, right_log])
    reg = RefinedRegion(
        left=left_end,
        right=right_end,
        peak_k=k_peak,
        log_peak=l_peak,
        log_mass=total_log,
    )
    regions.append(reg)
    regions.sort(key=lambda r: r.left)
    return reg


def _residual_intervals(L: int, regions: List[RefinedRegion]) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    cur = 0
    for r in sorted(regions, key=lambda x: x.left):
        if r.left > cur:
            out.append((cur, r.left - 1))
        cur = max(cur, r.right + 1)
    if cur <= L:
        out.append((cur, L))
    return out


def _index_in_intervals(
    intervals: List[Tuple[int, int]], cum_lens: List[int], idx: int
) -> int:
    lo, hi = 0, len(intervals) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if cum_lens[mid] <= idx:
            lo = mid + 1
        else:
            hi = mid
    prev = cum_lens[lo - 1] if lo > 0 else 0
    return intervals[lo][0] + (idx - prev)


def estimate_randomized_supercritical(
    oracle: OuterDerivativeOracle,
    eps: float = 0.05,
    C: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
    num_mom_blocks: int = 5,
) -> float:
    """Preserved v2 randomized supercritical estimator (for direct v2 vs v3 comparison)."""
    if rng is None:
        rng = np.random.default_rng()
    L = oracle.L
    C_eff = float(oracle.C if C is None else C)
    eps_eff = max(1e-4, min(0.5, float(eps)))

    if L <= 64:
        vals = [oracle.eval_log_term(k) for k in range(L + 1)]
        return _log_sum_exp_list(vals)

    sqrt_scale = math.sqrt(float(L) / max(1.0, math.log(float(L))))
    c_factor = math.sqrt(max(1.0, C_eff - 8.0) / 7.0)
    eps_factor = (0.05 / eps_eff) ** 0.25
    M_disc = int(math.ceil(2.2 * c_factor * sqrt_scale * eps_factor))
    M_disc = max(24, min(M_disc, L + 1))

    edges = np.linspace(0, L + 1, M_disc + 1, dtype=np.int64)
    xs: List[int] = []
    ls: List[float] = []
    for j in range(M_disc):
        lo_j, hi_j = int(edges[j]), int(edges[j + 1])
        if hi_j <= lo_j:
            continue
        xj = int(rng.integers(lo_j, hi_j))
        xs.append(xj)
        ls.append(oracle.eval_log_term(xj))

    n_p = len(xs)
    l_arr = np.array(ls, dtype=np.float64)
    l_max = float(np.max(l_arr))
    bg_log_level = float(np.median(l_arr))

    sig_floor = l_max - math.log(float(L) / eps_eff) - 4.0
    candidates: List[Tuple[float, int]] = []
    for j in range(n_p):
        lj = ls[j]
        if lj < sig_floor:
            continue
        is_local_max = (
            (j == 0 or lj >= ls[j - 1])
            and (j == n_p - 1 or lj >= ls[j + 1])
            and (
                (j > 0 and lj > ls[j - 1] + 1e-6)
                or (j < n_p - 1 and lj > ls[j + 1] + 1e-6)
            )
        )
        is_bump_outlier = False
        if 0 < j < n_p - 1:
            t = (xs[j] - xs[j - 1]) / float(xs[j + 1] - xs[j - 1])
            lin_j = ls[j - 1] + t * (ls[j + 1] - ls[j - 1])
            if lj - lin_j > 0.03:
                is_bump_outlier = True
        if is_local_max or is_bump_outlier:
            candidates.append((lj, xs[j]))

    best_idx = int(np.argmax(l_arr))
    candidates.append((ls[best_idx], xs[best_idx]))
    candidates.sort(key=lambda pair: pair[0], reverse=True)

    stratum_w = max(1, (L + 1) // max(1, M_disc))
    regions: List[RefinedRegion] = []
    max_peaks = max(6, int(math.ceil(2.0 * math.log(float(L)))))
    for _, x_hit in candidates:
        if len(regions) >= max_peaks:
            break
        _refine_peak_from_hit(
            oracle,
            x_hit,
            regions,
            init_step=max(1, stratum_w // 4),
            eps=eps_eff,
            bg_log_level=bg_log_level,
        )

    B = max(3, int(num_mom_blocks) | 1)
    m_res_target = max(
        6,
        int(math.ceil(max(0.40 * M_disc / B, 1.2 / math.sqrt(eps_eff)))),
    )

    for _pass in range(3):
        resid_ivs = _residual_intervals(L, regions)
        if not resid_ivs:
            return _log_sum_exp_list([r.log_mass for r in regions])

        lens = [b - a + 1 for a, b in resid_ivs]
        N_resid = sum(lens)
        cum_lens: List[int] = []
        acc = 0
        for ln in lens:
            acc += ln
            cum_lens.append(acc)

        if N_resid <= m_res_target:
            exact_vals = [
                oracle.eval_log_term(k)
                for a, b in resid_ivs
                for k in range(a, b + 1)
            ]
            resid_log = _log_sum_exp_list(exact_vals)
            return _log_sum_exp_list([r.log_mass for r in regions] + [resid_log])

        m_res = min(m_res_target, N_resid)
        block_edges = np.linspace(0, N_resid, m_res + 1, dtype=np.int64)

        block_samples_k: List[List[int]] = []
        block_samples_l: List[List[float]] = []
        block_weights: List[List[float]] = []
        all_res_l: List[float] = []

        for _b in range(B):
            ks_b: List[int] = []
            ls_b: List[float] = []
            ws_b: List[float] = []
            for j in range(m_res):
                lo_j, hi_j = int(block_edges[j]), int(block_edges[j + 1])
                w_j = float(hi_j - lo_j)
                if w_j <= 0:
                    continue
                idx_j = int(rng.integers(lo_j, hi_j))
                k_j = _index_in_intervals(resid_ivs, cum_lens, idx_j)
                l_j = oracle.eval_log_term(k_j)
                ks_b.append(k_j)
                ls_b.append(l_j)
                ws_b.append(w_j)
                all_res_l.append(l_j)
            block_samples_k.append(ks_b)
            block_samples_l.append(ls_b)
            block_weights.append(ws_b)

        res_arr = np.array(all_res_l, dtype=np.float64)
        res_med = float(np.median(res_arr))
        res_max = float(np.max(res_arr))
        if _pass < 2 and res_max > res_med + 0.5:
            best_k_out = -1
            best_l_out = -math.inf
            for ks_b, ls_b in zip(block_samples_k, block_samples_l):
                for k_j, l_j in zip(ks_b, ls_b):
                    if l_j > best_l_out:
                        best_l_out = l_j
                        best_k_out = k_j
            if best_k_out >= 0 and not _merge_and_check_inside(regions, best_k_out):
                _refine_peak_from_hit(
                    oracle,
                    best_k_out,
                    regions,
                    init_step=max(1, N_resid // (4 * m_res)),
                    eps=eps_eff,
                    bg_log_level=res_med,
                )
                continue

        block_log_ests: List[float] = []
        for ls_b, ws_b in zip(block_samples_l, block_weights):
            terms = [l_j + math.log(w_j) for l_j, w_j in zip(ls_b, ws_b)]
            block_log_ests.append(_log_sum_exp_list(terms))

        resid_log_mom = float(np.median(np.array(block_log_ests, dtype=np.float64)))
        return _log_sum_exp_list([r.log_mass for r in regions] + [resid_log_mom])

    return _log_sum_exp_list([r.log_mass for r in regions])


# =============================================================================
# 5. v3 Unknown-C Regime Detector & Adaptive Multi-Peak MoM Estimator
# =============================================================================

@dataclass
class RegimeDetectionResult:
    regime: str                 # "subcritical" or "supercritical"
    estimated_C: float          # estimated effective C
    max_observed_kappa: float   # max_i (n - k_i) Delta^2 log G(k_i)
    max_observed_d2_T: float    # max_i Delta^2 log T(k_i)
    probe_points: Dict[int, float]  # evaluated (k -> log T_k)
    best_bracket: Tuple[int, int]   # narrowed unimodal bracket for deterministic fast path


def detect_regime_and_C(
    oracle: OuterDerivativeOracle,
    rng: Optional[np.random.Generator] = None,
) -> RegimeDetectionResult:
    """Initial 2nd-difference probe (7 jittered-stratified triplets = 21 queries)
    combining local h=1 scaled curvature, conservative macroscopic divided-difference
    curvature, flatness/convexity test, and unimodality check to classify
    subcritical/critical vs supercritical regime without prior knowledge of C.
    """
    n = oracle.n
    L = oracle.L
    edges = np.linspace(int(0.16 * L), int(0.84 * L), 8, dtype=np.int64)
    if rng is None:
        centers = [max(1, min(L - 1, int((edges[i] + edges[i + 1]) // 2))) for i in range(7)]
    else:
        centers = [
            max(1, min(L - 1, int(rng.integers(int(edges[i]), max(int(edges[i]) + 1, int(edges[i + 1]))))))
            for i in range(7)
        ]

    kappas: List[float] = []
    d2_Ts: List[float] = []
    g_vals: List[float] = []
    center_vals: List[float] = []
    probe_pts: Dict[int, float] = {}

    for kc in centers:
        g_m = oracle.eval_log_G(kc - 1)
        g_0 = oracle.eval_log_G(kc)
        g_p = oracle.eval_log_G(kc + 1)
        d2_g = g_p - 2.0 * g_0 + g_m
        kappa = (n - kc) * d2_g
        kappas.append(kappa)
        g_vals.append(g_0)

        t_m = log_matching_count(n, kc - 1) + g_m
        t_0 = log_matching_count(n, kc) + g_0
        t_p = log_matching_count(n, kc + 1) + g_p
        d2_t = t_p - 2.0 * t_0 + t_m
        d2_Ts.append(d2_t)
        center_vals.append(t_0)
        probe_pts[kc - 1] = t_m
        probe_pts[kc] = t_0
        probe_pts[kc + 1] = t_p

    # Conservative macroscopic 2nd divided difference: (n - x2) * DD^2(log G) <= C
    macro_kappas: List[float] = []
    for i in range(1, len(centers) - 1):
        x0, x1, x2 = float(centers[i - 1]), float(centers[i]), float(centers[i + 1])
        dd2 = 2.0 * (
            (g_vals[i + 1] - g_vals[i]) / (x2 - x1)
            - (g_vals[i] - g_vals[i - 1]) / (x1 - x0)
        ) / (x2 - x0)
        macro_kappas.append((n - x2) * dd2)

    max_loc_kappa = max(kappas)
    max_mac_kappa = max(macro_kappas) if macro_kappas else max_loc_kappa
    max_kappa = max(max_loc_kappa, max_mac_kappa)
    max_d2_T = max(d2_Ts)

    # Check unimodality of the 7 center probes
    is_unimodal = True
    seen_down = False
    for i in range(1, len(center_vals)):
        if center_vals[i] < center_vals[i - 1] - 1e-7:
            seen_down = True
        elif seen_down and center_vals[i] > center_vals[i - 1] + 1e-7:
            is_unimodal = False
            break

    # Flatness / convexity check on off-center probes (even C=9 has d2_T < -1e-5 off center)
    off_center_d2 = [d2_Ts[i] for i in range(len(d2_Ts)) if i != 3]
    has_flat_or_convex = any(d >= -1e-6 for d in off_center_d2) or (max_d2_T > 1e-5)

    # Best unimodal bracket from the 7 centers
    best_idx = int(np.argmax(center_vals))
    b_lo = 0 if best_idx == 0 else centers[best_idx - 1]
    b_hi = L if best_idx == len(centers) - 1 else centers[best_idx + 1]

    if max_kappa <= 9.05 and (not has_flat_or_convex) and is_unimodal:
        return RegimeDetectionResult(
            regime="subcritical",
            estimated_C=max(0.0, max_loc_kappa),
            max_observed_kappa=max_kappa,
            max_observed_d2_T=max_d2_T,
            probe_points=probe_pts,
            best_bracket=(b_lo, b_hi),
        )

    # Supercritical: infer conservative C_eff from background/valley curvature.
    inferred_C = 9.0 + 4.0 * max(1.75, max_kappa - 9.0)
    est_C = max(16.0, min(64.0, inferred_C))
    return RegimeDetectionResult(
        regime="supercritical",
        estimated_C=est_C,
        max_observed_kappa=max_kappa,
        max_observed_d2_T=max_d2_T,
        probe_points=probe_pts,
        best_bracket=(b_lo, b_hi),
    )


def _refine_peak_from_hit_v3(
    oracle: OuterDerivativeOracle,
    x_hit: int,
    regions: List[RefinedRegion],
    known: Dict[int, float],
    init_step: int,
    eps: float,
) -> Optional[RefinedRegion]:
    """v3 peak refinement: rejects degenerate flat-floor hits and uses quadratic quadrature."""
    if _merge_and_check_inside(regions, x_hit):
        return None
    lb, rb = _neighbor_bounds(regions, x_hit, oracle.L)
    if lb > rb:
        return None

    k_peak, l_peak = _local_peak_ascent(oracle, x_hit, lb, rb, init_step=init_step)
    known[k_peak] = l_peak
    if _merge_and_check_inside(regions, k_peak):
        return None
    lb, rb = _neighbor_bounds(regions, k_peak, oracle.L)

    # Reject degenerate flat-floor points (avoids v2's 14 spurious point-regions on C=36)
    l_m1 = oracle.eval_log_term(k_peak - 1) if k_peak > lb else -math.inf
    l_p1 = oracle.eval_log_term(k_peak + 1) if k_peak < rb else -math.inf
    if k_peak > lb:
        known[k_peak - 1] = l_m1
    if k_peak < rb:
        known[k_peak + 1] = l_p1
    if (
        (k_peak > lb and abs(l_peak - l_m1) <= 1e-5)
        and (k_peak < rb and abs(l_peak - l_p1) <= 1e-5)
    ):
        return None

    left_log, left_end, flat_l = _integrate_dyadic_outward_v3(
        oracle,
        k_peak,
        l_peak,
        direction=-1,
        bound=lb,
        eps=eps,
        stop_on_valley=True,
        stop_on_flat=True,
        flat_tol=1e-4,
    )
    right_log, right_end, flat_r = _integrate_dyadic_outward_v3(
        oracle,
        k_peak,
        l_peak,
        direction=+1,
        bound=rb,
        eps=eps,
        stop_on_valley=True,
        stop_on_flat=True,
        flat_tol=1e-4,
    )
    if left_end == k_peak and right_end == k_peak:
        return None

    known[left_end] = oracle.eval_log_term(left_end)
    known[right_end] = oracle.eval_log_term(right_end)

    total_log = _log_sum_exp_list([l_peak, left_log, right_log])
    reg = RefinedRegion(
        left=left_end,
        right=right_end,
        peak_k=k_peak,
        log_peak=l_peak,
        log_mass=total_log,
        hit_flat=(flat_l or flat_r),
    )
    regions.append(reg)
    regions.sort(key=lambda r: r.left)
    return reg


class _PiecewiseLogLinearBaseline:
    """Zero-query deterministic control-variate baseline over residual intervals,
    built strictly from Phase-A/B already-queried points.
    """

    def __init__(
        self,
        resid_ivs: List[Tuple[int, int]],
        known: Dict[int, float],
    ) -> None:
        self.resid_ivs = resid_ivs
        self.iv_knots_x: List[List[int]] = []
        self.iv_knots_l: List[List[float]] = []

        all_known_x = sorted(known.keys())
        all_known_l = [known[k] for k in all_known_x]

        def interp_global(k: int) -> float:
            if not all_known_x:
                return -math.inf
            pos = bisect_right(all_known_x, k)
            if pos == 0:
                return all_known_l[0]
            if pos >= len(all_known_x):
                return all_known_l[-1]
            x0, x1 = all_known_x[pos - 1], all_known_x[pos]
            l0, l1 = all_known_l[pos - 1], all_known_l[pos]
            if x1 == x0:
                return l0
            return l0 + ((k - x0) / float(x1 - x0)) * (l1 - l0)

        seg_logs: List[float] = []
        for a, b in resid_ivs:
            # Extract known points inside [a, b]
            lo_idx = bisect_right(all_known_x, a - 1)
            hi_idx = bisect_right(all_known_x, b)
            xs = list(all_known_x[lo_idx:hi_idx])
            ls = list(all_known_l[lo_idx:hi_idx])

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
                for i in range(n_seg):
                    seg_logs.append(
                        _log_linear_discrete_sum(
                            xs[i],
                            xs[i + 1],
                            ls[i],
                            ls[i + 1],
                            include_right=(i == n_seg - 1),
                        )
                    )

        self.log_total_base = _log_sum_exp_list(seg_logs)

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
        if x1 == x0:
            return l0
        return l0 + ((k - x0) / float(x1 - x0)) * (l1 - l0)


def _intersect_intervals(
    ivs: List[Tuple[int, int]], w_lo: int, w_hi: int
) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    for a, b in ivs:
        lo = max(a, w_lo)
        hi = min(b, w_hi)
        if lo <= hi:
            out.append((lo, hi))
    return out


def estimate_adaptive_v3(
    oracle: OuterDerivativeOracle,
    eps: float = 0.05,
    C: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
    num_mom_blocks: int = 5,
    return_info: bool = False,
) -> Union[float, Tuple[float, dict]]:
    """v3 Adaptive Multi-Peak MoM Estimator with Unknown-C Regime Switching.

    - If C is None: runs detect_regime_and_C (15 queries) to auto-select
      subcritical deterministic O(log L) fast path vs supercritical randomized path.
    - If C <= 9: directly uses deterministic O(log L) fast path.
    - If supercritical:
      Phase 1: Stratified probing concentrated on analytical supercritical window [w_lo, w_hi]
               + clean peak filtering (no concave-shoulder false positives) + quadratic dyadic refinement.
      Phase 2: Remaining-mass upper bound + gap-aware randomized re-probing on Omega_sup_resid
               to guarantee capturing 2-5 hidden spikes without wasting queries in dead tails.
      Phase 3: Unbiased Control-Variate Median-of-Means on Omega_resid (with spike promotion).
    """
    if rng is None:
        rng = np.random.default_rng()
    n = oracle.n
    L = oracle.L
    eps_eff = max(1e-4, min(0.5, float(eps)))

    if L <= 64:
        vals = [oracle.eval_log_term(k) for k in range(L + 1)]
        est = _log_sum_exp_list(vals)
        info = {"regime": "exact_small", "estimated_C": C, "n_regions": 0}
        return (est, info) if return_info else est

    known: Dict[int, float] = {}
    detected_info: Optional[RegimeDetectionResult] = None

    if C is None:
        detected_info = detect_regime_and_C(oracle, rng=rng)
        known.update(detected_info.probe_points)
        if detected_info.regime == "subcritical":
            est = estimate_deterministic_v3(
                oracle, eps=eps_eff, bracket=detected_info.best_bracket
            )
            info = {
                "regime": "subcritical",
                "estimated_C": detected_info.estimated_C,
                "max_observed_kappa": detected_info.max_observed_kappa,
                "n_regions": 1,
                "stage2_probes": 0,
            }
            return (est, info) if return_info else est
        C_eff = detected_info.estimated_C
    else:
        C_eff = float(C)
        if C_eff <= 9.0:
            est = estimate_deterministic_v3(oracle, eps=eps_eff)
            info = {
                "regime": "subcritical",
                "estimated_C": C_eff,
                "n_regions": 1,
                "stage2_probes": 0,
            }
            return (est, info) if return_info else est

    # -------------------------------------------------------------------------
    # Phase 1: Analytical Supercritical-Window Stratified Probing
    # -------------------------------------------------------------------------
    w_lo, w_hi = supercritical_window_bounds(n, C_eff, margin=1.0)
    L_sup = max(1, w_hi - w_lo + 1)

    sqrt_scale = math.sqrt(float(L) / max(1.0, math.log(float(L))))
    c_factor = math.sqrt(max(1.0, C_eff - 9.0) / 7.0)
    eps_factor = (0.05 / eps_eff) ** 0.25
    win_frac = L_sup / float(L + 1)
    M1 = int(math.ceil(1.38 * c_factor * win_frac * sqrt_scale * eps_factor))
    M1 = max(20, min(M1, L_sup))

    # Add 2 coarse wing probes on each side if wings exist (catches wing mass / bimodal)
    edges = np.linspace(w_lo, w_hi + 1, M1 + 1, dtype=np.int64)
    probe_xs: List[int] = []
    for j in range(M1):
        lo_j, hi_j = int(edges[j]), int(edges[j + 1])
        if hi_j <= lo_j:
            continue
        xj = int(rng.integers(lo_j, hi_j))
        probe_xs.append(xj)
    if w_lo > 20:
        probe_xs.append(int(rng.integers(0, w_lo // 2)))
        probe_xs.append(int(rng.integers(w_lo // 2, w_lo)))
    if w_hi < L - 20:
        mid_r = (w_hi + 1 + L) // 2
        probe_xs.append(int(rng.integers(w_hi + 1, mid_r)))
        probe_xs.append(int(rng.integers(mid_r, L + 1)))

    for xj in probe_xs:
        if xj not in known:
            known[xj] = oracle.eval_log_term(xj)

    # Sort all known points for clean peak detection
    xs = sorted(known.keys())
    ls = [known[x] for x in xs]
    n_p = len(xs)
    l_max = max(ls)
    sup_ls = [known[x] for x in xs if w_lo <= x <= w_hi]
    bg_ref = float(np.median(sup_ls)) if sup_ls else float(np.median(ls))
    sig_floor = l_max - math.log(float(L) / eps_eff) - 4.0

    # Clean candidate selection (NO concave-shoulder false positives)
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
            and (
                (j > 0 and lj > ls[j - 1] + 1e-4)
                or (j < n_p - 1 and lj > ls[j + 1] + 1e-4)
            )
        )
        if strict_local_max or rise_above_bg:
            candidates.append((lj, xs[j]))

    best_idx = int(np.argmax(ls))
    if ls[best_idx] > bg_ref + 1e-3 or not candidates:
        candidates.append((ls[best_idx], xs[best_idx]))
    candidates.sort(key=lambda pair: pair[0], reverse=True)

    stratum_w = max(1, L_sup // max(1, M1))
    regions: List[RefinedRegion] = []
    max_peaks = max(10, int(math.ceil(2.5 * math.log(float(L)))))
    for _, x_hit in candidates:
        if len(regions) >= max_peaks:
            break
        _refine_peak_from_hit_v3(
            oracle,
            x_hit,
            regions,
            known,
            init_step=max(2, min(32, stratum_w // 3)),
            eps=eps_eff,
        )

    # -------------------------------------------------------------------------
    # Phase 2: Remaining-Mass Upper Bound + Gap-Aware Multi-Peak Resampling
    # -------------------------------------------------------------------------
    stage2_probes = 0
    resid_ivs = _residual_intervals(L, regions)
    baseline_pre = _PiecewiseLogLinearBaseline(resid_ivs, known)
    log_M_R = _log_sum_exp_list([r.log_mass for r in regions])
    log_M_bg = baseline_pre.log_total_base

    # Remaining-mass upper bound: skip Stage 2 if residual background is negligible
    # compared to captured peaks (e.g. non-flat deep-valley bimodal).
    need_stage2 = (
        (not regions)
        or (log_M_bg > log_M_R + math.log(0.02 * eps_eff))
        or any(r.hit_flat for r in regions)
    )

    if need_stage2 and resid_ivs:
        # Estimate target minimum width W_target of an undiscovered significant spike
        log_M_est = _log_sum_exp_pair(log_M_R, log_M_bg)
        # Re-compute residual background level inside supercritical window
        sup_res_ivs = _intersect_intervals(resid_ivs, w_lo, w_hi)
        res_sup_ls = [
            known[x]
            for a, b in sup_res_ivs
            for x in known
            if a <= x <= b
        ]
        l_bg_est = float(np.median(res_sup_ls)) if res_sup_ls else bg_ref

        # Minimum height for a spike carrying >= max(0.06 M_est, 0.08 M_bg)
        log_min_extra = max(
            log_M_est + math.log(0.06),
            log_M_bg + math.log(0.08),
        )
        H_min = max(2.2, log_min_extra - l_bg_est - math.log(max(40.0, 0.015 * L)))
        C_bg_est = min(C_eff - 1.5, 9.0 + 0.25 * (C_eff - 9.0))
        curv_budget = max(1.0, C_eff - C_bg_est)
        # Width W = 2*R with R = sqrt(4 * H * (n - k) / curv_budget) at typical n - k ~ 1.5 L
        W_th = 2.0 * math.sqrt(4.0 * H_min * (1.45 * L) / curv_budget)

        # If compact flat-floored spikes were observed, adaptively tighten using their width
        compact_widths = [r.right - r.left for r in regions if r.hit_flat and (r.right - r.left) >= 16]
        if compact_widths:
            W_target = min(W_th, 0.92 * float(min(compact_widths)))
        else:
            W_target = W_th

        gap_max = max(16, int(0.82 * W_target))
        active_floor = l_bg_est - 2.5

        for _s2_pass in range(2):
            resid_ivs = _residual_intervals(L, regions)
            sup_res_ivs = _intersect_intervals(resid_ivs, w_lo, w_hi)
            if not sup_res_ivs:
                break

            new_hits: List[Tuple[float, int]] = []
            any_split = False
            for a, b in sup_res_ivs:
                pts_in = sorted([x for x in known if a <= x <= b])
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
                    # Skip dead outer tails far below active background
                    if max(lu_g, lv_g) < active_floor:
                        continue
                    any_split = True
                    margin_g = max(1, int(0.28 * gap))
                    lo_p = u_g + margin_g
                    hi_p = max(lo_p + 1, v_g - margin_g + 1)
                    x_new = int(rng.integers(lo_p, hi_p))
                    l_new = oracle.eval_log_term(x_new)
                    known[x_new] = l_new
                    stage2_probes += 1
                    if l_new > max(lu_g, lv_g) + 0.06 and l_new > sig_floor:
                        new_hits.append((l_new, x_new))

            if new_hits:
                new_hits.sort(key=lambda pair: pair[0], reverse=True)
                for _, x_hit in new_hits:
                    if len(regions) >= max_peaks:
                        break
                    _refine_peak_from_hit_v3(
                        oracle,
                        x_hit,
                        regions,
                        known,
                        init_step=max(2, min(24, gap_max // 4)),
                        eps=eps_eff,
                    )
            if not any_split:
                break

    # -------------------------------------------------------------------------
    # Phase 3: Unbiased Control-Variate Median-of-Means on Omega_resid
    # -------------------------------------------------------------------------
    B = max(3, int(num_mom_blocks) | 1)
    m_res_base = max(4, int(math.ceil(0.85 / math.sqrt(eps_eff))))

    for _pass in range(3):
        resid_ivs = _residual_intervals(L, regions)
        if not resid_ivs:
            est = _log_sum_exp_list([r.log_mass for r in regions])
            info = {
                "regime": "supercritical",
                "estimated_C": C_eff,
                "n_regions": len(regions),
                "stage2_probes": stage2_probes,
            }
            return (est, info) if return_info else est

        lens = [b - a + 1 for a, b in resid_ivs]
        N_resid = sum(lens)
        cum_lens: List[int] = []
        acc = 0
        for ln in lens:
            acc += ln
            cum_lens.append(acc)

        if N_resid <= m_res_base * 2:
            exact_vals = [
                oracle.eval_log_term(k)
                for a, b in resid_ivs
                for k in range(a, b + 1)
            ]
            resid_log = _log_sum_exp_list(exact_vals)
            est = _log_sum_exp_list([r.log_mass for r in regions] + [resid_log])
            info = {
                "regime": "supercritical",
                "estimated_C": C_eff,
                "n_regions": len(regions),
                "stage2_probes": stage2_probes,
            }
            return (est, info) if return_info else est

        baseline = _PiecewiseLogLinearBaseline(resid_ivs, known)
        log_M_R = _log_sum_exp_list([r.log_mass for r in regions])

        # Lightweight verification when residual baseline is negligible
        if regions and baseline.log_total_base < log_M_R + math.log(0.01 * eps_eff):
            m_res = min(3, N_resid)
        else:
            m_res = min(m_res_base, N_resid)

        block_edges = np.linspace(0, N_resid, m_res + 1, dtype=np.int64)
        l_global_max = max(l_max, max((r.log_peak for r in regions), default=-math.inf))

        promoted = False
        block_log_ests: List[float] = []
        best_out_k = -1
        best_out_l = -math.inf

        # Map residual global index -> (iv_idx, k)
        block_records: List[List[Tuple[int, int, float, float, float]]] = []
        for _b in range(B):
            rec_b: List[Tuple[int, int, float, float, float]] = []
            for j in range(m_res):
                lo_j, hi_j = int(block_edges[j]), int(block_edges[j + 1])
                w_j = float(hi_j - lo_j)
                if w_j <= 0:
                    continue
                idx_j = int(rng.integers(lo_j, hi_j))
                # Find interval index
                lo_i, hi_i = 0, len(resid_ivs) - 1
                while lo_i < hi_i:
                    mid_i = (lo_i + hi_i) // 2
                    if cum_lens[mid_i] <= idx_j:
                        lo_i = mid_i + 1
                    else:
                        hi_i = mid_i
                prev = cum_lens[lo_i - 1] if lo_i > 0 else 0
                k_j = resid_ivs[lo_i][0] + (idx_j - prev)
                l_j = oracle.eval_log_term(k_j)
                l_base_j = baseline.eval_log_base(lo_i, k_j)
                rec_b.append((lo_i, k_j, l_j, l_base_j, w_j))
                if (
                    _pass < 2
                    and l_j > l_base_j + 0.35
                    and l_j > l_global_max - math.log(float(L) / eps_eff) - 3.0
                    and l_j > best_out_l
                ):
                    best_out_l = l_j
                    best_out_k = k_j
            block_records.append(rec_b)

        if best_out_k >= 0 and not _merge_and_check_inside(regions, best_out_k):
            known[best_out_k] = best_out_l
            reg_new = _refine_peak_from_hit_v3(
                oracle,
                best_out_k,
                regions,
                known,
                init_step=max(2, min(24, N_resid // (4 * m_res))),
                eps=eps_eff,
            )
            if reg_new is not None:
                promoted = True

        if promoted:
            continue

        # Compute unbiased control-variate estimate per block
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
            if val <= 0.0:
                block_log_ests.append(-math.inf)
            else:
                block_log_ests.append(l_shift + math.log(val))

        resid_log_mom = float(np.median(np.array(block_log_ests, dtype=np.float64)))
        est = _log_sum_exp_list([r.log_mass for r in regions] + [resid_log_mom])
        info = {
            "regime": "supercritical",
            "estimated_C": C_eff,
            "n_regions": len(regions),
            "stage2_probes": stage2_probes,
        }
        return (est, info) if return_info else est

    est = _log_sum_exp_list([r.log_mass for r in regions])
    info = {
        "regime": "supercritical",
        "estimated_C": C_eff,
        "n_regions": len(regions),
        "stage2_probes": stage2_probes,
    }
    return (est, info) if return_info else est


# =============================================================================
# 6. Curvature-Legal Benchmark Instance Builders (Single, Bimodal, 3/5-Peak)
# =============================================================================

def compact_bump_pw_quad(k: np.ndarray, k0: float, R: float) -> np.ndarray:
    """Strictly compactly supported C^1 piecewise-quadratic bump on (k0 - R, k0 + R)."""
    u = np.abs(k - k0) / float(R)
    out = np.zeros_like(u, dtype=np.float64)
    m1 = u <= 0.5
    m2 = (u > 0.5) & (u < 1.0)
    out[m1] = 1.0 - 2.0 * u[m1] ** 2
    out[m2] = 2.0 * (1.0 - u[m2]) ** 2
    return out


def build_subcritical_instance(n: int, C: float = 4.0) -> Tuple[OuterDerivativeOracle, dict]:
    """Build a strictly log-concave (C < 9) or critical (C = 9) instance."""
    L = n // 2
    lm = log_matching_count_array(n)
    ks_mid = np.arange(1, L, dtype=np.float64)
    C_use = C - 1e-4
    d2_G = C_use / (n - ks_mid)
    d1 = np.zeros(L, dtype=np.float64)
    d1[1:] = np.cumsum(d2_G)
    log_G = np.zeros(L + 1, dtype=np.float64)
    log_G[1:] = np.cumsum(d1)
    k_center = L // 2
    log_T_raw = lm + log_G
    slope = log_T_raw[k_center + 1] - log_T_raw[k_center]
    ks_all = np.arange(L + 1, dtype=np.float64)
    log_G = log_G - slope * (ks_all - k_center) - log_T_raw[k_center]
    oracle = OuterDerivativeOracle(n, log_G, C=C, verify_curvature=True)
    meta = {
        "type": "subcritical" if C < 9.0 else "critical",
        "n": n,
        "L": L,
        "C": C,
        "max_curvature": oracle.max_curvature,
        "k_peak": int(np.argmax(oracle.true_log_terms())),
    }
    return oracle, meta


def build_flat_background(
    n: int, C: float, C_bg: Optional[float] = None
) -> Tuple[np.ndarray, np.ndarray, int, int]:
    """Build a flat-top supercritical background log_G_bg with curvature <= C_bg < C."""
    if C <= 9.0:
        raise ValueError(f"Supercritical flat background requires C > 9, got {C}")
    if C_bg is None:
        C_bg = min(C - 1.5, 9.0 + 0.25 * (C - 9.0))
    L = n // 2
    lm = log_matching_count_array(n)
    d2_lm = lm[2:] - 2.0 * lm[1:-1] + lm[:-2]
    ks = np.arange(1, L, dtype=np.float64)
    d2_bg = np.minimum(-d2_lm, C_bg / (n - ks))
    d1 = np.zeros(L, dtype=np.float64)
    d1[1:] = np.cumsum(d2_bg)
    log_G = np.zeros(L + 1, dtype=np.float64)
    log_G[1:] = np.cumsum(d1)

    flat_mask = (-d2_lm * (n - ks)) <= C_bg
    flat_idx = np.where(flat_mask)[0] + 1
    k_ref = int(flat_idx[len(flat_idx) // 2])
    log_T_raw = lm + log_G
    slope = log_T_raw[k_ref + 1] - log_T_raw[k_ref]
    ks_all = np.arange(L + 1, dtype=np.float64)
    log_G = log_G - slope * (ks_all - k_ref) - log_T_raw[k_ref]
    return lm, log_G, int(flat_idx[0]), int(flat_idx[-1])


def find_largest_deterministic_gap_center(
    n: int,
    C: float,
    eps: float = 0.05,
    C_bg: Optional[float] = None,
) -> Tuple[int, int]:
    """Run estimate_deterministic on pure flat background and return (gap_center, gap_width)."""
    lm, log_G_bg, f0, f1 = build_flat_background(n, C, C_bg=C_bg)
    bg_oracle = OuterDerivativeOracle(n, log_G_bg, C=C, verify_curvature=True)
    _ = estimate_deterministic(bg_oracle, eps=eps)
    pts = [p for p in bg_oracle.queried_points if f0 <= p <= f1]
    pts = sorted(set([f0] + pts + [f1]))
    best_gap = -1
    best_center = (f0 + f1) // 2
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a > best_gap:
            best_gap = b - a
            best_center = (a + b) // 2
    return best_center, best_gap


def find_k_largest_deterministic_gaps(
    n: int,
    C: float,
    K: int,
    eps: float = 0.05,
    min_sep: int = 240,
    C_bg: Optional[float] = None,
) -> List[int]:
    """Find K well-separated centers inside deterministic query gaps on pure flat background."""
    lm, log_G_bg, f0, f1 = build_flat_background(n, C, C_bg=C_bg)
    bg_oracle = OuterDerivativeOracle(n, log_G_bg, C=C, verify_curvature=True)
    _ = estimate_deterministic(bg_oracle, eps=eps)
    pts = sorted(set([f0] + [p for p in bg_oracle.queried_points if f0 <= p <= f1] + [f1]))
    gaps = sorted(
        [(b - a, (a + b) // 2, a, b) for a, b in zip(pts[:-1], pts[1:])],
        reverse=True,
    )
    chosen: List[int] = []
    # First pick centers of distinct large gaps
    for w, c, a, b in gaps:
        if w < min_sep:
            continue
        if all(abs(c - x) >= min_sep for x in chosen):
            chosen.append(c)
        if len(chosen) == K:
            return sorted(chosen)

    # If fewer than K distinct large gaps exist, place multiple well-separated centers inside the largest gaps
    chosen = []
    for w, c, a, b in gaps:
        slots = int(w // min_sep)
        if slots <= 0:
            continue
        for s in range(slots):
            pos = int(round(a + (s + 0.5) * w / float(slots)))
            if all(abs(pos - x) >= min_sep for x in chosen):
                chosen.append(pos)
            if len(chosen) == K:
                return sorted(chosen)

    # Fallback: evenly spaced inside flat window
    margin = max(min_sep // 2, int(0.08 * (f1 - f0)))
    return [int(round(v)) for v in np.linspace(f0 + margin, f1 - margin, K)]


def build_supercritical_spike_instance(
    n: int,
    C: float,
    target_mass_frac: float = 0.5,
    k0: Optional[int] = None,
    C_bg: Optional[float] = None,
) -> Tuple[OuterDerivativeOracle, dict]:
    """Build a compactly supported (zero tail leakage) supercritical hidden-spike instance."""
    L = n // 2
    lm, log_G_bg, f0, f1 = build_flat_background(n, C, C_bg=C_bg)
    log_T_bg = lm + log_G_bg
    M_bg = float(np.sum(np.exp(log_T_bg)))
    if k0 is None:
        k0 = (f0 + f1) // 2
    k0 = int(k0)
    ks = np.arange(L + 1, dtype=np.float64)
    target_extra = (target_mass_frac / (1.0 - target_mass_frac)) * M_bg

    def solve_H(R: int) -> float:
        b = compact_bump_pw_quad(ks, float(k0), float(R))
        idx = np.where(b > 0.0)[0]
        base = log_T_bg[idx]
        bv = b[idx]
        lo, hi = 0.0, 50.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            extra = float(np.sum(np.exp(base) * np.expm1(mid * bv)))
            if extra < target_extra:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    max_R = min(k0 - 1, L - k0 - 1)
    lo_R, hi_R = 4, max_R
    best = None
    while lo_R <= hi_R:
        mid_R = (lo_R + hi_R) // 2
        H = solve_H(mid_R)
        log_G = log_G_bg + H * compact_bump_pw_quad(ks, float(k0), float(mid_R))
        curv = max_scaled_curvature(n, log_G)
        if curv <= C - 1e-6:
            best = (mid_R, H, curv, log_G)
            hi_R = mid_R - 1
        else:
            lo_R = mid_R + 1

    if best is None:
        raise RuntimeError(
            f"Cannot plant legal spike at k0={k0} for n={n}, C={C}, frac={target_mass_frac}"
        )
    R, H, curv, log_G = best
    oracle = OuterDerivativeOracle(n, log_G, C=C, verify_curvature=True)
    log_T = oracle.true_log_terms()
    m_max = float(np.max(log_T))
    M_tot = math.exp(m_max) * float(np.sum(np.exp(log_T - m_max)))
    actual_frac = (M_tot - M_bg) / M_tot

    outside = (ks <= k0 - R) | (ks >= k0 + R)
    max_leak = float(np.max(np.abs(log_G[outside] - log_G_bg[outside])))
    assert max_leak == 0.0, f"Tail leakage detected: {max_leak}"

    meta = {
        "type": "supercritical_spike",
        "n": n,
        "L": L,
        "C": C,
        "k0": k0,
        "R": R,
        "W": 2 * R,
        "H": H,
        "target_mass_frac": target_mass_frac,
        "actual_mass_frac": actual_frac,
        "max_curvature": curv,
        "max_tail_leakage": max_leak,
        "flat_window": [f0, f1],
    }
    return oracle, meta


def build_multipeak_spike_instance(
    n: int,
    C: float,
    peak_mass_fracs: Sequence[float],
    k0s: Optional[Sequence[int]] = None,
    C_bg: Optional[float] = None,
) -> Tuple[OuterDerivativeOracle, dict]:
    """Build a strictly disjoint, compactly supported (zero float64 tail leakage),
    curvature-legal multi-peak hidden spike instance (K = 2, 3, 5, ...).
    """
    K = len(peak_mass_fracs)
    tot_p = float(sum(peak_mass_fracs))
    if K < 1 or not (0.0 < tot_p < 0.98):
        raise ValueError(f"Invalid peak_mass_fracs={peak_mass_fracs} (sum={tot_p})")

    L = n // 2
    lm, log_G_bg, f0, f1 = build_flat_background(n, C, C_bg=C_bg)
    log_T_bg = lm + log_G_bg
    M_bg = float(np.sum(np.exp(log_T_bg)))
    M_tot_target = M_bg / (1.0 - tot_p)
    ks = np.arange(L + 1, dtype=np.float64)

    if k0s is None:
        min_sep = max(180, min(380, int(0.42 * (f1 - f0) / max(1, K))))
        k0_list = find_k_largest_deterministic_gaps(
            n, C, K=K, eps=0.05, min_sep=min_sep, C_bg=C_bg
        )
    else:
        k0_list = sorted(int(x) for x in k0s)
        if len(k0_list) != K:
            raise ValueError(f"Expected {K} centers, got {len(k0_list)}")

    log_G = log_G_bg.copy()
    peaks_meta: List[dict] = []
    outside_mask = np.ones(L + 1, dtype=bool)

    for i, (p_i, k0) in enumerate(zip(peak_mass_fracs, k0_list)):
        target_extra = float(p_i) * M_tot_target

        def solve_H(R: int) -> float:
            b = compact_bump_pw_quad(ks, float(k0), float(R))
            idx = np.where(b > 0.0)[0]
            base = log_T_bg[idx]
            bv = b[idx]
            lo, hi = 0.0, 50.0
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                extra = float(np.sum(np.exp(base) * np.expm1(mid * bv)))
                if extra < target_extra:
                    lo = mid
                else:
                    hi = mid
            return 0.5 * (lo + hi)

        left_lim = (k0 - k0_list[i - 1]) // 2 - 2 if i > 0 else k0 - 1
        right_lim = (k0_list[i + 1] - k0) // 2 - 2 if i < K - 1 else L - k0 - 1
        max_R = min(left_lim, right_lim)
        if max_R < 4:
            raise RuntimeError(
                f"Insufficient spacing for peak {i} at k0={k0} (max_R={max_R})"
            )

        lo_R, hi_R = 4, max_R
        best = None
        while lo_R <= hi_R:
            mid_R = (lo_R + hi_R) // 2
            H = solve_H(mid_R)
            cand_G = log_G_bg + H * compact_bump_pw_quad(ks, float(k0), float(mid_R))
            curv = max_scaled_curvature(n, cand_G)
            if curv <= C - 1e-6:
                best = (mid_R, H, curv)
                hi_R = mid_R - 1
            else:
                lo_R = mid_R + 1

        if best is None:
            raise RuntimeError(
                f"Cannot plant legal peak {i} at k0={k0} for n={n}, C={C}, p_i={p_i}"
            )
        R, H, _ = best
        bump = compact_bump_pw_quad(ks, float(k0), float(R))
        log_G = log_G + H * bump
        outside_mask &= (ks <= k0 - R) | (ks >= k0 + R)
        peaks_meta.append(
            {
                "k0": k0,
                "R": R,
                "W": 2 * R,
                "H": H,
                "target_frac": float(p_i),
            }
        )

    # Hard assertion: pairwise disjoint supports
    for i in range(K - 1):
        assert peaks_meta[i]["k0"] + peaks_meta[i]["R"] < peaks_meta[i + 1]["k0"] - peaks_meta[i + 1]["R"], (
            "Multi-peak supports overlap!"
        )

    oracle = OuterDerivativeOracle(n, log_G, C=C, verify_curvature=True)
    max_leak = float(np.max(np.abs(log_G[outside_mask] - log_G_bg[outside_mask])))
    assert max_leak == 0.0, f"Multi-peak tail leakage detected: {max_leak}"

    log_T = oracle.true_log_terms()
    m_max = float(np.max(log_T))
    M_tot = math.exp(m_max) * float(np.sum(np.exp(log_T - m_max)))
    actual_total_spike_frac = (M_tot - M_bg) / M_tot

    meta = {
        "type": f"multipeak_{K}",
        "K": K,
        "n": n,
        "L": L,
        "C": C,
        "peaks": peaks_meta,
        "min_W": min(p["W"] for p in peaks_meta),
        "max_W": max(p["W"] for p in peaks_meta),
        "target_total_spike_frac": tot_p,
        "actual_total_spike_frac": actual_total_spike_frac,
        "max_curvature": oracle.max_curvature,
        "max_tail_leakage": max_leak,
        "flat_window": [f0, f1],
    }
    return oracle, meta


def build_nonflat_bimodal_instance(
    n: int,
    C: float = 36.0,
    left_mass_frac: float = 0.50,
    valley_half_amp: float = 11.0,
) -> Tuple[OuterDerivativeOracle, dict]:
    """Build a non-flat-bottom, strictly curvature-legal bimodal instance."""
    if C <= 9.0:
        raise ValueError(f"Bimodal curvature-legal instance requires C > 9, got {C}")
    L = n // 2
    lm = log_matching_count_array(n)
    k_c = L // 2
    A = float(valley_half_amp)
    min_d = int(math.ceil(math.pi * math.sqrt((n - k_c) * A / max(0.5, 0.55 * (C - 9.0)))))
    d = max(int(round(0.20 * L)), min_d)
    d = min(d, int(round(0.32 * L)))

    ks = np.arange(L + 1, dtype=np.float64)
    ks_mid = np.arange(1, L, dtype=np.float64)
    dist = np.abs(ks - k_c)
    log_T0 = np.where(
        dist <= d,
        -A * np.cos(math.pi * (ks - k_c) / float(d)),
        A - 0.5 * A * ((math.pi / float(d)) ** 2) * ((dist - d) ** 2),
    )
    log_G0 = log_T0 - lm
    d2_G_raw = log_G0[2:] - 2.0 * log_G0[1:-1] + log_G0[:-2]
    d2_G = np.minimum(d2_G_raw, (C - 1e-4) / (n - ks_mid))

    d1 = np.zeros(L, dtype=np.float64)
    d1[1:] = np.cumsum(d2_G)
    log_G_base = np.zeros(L + 1, dtype=np.float64)
    log_G_base[1:] = np.cumsum(d1)
    lt_raw = lm + log_G_base
    slope_diff = (lt_raw[k_c + 1] - lt_raw[k_c]) - (log_T0[k_c + 1] - log_T0[k_c])
    log_G_base = log_G_base - slope_diff * (ks - k_c) - (lt_raw[k_c] - log_T0[k_c])
    log_T_base = lm + log_G_base

    def left_frac(beta: float) -> float:
        lt = log_T_base + beta * (ks - k_c)
        m = float(np.max(lt))
        w = np.exp(lt - m)
        return float(np.sum(w[: k_c + 1]) / np.sum(w))

    lo_b, hi_b = -0.05, 0.05
    while left_frac(lo_b) < left_mass_frac:
        lo_b *= 2.0
    while left_frac(hi_b) > left_mass_frac:
        hi_b *= 2.0
    for _ in range(60):
        mid_b = 0.5 * (lo_b + hi_b)
        if left_frac(mid_b) > left_mass_frac:
            lo_b = mid_b
        else:
            hi_b = mid_b
    beta = 0.5 * (lo_b + hi_b)
    log_G = log_G_base + beta * (ks - k_c)

    oracle = OuterDerivativeOracle(n, log_G, C=C, verify_curvature=True)
    lt = oracle.true_log_terms()
    k1 = int(np.argmax(lt[:k_c]))
    k2 = k_c + int(np.argmax(lt[k_c:]))
    k_val = k1 + int(np.argmin(lt[k1 : k2 + 1]))
    valley_depth = float(min(lt[k1], lt[k2]) - lt[k_val])
    valley_d2_min = float(np.min(np.abs(np.diff(lt[k1 + 20 : k2 - 20], n=2))))

    meta = {
        "type": "nonflat_bimodal",
        "n": n,
        "L": L,
        "C": C,
        "k1": k1,
        "k2": k2,
        "k_valley": k_val,
        "d": d,
        "target_left_frac": left_mass_frac,
        "actual_left_frac": left_frac(beta),
        "valley_depth_log": valley_depth,
        "valley_min_abs_d2": valley_d2_min,
        "max_curvature": oracle.max_curvature,
    }
    return oracle, meta
