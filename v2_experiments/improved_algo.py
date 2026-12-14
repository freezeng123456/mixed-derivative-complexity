"""
Mixed-Derivative Complexity (v2):
- Genuine OuterDerivativeOracle with log_matching_count(n, k) and automated curvature assertion
  max_k (n - k) * Delta^2 log G_{n-k} <= C.
- Compactly supported (zero float64 tail leakage) supercritical hidden spikes (50% and 80% mass)
  and non-flat-bottom curvature-legal bimodal instances (50/50 and 18/82).
- Fixed deterministic estimator (no duplicated left-branch loop, eps-controlled adaptive
  log-linear dyadic quadrature).
- Rewritten randomized supercritical estimator (stratified probing + hit-triggered local
  dyadic refinement + overlap subtraction + Median-of-Means residual estimation).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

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
# 2. Exact Discrete Log-Linear Panel Quadrature & Adaptive Dyadic Integrator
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
    """Adaptively integrate discrete sum_{k=u}^{v-1} T_k via midpoint subdivision."""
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

    # Panel log-curvature tolerance controlled by eps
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
# 3. Fixed Deterministic Estimator (v2)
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
    """Integrate outward from k_peak in `direction` (+1 or -1) up to `bound` (inclusive).

    Returns (log_sum_excluding_k_peak, furthest_included_index).
    Clean single loop with NO duplicated left-branch refinement.
    """
    L = oracle.L
    tail_cutoff = l_peak - math.log(max(2.0, float(L)) / max(1e-6, eps)) - 5.0
    panels: List[float] = []

    curr = k_peak
    l_curr = l_peak
    step = 1
    furthest = k_peak

    while curr != bound:
        nxt = curr + direction * step
        if direction > 0:
            nxt = min(nxt, bound)
        else:
            nxt = max(nxt, bound)

        l_nxt = oracle.eval_log_term(nxt)

        # Valley check (used for local peak refinement in supercritical mode)
        if stop_on_valley and l_nxt > l_curr + 1e-9:
            lo_v, hi_v = (curr, nxt) if direction > 0 else (nxt, curr)
            a_v, b_v = lo_v, hi_v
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

        # Flat-floor check (only when we have dropped to background level)
        if stop_on_flat and abs(l_nxt - l_curr) <= flat_tol:
            if bg_log_level is None or l_nxt <= bg_log_level + 0.15:
                mid = (curr + nxt) // 2
                l_mid = oracle.eval_log_term(mid) if (mid != curr and mid != nxt) else l_nxt
                if abs(l_mid - l_curr) <= flat_tol and abs(l_nxt - l_mid) <= flat_tol:
                    break

        # Integrate this panel excluding `curr`, including `nxt`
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


def estimate_deterministic(
    oracle: OuterDerivativeOracle,
    eps: float = 0.05,
) -> float:
    """Fixed deterministic unimodal estimator (v2).

    1. Discrete golden-section search for mode k* in O(log L) queries.
    2. Symmetric left and right outward dyadic integration with eps-controlled
       adaptive log-linear panels (eliminating the v1 left-branch duplicate loop
       and 2.57% fixed bias plateau).
    Returns estimated log(sum_{k=0}^L T_k).
    """
    L = oracle.L
    k_star, l_star = _discrete_golden_section_max(oracle, 0, L)
    left_log, _ = _integrate_dyadic_outward(
        oracle, k_star, l_star, direction=-1, bound=0, eps=eps
    )
    right_log, _ = _integrate_dyadic_outward(
        oracle, k_star, l_star, direction=+1, bound=L, eps=eps
    )
    return _log_sum_exp_list([l_star, left_log, right_log])


# =============================================================================
# 4. Rewritten Randomized Supercritical Estimator (v2)
# =============================================================================

@dataclass
class RefinedRegion:
    left: int       # inclusive
    right: int      # inclusive
    peak_k: int
    log_peak: float
    log_mass: float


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
    """Ascend to local peak from x_hit and run bounded outward dyadic integration."""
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
    """Rewritten randomized supercritical estimator (v2).

    Phase A: Stratified random probing with M_disc = Theta(sqrt(L / log L)) +
             hit-triggered O(log L) local peak ascent and eps-controlled dyadic
             quadrature (no fragile short-circuit).
    Phase B: Exact overlap subtraction of refined peak regions R +
             Median-of-Means stratified estimation on residual domain Omega_resid.
    Returns estimated log(sum_{k=0}^L T_k).
    """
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

    # Phase B: Overlap Subtraction + Median-of-Means Residual Estimation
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
# 5. Curvature-Legal Benchmark Instance Builders (Zero Tail Leakage)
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


def build_nonflat_bimodal_instance(
    n: int,
    C: float = 36.0,
    left_mass_frac: float = 0.50,
    valley_half_amp: float = 11.0,
) -> Tuple[OuterDerivativeOracle, dict]:
    """Build a non-flat-bottom, strictly curvature-legal bimodal instance.

    Uses a smooth cosine valley -A cos(pi(k - k_c)/d) between two peaks at k_c +/- d,
    capped in the far outer tails to enforce max_k (n-k) Delta^2 log G <= C - 1e-4,
    with linear tilt beta bisected to hit exact left/right mass split (50/50 or 18/82).
    Valley depth ~ 2*A (~22 log-units) with strictly non-zero curvature everywhere
    (NO flat floor).
    """
    if C <= 9.0:
        raise ValueError(f"Bimodal curvature-legal instance requires C > 9, got {C}")
    L = n // 2
    lm = log_matching_count_array(n)
    k_c = L // 2
    A = float(valley_half_amp)
    # Choose half-separation d inside supercritical window with comfortable curvature margin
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
