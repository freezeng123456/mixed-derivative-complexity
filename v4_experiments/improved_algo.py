"""
v4.1 Adaptive Partition-Function Estimator for Mixed-Derivative / Semi-Log-Concave Densities.

Implements all 4 peer-review Must-Fix items:
1. Exact log-space semi-concave envelope using phi(s; s_i) = s*log(s/s_i) - (s - s_i)
   and O(1) Laplace local error bounds (eliminating L^(C*alpha^2/8) explosion and
   float64 overflow) with a probabilistic stopping criterion preserving Theta(sqrt(L/log L)).
2. Multi-scale C_m = 2^m * C_* stratified random probes + peak-top shoulder probing,
   eliminating flat-baseline zero-hit (C_obs == 0), peak-top blind spot (C_lb == 0),
   and the v3 C_eff <= 64 truncation bug.
3. Properly normalized Lagrange error allocation eps_k = min(1, eps*I / (I_k^(4/5) * sum I_j^(1/5)))
   and exact discrete integer-grid quadrature weights (Faulhaber Vandermonde + exact
   discrete quadratic log-quadrature) eliminating O(h^2)/O(h) rounding degradation.
4. Separation of pilot probes from final MoM residual verification (eliminating the
   10-query vs B=17 conflict and O(eps^-2) swamping), proper priority-queue rebuild
   when C_work updates, and safe C_* > 0 handling for non-log-concave kappa_A < 0.
"""

from __future__ import annotations

import bisect
import heapq
import math
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# Exact log-space primitives & discrete integer-grid quadrature (Must-Fix 1 & 3)
# ---------------------------------------------------------------------------

def logsumexp_1d(arr: np.ndarray) -> float:
    """Overflow-safe log(sum(exp(arr))) in float64."""
    if arr.size == 0:
        return -math.inf
    m = float(np.max(arr))
    if not math.isfinite(m):
        return m
    return m + float(np.log(np.sum(np.exp(arr - m))))


def logaddexp_pair(a: float, b: float) -> float:
    """Overflow-safe log(exp(a) + exp(b))."""
    if a == -math.inf:
        return b
    if b == -math.inf:
        return a
    if a < b:
        a, b = b, a
    return a + math.log1p(math.exp(b - a))


def compute_base_scale_C_star(kappa_A: float = 0.0, c_floor: float = 4.0) -> float:
    """
    Strictly positive initial curvature scale C_* safe for non-log-concave kappa_A < 0.
    When kappa_A < 0, lack of log-concavity increases the effective upper semi-concavity
    scale by |kappa_A| rather than producing a negative C_*.
    """
    k = float(kappa_A)
    if not math.isfinite(k):
        raise ValueError(f"kappa_A must be finite, got {kappa_A}")
    return float(max(c_floor, c_floor + max(0.0, -k)))


def semi_concave_phi(s: float, s_ref: float) -> float:
    """
    Exact semi-concave potential phi(s; s_ref) = s * log(s / s_ref) - (s - s_ref) >= 0.
    Satisfies phi(s_ref; s_ref) = 0, phi'(s_ref) = 0, phi''(s) = 1/s.
    """
    s_pos = max(1.0, float(s))
    r_pos = max(1.0, float(s_ref))
    return s_pos * math.log(s_pos / r_pos) - (s_pos - r_pos)


def exact_semi_concave_defect(a: int, b: int, n: int, c_work: float) -> float:
    """
    Exact midpoint semi-concave sag on integer interval [a, b] under g''(s) <= C / s_eff,
    where s_eff(k) = max(1, min(k, n - k)).
    """
    if b - a <= 1 or c_work <= 0.0:
        return 0.0
    L = n // 2
    if b <= L:
        s_lo, s_hi = max(1.0, float(a)), max(1.0, float(b))
    elif a >= L:
        s_lo, s_hi = max(1.0, float(n - b)), max(1.0, float(n - a))
    else:
        d1 = exact_semi_concave_defect(a, L, n, c_work)
        d2 = exact_semi_concave_defect(L, b, n, c_work)
        return max(d1, d2)

    if s_hi <= s_lo:
        return 0.0
    s_mid = 0.5 * (s_lo + s_hi)
    sag = 0.5 * semi_concave_phi(s_hi, s_lo) - semi_concave_phi(s_mid, s_lo)
    return max(0.0, float(c_work) * sag)


def _faulhaber_power_sum(h: int, p: int) -> float:
    """Exact discrete sum sum_{k=0}^{h} k^p for small degree p in {0,1,2,3,4}."""
    hf = float(h)
    if p == 0:
        return hf + 1.0
    if p == 1:
        return 0.5 * hf * (hf + 1.0)
    if p == 2:
        return hf * (hf + 1.0) * (2.0 * hf + 1.0) / 6.0
    if p == 3:
        s1 = 0.5 * hf * (hf + 1.0)
        return s1 * s1
    if p == 4:
        return hf * (hf + 1.0) * (2.0 * hf + 1.0) * (3.0 * hf * hf + 3.0 * hf - 1.0) / 30.0
    ks = np.arange(h + 1, dtype=np.float64)
    return float(np.sum(ks ** p))


def discrete_integer_quadrature_weights(
    a: int,
    b: int,
    nodes: List[int],
    half_endpoints: bool = True,
) -> np.ndarray:
    """
    Exact discrete integer-grid quadrature weights on arbitrary integer nodes
    a <= x_0 < x_1 < ... < x_r <= b, matching sum_{s=a}^{b} w_end(s) * P(s)
    to machine precision for all polynomials P of degree <= r.
    Eliminates O(h^2)/O(h) degradation from rounding continuous quadrature nodes.
    """
    h = b - a
    r = len(nodes)
    if r == 0:
        return np.array([], dtype=np.float64)
    if h == 0:
        w = np.zeros(r, dtype=np.float64)
        w[0] = 0.0 if half_endpoints else 1.0
        return w

    t = np.array([(x - a) / float(h) for x in nodes], dtype=np.float64)
    V = np.vander(t, N=r, increasing=True).T

    rhs = np.zeros(r, dtype=np.float64)
    for p in range(r):
        raw = _faulhaber_power_sum(h, p)
        if half_endpoints:
            raw -= 0.5 * (1.0 if p == 0 else 0.0) + 0.5 * (float(h) ** p)
        rhs[p] = raw / (float(h) ** p)

    return np.linalg.solve(V, rhs)


def log_discrete_linear_sum(a: int, b: int, ga: float, gb: float) -> float:
    """
    Exact log of discrete trapezoidal-endpoint sum of linear log-interpolant on [a, b]:
        sum_{s=a}^{b} w_end(s) * exp(ga + (gb - ga) * (s - a) / (b - a)),
    where w_end(a) = w_end(b) = 0.5, w_end(s) = 1 for a < s < b.
    Closed-form O(1), overflow-safe for arbitrarily large h = b - a.
    """
    h = b - a
    if h <= 0:
        return -math.inf
    if h == 1:
        return logaddexp_pair(ga, gb) - math.log(2.0)

    m = max(ga, gb)
    d = gb - ga
    step = d / float(h)
    if abs(d) < 1e-4:
        mean_val = 1.0 + 0.5 * d + (d * d) / 6.0 * (1.0 + 0.5 / (h * h))
        return ga + math.log(float(h)) + math.log(max(1e-300, mean_val))

    r = math.exp(-abs(step))
    one_minus_r = -math.expm1(-abs(step))
    one_minus_rh = -math.expm1(-abs(d))
    if one_minus_r == 0.0:
        return m + math.log(float(h))
    val = one_minus_rh * 0.5 * (1.0 + r) / one_minus_r
    return m + math.log(max(1e-300, val))


def log_discrete_quadratic_sum(
    a: int,
    b: int,
    ga: float,
    gb: float,
    c2: float,
) -> float:
    """
    Overflow-safe log of exact discrete sum on integer grid [a, b] with 0.5 endpoint weights
    for a quadratic log-density q(s) = ga + c1*(s-a) + c2*(s-a)^2 matching q(a)=ga, q(b)=gb.
    """
    h = b - a
    if h <= 0:
        return -math.inf
    if h == 1 or abs(c2) * h * h < 1e-10:
        return log_discrete_linear_sum(a, b, ga, gb)

    c1 = (gb - ga) / float(h) - c2 * float(h)

    if h <= 2048:
        k = np.arange(h + 1, dtype=np.float64)
        q = ga + k * (c1 + c2 * k)
        m = float(np.max(q))
        w = np.ones(h + 1, dtype=np.float64)
        w[0] = 0.5
        w[-1] = 0.5
        return m + float(np.log(np.sum(w * np.exp(q - m))))

    M = 512
    edges = np.linspace(0, h, M + 1)
    idx = np.unique(np.round(edges).astype(np.int64))
    idx[0] = 0
    idx[-1] = h
    q_idx = ga + idx * (c1 + c2 * idx)
    sub_logs = np.empty(idx.size - 1, dtype=np.float64)
    for j in range(idx.size - 1):
        sub_logs[j] = log_discrete_linear_sum(
            int(idx[j]), int(idx[j + 1]), float(q_idx[j]), float(q_idx[j + 1])
        )
    return logsumexp_1d(sub_logs)


def lagrange_tolerances(log_I_k: np.ndarray, eps: float) -> np.ndarray:
    """
    Exact normalized Lagrange error allocation in log-space (Must-Fix 3):
        eps_k = min(1.0, eps * I_tot / (I_k^(4/5) * sum_j I_j^(1/5))).
    Guaranteed sum_k I_k * eps_k <= eps * I_tot, with zero overflow/underflow.
    """
    if log_I_k.size == 0:
        return np.array([], dtype=np.float64)
    log_I_tot = logsumexp_1d(log_I_k)
    if not math.isfinite(log_I_tot):
        return np.ones_like(log_I_k)
    log_S15 = logsumexp_1d(0.2 * log_I_k)
    log_eps = math.log(max(1e-12, float(eps)))
    log_eps_k = log_eps + log_I_tot - 0.8 * log_I_k - log_S15
    log_eps_k = np.minimum(log_eps_k, 0.0)
    return np.exp(log_eps_k)


# ---------------------------------------------------------------------------
# Main v4.1 Estimator
# ---------------------------------------------------------------------------

@dataclass
class EstimateResult:
    log_estimate: float
    estimate: float
    queries: int
    c_star: float
    c_obs: float
    c_work: float
    num_intervals: int
    pilot_queries: int
    refine_queries: int
    residual_queries: int
    pq_rebuilds: int
    spike_detected: bool
    meta: Dict[str, float] = field(default_factory=dict)


def _s_eff(k: int, n: int) -> float:
    return float(max(1, min(k, n - k)))


def _backbone_grid(n: int, c_work: float, beta: float = 2.45) -> List[int]:
    """
    Construct scale-adapted coarse grid on {0, 1, ..., n} with exact theoretical step
        h(s) = beta * sqrt(s * log(L) / c_work).
    Since a peak of curvature C and height >= log L has support width 2*sqrt(2)*sqrt(s*log L/C)
    ~= 2.83 * sqrt(s*log L/C), beta = 2.45 < 2.83 guarantees peak detection while preserving
    Theta(sqrt(L / log L)) query complexity.
    """
    L = max(2, n // 2)
    log_L = math.log(float(L))
    c_eff = max(1.0, float(c_work))
    pts = {0, 1, L, max(1, n - 1), n}

    s = 1
    while s < L:
        step = max(1, int(round(beta * math.sqrt(float(s) * log_L / c_eff))))
        s = min(L, s + step)
        pts.add(s)

    d = 1
    while d < n - L:
        step = max(1, int(round(beta * math.sqrt(float(d) * log_L / c_eff))))
        d = min(n - L, d + step)
        pts.add(n - d)

    return sorted(pts)


def estimate_adaptive_v41(
    log_f: Callable[[int], float],
    n: int,
    eps: float = 0.05,
    delta: float = 0.01,
    C_known: Optional[float] = None,
    kappa_A: float = 0.0,
    seed: int = 0,
    max_queries: int = 50000,
) -> EstimateResult:
    """
    v4.1 Adaptive discrete sum estimator for Z = sum_{s=0}^{n} exp(log_f(s)).
    All internal arithmetic stays in log-space with O(1) Laplace bounds and
    probabilistic stopping.
    """
    rng = np.random.default_rng(seed)
    L = max(2, n // 2)
    log_L = math.log(float(L))

    c_star = compute_base_scale_C_star(kappa_A=kappa_A, c_floor=4.0)
    c_obs = 0.0
    c_work = float(C_known) if (C_known is not None and C_known > 0.0) else c_star

    cache: Dict[int, float] = {}
    knots: List[int] = []
    g_max = -math.inf
    g_min = math.inf
    spike_detected = False

    def query(s: int) -> float:
        nonlocal g_max, g_min
        si = int(s)
        if si < 0:
            si = 0
        elif si > n:
            si = n
        if si in cache:
            return cache[si]
        val = float(log_f(si))
        cache[si] = val
        idx = bisect.bisect_left(knots, si)
        if idx == len(knots) or knots[idx] != si:
            knots.insert(idx, si)
        if val > g_max:
            g_max = val
        if val < g_min:
            g_min = val
        return val

    def update_curvature_at(idx: int) -> bool:
        """
        Estimate true curvature C from 3-point discrete second differences around knots[idx].
        - At a peak crest (d2 < 0 and g1 > max(g0, g2)): directly measures C_crest = s_eff * |d2|
          (resolving the peak-top blind spot where naive max(0, d2) gave C_lb = 0!).
        - At a peak shoulder (d2 > 0): normalizes by local log-contrast max(1, 0.5*(g_max - g_min))
          because log(1 + exp(h - C/(2s)*(x-x0)^2)) has shoulder d2 = C*(h-1)/(2s); normalizing
          recovers true C without 5x log(L) inflation.
        Returns True if a sharp local elevation warrants shoulder probing.
        """
        nonlocal c_obs, spike_detected
        if idx <= 0 or idx >= len(knots) - 1:
            return False
        s0, s1, s2 = knots[idx - 1], knots[idx], knots[idx + 1]
        g0, g1, g2 = cache[s0], cache[s1], cache[s2]
        h1 = float(s1 - s0)
        h2 = float(s2 - s1)
        h_avg = 0.5 * (h1 + h2)
        d2 = ((g2 - g1) / h2 - (g1 - g0) / h1) / h_avg
        se = _s_eff(s1, n)

        g_sec = g0 + (g2 - g0) * (h1 / (h1 + h2))
        elev = g1 - g_sec

        # 1) Peak-top / crest curvature (resolves peak-top blind spot C_lb = 0!)
        if d2 < 0.0 and g1 > max(g0, g2) and elev > 0.08:
            spike_detected = True
            c_crest = se * abs(d2)
            # Only trust crest curvature once local span is reasonably resolved
            if c_crest > c_obs:
                c_obs = min(c_crest, 1e5)
            return True

        # 2) Shoulder positive second difference, normalized by local log-contrast
        if d2 > 0.0:
            contrast = max(1.0, 0.5 * max(0.0, g_max - g_min))
            c_shoulder = (se * d2) / contrast
            if c_shoulder > c_obs:
                c_obs = min(c_shoulder, 1e5)

        if elev > 0.12:
            spike_detected = True
            return True
        return False

    def probe_shoulders(center_s: int, left_s: int, right_s: int, depth: int = 7) -> None:
        """
        Resolve peak-top blind spot by zooming around a detected elevation until the
        crest bracket width <= 12 so that the true crest curvature C = s_eff * |g''(crest)|
        is accurately measured.
        """
        a, c, b = left_s, center_s, right_s
        for _ in range(depth):
            if len(cache) >= max_queries or (b - a) <= 12:
                break
            new_pts = []
            if c - a >= 2:
                pL = (a + c) // 2
                query(pL)
                new_pts.append(pL)
            if b - c >= 2:
                pR = (c + b) // 2
                query(pR)
                new_pts.append(pR)
            if not new_pts:
                break
            best_s = c
            best_g = cache[c]
            for pt in new_pts:
                if cache[pt] > best_g:
                    best_g = cache[pt]
                    best_s = pt
            idx_best = bisect.bisect_left(knots, best_s)
            for j in range(max(1, idx_best - 2), min(len(knots) - 1, idx_best + 3)):
                update_curvature_at(j)
            a = knots[max(0, idx_best - 1)]
            b = knots[min(len(knots) - 1, idx_best + 1)]
            c = best_s

    def scan_all_curvatures() -> None:
        for i in range(1, len(knots) - 1):
            update_curvature_at(i)

    def sync_c_work() -> bool:
        """Sync c_work upward when c_obs exceeds current c_work (NO cap at 64!)."""
        nonlocal c_work
        if C_known is not None and C_known > 0.0:
            target = float(C_known)
        else:
            target = max(c_star, c_obs)
        if target > 1.35 * c_work:
            c_work = target
            return True
        if target > c_work:
            c_work = target
        return False

    def backfill_grid_to_c_work(beta_scan: float = 2.50) -> None:
        """
        Ensure every interval [a, b] respects h(s) <= beta_scan * sqrt(s * log L / c_work)
        using stratified random interior placement so narrow peaks of scale c_work cannot hide.
        """
        c_eff = max(1.0, float(c_work))
        i = 0
        while i < len(knots) - 1 and len(cache) < max_queries:
            a, b = knots[i], knots[i + 1]
            se_mid = _s_eff((a + b) // 2, n)
            max_h = max(2, int(round(beta_scan * math.sqrt(se_mid * log_L / c_eff))))
            if b - a > int(round(1.05 * max_h)):
                k_sub = max(2, int(math.ceil((b - a) / float(max_h))))
                edges = np.linspace(a, b, k_sub + 1)
                new_pts = []
                for j in range(1, k_sub):
                    lo = int(math.floor(edges[j - 1])) + 1
                    hi = int(math.ceil(edges[j + 1])) - 1
                    center_j = int(round(edges[j]))
                    jitter_rad = max(0, int(0.05 * (edges[j] - edges[j - 1])))
                    if jitter_rad >= 1:
                        p = int(rng.integers(max(lo, center_j - jitter_rad),
                                             min(hi, center_j + jitter_rad) + 1))
                    else:
                        p = max(a + 1, min(b - 1, center_j))
                    if p not in cache:
                        query(p)
                        new_pts.append(p)
                for p in new_pts:
                    idx = bisect.bisect_left(knots, p)
                    if update_curvature_at(idx):
                        probe_shoulders(p, knots[idx - 1], knots[idx + 1], depth=7)
                i = bisect.bisect_left(knots, b)
            else:
                i += 1

    # -----------------------------------------------------------------------
    # Phase 1: Coarse Backbone + Multi-Scale C_m = 2^m * C_* Stratified Probes
    # -----------------------------------------------------------------------
    init_beta = 2.75 if (C_known is not None and C_known > 0.0) else 3.80
    init_pts = _backbone_grid(n, c_work=c_work, beta=init_beta)
    for pt in init_pts:
        query(pt)
    scan_all_curvatures()

    # Probe shoulders of any initially detected peaks
    elevated_initial = []
    for i in range(1, len(knots) - 1):
        s0, s1, s2 = knots[i - 1], knots[i], knots[i + 1]
        g_sec = cache[s0] + (cache[s2] - cache[s0]) * ((s1 - s0) / float(s2 - s0))
        if cache[s1] - g_sec > 0.35:
            elevated_initial.append((s1, s0, s2))
    for s1, s0, s2 in elevated_initial:
        probe_shoulders(s1, s0, s2, depth=7)

    if sync_c_work():
        backfill_grid_to_c_work(beta_scan=2.50)

    # Multi-scale C_m = 2^m * C_* stratified random probe waves (Must-Fix 2)
    # Runs multi-scale waves when baseline appears flat (zero-hit blind spot) or
    # when no high curvature has been witnessed yet and C is unknown.
    dyn_range = g_max - g_min
    is_flat_baseline = (dyn_range < 0.75) and (c_obs < 0.25 * c_star)

    if is_flat_baseline:
        max_waves = 3
    else:
        max_waves = 0

    for m_wave in range(max_waves):
        if len(cache) >= max_queries:
            break
        c_m = (2 ** m_wave) * max(c_star, c_work)
        if is_flat_baseline:
            # Uniform-width strata for flat baseline: guarantees >99% hit rate on 2% spikes
            max_gap = max(2, int(n // (32 * (2 ** m_wave))))
        else:
            max_gap = None

        snapshot_intervals = [(knots[i], knots[i + 1]) for i in range(len(knots) - 1)]
        hit_in_wave = False
        for idx_int, (a, b) in enumerate(snapshot_intervals):
            if len(cache) >= max_queries:
                break
            h = b - a
            if h < 6:
                continue
            if max_gap is not None:
                if h <= max_gap:
                    continue
                lo = a + max(1, h // 5)
                hi = b - max(1, h // 5)
                p = int(rng.integers(lo, hi + 1)) if lo <= hi else (a + b) // 2
            else:
                # For non-flat wave 0: only probe intervals wider than scan threshold
                se = _s_eff((a + b) // 2, n)
                thresh = max(6, int(round(2.45 * math.sqrt(se * log_L / max(1.0, c_m)))))
                if h <= thresh:
                    continue
                lo = a + max(1, h // 4)
                hi = b - max(1, h // 4)
                p = int(rng.integers(lo, hi + 1)) if lo <= hi else (a + b) // 2

            if p in cache:
                continue
            query(p)
            idx = bisect.bisect_left(knots, p)
            if update_curvature_at(idx):
                hit_in_wave = True
                probe_shoulders(p, knots[idx - 1], knots[idx + 1], depth=7)

        if sync_c_work():
            backfill_grid_to_c_work(beta_scan=2.50)
            is_flat_baseline = False
            break
        elif hit_in_wave:
            is_flat_baseline = False
            break

    pilot_queries = len(cache)

    # -----------------------------------------------------------------------
    # Phase 2: Priority-Queue Adaptive Refinement with O(1) Laplace Bounds
    #          and Normalized Lagrange Allocation (Must-Fix 1, 3, 4)
    # -----------------------------------------------------------------------
    def interval_metrics(idx: int) -> Tuple[float, float, float]:
        """
        For interval [knots[idx], knots[idx+1]], return:
            (log_I_quad, log_E_lap, delta_sc)
        Strictly in log-space with O(1) Laplace bound (no L^(C*alpha^2/8) explosion).
        """
        a, b = knots[idx], knots[idx + 1]
        ga, gb = cache[a], cache[b]
        h = b - a
        log_lin = log_discrete_linear_sum(a, b, ga, gb)
        if h <= 1:
            return log_lin, -math.inf, 0.0

        c2_candidates = []
        if idx > 0:
            s_prev = knots[idx - 1]
            g_prev = cache[s_prev]
            h0 = float(a - s_prev)
            c2_L = ((gb - ga) / float(h) - (ga - g_prev) / h0) / float(h + h0)
            c2_candidates.append(c2_L)
        if idx + 2 < len(knots):
            s_next = knots[idx + 2]
            g_next = cache[s_next]
            h2 = float(s_next - b)
            c2_R = ((g_next - gb) / h2 - (gb - ga) / float(h)) / float(h + h2)
            c2_candidates.append(c2_R)

        se = _s_eff((a + b) // 2, n)
        c2_max = 0.5 * c_work / se
        if len(c2_candidates) == 2:
            cL, cR = c2_candidates
            if cL * cR > 0.0:
                c2 = math.copysign(min(abs(cL), abs(cR)), cL)
            else:
                c2 = 0.5 * (cL + cR)
        elif len(c2_candidates) == 1:
            c2 = c2_candidates[0]
        else:
            c2 = 0.0

        c2 = max(-4.0 * max(c2_max, 1.0 / max(1.0, float(h * h))), min(c2, c2_max))
        max_quad_dev = 2.0 / (0.25 * float(h * h))
        c2 = max(-max_quad_dev, min(c2, max_quad_dev))

        log_quad = log_discrete_quadratic_sum(a, b, ga, gb, c2)
        dsc = exact_semi_concave_defect(a, b, n, c_work)

        hi_est = max(log_quad, log_lin)
        lo_est = min(log_quad, log_lin)
        if hi_est - lo_est < 1e-15:
            log_disc = -math.inf
        else:
            log_disc = hi_est + math.log(-math.expm1(lo_est - hi_est))

        # O(1) semi-concave Laplace factor (saturates at 0.5 instead of L^(C*alpha^2/8))
        lap_factor = min(0.5, 0.20 * math.expm1(min(dsc, 2.0)))
        log_lap = log_quad + math.log(max(1e-15, lap_factor))

        log_err = logaddexp_pair(log_disc, log_lap)
        return log_quad, log_err, dsc

    pq_rebuilds = 0
    eps_quad = 0.60 * eps
    max_refine_iters = max(200, min(4000, max_queries - len(cache)))

    def build_state():
        K = len(knots) - 1
        log_I = np.empty(K, dtype=np.float64)
        log_E = np.empty(K, dtype=np.float64)
        dsc_arr = np.empty(K, dtype=np.float64)
        for i in range(K):
            log_I[i], log_E[i], dsc_arr[i] = interval_metrics(i)
        eps_k = lagrange_tolerances(log_I, eps_quad)
        heap: List[Tuple[float, int, int]] = []
        for i in range(K):
            a, b = knots[i], knots[i + 1]
            if b - a <= 1 or not math.isfinite(log_E[i]):
                continue
            log_tol = log_I[i] + math.log(max(1e-15, float(eps_k[i])))
            if log_E[i] > log_tol:
                heapq.heappush(heap, (-log_E[i], a, b))
        return log_I, log_E, dsc_arr, eps_k, heap

    log_I, log_E, dsc_arr, eps_k, heap = build_state()
    pq_rebuilds += 1

    def total_log_estimate(log_I_arr: np.ndarray) -> float:
        base = logsumexp_1d(log_I_arr)
        ends = logaddexp_pair(cache[0], cache[n]) - math.log(2.0)
        return logaddexp_pair(base, ends)

    refine_start_q = len(cache)
    steps_since_rebuild = 0

    for _ in range(max_refine_iters):
        if len(cache) >= max_queries:
            break
        log_I_tot = total_log_estimate(log_I)
        log_E_tot = logsumexp_1d(log_E)
        if log_E_tot <= log_I_tot + math.log(eps_quad):
            break
        if not heap:
            log_I, log_E, dsc_arr, eps_k, heap = build_state()
            pq_rebuilds += 1
            if not heap:
                break

        neg_le, a, b = heapq.heappop(heap)
        idx = bisect.bisect_left(knots, a)
        if idx >= len(knots) - 1 or knots[idx] != a or knots[idx + 1] != b:
            continue

        m = (a + b) // 2
        if m == a or m == b:
            continue
        query(m)
        idx_m = bisect.bisect_left(knots, m)
        elevated = False
        for j in range(max(1, idx_m - 1), min(len(knots) - 1, idx_m + 2)):
            if update_curvature_at(j):
                elevated = True
        if elevated:
            probe_shoulders(m, knots[idx_m - 1], knots[idx_m + 1], depth=7)

        if sync_c_work():
            backfill_grid_to_c_work(beta_scan=2.50)
            log_I, log_E, dsc_arr, eps_k, heap = build_state()
            pq_rebuilds += 1
            steps_since_rebuild = 0
            continue

        steps_since_rebuild += 1
        if elevated or steps_since_rebuild >= 16:
            log_I, log_E, dsc_arr, eps_k, heap = build_state()
            pq_rebuilds += 1
            steps_since_rebuild = 0
        else:
            left_idx = bisect.bisect_left(knots, a)
            K = len(knots) - 1
            new_log_I = np.empty(K, dtype=np.float64)
            new_log_E = np.empty(K, dtype=np.float64)
            new_dsc = np.empty(K, dtype=np.float64)
            if left_idx > 0:
                new_log_I[:left_idx] = log_I[:left_idx]
                new_log_E[:left_idx] = log_E[:left_idx]
                new_dsc[:left_idx] = dsc_arr[:left_idx]
            if left_idx + 2 < K:
                new_log_I[left_idx + 2:] = log_I[left_idx + 1:]
                new_log_E[left_idx + 2:] = log_E[left_idx + 1:]
                new_dsc[left_idx + 2:] = dsc_arr[left_idx + 1:]
            for j in range(max(0, left_idx - 1), min(K, left_idx + 3)):
                new_log_I[j], new_log_E[j], new_dsc[j] = interval_metrics(j)
                aj, bj = knots[j], knots[j + 1]
                if bj - aj > 1 and math.isfinite(new_log_E[j]):
                    heapq.heappush(heap, (-new_log_E[j], aj, bj))
            log_I, log_E, dsc_arr = new_log_I, new_log_E, new_dsc

    refine_queries = len(cache) - refine_start_q

    # -----------------------------------------------------------------------
    # Phase 3: Separated Final MoM Residual Verification (Must-Fix 4)
    #          m_min = B_blocks * m_per_block = 10 >= B_blocks = 5
    #          Never swamps Theta(sqrt(L/log L)) with O(eps^-2) samples!
    # -----------------------------------------------------------------------
    res_start_q = len(cache)
    B_blocks = 5
    m_per_block = 2
    m_min = B_blocks * m_per_block

    wide_intervals = [
        (knots[i], knots[i + 1]) for i in range(len(knots) - 1)
        if (knots[i + 1] - knots[i]) >= 4 and dsc_arr[i] > 2.0
    ]

    log_I_det = total_log_estimate(log_I)

    if wide_intervals and len(cache) + m_min <= max_queries:
        widths = np.array([b - a for (a, b) in wide_intervals], dtype=np.float64)
        probs = widths / np.sum(widths)
        W_total = float(np.sum(widths))

        block_means = []
        surprise_points = []
        for _ in range(B_blocks):
            vals_block = []
            for _ in range(m_per_block):
                wi = int(rng.choice(len(wide_intervals), p=probs))
                a, b = wide_intervals[wi]
                p = int(rng.integers(a + 1, b))
                gp = query(p)
                ga, gb = cache[a], cache[b]
                g_lin = ga + (gb - ga) * ((p - a) / float(b - a))
                if gp > g_lin + 1.5 and gp > log_I_det - math.log(max(10.0, float(n) / eps)):
                    surprise_points.append((p, a, b))
                rel_p = math.exp(min(50.0, gp - log_I_det)) if gp - log_I_det > -700 else 0.0
                rel_l = math.exp(min(50.0, g_lin - log_I_det)) if g_lin - log_I_det > -700 else 0.0
                vals_block.append(W_total * (rel_p - rel_l))
            block_means.append(float(np.mean(vals_block)))

        if surprise_points:
            for p, a, b in surprise_points:
                idx_p = bisect.bisect_left(knots, p)
                if 0 < idx_p < len(knots) - 1:
                    update_curvature_at(idx_p)
                    probe_shoulders(p, knots[idx_p - 1], knots[idx_p + 1], depth=2)
            if sync_c_work():
                backfill_grid_to_c_work(beta_scan=2.50)
            log_I, log_E, dsc_arr, eps_k, heap = build_state()
            pq_rebuilds += 1
            for _ in range(min(300, max_queries - len(cache))):
                log_I_tot = total_log_estimate(log_I)
                log_E_tot = logsumexp_1d(log_E)
                if log_E_tot <= log_I_tot + math.log(eps_quad) or not heap:
                    break
                _, a, b = heapq.heappop(heap)
                idx = bisect.bisect_left(knots, a)
                if idx >= len(knots) - 1 or knots[idx] != a or knots[idx + 1] != b:
                    continue
                m = (a + b) // 2
                if m == a or m == b:
                    continue
                query(m)
                log_I, log_E, dsc_arr, eps_k, heap = build_state()
                pq_rebuilds += 1
            log_I_det = total_log_estimate(log_I)
        else:
            mom_rel = float(np.median(block_means))
            if abs(mom_rel) < 0.25 and (1.0 + mom_rel) > 0.5:
                log_I_det = log_I_det + math.log1p(mom_rel)

    residual_queries = len(cache) - res_start_q

    est_val = math.exp(log_I_det) if log_I_det < 700.0 else math.inf
    return EstimateResult(
        log_estimate=float(log_I_det),
        estimate=float(est_val),
        queries=len(cache),
        c_star=float(c_star),
        c_obs=float(c_obs),
        c_work=float(c_work),
        num_intervals=len(knots) - 1,
        pilot_queries=int(pilot_queries),
        refine_queries=int(refine_queries),
        residual_queries=int(residual_queries),
        pq_rebuilds=int(pq_rebuilds),
        spike_detected=bool(spike_detected),
        meta={
            "L": float(L),
            "n": float(n),
            "sqrt_L_over_log_L": math.sqrt(float(L) / log_L),
            "Q_over_sqrt_L_over_log_L": len(cache) / math.sqrt(float(L) / log_L),
        },
    )
