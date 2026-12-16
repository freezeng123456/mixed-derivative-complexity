from __future__ import annotations

import heapq
import math
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np
from scipy import special


# Precomputed 7-point Gauss-Legendre nodes and weights on [-1, 1]
_GL7_X, _GL7_W = np.polynomial.legendre.leggauss(7)
_LN2 = math.log(2.0)
_LOG_SQRT_PI_HALF = math.log(0.5 * math.sqrt(math.pi))
_ALPHA_CONCAVE_THRESH = 1e-3
_ACTIVE_LOG_WINDOW = 55.0


def log1mexp(x: float) -> float:
    """Compute log(1 - exp(-x)) accurately without overflow for x >= 0."""
    if x <= 0.0:
        return -math.inf
    if x <= _LN2:
        return math.log(-math.expm1(-x))
    if x > 745.0:
        return 0.0
    return math.log1p(-math.exp(-x))


def logaddexp(a: float, b: float) -> float:
    """Overflow-safe log(exp(a) + exp(b)) handling -inf cleanly."""
    if a == -math.inf:
        return b
    if b == -math.inf:
        return a
    if a < b:
        a, b = b, a
    diff = b - a
    if diff < -745.0:
        return a
    return a + math.log1p(math.exp(diff))


def logsumexp_values(vals: List[float]) -> float:
    """Overflow-safe log(sum(exp(v))) over a list of floats."""
    if not vals:
        return -math.inf
    m = max(vals)
    if m == -math.inf:
        return -math.inf
    s = 0.0
    for v in vals:
        d = v - m
        if d > -745.0:
            s += math.exp(d)
    return m + math.log(s)


def c1_roof_log_upper(h: float, y_a: float, y_b: float, L1: float) -> float:
    """Overflow-free C1 (L1-Lipschitz) roof upper bound on log(integral_a^b exp(f(x)) dx).

    Never evaluates exp(+L1 * h / 2); only calls exp(-x) / log1mexp for x > 0.
    """
    if h <= 0.0:
        return -math.inf
    lh = L1 * h
    if L1 <= 0.0 or lh <= 0.0:
        return max(y_a, y_b) + math.log(h)

    diff = y_b - y_a
    if abs(diff) >= lh:
        y_max = max(y_a, y_b)
        return y_max - math.log(L1) + log1mexp(lh)

    M = 0.5 * (y_a + y_b + lh)
    da = 0.5 * (lh + diff)  # M - y_a > 0
    db = 0.5 * (lh - diff)  # M - y_b > 0
    return M - math.log(L1) + logaddexp(log1mexp(da), log1mexp(db))


def c1_roof_log_lower(h: float, y_a: float, y_b: float, L1: float) -> float:
    """Overflow-free C1 (L1-Lipschitz) lower bound on log(integral_a^b exp(f(x)) dx)."""
    if h <= 0.0:
        return -math.inf
    lh = L1 * h
    if L1 <= 0.0 or lh <= 0.0:
        return min(y_a, y_b) + math.log(h)

    diff = y_b - y_a
    if abs(diff) >= lh:
        y_max = max(y_a, y_b)
        return y_max - math.log(L1) + log1mexp(lh)

    da = 0.5 * (lh - diff)  # y_a - m_low > 0
    db = 0.5 * (lh + diff)  # y_b - m_low > 0
    term_a = y_a + log1mexp(da)
    term_b = y_b + log1mexp(db)
    return logaddexp(term_a, term_b) - math.log(L1)


def log_gap(log_u: float, log_l: float) -> float:
    """Compute log(exp(log_u) - exp(log_l)) safely."""
    if log_u == -math.inf:
        return -math.inf
    if log_l == -math.inf:
        return log_u
    if log_l >= log_u:
        return -math.inf
    return log_u + log1mexp(log_u - log_l)


def _solve_quadratic_roots(alpha: float, beta: float, c_const: float) -> Tuple[float, float]:
    """Solve alpha * u^2 + beta * u + c_const = 0 accurately (assuming disc >= 0, alpha != 0)."""
    disc = beta * beta - 4.0 * alpha * c_const
    if disc <= 0.0:
        r = -beta / (2.0 * alpha)
        return r, r
    sq = math.sqrt(disc)
    if beta >= 0.0:
        q = -0.5 * (beta + sq)
    else:
        q = -0.5 * (beta - sq)
    if q == 0.0:
        r1 = 0.0
        r2 = -beta / alpha
    else:
        r1 = q / alpha
        r2 = c_const / q
    return (r1, r2) if r1 <= r2 else (r2, r1)


def _log_quad_exp_gl7(alpha: float, beta: float) -> float:
    """Compute log(integral_{-1}^{1} exp(alpha * u^2 + beta * u) du) via log-shifted 7-pt GL.

    Covers near-zero (|alpha| < 1e-3) and convex (alpha >= 1e-3) regimes to < 1e-13 relative error
    with zero NaN/Inf and zero extra oracle queries.
    """
    # Maximum of g(u) = alpha * u^2 + beta * u on [-1, 1]
    g_m1 = alpha - beta
    g_p1 = alpha + beta
    g_max = g_m1 if g_m1 >= g_p1 else g_p1
    if alpha < 0.0:
        u_star = -beta / (2.0 * alpha)
        if -1.0 < u_star < 1.0:
            g_star = (alpha * u_star + beta) * u_star
            if g_star > g_max:
                g_max = g_star

    thr = g_max - _ACTIVE_LOG_WINDOW
    segments: List[Tuple[float, float]] = []

    if alpha == 0.0:
        if beta == 0.0:
            segments.append((-1.0, 1.0))
        elif beta > 0.0:
            u_l = max(-1.0, thr / beta)
            if u_l < 1.0:
                segments.append((u_l, 1.0))
        else:
            u_r = min(1.0, thr / beta)
            if u_r > -1.0:
                segments.append((-1.0, u_r))
    elif alpha > 0.0:
        # Convex: g(u) >= thr holds outside (r1, r2)
        disc = beta * beta + 4.0 * alpha * thr
        if disc <= 0.0:
            segments.append((-1.0, 1.0))
        else:
            r1, r2 = _solve_quadratic_roots(alpha, beta, -thr)
            if r1 > -1.0:
                segments.append((-1.0, min(1.0, r1)))
            if r2 < 1.0:
                segments.append((max(-1.0, r2), 1.0))
            if not segments:
                segments.append((-1.0, 1.0))
    else:
        # Slightly concave (-1e-3 < alpha < 0): g(u) >= thr holds inside [r1, r2]
        r1, r2 = _solve_quadratic_roots(alpha, beta, -thr)
        u_l = max(-1.0, r1)
        u_r = min(1.0, r2)
        if u_r > u_l:
            segments.append((u_l, u_r))
        else:
            segments.append((-1.0, 1.0))

    total_shifted = 0.0
    for u_l, u_r in segments:
        width = u_r - u_l
        if width <= 0.0:
            continue
        gp_l = abs(2.0 * alpha * u_l + beta)
        gp_r = abs(2.0 * alpha * u_r + beta)
        max_gp = gp_l if gp_l >= gp_r else gp_r
        n_panels = max(1, int(math.ceil(max_gp * width / 1.5)))
        if alpha > 0.0:
            curv_panels = int(math.ceil(math.sqrt(alpha) * width / 1.5))
            if curv_panels > n_panels:
                n_panels = curv_panels

        if n_panels == 1:
            mid = 0.5 * (u_l + u_r)
            half_w = 0.5 * width
            u_pts = mid + half_w * _GL7_X
            g_vals = (alpha * u_pts + beta) * u_pts - g_max
            total_shifted += float(half_w * np.dot(_GL7_W, np.exp(g_vals)))
        else:
            edges = np.linspace(u_l, u_r, n_panels + 1)
            mids = 0.5 * (edges[:-1] + edges[1:])
            half_w = 0.5 * (edges[1:] - edges[:-1])
            u_pts = mids[:, None] + half_w[:, None] * _GL7_X[None, :]
            g_vals = (alpha * u_pts + beta) * u_pts - g_max
            total_shifted += float(np.sum((half_w[:, None] * _GL7_W[None, :]) * np.exp(g_vals)))

    return g_max + math.log(total_shifted)


def log_quad_exp_integral_standard(alpha: float, beta: float) -> float:
    """Compute log(integral_{-1}^{1} exp(alpha * u^2 + beta * u) du) accurately for all alpha, beta.

    - Concave regime (alpha <= -1e-3): overflow-free erf/erfcx formula.
    - Near-zero (|alpha| < 1e-3) and convex (alpha >= 1e-3): log-shifted 7-pt Gauss-Legendre.
    """
    if alpha <= -_ALPHA_CONCAVE_THRESH:
        c = -alpha
        s = math.sqrt(c)
        u0 = beta / (2.0 * c)
        t1 = s * (-1.0 - u0)
        t2 = s * (1.0 - u0)
        const = _LOG_SQRT_PI_HALF - math.log(s)

        if t1 <= 0.0 <= t2:
            g_max = (beta * beta) / (4.0 * c)
            val = float(special.erf(t2) + special.erf(-t1))
            return g_max + const + math.log(val)
        elif t1 > 0.0:
            g_max = -c - beta
            dt2 = (t2 - t1) * (t2 + t1)
            e_dt2 = math.exp(-dt2) if dt2 < 745.0 else 0.0
            val = float(special.erfcx(t1) - e_dt2 * special.erfcx(t2))
            if val <= 0.0 or not math.isfinite(val):
                return _log_quad_exp_gl7(alpha, beta)
            return g_max + const + math.log(val)
        else:
            a1 = -t2
            a2 = -t1
            g_max = -c + beta
            da2 = (a2 - a1) * (a2 + a1)
            e_da2 = math.exp(-da2) if da2 < 745.0 else 0.0
            val = float(special.erfcx(a1) - e_da2 * special.erfcx(a2))
            if val <= 0.0 or not math.isfinite(val):
                return _log_quad_exp_gl7(alpha, beta)
            return g_max + const + math.log(val)
    else:
        return _log_quad_exp_gl7(alpha, beta)


def log_quad_exp_integral(h: float, y_a: float, y_m: float, y_b: float) -> float:
    """Compute log(integral_a^b exp(q_I(x)) dx) for quadratic interpolant through (a, m, b)."""
    if h <= 0.0:
        return -math.inf
    beta = 0.5 * (y_b - y_a)
    alpha = 0.5 * (y_a - 2.0 * y_m + y_b)
    return math.log(0.5 * h) + y_m + log_quad_exp_integral_standard(alpha, beta)


def log_simpson5_estimate(
    h: float, y_a: float, y_q1: float, y_m: float, y_q3: float, y_b: float
) -> float:
    """Overflow-free log-space 5-point composite Simpson estimate."""
    w = math.log(h / 12.0)
    return w + logsumexp_values(
        [y_a, y_q1 + math.log(4.0), y_m + _LN2, y_q3 + math.log(4.0), y_b]
    )


def compute_5pt_local_estimate(
    h: float,
    y_a: float,
    y_q1: float,
    y_m: float,
    y_q3: float,
    y_b: float,
    log_u: float,
    log_l: float,
) -> Tuple[float, bool]:
    """Compute 5-point quadratic exponential control variate estimate with safe fallback.

    Returns (log_z_hat, used_fallback).
    Falls back to log-space 5-pt composite Simpson when |f - q_I|_max > 2.0 or CV estimate <= 0.
    """
    beta = 0.5 * (y_b - y_a)
    alpha = 0.5 * (y_a - 2.0 * y_m + y_b)

    q_q1 = y_m - 0.5 * beta + 0.25 * alpha
    q_q3 = y_m + 0.5 * beta + 0.25 * alpha
    max_dev = max(abs(y_q1 - q_q1), abs(y_q3 - q_q3))

    used_fallback = False
    if max_dev > 2.0:
        used_fallback = True
        log_z = log_simpson5_estimate(h, y_a, y_q1, y_m, y_q3, y_b)
    else:
        log_iq = log_quad_exp_integral(h, y_a, y_m, y_b)
        shift = max(y_a, y_q1, y_m, y_q3, y_b, q_q1, q_q3, log_iq - math.log(h))
        iq_scaled = math.exp(log_iq - shift) if (log_iq - shift) > -745.0 else 0.0

        def _sexp(val: float) -> float:
            d = val - shift
            return math.exp(d) if d > -745.0 else 0.0

        res_q1 = _sexp(y_q1) - _sexp(q_q1)
        res_q3 = _sexp(y_q3) - _sexp(q_q3)
        z_cv_scaled = iq_scaled + (h / 3.0) * (res_q1 + res_q3)

        if z_cv_scaled <= 0.0 or not math.isfinite(z_cv_scaled):
            used_fallback = True
            log_z = log_simpson5_estimate(h, y_a, y_q1, y_m, y_q3, y_b)
        else:
            log_z = shift + math.log(z_cv_scaled)

    # Clamp local estimate to certified C1 bounds
    if log_z > log_u:
        log_z = log_u
    elif log_z < log_l:
        log_z = log_l
    return log_z, used_fallback


@dataclass
class IntervalNode:
    """Represents a 3-point or 5-point subinterval [a, b] in the adaptive partition."""

    node_id: int
    a: float
    b: float
    m: float
    y_a: float
    y_m: float
    y_b: float
    L1: float
    is_5pt: bool = False
    q1: float = 0.0
    q3: float = 0.0
    y_q1: float = 0.0
    y_q3: float = 0.0
    cv_fallback: bool = False
    active: bool = True
    dormant: bool = False
    upgraded_ever: bool = False
    log_u: float = field(init=False)
    log_l: float = field(init=False)
    log_gap: float = field(init=False)
    log_z: float = field(init=False)

    def __post_init__(self) -> None:
        self.recompute()

    @property
    def h(self) -> float:
        return self.b - self.a

    def recompute(self) -> None:
        h = self.b - self.a
        if not self.is_5pt:
            h2 = 0.5 * h
            u1 = c1_roof_log_upper(h2, self.y_a, self.y_m, self.L1)
            u2 = c1_roof_log_upper(h2, self.y_m, self.y_b, self.L1)
            self.log_u = logaddexp(u1, u2)

            l1 = c1_roof_log_lower(h2, self.y_a, self.y_m, self.L1)
            l2 = c1_roof_log_lower(h2, self.y_m, self.y_b, self.L1)
            self.log_l = logaddexp(l1, l2)

            self.log_gap = log_gap(self.log_u, self.log_l)

            log_z = log_quad_exp_integral(h, self.y_a, self.y_m, self.y_b)
            if log_z > self.log_u:
                log_z = self.log_u
            elif log_z < self.log_l:
                log_z = self.log_l
            self.log_z = log_z
        else:
            h4 = 0.25 * h
            u_vals = [
                c1_roof_log_upper(h4, self.y_a, self.y_q1, self.L1),
                c1_roof_log_upper(h4, self.y_q1, self.y_m, self.L1),
                c1_roof_log_upper(h4, self.y_m, self.y_q3, self.L1),
                c1_roof_log_upper(h4, self.y_q3, self.y_b, self.L1),
            ]
            self.log_u = logsumexp_values(u_vals)

            l_vals = [
                c1_roof_log_lower(h4, self.y_a, self.y_q1, self.L1),
                c1_roof_log_lower(h4, self.y_q1, self.y_m, self.L1),
                c1_roof_log_lower(h4, self.y_m, self.y_q3, self.L1),
                c1_roof_log_lower(h4, self.y_q3, self.y_b, self.L1),
            ]
            self.log_l = logsumexp_values(l_vals)

            self.log_gap = log_gap(self.log_u, self.log_l)
            self.log_z, self.cv_fallback = compute_5pt_local_estimate(
                h, self.y_a, self.y_q1, self.y_m, self.y_q3, self.y_b, self.log_u, self.log_l
            )


def integrate_log_exp_v61(
    f: Callable[[float], float],
    a: float,
    b: float,
    L1: float,
    budget: int = 96,
    n_init_intervals: Optional[int] = None,
    dormancy_margin: float = 14.0,
    upgrade_lh_thresh: float = 10.0,
    upgrade_peak_margin: float = 4.0,
    upgrade_budget_frac: float = 0.30,
    record_trace: bool = False,
) -> Dict[str, object]:
    """Adaptive log-integral estimator for log(integral_a^b exp(f(x)) dx) under L1-Lipschitz prior.

    Implements v6.1 Must-Fix requirements:
    1. Strictly separates certified C1 roof upper bounds (heap priority & dormancy) from local
       curvature/control-variate estimates.
    2. Full curvature coverage via erfcx (concave) and log-shifted 7-pt GL (near-zero & convex).
    3. Restrained 5-pt nested upgrades (zero extra queries on later bisection) and exact shift
       invariance via f_ref = max(initial grid samples).
    """
    if budget < 3:
        raise ValueError("budget must be >= 3")
    if b <= a:
        raise ValueError("b must be > a")
    if L1 < 0.0:
        raise ValueError("L1 must be >= 0")

    # Determine initial grid size (K0 intervals => 2*K0 + 1 evaluations)
    if n_init_intervals is None:
        if budget >= 64:
            k0 = 8
        else:
            k0 = max(1, min(8, (budget - 1) // 4))
    else:
        k0 = max(1, min(n_init_intervals, (budget - 1) // 2))

    # Step 1: Initial uniform grid sampling and exact shift invariance via f_ref
    n_pts_init = 2 * k0 + 1
    xs_init = np.linspace(a, b, n_pts_init)
    raw_init = [float(f(float(x))) for x in xs_init]
    f_ref = max(raw_init)
    ys_init = [v - f_ref for v in raw_init]
    n_evals = n_pts_init

    def eval_shifted(x: float) -> float:
        nonlocal n_evals
        n_evals += 1
        return float(f(x)) - f_ref

    # Build initial 3-point intervals
    nodes: Dict[int, IntervalNode] = {}
    active_heap: List[Tuple[float, float, int]] = []
    dormant_heap: List[Tuple[float, float, int]] = []
    next_id = 0

    def push_active(node: IntervalNode) -> None:
        node.dormant = False
        key = -round(node.log_gap, 9) if math.isfinite(node.log_gap) else math.inf
        heapq.heappush(active_heap, (key, node.a, node.node_id))

    def push_dormant(node: IntervalNode) -> None:
        node.dormant = True
        key = -round(node.log_u, 9) if math.isfinite(node.log_u) else math.inf
        heapq.heappush(dormant_heap, (key, node.a, node.node_id))

    for i in range(k0):
        idx = 2 * i
        node = IntervalNode(
            node_id=next_id,
            a=float(xs_init[idx]),
            b=float(xs_init[idx + 2]),
            m=float(xs_init[idx + 1]),
            y_a=ys_init[idx],
            y_m=ys_init[idx + 1],
            y_b=ys_init[idx + 2],
            L1=L1,
        )
        nodes[next_id] = node
        push_active(node)
        next_id += 1

    def compute_totals() -> Tuple[float, float, float]:
        log_u_list = []
        log_l_list = []
        log_z_list = []
        for nd in nodes.values():
            if nd.active:
                log_u_list.append(nd.log_u)
                log_l_list.append(nd.log_l)
                log_z_list.append(nd.log_z)
        return (
            logsumexp_values(log_u_list),
            logsumexp_values(log_l_list),
            logsumexp_values(log_z_list),
        )

    log_u_tot, log_l_tot, log_z_tot = compute_totals()
    trace: List[Dict[str, float]] = []
    if record_trace:
        trace.append(
            {
                "n_evals": float(n_evals),
                "log_z": log_z_tot + f_ref,
                "log_u": log_u_tot + f_ref,
                "log_l": log_l_tot + f_ref,
            }
        )

    # Track statistics for 5-point upgrades and dormancy wakeups
    n_upgrades = 0
    n_wakeups = 0
    upgraded_records: List[Tuple[int, Tuple[float, float], bool]] = []
    adaptive_budget = max(0, budget - n_pts_init)
    max_upgrade_evals = int(math.floor(upgrade_budget_frac * adaptive_budget))
    min_explore_evals_before_upgrade = int(math.floor(0.25 * adaptive_budget))

    # Adaptive refinement loop
    while n_evals + 2 <= budget:
        # Wake up any dormant intervals whose certified C1 upper bound is now relevant
        while dormant_heap:
            neg_u, _, nid = dormant_heap[0]
            nd = nodes.get(nid)
            if nd is None or not nd.active or not nd.dormant:
                heapq.heappop(dormant_heap)
                continue
            if nd.log_u >= log_z_tot - dormancy_margin or not active_heap:
                heapq.heappop(dormant_heap)
                n_wakeups += 1
                push_active(nd)
            else:
                break

        # Pop highest-priority active interval
        popped: Optional[IntervalNode] = None
        while active_heap:
            _, _, nid = heapq.heappop(active_heap)
            nd = nodes.get(nid)
            if nd is None or not nd.active or nd.dormant:
                continue
            # Check dormancy strictly using certified C1 roof upper bound
            if nd.log_u < log_z_tot - dormancy_margin and len(active_heap) > 0:
                push_dormant(nd)
                continue
            popped = nd
            break

        if popped is None:
            # If active heap exhausted, try waking up top dormant node
            if dormant_heap:
                _, _, nid = heapq.heappop(dormant_heap)
                nd = nodes.get(nid)
                if nd is not None and nd.active and nd.dormant:
                    n_wakeups += 1
                    popped = nd
                    popped.dormant = False
            if popped is None:
                break

        if popped.log_gap == -math.inf:
            # Already certified to machine precision on this interval
            break

        if popped.is_5pt:
            # Zero extra queries bisection: reuse q1 and q3!
            popped.active = False
            c1 = IntervalNode(
                node_id=next_id,
                a=popped.a,
                b=popped.m,
                m=popped.q1,
                y_a=popped.y_a,
                y_m=popped.y_q1,
                y_b=popped.y_m,
                L1=L1,
            )
            nodes[next_id] = c1
            next_id += 1

            c2 = IntervalNode(
                node_id=next_id,
                a=popped.m,
                b=popped.b,
                m=popped.q3,
                y_a=popped.y_m,
                y_m=popped.y_q3,
                y_b=popped.y_b,
                L1=L1,
            )
            nodes[next_id] = c2
            next_id += 1

            push_active(c1)
            push_active(c2)
            log_u_tot, log_l_tot, log_z_tot = compute_totals()
            if record_trace:
                trace.append(
                    {
                        "n_evals": float(n_evals),
                        "log_z": log_z_tot + f_ref,
                        "log_u": log_u_tot + f_ref,
                        "log_l": log_l_tot + f_ref,
                    }
                )
            continue

        # Decide whether to perform a restrained 5-point nested upgrade or standard bisection
        lh = L1 * popped.h
        is_local_peak = (popped.y_m > popped.y_a) and (popped.y_m > popped.y_b)
        is_primary_mass = popped.log_u >= (log_z_tot - upgrade_peak_margin)
        has_upgrade_quota = (
            (n_evals - n_pts_init) >= min_explore_evals_before_upgrade
            and (2 * (n_upgrades + 1) <= max_upgrade_evals)
        )
        allow_upgrade = (
            is_local_peak
            and is_primary_mass
            and (lh <= upgrade_lh_thresh)
            and has_upgrade_quota
        )

        q1 = 0.5 * (popped.a + popped.m)
        q3 = 0.5 * (popped.m + popped.b)
        y_q1 = eval_shifted(q1)
        y_q3 = eval_shifted(q3)

        if allow_upgrade:
            popped.is_5pt = True
            popped.upgraded_ever = True
            popped.q1 = q1
            popped.q3 = q3
            popped.y_q1 = y_q1
            popped.y_q3 = y_q3
            popped.recompute()
            n_upgrades += 1
            upgraded_records.append((popped.node_id, (popped.a, popped.b), popped.cv_fallback))
            push_active(popped)
        else:
            popped.active = False
            c1 = IntervalNode(
                node_id=next_id,
                a=popped.a,
                b=popped.m,
                m=q1,
                y_a=popped.y_a,
                y_m=y_q1,
                y_b=popped.y_m,
                L1=L1,
            )
            nodes[next_id] = c1
            next_id += 1

            c2 = IntervalNode(
                node_id=next_id,
                a=popped.m,
                b=popped.b,
                m=q3,
                y_a=popped.y_m,
                y_m=y_q3,
                y_b=popped.y_b,
                L1=L1,
            )
            nodes[next_id] = c2
            next_id += 1

            push_active(c1)
            push_active(c2)

        log_u_tot, log_l_tot, log_z_tot = compute_totals()
        if record_trace:
            trace.append(
                {
                    "n_evals": float(n_evals),
                    "log_z": log_z_tot + f_ref,
                    "log_u": log_u_tot + f_ref,
                    "log_l": log_l_tot + f_ref,
                }
            )

    # Compute 5-point upgrade waste rate:
    # An upgrade is considered wasted if CV fell back OR its final sub-domain contributes < 1e-3 of Z_tot
    n_wasted_upgrades = 0
    active_leaves = [nd for nd in nodes.values() if nd.active]
    for _, (ua, ub), fell_back in upgraded_records:
        if fell_back:
            n_wasted_upgrades += 1
            continue
        sub_zs = [nd.log_z for nd in active_leaves if nd.a >= ua - 1e-15 and nd.b <= ub + 1e-15]
        sub_log_z = logsumexp_values(sub_zs)
        if sub_log_z < log_z_tot + math.log(1e-3):
            n_wasted_upgrades += 1

    upgrade_waste_rate = (n_wasted_upgrades / n_upgrades) if n_upgrades > 0 else 0.0

    return {
        "log_z": log_z_tot + f_ref,
        "log_u": log_u_tot + f_ref,
        "log_l": log_l_tot + f_ref,
        "f_ref": f_ref,
        "n_evals": n_evals,
        "n_intervals": len(active_leaves),
        "n_upgrades": n_upgrades,
        "n_wasted_upgrades": n_wasted_upgrades,
        "upgrade_waste_rate": upgrade_waste_rate,
        "n_wakeups": n_wakeups,
        "trace": trace,
    }
