"""Same-oracle, zero-leakage baseline suite (B0-B5) for mixed-derivative-complexity v7.

Every baseline accesses the outer derivatives ONLY through CountingOracle.query_log_G(s)
and CountingOracle.query_log_term(s), with zero access to C_true, peak locations, or g's closure.

Baselines:
  B0: exact_faa_di_bruno      - Full enumeration over all feasible orders s (ground truth, Theta(L)).
  B1: saddle_fixed_grid       - Non-adaptive fixed grid over feasible orders + log-linear trapezoid.
  B2: adaptive_quad_exact_W   - Strong deterministic max-heap adaptive Simpson quadrature on log T(s).
  B3: log_concave_tercile     - Subcritical deterministic golden-section + outward dyadic panels.
  B4: importance_mc_saddle    - Randomized importance sampling MC using prior fiber weights W_N(s).
  B5: v3_scalar_quadratic     - Frozen v3 estimator adapter (1D x + x^2/2 only; N/A elsewhere).
"""

from __future__ import annotations

import heapq
import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from core_problem import (
    CountingOracle,
    log_sum_exp_list,
    log_sum_exp_pair,
)


# =============================================================================
# Discrete Log-Linear & Log-Quadratic Panel Helpers (Index-Space over Feasible Orders)
# =============================================================================

def log_linear_discrete_sum_idx(
    u: int, v: int, lu: float, lv: float, include_right: bool = False
) -> float:
    """Exact log of sum_{i=u}^{v-1} exp(linear_interp(i)) (or up to v if include_right)."""
    n_pts = (v - u + 1) if include_right else (v - u)
    if n_pts <= 0:
        return -math.inf
    if n_pts == 1:
        return lu if not include_right else (lv if u == v else lu)
    if not (math.isfinite(lu) or math.isfinite(lv)):
        return -math.inf
    if not math.isfinite(lu):
        return lv if include_right else -math.inf
    if not math.isfinite(lv):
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


def log_quad_discrete_sum_idx(
    u: int,
    m: int,
    v: int,
    lu: float,
    lm: float,
    lv: float,
    exclude_left: bool = False,
) -> float:
    """Exact log-sum of exp(q(i)) for quadratic q through (u, lu), (m, lm), (v, lv).

    Covers i in [u+1, v] if exclude_left else [u, v-1], using 0 extra oracle queries.
    """
    start = u + 1 if exclude_left else u
    end = v if exclude_left else v - 1
    n_pts = end - start + 1
    if n_pts <= 0:
        return -math.inf
    if n_pts == 1:
        return lv if exclude_left else lu
    if not (math.isfinite(lu) and math.isfinite(lm) and math.isfinite(lv)):
        # Fall back to piecewise log-linear on finite halves
        left_s = log_linear_discrete_sum_idx(u, m, lu, lm, include_right=False)
        right_s = log_linear_discrete_sum_idx(m, v, lm, lv, include_right=exclude_left)
        if exclude_left and u < m:
            # Remove u from left_s if u was finite
            left_s = log_linear_discrete_sum_idx(u + 1, m, lu + (lm - lu) / max(1, m - u), lm, include_right=False) if math.isfinite(lu) and math.isfinite(lm) else -math.inf
        return log_sum_exp_pair(left_s, right_s)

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

    iknots = np.unique(np.round(np.linspace(start, end, 33)).astype(np.int64))
    xs = (iknots - m).astype(np.float64)
    qs = (a * xs + b) * xs + lm
    acc = -math.inf
    n_seg = len(iknots) - 1
    for i in range(n_seg):
        seg = log_linear_discrete_sum_idx(
            int(iknots[i]),
            int(iknots[i + 1]),
            float(qs[i]),
            float(qs[i + 1]),
            include_right=(i == n_seg - 1),
        )
        acc = log_sum_exp_pair(acc, seg)
    return acc


def _discrete_golden_section_max_orders(
    oracle: CountingOracle,
    orders: Sequence[int],
    lo: int,
    hi: int,
) -> Tuple[int, float]:
    """Discrete golden-section search for max log T(orders[i]) on index interval [lo, hi]."""
    inv_phi = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = int(lo), int(hi)
    if a >= b:
        return a, oracle.query_log_term(orders[a])

    c = b - int(round(inv_phi * (b - a)))
    d = a + int(round(inv_phi * (b - a)))
    if c == d:
        c = max(a, c - 1)
        d = min(b, d + 1)
    fc = oracle.query_log_term(orders[c])
    fd = oracle.query_log_term(orders[d])

    while b - a > 3:
        if fc < fd:
            a = c
            c = d
            fc = fd
            d = a + int(round(inv_phi * (b - a)))
            if d == c:
                d = min(b, c + 1)
            fd = oracle.query_log_term(orders[d])
        else:
            b = d
            d = c
            fd = fc
            c = b - int(round(inv_phi * (b - a)))
            if c == d:
                c = max(a, d - 1)
            fc = oracle.query_log_term(orders[c])

    best_i = a
    best_v = oracle.query_log_term(orders[a])
    for i in range(a + 1, b + 1):
        vi = oracle.query_log_term(orders[i])
        if vi > best_v:
            best_v = vi
            best_i = i
    return best_i, best_v


def _adaptive_panel_log_sum_orders(
    oracle: CountingOracle,
    orders: Sequence[int],
    u: int,
    v: int,
    lu: float,
    lv: float,
    eps: float,
    log_ref_scale: float,
    exclude_left: bool = False,
    max_depth: int = 20,
) -> float:
    """Quadratic log-panel integrator over index range [u, v] of `orders`."""
    if v <= u:
        return -math.inf
    if v == u + 1:
        return lv if exclude_left else lu
    if v == u + 2:
        lm = oracle.query_log_term(orders[u + 1])
        return log_sum_exp_pair(lm, lv) if exclude_left else log_sum_exp_pair(lu, lm)

    m = (u + v) // 2
    lm = oracle.query_log_term(orders[m])
    t = (m - u) / float(v - u)
    if math.isfinite(lu) and math.isfinite(lv) and math.isfinite(lm):
        lin_m = lu + t * (lv - lu)
        curv_err = abs(lm - lin_m)
    else:
        curv_err = math.inf

    quad_est = log_quad_discrete_sum_idx(u, m, v, lu, lm, lv, exclude_left=exclude_left)
    panel_tol = max(2e-4, 1.5 * eps)
    is_significant = quad_est > log_ref_scale + math.log(max(1e-12, eps)) - 5.0

    if max_depth <= 0 or curv_err <= panel_tol or not is_significant:
        return quad_est

    s_left = _adaptive_panel_log_sum_orders(
        oracle, orders, u, m, lu, lm, eps, log_ref_scale, exclude_left=exclude_left, max_depth=max_depth - 1
    )
    s_right = _adaptive_panel_log_sum_orders(
        oracle, orders, m, v, lm, lv, eps, log_ref_scale, exclude_left=exclude_left, max_depth=max_depth - 1
    )
    return log_sum_exp_pair(s_left, s_right)


def integrate_dyadic_outward_orders(
    oracle: CountingOracle,
    orders: Sequence[int],
    i_peak: int,
    l_peak: float,
    direction: int,
    bound: int,
    eps: float,
    stop_on_valley: bool = False,
    stop_on_flat: bool = False,
    flat_tol: float = 1e-4,
) -> Tuple[float, int, bool]:
    """Outward dyadic quadratic-log panel integrator along feasible `orders`."""
    L = len(orders)
    tail_cutoff = l_peak - math.log(max(2.0, float(L)) / max(1e-6, eps)) - 5.5
    panels: List[float] = []

    curr = i_peak
    l_curr = l_peak
    step = 1
    furthest = i_peak
    hit_flat = False

    while curr != bound:
        nxt = min(curr + step, bound) if direction > 0 else max(curr - step, bound)
        l_nxt = oracle.query_log_term(orders[nxt])

        if stop_on_valley and l_nxt > l_curr + 1e-9:
            a_v, b_v = (curr, nxt) if direction > 0 else (nxt, curr)
            while b_v - a_v > 2:
                m1 = a_v + (b_v - a_v) // 3
                m2 = b_v - (b_v - a_v) // 3
                if oracle.query_log_term(orders[m1]) <= oracle.query_log_term(orders[m2]):
                    b_v = m2
                else:
                    a_v = m1
            valley_i = min(range(a_v, b_v + 1), key=lambda idx: oracle.query_log_term(orders[idx]))
            if valley_i != curr:
                l_val = oracle.query_log_term(orders[valley_i])
                if direction > 0 and valley_i > curr:
                    panels.append(
                        _adaptive_panel_log_sum_orders(
                            oracle, orders, curr, valley_i, l_curr, l_val, eps, l_peak, exclude_left=True
                        )
                    )
                elif direction < 0 and valley_i < curr:
                    panels.append(
                        _adaptive_panel_log_sum_orders(
                            oracle, orders, valley_i, curr, l_val, l_curr, eps, l_peak, exclude_left=False
                        )
                    )
                furthest = valley_i
            break

        if stop_on_flat and l_curr < l_peak - 0.35 and abs(l_nxt - l_curr) <= flat_tol:
            mid = (curr + nxt) // 2
            l_mid = oracle.query_log_term(orders[mid]) if (mid != curr and mid != nxt) else l_nxt
            if abs(l_mid - l_curr) <= flat_tol and abs(l_nxt - l_mid) <= flat_tol:
                hit_flat = True
                break

        if direction > 0:
            panels.append(
                _adaptive_panel_log_sum_orders(
                    oracle, orders, curr, nxt, l_curr, l_nxt, eps, l_peak, exclude_left=True
                )
            )
        else:
            panels.append(
                _adaptive_panel_log_sum_orders(
                    oracle, orders, nxt, curr, l_nxt, l_curr, eps, l_peak, exclude_left=False
                )
            )

        furthest = nxt
        curr = nxt
        l_curr = l_nxt

        if l_curr < tail_cutoff and (not stop_on_valley or l_curr < l_peak - 2.0):
            break

        step *= 2

    return log_sum_exp_list(panels), furthest, hit_flat


# =============================================================================
# B0: Exact Faà di Bruno Enumeration (Ground Truth & Theta(L) Ceiling)
# =============================================================================

def baseline_b0_exact(
    oracle: CountingOracle,
    eps: float = 0.05,
    C_hint: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
) -> float:
    orders = oracle.active_feasible_orders()
    if not orders:
        return -math.inf
    vals = [oracle.query_log_term(s) for s in orders]
    return log_sum_exp_list(vals)


# =============================================================================
# B1: Non-Adaptive Fixed Grid over Feasible Orders
# =============================================================================

def baseline_b1_fixed_grid(
    oracle: CountingOracle,
    eps: float = 0.05,
    C_hint: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
    max_queries: Optional[int] = None,
) -> float:
    """Non-adaptive equispaced grid of M points over feasible orders + log-linear sum."""
    orders = oracle.active_feasible_orders()
    M_tot = len(orders)
    if M_tot == 0:
        return -math.inf
    if max_queries is None:
        # Classical deterministic supercritical rate: ceil(1.5 * sqrt(L / eps))
        M = int(math.ceil(1.5 * math.sqrt(float(M_tot) / max(1e-4, eps))))
    else:
        M = int(max_queries)
    M = max(2, min(M, M_tot))
    if M >= M_tot:
        return log_sum_exp_list([oracle.query_log_term(s) for s in orders])

    idxs = np.unique(np.round(np.linspace(0, M_tot - 1, M)).astype(np.int64))
    ls = [oracle.query_log_term(orders[int(i)]) for i in idxs]
    segs = []
    for j in range(len(idxs) - 1):
        segs.append(
            log_linear_discrete_sum_idx(
                int(idxs[j]),
                int(idxs[j + 1]),
                ls[j],
                ls[j + 1],
                include_right=(j == len(idxs) - 2),
            )
        )
    return log_sum_exp_list(segs)


# =============================================================================
# B2: Strong Deterministic Max-Heap Adaptive Quadratic/Simpson Quadrature
# =============================================================================

def baseline_b2_adaptive_quad(
    oracle: CountingOracle,
    eps: float = 0.05,
    C_hint: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
    max_queries: Optional[int] = None,
    n_init: Optional[int] = None,
) -> float:
    """Discrete max-heap adaptive Simpson/quadratic quadrature directly on true log T(orders[i])."""
    orders = oracle.active_feasible_orders()
    M_tot = len(orders)
    if M_tot == 0:
        return -math.inf
    if M_tot <= 32:
        return log_sum_exp_list([oracle.query_log_term(s) for s in orders])

    if max_queries is None:
        # Budget scales as O(sqrt(L / eps)) capped reasonably
        budget = max(64, int(math.ceil(2.5 * math.sqrt(float(M_tot) / max(1e-4, eps)))))
    else:
        budget = max(16, int(max_queries))
    budget = min(budget, M_tot)

    # Start with a fair budget-scaled coarse grid (default scales with budget, configurable for ablations)
    if n_init is None:
        n_init_use = min(max(17, budget // 3), max(5, budget // 2), 65)
    else:
        n_init_use = min(int(n_init), max(5, budget // 2))
    n_init = n_init_use
    init_idx = list(np.unique(np.round(np.linspace(0, M_tot - 1, n_init)).astype(np.int64)))
    vals: Dict[int, float] = {}

    def get_v(idx: int) -> float:
        if idx not in vals:
            vals[idx] = oracle.query_log_term(orders[idx])
        return vals[idx]

    # Priority queue items: (-priority_log_err, u, m, v, lu, lm, lv, quad_log, is_rightmost)
    # Use log-scale error priority so it works across arbitrary log magnitudes without overflow!
    heap: List[Tuple[float, int, int, int, float, float, float, float, bool]] = []

    def push_panel(u: int, v: int, is_rightmost: bool) -> None:
        lu, lv = get_v(u), get_v(v)
        if v <= u + 1:
            q_log = log_sum_exp_pair(lu, lv) if (is_rightmost and v == u + 1) else lu
            heapq.heappush(heap, (math.inf, u, u, v, lu, lu, lv, q_log, is_rightmost))
            return
        m = (u + v) // 2
        lm = get_v(m)
        q_log = log_quad_discrete_sum_idx(u, m, v, lu, lm, lv, exclude_left=False)
        if is_rightmost:
            q_log = log_sum_exp_pair(q_log, lv)
        # Compare quadratic panel against two-half log-linear sum
        lin_l = log_linear_discrete_sum_idx(u, m, lu, lm, include_right=False)
        lin_r = log_linear_discrete_sum_idx(m, v, lm, lv, include_right=is_rightmost)
        lin_tot = log_sum_exp_pair(lin_l, lin_r)
        # Log-space discrepancy + mild width bonus to avoid getting stuck on tiny panels
        if math.isfinite(q_log) and math.isfinite(lin_tot):
            mx = max(q_log, lin_tot)
            diff = abs(math.exp(q_log - mx) - math.exp(lin_tot - mx))
            err_log = mx + math.log(diff + 1e-12)
        else:
            err_log = max(lu, lm, lv)
        # If panel is completely flat, still give small width-weighted exploration score
        prio = -(err_log + 0.05 * math.log(float(v - u)))
        heapq.heappush(heap, (prio, u, m, v, lu, lm, lv, q_log, is_rightmost))

    for j in range(len(init_idx) - 1):
        push_panel(int(init_idx[j]), int(init_idx[j + 1]), is_rightmost=(j == len(init_idx) - 2))

    # Subdivide highest-error panel until budget reached or all panels exact
    while heap and oracle.query_count + 2 <= budget:
        prio, u, m, v, lu, lm, lv, q_log, is_rm = heapq.heappop(heap)
        if prio == math.inf:
            heapq.heappush(heap, (prio, u, m, v, lu, lm, lv, q_log, is_rm))
            break
        if v <= u + 2:
            # Cannot meaningfully split further; mark exact and continue to remaining panels
            if v == u + 2:
                exact_p = log_sum_exp_list([lu, lm] + ([lv] if is_rm else []))
                heapq.heappush(heap, (math.inf, u, m, v, lu, lm, lv, exact_p, is_rm))
            else:
                heapq.heappush(heap, (math.inf, u, m, v, lu, lm, lv, q_log, is_rm))
            continue
        push_panel(u, m, is_rightmost=False)
        push_panel(m, v, is_rightmost=is_rm)

    return log_sum_exp_list([item[7] for item in heap])


# =============================================================================
# B3: Pure Subcritical Deterministic Estimator (Golden-Section + Dyadic Panels)
# =============================================================================

def baseline_b3_log_concave(
    oracle: CountingOracle,
    eps: float = 0.05,
    C_hint: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
    bracket: Optional[Tuple[int, int]] = None,
) -> float:
    """Optimal O(log L) deterministic unimodal estimator (assumes C <= C_*)."""
    orders = oracle.active_feasible_orders()
    M_tot = len(orders)
    if M_tot == 0:
        return -math.inf
    if M_tot <= 16:
        return log_sum_exp_list([oracle.query_log_term(s) for s in orders])
    lo, hi = (0, M_tot - 1) if bracket is None else (max(0, bracket[0]), min(M_tot - 1, bracket[1]))
    i_star, l_star = _discrete_golden_section_max_orders(oracle, orders, lo, hi)
    left_log, _, _ = integrate_dyadic_outward_orders(
        oracle, orders, i_star, l_star, direction=-1, bound=0, eps=eps
    )
    right_log, _, _ = integrate_dyadic_outward_orders(
        oracle, orders, i_star, l_star, direction=+1, bound=M_tot - 1, eps=eps
    )
    return log_sum_exp_list([l_star, left_log, right_log])


# =============================================================================
# B4: Prior Importance Sampling Monte Carlo (q(s) proportional to W_N(s))
# =============================================================================

def baseline_b4_importance_mc(
    oracle: CountingOracle,
    eps: float = 0.05,
    C_hint: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
    n_samples: Optional[int] = None,
) -> float:
    """Stratified uniform Horvitz-Thompson Monte Carlo over all feasible orders.

    Spends 100% of its distinct-query budget K across K contiguous strata covering
    the feasible order range (zero wasted duplicate draws), giving an exact unbiased
    estimator of D_N = sum_{i=0}^{M-1} W_N(s_i) G_{s_i}.
    """
    if rng is None:
        rng = np.random.default_rng(0)
    orders = oracle.active_feasible_orders()
    M_tot = len(orders)
    if M_tot == 0:
        return -math.inf

    if n_samples is None:
        K = min(M_tot, max(64, int(math.ceil(2.0 / (eps ** 2)))))
    else:
        K = min(M_tot, max(16, int(n_samples)))

    if K >= M_tot:
        return log_sum_exp_list([oracle.query_log_term(s) for s in orders])

    edges = np.linspace(0, M_tot, K + 1, dtype=np.int64)
    strata_est: List[float] = []
    for j in range(K):
        a, b = int(edges[j]), int(edges[j + 1])
        if b <= a:
            continue
        idx = int(rng.integers(a, b))
        lt = oracle.query_log_term(orders[idx])
        if math.isfinite(lt):
            strata_est.append(lt + math.log(float(b - a)))
    return log_sum_exp_list(strata_est)


# =============================================================================
# B5: Frozen v3 Scalar Quadratic Adapter (1D x + x^2/2 ONLY)
# =============================================================================

def _is_scalar_half_quadratic(oracle: CountingOracle) -> bool:
    p = oracle.poly
    if p.d != 1 or p.r != 2:
        return False
    cols = sorted((p.V[0][i], p.w[i]) for i in range(2))
    return cols[0][0] == 1 and cols[1][0] == 2 and abs(cols[0][1] - 1.0) < 1e-12 and abs(cols[1][1] - 0.5) < 1e-12


def baseline_b5_v3_adapter(
    oracle: CountingOracle,
    eps: float = 0.05,
    C_hint: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
) -> Optional[float]:
    """Direct adapter to frozen v3_experiments/improved_algo.py (1D x + x^2/2 only).

    Returns None ("N/A") on any multivariate, cubic, or non-(x + x^2/2) polynomial,
    honestly exposing v3's structural scope limit.
    """
    if not _is_scalar_half_quadratic(oracle):
        return None
    n = oracle.N[0]
    L = n // 2
    if oracle.s_lo > n - L or oracle.s_hi < n:
        return None

    # Re-use v3's exact algorithm over an adapter object backed by CountingOracle
    # without needing scipy (v3 only used scipy.special.gammaln for vectorized true_log_terms).
    import importlib.util
    import sys
    import types
    from pathlib import Path

    # Shim scipy.special.gammaln using math.lgamma if scipy is absent
    if "scipy" not in sys.modules:
        sc = types.ModuleType("scipy")
        sc_sp = types.ModuleType("scipy.special")
        sc_sp.gammaln = np.vectorize(math.lgamma)
        sc.special = sc_sp
        sys.modules["scipy"] = sc
        sys.modules["scipy.special"] = sc_sp

    v3_path = Path(__file__).resolve().parent.parent / "v3_experiments" / "improved_algo.py"
    if "v3_frozen_mod" not in sys.modules:
        spec = importlib.util.spec_from_file_location("v3_frozen_mod", str(v3_path))
        mod = importlib.util.module_from_spec(spec)
        sys.modules["v3_frozen_mod"] = mod
        spec.loader.exec_module(mod)
    v3_mod = sys.modules["v3_frozen_mod"]

    class _V3OracleAdapter:
        def __init__(self, base_oracle: CountingOracle) -> None:
            self._o = base_oracle
            self.n = base_oracle.N[0]
            self.L = self.n // 2
            self.C = float(C_hint) if C_hint is not None else 0.0

        def eval_log_G(self, k: int) -> float:
            return self._o.query_log_G(self.n - int(k))

        def eval_log_term(self, k: int) -> float:
            return self._o.query_log_term(self.n - int(k))

    adapter = _V3OracleAdapter(oracle)
    return float(v3_mod.estimate_adaptive_v3(adapter, eps=eps, C=C_hint, rng=rng))
