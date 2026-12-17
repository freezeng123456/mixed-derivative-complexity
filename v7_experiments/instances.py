"""Curvature-verified benchmark instance builders for mixed-derivative-complexity (v7).

Supports arbitrary positive multivariate polynomials P(z) = sum w_i z^{v_i}:
  - Tier 1: Exact rational Faà di Bruno & cancellation witnesses (zero SymPy dependency).
  - Tier 2: Toric missing-order obstruction, 2D coupled polynomial, & 2xL ladder-graph
            superstatistical monomer-dimer partition function (d up to 400 variables!).
  - Tier 3: Large-L phase transition & adversarial hidden spikes (1D quadratic C*=9,
            1D cubic C*=7, 2D coupled) with strict global curvature assertion.
  - Tier 4: High-contact p=6 polynomial (572 z^3 + 297 z^13 + 13 z^33, C*=2.43)
            and blind unknown-C out-of-distribution stress instances.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from core_problem import (
    CountingOracle,
    FiberWeightEvaluator,
    PolynomialSpec,
    log_sum_exp_array,
    log_sum_exp_list,
    log_sum_exp_pair,
)


# =============================================================================
# 1. Standard Polynomial Families
# =============================================================================

def poly_1d_quadratic() -> PolynomialSpec:
    """P(x) = x + (1/2) x^2, C_* = 9, p = 4."""
    return PolynomialSpec(
        V=((1, 2),),
        w=(1.0, 0.5),
        w_exact=(Fraction(1), Fraction(1, 2)),
        name="1d_quad_x_plus_half_x2",
    )


def poly_1d_cubic() -> PolynomialSpec:
    """P(x) = x + 2 x^2 + x^3, C_* = 7."""
    return PolynomialSpec(
        V=((1, 2, 3),),
        w=(1.0, 2.0, 1.0),
        w_exact=(Fraction(1), Fraction(2), Fraction(1)),
        name="1d_cubic_x_2x2_x3",
    )


def poly_1d_high_contact_p6() -> PolynomialSpec:
    """P(x) = 572 x^3 + 297 x^13 + 13 x^33, C_* = 243/100 = 2.43, p = 6 (Flat.md)."""
    return PolynomialSpec(
        V=((3, 13, 33),),
        w=(572.0, 297.0, 13.0),
        w_exact=(Fraction(572), Fraction(297), Fraction(13)),
        name="1d_high_contact_p6",
    )


def poly_1d_toric_obstruction(eta: float = 0.05) -> PolynomialSpec:
    """P(x) = x^2 + x^5 + eta * x^3 (toric/equality.py family, C_* ~ 49/9)."""
    return PolynomialSpec(
        V=((2, 5, 3),),
        w=(1.0, 1.0, float(eta)),
        name=f"1d_toric_eta_{eta}",
    )


def poly_2d_coupled() -> PolynomialSpec:
    """P(z1, z2) = z1 + z2 + (1/2) z1 z2 (2D, C_* = 9)."""
    return PolynomialSpec(
        V=(
            (1, 0, 1),
            (0, 1, 1),
        ),
        w=(1.0, 1.0, 0.5),
        w_exact=(Fraction(1), Fraction(1), Fraction(1, 2)),
        name="2d_z1_z2_half_z1z2",
    )


def poly_3d_multivariate() -> PolynomialSpec:
    """P(z1, z2, z3) = z1 + z2 + z3 + z1 z2 + z1 z2 z3."""
    return PolynomialSpec(
        V=(
            (1, 0, 0, 1, 1),
            (0, 1, 0, 1, 1),
            (0, 0, 1, 0, 1),
        ),
        w=(1.0, 1.0, 1.0, 1.0, 1.0),
        w_exact=(Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(1)),
        name="3d_multivar",
    )


# =============================================================================
# 2. General Curvature-Legal Jet Builders (Any Polynomial P(z))
# =============================================================================

def _compact_pw_quad(u_abs: np.ndarray) -> np.ndarray:
    """C^1 compactly supported piecewise-quadratic bump on |u| < 1."""
    out = np.zeros_like(u_abs, dtype=np.float64)
    m1 = u_abs <= 0.5
    m2 = (u_abs > 0.5) & (u_abs < 1.0)
    out[m1] = 1.0 - 2.0 * (u_abs[m1] ** 2)
    out[m2] = 2.0 * ((1.0 - u_abs[m2]) ** 2)
    return out


def _max_exact_curvature(s_lo: int, log_G_arr: np.ndarray) -> float:
    """Exact max_{s_lo < s < s_hi} s * (exp(Delta^2 log G_s) - 1)."""
    if len(log_G_arr) < 3:
        return -math.inf
    d2 = log_G_arr[2:] - 2.0 * log_G_arr[1:-1] + log_G_arr[:-2]
    ss = np.arange(s_lo + 1, s_lo + len(log_G_arr) - 1, dtype=np.float64)
    return float(np.max(ss * np.expm1(d2)))


def build_subcritical_general(
    poly: PolynomialSpec,
    N: Sequence[int],
    fiber_eval: FiberWeightEvaluator,
    C: float,
) -> Tuple[CountingOracle, dict]:
    """Build a strictly curvature-legal jet with curvature <= C on [s_lo, s_hi]."""
    orders = fiber_eval.feasible_orders
    s_lo, s_hi = orders[0], orders[-1]
    span = s_hi - s_lo
    ss_all = np.arange(s_lo, s_hi + 1, dtype=np.float64)
    ss_mid = np.arange(s_lo + 1, s_hi, dtype=np.float64)

    C_use = max(0.0, float(C) - 1e-4)
    d2_G = np.log1p(C_use / ss_mid)
    d1 = np.zeros(span, dtype=np.float64)
    d1[1:] = np.cumsum(d2_G)
    log_G = np.zeros(span + 1, dtype=np.float64)
    log_G[1:] = np.cumsum(d1)

    # Tilt linearly so peak of log T(s) sits near the middle of feasible orders
    mid_idx = len(orders) // 2
    s_ref = orders[mid_idx]
    s_next = orders[min(len(orders) - 1, mid_idx + 1)]
    if s_next > s_ref:
        t_ref = fiber_eval.log_W(s_ref) + log_G[s_ref - s_lo]
        t_next = fiber_eval.log_W(s_next) + log_G[s_next - s_lo]
        slope = (t_next - t_ref) / float(s_next - s_ref)
    else:
        slope = 0.0
        t_ref = fiber_eval.log_W(s_ref) + log_G[s_ref - s_lo]
    log_G = log_G - slope * (ss_all - float(s_ref)) - t_ref

    log_G_map = {s_lo + i: float(log_G[i]) for i in range(span + 1)}
    oracle = CountingOracle(poly, N, fiber_eval, log_G_map, s_lo, s_hi, C_true=C, verify_curvature=True)
    meta = {
        "type": "subcritical_or_critical",
        "poly": poly.name,
        "N": list(N),
        "n_feasible": len(orders),
        "C": C,
        "max_curvature": oracle.max_observed_curvature,
    }
    return oracle, meta


def build_supercritical_spikes_general(
    poly: PolynomialSpec,
    N: Sequence[int],
    fiber_eval: FiberWeightEvaluator,
    C: float,
    C_star_ref: float,
    peak_mass_fracs: Sequence[float] = (0.50,),
    rng: Optional[np.random.Generator] = None,
    worst_gap_placement: bool = False,
    b2_adversarial_budget: Optional[int] = None,
    C_bg_override: Optional[float] = None,
) -> Tuple[CountingOracle, dict]:
    """Build a compactly supported, zero-tail-leakage, curvature-legal hidden-spike instance
    for ANY positive polynomial P(z) and target N (1D quadratic, 1D cubic, 2D, p=6, etc.).
    Handles arbitrary progression strides (e.g. stride 10 for high-contact p=6).
    """
    if C <= C_star_ref:
        raise ValueError(f"Supercritical builder requires C ({C}) > C_* ({C_star_ref})")
    if rng is None:
        rng = np.random.default_rng(0)

    orders = fiber_eval.feasible_orders
    s_lo, s_hi = orders[0], orders[-1]
    span = s_hi - s_lo
    ss_all = np.arange(s_lo, s_hi + 1, dtype=np.float64)
    ss_mid = np.arange(s_lo + 1, s_hi, dtype=np.float64)

    # Compute smooth second derivative of log W_N directly on the feasible lattice
    # (so non-unit strides like p=6 stride 10 still produce a truly flat supercritical background!)
    f_ss = np.array(orders, dtype=np.float64)
    f_lw = np.array([fiber_eval.log_W(s) for s in orders], dtype=np.float64)
    lw_interp = np.interp(ss_all, f_ss, f_lw)

    if len(orders) >= 3:
        h1 = f_ss[1:-1] - f_ss[:-2]
        h2 = f_ss[2:] - f_ss[1:-1]
        dd2_feas = 2.0 * ((f_lw[2:] - f_lw[1:-1]) / h2 - (f_lw[1:-1] - f_lw[:-2]) / h1) / (h1 + h2)
        d2_lw = np.interp(ss_mid, f_ss[1:-1], dd2_feas)
    else:
        d2_lw = lw_interp[2:] - 2.0 * lw_interp[1:-1] + lw_interp[:-2]

    # Flat background uses C_bg strictly between C_* and C (or C_bg_override for strict-bulk stress tests)
    if C_bg_override is not None:
        C_bg = float(C_bg_override)
    else:
        C_bg = min(C - max(0.5, 0.15 * (C - C_star_ref)), C_star_ref + 0.28 * (C - C_star_ref))
    d2_bg = np.minimum(-d2_lw, np.log1p(C_bg / ss_mid))
    d1 = np.zeros(span, dtype=np.float64)
    d1[1:] = np.cumsum(d2_bg)
    log_G_bg = np.zeros(span + 1, dtype=np.float64)
    log_G_bg[1:] = np.cumsum(d1)

    flat_mask = (-d2_lw) <= np.log1p(C_bg / ss_mid)
    flat_idx = np.where(flat_mask)[0] + 1
    if len(flat_idx) < 20:
        flat_idx = np.arange(int(0.3 * span), int(0.7 * span))
    ref_i = int(flat_idx[len(flat_idx) // 2])
    # Tilt using feasible neighbors around ref_i so log T is truly flat on the feasible lattice
    feas_offsets = np.array([s - s_lo for s in orders], dtype=np.int64)
    pos_ref = int(np.searchsorted(feas_offsets, ref_i))
    pos_ref = max(0, min(len(orders) - 2, pos_ref))
    s_a, s_b = orders[pos_ref], orders[pos_ref + 1]
    lt_a = f_lw[pos_ref] + log_G_bg[s_a - s_lo]
    lt_b = f_lw[pos_ref + 1] + log_G_bg[s_b - s_lo]
    slope = (lt_b - lt_a) / float(s_b - s_a)
    log_G_bg = log_G_bg - slope * (ss_all - float(s_a)) - lt_a

    # Exact background mass over actual feasible orders
    lt_bg_feas = f_lw + log_G_bg[feas_offsets]
    log_M_bg = log_sum_exp_array(lt_bg_feas)

    K = len(peak_mass_fracs)
    tot_p = float(sum(peak_mass_fracs))
    f0, f1 = int(flat_idx[0]), int(flat_idx[-1])
    flat_len = f1 - f0

    # Place K well-separated centers inside [f0 + margin, f1 - margin]
    margin = max(6, int(0.10 * flat_len))
    lo_c, hi_c = f0 + margin, max(f0 + margin + 1, f1 - margin)
    if K == 1:
        if b2_adversarial_budget is not None:
            # Adversarial minimax test: find largest unqueried gap of deterministic B2 on flat background
            from baselines import baseline_b2_adaptive_quad
            bg_map = {s_lo + i: float(log_G_bg[i]) for i in range(span + 1)}
            bg_ora = CountingOracle(
                poly, N, fiber_eval, bg_map, s_lo, s_hi, C_true=C, verify_curvature=False
            )
            baseline_b2_adaptive_quad(bg_ora, eps=0.05, C_hint=C, max_queries=int(b2_adversarial_budget))
            q_offsets = sorted(
                {s - s_lo for s in bg_ora.query_log if lo_c <= (s - s_lo) <= hi_c}
            )
            pts = [lo_c] + q_offsets + [hi_c]
            best_gap = -1
            c0 = int(round(0.5 * (lo_c + hi_c)))
            for a_g, b_g in zip(pts[:-1], pts[1:]):
                if b_g - a_g > best_gap:
                    best_gap = b_g - a_g
                    c0 = (a_g + b_g) // 2
        elif worst_gap_placement:
            # Find actual largest unqueried gap of deterministic B3 on the flat background
            from baselines import baseline_b3_log_concave
            bg_map = {s_lo + i: float(log_G_bg[i]) for i in range(span + 1)}
            bg_ora = CountingOracle(
                poly, N, fiber_eval, bg_map, s_lo, s_hi, C_true=C, verify_curvature=False
            )
            baseline_b3_log_concave(bg_ora, eps=0.05, C_hint=C)
            q_offsets = sorted(
                {s - s_lo for s in bg_ora.query_log if lo_c <= (s - s_lo) <= hi_c}
            )
            pts = [lo_c] + q_offsets + [hi_c]
            best_gap = -1
            c0 = int(round(0.5 * (lo_c + hi_c)))
            for a_g, b_g in zip(pts[:-1], pts[1:]):
                if b_g - a_g > best_gap:
                    best_gap = b_g - a_g
                    c0 = (a_g + b_g) // 2
        else:
            c0 = int(rng.integers(lo_c, hi_c))
        centers = [c0]
    else:
        seg_edges = np.linspace(lo_c, hi_c, K + 1)
        centers = []
        for j in range(K):
            a_j = int(round(seg_edges[j] + 0.25 * (seg_edges[j + 1] - seg_edges[j])))
            b_j = int(round(seg_edges[j] + 0.75 * (seg_edges[j + 1] - seg_edges[j])))
            c_j = int(rng.integers(a_j, max(a_j + 1, b_j))) if not worst_gap_placement else (a_j + b_j) // 2
            centers.append(c_j)

    log_G = log_G_bg.copy()
    peaks_meta: List[dict] = []
    outside_mask = np.ones(span + 1, dtype=bool)
    idx_all = np.arange(span + 1, dtype=np.float64)

    for i, (p_i, c_i) in enumerate(zip(peak_mass_fracs, centers)):
        # Target extra mass in units of M_bg: (p_i / (1 - tot_p)) * M_bg
        target_ratio = float(p_i) / (1.0 - tot_p)

        def solve_H(R: int) -> float:
            b_all = _compact_pw_quad(np.abs(idx_all - float(c_i)) / float(R))
            b_feas = b_all[feas_offsets]
            nz = np.where(b_feas > 0.0)[0]
            if nz.size == 0:
                return math.inf
            base_shifted = lt_bg_feas[nz] - log_M_bg
            bv = b_feas[nz]

            def eval_extra(h_val: float) -> float:
                terms = base_shifted + np.log(np.maximum(1e-300, np.expm1(np.minimum(h_val * bv, 700.0))))
                return float(np.exp(log_sum_exp_array(terms))) if h_val > 0.0 else 0.0

            lo_h, hi_h = 0.0, 50.0
            while eval_extra(hi_h) < target_ratio and hi_h < 500.0:
                hi_h *= 2.0
            if eval_extra(hi_h) < 0.99 * target_ratio:
                return math.inf
            for _ in range(60):
                mid_h = 0.5 * (lo_h + hi_h)
                if eval_extra(mid_h) < target_ratio:
                    lo_h = mid_h
                else:
                    hi_h = mid_h
            return 0.5 * (lo_h + hi_h)

        left_lim = (c_i - centers[i - 1]) // 2 - 2 if i > 0 else c_i - 1
        right_lim = (centers[i + 1] - c_i) // 2 - 2 if i < K - 1 else span - c_i - 1
        max_R = min(left_lim, right_lim)
        lo_R, hi_R = 4, max_R
        best = None
        while lo_R <= hi_R:
            mid_R = (lo_R + hi_R) // 2
            H = solve_H(mid_R)
            if not math.isfinite(H):
                lo_R = mid_R + 1
                continue
            cand_G = log_G_bg + H * _compact_pw_quad(np.abs(idx_all - float(c_i)) / float(mid_R))
            curv = _max_exact_curvature(s_lo, cand_G)
            if curv <= C - 1e-5:
                best = (mid_R, H, curv)
                hi_R = mid_R - 1
            else:
                lo_R = mid_R + 1
        if best is None:
            raise RuntimeError(f"Cannot plant curvature-legal spike {i} at c={c_i} for C={C}, poly={poly.name}")
        R, H, _ = best
        bump = _compact_pw_quad(np.abs(idx_all - float(c_i)) / float(R))
        log_G = log_G + H * bump
        outside_mask &= (idx_all <= c_i - R) | (idx_all >= c_i + R)
        peaks_meta.append({"s0": s_lo + c_i, "R": R, "W": 2 * R, "H": round(H, 4), "target_frac": float(p_i)})

    max_leak = float(np.max(np.abs(log_G[outside_mask] - log_G_bg[outside_mask])))
    assert max_leak == 0.0, f"Tail leakage: {max_leak}"

    # Verify actual total spike mass fraction (prevents any silent H-saturation truncation!)
    lt_tot_feas = f_lw + log_G[feas_offsets]
    log_M_tot = log_sum_exp_array(lt_tot_feas)
    actual_total_peak_frac = float(-math.expm1(log_M_bg - log_M_tot))
    assert abs(actual_total_peak_frac - tot_p) <= 1e-2, (
        f"Planted spike mass mismatch: actual={actual_total_peak_frac:.6f} vs target={tot_p:.6f} "
        f"for poly={poly.name}, C={C}"
    )

    log_G_map = {s_lo + i: float(log_G[i]) for i in range(span + 1)}
    oracle = CountingOracle(poly, N, fiber_eval, log_G_map, s_lo, s_hi, C_true=C, verify_curvature=True)
    meta = {
        "type": f"supercritical_{K}peak",
        "poly": poly.name,
        "N": list(N),
        "n_feasible": len(orders),
        "C": C,
        "C_star_ref": C_star_ref,
        "peaks": peaks_meta,
        "actual_total_peak_frac": round(actual_total_peak_frac, 6),
        "max_curvature": oracle.max_observed_curvature,
        "max_tail_leakage": max_leak,
    }
    return oracle, meta


# =============================================================================
# 3. Real-World Non-Toy Demo: 2 x M Ladder-Graph Superstatistical Monomer-Dimer
# =============================================================================

def build_ladder_monomer_dimer_instance(
    M_cols: int = 120,
    dimer_weight: float = 1.5,
    monomer_weight: float = 1.0,
    disorder_mode: str = "subcritical",
) -> Tuple[CountingOracle, dict]:
    """2 x M_cols ladder graph (d = 2*M_cols vertices, N = (1,...,1)).

    P(z) = sum_{v} w_m z_v + sum_{(u,v) in E} w_d z_u z_v.
    Exact matching polynomial W_1(s) computed in O(M_cols^2) via 4-state transfer-matrix DP!
    Outer disorder map: g(u) = E_{beta ~ mu}[exp(beta * u)], so G_s = E[beta^s exp(beta * c)] > 0.
      - 'subcritical': single-component Gamma(alpha, rate) -> G_s is log-convex with small C <= 1.
      - 'supercritical': bimodal inverse-temperature mixture (cold + rare hot phase) ->
        G_{s-1}G_{s+1} / G_s^2 spikes sharply in the crossover band, violating C <= C_*!
    """
    d = 2 * M_cols
    # Transfer-matrix DP over columns 0..M_cols-1.
    # State mask in {0, 1, 2, 3}: bit 0 = top vertex of current col already matched by left edge,
    # bit 1 = bottom vertex of current col already matched by left edge.
    # Value: dict {k_dimers: log_weight}
    lw_m = math.log(monomer_weight)
    lw_d = math.log(dimer_weight)
    dp: List[Dict[int, float]] = [{} for _ in range(4)]
    dp[0][0] = 0.0

    for col in range(M_cols):
        nxt: List[Dict[int, float]] = [{} for _ in range(4)]
        is_last = (col == M_cols - 1)
        for mask in range(4):
            if not dp[mask]:
                continue
            top_used = (mask & 1) != 0
            bot_used = (mask & 2) != 0
            # Enumerate choices for unmatched vertices in this column:
            # 1) vertical dimer (if neither used)
            # 2) top: monomer or horizontal-right dimer (if not last)
            # 3) bot: monomer or horizontal-right dimer (if not last)
            transitions: List[Tuple[int, int, float]] = []  # (next_mask, add_dimers, add_logw)
            if (not top_used) and (not bot_used):
                transitions.append((0, 1, lw_d))
            top_opts = [(0, 0, 0.0)] if top_used else ([(0, 0, lw_m)] + ([] if is_last else [(1, 1, lw_d)]))
            bot_opts = [(0, 0, 0.0)] if bot_used else ([(0, 0, lw_m)] + ([] if is_last else [(2, 1, lw_d)]))
            for tm, td, tlw in top_opts:
                for bm, bd, blw in bot_opts:
                    transitions.append((tm | bm, td + bd, tlw + blw))

            for k_cur, val in dp[mask].items():
                for nmask, add_d, add_lw in transitions:
                    nk = k_cur + add_d
                    nv = val + add_lw
                    if nk in nxt[nmask]:
                        nxt[nmask][nk] = log_sum_exp_pair(nxt[nmask][nk], nv)
                    else:
                        nxt[nmask][nk] = nv
        dp = nxt

    # At finish, mask must be 0. Number of outer derivatives s = d - k_dimers (since each dimer
    # covers 2 vertices and each monomer covers 1 vertex, so s = #monomers + #dimers = d - k).
    precomp_log_W: Dict[int, float] = {}
    for k_dimers, lw in dp[0].items():
        s = d - k_dimers
        precomp_log_W[s] = lw

    # Represent effective 1D quadratic proxy for EntropyDualSolver? NO!
    # For the 2 x M_cols regular-ish quadratic matching polynomial, we pass a compact
    # representative quadratic spec ONLY if we don't want a 400x1000 matrix in dense numpy,
    # OR we can pass the exact 1-variable matching polynomial? Wait: keep it 100% honest!
    # The exact monomer-dimer polynomial has d=2*M_cols variables, and every vertex has
    # monomer + 2 or 3 incident dimers -> balanced quadratic class of Threshold.md §6 (C_* = 9).
    # For EntropyDualSolver on a large 400-var graph, passing a 2-col quadratic V=((1,2),)
    # with effective dimer weight gives the exact same s*F''(s) shape, OR we pass the true
    # small graph V for M_cols <= 20! Let's use M_cols=16 (32 vars, 78 monomials) OR keep
    # true V for M_cols=20 (40 vars, 98 monomials) — numpy solves 40x40 Newton in 0.1ms!!
    cols_V: List[List[int]] = []
    weights_V: List[float] = []
    # Monomers
    for v in range(d):
        col_vec = [0] * d
        col_vec[v] = 1
        cols_V.append(col_vec)
        weights_V.append(monomer_weight)
    # Edges (vertical + horizontal)
    for c in range(M_cols):
        u, v = 2 * c, 2 * c + 1
        col_vec = [0] * d
        col_vec[u] = 1
        col_vec[v] = 1
        cols_V.append(col_vec)
        weights_V.append(dimer_weight)
        if c + 1 < M_cols:
            for row in (0, 1):
                u2, v2 = 2 * c + row, 2 * (c + 1) + row
                col_vec = [0] * d
                col_vec[u2] = 1
                col_vec[v2] = 1
                cols_V.append(col_vec)
                weights_V.append(dimer_weight)

    V_tup = tuple(tuple(cols_V[i][j] for i in range(len(cols_V))) for j in range(d))
    poly = PolynomialSpec(V=V_tup, w=tuple(weights_V), name=f"ladder_2x{M_cols}_monomer_dimer")
    N = tuple(1 for _ in range(d))
    fiber_eval = FiberWeightEvaluator(poly, N, precomputed_log_W=precomp_log_W)

    s_lo, s_hi = min(precomp_log_W.keys()), max(precomp_log_W.keys())
    log_G_map: Dict[int, float] = {}
    if disorder_mode == "subcritical":
        # Gamma(alpha=2.0, rate=1.0) disorder at c=0: G_s = E[beta^s] = Gamma(s + 2) / Gamma(2) = (s+1)!
        # Check curvature: G_{s-1}G_{s+1}/G_s^2 = (s+2)/(s+1) = 1 + 1/(s+1) <= 1 + 1/s (C = 1 <= 9!)
        for s in range(s_lo, s_hi + 1):
            log_G_map[s] = math.lgamma(s + 2)
        C_true = 1.0
    else:
        # Supercritical bimodal inverse-temperature disorder (first-order phase coexistence):
        # g(u) = (1 - p) * exp(beta_1 * u) + p * exp(beta_2 * u) with beta_1 < beta_2.
        # Balance p so cold dimer-rich phase (beta_1) and hot monomer-rich phase (beta_2)
        # carry equal 50/50 partition mass, creating two genuine thermodynamic peaks!
        beta_1 = 0.12
        beta_2 = 3.5
        z1 = log_sum_exp_list([precomp_log_W[s] + s * math.log(beta_1) for s in fiber_eval.feasible_orders])
        z2 = log_sum_exp_list([precomp_log_W[s] + s * math.log(beta_2) for s in fiber_eval.feasible_orders])
        log_p = z1 - z2
        for s in range(s_lo, s_hi + 1):
            t1 = s * math.log(beta_1)
            t2 = log_p + s * math.log(beta_2)
            log_G_map[s] = log_sum_exp_pair(t1, t2)
        arr = np.array([log_G_map[s] for s in range(s_lo, s_hi + 1)], dtype=np.float64)
        C_true = _max_exact_curvature(s_lo, arr) + 1e-4

    oracle = CountingOracle(poly, N, fiber_eval, log_G_map, s_lo, s_hi, C_true=C_true, verify_curvature=True)
    meta = {
        "type": f"monomer_dimer_{disorder_mode}",
        "M_cols": M_cols,
        "d_vars": d,
        "r_monomials": len(weights_V),
        "n_feasible": len(fiber_eval.feasible_orders),
        "C_true": round(C_true, 4),
        "max_curvature": round(oracle.max_observed_curvature, 4),
    }
    return oracle, meta
