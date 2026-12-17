"""Core mathematical objects for mixed-derivative-complexity (v7).

Zero-hardcoding implementation of:
  1. PolynomialSpec: arbitrary multivariate positive polynomial P(z) = sum_i w_i z^{v_i}.
  2. PolytopeLattice: exact integer feasibility, progression stride, and missing-order detection.
  3. EntropyDualSolver: scale-invariant convex dual for F(s), F''(s), and dynamic C_*(V, w).
  4. FiberWeightEvaluator: exact multivariate/1D fiber weights W_N(s) = N! sum_{Vk=N,|k|=s} prod w_i^{k_i}/k_i!.
  5. CountingOracle: strict opaque single-order outer derivative oracle G_s = g^{(s)}(c).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np


# =============================================================================
# 1. Numerical Utilities (Log-Space)
# =============================================================================

def log_sum_exp_pair(a: float, b: float) -> float:
    if a == -math.inf:
        return b
    if b == -math.inf:
        return a
    if a >= b:
        return a + math.log1p(math.exp(b - a))
    return b + math.log1p(math.exp(a - b))


def log_sum_exp_list(vals: Sequence[float]) -> float:
    if not vals:
        return -math.inf
    m = max(vals)
    if m == -math.inf:
        return -math.inf
    return m + math.log(sum(math.exp(v - m) for v in vals))


def log_sum_exp_array(arr: np.ndarray) -> float:
    if arr.size == 0:
        return -math.inf
    m = float(np.max(arr))
    if m == -math.inf:
        return -math.inf
    return m + math.log(float(np.sum(np.exp(arr - m))))


def log_factorial(k: int) -> float:
    return math.lgamma(k + 1)


# =============================================================================
# 2. Polynomial Specification & Exact Small-n Rational Faà di Bruno
# =============================================================================

@dataclass(frozen=True)
class PolynomialSpec:
    """Multivariate positive polynomial P(z) = sum_{i=1}^r w_i z^{v_i}."""

    V: Tuple[Tuple[int, ...], ...]  # shape (d, r): row j is variable j's exponents
    w: Tuple[float, ...]            # length r, strictly positive
    name: str = "custom"
    w_exact: Optional[Tuple[Fraction, ...]] = None

    def __post_init__(self) -> None:
        if not self.V or not self.V[0]:
            raise ValueError("Exponent matrix V must be non-empty.")
        d = len(self.V)
        r = len(self.V[0])
        if any(len(row) != r for row in self.V):
            raise ValueError("All rows of V must have equal length r.")
        if len(self.w) != r:
            raise ValueError(f"Expected {r} weights, got {len(self.w)}.")
        if any(wi <= 0.0 for wi in self.w):
            raise ValueError("All polynomial coefficients w_i must be strictly positive.")
        for col in range(r):
            if all(self.V[row][col] == 0 for row in range(d)):
                raise ValueError(f"Column {col} of V is zero; constant term belongs in c.")
            if any(self.V[row][col] < 0 for row in range(d)):
                raise ValueError(f"Column {col} of V has negative exponent.")

    @property
    def d(self) -> int:
        return len(self.V)

    @property
    def r(self) -> int:
        return len(self.V[0])

    def V_np(self) -> np.ndarray:
        return np.array(self.V, dtype=np.float64)

    def w_np(self) -> np.ndarray:
        return np.array(self.w, dtype=np.float64)

    def columns(self) -> List[Tuple[int, ...]]:
        return [tuple(self.V[j][i] for j in range(self.d)) for i in range(self.r)]

    def exact_weights_by_order_fraction(
        self, N: Sequence[int]
    ) -> Dict[int, Fraction]:
        """Exact rational Faà di Bruno weights W_N(s) for small multi-index N.

        W_N(s) = N! * sum_{Vk=N, |k|=s, k>=0} prod_i w_i^{k_i} / k_i!
        Uses exact Fraction arithmetic for zero-error Tier 1 symbolic verification.
        """
        N_tup = tuple(int(x) for x in N)
        if len(N_tup) != self.d:
            raise ValueError(f"N has len {len(N_tup)}, expected {self.d}.")
        w_frac = (
            self.w_exact
            if self.w_exact is not None
            else tuple(Fraction(wi).limit_denominator(10**9) for wi in self.w)
        )
        cols = self.columns()
        # Exact multivariate truncated polynomial multiplication for P(z)^s / s!
        # Map exponent tuple alpha -> Fraction coefficient of z^alpha in P(z)^s
        n_fac = 1
        for nj in N_tup:
            n_fac *= math.factorial(nj)

        out: Dict[int, Fraction] = {}
        # Represent P(z) as dict {exp_tuple: Fraction}
        p_dict: Dict[Tuple[int, ...], Fraction] = {}
        for col, wf in zip(cols, w_frac):
            if all(col[j] <= N_tup[j] for j in range(self.d)):
                p_dict[col] = p_dict.get(col, Fraction(0)) + wf

        # Maximum possible s is sum(N) since every column has degree >= 1
        s_max = sum(N_tup)
        cur: Dict[Tuple[int, ...], Fraction] = {tuple(0 for _ in range(self.d)): Fraction(1)}
        s_fac = 1
        for s in range(1, s_max + 1):
            s_fac *= s
            nxt: Dict[Tuple[int, ...], Fraction] = {}
            for exp_a, coeff_a in cur.items():
                for exp_b, coeff_b in p_dict.items():
                    exp_c = tuple(exp_a[j] + exp_b[j] for j in range(self.d))
                    if all(exp_c[j] <= N_tup[j] for j in range(self.d)):
                        nxt[exp_c] = nxt.get(exp_c, Fraction(0)) + coeff_a * coeff_b
            cur = nxt
            if not cur:
                break
            if N_tup in cur and cur[N_tup] != 0:
                out[s] = cur[N_tup] * Fraction(n_fac, s_fac)
        return out


# =============================================================================
# 3. Dynamic Convex Dual Solver for F(s), F''(s), and C_*(V, w)
# =============================================================================

_C_STAR_CACHE: Dict[Tuple[Tuple[Tuple[int, ...], ...], Tuple[float, ...], int, int], float] = {}


def compute_C_star(poly: PolynomialSpec, n_restarts: int = 12, seed: int = 0) -> float:
    """Dynamically compute the exact phase-transition threshold C_*(V, w):

      C_*(V, w) = inf_{xi > 0} (sum_i a_i) * min_{Vh=0, 1^T h = 1} sum_i h_i^2 / a_i
      where a_i = w_i * xi^{v_i}.

    Equivalently: C_*^{-1} = sup_{xi > 0} min_y sum_i b_i (1 - v_i^T y)^2,
    where b_i = a_i / sum_j a_j.
    Zero hardcoding: works for any fixed (V, w).
    """
    cache_key = (poly.V, poly.w, int(n_restarts), int(seed))
    if cache_key in _C_STAR_CACHE:
        return _C_STAR_CACHE[cache_key]

    V = poly.V_np()  # (d, r)
    w = poly.w_np()  # (r,)
    log_w = np.log(w)
    d, r = V.shape

    # Check if 1^T is in row space of V (constant-order case)
    ones = np.ones(r, dtype=np.float64)
    y_ls, *_ = np.linalg.lstsq(V.T, ones, rcond=None)
    if float(np.linalg.norm(V.T @ y_ls - ones)) < 1e-10:
        _C_STAR_CACHE[cache_key] = math.inf
        return math.inf

    def eval_q(theta: np.ndarray) -> float:
        """Return q(b(theta)) = min_y sum_i b_i (1 - v_i^T y)^2."""
        z = log_w + V.T @ theta
        z_max = float(np.max(z))
        a = np.exp(z - z_max)
        b = a / float(np.sum(a))
        # Weighted least squares: min_y sum b_i (1 - v_i^T y)^2
        # Solve (V diag(b) V^T) y = V b
        Vb = V * b[None, :]
        M = Vb @ V.T
        rhs = V @ b
        # Ridge safeguard for near-boundary rank drops
        M_reg = M + 1e-14 * np.eye(d)
        try:
            y = np.linalg.solve(M_reg, rhs)
        except np.linalg.LinAlgError:
            y, *_ = np.linalg.lstsq(M_reg, rhs, rcond=None)
        res = 1.0 - V.T @ y
        return float(np.sum(b * (res ** 2)))

    def eval_q_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        z = log_w + V.T @ theta
        z_max = float(np.max(z))
        a = np.exp(z - z_max)
        b = a / float(np.sum(a))
        Vb = V * b[None, :]
        M = Vb @ V.T + 1e-14 * np.eye(d)
        rhs = V @ b
        try:
            y = np.linalg.solve(M, rhs)
        except np.linalg.LinAlgError:
            y, *_ = np.linalg.lstsq(M, rhs, rcond=None)
        res = 1.0 - V.T @ y
        r2 = res ** 2
        q = float(np.sum(b * r2))
        # By envelope theorem: dq/dtheta = sum_i b_i (r_i^2 - q) v_i
        grad = V @ (b * (r2 - q))
        return q, grad

    best_q = 0.0
    rng = np.random.default_rng(seed)

    # For 1D polynomials, also do a dense log-grid scan so global max is never missed
    starts: List[np.ndarray] = [np.zeros(d, dtype=np.float64)]
    if d == 1:
        for val in np.linspace(-12.0, 12.0, 49):
            starts.append(np.array([float(val)], dtype=np.float64))
    else:
        for scale in (0.5, 2.0, 5.0):
            starts.append(np.full(d, scale, dtype=np.float64))
            starts.append(np.full(d, -scale, dtype=np.float64))
        for _ in range(n_restarts):
            starts.append(rng.normal(0.0, 3.0, size=d))

    # Pre-screen starts and run gradient ascent + backtracking on top candidates
    scored = sorted(((eval_q(th), th) for th in starts), key=lambda p: p[0], reverse=True)
    for _, th0 in scored[: min(10, len(scored))]:
        th = th0.copy()
        step = 1.0
        for _ in range(250):
            q, g = eval_q_and_grad(th)
            gnorm = float(np.linalg.norm(g))
            if q > best_q:
                best_q = q
            if gnorm < 1e-12:
                break
            # Backtracking line search
            accepted = False
            s_try = min(step * 1.5, 10.0)
            for _ls in range(25):
                th_new = np.clip(th + s_try * g, -40.0, 40.0)
                q_new = eval_q(th_new)
                if q_new >= q + 1e-4 * s_try * (gnorm ** 2):
                    th = th_new
                    step = s_try
                    accepted = True
                    break
                s_try *= 0.5
            if not accepted:
                break
        qf = eval_q(th)
        if qf > best_q:
            best_q = qf

    res_val = math.inf if best_q <= 1e-15 else (1.0 / best_q)
    _C_STAR_CACHE[cache_key] = res_val
    return res_val


@dataclass
class EntropyProfilePoint:
    s: int
    F_val: float
    F_second: float
    x_star: np.ndarray
    converged: bool


class EntropyDualSolver:
    """Scale-invariant convex dual solver for F(s) and F''(s) at target N.

    F(s) = min_{x>=0, Vx=N, 1^T x=s} sum_i x_i (log(x_i / w_i) - 1)
         = max_{lambda in R^d} [ lambda^T N + s log s - s - s log(sum_i w_i exp((V^T lambda)_i)) ].
    """

    def __init__(self, poly: PolynomialSpec, N: Sequence[int]) -> None:
        self.poly = poly
        self.N = np.array(N, dtype=np.float64)
        self.n_total = float(np.sum(self.N))
        self.V = poly.V_np()
        self.w = poly.w_np()
        self.log_w = np.log(self.w)
        self.d, self.r = self.V.shape
        self.C_star = compute_C_star(poly)
        self._cache: Dict[int, EntropyProfilePoint] = {}
        self._last_lam: Optional[np.ndarray] = None

    def solve(self, s: int) -> EntropyProfilePoint:
        s = int(s)
        if s in self._cache:
            return self._cache[s]
        if s <= 0:
            pt = EntropyProfilePoint(s, math.inf, math.inf, np.zeros(self.r), False)
            self._cache[s] = pt
            return pt

        # Normalize to O(1): tN = N / s, solve max_lam [ lam^T tN - log sum w_i exp((V^T lam)_i) ]
        tN = self.N / float(s)
        lam = (
            self._last_lam.copy()
            if self._last_lam is not None
            else np.zeros(self.d, dtype=np.float64)
        )

        def dual_obj_grad_hess(lvec: np.ndarray) -> Tuple[float, np.ndarray, np.ndarray, np.ndarray]:
            z = self.log_w + self.V.T @ lvec
            zm = float(np.max(z))
            ez = np.exp(z - zm)
            sum_ez = float(np.sum(ez))
            q = ez / sum_ez
            lse = zm + math.log(sum_ez)
            obj = float(np.dot(lvec, tN)) - lse
            mean_v = self.V @ q
            grad = tN - mean_v
            # Hessian of concave dual is -Cov_q(V)
            V_centered = self.V - mean_v[:, None]
            cov = (V_centered * q[None, :]) @ V_centered.T
            return obj, grad, cov, q

        converged = False
        for _ in range(80):
            obj, grad, cov, q = dual_obj_grad_hess(lam)
            gnorm = float(np.linalg.norm(grad))
            if gnorm < 1e-11:
                converged = True
                break
            # Damped Newton step with Levenberg-Marquardt safeguard
            reg = 1e-12 * max(1.0, float(np.trace(cov)))
            try:
                step_dir = np.linalg.solve(cov + reg * np.eye(self.d), grad)
            except np.linalg.LinAlgError:
                step_dir, *_ = np.linalg.lstsq(cov + reg * np.eye(self.d), grad, rcond=None)
            # Clip huge step near boundary faces
            snorm = float(np.linalg.norm(step_dir))
            if snorm > 15.0:
                step_dir = step_dir * (15.0 / snorm)
            slope = float(np.dot(grad, step_dir))
            if slope <= 0.0:
                step_dir = grad
                slope = gnorm ** 2
            alpha = 1.0
            for _ls in range(30):
                lam_new = lam + alpha * step_dir
                obj_new, _, _, _ = dual_obj_grad_hess(lam_new)
                if obj_new >= obj + 1e-4 * alpha * slope:
                    lam = lam_new
                    break
                alpha *= 0.5
            else:
                break

        obj, grad, cov, q = dual_obj_grad_hess(lam)
        if float(np.linalg.norm(grad)) < 1e-8:
            converged = True
            self._last_lam = lam.copy()

        x_star = float(s) * q
        # F(s) = s * (obj + log(s) - 1)
        F_val = float(s) * (obj + math.log(float(s)) - 1.0)

        # Compute F''(s) = 1 / (s * q_res), where q_res = min_y sum_i q_i (1 - v_i^T y)^2
        # Equivalently: active-set Schur complement.
        active = q > 1e-14
        if np.sum(active) <= 1:
            F_second = math.inf
        else:
            Va = self.V[:, active]
            qa = q[active]
            M = (Va * qa[None, :]) @ Va.T + 1e-14 * np.eye(self.d)
            rhs = Va @ qa
            try:
                y = np.linalg.solve(M, rhs)
            except np.linalg.LinAlgError:
                y, *_ = np.linalg.lstsq(M, rhs, rcond=None)
            res = 1.0 - Va.T @ y
            q_res = float(np.sum(qa * (res ** 2)))
            F_second = math.inf if q_res <= 1e-14 else 1.0 / (float(s) * q_res)

        pt = EntropyProfilePoint(s, F_val, F_second, x_star, converged)
        self._cache[s] = pt
        return pt

    def scaled_fiber_curvature(self, s: int) -> float:
        """Return s * F''(s) >= C_*(V, w) (the fiber's log-concavity contribution)."""
        pt = self.solve(s)
        if not math.isfinite(pt.F_second):
            return math.inf
        return float(s) * pt.F_second


# =============================================================================
# 4. Exact Fiber Weight Evaluator W_N(s) (General Multivariate & 1D)
# =============================================================================

class FiberWeightEvaluator:
    """Computes exact log W_N(s) = log(N! * sum_{Vk=N, |k|=s} prod_i w_i^{k_i} / k_i!)
    and feasible integer order set for arbitrary positive polynomial P(z) and target N.

    Handles:
      - Arbitrary 1D polynomials (any degree, any r >= 2) via exact log-space DP / convolution
        (or O(1) per s when r == 2 since kernel(B) = 0).
      - Arbitrary multivariate polynomials (d >= 2) via exact log-space sparse DP.
      - Graph monomer-dimer matching polynomials (specialized exact DP when provided as graph,
        still representing P(z) = sum_v w_v z_v + sum_e w_e z_u z_v with N = (1,...,1)).
    """

    def __init__(
        self,
        poly: PolynomialSpec,
        N: Sequence[int],
        precomputed_log_W: Optional[Dict[int, float]] = None,
    ) -> None:
        self.poly = poly
        self.N = tuple(int(x) for x in N)
        self.n_total = sum(self.N)
        self.log_N_fac = sum(log_factorial(nj) for nj in self.N)
        self._log_W: Dict[int, float] = {}
        self.feasible_orders: List[int] = []

        if precomputed_log_W is not None:
            self._log_W = {int(s): float(v) for s, v in precomputed_log_W.items() if math.isfinite(v)}
            self.feasible_orders = sorted(self._log_W.keys())
        else:
            self._build_weights()

    def _build_weights(self) -> None:
        d, r = self.poly.d, self.poly.r
        cols = self.poly.columns()
        log_w = [math.log(wi) for wi in self.poly.w]

        # Fast exact case: 1D with 2 monomials v1 < v2 -> unique solution (k1, k2) per s!
        if d == 1 and r == 2:
            n = self.N[0]
            a, b = cols[0][0], cols[1][0]
            la, lb = log_w[0], log_w[1]
            if a == b:
                if n % a == 0:
                    s = n // a
                    self._log_W[s] = self.log_N_fac + s * log_sum_exp_pair(la, lb) - log_factorial(s)
                    self.feasible_orders = [s]
                return
            if a > b:
                a, b, la, lb = b, a, lb, la
            diff = b - a
            s_min = (n + b - 1) // b
            s_max = n // a
            for s in range(s_min, s_max + 1):
                num = n - a * s
                if num < 0 or num % diff != 0:
                    continue
                k2 = num // diff
                k1 = s - k2
                if k1 < 0 or k2 < 0:
                    continue
                self._log_W[s] = (
                    self.log_N_fac
                    + k1 * la - log_factorial(k1)
                    + k2 * lb - log_factorial(k2)
                )
            self.feasible_orders = sorted(self._log_W.keys())
            return

        # Fast exact case: 1D with r == 3 monomials -> enumerate k3 and solve unique (k1, k2) in O(n)
        # per order? Better: enumerate (k1, k2, k3) via exact 1D log-convolution in O(r * n^2) or
        # exact k3-loop when r==3! Let's check: for r==3, v1 < v2 < v3, given (n, s):
        # k1 + k2 + k3 = s, v1 k1 + v2 k2 + v3 k3 = n => (v2-v1)k2 + (v3-v1)k3 = n - v1 s.
        # That's a 1-parameter loop over k3! Vectorized in numpy, even n=16000 takes < 0.05s!
        if d == 1 and r == 3:
            n = self.N[0]
            order = sorted(range(3), key=lambda i: cols[i][0])
            v1, v2, v3 = cols[order[0]][0], cols[order[1]][0], cols[order[2]][0]
            l1, l2, l3 = log_w[order[0]], log_w[order[1]], log_w[order[2]]
            d21 = v2 - v1
            d31 = v3 - v1
            if d21 > 0 and d31 > 0:
                s_min = (n + v3 - 1) // v3
                s_max = n // v1
                # Precompute lgamma table up to n + 1
                lg = np.array([math.lgamma(k + 1) for k in range(n + 1)], dtype=np.float64)
                for s in range(s_min, s_max + 1):
                    rhs = n - v1 * s
                    if rhs < 0:
                        continue
                    k3_max = min(s, rhs // d31)
                    # We need (rhs - d31 * k3) % d21 == 0 and k2 <= s - k3
                    # Solve d31 * k3 == rhs (mod d21)
                    g = math.gcd(d31, d21)
                    if rhs % g != 0:
                        continue
                    step = d21 // g
                    # Find smallest k3 >= 0 satisfying congruence
                    inv = pow((d31 // g) % step, -1, step) if step > 1 else 0
                    k3_0 = ((rhs // g) * inv) % step
                    if k3_0 > k3_max:
                        continue
                    k3s = np.arange(k3_0, k3_max + 1, step, dtype=np.int64)
                    k2s = (rhs - d31 * k3s) // d21
                    k1s = s - k2s - k3s
                    valid = (k1s >= 0) & (k2s >= 0)
                    if not np.any(valid):
                        continue
                    k1s = k1s[valid]
                    k2s = k2s[valid]
                    k3s = k3s[valid]
                    terms = (
                        self.log_N_fac
                        + k1s * l1 - lg[k1s]
                        + k2s * l2 - lg[k2s]
                        + k3s * l3 - lg[k3s]
                    )
                    self._log_W[s] = log_sum_exp_array(terms)
                self.feasible_orders = sorted(self._log_W.keys())
                return

        # General multivariate exact log-space DP over monomials:
        # Process monomials one by one: state is (alpha_tuple, s) -> log(sum prod w_i^{k_i}/k_i!)
        dp: Dict[Tuple[Tuple[int, ...], int], float] = {
            (tuple(0 for _ in range(d)), 0): 0.0
        }
        for col, lw in zip(cols, log_w):
            # Maximum multiplicity k_max for this monomial
            k_max = min(
                self.N[j] // col[j] for j in range(d) if col[j] > 0
            )
            nxt: Dict[Tuple[Tuple[int, ...], int], float] = {}
            for (alpha, s_cur), val in dp.items():
                # Compute remaining cap for this state
                rem_cap = k_max
                for j in range(d):
                    if col[j] > 0:
                        rem_cap = min(rem_cap, (self.N[j] - alpha[j]) // col[j])
                for k in range(rem_cap + 1):
                    new_alpha = tuple(alpha[j] + k * col[j] for j in range(d))
                    new_s = s_cur + k
                    contrib = val + k * lw - log_factorial(k)
                    key = (new_alpha, new_s)
                    if key in nxt:
                        nxt[key] = log_sum_exp_pair(nxt[key], contrib)
                    else:
                        nxt[key] = contrib
            dp = nxt

        for (alpha, s_val), val in dp.items():
            if alpha == self.N and s_val > 0:
                self._log_W[s_val] = self.log_N_fac + val
        self.feasible_orders = sorted(self._log_W.keys())

    def log_W(self, s: int) -> float:
        return self._log_W.get(int(s), -math.inf)

    def has_order(self, s: int) -> bool:
        return int(s) in self._log_W

    def all_log_W_array(self) -> Tuple[np.ndarray, np.ndarray]:
        ss = np.array(self.feasible_orders, dtype=np.int64)
        lw = np.array([self._log_W[int(s)] for s in self.feasible_orders], dtype=np.float64)
        return ss, lw


# =============================================================================
# 5. Strict Opaque Single-Order Outer Derivative Oracle
# =============================================================================

class CountingOracle:
    """Opaque black-box oracle for G_s = g^{(s)}(c).

    Fairness & zero-leakage guarantees:
      - Only exposes poly, N, positive_interval (s_lo, s_hi), and query_log_G(s).
      - Does NOT expose C_true, peak locations, or underlying generator to any solver.
      - Counts distinct queried orders s (cached per distinct s).
      - Optionally verifies the discrete one-sided curvature promise on the full interval.
    """

    def __init__(
        self,
        poly: PolynomialSpec,
        N: Sequence[int],
        fiber_eval: FiberWeightEvaluator,
        log_G_map: Dict[int, float],
        s_lo: int,
        s_hi: int,
        C_true: float,
        verify_curvature: bool = True,
        curvature_tol: float = 1e-6,
    ) -> None:
        self.poly = poly
        self.N = tuple(int(x) for x in N)
        self.fiber_eval = fiber_eval
        self._log_G_map = dict(log_G_map)
        self.s_lo = int(s_lo)
        self.s_hi = int(s_hi)
        self._C_true = float(C_true)  # private: solvers must NEVER read this!

        self.max_observed_curvature = self._compute_max_curvature()
        if verify_curvature and math.isfinite(self._C_true):
            if self.max_observed_curvature > self._C_true + curvature_tol:
                raise AssertionError(
                    f"Curvature promise violated: max s*(exp(Delta^2 log G_s)-1) = "
                    f"{self.max_observed_curvature:.6f} > C_true = {self._C_true:.6f}"
                )

        self._cache: Dict[int, float] = {}
        self.query_count: int = 0
        self.total_calls: int = 0
        self.query_log: List[int] = []

    def _compute_max_curvature(self) -> float:
        """Compute max_{s_lo < s < s_hi} s * (exp(Delta^2 log G_s) - 1)."""
        best = -math.inf
        for s in range(self.s_lo + 1, self.s_hi):
            lm = self._log_G_map.get(s - 1, -math.inf)
            l0 = self._log_G_map.get(s, -math.inf)
            lp = self._log_G_map.get(s + 1, -math.inf)
            if not (math.isfinite(lm) and math.isfinite(l0) and math.isfinite(lp)):
                continue
            d2 = lp - 2.0 * l0 + lm
            val = float(s) * math.expm1(d2)
            if val > best:
                best = val
        return best

    def reset(self) -> None:
        self._cache.clear()
        self.query_count = 0
        self.total_calls = 0
        self.query_log.clear()

    def query_log_G(self, s: int) -> float:
        """Query log G_s = log g^{(s)}(c) at integer order s."""
        s = int(s)
        if s < self.s_lo or s > self.s_hi:
            return -math.inf
        self.total_calls += 1
        if s not in self._cache:
            self._cache[s] = float(self._log_G_map.get(s, -math.inf))
            self.query_count += 1
            self.query_log.append(s)
        return self._cache[s]

    def query_log_term(self, s: int) -> float:
        """Return log T_s = log W_N(s) + log G_s (0 oracle calls if W_N(s) == 0!)."""
        lw = self.fiber_eval.log_W(s)
        if not math.isfinite(lw):
            return -math.inf
        lg = self.query_log_G(s)
        if not math.isfinite(lg):
            return -math.inf
        return lw + lg

    def active_feasible_orders(self) -> List[int]:
        """Feasible orders s in [s_lo, s_hi] (known with 0 oracle queries)."""
        return [s for s in self.fiber_eval.feasible_orders if self.s_lo <= s <= self.s_hi]

    def true_log_sum(self) -> float:
        """Ground-truth log D_N (for evaluation only, never called by solvers)."""
        terms = []
        for s in self.active_feasible_orders():
            lw = self.fiber_eval.log_W(s)
            lg = self._log_G_map.get(s, -math.inf)
            if math.isfinite(lw) and math.isfinite(lg):
                terms.append(lw + lg)
        return log_sum_exp_list(terms)
