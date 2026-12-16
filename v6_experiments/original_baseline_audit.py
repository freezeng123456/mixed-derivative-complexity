"""Original-problem & baseline audit for v6.1."""
from __future__ import annotations
import os
for _k in ("OPENBLAS", "OMP", "MKL", "NUMEXPR"):
  os.environ.setdefault(f"{_k}_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import heapq, importlib.util as _iu, inspect as _in, json, sys, time, warnings
from math import exp, expm1, isinf, isnan, log
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import logsumexp

BUDGET, N_GRID, SEED = 96, 2000, 42
_P, _T = _in.Parameter, time.perf_counter

def _sf(v):
  try:
    f = float(v)
    return None if isnan(f) or isinf(f) else f
  except Exception: return None

def _rel(est, ref):
  if est is None: return None
  d = est - ref
  return None if d > 50 else (1.0 if d < -50 else abs(expm1(d)))

def _res(ev=None, err=None, t0=None, st="ok", **kw):
  return {"status": st, "evals": ev, "rel_error": _sf(err), "elapsed_s": round(_T() - t0, 6) if t0 else 0.0, **kw}

def _chk(name, cat, thr, act, ok, det):
  return {"name": name, "category": cat, "threshold": thr, "actual": act, "passed": bool(ok), "detail": det}

def _load(name, path):
  if not path.exists(): return None, f"missing:{path.name}"
  try:
    sp = _iu.spec_from_file_location(name, str(path)); mod = _iu.module_from_spec(sp); sys.modules[name] = mod; sp.loader.exec_module(mod)
    return mod, None
  except Exception as e: return None, str(e)

def _microcheck():
  def orders(mons, tgt):
    d, out = len(tgt), set()
    def dfs(rem, i, k):
      if not any(rem):
        if k: out.add(k)
      elif i < len(mons):
        dfs(rem, i + 1, k); m = mons[i]
        if all(m[j] <= rem[j] for j in range(d)):
          dfs(tuple(rem[j] - m[j] for j in range(d)), i, k + 1)
    dfs(tgt, 0, 0)
    return sorted(out)
  cases = [
    ("z1+z2+z1z2,N=(1,1)", [(1, 0), (0, 1), (1, 1)], (1, 1), [1, 2]),
    ("z1+z2+z1z2+z1z2z3,N=(1,1,1)", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 1, 1)], (1, 1, 1), [1, 2, 3]),
    ("z1^2+z2^2+z1z2,N=(2,2)", [(2, 0), (0, 2), (1, 1)], (2, 2), [2]),
  ]
  rows = [{"case": c, "expected": e, "actual": (g := orders(m, t)), "passed": g == e} for c, m, t, e in cases]
  return {"passed": all(r["passed"] for r in rows), "cases": rows}

def _problems():
  xs, p5 = np.linspace(0, 1, N_GRID), [(0.11, -2.0), (0.29, -0.5), (0.51, 0.0), (0.73, -1.2), (0.89, -0.8)]
  specs = [
    ("five_peak_C100", 100.0, lambda x: max(h - 100.0 * abs(x - c) for c, h in p5), [c for c, _ in p5]),
    ("sharp_peak_C400", 400.0, lambda x: -400.0 * abs(x - 0.3713), [0.3713]),
    ("hidden_peak_C250", 250.0, lambda x: max(-4.0 - 25.0 * abs(x - 0.25), -250.0 * abs(x - 0.8137)), [0.25, 0.8137]),
  ]
  out = []
  for name, cv, fn, pts in specs:
    arr = np.array([fn(float(x)) for x in xs])
    with warnings.catch_warnings():
      warnings.simplefilter("ignore")
      val, _ = quad(lambda t: exp(fn(t)), 0, 1, points=pts, epsrel=1e-12)
    out.append({"name": name, "n": N_GRID, "C": cv, "fn": fn, "arr": arr, "rs": float(logsumexp(arr)), "ri": float(log(val))})
  return out

class _Oracle:
  def __init__(self, arr, fn): self.arr, self.n, self.fn, self.q = arr, len(arr), fn, 0
  def __call__(self, idx):
    if np.ndim(idx) == 0:
      self.q += 1
      return float(self.fn(float(idx))) if isinstance(idx, (float, np.floating)) and 0 <= idx <= 1 else float(self.arr[min(max(int(round(idx)), 0), self.n - 1)])
    a = np.asarray(idx); self.q += int(a.size)
    return np.array([self.fn(float(v)) for v in a.ravel()]).reshape(a.shape) if (not np.issubdtype(a.dtype, np.integer) and a.size and np.all((a >= 0) & (a <= 1))) else self.arr[np.clip(np.rint(a).astype(int), 0, self.n - 1)]

def _unpack(r):
  if isinstance(r, (int, float, np.number)): return _sf(r), None
  if isinstance(r, dict): return next((_sf(r[k]) for k in ("log_z", "log_estimate", "estimate", "log_sum", "log_integral", "value") if k in r), None), next((int(r[k]) for k in ("evals", "n_evals", "queries") if k in r and r[k] is not None), None)
  if isinstance(r, (tuple, list)) and r: return _sf(r[0]), (int(r[1]) if len(r) > 1 and isinstance(r[1], (int, np.integer)) else None)
  return _sf(getattr(r, "log_estimate", getattr(r, "estimate", getattr(r, "value", None)))), getattr(r, "queries", getattr(r, "evals", None))

def _call(fn, p):
  ps = list(_in.signature(fn).parameters.values())
  ns = {x.name.lower() for x in ps}
  cont = "a" in ns and "b" in ns and "n" not in ns
  def once(ev):
    ora, kw = _Oracle(p["arr"], p["fn"]), {}
    tbl = {"n": p["n"], "budget": BUDGET, "max_evals": BUDGET, "n_evals": BUDGET, "c_known": p["C"], "c": p["C"], "l1": p["C"], "eps": ev, "tol": ev, "seed": SEED, "rng": np.random.default_rng(SEED), "a": 0.0, "b": 1.0}
    for i, prm in enumerate(ps):
      if prm.kind in (_P.VAR_POSITIONAL, _P.VAR_KEYWORD): continue
      v = ora if i == 0 else tbl.get(prm.name.lower(), _P.empty)
      if v is _P.empty:
        if prm.default is _P.empty: return None, 0, 0.0, prm.name
      else: kw[prm.name] = v
    t0 = _T()
    try:
      est, rep = _unpack(fn(**kw))
      return est, (ora.q or rep), _T() - t0, None
    except Exception as e:
      return None, ora.q, _T() - t0, str(e)
  if (ns & {"budget", "max_evals", "n_evals"}) or not (ns & {"eps", "tol"}):
    est, q, el, err = once(0.05)
    return est, q, cont, el, err
  bu = bo = lerr = None
  for e in (0.02, 0.05, 0.1, 0.2, 0.5, 1.0):
    est, q, el, err = once(e)
    if err or est is None or q is None: lerr = err
    elif q <= BUDGET and (bu is None or q > bu[1]): bu = (est, q, el)
    elif q > BUDGET and (bo is None or q < bo[1]): bo = (est, q, el)
  pk = bu or bo
  return (pk[0], pk[1], cont, pk[2], None) if pk else (None, None, cont, 0.0, lerr)

def _eval_mod(mod, p, fixed=None):
  if not mod or (fixed and not hasattr(mod, fixed)): return _res(st="unavailable")
  cands = [(0, fixed, getattr(mod, fixed))] if fixed else sorted(
    (0 if any(k in n.lower() for k in ("v6", "estimate", "adaptive")) else 50, n, getattr(mod, n))
    for n in dir(mod) if not n.startswith("_") and n not in ("logsumexp_1d", "logsumexp")
    and _in.isfunction(getattr(mod, n, None)) and getattr(getattr(mod, n), "__module__", None) == mod.__name__
  )
  for _, name, fn in cands:
    est, q, cont, el, err = _call(fn, p)
    if err is None and est is not None:
      ref = p["ri"] if (cont or abs(est - p["ri"]) + 1 < abs(est - p["rs"])) else p["rs"]
      return _res(q, _rel(est, ref), None, "ok", entrypoint=name, elapsed_s=round(el, 6))
  return _res(st="error")

def _baselines(p):
  fn, ri = p["fn"], p["ri"]
  t0, (nd, wt), ed = _T(), np.polynomial.legendre.leggauss(8), np.linspace(0, 1, 13)
  gl = sum(0.5 * (b - a) * float(np.sum(wt * np.exp([fn(float(x)) for x in (0.5 * (b - a) * nd + 0.5 * (a + b))]))) for a, b in zip(ed[:-1], ed[1:]))
  b_gl = _res(96, _rel(log(gl) if gl > 0 else None, ri), t0)
  t0, q = _T(), [0]
  with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    vq, _ = quad(lambda x: (q.__setitem__(0, q[0] + 1), exp(fn(float(x))))[1], 0, 1, limit=2)
  b_gk = _res(q[0], _rel(log(vq) if vq > 0 else None, ri), t0)
  t0, ca, hp, e8 = _T(), {}, [], np.linspace(0, 1, 9)
  def fs(x):
    k = round(x, 12)
    if k not in ca: ca[k] = exp(fn(x))
    return ca[k]
  def push(a, b, fa, fm, fb):
    s = (b - a) * (fa + 4 * fm + fb) / 6
    heapq.heappush(hp, (-(abs(s - 0.5 * (b - a) * (0.5 * fa + fm + 0.5 * fb)) + 1e-12 * (b - a)), a, b, fa, fm, fb, s))
  for a, b in zip(e8[:-1], e8[1:]): push(float(a), float(b), fs(float(a)), fs(0.5 * float(a + b)), fs(float(b)))
  while hp and len(ca) + 2 <= BUDGET:
    _, a, b, fa, fm, fb, _ = heapq.heappop(hp); m = 0.5 * (a + b)
    push(a, m, fa, fs(0.5 * (a + m)), fm); push(m, b, fm, fs(0.5 * (m + b)), fb)
  tot = sum(it[6] for it in hp)
  return {"gauss_legendre_96": b_gl, "adaptive_gk_quad96": b_gk, "adaptive_simpson_96": _res(len(ca), _rel(log(tot) if tot > 0 else None, ri), t0)}

def _audit_original_symbolic():
  import math
  from fractions import Fraction
  import sympy as sp

  t_sym = _T()
  z1, z2, z3, c, x = sp.symbols("z1 z2 z3 c x")
  g = sp.Function("g")
  Pq = x + sp.Rational(1, 2) * x**2

  # 1. Exact symbolic Faa di Bruno identities
  P2 = z1 + z2 + sp.Rational(1, 2) * z1 * z2
  sym_d2 = sp.expand(sp.diff(g(c + P2), z1, 2, z2, 2).subs({z1: 0, z2: 0}))
  fdb_d2 = sum(sp.diff(P2**s, z1, 2, z2, 2).subs({z1: 0, z2: 0}) / sp.factorial(s) * sp.Derivative(g(c), (c, s)) for s in range(1, 5))
  ok_2d = bool(sp.simplify(sym_d2 - fdb_d2) == 0)

  P3 = z1 + z2 + z3 + z1 * z2 + z1 * z2 * z3
  sym_d3 = sp.expand(sp.diff(g(c + P3), z1, z2, z3).subs({z1: 0, z2: 0, z3: 0}))
  fdb_d3 = sum(sp.diff(P3**s, z1, z2, z3).subs({z1: 0, z2: 0, z3: 0}) / sp.factorial(s) * sp.Derivative(g(c), (c, s)) for s in range(1, 4))
  ok_3d = bool(sp.simplify(sym_d3 - fdb_d3) == 0)

  n_sym = 12
  sym_dq = sp.expand(sp.diff(g(c + Pq), x, n_sym).subs(x, 0))
  fdb_dq = sum(sp.Rational(math.factorial(n_sym), (2**k) * math.factorial(k) * math.factorial(n_sym - 2 * k)) * sp.Derivative(g(c), (c, n_sym - k)) for k in range(n_sym // 2 + 1))
  ok_sq = bool(sp.simplify(sym_dq - fdb_dq) == 0)

  # 2. Threshold C_* = 9 symbolic limit & both-sides concrete verification
  n_s = sp.Symbol("n", positive=True)
  crit_expr = sp.Rational(3, 4) * n_s * ((n_s / 4 + 1) * (n_s / 2 + 2) * (n_s / 2 + 1) / ((n_s / 4) * (n_s / 2) * (n_s / 2 - 1)) - 1)
  c_star_lim = sp.limit(crit_expr, n_s, sp.oo)
  ok_cstar = bool(c_star_lim == 9)

  def _mw(n, s):
    k = n - s
    return Fraction(0) if (k < 0 or 2 * k > n) else Fraction(math.factorial(n), (2**k) * math.factorial(k) * math.factorial(n - 2 * k))

  def _max_C(G, slo, shi):
    return max(s * (G[s - 1] * G[s + 1] / (G[s] * G[s]) - 1) for s in range(slo + 1, shi))

  def _sym_poly_deriv(G, n):
    poly_g = sum(sp.Rational(G[s].numerator, G[s].denominator) / sp.factorial(s) * Pq**s for s in G)
    return sp.factorial(n) * sp.Poly(sp.expand(poly_g), x).nth(n)

  # Below threshold (n=32, s in [18, 30]): C=0 and C=8 (<9) -> product T_s = m_{n-s} G_s strictly log-concave
  n_t, slo, shi = 32, 18, 30
  G_c0 = {s: Fraction(1) for s in range(slo, shi + 1)}
  G_c8 = {slo: Fraction(1), slo + 1: Fraction(1)}
  for s in range(slo + 1, shi):
    G_c8[s + 1] = G_c8[s] * G_c8[s] / G_c8[s - 1] * (1 + Fraction(8, s))
  T_c0 = [_mw(n_t, s) * G_c0[s] for s in range(slo, shi + 1)]
  T_c8 = [_mw(n_t, s) * G_c8[s] for s in range(slo, shi + 1)]
  lc_c0 = all(T_c0[i - 1] * T_c0[i + 1] < T_c0[i] * T_c0[i] for i in range(1, len(T_c0) - 1))
  lc_c8 = all(T_c8[i - 1] * T_c8[i + 1] < T_c8[i] * T_c8[i] for i in range(1, len(T_c8) - 1))

  # Above threshold (n=32, s in [21, 27]): twin jets G_A (flat T=1) vs G_B (dipped off period-3 grid {21,24,27})
  sa, sb = 21, 27
  G_A = {s: Fraction(1) / _mw(n_t, s) for s in range(sa, sb + 1)}
  prof_B = {21: Fraction(1), 22: Fraction(3, 4), 23: Fraction(3, 4), 24: Fraction(1), 25: Fraction(3, 4), 26: Fraction(3, 4), 27: Fraction(1)}
  G_B = {s: prof_B[s] / _mw(n_t, s) for s in range(sa, sb + 1)}
  C_A, C_B = float(_max_C(G_A, sa, sb)), float(_max_C(G_B, sa, sb))
  grid_agree = all(G_A[s] == G_B[s] for s in (21, 24, 27))
  sym_A, sym_B = int(_sym_poly_deriv(G_A, n_t)), int(_sym_poly_deriv(G_B, n_t))
  twin_rel_diff = abs(sym_A - sym_B) / abs(sym_A)
  tb_non_log_concave = any(prof_B[s - 1] * prof_B[s + 1] > prof_B[s] * prof_B[s] for s in range(sa + 1, sb))

  # 3. Sign-cancellation counterexamples via SymPy symbolic differentiation
  P_neg = z1 + z2 - z1 * z2
  d_neg = int(sp.diff(sp.exp(P_neg), z1, z2).subs({z1: 0, z2: 0}))

  G_can = {3: Fraction(1), 4: Fraction(-1), 5: Fraction(1), 6: Fraction(15)}
  d_can = int(_sym_poly_deriv(G_can, 6))
  abs_can = int(sum(abs(_mw(6, s) * G_can[s]) for s in G_can))

  d_cos8 = int(sp.diff(sp.cos(Pq), x, 8).subs(x, 0))
  abs_cos8 = int(sum(abs(int(_mw(8, s)) * int(sp.diff(sp.cos(x), x, s).subs(x, 0))) for s in range(4, 9)))

  data = {
    "faa_di_bruno_symbolic": {"2d_N22_exact_zero_diff": ok_2d, "3d_N111_exact_zero_diff": ok_3d, "scalar_quad_n12_exact_zero_diff": ok_sq},
    "threshold_C_star": {
      "symbolic_limit": int(c_star_lim), "verified_equals_9": ok_cstar,
      "below_threshold_n32": {"C0_strictly_log_concave": lc_c0, "C8_max_C": float(_max_C(G_c8, slo, shi)), "C8_strictly_log_concave": lc_c8},
      "above_threshold_n32_twin_jets": {
        "window": [sa, sb], "grid_nodes": [21, 24, 27], "grid_agree": grid_agree,
        "C_A": round(C_A, 4), "C_B": round(C_B, 4), "sym_deriv_A": sym_A, "sym_deriv_B": sym_B,
        "rel_discrepancy": round(twin_rel_diff, 6), "T_B_non_log_concave": tb_non_log_concave,
      },
    },
    "cancellation_counterexamples": {
      "neg_coeff_P_exp": {"P": "z1 + z2 - z1*z2", "N": [1, 1], "g": "exp(t)", "sym_deriv": d_neg, "abs_term_sum": 2, "condition_number": "inf"},
      "pos_P_signed_jet_n6": {"P": "x + x^2/2", "n": 6, "G": {str(k): int(v) for k, v in G_can.items()}, "sym_deriv": d_can, "abs_term_sum": abs_can, "condition_number": "inf"},
      "pos_P_cos_n8": {"P": "x + x^2/2", "n": 8, "g": "cos(t)", "sym_deriv": d_cos8, "abs_term_sum": abs_cos8, "cancel_factor": round(abs_cos8 / abs(d_cos8), 4)},
    },
    "elapsed_s": round(_T() - t_sym, 4),
  }
  chks = [
    _chk("orig_sym_faa_di_bruno", "orig_symbolic", "3/3 exact", f"{sum([ok_2d, ok_3d, ok_sq])}/3", ok_2d and ok_3d and ok_sq, "SymPy exact Faa di Bruno match for 2D, 3D, scalar n=12."),
    _chk("orig_sym_threshold_below_C9", "orig_symbolic", "C*=9 & log-concave for C<=8", {"C_star": int(c_star_lim), "C0_lc": lc_c0, "C8_lc": lc_c8}, ok_cstar and lc_c0 and lc_c8, f"lim C_crit={c_star_lim}; C=0 and C=8 strictly log-concave on n=32."),
    _chk("orig_sym_threshold_above_C9_twin", "orig_symbolic", "grid_agree & rel_diff>=0.10", round(twin_rel_diff, 4), grid_agree and C_A > 9 and C_B > 9 and twin_rel_diff >= 0.10 and tb_non_log_concave, f"C_A={C_A:.2f}, C_B={C_B:.2f} (>9); identical on {{21,24,27}}, SymPy deriv {sym_A} vs {sym_B} (rel_diff={twin_rel_diff:.2%})."),
    _chk("orig_sym_cancellation_witnesses", "orig_symbolic", "exact 0 & >=3x cancel", {"neg_P": d_neg, "signed_G": d_can, "cos8_factor": round(abs_cos8 / abs(d_cos8), 2)}, d_neg == 0 and d_can == 0 and abs_can == 90 and abs_cos8 / abs(d_cos8) >= 3.0, f"neg_P=0 (sum|T|=2), pos_P_signed_G=0 (sum|T|=90), cos_n8={d_cos8} (sum|T|={abs_cos8}, {abs_cos8/abs(d_cos8):.2f}x)."),
  ]
  return data, chks

def run_audit() -> dict:
  t0, here = _T(), Path(__file__).resolve().parent
  root = here.parent
  v6, v6e = _load("v6_audit", here / "improved_algo.py")
  v5, v5e = _load("v5_audit", root / "v5_experiments" / "improved_algo.py")
  mc = _microcheck()
  sym_orig, sym_chks = _audit_original_symbolic()
  align = {"title": "How many outer derivatives does a mixed derivative require?", "solves_original": False, "evidence": {"readme": (root / "README.md").exists(), "fiber": (root / "Fiber").exists(), "saddle": (root / "Saddle").exists()}, "microcheck": mc, "symbolic_verification": sym_orig}
  checks = [
    _chk("original_problem_alignment", "orig", "solves d^N g(c+P(z))|_{z=0}", "1D quadrature", False, "v5.1/v6.1 drifted from Fiber/Saddle d^N g(c+P(z)) to 1D quadrature."),
    _chk("restored_original_microcheck", "orig", "3/3 witnesses", f"{sum(c['passed'] for c in mc['cases'])}/3", mc["passed"], "Faa di Bruno outer-derivative count."),
    _chk("load_frozen_v6_and_v5", "env", "v6&v5 load", {"v6": bool(v6), "v5": bool(v5)}, bool(v6 and v5), f"v6={v6e};v5={v5e}"),
  ] + sym_chks
  comps = {}
  quad_checks = []
  for p in _problems():
    nm = p["name"]
    r6, r5, b = _eval_mod(v6, p), _eval_mod(v5, p, "estimate_adaptive_v51"), _baselines(p)
    be = {k: m["rel_error"] for k, m in b.items() if m["rel_error"] is not None}
    bb, bbe = (min(be, key=be.get), min(be.values())) if be else (None, None)
    comps[nm] = {"n": p["n"], "C": p["C"], "budget": BUDGET, "methods": {"v6_1": r6, "v5_1": r5, **b}, "best_baseline": {"name": bb, "rel_error": bbe}}
    e6, q6, e5, ok6 = r6.get("rel_error"), r6.get("evals"), r5.get("rel_error"), r6["status"] == "ok"
    quad_checks += [
      _chk(f"{nm}__budget", "budget", f"<={BUDGET}", q6, ok6 and q6 and q6 <= BUDGET, f"q={q6}"),
      _chk(f"{nm}__acc", "accuracy", "<=0.10", e6, ok6 and e6 is not None and e6 <= 0.10, f"e={e6}"),
      _chk(f"{nm}__vs_v5", "vs_v5", "v6<=v5", {"v6": e6, "v5": e5}, ok6 and e6 is not None and (e5 is None or e6 <= e5), f"{e6} vs {e5}"),
      _chk(f"{nm}__vs_base", "vs_base", "v6<=best", {"v6": e6, "best": bb, "err": bbe}, ok6 and e6 is not None and bbe is not None and e6 <= bbe, f"{e6} vs {bb}={bbe}"),
    ]
  checks += quad_checks
  el = round(_T() - t0, 6)
  checks.append(_chk("runtime_under_5s", "perf", "<5.0s", el, el < 5.0, f"{el:.4f}s"))
  orig_track = [c for c in checks if c["category"] in ("orig", "orig_symbolic")]
  quad_track = quad_checks
  separated = {
    "original_mixed_derivative": {
      "v6_solves_original": False,
      "passed": sum(c["passed"] for c in orig_track), "total": len(orig_track),
      "failed": [c["name"] for c in orig_track if not c["passed"]],
    },
    "drifted_1d_quadrature": {
      "passed": sum(c["passed"] for c in quad_track), "total": len(quad_track),
      "failed": [c["name"] for c in quad_track if not c["passed"]],
    },
  }
  summary = {"passed": sum(c["passed"] for c in checks), "total": len(checks), "failed": [c["name"] for c in checks if not c["passed"]], "elapsed_s": el}
  return {"repo": "mixed-derivative-complexity", "original_problem_alignment": align, "original_mixed_derivative_symbolic": sym_orig, "drifted_1d_quadrature_comparisons": comps, "comparisons": comps, "separated_summaries": separated, "checks": checks, "summary": summary, "elapsed_s": el}

if __name__ == "__main__":
  print(json.dumps(run_audit(), indent=2))
