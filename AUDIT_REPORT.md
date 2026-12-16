# Code & Mathematical Proof Audit — `mixed-derivative-complexity`

**Audit Date:** 2026-12-13  
**Target Journals Assessed:** *Journal of Complexity* / *Foundations of Computational Mathematics (FoCM)* (Not SISC/JCP)  
**Overall Verdict:** **Strong Pure Complexity-Theory Candidate for *J. Complexity* / *FoCM*; Low Fit for SISC/JCP**

## 1. Automated Integrity & Verification Checks
- `shasum -a 256 -c RESEARCH.sha256`: **PASS**
- Python syntax (`py_compile`, 11 files): **PASS**
- `python3 -B Saddle/flat/verify.py`: **PASS** (verified integer identities).

## 2. Mathematical Proof Audit (`Saddle/Threshold.md`)
- **Strengths:** The curvature threshold $C_*(V, w)$ via the variational formula (2) is well-motivated; the quadratic specialization $C_* = \min_{u>0}(1+u)(4+1/u) = 9$ is algebraically elementary and exact, explaining the apparent "magic constant" $9$ cleanly. Both the deterministic $\Theta(\log L)$ vs $\Theta(\sqrt{L})$ and randomized $\Theta(\sqrt{L/\log L})$ upper/lower bounds use solid dyadic envelope + hidden-peak total-variation coupling arguments.
- **Key Gaps & Verification Priorities:**
  1. **Oracle Model Narrow Scope:** Assumes black-box point queries to individual outer derivatives $G_j = g^{(j)}(c)$ with one-sided curvature promise $G_{j-1}G_{j+1} \le (1+C/j)G_j^2$ and positive rational inner polynomial $P(z)$. No symbolic formula for $g$ is allowed, and query complexity does not bound bit/wall-clock runtime above $C_*$.
  2. **Missing End-to-End Implementation:** As README notes, no complete implementation of the general randomized $\Theta(\sqrt{L/\log L})$ estimator exists yet—only isolated point checks at $n=2^{128}$ and $n=2^{102}$.
  3. **Integer Fiber / Arithmetic Progression Lemmas:** §2's elimination into boundedly many progressions and $(n+2)^{-O_{V,w}(1)}$ lower bound on positive $p_s$ should be independently audited for edge cases where $V$ has non-unimodular submatrices.

## 3. Code Audit
- Minimal codebase (11 Python files), mostly verification helpers requiring `python-flint==0.9.0` and `sympy`. Missing a root `requirements.txt` and `verify.py` entry point.

## 4. Actionable Recommendations
1. Target *Journal of Complexity* or *FoCM*, not SISC/JCP.
2. Add a clean standalone `requirements.txt` and a reference implementation of the randomized estimator for small-to-moderate $L$ to validate constants empirically.
