# Summation with deliberately noisy coefficients

[Composition theorem](../Composition.md) · [Interval method](../CompositionCrit.md) · [Quadratic mesh](../LogSum.md) · [Audit](../GridCrit.md)

Use Python 3.12 with python-flint 0.9.0. In a scratch directory run [side_test.py](side_test.py) and then [grid_test.py](grid_test.py) by full path, keeping the scripts together. Each writes its own JSON lines in the current directory. [Side summary](side.log) · [Mesh summary](grid.log) · [Side details](side.jsonl) · [Mesh details](grid.jsonl).

The tests isolate summation. Each point query uses a specialized formula for complete constant pair weights. No general hafnian run or time comparison is involved. All ten cases use relative query factor \(R=1+1/512\), with downward log errors deliberately varying between 1% and 99% of \(\log R\) or always near the maximum. The scripts use 384-bit ball arithmetic with midpoint comparisons for search and check the final discrepancy against an independent reference. The example noise levels were chosen for this stress test. The conservative theorem constants do not predict the observed error.

Let \(u=\sum_i a_i z_i\) and \(n=2^{126}+1\). After removing the common falling factorials and linear powers, the value and all coefficient gradients reduce to four \((l,h)\) pairs in each example, namely \((n,0),(n,1),(n-1,1),(n-2,1)\).

* The power test uses \(P=1+u+u^2/4\) and \(g(t)=t^p\). The reference follows from \(P^p=(1+u/2)^{2p}\). The program sets \(p=\lfloor7l/8\rfloor\) separately for each requested order.
* The reciprocal test uses \(P=u+2u^2\), \(g(t)=1/(1-t)\). The reference uses partial fractions at \(1/2\) and \(-1\), or their convolution for \(g'\).
* Two additional sequences are constant or concentrated within one index. The latter has log slope of magnitude 3,000.

| Rule | Queries across the eight derivative tests, per output | Largest relative discrepancy |
|---|---:|---:|
| Right endpoints in bands of equal length | 3,788–3,793 | 0.003119 |
| Quadratic spacing by height | 1,826–1,835 | 0.002587 |

The implementation checks a couple of special shapes and formulas. The proof of the uniform query bound is separate.

## Crossing the curvature threshold

[Program](threshold.py) · [Summary](threshold.log) · [Detailed values](threshold.jsonl) · [Threshold theorem](../SharpComposition.md)

Take \(P(x)=x+x^2/2\), \(n=2^{128}\) and \(k=n/4+x'\) with integer \(|x'|\le n/64\). The outer jet at \(j=n-k\) equals a chosen profile divided by \(m_k=n!/(2^k k!(n-2k)!)\), and is zero off this interval. The program evaluates the matching and jet logs separately. The script verifies rational inequalities for the whole interval before querying.

* For \(C=0\), use \(\exp(-16(x')^2/n)\). Under noisy queries the estimate used 2,082 terms with relative discrepancy below 0.000768.
* For \(C=9\), use \(\exp(-64(x')^4/n^3-128(x')^2/n^2)\). It used 2,056 terms with discrepancy below 0.000903. Reference intervals for both profiles use the whole-line integrals, monotonicity and explicit bounds on the omitted mass. The quartic reference additionally encloses the effect of the quadratic factor using the second moment.
* For \(C=9.5\), compare the constant profile one to \(1-2t(w-t)/w^2\), with \(w=8\sqrt n\) and \(t=(x'+n/64)\bmod w\). Their jets coincide on all \(2^{56}+1\) period boundaries by construction, and their sums differ by one third up to less than \(2^{-110}\) of the first sum. The formula for one period uses \(\sum_{t=0}^{w-1}t(w-t)=w(w^2-1)/6\). The second derivative of the log profile is at most \(8/w^2\) inside a period and the first derivative jumps down at the join. This test obstructs that particular grid. Arbitrary adaptive queries require the separate adversary in the theorem.
