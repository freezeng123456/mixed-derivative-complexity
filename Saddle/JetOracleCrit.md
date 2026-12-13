# Internal audit of the noisy lattice sum

Private, 13 December 2026. I checked [JetOracle](JetOracle.md) as a mathematical argument under its stated exact rational arithmetic and fixed-dimensional linear integer feasibility and LLL primitives. I found no invalid step in the FPTAS or lower bound. This is internal review only. I did not check priority or numerical performance.

## Noisy cuts and descent

The normalization ball follows from distances to the coordinate faces and the final simplex face, respectively \(1/(2n)\) and \(1/(2\sqrt n)\) before the \(4n\) divisor. Only the inner points need lie in the final box. In minimization those are all feasible lattice points, which is why intersecting with the box there is safe. In counting, witnesses outside earlier trial boxes can be reused only if they satisfy the current restrictions.

For nonzero maximizing sample \(x\), exclusion implies \(x^T z>\beta\|x\|_1\ge\beta\|x\|_2\). The endpoint bound in §2 follows by convexity of the quadratic in \(\|x\|_2\), with \(R\le1/32\). At zero use the first endpoint directly. The rounded grid supports every direction at radius at least \(R-5h\), so \(y=(x-\lambda z)/(1-\lambda)\) belongs to its convex hull. Writing \(p\) for the largest reported value gives

\[
 p-\eta\le f(x)\le(1-\lambda)(p+\eta)+\lambda f(z),
 \qquad p\le f(z)+(2/\lambda-1)\eta.
\]

Thus even the first cut deleting a minimizer gives the required upper witness, without accumulation or consistent replies. Retain its queried point together with the reported value even if subsequent cuts remove the point.

Each cut removes at least a ball of radius \(b/4\) up to a null boundary, centered along the unit normal at distance \(3b/4\). Its fraction of the normalized polytope is at least \((b/4)^n\), invariant under pullback. Renormalization and box intersection cannot restore volume. An integer simplex remaining in the node has original volume at least \(1/n!\). Recompute each cut directly in node coordinates from integer sample and simplex vertices to prevent coefficient growth. LLL size reduction bounds every basis length by a dimension constant times the last orthogonal length, proving the coarse branch width estimate.

## Counts and summation

A passing witness has true cost at most \(t+K\eta=t+\delta\). Failure proves no inner point exists under the same restrictions. A span deficiency or slice recursion needs only cover the inner set, because each returned outer count is charged to a disjoint subset of the original outer set. In a fine node, every point in the contraction of \(Q\) has a tile center inside \(Q\) by the covering radius bound and \(B_b\subset Q\). That center is a feasible outer point by convexity. No assertion about the function outside its domain is needed. The expansion and contraction factors are bounded by \(e^{\delta/10}\) and \((1-\delta/20)^{-1}\) respectively, both below \(1+\delta\).

For a point of cost \(u\), its contribution with shifted counts starts at \(j=\max(0,\lceil(u-a)/\delta\rceil-1)\), so the telescoped sum is at most \(e^{\delta-u}\). Unshifted counts lose at most the rounding factor and one tail per point. Since \(a\ge m-2\delta\), the total tail is at most \(\delta e^{-m}\). The final bounds are \((e^{-\delta}-\delta)/(1+\delta)\) and \((1+\delta)e^\delta\) times the target. Range reduction can use a nearest integer to a coarse approximation of \(-a/\log 2\) with absolute error below one, then recompute the bounded residual with guard bits. Exact floor decisions at transcendental boundaries are unnecessary.

## Query count and sparse comparison

Let \(B\) absorb the geometric input length and \(\log(2/\delta)\). Minimization has constant branching and fixed depth, with polynomially many cuts in \(B\) and constantly many values per cut. A counting node of dimension \(n\) uses either \(O_d(\delta^{-n})\) grid calls or \(O_d(\delta^{-1})\) children of smaller dimension. Induction and the level count give \(\mathrm{poly}_d(B)\delta^{-d-1}\) queries, independently of reply length. Reading replies and computing the final exponent still cost bits. The lower adversary gives a ratio at least \(1+4\epsilon>(1+\epsilon)/(1-\epsilon)\) in the stated range. Its extra origin costs one point, absorbed by the trivial worst-case one-query bound. This leaves an exponent gap.

One immediate refinement is to partition only the first \(n-1\) coordinates into strips of projected diameter \(h\). For each strip find a weak top and bottom witness by binary search on the last coordinate with the linear restrictions, starting from a witness and exterior bounds beyond the cube. A failed upper test bounds every inner height from above. A pass retains an outer witness above the test. After width \(h\), the upper witness reaches within \(h\) of every higher inner point, and similarly below. The segment between the witnesses therefore comes within \(2h\) of every inner point in the strip. Halve the mesh and search tolerance to recover the original hull inclusion. This gives \(\mathrm{poly}_d(B)\delta^{-d}\) total queries including levels, since the coarse recurrence now terminates in a one-dimensional strip with logarithmic search.

For sparse jets the integer cost simplifies to \(\sum_i(g_0(k_i)-k_i\log w_i)-\log G_{q+s}\) before approximation, canceling the curvature terms. Width \(\delta A/r\) bounds each factorial correction variation by \(\delta/r\). The joint cell count is \(O_d((1+r^2\log(2U)/\delta)^d)\). This is an independent polynomial-time route under [SparseJet §1](SparseJet.md), with considerably worse inverse-error dependence than its §4 adaptive fine-call bound. The arbitrary multivariate adversary does not transfer to a jet depending on one order. No exact log-concavity of the factorial summands is used.
