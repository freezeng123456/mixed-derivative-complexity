# Deterministic summation from noisy values of a positive log-concave sequence

Private internal argument, 13 December 2026. The theorem counts individual point queries. All lower bounds concern black-box access, including the special case of exact real answers. They do not automatically apply to a known formula, a supplied representation of the generating function, or the cost of a particular application.

## Theorem

Let \(L\ge1\) be given in binary. A positive sequence \(f_0,\dots,f_{L-1}\) has nonincreasing first differences of \(\log f\). At any chosen index receive a value \(y_i\) satisfying \((1-\eta)f_i\le y_i\le(1+\eta)f_i\). Cache the first answer. The answers need not be log-concave. For \(0\le\eta<\epsilon\le1/4\), put \(\gamma=\epsilon-\eta\). The deterministic worst-case number of adaptive queries to estimate \(S=\sum f_i\) within \(1\pm\epsilon\) is
\[
 \boxed{\Theta\!\left(\min\{L,\ A(L)+\gamma^{-1/2}\}\right)},\qquad
 A(L)=\begin{cases}
 \log_2(2L)&\text{without a supplied mode},\\
 \log_2\log_2(4L)&\text{given any maximizing index}.
 \end{cases}
\]
At \(\eta=\epsilon\) exactly \(L\) queries are necessary and sufficient. For \(\eta>\epsilon\) a guarantee is impossible even on constant sequences. One-sided replies \(u_i\le f_i\le R u_i\) reduce to this model by \(y_i=2R u_i/(R+1)\), with \(\eta=(R-1)/(R+1)\).

The upper bound first locates a constant-factor mode and partitions each side into approximate height bands. A mesh clustered quadratically at **both** ends of a band permits interpolation even when the apparent mode misses the actual mode. Positive quadrature weights pass the original oracle error through once.

## Lower bounds

Two compatible sums \(S_+>S_-\) defeat a deterministic output whenever \(S_+/S_->(1+\epsilon)/(1-\epsilon)\). Adversarial constructions below always admit two fixed input sequences at the end of the transcript.

### Accuracy and saturation

Put \(N=L-1\). For \(N\ge1\), answer with
\[
 y_i=1-\beta i^2,\qquad
 \beta=\text{largest power of two at most }\min(1/(2N^2),\gamma).
\]
Let \(v\) connect by straight chords the queried positions and the two endpoints, with optional extra knots. Both \(y,v\) are positive, concave, hence log-concave, with known mode zero. On a gap of integer width \(h\), the difference at offset \(j\) is \(\beta j(h-j)\). With \(g\) gaps and \(Y=\sum y_i,\ V=\sum v_i\), this gives
\[
 \frac{Y-V}{Y}
 =\frac{\beta}{6Y}\sum_h(h^3-h)
 \ \ge\ \frac{\beta N^2}{12}\big(g^{-2}-N^{-2}\big).
\]
Here \(Y\le N+1\le 2N\), \(\sum h=N\) and \(\sum h^3\ge N^3/g^2\).

Write \(D=\min(N,\gamma^{-1/2})\). If \(D\ge64\) and fewer than \(D/64\) queries have been made, then \(g\le D/16\) even after adding an evenly spaced grid with \(\lceil D/32\rceil\) gaps rounded to integer knots. Since \(\beta N^2\ge\gamma D^2/4\), the relative difference is at least \(255\gamma/48\). The true inputs \(y/(1-\eta)\) and \(v/(1+\eta)\) permit the same replies at the queried points. Their acceptable output intervals are disjoint because
\[
 1-\frac{V}{Y}>\frac{2(\epsilon-\eta)}{(1+\epsilon)(1-\eta)}.
\]
The remaining bounded cases require at least one query by scale ambiguity. The exact-oracle example uses dyadics of \(O(\log L+\log(1/\gamma))\) bits, since the chord formula contains no division by its length.

For \(\eta=\epsilon\), answer with a strictly decreasing positive strictly concave quadratic. At an unqueried position a sufficiently small upward perturbation preserves all strict inequalities, including when that position is an endpoint. Scale the perturbed curve by \(1/(1-\eta)\) and the original by \(1/(1+\eta)\). The resulting sums have disjoint acceptable intervals. The same reasoning works for \(L=1,2\) with vacuous inequalities omitted. Querying and summing everything attains \(\eta\). If \(\epsilon<\eta<1\), the two constant inputs \(1/(1-\eta)\) and \(1/(1+\eta)\) both permit replies one. Larger \(\eta\) also permits this ambiguity by using a smaller noise allowance.

**Precision-sensitive variant.** Suppose each call instead specifies its own relative tolerance \(\delta\). Even with arbitrarily many coarse calls, \(\Omega(\min(L,\epsilon^{-1/2}))\) calls at \(\delta<1024\epsilon\) are necessary. Use the same quadratic with \(\gamma=\epsilon\), put only the accurate calls and the extra grid among the knots, and take the two inputs to be \(y\) and \(v\). Each gap has \(h\le33N/D\). Since \(v\ge1/2\) and \(\beta N^2\le\epsilon D^2\),
\[
 0\le y_i/v_i-1\le\beta h^2/2\le(33^2/2)\epsilon.
\]
So replies \(y_i\) are valid on both inputs even at every coarse call. For \(D<64\), the same constant-order assertion follows by comparing the constant inputs \(1\) and \(1/(1+4\epsilon)\) on replies one. One-sided calls \(u_i\le f_i\le(1+\delta)u_i\) admit the same construction using replies \(y_i/(1+\delta)\).

### Unknown mode

Work in base-two log heights. Inside the index set take \([0,d]\) with \(d=2\cdot4^k\le L-1\) maximal. For small \(L\) the scale bound suffices. Set \(H=\lceil\log_2(4L)\rceil\) and \(s=5^kH\). The open interval is unassigned, with equal endpoint heights \(C=0\). Give the remaining points to the right slope \(-s\).

Maintain an unqueried open interval with endpoint heights \(C\), exterior slopes at the two boundaries at least \(s\) on the left and at most \(-s\) on the right when present. At each query choose one of the two closed child intervals in relative coordinates \([1/8,3/8]\), \([5/8,7/8]\) missing that query. Assign the child endpoints height \(C+sd/8\). Interpolate both newly exposed gaps linearly. The inward slopes have magnitudes \(s\) and \(s/5\) in some order, so all fixed slopes remain nonincreasing. Reply with the assigned value and update \(d\gets d/4,\ s\gets s/5\) and \(C\) to the new height. A query already outside may be handled by either child.

After \(k\) steps the hidden interval has width two. If the algorithm finishes sooner, complete the steps arbitrarily. A flat completion has mass at most \(L2^C\), while raising the sole interior point by \(H\) gives mass at least \(2^{C+H}\). Both are log-concave, consistent with every exact reply, and differ by a factor at least four. All log heights are integers of polynomial magnitude in \(L\), so these exact values admit a one-bit mantissa with \(O(\log L)\)-bit signed exponent. This construction relies on allowing a large dynamic range.

### Supplied mode, strictly positive support

The known mode is 0. Write \(b_i=-\log_2 f_i\) so convexity is required. Start with \(u=1,\ v=L-1\), \(b=0\) through \(u\), \(b_v=rv\), \(r=4^k\), where \(k\) is the largest nonnegative integer with \(v/u\ge 32^{2^k}\). Smaller lengths need only the constant bound. The unknown open interval is \((u,v)\). Maintain exterior slopes on the right at least \(2r\).

For a query \(j\) in that interval, extend the zero plateau through \(j\) and set \(u=j\) if \(j<\sqrt{uv}\). Otherwise put \(v'=\lceil\sqrt{uv}\rceil\le v/2,\ r'=r/4,\ b_{v'}=r'v'\). Connect to \((v,rv)\) with nondecreasing integer slopes in \([r,2r]\). This is possible since the secant lies in that interval. Use its floor then its ceiling in the unique counts giving the correct total. Reply on this newly fixed part and replace \((v,r)\) by \((v',r')\). Queries outside need no change. Each step leaves a ratio at least the square root of the previous ratio.

After at most \(k\) queries, \(v/u\ge32,\ r\ge1\). Complete the plateau through either \(t=u\) or \(t=\lfloor v/2\rfloor\). Connect to \((v,rv)\) by the same integer-slope rule, since \(rv/(v-t)\in[r,2r]\). All values are positive. The smaller plateau gives total mass at most \(u+2\) by a geometric tail. The larger gives at least \(v/2\), with ratio at least \(32/6\). These exponents also require \(O(\log L)\) bits.

Taking the maximum of the separate bounds gives the claimed order since the maximum of two positive terms is at least half their sum.

## Matching upper bound

### A local quadrature lemma

On an integer band \([0,n]\) assume \(f\le U\) and the range of \(a_i=\log f_i\) has width at most \(B\). Put \(d_i=a_i-a_{i-1}\) and \(w_i=\min(i,n-i)\). For \(1\le i<n\), Taylor's formula for the exponential gives
\[
 |f_{i+1}-2f_i+f_{i-1}|
 \le U\{d_i-d_{i+1}+(d_i^2+d_{i+1}^2)/2\}.
\]
The linear term has weighted sum at most \(2B\) by summation by parts, since \(|w_i-w_{i-1}|\le1\) and \(\sum_i |d_i|\le 2B\). For \(d_i\ge0\) one has \(i d_i\le B\) by monotonicity of the slopes. For \(d_i<0\) one has \((n-i+1)|d_i|\le B\). Thus \(\max(w_i,w_{i-1})|d_i|\le B\), and the quadratic term has weighted sum at most \(2B^2\). Consequently
\[
 \sum_{i=1}^{n-1}w_i|\Delta^2 f_i|\le 2U(B+B^2),\qquad
 \Delta^2 f_i=f_{i+1}-2f_i+f_{i-1}.
\]

Split at \(\lfloor n/2\rfloor\). On each half of length \(m\) use the distinct offsets \(\lfloor mj^2/k^2\rfloor,\ 0\le j\le k\), measured from the corresponding outer endpoint toward the split. Approximate by summing the linear interpolant at all integer points, counting knots once. On a knot gap \([x,y]\), the sum of the interpolant minus the true samples equals
\[
 \frac12\sum_{x<i<y}(i-x)(y-i)\Delta^2 f_i.
\]
This follows by summing the second differences twice, since the quadratic weight vanishes at the endpoints and has second difference \(-2\).

For a gap containing an interior integer the weight before the factor \(1/2\) is at most \(9n w_i/k^2\). Indeed work in offsets from the outer endpoint and take consecutive generating indices \(j,j+1\) even when some knots repeat. At \(j=0\) the width is at most \(m/k^2\). At \(j\ge1\), width at least two forces \(m(2j+1)/k^2>1\), so the width is at most \(6mj/k^2\) and \(w_i>mj^2/k^2\). The product of distances is at most one quarter the squared width. Therefore the band error is at most
\[
             9U(B+B^2)n/k^2. \tag{1}
\]
The sum of the absolute pointwise interpolation errors satisfies the same bound by the nonnegative discrete Green kernel, or one can use the displayed signed identity alone for summation. A singleton band is sampled exactly.

### Locating the bands

Take \(\rho\) a power of two with \(\gamma/131072<\rho\le\gamma/65536\), and write \(J=\log_2(1/\rho)\). If given a mode, use it for \(p\). Otherwise perform ternary search with the noisy values. On an interval \([a,b]\) of width at least three, compare \(x=a+\lfloor(b-a)/3\rfloor\) and \(z=b-\lfloor(b-a)/3\rfloor\). If \(y_x\le y_z\), discard through \(x\) from the left. Otherwise discard from \(z\) to the right. Keep all comparison points as candidates and inspect the final at most three points. Take \(p\) with largest candidate answer and put \(M=y_p\).

For the left discard, \(f_x/f_z\le (1+\eta)/(1-\eta)\), and every discarded index is within \(z-x\) steps of \(x\). Concavity of the log implies every discarded value is at most \((1+\eta) f_x/(1-\eta)\). The right discard is symmetric. Hence on the whole support
\[
 \max_i f_i\le 3M,\qquad 4M/5\le f_p\le4M/3.
\]
There is no accumulated search error. The supplied mode satisfies the same bounds directly.

Count \(p\) once. On each side use distance \(i=0,\dots,T\) from \(p\) as the new index, with a zero sentinel at \(T+1\). Set \(t_j=M4^{-j}\), \(1\le j\le J\). A point passes level \(j\) if \(y_i\ge t_j\). Any pass gives \(f_i\ge4t_j/5\) and any failure gives \(f_i\le4t_j/3<f_0\). After a failure, all farther true values are no larger. No monotonicity of the observed decisions is required for bisection with opposite endpoint decisions.

* For the first level, bisect the ordered distances \(0,1,2,4,\ldots,T+1\) truncated at the sentinel, retaining a passing left and a failing right endpoint. Stop when they are neighbors in this list, say \(a_*,b_*\), so \(b_*\le 2a_*\) unless the pair is \(0,1\). Now bisect integer positions inside that bracket to width at most \(w=\max(1,\lfloor\rho a_*\rfloor)\). Call the result \(a_1,b_1\) and set \(d=b_1\). Keep the band \([1,a_1]\), possibly empty. Discard the open gap \((a_1,b_1)\).
* For \(j=2,\ldots,J\), stop if \(b_{j-1}\) is the sentinel. If \(b_{j-1}\) still fails, let \(b_j=b_{j-1}\), with no new band or gap. Otherwise start the new band at \(b_{j-1}\). Bisect from it to \(\min(T+1,3jd)\), which fails as shown below, again down to width \(w\), obtaining \(a_j,b_j\). Keep \([b_{j-1},a_j]\) and discard \((a_j,b_j)\).
* After level \(J\), discard from \(b_J\) onward if a side remains.

Indeed \(f_d/f_0\le5/12\) when \(d\) is a real index. Concavity of the log gives \(f_{md}\le f_0(5/12)^m\) for integer \(m\ge1\) on the side. Thus \(y_{3jd}\le(5/3)M(5/12)^{3j}<t_j\) whenever present. If the side ends earlier the sentinel works. Each new right search endpoint exceeds the preceding failure unless already at the sentinel.

The first band and half the center contribute at least \(dM/10\), since \(a_1\ge d/2\) unless \(d=1\), and intermediate values are bounded below by the smaller endpoint. Thus
\[
 S\ge (d_++d_-)M/10.
\]
On every retained band \(j\), the true values are at least \(4t_j/5\) by endpoint log concavity and at most \(U_j=3M4^{1-j}\) by the global bound or the previous failure. Their log range is at most \(\log15<3\). The same upper bounds hold in the discarded open gaps. Since each gap contains at most \(w-1\le\rho d\) points, gaps cost at most \(4\rho d M\) per side.

If \(b_J\) is real, put \(q=f_{b_J}/f_0\le(5/3)4^{-J}\le5/12\). Successive blocks of length \(b_J\) starting at \(b_J\) have heights bounded by \(f_{b_J}, q f_{b_J},\dots\) by concavity of the log. Hence the tail is at most
\[
 \frac{b_J f_{b_J}}{1-q}\le (48/7)J4^{-J}dM\le 7\rho dM.
\]

### Accuracy and query count

Use (1) on band \(j\) with \(k_j=\lceil \lceil\rho^{-1/2}\rceil (3/4)^{j-1}\rceil\). Each band has length in steps at most \(3jd\). With exact values on the selected knots the sum of absolute band errors on one side is at most
\[
   972 \rho dM\sum_{j\ge1} j(4/9)^{j-1}<3150 \rho dM .
\]
Adding gaps and tails gives less than \(3200\rho d M\). Combining the sides, the estimate \(Q\) with true knot values satisfies \(|Q-S|\le 32000\rho S\le\gamma S/2\). The actual estimate \(\widehat Q\) uses the same knots and the cached replies. Every weight is positive, including the center. Hence \(|\widehat Q-Q|\le\eta Q\), regardless of how the selected knots depend on the errors, and
\[
 |\widehat Q-S|/S\le\eta+(1+\eta)\gamma/2<\epsilon .
\]

The dyadic-distance bisections cost \(O(\log\log(4L))\) per side. Since \(d\le 2a_*\) except at \(d=1\), one has \(d/w\le 4/\rho\) in all cases. The subsequent integer bisections therefore cost \(O(J^2)\) altogether. The meshes use \(O(\sum k_j)=O(\rho^{-1/2})\) point evaluations and additions, which absorb \(J^2\). Add the initial \(O(\log(2L))\) only without a supplied mode. Direct summation when \(\gamma^{-1/2}\ge L\) achieves the length cap.

### Query, scalar and bit costs

A gap of width \(h\) contributes its interior sum as \((h-1)(y_x+y_{x+h})/2\). The algorithm needs only nonnegative weights, comparisons, integer arithmetic for indices and ordinary scalar arithmetic. The same order as the query bound suffices in unit-cost arithmetic with integer division and shifts. The exponents and precision of the values matter in bit complexity.

For dyadic replies with binary exponents and \(\gamma>0\), round each selected value **down** to a common unit at most \(\gamma M/(64L)\), using a power of two just below this scale. The weights sum to at most \(L\). This adds error at most \(\gamma M/64\le5\gamma S/256\), inside the reserve. Each scaled value has \(O(\log(L/\gamma))\) bits since \(y_i\le(5/4)3M\). Use exponent comparisons to detect discarded terms before shifting and sum doubled integer weights exactly. Bit work per operation is polynomial in the index length, input mantissa and exponent lengths, and the precision parameter. At \(\eta=\epsilon\) the exact \(L\)-query upper bound assumes the sum of replies can be output without extra rounding error. With a restricted representation an additional error allowance may be needed.

For a variable-precision oracle charging a nonincreasing cost \(C(\delta)\) for tolerance \(\delta\), the accuracy lower bound charges at least \(\Omega(\min(L,\epsilon^{-1/2})C(1024\epsilon))\) when this cost is defined. For an upper bound one can do all searches at fixed tolerance \(1/4\) and requery the quadrature nodes to tolerance \(\epsilon/2\), using \(\gamma=\epsilon/2\) for the mesh. The geometric arguments only used the coarse guarantee and the quadrature perturbation uses only the final one. This separates the cost of peak location from the high-accuracy calls. No claim about evaluating structured matching, derivative or factorial expressions follows solely from this oracle model.

## Public precedents and limits of the comparison

I found no exact match for this joint deterministic, finite-support, relative point-query statement in the public sources checked. The component rates and several of the techniques have clear precedents. This search does not establish priority.

* [Diakonikolas, Kane and Stewart, *Efficient Robust Proper Learning of Log-concave Distributions*, Theorem 12 and Appendix A.3](https://cseweb.ucsd.edu/~dakane/ProperLogConcave.pdf#page=17) give existence of an \(O(\epsilon^{-1/2})\)-piece linear approximation in total variation for a log-concave probability distribution on either the integers or the real line. Their decomposition controls the range and log-slope variation before allocating fewer pieces to less massive intervals. This already establishes the order of the representation size. Their sampling and learning result has a different input model and target. Here the issue is how to locate knots with noisy point queries when normalization is unknown.
* [Chewi, Gerber, Lu, Le Gouic and Rigollet, AISTATS 2022, Definition 5 and Theorems 4–5](https://proceedings.mlr.press/v151/chewi22a/chewi22a.pdf#page=13) prove a sharp \(\Theta(\log\log L)\) query bound for building a constant-factor rejection envelope of a discrete log-concave distribution with a given endpoint mode. Their power-of-two search anticipates the width search above. Their lower-bound subclass has a zero tail. The plateau construction here maintains positive full support and directly separates sums. They also study strictly unimodal distributions separately, a larger class than strictly unimodal log-concave distributions.
* [Katscher, Novak and Petras, *Quadrature formulas for multivariate convex functions*](https://www.sciencedirect.com/science/article/pii/S0885064X96900035), as summarized in [Hinrichs, Novak and Woźniakowski, §2, equation (4)](https://arxiv.org/pdf/1011.3680#page=5), obtain the fixed-dimensional order \(q^{-2/d}\) for worst-case integration error on bounded convex functions. Thus the accuracy exponent in dimension one is classical. Positive concave ordinates already give the discrete lower bound above.
* [Fu, *On the Complexity of Approximate Sum of Sorted List*, Theorems 5, 6 and 8](https://arxiv.org/pdf/1112.0520#page=7) studies relative summation on sorted nonnegative lists and approximate location of a threshold region. A known-mode side is sorted, but a lower bound on arbitrary sorted lists need not survive log-concavity. An unknown interior mode also changes the location cost.
