# Composition and summation audit

Private internal review, 13 December 2026. I checked the initial [Composition draft](Composition.md) and the proposed annulus variant, taking [BinaryGraph](BinaryGraph.md) and [ScaleCrit](ScaleCrit.md) as inputs. The reduction is valid on those assumptions. The annulus method gives the better query bound. Section 5 gives a sharp curvature threshold for point queries in dimension one.

## 1. Markers, support and factors

Specify nonnegative integers \(b_i,h,s\), rational \(c\) for the examples, entrywise nonnegative \(Q\), and \(0<\epsilon<1\). The whole first gradient requires \(s\ge2\), the whole order-\(u\) parameter derivative array requires \(s\ge2u\). The parameters are independent coefficients of the original polynomial. There is no derivative of the balance promise or of an oracle for \(g\). Each diagonal matrix derivative contributes \(1/2\), each off-diagonal symmetric parameter derivative contributes one. A \(c\) derivative increases \(h\) without adding a marker.

* If \(b\nleq N\), return exact zero. Otherwise set \(M=N-b\), \(\ell=\sum M_i\). Applying the product rule to the marker gives \(\prod (N_i)_{b_i}\). In the remaining labeled partition each singleton contributes \(a_i\), each pair \(Q_{ij}\), including \(Q_{ii}\) for distinct labels of one type. The order of the outer derivative is \(j=\ell-k+h\). The \(k\) pairs reduce the number of blocks by \(k\). Factoring out \(\prod a_i^{M_i}\) leaves precisely the weighted matching sum in (2).
* At \(\ell=0\) the result is \(N!G_h\), with \(N!\) the multifactorial. At \(\ell=1\), \(Q=0\), or matching capacity \(K=0\), only \(k=0\) occurs. Use \(m_0=1\) without an augmented instance. \(j=0\) occurs only at \(\ell=h=0\), so no curvature condition there or at \(j=1\) is needed. The positive support of \(m_k\) is a prefix by submatching. An empty intersection of the two positive supports gives exact zero. A singleton intersection needs just one positive query.
* For \(k>0\), every size-\(k\) matching has exactly \(r!=(\ell-2k)!\) extensions to the augmented perfect matching. All remaining original labels must meet the \(r\) distinct extra labels. The use of one extra **type** retains the label multiplicity. When \(r=0\), omit the extra coordinate.
* In case 1 the top row sum is \(1-r/n+r/n\), and the extra row sum is one. Here the diagonal entries count in the balance equation, including self-incidences before deleting labels. They do not allow matching a label to itself. The cap follows from \(n+r\le2n\). The marked oracle output is exactly
\[
  \left[\prod_i (N_i)_{b_i}\right]r!\, n^{-r}
       ((1-r/n)/\lambda)^k m_k .
\]
  Since \(r\le n-2\), the conversion divides by a positive number. The parity of \(n+r\) agrees with that of \(|b|\), as required by the marked theorem.
* In case 2 first omit all zero \(M_i\). The displayed strictly positive rates on all allowed edges have degrees \(M_i,r\), counting loops twice. Minimizing \(\sum_e u_e(\log(u_e/w_e)-1)\) at fixed degrees gives an interior optimum by mixing toward this witness. Here the loop coefficient \(w_{ii}\) is \(W_{ii}/2\). Stationarity gives the claimed exponential tilt. The extra degree gives \(yS=r\), and summing original degrees gives \(x^\top W x=2k\). The common \(y\ge0\) preserves the factor-\(\kappa\) comparison of denominators \((Wx)_i+y\), so \(x_i/M_i\le\kappa S/\ell\). The normalized upper bounds are \(\kappa^3/\ell\) on the original block and \(\kappa/\ell\) on cross entries. This checks the hypothesis of the scaling reduction with \(B=2\kappa^3\), or a fixed larger integer. No numerical tilt need be supplied.

For a single target, \(h\) may be binary without a fixed bound if the jet oracle and support extend through \(n+h\). In case 2 even \(b\) may be binary, since the algorithm works directly at \(M\) and needs no prescribed deletions. In case 1 retain the mark bound from the input theorem. The fixed bound in the all-target statement keeps the output count polynomial.

## 2. Noisy queries

The original proof by levels works. Ternary trimming keeps a recorded approximate maximizer \(p\) with \(M=u_p\), \(u_i\le f_i\le R u_i\), and \(\max f_i\le R^2M\). Indeed, each discarded side has length in steps at most the spacing between the comparison points. The bound compares directly to that step's recorded value. No chain of errors arises. In level search, bisection needs two adjacent opposite answers, which exist without monotonicity. The endpoints certified inside give the true lower bound throughout by log concavity. An outside point below \(Rt_j<f_p\) forces every farther point below \(Rt_j\). Each index contributes at most \(f_i\) even when the approximate level sets are not nested, by summing all layers with \(t_j\le f_i\). Every layer with \(t_j\le f_i/R\) certainly contributes. The original geometric lower bound follows.

### Faster rule by side intervals

Let the positive support have length \(L\), \(0<\delta\le1/8\), \(R=1+\delta\), and retain the same recorded \(p\). On each side set
\[
 F_i=\min(f_p,f_{p\pm i}),\quad i=0,\ldots,T,
\]
and set \(F_i=0\) beyond the end of that side. Each side is log concave by clipping the log from above, and nonincreasing since \(F_0\) is maximal. Count the center once. The resulting total \(H\) satisfies \(R^{-2}\sum f_i\le H\le\sum f_i\).

Bisect between \(0\) and the zero sentinel \(T+1\) for an adjacent good-bad pair \(d-1,d\) at threshold \(M/2\) on the queried lower values. Then \(F_{d-1}\ge M/2\) and \(F_d\le RM/2\). Thus
\[
 H\ge (d_++d_-)M/2,\qquad
 F_{jd}\le F_d^j/F_0^{j-1}\le M(R/2)^j\quad(j\ge1).
\]
The first inequality uses \(F_0\ge M\) to pay for two half-centers. These inequalities include the case \(T=0\), \(d=1\).

Set \(\tau=3/2\). Take the least \(J\) with \((R/2)^J\le\delta(1-R/2)\). The side tail beyond \(Jd\) has mass at most \(\delta d M\). Partition each interval \((jd,(j+1)d]\) for \(0\le j<J\) into consecutive pieces of width \(w_j=\max(1,\lfloor\delta d\tau^j\rfloor)\), shortening the last piece and stopping at the actual side end. Replacing each value by the true right endpoint of its piece loses at most
\[
 (w_j-1)(F_{jd}-F_{(j+1)d})\le
 \delta d\tau^j(F_{jd}-F_{(j+1)d})
\]
on that interval. Summation by parts bounds the total side discretization loss by
\[
 \delta d\left(F_0+(\tau-1)\sum_{j\ge1}\tau^{j-1} F_{jd}\right)
 \le \delta d M\left(R+\frac{R}{4-3R}\right)<3\delta d M .
\]
Hence both tails and both discretizations cost at most \(8\delta H\) combined. At each endpoint use \(\min(M,u_{p\pm i})\) and use \(M\) once at the center. These lower values are within factor \(R\) of the clipped ones. Before arithmetic error the estimate lies between \((1-8\delta)R^{-3}\sum f_i\) and \(\sum f_i\), with relative loss at most \(11\delta\).

The number of pieces per interval is at most \(1+2/(\delta\tau^j)\), including width one. Total query count including trimming and the two bisections is \(O(\log(2L)+1/\delta)\).

## 3. Bit cost

Round each lower endpoint divided by \(M\) down to a multiple of \(2^{-P}\le\delta/L\). The total additional loss after multiplying back is at most \(\delta M\). Exponents separated by far more than \(P\) require only a comparison to detect truncation to zero. All needed shifts for the retained mantissas have polynomial length. Sum the weighted integers exactly and restore \(M\). With \(\delta=\epsilon/16\) the loss so far is at most \(12\delta\) relative. This leaves room for the positive prefactor and final rounding. One concrete lower-query construction is to request each of the matching and jet factors to relative tolerance \(\delta/32\), divide each estimate by \(1+\delta/32\), and round each down with relative loss at most \(\delta/32\). The product is within the required factor \(R\). Here the matching factor estimate includes the known conversion factors and can use smaller internal tolerances.

Known positive powers and factorials can be computed in log space to absolute error \(O(\delta)\), allocating smaller errors over the polynomially many operations. The largest log magnitudes for the explicit factors have polynomial **bit length**, including logs multiplied by binary orders. Use sufficient extra precision to cover these multipliers and round the exponential after range reduction. Near a binary binade boundary either neighboring exponent works if the mantissa is normalized after rounding. For the rational power example separate tiny positive gamma arguments or shift them to the range of a Stirling remainder \(O(\rho)\), which takes \(O(1/\rho)\) steps. For \(G_0=-\log(1-c)\) with \(0<c<1\), the lower bound \(G_0\ge c\) allows absolute tolerance \(\rho c\) at polynomial bit cost. For \(t^p\) at \(c=0\), \(p=0\) gives the constant one.

## 4. Broader jets

Let \(r=K-k\) and \(j=\ell-k+h\). Newton for the real-rooted matching polynomial says \(m_k/\binom Kk\) is log concave. It suffices that \(\binom KkG_{\ell-k+h}\) is log concave on the support being summed. In particular, at interior positions \(j\ge k+2r\), and
\[
 (1+1/k)(1+1/r)\ge1+\frac{3+2\sqrt2}{j}
\]
by minimizing \(3+2r/k+k/r\). This permits the displayed uniform jet bound in place of (1). Testing this inequality on an exponentially large sequence is unnecessary under a promise.

A known polynomial list of disjoint arithmetic progressions of positive indices also works. Intersect each with the allowed indices and sum separately, using binary indices in progression coordinates. The normalized matching sequence remains log concave along any such progression. For step \(q>0\), it suffices that \(G_j/(j-1)!\) is log concave along that progression for \(j>0\). Indeed at an interior point \(k,r\ge q\), \(j-1\ge r\), and the factorial ratio is
\[
 \prod_{a=1}^q\frac{j-1+a}{j-1-q+a}
 \le\prod_{a=1}^q\frac{r+a}{r-q+a},
\]
which fits in the reciprocal binomial ratio, with the additional factor involving \(k\) at least one. This product is for the proof only. A separate \(j=0\) is trivial. For \(c=0\) and binary \(q\) this covers \(\exp(t^q)\), \((1-t^q)^{-\alpha}\) for rational \(\alpha>0\), and \(-\log(1-t^q)\). At \(j=qm>0\) the normalized jets are respectively \(q/(m-1)!\), \(q(\alpha)^{\overline m}/(m-1)!\), and \(q\). A polynomial sum of individually computable nonnegative jet families can also be handled termwise even if the sum loses log concavity. Combine positive estimates by normalizing to the largest and rounding down at a scale divided by the number of terms.

Finally allow nonzero signed \(a_i\), \(W_{ij}=\sigma V_{ij}\) with \(V\) in either input class, and \(G_j=\xi\sigma^j H_j\) for \(H_j\ge0\), \(\xi,\sigma\in\{-1,1\}\). Every nonzero term has the same sign \(\xi\sigma^{\ell+h}\prod_i\operatorname{sign}(a_i)^{M_i}\). Use the positive algorithm on magnitudes and restore this sign.

## 5. A sharp point-query threshold in one variable

Consider only access to a jet through support and deterministic point queries, with no access to its formula. For \(d=1\), \(W_{11}>0\), the largest uniform constant \(C\) for which
\[
      G_{j-1}G_{j+1}/G_j^2\le1+C/j
\]
on positive triples suffices for a deterministic relative FPTAS in this model is **9**. Here the positive support is one known interval as in the original statement. The lower bound uses strictly positive rational jets throughout. It also rules out a general point-query argument at any \(C>9\) in either input class. It places no lower bound on algorithms given an explicit formula for \(g\).

**Upper bound.** In one variable \(m_k=\ell! W_{11}^k/(2^k k!(\ell-2k)!)\). With \(t=\ell-2k\ge2\) at an interior point,
\[
 \frac{m_k^2}{m_{k-1}m_{k+1}}
     =(1+1/k)\left(1+\frac{4t+2}{t(t-1)}\right)
     \ge1+\frac1k+\frac4t\ge1+\frac9{k+t}\ge1+\frac9j.
\]
The same argument works for constant weights on a complete graph. On a complete bipartite graph with side sizes \(p,q\) and constant weight, the reciprocal curvature is \((1+1/k)(1+1/(p-k))(1+1/(q-k))\ge1+9/(p+q-k)\). Both matching formulas already have efficient point queries.

**Lower bound.** Fix \(C>9\). Take \(d=1\), \(a=Q=1\), \(c=b=h=0\), \(N=n\), and \(j=n-k\). Choose a fixed rational \(\eta>0\) with \(9+3\eta<C\). For all sufficiently large \(n\) there is an interval \(I\) of \(\Theta(n)\) consecutive \(k\)'s around \(n/4\) with
\[
 j\left(\frac{m_k^2}{m_{k-1}m_{k+1}}-1\right)\le 9+\eta .
\]
Indeed the exact expression above converges uniformly on a compact neighborhood of \(k/n=1/4\) to \((1-x)(1/x+4/(1-2x))\), which is 9 at \(x=1/4\). Fix a sufficiently short rational neighborhood once.

Use the baseline jets \(G_{n-k}=1/m_k\) on \(I\). Extend each side through all requested orders by multiplying the nearest endpoint jet by \(n^{-4D}\) at distance \(D\) from the interval. Both adjacent matching ratios are at most \(n^2\). Thus the curvature at each seam is at most \(n^{-2}\), outside it is one, and the derivative sum is between \(|I|\) and \(|I|+2/(n^2-1)\).

Now put \(A=2\lceil\log_2 n\rceil\), \(w=\lceil\sqrt{32An/\eta}\rceil\), and
\[
 \phi(x)=(\max(1-x^2,0))^2,\qquad
 F_s(k)=(1+\phi((k-s)/w))^A .
\]
Multiply the baseline jets on \(I\) by \(F_s(k)\), placing \([s-w,s+w]\) strictly in its interior. The function \(\log(1+\phi)\) has continuous first derivative and second derivative at most 8 on each smooth piece. Integrating twice gives a central second difference of \(\log F_s\) at most \(8A/w^2\le\eta/(4n)\). Thus each new curvature ratio is at most
\[
 (1+(9+\eta)/j)e^{\eta/(4n)}\le1+(9+2\eta)/j
\]
for large \(n\), since \(j\le n\) where the bump changes the ratio. Every jet is rational, with the bump adding only \(O(\log^2 n)\) bits to a queried factor. Each family is realized by a polynomial \(\sum_j G_j t^j/j!\) and has a deterministic polynomial-time point oracle using the hidden center and the factorial formula. At \(k=s\) the derivative sum receives at least \(2^A\ge n^2\) from that one term.

There are \(\Omega(\sqrt{n/\log n})\) disjoint candidate bump intervals. Run a deterministic algorithm on the baseline. If any candidate interval is missed entirely, its alternative oracle can give exactly the same answers to every query, at every requested tolerance, while the sums have disjoint relative-error intervals at \(\epsilon=1/4\). Thus this many queries are necessary. No conclusion about the intermediate range \(3+2\sqrt2<C\le9\) for general nonconstant weights follows here.

## 6. Local checks

[Exact script](composition_crit.py) and [small log](composition_crit.log) compare 5,120 direct polynomial extractions with a labeled recurrence, test all extreme error patterns on three families of lengths one through eight, and verify the annulus rule on three interval shapes of length \(2^{200}+1\) plus steep geometric tails. These are regression checks of the reduction, with no timing implication for the two input algorithms.
