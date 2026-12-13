# Randomized summation with arbitrarily small slack in the noise bound

Private proposed proof, 13 December 2026. Internal derivation. The matching lower bound is in [NoiseRef](NoiseRef.md), final section. For the initial search I use [HighAccuracy](HighAccuracy.md), §3. The interpolation and sampling steps below use a different estimator.

## Statement

Let \(L\ge1\) be given, \(B\ge0\) a fixed known bound, and \(f_0,\ldots,f_{L-1}>0\) a fixed input with \(\Delta^2\log f_i\le B/L^2\) on internal indices. Each individual query may return **any** \(y_i\in[(1-\eta)f_i,(1+\eta)f_i]\), depending on the history, for known \(0\le\eta<\epsilon\le1/8\). Put \(\gamma=\epsilon-\eta\). Relative approximation of \(S=\sum_i f_i\) within \(\epsilon\) with probability at least \(2/3\) on each input has query complexity
\[
 \boxed{\Theta_B\!\left(\min\{L,\ \log(2L)+\gamma^{-2/5}\}\right).}
\]
The upper bound is worst case, the lower bound is for worst-case expectation. The constants are uniform even as \(\eta/\epsilon\uparrow1\). The sampler uses fresh private randomness. At equality \(\eta=\epsilon\) the order is \(L\) assuming the sum of replies can be output exactly.

The main device is to compare the random estimate to **two** fixed concave sequences, one on each side of the replies. At a place where the noisy midpoint lies below the endpoint average, their order supplies an explicit margin on both sides. Use those margins to reduce the sampling range everywhere else. The sum of signed differences telescopes independently of the errors.

## 1. A local lemma for two concave bounds

Work on the integer interval \([0,m]\) with \(m\ge1\). Suppose the available values \(Y_i\) lie between two fixed concave sequences \(Z_i^-\le Y_i\le Z_i^+\), all vanishing at \(0,m\). Assume
\[
 0\le Y_i\le A\min(i,m-i)/m .
\]
For any integer \(r\ge1\) we construct a random number \(T\), using \(O(r)\) queries, such that
\[
 \mathbb E\left[\left(\sum Z_i^- -T\right)_+
                  +\left(T-\sum Z_i^+\right)_+\right]
 \le 6 A m/r^{5/2}.                                               \tag{1}
\]
The expectation bound is conditional on all earlier history, provided the stated bounds hold and the random draws are fresh. No concavity of the replies is assumed.

For \(m\le r\), sum the replies directly. Otherwise put \(h=\lfloor m/r\rfloor\ge1\), \(k=\lfloor m/h\rfloor\le2r\). On an interval \(I=[a,b]\), \(d=b-a>0\), let
\[
 R_I(F,t)=\tfrac12(F_{a+t}+F_{b-t}),\qquad t\in\{0,\dots,d-1\}.
\]
Write \(A_I(F)=R_I(F,0)\), \(M_I(F)=R_I(F,\lfloor d/2\rfloor)\). For concave \(F\), all these pair averages lie between the endpoint average \(A_I(F)\) and the central average \(M_I(F)\). This follows by comparing opposite first differences up to the middle, then reflecting. Uniform \(t\) gives
\[
 d\,\mathbb E_t R_I(F,t)=F_a/2+\sum_{a<i<b}F_i+F_b/2.           \tag{2}
\]
This convention covers odd widths and the single-edge case.

Use the following intervals with coefficients \(\alpha_I\).

* Take \([(j-1)h,(j+1)h]\) for \(1\le j<k\), each with coefficient \(1/2\).
* Take \([0,h]\) and \([(k-1)h,kh]\), each with coefficient \(1/2\). If they coincide keep both copies.
* If \(kh<m\), take \([kh,m]\) with coefficient one.

Each unit edge has total coefficient one. Thus, with \(w_I=\alpha_I d\), the sum \(\sum_I w_I\mathbb E_t R_I(F,t)\) is \(\sum_i F_i\) when the two outer endpoints vanish.

Query and cache the endpoints and central pairs of all these intervals. Suppress \(Y\) from \(A_I,M_I\), put \(C_I=(A_I+M_I)/2\), \(D_I=M_I-A_I\), and define
\[
 P=\sum_Iw_I(D_I)_+,\qquad N=\sum_Iw_I(-D_I)_+.
\]
For the double cells the signed sum telescopes exactly to
\[
 \frac h2(Y_h-Y_0+Y_{(k-1)h}-Y_{kh}).
\]
This is at most \(3Ah^2/(2m)\). The other intervals have total weight at most \(2h\) and all their points lie within \(2h\) of an outer endpoint, giving at most \(4Ah^2/m\) more. In particular
\[
 P-N\le6Am/r^2.                                                   \tag{3}
\]
Here \(h\le m/r\). Each repeated grid point must use the same cached pilot reply. The signed sum can be small even if both \(P\) and \(N\) are large.

Set \(\theta=(P-N)_+/P\) for \(P>0\), zero otherwise. Use the radius
\[
 p_I=\theta(D_I)_+/2,\qquad W=\sum_I w_Ip_I=(P-N)_+/2.
\]
Write \(K_I(x)\) for clipping \(x\) into \([C_I-p_I,C_I+p_I]\). For each \(t\),
\[
 R_I(Z^-,t)\le M_I,\qquad R_I(Z^+,t)\ge A_I,
\]
by concavity and the pilot bounds. It follows that
\[
 \begin{aligned}
 K_I(R_I(Z^-,t))&\ge R_I(Z^-,t)+p_I-D_I/2,\\
 K_I(R_I(Z^+,t))&\le R_I(Z^+,t)-p_I+D_I/2.                         
 \end{aligned} \tag{4}
\]
Indeed, for \(D_I>0\), clipping toward the center can lose at most \(D_I/2-p_I\) in the indicated direction. For \(D_I\le0\) the center alone beats both bounds by at least \(-D_I/2\). Since
\[
 \sum_I w_I(p_I-D_I/2)=((P-N)_+-(P-N))/2\ge0,
\]
(2) and (4) show that the weighted expected clipped lower pairs sum to **at least** \(\sum Z_i^-\), and the analogous upper pairs to **at most** \(\sum Z_i^+\).

Start the estimator at \(\sum_Iw_IC_I\). If \(W=0\) this finishes the procedure. Otherwise draw \(r\) independent pairs by choosing \(I\) with probability \(w_Ip_I/W\), then a uniform \(t\) as in (2). Add the sample average of
\[
 \frac{W}{p_I}\big[K_I(R_I(Y,t))-C_I\big].
\]
Only positive radii enter. Conditional on the pilot, replace the sampled values in this formula by either fixed sequence \(Z^-\) or \(Z^+\), retaining the pilot and the sampled locations. By monotonicity of clipping, the actual estimator is between the resulting two comparison estimators pathwise, even with history-dependent replies. Each comparison estimator has expected value equal to the corresponding weighted clipped sum. Its random summands lie in \([-W,W]\), so its expected absolute deviation from its mean is at most \(W/\sqrt r\). The two one-sided losses in (1) are bounded by these two deviations. Now \(2W/\sqrt r\le6Am/r^{5/2}\) by (3), proving the lemma.

## 2. Reduction to short bands and triangular weights

As in [NoiseRef](NoiseRef.md), split the string into a bounded number of blocks with \(\Delta^2\log f_i\le\lambda\), \(\lambda l^2\le1\) on each block of length \(l\). For instance take \(R_0\ge\max(1,\sqrt B)\) a fixed integer, \(w=\lfloor L/R_0\rfloor\), and use blocks of length at most \(w\) with \(\lambda=1/w^2\), enumerating if \(w=0\). All notation until §4 is local to a block with sum \(S_0\).

Choose a dyadic power \(\tau=2^{-J}\in[\gamma/2^{15},\gamma/2^{14}]\). Use [HighAccuracy](HighAccuracy.md) §3 only for its search, with tail and gap parameter \(\tau\) in place of \(\rho\). It uses replies of relative error at most \(1/4\) to \(g_i=f_i e^{-Q_i}\), \(Q_i=\lambda i^2/2\), available from the original replies. This search requires no accuracy of order \(\tau\) in the replies. In particular the interpolation step of that note is omitted. The true sequence \(g\) is log concave.

For clarity, the search finds a point \(p\) of recorded height \(M\) by noisy ternary search. On each side it finds an adjacent pass and failure at the first level of height \(M/4\) by bisection, with failure distance \(d_\pm\) including a possible sentinel. It bisects subsequent passing brackets at heights \(M4^{-j}\) to width \(\max(1,\lfloor\tau d_\pm\rfloor)\), keeping the bands between these brackets. The bounds used below, proved in that note and checked in [NoiseRef](NoiseRef.md), are
\[
 \begin{gathered}
 H=M(d_++d_-)\le5S_0,\qquad
 \text{omitted gap and tail mass}\le26\tau H,\\
 U/15\le g_i\le U,\quad U=3M4^{1-j},\quad
 D+1\le3jd_\pm
 \quad\text{on a retained band of diameter }D\text{ at level }j.
 \end{gathered}                                                   \tag{5}
\]
There is at most one band per side and level. This costs \(O(\log(2l)+J^2)\) queries. Use the original replies for the center and the endpoints of every band, counting each once. Enumerate bands of diameter less than three.

On a remaining band use coordinates \([0,D]\). Write \(t\) for the largest power of two at most \(D/3\). Put knots at
\[
 0,\ 1,2,4,\dots,t,\ D-t,\dots,D-4,D-2,D-1,\ D,
\]
where the two inner lists consist precisely of the powers up to \(t\) and their reflections. Each interior knot gives a piecewise linear hat \(v\), one there and zero at its neighboring knots, vanishing outside that support. Together these hats sum to one at every interior integer and zero at the endpoints. The support of a hat has integer diameter \(m\). If its peak has distance \(a\) to the nearer end of the band, then
\[
 a\le m\le9a,\qquad |v_i-v_{i-1}|\le9/m.                       \tag{6}
\]
Indeed the central gap is \(D-2t\in[t,4t)\), and successive dyadic gaps have ratio at most two away from the center. The ratio of either gap adjacent to a peak to the other is at most eight. For peaks at distance one, the corresponding end gap has length one. For each edge \((i-1,i)\) of a support, \(\min(i,D+1-i)\ge m/9\), since the outermost included knot is at distance at least \(a/2\) for \(a\ge2\) and \(m\le(9/2)a\) in that case. At \(a=1\) use \(m\le5\).

Omit hats with \(m<\tau D\). Their diameters sum to at most \(36\tau D\) per band by (6) and the geometric series over \(a<\tau D\) on both sides. Since \(f_i\le e^{1/2}U\le2U\), this loses at most \(72\tau U D\). Also \(\sum_{\rm bands} U D\le15S_0\) by (5), so all omissions together cost at most \((130+1080)\tau S_0<\gamma S_0/8\). There are only \(O(1+\log(1/\tau))\) retained hats per band. The knots can be generated directly from the retained scales.

## 3. Concavity on each hat

Use the original replies to \(f\) throughout, and retain the original local coordinate in \(Q\) even if a band is reversed. For the sequences \(s^\pm=(1\pm\eta)f\), each edge \((i-1,i)\) in the support satisfies
\[
 |\log s_i^\pm-\log s_{i-1}^\pm|\le28/m .
\]
Indeed, the slope of \(\log g\) on that edge is bounded above by \(3/i\) and below by \(-3/(D+1-i)\) by concavity and the range \(\log15<3\). The slope of \(Q\) is at most \(1/l\) in magnitude. Apply (6). In the following bounds use \(s\) for either scaled sequence. We have \(s\le3U\), \(|s_i-s_{i-1}|\le84 U/m\), and at interior points of the support
\[
 \Delta^2s_i\le3U(1+28^2)/m^2=2355 U/m^2.
\]
For the latter bound expand the exponential of each neighboring log value to first order about \(\log s_i\). The linear terms sum to at most \(s_i\lambda\), and the second derivatives are bounded by \(3U\) throughout. Inside the support \(\Delta^2v_i\le0\). The discrete product rule adds to \(v_i\Delta^2s_i+s_i\Delta^2v_i\) two products of adjacent differences, of total magnitude at most \(2\cdot9\cdot84 U/m^2\). Consequently \(\Delta^2(vs)_i\le3867 U/m^2\).

In coordinates \(0\le x\le m\) on this support put
\[
 q_x=2048 U x(m-x)/m^2,\qquad
 Z_x^\pm=v_x s_x^\pm+q_x,\quad Y_x=v_x y_x+q_x .
\]
The second difference of \(q\) is \(-4096 U/m^2\), so each \(Z^\pm\) is concave. They enclose \(Y\), vanish at the endpoints, and
\[
 0\le Y_x\le2100U\min(x,m-x)/m
\]
by (6). Apply (1) with \(A=2100U\), then subtract the known \(\sum q_x\). The resulting estimator has expected total one-sided loss outside the interval \([(1-\eta)\sum vf,(1+\eta)\sum vf]\) at most \(12600 U m/r^{5/2}\). No term proportional to \(\eta\) occurs in that excess loss.

## 4. Allocation and probability

For each retained hat use
\[
 z=Um/H,\qquad R=\left\lceil(2^{32}/\gamma)^{2/5}\right\rceil,
 \qquad r=\lceil R z^{1/3}\rceil .
\]
For either \(b=1/3\) or \(1/6\), (5) and (6) imply
\[
 \sum_{\rm hats} z^b
 \le \frac{4\cdot9^b}{1-2^{-b}}
       \sum_{j\ge1}(9j4^{1-j})^b
 \le \frac{4\cdot81^b}{(1-2^{-b})(1-4^{-b})^2}.
\]
This uses two ends per band, two sides about the searched peak, and \(j^b\le j\). For \(b=1/6\) the last bound is below \(2000\). Thus \(\sum r=O(R+J^2)=O(\gamma^{-2/5})\), including the ceilings. The sum of the expected excess losses in a block, conditional on the search, is bounded by
\[
 12600\,H R^{-5/2}\sum z^{1/6}
 \le12600\cdot5\cdot2000\,\gamma S_0/2^{32}<\gamma S_0/32 .
\]
The direct queries have zero excess loss. Successive sampling operations can be conditioned on all preceding ones, so this bound holds after summation even under adaptive answer errors. The true input is fixed.

Across all blocks Markov's inequality shows that total excess loss is at most \(\gamma S/2\) with probability at least \(15/16\). All retained terms have total true mass \(S'\in[(1-\gamma/8)S,S]\). Adding the estimators gives a value between \((1-\eta)S'-\gamma S/2\) and \((1+\eta)S'+\gamma S/2\) on that event. The absolute error is at most \((\eta+5\gamma/8)S<\epsilon S\). The complexity includes \(O_B(\log(2L))\) for search. Enumerate instead when cheaper.

## 5. Finite sampling

The result above counts individual queries. For dyadic answers with signed binary exponents of bounded bit length, all grid-dependent computations can also use finite arithmetic. The search may use dyadic approximations to \(e^{-Q}\) at constant relative precision, with exact comparisons of the resulting cached dyadics. The hat calculations use the original replies and a dyadic \(U\). On each band the replies divided by \(U\) are bounded above and below by absolute positive constants, so aligning exponents within the hat has polynomial bit cost. The mesh integers and the ceilings for \(R,r\) can use integer comparisons after clearing rational denominators.

Within a hat the normalized values \(Y/U\) are rationals with a common denominator obtained from the two integer side lengths of the hat, \(m^2\), and the largest power-of-two denominator of the normalized replies. The signed sum, positive part and cancellation are exact before sampling. If \(W>0\), the proposal probabilities simplify to \(w_I(D_I)_+/P\). Use integer cumulative counts and independent uniform integers by rejection, truncating with total failure probability at most \(1/12\). Equation (2) uses another uniform integer. The bounded comparison variables can be evaluated as rational numbers. The sum of the quadratic correction is explicit. Even direct rational arithmetic within one hat costs polynomial time in the number of calls, the reply lengths, the parameter lengths and \(\log(2L)\).

For combining terms with remote exponents, keep each block's scale \(H\) separate. The sum of block scales is at most \(5S\) by (5). Divide each completed block result by the largest such scale, and round with absolute error at most \(\gamma/(80K)\) per block in these units, where \(K\) is the block count. This loses at most \(\gamma S/16\). For a large exponent difference compare before shifting and discard a term only if its exact scaled magnitude is below the rounding threshold. The remaining reserve covers final rounding, and \(1/16+1/12<1/3\) bounds failure. At zero slack summing the actual replies exactly can require a different output representation.
