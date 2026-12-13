# High-accuracy randomized summation from one-sided log curvature

Private proposed proof, 13 December 2026. Internal derivation using the secant accounting in [WeakSum](WeakSum.md) and the two-ended mesh in [ConcaveBound](ConcaveBound.md). The new ingredient here is a **computable pointwise error bound** whose sum has the deterministic quadrature order. This makes it possible to sample the signed residual.

## Claim

Fix an integer \(\kappa\ge1\) and \(0<c\le1\). Let \(f_i>0\) on \(n\) consecutive indices satisfy \(\Delta^2\log f_i\le\kappa/n\), with natural logs. A point answer has relative error at most \((1-c)\epsilon\), possibly adversarial and history dependent. For \(0<\epsilon\le1/8\) and \(n\epsilon^4\le1\), relative error \(\epsilon\) with probability at least \(2/3\) needs at most
\[
 O_{\kappa,c}\!\left(\min\{n,(n/\epsilon)^{2/5}\}\right)
\]
queries in the worst case. Exact replies are included. The input is fixed before sampling. Count access to individual values, with no information channel through reply timing.

The same bound holds on \(J=\mathrm{poly}(\log(2n))\) known disjoint strings of total length \(O(n)\) with the stated curvature bound separately on each. It also allows known positive multipliers \(p_i\) comparable within each string, with constant ratio bound. Constants may depend on these fixed bounds. An empty collection gives zero.

## 1. The certificate and randomization

Set \(\tau=(n\epsilon^4)^{1/5}\) and choose a dyadic power \(\rho=2^{-J_0}\) with \(\tau/2\le\rho\le\tau\), \(J_0\ge1\). Then \(\epsilon\le2\rho\), \(\rho\le1/2\). In §§2–4 we construct nonnegative computable arrays \(a_i,E_i,H_i\) satisfying, with \(S=\sum f_i\),
\[
    a_i,f_i\le H_i,\qquad |a_i-f_i|\le E_i,\qquad
    \sum H_i=O(S),\qquad \sum E_i=O(\rho S).                  \tag{1}
\]
For one string of length \(L\), the cost is
\[
 O\!\left(\log(2L)+(1+L\sqrt{\kappa/n})\rho^{-1/2}\right).   \tag{2}
\]
Multiplying all three arrays and the exact values by \(p_i\) preserves (1) up to the ratio bound. Sum the estimates over the strings. Below absorb any multipliers into the notation.

Condition on the construction transcript. Put \(P_i=E_i+\rho H_i\), \(B=\sum P_i\le C\rho S\) for an absolute constant in the unweighted case. We may replace \(P_i\) by a rounded-up version of at most twice the total mass, increasing \(C\). Draw fresh independent indices with probabilities \(\pi_i=P_i/B\) after rounding. For one draw the exact variables
\[
 X=(f_I-a_I)/\pi_I,\qquad Y=f_I/\pi_I
\]
have expectations \(S-\sum a_i\) and \(S\), and satisfy \(|X|\le C\rho S\), \(Y\le CS\). For \(m=\lceil 512 C^2 c^{-2}(\rho/\epsilon)^2\rceil\) draws, Chebyshev and a union bound give, with probability at least \(3/4\),
\[
 |\overline X-\mathbb E X|\le c\epsilon S/4,\qquad
 \overline Y\le(1+c/4)S.
\]
Indeed \(\rho/\epsilon\ge1/2\). Report \(\sum a_i\) plus the sample average of \((y_I-a_I)/\pi_I\) using the actual replies. The error on this event is at most
\[
 \{c/4+(1-c)(1+c/4)\}\epsilon S\le(1-c/2)\epsilon S .
\]
This argument needs independence only of the sampled indices for the exact variables. It permits caching and adaptive errors in the actual values.

The total of (2) is \(O_\kappa(\sqrt{n/\rho})\) for any fixed polynomial bound on \(J\). Both this and \((\rho/\epsilon)^2\) have order \((n/\epsilon)^{2/5}\). Enumerating all terms with the same answer tolerance gives the length cap.

## 2. Blocks, secants and reduction to short strings

Take \(w=\lfloor\sqrt{n/\kappa}\rfloor\), using enumeration if \(w<2\) since then \(n<4\kappa\). Divide each string into full blocks of \(w\) terms and a possible remainder. The direct local rule of §3 applies on every block since the log curvature is at most \(1/w^2\). Use it directly for the at most four boundary blocks missing either outside secant below. For the others we first shorten the local search.

At each available grid point \(jw\) cache an answer. Estimate \(s_j=\log f_{(j+1)w}-\log f_{jw}\) to absolute error one, calling the estimate \(\widehat s_j\). This is possible since \(\epsilon\le1/8\). For the full block starting at \(jw\), put
\[
 x=\widehat s_{j-1},\quad y=\widehat s_{j+1},\quad
 U=x+4,\quad V=y-4,\quad A=\max(|U|,|V|),\quad D=\max(0,V,-U).
\]
Each internal first difference of \(\log f\), multiplied by \(w\), belongs to \([V,U]\). Compare with each first difference in the preceding or following block, using distance at most \(2w\), then average and use \(w^2\kappa/n\le1\).

When \(D>0\), order the block downhill from its known larger end. Every step decreases log height by at least \(D/w\). Retain
\[
 t=\min(w,\lceil wJ_0/D\rceil)
\]
initial terms, retaining all \(w\) in either order when \(D=0\). Use successive groups of
\[
 q=\max(1,\lfloor\rho w/(1+A)\rfloor)
\]
terms, with a possible shorter last group. Ratios to each group's first value are between \(e^{-\rho}\) and \(e^\rho\). The \(L'=\lfloor t/q\rfloor\) full-group representatives have log second differences bounded above by \(q^2/w^2\), by triangular summation of second differences. Use §3 on them. For a leftover group use one query \(y\) for its first value, setting \(a=y, H=2y, E=3\rho y\) for the representative. These bounds also work for any individual point since \(\epsilon\le2\rho\) and \(\epsilon\le1/8\).

Lift the representative certificate to each group member with the same \(a\), replacing \(H,E\) by \(2H,E+2\rho H\). This uses \(e^\rho-1\le2\rho\), and (1) follows on the retained prefix since \(q\) times the full-group representative sum is at most twice the full-group mass. The shorter group satisfies the same comparison separately.

If \(t<w\), for \(k\ge1,0\le u<t\) still in the block, \(f_{kt+u}\le\rho^k f_u\) in downhill coordinates. There put
\[
 a_{kt+u}=0,\qquad E_{kt+u}=H_{kt+u}=\rho^k H_u .
\]
The new total is at most \(2\rho\sum_{u<t}H_u\). Thus the tail is certified pointwise even when the retained values span many orders of magnitude.

The local rule costs \(O(\log(2+L')+\rho^{-1/2})\) queries. Since
\[
 w/q\le2(1+\min(w,A))/\rho,\qquad
 t/w\le4(1+J_0)/(1+\min(w,D)),
\]
the log cost after absorbing \(O(\log(2/\rho))\) is bounded by a constant plus
\[
 \log\frac{1+\min(w,A)}{1+\min(w,D)}
 \le 8+\Phi(x)-\Phi(y),\qquad
 \Phi(z)=\operatorname{sign}(z)\log(1+\min(w,|z|)).
\]
With \(U,V\) in place of \(x,y\) this holds without the eight, by splitting according to signs. The replacement uses the 1-Lipschitz property of \(\Phi\). The secant charges telescope two blocks apart, leaving at most four boundary terms \(O(\log(2L))\) whenever the rule is used. Boundary searches cost \(O(\log(2L)+\rho^{-1/2})\), proving (2).

## 3. Local bands and gaps

Write \(h_0,\ldots,h_{l-1}\) for the retained representatives or the direct local input. Skip an empty input. In local coordinates there is a known rational \(\lambda\) with \(\Delta^2\log h\le\lambda\) and \(\lambda l^2\le1\), namely \(q^2/w^2\) or \(1/w^2\). Set
\[
 Q_i=\lambda i^2/2,\qquad g_i=h_i e^{-Q_i}.
\]
Then \(g\) is log concave and \(0\le Q_i\le1/2\). Compute cached search replies \(v_i\) for \(g_i\) of relative error at most \(2\epsilon\le1/4\), by multiplying the original replies by a sufficiently accurate approximation to \(e^{-Q_i}\).

On any remaining search interval of width at least three compare the two inward tercile points at distance floor(width/3) from the ends. Discard through the point with the smaller reply from its side, breaking ties arbitrarily. Record both comparison points and all points on the final interval. Let \(M=v_p\) be the largest of the recorded replies. On a left discard at \(x<z\), \(g_x/g_z\le5/3\) and the discarded distances from \(x\) are at most \(z-x\). Log concavity gives discarded heights at most \((5/3)g_x\le(20/9)M\). The other discard follows by reflection. In particular \(\max g\le3M\), \(g_p\ge4M/5\). Use the single-point certificate of §2 at \(p\) for \(h_p\).

On each side use distance from \(p\), with \(g_0=g_p\) in this paragraph and a zero sentinel just beyond the side. Pass level \(j\) if \(v_i\ge M4^{-j}\). A pass ensures \(g_i\ge(4/5)M4^{-j}\). A failure gives \(g_i\le(4/3)M4^{-j}<g_0\), and every farther true value is no larger. No monotonicity of replies is required.

* At level one bisect from zero to the sentinel until a passing \(d-1\) and failing \(b_1=d\) are adjacent. Retain the band \([1,d-1]\), possibly empty.
* For \(2\le j\le J_0\), if \(b_{j-1}\) still fails set \(b_j=b_{j-1}\) and do nothing else. Otherwise bisect from that point to the smaller of the sentinel and \(3jd\) to obtain a pass \(a_j\) and failure \(b_j\) at distance at most \(\max(1,\lfloor\rho d\rfloor)\). Retain \([b_{j-1},a_j]\) and omit the open gap \((a_j,b_j)\).
* Omit the final tail starting at \(b_{J_0}\).

If \(d\) is real, \(g_d/g_0\le5/12\), so \(g_{rd}\le g_0(5/12)^r\) wherever defined. Thus \(3jd\) fails when present. The side's searches after the first cost \(O(\sum_{j\le J_0}\log(2j/\rho))=O(\rho^{-1/2})\). The peak and first bisections cost \(O(\log(2l))\). The two first bands and center give
\[
 \sum h_i\ge\sum g_i\ge(d_++d_-)M/5.
\]
On any retained band of level \(j\),
\[
 U_j/15\le g_i\le U_j=3M4^{1-j}.
\]
Use endpoint log concavity for the lower bound, and the global bound or previous failure for the upper. The same upper bound holds on each following gap. Put \(a=0,E=H=2U_j\) on that gap. Fewer than or equal to \(\rho d\) integers are skipped per advancing bracket, costing total \(O(\rho dM)\).

If \(b=b_{J_0}\) is real, \(g_b/g_0\le5/12\). For \(kb\le i<(k+1)b\), \(k\ge1\), log concavity and monotonicity after the failure permit
\[
 a_i=0,\qquad E_i=H_i=3M4^{-J_0}2^{1-k}.
\]
The cost is \(O(bM4^{-J_0})=O(\rho dM)\) since \(b\le3J_0d\). Here and below \(Q\) always uses its original local representative index, even when the band is reversed.

## 4. A sampled bound on every interpolation error

On a band of diameter \(D\), suppress \(j\), put \(U=U_j\), and write \(s_i=\log(g_i/U)\in[-3,0]\). In band coordinates \(0\le i\le D\), use
\[
 r=\left\lceil\rho^{-1/2}(3/4)^{j-1}\right\rceil.
\]
Split at \(\lfloor D/2\rfloor\). In each half of length \(m\) take all distinct offsets \(\lfloor m k^2/r^2\rfloor\), \(0\le k\le r\), from its outer endpoint. Query each knot and for each consecutive knot pair \(x<y\) of width \(b=y-x\ge2\) the midpoint \(z=\lfloor(x+y)/2\rfloor\). Treat the knots themselves individually by §2, including singleton bands.

On a gap let \(L\) interpolate \(s_x,s_y\) linearly. The defect \(d_i=s_i-L(i)\) is nonnegative concave with zero endpoints. Concavity on both sides of a maximizer and on both sides of \(z\), respectively, gives
\[
 \max_i d_i\le3d_z,\qquad b d_z\le2\sum_{x<i<y}d_i .
\]
For the first, each midpoint distance to the endpoints is at least \(b/3\). For the second, sum the two chords through \((z,d_z)\).

At queried points evaluate \(\log(v_i/U)\) to absolute precision \(\rho\) and clip to \([-3,0]\), obtaining \(\widehat s_i\) with \(|\widehat s_i-s_i|\le7\rho\) since \(2\epsilon\le1/4\) and \(\epsilon\le2\rho\). Define \(\widehat L\) from the approximate endpoints and \(\widehat d=\max(0,\widehat s_z-\widehat L(z))\). Then \(|\widehat d-d_z|\le14\rho\). With \(T\) a Taylor polynomial for the exponential uniformly accurate to \(\rho/128\) on \([-3,1/2]\), put on the open gap
\[
 a_i=U T(Q_i+\widehat L(i)),\quad H_i=2U,\quad
 E_i=U(6\widehat d+100\rho).                                      \tag{3}
\]
Indeed \(0<T<2\) on this range, and
\[
 |s_i-\widehat L(i)|\le3\widehat d+49\rho.
\]
The exponential is 2-Lipschitz there. This proves the pointwise claims, without any smoothness assumption on the noise.

To sum (3), let \(w_i=\min(i,D-i)\). By summing by parts and unimodality of \(s\),
\[
 \sum_{0<i<D}w_i(-\Delta^2 s_i)\le\sum_{i=1}^D |s_i-s_{i-1}|\le6 .
\]
Twice summing differences on a gap gives
\[
 2\sum_{x<i<y}d_i=\sum_{x<i<y}(i-x)(y-i)(-\Delta^2 s_i).
\]
The mesh ensures \((i-x)(y-i)\le9Dw_i/r^2\). For a gap from offsets at \(k,k+1\), the case \(k=0\) follows from width at most \(m/r^2\) and the outer-end distance. For \(k\ge1\), width at least two forces \((2k+1)m/r^2>1\), hence width at most \(6km/r^2\), while \(w_i>mk^2/r^2\). Use one quarter the squared width. Repeated offsets give no gaps. Therefore \(\sum_{\rm gaps} b d_z\le54D/r^2\).

The band has \(H_i\le30 h_i\) and total error envelope
\[
 O\!\left(U_j[D/r^2+\rho(D+1)]\right).
\]
Since \(D+1\le3jd\), the sum over levels on this side is \(O(\rho dM)\) by convergence of \(\sum j(4/9)^{j-1}\). The number of knot and midpoint calls is \(O(\sum r)=O(\rho^{-1/2})\). Together with §3 this proves (1) locally and finishes the construction.

## 5. Finite arithmetic and the fixed-polynomial application

For dyadic replies with signed binary exponents the query result needs only polynomial bit work in \(\log(2n),1/\epsilon\) and the reply lengths. In this regime \(n\le\epsilon^{-4}\), so enumerating the computed arrays is allowed. Secant estimates require absolute log precision one even for huge exponents. Compute the log of two with extra bits proportional to the bit length of the exponent. Local exponential factors have bounded arguments. For (3), Taylor degree \(O(\log(2/\rho))\) suffices by the factorial remainder. All array entries can be represented as rational mantissas times powers of two, keeping exponents separate. In particular the geometric tail factors are powers of two.

For \(N\) terms round \(P_i\) up to multiples of \(u=2^{\lfloor\log_2\max_i P_i\rfloor-\lceil\log_2 N\rceil}\). Their total grows by at most \(Nu\le\max P_i\). Integer counts are \(O(N)\) per term. Use uniform integer draws by rejection, truncating after enough trials to give failure probability at most \(1/12\). Large exponent gaps are handled by comparison before shifting. For example, after sampling probabilities have been set, form the surrogate sum and the sampled terms in units of \(B\), the rounded total. Exact scaled magnitudes are bounded by \(O(1/\rho)\) per term since \(P_i\ge\rho H_i\). Absolute precision \(c\epsilon/[64 C(N+1)]\) in these units per summand suffices, using \(B\le C\rho S\), and tiny terms can be discarded at this scale. This leaves room for final rounding within the reserve in §1. All constants in (1) are effective. For example the band interior errors sum to at most \(U_j(324D/r^2+184\rho(D+1))\) before knot errors. Using \(D+1\le3jd\) gives at most \(13000\rho d M\) per side. Gaps and tails add at most \(26\rho d M\). Thus \(\sum H\le128\sum h\), \(\sum E\le10^5\rho\sum h\) locally. Lifting groups and adding the downhill tail permit \(C=10^6\) even after rounding in the unweighted case.

For [Toric](Toric.md) at fixed \(V,w,C\), use the **constant-accuracy** progression split of [PeakUpper](PeakUpper.md). This gives the required number of strings, constant comparability of \(p_s\), the curvature bound for \(f_s=G_s e^{-F(s)}\) and exact detection of missing orders. Refine \(p_s\) separately at every feasible order to much smaller relative error than \(\epsilon\) using Toric §5, without jet queries. Even enumeration of all counts is polynomial in \(1/\epsilon\) here for fixed support. Treat these approximate positive multipliers as fixed weights. Use a smaller constant fraction of \(\epsilon\) for the algorithm and for forming the replies to \(f_s\), leaving slack for weight and prefactor errors. This argument concerns jet queries. No near-linear time claim for processing all weights is implied.

## 6. Optional compact implementation

For unweighted strings it is unnecessary to expand the arrays. If there are \(N\) indices in total, set \(K=2+\lceil\log_2(N+1)\rceil\).

* In the local tail of §3 replace \(k\) in the exponent by \(\min(k,K)\), using at most \(K\) intervals. The extra mass is at most \(3M4^{-J_0}N2^{1-K}\le(3/2)\rho dM\) per side.
* In the downhill tail of §2 copy the certified prefix heights for \(1\le k<K\). Use the single bound \(\rho^K\max_{u<t}H_u\) for both \(E,H\) throughout the remaining suffix. Its mass is at most \(N\rho^K\max H_u\le\rho\sum_{u<t}H_u\).

The numerical choice \(C=10^6\) still suffices. The augmented local bounds are within \(128\sum h\) and \(10^5\rho\sum h\). Lifting to the retained prefix gives \(\sum H\le512S_{\rm prefix}\), \(\sum E\le201000\rho S_{\rm prefix}\), and the downhill tail adds at most \(3\rho\sum_{u<t} H_u\) to each.

Now \(E,H\) are constant on intervals, with at most \(O(K^2)\) intervals per construction query. The surrogate is zero, constant, or a polynomial of degree \(O(\log(2/\rho))\) in the group number, repeated exactly \(q\) times per full group. This follows from (3), since \(Q\) is quadratic in that number and \(\widehat L\) is affine. Sum the polynomial exactly in rational mantissas before rounding the interval contribution. The power sums on an interval follow by telescoping \((i+1)^{r+1}-i^{r+1}\), starting at \(r=0\). All intermediate lengths are polynomial in the index and reply lengths and \(\log(2/\epsilon)\), by bounded polynomial degree, integer coordinates at most \(N\), and a common denominator obtained by clearing the polynomial coefficients. Keep the common height exponent separate. Draw a rounded proposal using prefix counts for the intervals and a uniform offset inside the selected interval.

Thus, in addition to the query costs, the unweighted algorithm takes at most the displayed query **bound** times a polynomial in \(\log(2N)\), \(\log(2/\epsilon)\), parameter and reply lengths. The same implementation handles piecewise constant known weights by splitting intervals at the weight changes, allowing partial groups at both ends. Include the number of weight pieces in the operation count.
