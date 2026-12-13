# Internal referee report on the outer derivative query bound

Private mathematical review, 13 December 2026. I audited [SharpComposition](SharpComposition.md) through §5, [Curvature](Curvature.md) and the two relevant adversaries in [ConcaveBound](ConcaveBound.md). I took the binary coefficient oracle and the positive quadrature lemma as inputs. This is an internal check.

**Verdict.** I find no gap in the stated deterministic point-query order for fixed \(0\le C\le9\). Below I give a stronger lower bound for \(C>9\), and a uniform refinement when \(C\) approaches 9 from below. The most important qualification is what information a query can reveal.

## 1. A stronger obstruction above 9

For fixed \(C>9\), every \(0<\epsilon\le1/4\) requires, in the worst case,
\[
               \Omega_C\left(\min\{n,\sqrt{n/\epsilon}\}\right)
\]
deterministic point queries. All jets in the prescribed range can be strictly positive rationals. This holds even with exact value queries. It allows a hidden table of bits and assumes no access to that table except through the requested jet values. For a succinct construction using only one hidden center, retain the separate \(\Omega_C(\sqrt{n/\log n})\) result in [CompositionCrit, §5](CompositionCrit.md).

Take the same scalar quadratic \(P(z)=z+z^2/2\) and no marks. Write \(j=n-k\), \(m_k=n!/(2^k k!(n-2k)!)\). Choose a rational \(0<\xi<\min(1,(C-9)/3)\). On an integer interval \(I\) of length \(L=\Theta_C(n)\) about \(n/4\), the reciprocal curvature satisfies
\[
          m_k^2/(m_{k-1}m_{k+1})\le1+(9+\xi)/j
\]
for all sufficiently large \(n\). This follows from the exact ratio in §4 of the draft, uniformly on a small fixed neighborhood after dividing the indices by \(n\). Use the baseline \(G_{n-k}=1/m_k\) on \(I\), extending each endpoint geometrically by \(n^{-4D}\) at distance \(D\) outside it through all allowed jet indices. Adjacent nonzero matching ratios in either direction are at most \(n^2\). At a seam the outer ratio is therefore at most \(n^{-2}\), farther out it is one, and the baseline target satisfies
\[
                  L\le S_0\le L+2/(n^2-1)\le2L .
\]

Let \(e_0\) be the smallest power of two at least \(\max(\epsilon,1/n)\), and set
\[
          A=256e_0,\qquad w=\lceil\sqrt{32An/\xi}\rceil,
          \qquad \phi(t)=\big(\max(1-t^2,0)\big)^2 .
\]
Pack \(M=\lfloor (L-2)/(2w+1)\rfloor\) disjoint consecutive integer blocks \([s-w,s+w]\) strictly inside \(I\). Since \(1\le w=O_C(\max(1,\sqrt{n\epsilon}))\), for large \(n\) uniformly in \(\epsilon\) we have \(M\ge L/(8w)\). For any subset of centers \(U\) multiply the baseline jets by
\[
                1+A\sum_{s\in U}\phi((k-s)/w).
\]
The logarithm of this factor is continuously differentiable on the real line and has second derivative at most \(8A/w^2\) wherever twice differentiable. Indeed the supports are disjoint, \(\phi''\le8\) on the smooth pieces, and the square term in the second derivative of the logarithm is nonpositive. Integration against the unit triangular kernel gives a central second difference at most \(\xi/(4n)\). In the interior of \(I\),
\[
  (1+(9+\xi)/j)\exp(\xi/(4n))\le 1+(9+2\xi)/j
\]
for large \(n\), using \(j\le n\), \(1+(9+\xi)/j\le2\), and \(\exp(\xi/(4n))\le1+\xi/(2n)\). The end jets and their immediate neighbors are unchanged because each bump vanishes at its block endpoints. The curve is admissible everywhere, and the polynomial with these jets at zero realizes it.

Run the deterministic algorithm on the baseline. After fewer than \(M/2\) queries choose \(U\) to consist of all blocks containing no requested index. Both inputs agree at every query and have the same known support. Each untouched block contributes an increment of at least \(9Aw/16\), since at least \(w\) integers have \(|k-s|\le w/2\). Hence
\[
    \frac{S_U-S_0}{S_0}\ge\frac{9AwM}{64L}\ge\frac{9A}{512}
       \ge 4.5\epsilon>\frac{2\epsilon}{1-\epsilon}.
\]
The relative-error intervals are disjoint. Thus the query count is at least \(M/2=\Omega_C(\min(n,\sqrt{n/\epsilon}))\). If the algorithm has already made this many calls, the baseline itself witnesses the lower bound.

The hidden subset can be encoded by \(M\) bits. A specified jet uses just one such bit and otherwise elementary operations with \(O_C(\log n)\)-bit bump parameters. Polynomial dependence on the table size is compatible with this oracle construction. Uniform succinctness in \(\log n\) alone would require a different argument at fixed precision. The polynomial producing the jets is a realization witness and its coefficients are hidden.

## 2. Transfer of the matching estimate

Let \(l=n-|b|\) after feasible fixed deletions. In case 1 each surviving labeled row of \(W/\lambda\), including its diagonal, differs from one by at most \(|b|\beta/n\le s\beta/l\), with cap \(\beta/l\). In case 2 all surviving entries of \(W/(lw)\) are in \([1/l,\kappa/l]\). Both rescalings change \(m_k\) by a geometric factor, harmless for second log differences. If \(l\) is bounded use enumeration. If the support intersection is empty return zero, and with fewer than three terms no interior curvature statement is needed.

I checked the following possible failure points in the estimate itself.

* In (2) of Curvature the partner probabilities sum to \(1-p_i\). Differentiation in \(\log z\) gives exactly the displayed recurrence. On every induced subset both \(p_i\ge a\) and \(h_i\in[a(1-p_i),1-p_i]\) follow by induction. In a deletion comparison the removed summand has size at most \(T/l\). In the two remaining log-coordinate interpolations the derivative sums in absolute value are at most \(q\), since the child values and interpolated parent value of \(h\) lie in \([0,1]\). The parent is a weighted average with an additional zero. Thus the claimed \(O(1/l)\) bounds hold uniformly over subsets, including singletons.
* At \(z=L\) the scalar solution in case 1 has \(u<\delta\). The bound on the log error implies the same absolute error bound on probabilities by the mean value theorem. In case 2 the ordered-pair identity counts twice each occupied edge and Jensen gives \((Lb/l)(2\delta l)(2\delta l-1)\ge2l\) for \(l\ge1/\delta\). Both arguments ensure a finite positive tilt with mean \(k\), even when the graph has a matching deficiency near its endpoint.
* The residual in \((I+P)h=d+r\) has sign \(h_j-h_j^{-i}\), and \(P\) is symmetric by its joint deletion formula. With \(A=I+P\), \(y=A^{-1}\mathbf1\), one gets \(V=l-k-\mathbf1^\top y+(y-\mathbf1/2)^\top r\). The identity
  \[
       v^\top A^{-1}v=(1+\rho)^2\mathbf1^\top y-l(1+\rho)
  \]
  gives a nonpositive variance correction. The lower bound \(V\ge a^2 k\) uses \(p_i\ge a\) and \(h_i\ge a d_i\). In particular an order-\(l\) variance deficit in case 2 only strengthens the required one-sided bound.
* The half-plane recursion proves negative real zeros without a uniform separation assumption. For \(|t|\le1\) the Bernoulli log derivatives used there obey \(|w(1-w)|\le4p(1-p)\le1\) and \(|1-2w|\le5\), giving the stated constants 20 and 28. In Fourier inversion the sum of the two neighboring probabilities uses only the even real part, so the error in the numerator with weight \(1-\cos t\) is \(O(V^{-5/2})\). Dividing by the central integral of order \(V^{-1/2}\) gives \(O(V^{-2})\). The sign in the tangent inequality for \(-1/V\) is correct. This verifies the claimed upper curvature without requiring a two-sided local limit estimate.

For a contributing interior triple, \(j=l-k+h\ge l-k\), so \(\log(1+C/j)\le C/(l-k)\). Multiplying through by \(k(l-2k)(l-k)\) gives the exact square \((l-4k)^2\) in (3). In either end region \(\min(k+1,K-k+1)\le l/50\) for \(l\ge100\), so the net bound there is at most \(-32/l\). In particular, simultaneously for every \(0\le C\le9\), throughout the support interior,
\[
 \Delta^2\log f_k\le B/l^2-(9-C)/l-16(k-l/4)^2/l^3.             \tag{A}
\]
The end estimate suffices because \(16(k-l/4)^2/l^2\le1\). In the middle use \(k(l-2k)(l-k)\le l^3\). Constants in \(B\) depend on fixed cap, deletion or ellipticity bounds. They can be very large.

## 3. Weighted summation and the effective order

The tilt \(u_k=f_k e^{-Bk^2/l^2}\) subtracts \(2B/l^2\) from the second log difference. The correction satisfies \(1\le w_k\le e^{B/4}\), so any computable constant upper bound \(W\) works. The positive rule uses the actual selected cells. For these cells the sum of the absolute interpolation errors obeys the hinge estimate because each hinge has one sign of chord error throughout the cell. Truncating, clipping, replacing positive endpoint values by lower estimates, and rounding downward each has absolute error equal to its lost mass when inspected as a separate step. Triangle inequalities give an \(\ell^1\) error on the entire interval. Multiplying by \(w\) costs at most \(W\) in this estimate. If the interpolant is \(I\) and \(\sum|I-u|\le t\sum u\), replacement of \(w\) by a polynomial with uniform absolute error \(t\) costs at most \(t(1+t)\sum u\). Thus \(t=\rho/(8W)\) more than suffices. The nonnegative exponential Taylor sum and integer power sums preserve the claimed bit bound after scaling the sample values by the observed peak. This procedure is polynomial for fixed promises. It gives no practical bound uniform in \(B\).

For the midpoint argument let \(m=\lfloor d/2\rfloor\), \(\theta=m/d\), and denote the log chord excess by \(E\). Since the anchor satisfies \(u_q\ge u_i/2\),
\[
       \log u_z\ge (1-\theta)\log u_q+\theta\log u_i+E
                  \ge \log u_i-\log2+E .
\]
No division by a possibly very small endpoint mass is needed. For \(d\ge16\) at least \(d/4\) integer positions in the middle half are at distance at least \(d/16\) from \(l/4\), since the middle half contains at least \(d/2-1\) integers and the excluded part contains at most \(d/8+1\). Their Green weights are at least \(d/16\). The map to the rounded midpoint has multiplicity at most two on each side. This proves the tail bound also for a truncated support and a maximum at its endpoint. The central calls cost precision proportional to \(\epsilon\), the tail calls need only a fixed multiple of \(H^{-2}\), and in this branch \(H^{-2}>\epsilon\). If the interval has length zero a separate return is necessary before choosing an anchor.

The exact order in these bounds is \(l\). For bounded marks and large \(n\), replacing it by \(n\) changes the bounds by at most a constant factor. The larger denominator in the upper tail estimate is safe. For a lower bound with fixed feasible marks one can take all \(a_i=1\), all \(Q_{ij}=1\), and any \(N\ge b\) of large total order. Then the matching numbers are the scalar ones at order \(l\), and the shift of \(j\) by fixed \(h\) affects the log ceiling in the bulk by \(O_{C,h}(l^{-2})\). Worst-case unmarked instances already suffice. A uniform lower bound for every prescribed instance would be false, for example on a one-point support. Extrapolation to unbounded marks needs care. For \(h/l=u\) and \(t=l-2k\), the leading threshold is
\[
  \min_{t/k>0} ((1+2u)k+(1+u)t)(1/k+4/t)
      =(\sqrt{1+2u}+2\sqrt{1+u})^2 .
\]
It equals nine at \(u=0\). A growing positive shift can change the effective scale even though the upper estimate still applies.

## 4. Accuracy adversaries and a uniform result up to 9

For \(0<\epsilon\le1/8\) the following version also handles rational \(C\) supplied in \([0,9]\) with constants independent of its distance from nine. Set
\[
 d_0=9-C,\quad H_2=\sqrt{n/d_0},\quad H_4=n^{3/4},\quad
 H=\min(H_2,H_4),\quad z=1+\log_+(1/(\epsilon H^2)),
\]
taking \(H_2=\infty\) when \(d_0=0\). Then the sharp order is
\[
       \Theta\!\left(\log(2n)+
        \min\{n,\epsilon^{-1/2},H_2\sqrt z,H_4 z^{1/4}\}\right).       \tag{B}
\]
For fixed \(C<9\), replacing the last two cutoff terms by the quadratic cutoff from the draft gives an equivalent order, allowing \(C\)-dependent constants. Indeed where \(z\le n\), the ratio \(H_2\sqrt z/(H_4z^{1/4})\) is at most \(1/\sqrt{d_0}\). For \(z\ge n\), the quartic cutoff is already at least \(n\). A fixed multiplicative change in \(H\) affects the floored logarithmic factor only by a bounded factor.

For the upper bound use (A) throughout the midpoint proof. The tail fraction is bounded by
\[
          c_1\exp[-c_2(d_0r^2/n+r^4/n^3)] .
\]
When \(\epsilon H^2<1\), take a sufficiently large constant times \(\min(H_2\sqrt z,H_4z^{1/4})\) as radius and approximate both tails at relative tolerance \(1/(8H^2)\). At least one decay term reaches a sufficiently large multiple of \(z\) and the radius is at least \(H\). When \(\epsilon H^2\ge1\), the plain weighted interval rule suffices. Enumeration always supplies the cap. Powers of two enclosing \(H\) and the cutoff to fixed factors suffice after enlarging constants, with the transition decided by comparing \(\epsilon H^2\) to one. This is an algebraic comparison for rational data.

For the lower bound use the draft's scalar example, \(c_0=\lfloor n/4\rfloor\), \(x=k-c_0\) and \(|x|\le n/32\). Write \(R_k=m_k^2/(m_{k-1}m_{k+1})\). Expanding the exact ratio with \(t=n-2k\) gives
\[
      R_k=1+1/k+4/t+O(n^{-2}),\qquad
      R_k-1-9/(n-k)=\frac{(n-4k)^2}{kt(n-k)}+O(n^{-2}).
\]
All denominators on the band are bounded below by fixed multiples of \(n\). In particular there is an absolute \(K\) such that
\[
    R_k\le1+9/(n-k)+K(n^{-2}+x^2/n^3).                         \tag{C}
\]
Using \(\log(1+v)\le v\) and \(\log(1+v)\ge v-v^2/2\) for \(v\ge0\) also gives
\[
   \log R_k-\log(1+C/(n-k))\le K'(d_0/n+n^{-2}+x^2/n^3)
\]
with an absolute \(K'\). Choose a large absolute integer \(A\). Use the same rational baseline for every \(C\),
\[
       D_k=(1-A/\lceil H^2\rceil)^{x^2}(1-A/n^3)^{x^4},
                 \qquad G_{n-k}=D_k/m_k .
\]
For large \(n\), \(\Delta^2\log D_k\le-A/H^2-12Ax^2/n^3\) by \(\lceil H^2\rceil\le2H^2\). Since \(1/H^2=\max(d_0/n,n^{-3/2})\), the baseline has slack at least \(2/H^2\) in the log inequality. The same verification works for the draft's version omitting the quartic factor at fixed \(C<9\) and using \(H=\sqrt n\), because \(x^2/n^3=O(1/n)\). The signs of the reciprocal curvature and the correction are both essential. Elementary bounds on \(\log(1-v)\) for \(0\le v\le1/2\) give
\[
   e^{-2A(x^2/H^2+x^4/n^3)}\le D_k\le e^{-Ax^2/(2H^2)},
                     \qquad \sum D_k=O(H).
\]

On a fixed sufficiently short centered interval of length \(L\asymp H\), \(D_k\in[0.99,1]\). Set all jets outside this interval to zero and disclose this same support for both completions. Multiplication by a log-concave sequence preserves the promise. In the unknown-mode adversary of ConcaveBound the mass separation factor remains at least \(0.99\cdot4\). For its exact chord adversary set its noise parameter to zero. With \(D'=\min(L-1,\epsilon^{-1/2})\ge64\) and fewer than \(D'/64\) queries, the difference relative to the larger mass is at least \(255\epsilon/48\) before weighting. The chord never exceeds the quadratic, so after weighting the difference relative to the larger sum still exceeds \(0.99\cdot255\epsilon/48>2\epsilon/(1+\epsilon)\). This verifies disjoint relative-error intervals without assuming a generic constant separation survives reweighting. Bounded cases use scale ambiguity. Thus \(\Omega(\log(2n)+\min(H,\epsilon^{-1/2}))\) is necessary, using \(H\ge\sqrt n/3\).

For \(\eta=\epsilon H^2\) below a sufficiently small fixed constant, use the full band. Put \(u=\log(1/\eta)\ge1\) and
\[
      r=\left\lfloor\min(n/32,\gamma H_2\sqrt u,\gamma H_4 u^{1/4})\right\rfloor
\]
with a small absolute \(\gamma>0\). For \(|x|\le r\), \(x^2/H^2\le\gamma^2u\) and \(x^4/n^3\le\gamma^4u\), so \(D_k\ge\sqrt\eta\). This remains true in the capped regime. Run on the baseline. With fewer than \(r\) queries at least \(r\) central indices are untouched. Multiply all untouched central jets by \(1+1/(2\lceil H^2\rceil)\). At any interior triple the maximal increase of the log curvature occurs when the two neighbors are raised and the center is unchanged. The increase is at most \(1/H^2\), including across the two edges of the modified set. Support and answers at every queried order remain identical. The relative mass increment is at least
\[
        c\,r\sqrt\eta/H^3\ \ge\ c'\sqrt\eta/H^2>3\epsilon
\]
for sufficiently small fixed \(\eta\), since \(r\gtrsim H\) for all large \(n\). This proves the remaining lower bound in (B). In the intermediate range \(\eta\) bounded away from zero and at most one, the shorter-interval bound suffices.

All these lower bounds are for a deterministic algorithm receiving only requested values. A repeat query, a request of greater precision, or a query outside the modified region yields identical information on the two inputs. The alternative input may be selected after running on the baseline because the completed transcript is also a valid run on that fixed alternative. Approximate replies can be chosen by the same value-only rule at all common indices. No oracle answer must encode the rest of the sequence in extra bits. The large exponents in the search adversary have logarithmic bit length. For high precision the modified set needs at most \(O(\epsilon^{-1/2})\) bits since \(r=O(H\sqrt{\log(1/\eta)})\) and \(H/\sqrt\eta=\epsilon^{-1/2}\). This observation concerns description size relative to the requested accuracy. It does not give a lower bound for access to the description itself.

## 5. A uniform transition above 9

Suppose \(C=9+\delta_+\), \(0<\delta_+\le1\), and \(0<\epsilon\le1/8\). Let \(T_4\) denote the minimum in (B) at \(C=9\). With the [weak curvature summation rule](WeakSum.md), the sharp order becomes
\[
 \Theta\left(\log(2n)+T_4+
          \min\left\{n\sqrt{\delta_+},\frac{1+\sqrt n\,\delta_+}{\sqrt\epsilon}\right\}\right).
                                                                    \tag{D}
\]
Equivalently omit the 1 from the numerator of the last term. If \(\sqrt n\,\delta_+\le1\), that term is at most \(2\min(n^{3/4},1/\sqrt\epsilon)\le2T_4\). Otherwise removing the 1 costs at most a factor two.

**Upper bound.** In place of (A) one has
\[
    \Delta^2\log f_k\le B/l^2+2\delta_+/l-16(k-l/4)^2/l^3 .
\]
In the middle use \(l-k\ge l/2\). The Newton end bound is still at most \(-30/l\). Outside \(|k-l/4|\le l\sqrt{\delta_+}/2\) the positive term is absorbed by half of the square penalty. On either exterior subinterval, apply the critical upper bound with the reduced coefficient eight. An anchor can be chosen within that subinterval, as in §3. Intersecting with the support never increases the count. On the central subinterval the length is \(L\le1+l\sqrt{\delta_+}\) and an upper bound for second log differences is \(\lambda=B/l^2+2\delta_+/l\). Thus \(L\sqrt\lambda=O_B(1+\sqrt l\,\delta_+)\). Apply the weak curvature rule or enumerate the central region. The sum of all three positive interval approximations costs the right side of (D) and preserves relative tolerance. As before, reserve a constant factor for prefactors and rounding.

For the weak curvature rule I checked that grouping consecutive terms into groups of \(q\) bounds the sampled log curvature by \(q^2/w^2\), by the triangular convolution of unit second differences. The number of representatives is at most the stated bound for \(m/q\), and the signed clipped log potential telescopes for consecutive interior blocks even though the sampled secants have additive errors. When the last full block ends at the last index, also handle the penultimate block by the local rule because the endpoint for the following secant would otherwise be unavailable. This adds one local search.

**Lower bound.** Critical instances already give \(\Omega(\log(2n)+T_4)\), since increasing the ceiling preserves admissibility. It remains to handle \(\sqrt n\,\delta_+>1\). Take dyadic \(\xi\in[\delta_+/8,\delta_+/4]\). In (C) choose \(I=\{|x|\le a n\sqrt{\delta_+}\}\) with a small absolute \(a>0\). Then \(L\asymp n\sqrt{\delta_+}\) and
\[
      (n-k)K(n^{-2}+x^2/n^3)\le K(1/n+a^2\delta_+)\le\xi
\]
for all sufficiently large \(n\), uniformly in this range. The first term is absorbed because \(n\delta_+>\sqrt n\). Hence §1 applies with this \(\xi\) and with \(e_0\) the dyadic ceiling of \(\max(\epsilon,\xi/n)\). Now \(w\asymp\max(1,\sqrt{n\epsilon/\delta_+})\). When \(L/w\) is large this gives
\[
           \Omega(L/w)=
           \Omega\!\left(\min(n\sqrt{\delta_+},\sqrt n\,\delta_+/\sqrt\epsilon)\right).
\]
When \(L/w\) is bounded the required additional order is already covered. Taking the maximum of the lower bounds proves (D). The constants are uniform in \(\delta_+\) for the fixed input promises. For any fixed \(C>10\) the \(C=10\) examples still apply, and the crude global upper curvature \(2C/l\) and the weak curvature rule suffice.

**Shorter lower proof using anchored dips.** In place of bump packing one may take the baseline of §1 on this same interval and use the following rational version of WeakSum §3. Treat all queries within \(I\), together with its two endpoints, as anchors. On each gap \([x,y]\) multiply the jets by
\[
           F_k=(1-\xi/(16n))^{(k-x)(y-k)} .
\]
Then \(\Delta^2\log F_k\le\xi/(4n)\) inside the gap, while the log second differences are nonpositive at anchors. Since the endpoints stay fixed and adjacent factors only decrease, both geometric seams remain admissible. Replies at all queried indices agree. With \(h=\lceil\sqrt{128n\epsilon/\xi}\rceil\) and \(q+2\le L/(4h)\), at least half the indices in \(I\) have distance at least \(h\) to every anchor. Their factors are at most \(e^{-8\epsilon}\). Hence the fractional decrease of the baseline target is at least
\[
       \frac{L}{L+2/(n^2-1)}\frac{1-e^{-8\epsilon}}{2}
          \ge (1-o(1))4(1-e^{-1})\epsilon>
                  \frac{2\epsilon}{1+\epsilon}.
\]
This gives the same query lower bound with strictly positive rational jets. It also works for fixed \(C>9\) on the interval of §1. The multiple bumps of §1 additionally give the wider range \(\epsilon\le1/4\) with a fixed partition independent of the query transcript.
