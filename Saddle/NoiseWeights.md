# Arbitrary comparable weights and the high-accuracy regime with noisy replies

Private proposed proof, 13 December 2026. This extends [NoiseGap](NoiseGap.md) using a different local estimator. The key is the least concave majorant of the pilot replies. It controls the one-sided error of *pointwise* clipping after summing with known weights. The proof uses no smoothness of the weights.

## Results

Let \(0\le\eta<\epsilon\le1/8\), \(\gamma=\epsilon-\eta\). The fixed unknown positive input is accessed at individual points with adversarial relative error at most \(\eta\), possibly depending on the query history. The target is \(S=\sum_i p_i f_i\) with known positive weights \(p_i\), and success means relative error at most \(\epsilon\) with probability at least \(2/3\) on each input. The sampler uses fresh private randomness.

* On one interval of length \(L\) with \(\Delta^2\log f_i\le B/L^2\) for fixed known \(B\ge0\) and \(\max p_i/\min p_i\le R\), the worst-case upper bound is \(O_{B,R}(\min\{L,\log(2L)+\gamma^{-2/5}\})\). This matches the worst-case expected lower bound already for unit weights in [NoiseRef](NoiseRef.md).
* In the setting of [HighAccuracy](HighAccuracy.md) with \(\Delta^2\log f_i\le\kappa/n\), assume \(n\gamma^4\le1\). For \(\mathrm{poly}(\log(2n))\) disclosed strings of total length \(O(n)\), the worst-case upper bound is
\[
 O_{\kappa,R}\!\left(\min\{n,(n/\gamma)^{2/5}\}\right).
\]
The ratio bound is required separately on each string. Constants can depend on the fixed string-count and total-length bounds.

These statements count unknown-value queries. For arbitrary weights they presume access to the known weights and free computation of proposal masses and of sums against known arrays. There is no sublinear time claim for reading an arbitrary weight table. All constants are uniform in \(\eta/\epsilon\).

## 1. A weighted clipping lemma

On integers \(0,\ldots,m\) there are \(q\ge1\) rows indexed by \(u=0,\ldots,q-1\). In row \(u\) the unobserved lower and upper profiles \(Z_u^-\) and \(Z_u^+\) are concave. Every response \(Y_{i,u}\) satisfies
\[
  0\le Z^-_{i,u}\le Y_{i,u}\le Z^+_{i,u}
     \le A\min(i,m-i)/m .
\]
Assume \(|Z^{\pm}_{i,u}-Z^{\pm}_{i,0}|\le e\) for either sign. The positive weights \(p_{i,u}\) have ratio at most \(R\ge1\).

With \(O(r)\) pilot queries in row zero, \(r\ge1\) integer, construct common intervals \([b_i,b_i+d_i]\), \(d_i\ge0\), and let \(K_i\) clip into these intervals. For each row separately,
\[
 \sum_i p_{i,u}K_i(Z^-_{i,u})\ge\sum_i p_{i,u} Z^-_{i,u},
 \qquad
 K_i(Z^+_{i,u})\le Z^+_{i,u},
 \qquad
 \sum_i d_i\le C_R m(e+A/r^2).                                  \tag{1}
\]
For the first inequality the **sum** is essential.

Put \(k=1+\lceil2R\rceil\). If \(r<2k\), use \([0,A]\) everywhere. Otherwise set \(h=\max(1,\lfloor m/r\rfloor)\). Use the grid \(0,h,2h,\ldots\) up to \(m\), including \(m\) itself. Query a single cached response at each grid point in row zero. Let \(L\) be the least concave piecewise linear majorant of these replies. Its graph is the upper boundary of their convex hull. It vanishes at both endpoints and is bounded above by \(A\min(x,m-x)/m\), since this tent is a concave majorant. Hence its slopes decrease and belong to \([-A/m,A/m]\). Write \(\nu\) for the nonnegative measure of slope drops at internal grid points. Then \(\nu([0,m])\le2A/m\).

Take \(b_i=L(i)-e\). For each row, \(Z_u^++e\) is concave and dominates all pilot replies at grid points. Its linear interpolation therefore dominates \(L\) everywhere. This proves the upper inequality of (1). For the lower one write \(G_i=Z^-_{i,u}-b_i\), so \(G_i\le2e\) at all grid points by comparison with the row-zero pilots. There take \(d_i=2e\). If \(h=1\), all points are covered.

For each nongrid point \(i\) take
\[
 d_i=4e+2h\,\nu([i-kh,i+kh]).
\]
Choose \(z=i+kh\) if that lies in the interval and \(z=i-kh\) otherwise. This works since \(h\ge2\) and \(r\ge2k\) imply \(2kh\le m\). Let \(a\) be the first grid point from \(i\) toward \(z\), and write \(t=|z-i|/|a-i|-1\ge k-1\). By concavity,
\[
 Z^-_{z,u}\le (t+1) Z^-_{a,u}-t Z^-_{i,u}.
\]
The affine extrapolation \((t+1)L(a)-tL(i)\) exceeds \(L(z)\) by at most \(kh\,\nu([i-kh,i+kh])\), since each encountered slope drop is integrated for distance at most \(kh\). This argument also applies to a short final grid gap and to either direction. Consequently
\[
 G_z\le 2(t+1)e-tG_i+kh\,\nu([i-kh,i+kh]),
 \qquad
 (G_i-d_i)_+\le\frac{(-G_z)_+}{k-1}.
\]
A point can receive at most two such charges, from exactly \(kh\) on either side. Since \(2R\le k-1\),
\[
 \sum_i p_{i,u}(G_i-d_i)_+\le\sum_i p_{i,u}(-G_i)_+.
\]
The difference between the right and left sides is precisely the gain in the weighted sum under clipping. This proves the first inequality of (1). Finally, each slope drop is counted in at most \(2kh+1\) windows. For \(h\ge2\),
\[
 \sum_i d_i\le4(m+1)e+2h(2kh+1)\,2A/m
 \le8me+(8k+4)Am/r^2 .
\]
For \(h=1\) use only the grid term. The case \(r<2k\) fits (1) with a constant depending only on \(R\).

## 2. Pooling the intervals

Allow many components, each with its own arrays as in (1). In a component one may have added a known function \(Q\) to the true scaled input, the replies and both comparison sequences. Subtract it from the clipped values and from the interval lower endpoints. Sum all the resulting deterministic baselines against their weights. Let \(W=\sum p_i d_i\) across all components including repeated indices, using a single index for a component and its row and position. If \(W>0\) draw independently with probabilities \(p_i d_i/W\) over positive widths and add the average of
\[
 W\frac{K_i(Y_i)-b_i}{d_i}.                                     \tag{2}
\]
Here \(Y_i\) includes any known shift and \(b_i\) denotes the unshifted-back interval endpoint of (1). Zero-width terms need no samples. With \(W=0\) use only the baselines.

The true lower and upper comparisons are the corresponding shifted inputs scaled before shifting by \(1-\eta\) and \(1+\eta\), respectively. Conditional on the pilots, the estimator lies between the two fixed comparison estimators, by monotonicity of clipping and positivity. Equation (1) proves that the lower estimator has mean at least \((1-\eta)S\) and the upper one has mean at most \((1+\eta)S\), provided the components partition the target additively. Both have independent summands in \([0,W]\). When \(W\le C\rho S\), \(\lceil128 C^2(\rho/\gamma)^2\rceil\) samples ensure both deviations are at most \(\gamma S/2\) with failure probability at most \(1/16\) by Chebyshev and a union bound. Actual replies may depend on the sampled locations and preceding observations. The comparison uses only the two fixed profiles.

## 3. Applying the lemma to grouped strings

Use dyadic \(\rho\in[(n\gamma^4)^{1/5}/2,(n\gamma^4)^{1/5}]\) with \(\rho\le1/2\) for the second result. Apply the blocking, neighboring secants, downhill truncation and grouping of [HighAccuracy](HighAccuracy.md) §2 with this \(\rho\). Only the structural facts from that construction are needed. They use \(\eta\le1/8\) for secants. No part here assumes \(\eta=O(\rho)\).

* On full groups, write \(f_{x,u}\) for the \(u\)-th position of group \(x\), using row zero for representatives. Within each group the ratio to its representative lies in \([e^{-\rho},e^\rho]\). For every fixed \(u\), \(\Delta^2\log f_{x,u}\le\lambda=q^2/w^2\) along the groups and \(\lambda l^2\le1\), where \(l\) is their count and \(w\) the block length. This follows by triangular summation of the original log differences in either ordering. For direct local blocks use \(q=1\) and the original local curvature bound. A shorter last group is treated separately.
* Search the representatives as in [NoiseGap](NoiseGap.md) §2 with \(\tau=\rho\). The local factor removed from row \(u\) is \(\exp(\lambda x^2/2)\) in the original representative coordinates. On retained bands \(U/15\le g_{x,0}\le U\), \(U=3M4^{1-j}\), where \(g_{x,u}=f_{x,u}\exp(-\lambda x^2/2)\). The scale \(H=M(d_++d_-)\) satisfies \(H\le5\sum_x f_{x,0}\). On the search gaps and final tails use the pointwise upper bounds of [HighAccuracy](HighAccuracy.md) §3 for the representatives. Those bounds sum to at most \(26\rho H\).
* The center, individual band endpoints, very short bands and the shorter final group can use one pilot reply \(y\) at the representative. For every member use interval \([y-4\rho y,y+4\rho y]\). Indeed \((1-\eta)f_{x,u}\le e^\rho y\), \((1+\eta)f_{x,u}\ge e^{-\rho} y\). This gives the required two comparisons pointwise after clipping. The total width on these groups is at most a constant times \(\rho\) times their mass.
* On a search gap or tail use \([0,4V]\) for each member when \(V\) is the certified representative upper bound. This covers both scaled profiles. For the entire retained prefix of the downhill block, a pointwise upper bound on \((1+\eta)f\) is obtained this way using \(V=2U\) on bands and \(V=2y\) on individually queried representatives. Its total is at most a constant times the retained mass. In the downhill suffix use these prefix upper bounds at corresponding offsets multiplied by \(\rho^k\) for the \(k\)-th copy, and lower bound zero. This covers the two comparisons and costs total width \(O(\rho)\) times the retained mass. No omitted part is set to zero deterministically.

Within each remaining band of diameter \(D\), use the triangular hats in [NoiseGap](NoiseGap.md) §2 to partition the internal integer points additively. Combine all the hats with support diameter \(m<\rho D\) into the single function \(v_*\), the difference between the interior indicator and the retained hats. Cover \(v_* f_{x,u}\) by \([0,4Uv_*]\). Indeed \((1+\eta) f_{x,u}\le(9/8)e^{1/2+\rho}U<4U\). By the diameter sum in that proof, the combined width is \(O(\rho q U D)\).

On every other hat \(v\) in a band, use the following uniform bounds. The log range of \(g_{x,u}\) is at most \(\log15+2\rho<4\). Its concavity and the distances in (6) of [NoiseGap](NoiseGap.md) give log slopes bounded in magnitude by \(36/m\) on the hat. Restoring the removed quadratic increases this to \(37/m\). With \(s=(1\pm\eta)f_{x,u}\) we have \(s\le4U\), first differences at most \(148U/m\) in magnitude, and
\[
 \Delta^2s\le4U(1+37^2)/m^2=5480U/m^2,\qquad
 \Delta^2(vs)\le(5480+2\cdot9\cdot148)U/m^2=8144U/m^2.
\]
These follow from the exponential remainder and product rule as in [NoiseGap](NoiseGap.md) §3. In support coordinates \(0\le i\le m\) put
\[
 Q_i=4096U i(m-i)/m^2,\qquad
 Z^\pm_{i,u}=v_i(1\pm\eta)f_{i,u}+Q_i,\qquad
 Y_{i,u}=v_i y_{i,u}+Q_i.
\]
Both comparisons are concave, since \(\Delta^2 Q=-8192U/m^2\). They satisfy the tent bound in §1 with \(A=4200U\), using the hat slope bound \(9/m\). The comparison profiles differ from row zero by at most \(e=8\rho U\) since \(e^\rho-1\le2\rho\). Thus the weighted clipping lemma applies.

Use
\[
 z=Um/H,\qquad r=\lceil\rho^{-1/2}z^{1/3}\rceil .
\]
The bound on \(\sum z^{1/3}\) from [NoiseGap](NoiseGap.md) §4 applies separately to each local search. The number of retained hats is \(O(\log^2(2/\rho))\), absorbed by \(O(\rho^{-1/2})\). Hence the total number of pilot calls on a local array of representatives is \(O(\log(2l)+\rho^{-1/2})\). On the hats the unweighted sum of interval widths is at most
\[
 O_R\!\left(q\sum_{\rm hats} Um(\rho+1/r^2)\right)
 \le O_R\!\left(q\rho H\sum_{\rm hats}(z+z^{1/3})\right)
 =O_R(q\rho H).
\]
Here \(\sum z\) is bounded because \(\sum z^{1/3}\) is. The same order covers the small hats by the band diameter bound in (5) of [NoiseGap](NoiseGap.md), as well as the search gaps and tails. Since \(qH\) is at most a constant times the original full-group mass, summing over blocks gives unweighted width \(O_R(\rho)\) times the unweighted mass of each string. Multiplication by the known weights incurs at most the string's ratio bound. Thus \(W\le C_R\rho S\).

The cost of building the pilots is \(O_\kappa(\sqrt{n/\rho})\) by the telescoping secant estimate in [HighAccuracy](HighAccuracy.md) §2. By §2 here the number of additional calls is \(O_R((\rho/\gamma)^2)\). Both terms have order \((n/\gamma)^{2/5}\). Direct summation gives the length cap.

For a single string with \(\Delta^2\log f_i\le B/L^2\), take the bounded number of direct blocks in [NoiseGap](NoiseGap.md) §2, with no row grouping or downhill tail. Choose dyadic \(\gamma^{4/5}/2\le\rho\le\gamma^{4/5}\). The same clipping construction with \(q=1\) gives total cost \(O_{B,R}(\log(2L)+\rho^{-1/2}+(\rho/\gamma)^2)\), proving the first result without a length restriction.

## 4. Scope of the calculation

The clipping intervals and the distribution in (2) do not require knowing the signs of the actual response errors. The two comparison sequences need only be fixed conditional on the initial search and the pilot transcript. With dyadic inputs, pilot hulls and their slope drops can be obtained by rational arithmetic after dividing by the corresponding band height. In the high-accuracy regime \(n\le\gamma^{-4}\), so enumerating the resulting arrays and all known weights costs no additional unknown-value calls. For a finite sampler one can round proposal masses **up** to integer counts in units at most the largest mass divided by the number of entries, doubling total mass at most. Use the corresponding importance weights on the residuals, which still have size at most the new total. A truncated uniform integer sampler and final rounding can use the probability and accuracy reserves of §2. For arbitrary weights on a very long interval only the query count is claimed.
