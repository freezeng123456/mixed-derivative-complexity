# A randomized logarithmic lower bound with positive log-concave jets

Private internal proof, 13 December 2026. This adapts the unknown-mode construction in [ConcaveBound](ConcaveBound.md) to fixed fibers and randomized stopping. The proof below is self-contained.

**Claim.** Fix a matrix \(V\in\mathbb Z_{\ge0}^{p\times q}\) with nonzero columns and \(\mathbf1^\top\notin\operatorname{row}(V)\). Fix any \(w\in\mathbb Q_{>0}^q\). There is an interior ray of integral targets \(N\), relative to the column cone, on which the following holds for all sufficiently large multiples. Put \(n=\|N\|_1\). An algorithm is given \(V,w,N\) and may adaptively request individual exact values of a positive log-concave sequence \(G_0,\ldots,G_n\). If on each input it estimates
\[
 Z=\sum_{k\in\mathbb Z_{\ge0}^q:\ Vk=N}G_{\mathbf1^\top k}\prod_i w_i^{k_i}/k_i!
\]
within relative error \(1/4\) with probability at least \(2/3\), then its worst-case expected query count at this target is \(\Omega(\log n)\). This applies for every curvature allowance \(C\ge0\), including equality in the fixed-coefficient threshold. It permits unlimited computation on the known data. The hard inputs have full positive support, exact dyadic replies with one-bit mantissa and \(O(\log n)\)-bit signed exponents, and a uniform oracle using \(O(\log n)\) private bits. Only point replies are available. No mode or normalization is supplied.

## A progression of feasible centers

Choose a fixed integral kernel vector \(z\) with \(d=\mathbf1^\top z>0\), possible by rational linear algebra. Put \(a_i=1+|z_i|\), \(A=\sum_i a_i\), \(N=mVa\) for a positive integer \(m\). All coefficients of the ray in the column generators are positive, placing it in the relative interior. Also \(n=m\|Va\|_1\). For \(0\le t\le m\) integral, \(k=ma+tz\) has every entry at least \(m\) and realizes order \(mA+td\). Every feasible order lies in \([0,n]\) because each column has integer total at least one. Additional feasible orders and missing residues require no classification.

## A distribution of fixed inputs

Take \(K\) maximal with \(2\cdot4^K\le m\), and set \(H=n^2\). Independently draw \(K\) fair path bits and a fair final bit \(b\). Construct \(h=\log_2 G\) by piecewise linear interpolation in the actual order coordinate, sampling at **all** integer orders.

The root starts at \(mA\). At depth \(j\), the current interval has length \(L_j=2d\cdot4^{K-j}\), common endpoint height \(c_j\), and slope parameter \(r_j=5^{K-j}H\). Start at \(c_0=0\), and extend away from the root with slopes \(+r_0\) on the left and \(-r_0\) on the right. At each depth \(j<K\) the next bit selects either \([1/8,3/8]\) or \([5/8,7/8]\) in relative interval coordinates. Give both endpoints of that child height
\[
 c_{j+1}=c_j+r_jL_j/8
\]
and connect the exposed gaps linearly. The left gap has slope \(+r_j\) or \(+r_j/5\), the right gap slope \(-r_j/5\) or \(-r_j\), respectively. At the leaf of length \(2d\), use midpoint height \(c_K+bdH\), interpolating on both halves.

The outer slopes at every active interval are at least \(r_j\) on the left and at most \(-r_j\) on the right whenever present. Each step preserves decreasing slopes at the joins and the leaf slopes are \(bH,-bH\). Thus \(h\) is concave. Since \(L_j/8\) is a multiple of \(d\) for \(j<K\), every endpoint and leaf midpoint belongs to the feasible progression. Slopes are integral, so every sampled height is integral even off the progression. The root has width at most \(n\), giving \(|h|\le n5^K H=n^{O(1)}\). A single fixed routine follows at most \(K\) splits and computes the requested signed exponent in time polynomial in \(\log n\), given the path and flag. Values are \(G_s=2^{h(s)}\). These jets can be realized by a finite Taylor polynomial \(\sum_{s=0}^n G_s(x-c)^s/s!\). The oracle need not expand its coefficients.

## The flag separates the sums

For a fixed path write \(Z_b\) for the corresponding sum. Let \(u=\min(1,\min_i w_i)\), \(U=\max(1,\max_i w_i)\). For \(b=0\), the global height is at most \(c_K\). For \(b=1\), one midpoint count vector suffices. Since \(\prod_i k_i!\le n!\),
\[
 Z_0\le 2^{c_K}(n+1)^q U^n,\qquad
 Z_1\ge 2^{c_K+dH}u^n/n!.
\]
Thus \(Z_1/Z_0>5/3\) uniformly in the path for all sufficiently large \(n\), since \(\log(n!)=O(n\log n)\) and the weights are fixed. The two acceptable output intervals are disjoint. A query outside the **open** leaf gives identical answers under the two flags. This includes endpoints.

## Adaptivity and expected cost

Couple the two flags using the same path and algorithmic random tape. Until a query enters the open leaf, the transcripts agree exactly. The event \(E\) of ever querying there is identical for the two runs. On its complement at most one of the paired outputs can be correct. Averaging over the path, tape and flag gives
\[
 \Pr(\mathrm{success})\le\tfrac12+\tfrac12\Pr(E).
\]

To bound \(\Pr(E)\), simulate the oracle with a growing exposed prefix of the path, retained across all queries. If the query lies outside the current open interval, the prefix determines the reply. Otherwise expose the next path bit and continue only if the query is strictly inside the selected child. Upon reaching depth \(K\), use the flag if needed. This produces precisely the fixed-input replies. Conditional on the tape, flag and exposed history, the remaining bits are independent fair bits because the simulation never consults them before exposing them. The next index and the decision to issue a query are fixed by this history. Since the two possible open children are disjoint, the conditional probability of exposing at least \(\ell\ge1\) new path bits in that query is at most \(2^{1-\ell}\). Its conditional expected increment is at most two.

Let \(Q\) count actual calls and \(D\le K\) the final number of exposed path bits. Set each increment to zero if its query never occurs. Summing the conditional estimates for nonnegative increments gives
\[
 K\Pr(E)\le \mathbb E D\le 2\sum_{i\ge1}\Pr(Q\ge i)=2\mathbb E Q .
\]
The first inequality holds because hitting the open leaf requires exposing the whole path in this simulation. The argument allows unbounded stopping times. Infinite expected cost already satisfies the lower bound. Hence average success is at most \(1/2+\mathbb E Q/K\). Per-input success at least \(2/3\) implies \(\sup_G\mathbb E_{\rm tape} Q(G)\ge K/6\), and \(K=\Theta(\log n)\).

The range of exponents matters. This gives no corresponding lower bound with bounded dynamic range, a visible description of the hidden data, or a supplied mode. It is a logarithmic obstruction within the log-concave subclass. It does not resolve the larger supercritical lower bound.
