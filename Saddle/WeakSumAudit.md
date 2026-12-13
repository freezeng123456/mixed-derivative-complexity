# Audit of the second-log-difference summation theorem

Private internal review, 13 December 2026. I checked §§1–2 of [WeakSum](WeakSum.md) after deriving the bounds for positive log-concave sequences in [ConcaveBound](ConcaveBound.md). The secant argument works. There is one endpoint convention to specify. The combined method also admits an exact dependence on the fixed oracle error.

## Checks on the shorter proof

* When the length is an exact multiple of the block length, the penultimate full block must use the exterior rule unless a separate bound on the missing secant is given. Equivalently, use the interior formula only when both shifted secants exist. This keeps the interior block indices consecutive.
* The shifted-tail estimate follows from \(mD/w\ge\log(1/\delta)\) whenever a tail exists. The replacement by a group's first value costs a factor in \([e^{-\delta},e^\delta]\), including the partial last group. For a subsequence with step \(q\), the centered second difference of its log is the sum of the original differences with triangular weights \(q-|r|\) for \(-q<r<q\), total \(q^2\). In particular \(qL'\le w\) gives \(q^2/w^2\le1/(L')^2\). The case of no complete group requires just the last representative.
* If \(S<w\), the denominator \(q\) is at least half of \(\delta w/(1+S)\). For \(S\ge w\) use \(q\ge1\). For \(D\le1\), \(m/w\le1\) suffices. For \(D>1\), \(m/w\le\lceil\log_2(1/\delta)\rceil/D+1/w\). This proves the stated bounds for both floors and ceilings. With symmetric errors \(c\epsilon\), take \(c=1/8192\) and divide each reply by \(1+c\epsilon\). The one-sided ratio is then at most \(1+\epsilon/2048\) as needed by [GridCrit](GridCrit.md) at tolerance \(\epsilon/8\).
* Comparing a first log increment with any in the preceding or following secant span involves at most \(2w\) increments, hence a one-sided error at most \(2w\lambda\). One more unit for the secant estimate after scaling by \(w\) fits within the stated allowance of four. For same-sign \(U,V\), the capped log ratio is exactly \(\Phi(U)-\Phi(V)\). For \(V\le0\le U\), it is the larger of \(\Phi(U),-\Phi(V)\), bounded by their sum. The Lipschitz perturbation costs at most eight per block. Summation leaves at most four boundary terms even when the interior consists of a single block. Thus the logarithmic cost is additive in the length of the input in binary.

## Fixed relative noise

Let \(0\le\eta<\epsilon\le1/8\), with replies satisfying \(|y_i/f_i-1|\le\eta\), and put \(\gamma=\epsilon-\eta\). For \(\Delta^2\log f_i\le\lambda\), the same deterministic minimax theorem holds with \(\epsilon\) replaced by \(\gamma\) in the cost,
\[
  \Theta\!\left(\min\left\{L,\ \log(2L)+
                  (1+L\sqrt{\lambda})/\sqrt{\gamma}\right\}\right).
\]
At \(\eta=\epsilon\) all entries are needed and suffice in the exact-arithmetic model. At \(\eta>\epsilon\) even constant inputs are ambiguous.

### Local estimate without clipping

For a positive array \(f_0,\ldots,f_{N-1}\) with \(\Delta^2\log f_i\le1/N^2\), put
\[
    P_i=\exp(i^2/(2N^2)),\qquad h_i=f_i/P_i .
\]
Then \(h\) is log-concave and \(1\le P_i\le2\). Search on \(h\) as in [ConcaveBound](ConcaveBound.md), using \(y_i/P_i\) for comparisons, approximated with additional relative error at most \(1/16\). The total search error remains below \(1/4\). Apply the resulting **positive linear quadrature to the original \(f\)**, keeping the original replies for the final estimate. The aim is to bound the quadrature error with true ordinates on exactly these selected nodes.

On a retained band of length \(n\) steps where \(h\le U\) and the log range is at most three, write \(w_i\) for the distance to the nearer endpoint. The proof of the local lemma in ConcaveBound gives \(\sum w_i|\Delta^2 h_i|\le24U\) and unimodality gives \(\sum|h_{i+1}-h_i|\le2U\). Derivatives of the smooth extension of \(P\) give \(|P_{i+1}-P_i|\le2/N\), \(|\Delta^2P_i|\le4/N^2\). Expand
\[
 \Delta^2(Ph)_i=P_i\Delta^2h_i+h_i\Delta^2P_i+
       \sum_{\sigma=\pm1}(P_{i+\sigma}-P_i)(h_{i+\sigma}-h_i).
\]
The three weighted absolute sums are at most \(48U,4U,8U\) respectively, using \(n\le N\). The mesh error is at most \(270Un/k^2\) in place of \(108Un/k^2\). Discarded gaps and tails cost at most twice their previous bounds. Hence with \(\gamma/2^{21}<\rho\le\gamma/2^{20}\) a power of two, the true local quadrature has relative error below
\[
       10(2.5\cdot3150+2\cdot 11)\rho <\gamma/8,
\]
since \(\sum f_i\ge\sum h_i\). It uses \(O(\log(2N)+\gamma^{-1/2})\) comparison and sampling calls and \(O(\gamma^{-1/2})\) final quadrature nodes.

### Global estimate

Use WeakSum with \(\delta=\gamma/64\) for the truncation and grouping steps, followed by the preceding local procedure, including on exterior blocks. Errors in a log secant due to the two noisy observations are at most \(\log((1+\eta)/(1-\eta))<1/2\), leaving a further absolute error allowance of \(1/2\) for evaluating it. With true ordinates, every block estimate divided by its sum is between
\[
       (1-\delta)e^{-\delta}(1-\gamma/8)
          \quad\text{and}\quad e^\delta(1+\gamma/8).
\]
These bounds lie within \(1\pm\gamma/4\) by \(1-\delta\le e^{-\delta}\) and \(e^\delta\le1+2\delta\). Summing first, then using the original replies at the selected nodes, costs at most \(\eta+(1+\eta)\gamma/4<\epsilon\) in total relative error, with room for rounding. The positivity argument is conditional on the actual chosen knots, so adaptive choices made with noisy data cause no extra error. The preceding secant telescoping and cap give the indicated query bound.

### Sharpness and precision-sensitive calls

The log-concave subclass supplies the location and base accuracy terms. For \(\lambda>0\) use all-ones replies with query indices and both endpoints as anchors, and set \(r=\lceil4\sqrt{\gamma/\lambda}\rceil\). Between anchors \(x,y\) put \(\log v_i=-\lambda(i-x)(y-i)/2\). The second log difference is \(\lambda\) inside and nonpositive at joins. For \(q+2\le L/(4r)\), at least half the indices have distance at least \(r\) from every anchor. On these \(v_i\le e^{-8\gamma}\). This loses more than \(2\gamma L\) in the sum because \((1-e^{-8\gamma})/2\ge 4(1-e^{-1})\gamma>2\gamma\). The two compatible true inputs \(1/(1-\eta)\) and \(v/(1+\eta)\) have disjoint acceptable intervals. The trivial one-query bound covers bounded \(L/r\).

If the requester instead specifies any per-call relative tolerance, even arbitrarily many coarse calls cannot remove the accuracy cost. Put \(\gamma=\epsilon\) and keep only calls at tolerance less than \(14\epsilon\) as anchors, plus the endpoints. Leave gaps of width less than \(2r\) identically one. On each longer gap take
\[
  t_i=\min(1,(i-x)/r,(y-i)/r),\qquad
  \log v_i=-8\epsilon(2t_i-t_i^2).
\]
The smooth shoulders have second derivative \(16\epsilon/r^2\le\lambda\) and meet the center plateau with derivative zero. The derivative jumps downward at anchor joins. Integrating against the triangular kernel for the second difference preserves the upper bound. Replies one are valid at all coarse queries on either true input \(1\) or \(v\), since \(e^{8\epsilon}-1\le8(e-1)\epsilon<14\epsilon\). The same mass separation applies. Combining with the accuracy construction of ConcaveBound proves that
\[
  \Omega(\min\{L,(1+L\sqrt\lambda)/\sqrt\epsilon\})
\]
calls at tolerance less than \(1024\epsilon\) are necessary. This order suffices for the accurate calls by using constant-precision search and \(\epsilon/2\)-accurate final values in the positive quadrature. The remaining queries include the logarithmic location cost. This is a statement about requested tolerances in a point oracle. It gives no automatic lower bound for computing a closed formula or evaluating many entries jointly.
