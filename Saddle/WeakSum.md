# Positive second log differences and deterministic summation

Private proposed theorem, 13 December 2026. The purpose is to remove the extra logarithm in the number of outer derivative queries above the [curvature threshold](SharpComposition.md). The proof uses the [local quadrature estimate](GridCrit.md).

The [independent check](WeakSumAudit.md) also covers a fixed noise level arbitrarily close to the requested accuracy.

## Theorem

A positive sequence \(f\) on \(L\) successive integers, available by point queries, satisfies
\[
         \Delta^2\log f_i\le\lambda,\qquad \lambda\ge0.
\]
With known rational upper bound \(\lambda\), the worst-case number of deterministic adaptive point queries for a relative estimate of its sum, \(0<\epsilon\le1/8\), is
\[
 \Theta\left(\min\left\{L,\ \log(2L)+
                    \frac{1+L\sqrt{\lambda}}{\sqrt{\epsilon}}\right\}\right).        \tag{1}
\]
The upper bound works with adversarial relative errors at most \(\epsilon/8192\). Divide each answer by \(1+\epsilon/8192\) to obtain lower estimates with ratio at most \(1+\epsilon/2048\). The lower bound holds even for exact responses. This counts calls to an unrestricted value oracle, independently of the cost of a specific formula for \(f\).

**Problem with a direct partition.** On blocks of length \(\lambda^{-1/2}\) the local quadrature estimate applies. Searching separately for a peak in every block can cost an extra logarithmic factor. The neighboring secants determine a shorter search interval and a coarser index spacing. The remaining log costs telescope.

## 1. A local algorithm with known slope bounds

A block contains \(w\) terms. Its second log differences are bounded above by \(1/w^2\). Suppose for consecutive terms in the block
\[
          V\le w(\log f_{i+1}-\log f_i)\le U .
\]
Write \(S=\max(|U|,|V|)\), \(D=\max(0,V,-U)\), and let \(\delta=\epsilon/32\). We claim it costs at most a constant times
\[
         \epsilon^{-1/2}
             +\log\frac{1+\min(w,S)}{1+\min(w,D)}                   \tag{2}
\]
queries to approximate its sum to relative error \(\epsilon/2\).

If \(D>0\), start at the known larger end and order terms from that end. Every step reduces the value by a factor at least \(e^{D/w}\). Keep the first
\[
              m=\min\{w,\lceil (w/D)\lceil\log_2(1/\delta)\rceil\rceil\}
\]
terms. The tail costs at most \(\delta\) of the block mass by comparing each skipped term with the term \(m\) steps earlier. When \(D=0\) keep every term, in either order. Positivity and the first-difference bounds apply in the new order with absolute slope at most \(S/w\).

Set
\[
            q=\max(1,\lfloor \delta w/(1+S)\rfloor).
\]
Group retained indices into successive groups of \(q\) terms and a possible shorter last group. Replace all values in a group by its first. For \(q=1\) this incurs no error, and otherwise ratios in a group lie in \([e^{-\delta},e^\delta]\). Evaluate the possible remainder with one call. For the complete groups, sum the representatives and multiply by \(q\). Their second log differences are at most \(q^2/w^2\) by summing the \(q^2\) original differences in a triangular convolution. This is at most \(1/L'^2\) when there are \(L'\ge1\) full groups. The [local algorithm](GridCrit.md) at tolerance \(\epsilon/8\) needs \(O(\log(2L')+\epsilon^{-1/2})\) queries. Empty sets contribute zero.

Indeed \(w/q\le 2(1+\min(w,S))/\delta\), and \(m/w\le 4(1+\log_2(1/\delta))/(1+\min(w,D))\), also when the ceiling returns one. Thus \(L'\le m/q\) yields (2), since \(\log(1/\epsilon)=O(\epsilon^{-1/2})\). The two approximations and the omitted tail fit the stated tolerance. The signs of the oracle errors play no role.

## 2. Charging the secant changes

Use direct summation when it is cheaper. For \(\lambda=0\) apply [LogSum](LogSum.md) directly. Otherwise take \(w=\min(L,\lfloor1/\sqrt\lambda\rfloor)\), using enumeration if \(w<2\). Partition the interval into consecutive full blocks of \(w\) and a possible shorter remainder. Index the terms from zero. Treat the first and last full blocks and any remainder by the [local estimate](GridCrit.md) at total cost \(O(\log(2L)+\epsilon^{-1/2})\). If the last block ends at the final index, treat the penultimate full block this way too. Use the interior rule only when both neighboring secants exist.

Sample each available endpoint \(jw\) once, and approximate
\[
             s_j=\log f_{(j+1)w}-\log f_{jw}
\]
by a rational \(\widehat s_j\) with absolute error at most one. It suffices to query relatively accurate dyadics, take logs of the mantissas, and use the binary exponent times \(\log2\) to constant **absolute** precision. If a binary exponent is huge, the number of bits required in \(\log 2\) is proportional to the bit length of that exponent.

For each remaining interior block \(j\) starting at \(jw\), put \(x=\widehat s_{j-1},\ y=\widehat s_{j+1}\). The scaled first differences satisfy the hypotheses of §1 with
\[
                         U=x+4,\qquad V=y-4.
\]
In fact each internal first difference is bounded above by any increment in the preceding block plus \(2w\lambda\), and bounded below by any increment in the following block minus \(2w\lambda\). Average, multiply by \(w\), and use \(w^2\lambda\le1\). Thus \(y\le x+8\).

Define \(\Phi(t)=\operatorname{sign}(t)\log(1+\min(w,|t|))\). Then
\[
    \log\frac{1+\min(w,S)}{1+\min(w,D)}
        \le O(1)+\Phi(x)-\Phi(y).                                  \tag{3}
\]
To check this, first use \(U,V\) on the right side. If both have the same sign the two sides agree before the constant. If \(V\le0\le U\), the difference of the signed logs bounds the log of the larger magnitude. Now \(\Phi\) is 1-Lipschitz, so replacing \(U,V\) by \(x,y\) costs at most eight.

The sum of these differences of secants two apart leaves at most four boundary terms of magnitude at most \(\log(1+w)\). Sampling all endpoints and handling the few exterior blocks now gives the upper bound in (1). The sum of positive block estimates needs no cancellation. Round globally relative to the largest term or block using binary exponents. The precision reserve permits this, as in [the original summation proof](LogSum.md).

## 3. Lower bound

The log-concave subclass already needs order \(\min(L,\log(2L)+\epsilon^{-1/2})\) queries by [the independent lower argument](ConcaveBound.md). For the other term let \(\lambda>0\) and answer one throughout. Include the endpoints as additional anchors even if they are unqueried. In each gap \([x,y]\) between consecutive anchors use
\[
             \log f_i=-\tfrac12\lambda(i-x)(y-i).
\]
This gives the required second log difference inside the gap and a nonpositive one across every join. All answers still agree with the constant sequence one.

Set \(h=\max(1,\lceil4\sqrt{\epsilon/\lambda}\rceil)\). If \(q+2\le L/(4h)\), at least half the indices are at distance at least \(h\) from every anchor. Their values are at most \(e^{-8\epsilon}\). The total fractional decrease is at least \((1-e^{-8\epsilon})/2\ge 4(1-e^{-1})\epsilon>2\epsilon/(1+\epsilon)\). The two sums have disjoint error intervals. Thus \(q=\Omega(\min(L,L\sqrt{\lambda/\epsilon}))\), using the trivial one-query requirement for bounded ratios. This proves (1).
