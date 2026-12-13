# Binary-order differentiation through a scalar outer function

Private proposed result, 13 December 2026. The input gives the quadratic explicitly. We use the [binary perfect matching algorithm](BinaryGraph.md), and for one of the two input classes the [positive scaling reduction](ScaleCrit.md). The summation step below also works with any independent algorithm meeting the stated fixed-size oracle guarantee.

An [independent review](CompositionCrit.md) covers the normalizations, an alternative summation rule and sparse outer derivatives. [Improved query bound](LogSum.md) · [Checks with noisy values](composition/README.md) · [Known results on matching sizes](SizePrior.md).

## 1. Outputs and assumptions

Let \(N\in\mathbb Z_{>0}^d\) have binary entries, \(n=\sum N_i\), and put
\[
 P(z)=c+a^\top z+z^\top Qz/2,\qquad
 W_{ij}=Q_{ij}/(a_i a_j),
\]
where \(a_i>0\) and \(Q=Q^\top\ge0\) are rational. Take rational \(c\) for the examples. Suppose either

1. \(WN=\lambda\mathbf1\) for some \(\lambda>0\), and \(\max W_{ij}\le\beta\lambda/n\), or
2. \(0<w\le W_{ij}\le\kappa w\) for every \(i,j\), including the diagonal.

Here \(\beta,\kappa\) are fixed. There is no lower bound on nonzero entries in case 1, which permits a disconnected support. The case \(Q=0\) requires just one outer derivative per target.

For any fixed nonnegative integer \(s\), consider all
\[
             D_{b,h}=\partial^N [z^b g^{(h)}(P(z))](0),
                        \quad |b|_1,h\le s.
\]
For \(s\ge2\) these include the value and all raw coefficient gradients. For a gradient take \(h=1\) and insert the corresponding monomial. A diagonal entry of the symmetric matrix contributes an additional factor \(1/2\). Higher parameter derivatives add insertions and increase \(h\). The parameters here are formal independent coefficients, even at zeros and on the boundary of a promise.

Assume \(G_j=g^{(j)}(c)\ge0\) through order \(n+s\). Given a binary index, we can recognize zeros and approximate each positive \(G_j\) to relative tolerance \(\rho\) in deterministic time polynomial in input length and \(1/\rho\), using a binary mantissa and exponent. The positive indices form a known integer interval, possibly empty. On triples of positive indices assume
\[
          G_{j-1}G_{j+1}/G_j^2\le1+\frac1{j-1},\qquad j\ge2.          \tag{1}
\]
Then all the requested outputs have a deterministic relative FPTAS with exact zeros and the same output format. The time is polynomial in the input bit length and \(1/\epsilon\) for fixed parameters. No enumeration up to the total derivative order occurs.

## 2. One coefficient for a prescribed number of pairs

Discard \(b\nleq N\). Write \(M=N-b,\ l=n-|b|_1\). Make \(M_i\) labels of type \(i\) for the definition only. Let \(m_k\) be the total weight of matchings of size exactly \(k\), with pair weight \(W_{ij}\), leaving other labels unmatched. By the product rule or the labeled partition formula,
\[
 D_{b,h}=\left(\prod_i (N_i)_{b_i} a_i^{M_i}\right)
                 \sum_{k=0}^{\lfloor l/2\rfloor}m_k\,G_{l-k+h}.         \tag{2}
\]
The factorial is falling. Every label appears once in the product of the \(a_i\), and each pair replaces two such factors by a quadratic entry via \(W\). There are \(l-k\) differentiation blocks. No factorial in that number remains. The term \(k=0\) has \(m_0=1\) even for \(l=0\).

For \(k>0\) let \(r=l-2k\). In a perfect matching of the original labels and \(r\) additional labels, forbid additional labels to pair together. Give every cross edge to an additional label weight one. By [Friedland and Levy, Theorem 3.1](https://arxiv.org/pdf/cs/0607135#page=5), its hafnian is \(r!m_k\). Treat the additional labels as a single new type, omitted for \(r=0\).

**Case 1.** Before deleting \(b\), use the following rational balanced matrix on the orders \(N,r\)
\[
 \widehat Q =
 \begin{pmatrix}
            (1-r/n)W/\lambda & \mathbf1/n\\
            \mathbf1^\top/n & 0
 \end{pmatrix}.
\]
The row sums after expanding labels are one and the entry bound at size \(n+r\) is \(2\max(1,\beta)/(n+r)\). The diagonal enters the degree sum before any prescribed deletions. Apply the [binary theorem](BinaryGraph.md) with marker \((b,0)\) and divide by
\[
            \left(\prod_i (N_i)_{b_i}\right) r!\,
                   n^{-r}((1-r/n)/\lambda)^k .
\]
This is strictly positive since \(k>0\). The theorem permits odd original order with a fixed odd deletion, leaving even size. For \(r=0\) omit the final row and column throughout.

**Case 2.** Start from the surviving types of positive order \(M_i\). For \(r>0\) the augmented matrix with original block \(W\) and cross weights one has a positive tilt. Indeed send \(rM_i/l\) incidences to the additional type. Allocate the remaining degrees \(v_i=2k M_i/l\) by rates \(v_i v_j/((1+\mathbf1_{i=j})\sum v_i)\) on all unordered original pairs. This gives an interior feasible point. For \(r=0\) use the same choice without the extra type. Entropy minimization or [the scaling proof](ScaleCrit.md) yields positive \(x_i\) satisfying
\[
     M_i=x_i((Wx)_i+y),\qquad S=\sum x_i,\qquad y=r/S.
\]
The \(x_i/M_i\) are within factor \(\kappa\) of one another, hence at most \(\kappa S/l\). Also \(w S^2\le x^\top W x=2k\le l\). Thus normalized original entries are at most \(\kappa^3/l\), and normalized cross entries \(x_i/(M_i S)\) are at most \(\kappa/l\). The additional variable is omitted if absent. The cap at order \(l+r\) is at most \(2\kappa^3/(l+r)\). Apply the positive scaling reduction for the augmented hafnian and divide by \(r!\).

All known factors in these procedures can be handled with logs to small absolute error using binary range reduction and Stirling with the elementary bounded remainder, or exact factorials at small orders. The number of bits needed to account for multiplication by \(n\) is logarithmic in \(n\). Zeros of \(m_k\) are decided separately from its magnitude.

## 3. Why binary search applies even to reciprocal powers

Every smaller submatching of a positive matching is positive. Thus \(m_k>0\) exactly on \(0\le k\le K\), and binary search with the support oracle finds \(K\). The [weighted Heilmann–Lieb theorem](https://www2.math.upenn.edu/~jhaglund/books/rook.pdf#page=22) gives only real negative zeros for \(\sum_k m_k t^k\). Equivalently one can apply it to \(\sum_k(-1)^k m_k x^{l-2k}\) and substitute \(-1/x^2\). Newton's inequalities give
\[
             \frac{m_{k-1}m_{k+1}}{m_k^2}
                     \le \frac{k}{k+1}\frac{K-k}{K-k+1}
                       \qquad(0<k<K).
\]
For \(j=l-k+h\) at such a \(k\), \(j-1\ge K-k>0\). Therefore (1) proves log concavity of \(f_k=m_kG_{l-k+h}\) on its interval of positivity. Intersect the known two intervals first. An empty intersection gives zero. No growth test involving ratios at adjacent nearly equal values is needed.

## 4. Summing a log-concave sequence with relative point queries

Here is an explicit elementary rule, also valid independently of (2). Let a positive log-concave sequence be supported on a known interval of length \(L\). Fix \(0<\delta<1/8,\ R=1+\delta\), and query lower values \(u_i\le f_i\le R u_i\). A relative estimator at sufficiently smaller tolerance, divided by its upper error factor and rounded down, gives this interface. Cache the resulting answers.

Start with the full interval \([a,b]\). For \(b-a\ge3\) put \(t=\lfloor(b-a)/3\rfloor\), \(x=a+t,\ y=b-t\). If \(u_x\le u_y\), discard the part up to \(x\) inclusive. Otherwise discard the part from \(y\) inclusive. Record both values. At the end query every remaining index. Let \(M=u_p\) be the greatest recorded lower value. Then
\[
                         M\le f_p\le\max f\le R^2 M .
\]
For example, if the left part is discarded then \(f_x/f_y\le R\). Concavity of the log gives \(f_i/f_x\le R^{(x-i)/(y-x)}\le R\) for every discarded \(i\). The other direction is the same with indices reversed. Each discarded maximum is compared to an actual recorded value, so errors do not accumulate across steps.

For \(j=2,\ldots,J\) put \(t_j=M R^{-j}\), stopping with \(L t_{J+1}\le\delta M\). Locate a left and right boundary by bisection between \(p\) and a fictitious zero just outside each end. Declare a point in when \(u_i\ge t_j\). Let \(A_j\) be the integer interval between the two inside endpoints. The oracle answers need not be monotone. Both endpoints have true value at least \(t_j\), so the intervening interval does too. The adjacent outside points have value less than \(R t_j<f_p\). By log concavity, all farther points are below \(R t_j\). Hence
\[
       \{i:f_i\ge R t_j\}\subseteq A_j\subseteq\{i:f_i\ge t_j\}.
\]
Return \(B=\sum_{j=2}^J(t_j-t_{j+1})|A_j|\). The contribution of \(i\) lies between \(\min(t_2,f_i/R^2)-t_{J+1}\) and \(f_i\), even if that lower bound is negative. Since \(t_2\ge f_i/R^4\),
\[
              (R^{-4}-\delta)\sum_i f_i\le B\le\sum_i f_i.
\]
The number of calls is \(O(\delta^{-1}\log(L/\delta)\log(2L))\). Use \(\delta=\epsilon/16\) with the remaining tolerance allocated to ordinary arithmetic and the prefactor of (2). In the level sum factor out \(M\) first. The remaining powers of the rational \(R\) have polynomial bit length. Comparisons with an answer whose binary exponent is very far from that of \(M\) need only an exponent comparison. This avoids forming a number with exponentially many leading zeros.

## 5. Outer functions

* \(g(t)=t^p\) for any binary nonnegative integer \(p\), \(c\ge0\). Falling factorials times \(c^{p-j}\) give the derivatives. At \(c=0\) the only nonzero index is \(p\).
* \(g(t)=(1-t)^{-\alpha}\) for rational \(\alpha>0\), \(c<1\). Here \(G_j=(\alpha)^{\overline j}(1-c)^{-\alpha-j}\) with rising factorial. The ratio in (1) is \(1+1/(\alpha+j-1)\). In particular this includes the reciprocal of a quadratic and its coefficient gradients. The positive first factor \(\alpha\) can be separated before Stirling if it is tiny. For a rational argument too small for the desired Stirling remainder, shift up using at most \(O(1/\rho)\) gamma recurrence steps and sum their logs. All logs need only polynomially many bits, including when \(\alpha\) is very large.
* \(g(t)=\exp(t)\) and \(g(t)=-\log(1-t)\) with \(0\le c<1\) for the logarithm. For the latter, the positive derivatives of order \(j\ge1\) are \((j-1)!(1-c)^{-j}\). If \(c>0\), inequality (1) need only be checked at \(j\ge2\).

The reciprocal and logarithm allow a scalar outer sequence that is itself log convex. This use of the matching coefficients matters. Merely assuming positive outer derivatives would not ensure log concavity, since a polynomial can realize any given positive derivative sequence at zero. The algorithm makes no general signed relative-error claim.
