# Approximating dense permanents without a spectral gap

Private proposed theorem, 13 December 2026. This is a bit-complexity result for expanded matrices. The polynomial degree depends strongly on the entry bound. No practical acceleration follows from that degree. [Independent integration and bit construction](GapAudit.md) · [Literature scope](GapPrior.md) · [Nonbipartite extension](Graph.md).

## The claim

Fix \(\beta<\infty\). Given a complex symmetric matrix \(H\) of even order \(L\) with Gaussian rational entries, assume
\[
             \|H\|_{2\to2}\le1,\qquad \max_{ij}|H_{ij}|\le\beta/L.
\]
There is a deterministic algorithm of bit cost polynomial in input length and \(1/\epsilon\), \(0<\epsilon<1\), with
\[
         |\widehat h-\operatorname{haf}H|\le\epsilon e^{-L/2}.           \tag{1}
\]
All singular values are allowed to reach one. The error is additive. A small signed answer can require much more work to resolve in relative terms.

**Consequence for a permanent.** Let \(P\) be any nonnegative rational doubly stochastic \(n\times n\) matrix with \(\max P_{ij}\le\beta/n\). The bipartite dilation with off-diagonal blocks \(P,P^\top\) has norm at most one by the row and column sums, has entry constant \(2\beta\), and its hafnian is \(\operatorname{per}P\). The van der Waerden lower bound \(\operatorname{per}P\ge n!/n^n\ge e^{-n}\) gives a deterministic relative FPTAS, including zeros in the support, reducible matrices and arbitrarily small spectral gaps. This covers counting perfect matchings of every \(d\)-regular bipartite graph on \(n+n\) vertices with \(d\ge c n\) for any fixed \(c>0\). Divide its biadjacency matrix by \(d\) and restore \(d^n\).

**Derivative interpretation.** This is also a computation of \(\partial_{x_1}\cdots\partial_{x_L}\exp(x^\top Hx/2)|_0\). Repeated variables can be expanded into repeated labels. The complexity here counts \(L\), so this argument alone does not give polynomial cost in the bit length of repeated multiplicities. For the fixed-gap repeated problem see [the separate reduction](PerfectAlgorithm.md).

**Earlier methods.** [Yi, Theorem 3.1 and Corollary 3.5](https://arxiv.org/pdf/2609.04079#page=15) gives deterministic relative approximation under a fixed spectral margin. He uses truncation by the number of occupied coordinates after a Gaussian tilt. [Divoux and Wang, §3](https://arxiv.org/pdf/2610.23755#page=13) use a disk estimate for a related determinant equivalent. We use a disk estimate on just the small singular values. The changes of interest here are the explicit integration of every large singular direction, recentering the other directions at each integration node, and a residual bound that permits arbitrarily small local linear coefficients.

## 1. Exact reduction to polynomially many conditional products

Use a Takagi factorization \(H=AA^\top+CC^\top\), retaining in \(A\) the singular values greater than \(\sigma=1/64\). The two blocks consist of orthonormal columns scaled by square roots of the singular values. Thus \(A^*C=0,\ \|C\|^2\le\sigma\), and \(C^*C\) is real diagonal. The high block has \(r\le\beta^2/\sigma^2\) columns. In fact \(\|H\|_F\le\beta\), and \(\|H_{i:}\|^2\le\beta^2/L\) gives \(\|A_{i:}\|^2\le\beta^2/(\sigma L)\). Therefore
\[
                  J=CC^\top,\qquad |J_{ij}|\le B/L,
             \qquad B=\beta+\beta^2/\sigma .
\]
Only \(A,J\) need be computed.

Use independent standard real Gaussian vectors \(\xi,\zeta\). Wick's formula gives
\[
 \operatorname{haf}H=\mathbb E_\xi f(A\xi),\qquad
 f(v)=\mathbb E_\zeta\prod_{i=1}^{L}(v_i+(C\zeta)_i).
\]
The outer integrand is polynomial of degree at most \(L\). In each high coordinate use standard-normal Gaussian quadrature with \(M=L+1\) nodes. The resulting \(M^r\) terms are exact. With nodes \(x_j\) and weights \(\omega_j\),
\[
 |x_j|\le2\sqrt M,\qquad
 \sum_j\omega_j e^{x_j^2/2}\le e^2\sqrt M .
\]
Indeed the Jacobi matrix has off-diagonals \(\sqrt j,\ 1\le j<M\). Its first-coordinate spectral measure has the stated node bound by row sums. Its even moments count the nonnegative weighted walks returning to the first coordinate, a subset of those counted by the full Gaussian Jacobi matrix. They agree through degree \(2M-1\) since a removed walk needs at least \(2M\) steps. The full moments also follow by the elementary Hermite recurrence. Exponentiate the even-moment inequality at \((1-1/M)/2\) and use the node bound for the remaining exponential.

Consequently it suffices to approximate, at each tensor node \(x\),
\[
             e^{(L-\|x\|^2)/2} f(v),\qquad v=Ax,                      \tag{2}
\]
to absolute error \(\tau=\epsilon/[4(e^2\sqrt M)^r]\). The rescaled positive quadrature weights sum to at most \((e^2\sqrt M)^r\). This leaves room for rounding. The vector \(v\) has bounded entries in terms of \(\beta\) only.

## 2. A small covariance lemma with missing linear factors

Put \(a=1/100\). Let \(G\) and \(E\) partition the labels into regular and exceptional sets. Assume \(|w_i|\ge7/16\) on \(G\). For \(S\subseteq E\), let \(h=|S|\), \(X=C\zeta\) and
\[
 U_S=\mathbb E\prod_{i\in G}(1+X_i/w_i)e^{-X_i/w_i}
                                  \prod_{j\in S}(X_j/a).
\]
For sufficiently small fixed \(\eta>0\) depending only on \(\beta\), uniformly for \(h\le4\eta L\), we have
\[
 |U_S|\le C_0,\qquad
 \left|U_S-\sum_{k=0}^{p-1}U_{S,k}\right|\le(C_1p/L)^p,\quad
                         1\le p\le c L.                              \tag{3}
\]
Moreover \(U_{S,k}=0\) if \(h>2k\). Constants can be enlarged for the finitely many small \(L\). This assertion is independent of how the node and the \(w_i\) are chosen.

Here is a proof and coefficient rule. Dilate \(X\) by \(\sqrt t\). On \(|t|\le2\), \(|(1+z)e^{-z}|\le e^{|z|^2/2}\) and \(|z/a|\le a^{-1}e^{|z|^2/2}\) give the bound \(a^{-h}\exp(O_\beta(\sqrt L))\), by \(\|C\|^2\le1/64,\ \operatorname{tr}C^*C\le\beta\sqrt L\). The expectation is analytic in \(t\) by symmetry and domination.

Set \(D_{ii}=1/w_i^2\) on \(G\) and zero elsewhere. Absorb the quadratic exponential formally as in [the disk proof](CircleAudit.md), giving determinant factor \(\det(I+tJD)^{-1/2}\) and covariance \(K=(I+tJD)^{-1}tJ\). The factor and its reciprocal are uniformly bounded on the disk by the trace log, since \(\|tJD\|\le2\sigma(16/7)^2<1\), \(|\operatorname{tr}JD|\) and \(\|JD\|_F\) are bounded. The identity
\(K=tJ-t^2JD(I+tJD)^{-1}J\)
and the row and column bounds give \(|K_{ij}|\le C_\beta/L\). All transposes here are bilinear.

For \(U_{S,k}\), multiply that determinant factor by the Wick pairing of the coefficient of \(z^{2k}\) in
\[
       \prod_{j\in S}(z y_j/a)
       \exp\left(\sum_{i\in G}\sum_{m\ge3}
          \frac{(-1)^{m-1}z^{m-2}}m(y_i/w_i)^m\right)                \tag{4}
\]
with covariance \(K\), evaluated at \(t=1\). Keep \(t\) variable for the proof. With \(v'\) ordinary vertices and \(e\) pairs, \(h+\sum(m-2)=2k,\ e=k+v'\le3k\). The sum of absolute terms at index \(k\ge1\) is bounded by \((B_1 k/L)^k\), uniformly in \(S\). Indeed the index sums cost at most \(L^{v'}\), coefficient powers at most \(\max(a^{-1},16/7)^{6k}\), the number of ordered degree lists at most \(2^{2k}\), and \((2e-1)!!/v'!\le2^e(3k)^k\). This includes the case \(v'=0\). At index zero only the empty mark can contribute.

Take \(P=\lfloor c_1 L\rfloor\) with \(c_1\) small enough that these bounds decrease at least geometrically to \(P\). The partial sum is bounded on the disk. It agrees with the original Taylor series through degree \(P-1\) because \(K=O(t)\) and every omitted term has \(e\ge P\). The maximum principle after division by \(t^P\) bounds the error at one by
\(2^{-P}(a^{-h}\exp(O_\beta(\sqrt L))+O(1))\).
Choose \(\eta\) so \(4\eta\log(1/a)<c_1\log2/2\). The error is exponentially small. Truncating earlier and increasing \(C_1\) proves (3). This argument uses no convergence of the infinite expansion at one.

## 3. Centering each quadrature node

Put \(D_v=\sum_i(|v_i|-1)^2\). If \(D_v\ge\eta L\), return zero for (2). Indeed for \(y=v+C\zeta\), the bound \(\log u\le (u^2-1)/2-(u-1)^2/2\) and orthogonality give an absolute integrand in (2) of at most
\[
       \exp\big((\|C\zeta\|^2-D_y)/2\big)
           \le e^{-D_v/4}e^{\|C\zeta\|^2}.
\]
We used \(\sqrt{D_v}\le\sqrt{D_y}+\|C\zeta\|\). Integration costs \(\exp(O_\beta(\sqrt L))\). The resulting exponential error is sufficient for \(\log(1/\tau)\le c_2 L\) with \(c_2\) small. Larger accuracy requests are handled exactly below.

Otherwise choose \(E=\{i:|v_i|<1/2\}\) and \(G=E^c\). Then \(|E|\le4D_v\). Solve
\[
 w=v+Jg(w),\qquad g_i(w)=\begin{cases}1/w_i&i\in G,\\0&i\in E,\end{cases}
                 \qquad u=C^\top g(w).
\]
Only \(w\) and \(u^\top u=g(w)^\top Jg(w)\) are needed. At \(v\), \(\|g(v)-\bar v\|\le3\sqrt{D_v}\). Since \(J\bar v=0\), on the region
\(\|w-v\|\le4\sigma\sqrt{D_v},\ \|w-v\|_\infty\le1/16\),
the vector \(g(w)-\bar v\) has norm at most \(4\sqrt{D_v}\). Its image under \(J\) satisfies both bounds by \(\|J\|\le\sigma\) and \(\|J_{i:}\|_2\le B/\sqrt L\), shrinking \(\eta\) if needed. The map contracts in Euclidean norm with constant \(\sigma(16/7)^2<1\). In particular \(|w_i|\le9/16\) on \(E\).

Translate the standard normal by \(u\). Testing exponentials proves the complex translation identity for every polynomial. The result is
\[
 f(v)=e^{-u^\top u/2}\prod_{i\in G}w_i
       \sum_{S\subseteq E}a^{|S|} U_S\prod_{j\in E\setminus S}w_j.       \tag{5}
\]
All marks share the same shift. After replacing \(U_S\) by (3), the error in (2) is at most \((C_1p/L)^p\) times
\[
 \exp((L-\|x\|^2-\Re u^\top u)/2)
                \prod_{i\in G}|w_i|\prod_{j\in E}(|w_j|+a).            \tag{6}
\]
This quantity is at most one. To see it use \(\log y\le y-1\) and \(\log(y+a)\le y-1+a\). On \(E\), \(a\le(y-1)^2/4\) for \(y=|w_i|\le9/16\). Also \(\|w\|^2=\|v\|^2+\|Cu\|^2\) and \(\|v\|\le\|x\|\). Thus the log of (6) is bounded by
\[
                 (1+\sigma)\|u\|^2/2-D_w/4 .
\]
Since \(C^\top\bar v=0\),
\[
 u=(C^*C)\bar u+C^\top(g(w)-\bar w),\qquad
 \|g(w)-\bar w\|\le4\sqrt{D_w}.
\]
For regular indices this uses \((1+|w_i|)/|w_i|\le1+16/7\), and the exceptional ratio is at most \(9/7\). Therefore \(\|u\|^2\le16\sigma D_w/(1-\sigma)^2\), proving the assertion. This estimate prevents any loss exponential in the number of exceptional coordinates.

## 4. Cost and finite precision

For \(\log(1/\tau)>c_2 L\) or \(L\) below a fixed threshold, compute the rational hafnian by the subset pairing recurrence in \(O(L^2 2^L)\) operations. This is polynomial in \(L,1/\epsilon\) on that branch. Otherwise choose the least \(p\le c L\) for which \((C_1p/L)^p\le\tau/2\). The constants can be fixed with \(c_2\) sufficiently small. Minimality gives \(p\log(eL/p)=O(\log(L/\epsilon))\).

In (5) enumerate only \(|S|\le2p-2\). In (4) every nonzero monomial has total \(y\)-degree at most \(6p\). The number of subsets times the number of such monomials is \(\exp(O(p\log(eL/p)))\). Multiply the one-coordinate polynomials truncated by \(z\)-degree. Compute all Wick moments by the single-slot recurrence in [the total-degree algorithm](PerfectAlgorithm.md). This sums the pairings without a factorial enumeration. The number of operations including all nodes is polynomial in \(L,1/\epsilon\).

For clarity, rational inputs also permit bit implementation. The next paragraphs give one deliberately conservative route.

* Only the high Takagi columns need to be represented. For \(H=R+iS\) with real symmetric \(R,S\), take the positive eigenvalues above \(\sigma\) of the real symmetric block matrix with block rows \((R,S),(S,-R)\). A normalized eigenvector \((x,y)\) of eigenvalue \(\lambda>0\) gives \(H\overline{(x+iy)}=\lambda(x+iy)\). Real orthonormal positive eigenvectors give complex orthonormal columns since the real complex structure exchanges positive and negative eigenspaces. Scale each by \(\sqrt\lambda\). The number of selected vectors is bounded in terms of \(\beta\). Compute \(J=H-AA^\top\). The Gaussian nodes are roots of the monic integer Hermite recurrence. Their weights follow by the first-coordinate eigenvector formula, equivalently the reciprocal sum of the squares of the orthonormal polynomials of degrees below \(M\).
* Real algebraic root isolation, nullspace calculation by minors and Gram-Schmidt here involve only a fixed number of algebraic generators per node, each of polynomial degree and polynomial logarithmic height. The total field degree is polynomial, with an exponent depending on \(\beta\). One may use a tower with isolating intervals and standard exact real algebraic arithmetic. The threshold for \(E\) uses squared moduli, without a sum of radicals. For \(D_v\) use absolute error at most \(\eta L/8\), allowing either decision in an overlap. For example, discard when the estimate exceeds \(3\eta L/4\). The discarded nodes have \(D_v\ge\eta L/2\), which merely reduces \(c_2\). A deeply converged shift can be found by rounded contraction in polynomial precision and polynomially many iterations. The set \(G\) stays a fixed distance from division by zero. Rounding can use an enlarged box and a geometric perturbation bound, or the final residual bound for the contraction.
* Matrix inversion in the residual has a fixed norm margin. The determinant branch can be computed by the leading Schur pivots of \(I+JD\), all with positive real part along the path from zero, by strict accretivity. On the valid box the magnitudes of all scalar products, powers, moment values, Taylor coefficients and first derivatives with respect to their bounded inputs are at most \(\exp(\operatorname{poly}(L))\). One explicit estimate is obtained by bounding each of at most \(6L\) legs by a fixed constant times \(L\), the number of pairings by \((6L)!\), and all subsets by \(2^L\), increasing the exponent constant for truncated array convolutions. Cofactors and reciprocal pivots have at most exponential size by the same norm margin. The two scalar exponentials in (2) and (5) have arguments \(O_\beta(L)\). Thus absolute errors \(2^{-\operatorname{poly}(L,b_{\rm in},\log(1/\epsilon))}\) suffice, where \(b_{\rm in}\) is the input length. Equivalently use the product of bounded local Lipschitz constants over the polynomially many arithmetic gates, which still needs only polynomially many guard bits in \(L,b_{\rm in},1/\epsilon\). This concerns worst-case bit cost only. Exponentials can use range reduction and the usual factorial series.

With rounding charged to the unused error allowance, the positive quadrature weights in §1 complete (1). The same additive guarantee for a fixed number of deleted labels follows by applying the theorem to the principal submatrix, since neither norm nor entry constant increases when expressed at its new size. Omitted labels in a bipartite matrix may leave unequal sides, in which case the corresponding full pairing is zero. No universal relative lower bound on the minors is presumed.
