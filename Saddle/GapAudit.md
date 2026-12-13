# Dense complex hafnians without a spectral gap

Private internal mathematical audit, 13 December 2026. I find the proposed analytic estimates valid. The uniform estimate for arbitrarily many marked labels follows by charging each mark a fixed small constant before applying the disk argument. I give an independent integration rule and a way to keep exact orthogonality in a bit implementation. These are asymptotic bounds. They give neither a practical polynomial degree nor a guarantee for machine precision.

## Claim under review

Fix \(\beta\ge1\). Given a complex symmetric \(L\times L\) matrix with \(L\) positive and even,
\[
 \|H\|_2\le1,\qquad |H_{ij}|\le \beta/L ,
\]
one can deterministically approximate \(\operatorname{haf} H\) to absolute error \(\epsilon e^{-L/2}\), in time polynomial in \(L,1/\epsilon\) for \(0<\epsilon\le1\). For rational real and imaginary parts, include input bit length in the polynomial. This is slightly stronger than the requested scale since
\[
 \log (L-1)!!=\sum_{j=1}^{L/2}\log(2j-1)
 \ \ge\ \tfrac12\int_0^L\log x\,dx=\tfrac L2(\log L-1)
\]
by midpoint concavity. For a nonnegative doubly stochastic \(n\times n\) matrix \(M\) with \(\max M_{ij}\le b/n\), use the symmetric dilation with off-diagonal blocks \(M,M^T\), \(L=2n,\ \beta=\max(1,2b)\). Its norm is one by the row and column sum bounds. Its hafnian equals the permanent, which is at least \(n!/n^n\ge e^{-n}\) by van der Waerden. This gives a relative approximation in that class. The general complex assertion is additive only.

## 1. Split and integrate

Take \(q=10^{-6}\), \(a=10^{-2}\). Keep Takagi singular values at least \(q/2\) as high modes. Then
\[
 H=AA^T+K,\quad K=CC^T,\quad A^* C=0,\quad
 \|A\|\le1,\quad \|K\|=\|C\|^2\le q,\quad |K_{ij}|\le B/L .
\]
Here \(A\) has \(d\le 4\beta^2/q^2\) columns since \(\|H\|_F\le\beta\). Its row norms squared are at most \(2\beta^2/(qL)\) by comparing the positive singular values with their squares in \(\|H_{i:}\|^2\). We may take \(B=2\beta+8(\beta+1)^2/q\), allowing slack for rounding. The total number of columns of \(A,C\) can be taken at most \(L\). Matrix norms without subscripts are spectral. Stars denote conjugate transpose, while pairings use transposes.

For independent standard real normals \(x,\zeta\) of the corresponding dimensions set \(X=C\zeta,\ f(v)=\mathbb E_\zeta\prod_i(v_i+X_i)\). Wick's identity gives
\[
 e^{L/2}\operatorname{haf}H=\int_{\mathbb R^d}g(x)\,dx,\qquad
 g(x)=(2\pi)^{-d/2}e^{(L-\|x\|^2)/2} f(Ax).
\]
A tensor trapezoid rule suffices. With \(\widehat g(y)=\int e^{-iy^Tx}g(x)\,dx\), Gaussian translation gives
\[
 \widehat g(y)= e^{(L-\|y\|^2)/2}\,
 \mathbb E_{x,\zeta}\prod_i\big(A(x-iy)+C\zeta\big)_i .
\]
This is the moment generating identity for a polynomial. Orthogonality bounds the squared norm inside by \(\|x\|^2+\|y\|^2+\|\zeta\|^2\). The scalar inequality \(r\le\sqrt{2/\mathrm e}\,e^{r^2/4}\) and Gaussian integration therefore give
\[
 |\widehat g(y)|\le 2^L e^{-\|y\|^2/4},
 \qquad |g(x)|\le 2^L e^{-\|x\|^2/4}.
\]
The second bound uses the same argument with \(x\) fixed and \(y=0\). By Poisson summation for a polynomial times a Gaussian, the infinite grid of mesh \(h_0=1/\lceil\sqrt L\rceil\) has aliasing error at most \(2^L\sum_{k\ne0}e^{-\pi^2L\|k\|^2}\). Omitting grid points with \(\|x\|_\infty>8\sqrt L\) costs at most \(2^Le^{-8L}(1+\sqrt{8\pi})^d\) by keeping half the Gaussian for summation. Both errors are \(O_d(e^{-6L})\). There are \(O_d(L^d)\) points. If \(d=0\) the integral is one evaluation.

## 2. Localization and the translation

Fix \(x,\ v=Ax\), write \(E(y)=\sum_i(|y_i|-1)^2,\ E=E(v)\), and put \(G_x=e^{(L-\|x\|^2)/2}f(v)\). The elementary inequality
\[
 \log r\le r-1=\tfrac12(r^2-1)-\tfrac12(r-1)^2
\]
and \(v^*X=0\) bound the absolute weighted integrand by \(e^{(\|X\|^2-E(v+X))/2}\). Since \(E(v+X)\ge E/2-\|X\|^2\),
\[
 |G_x|\le e^{-E/4}\mathbb E e^{\|X\|^2}
 \le \exp\{-E/4+B\sqrt L/(1-2q)\}.
\]
Indeed \(\operatorname{tr} C^*C=\|K\|_*\le B\sqrt L\) for a Takagi factor, and its squared norm is at most \(q\). Thus for \(E\ge\eta L\) with \(\eta=(a/(4B))^2\) this is \(\le e^{-E/8}\) for sufficiently large \(L\).

Now suppose \(E\le\eta L\). Let \(J=\{i:|v_i|<1/2\}\), \(I=J^c\), so \(s=|J|\le4E\). Define
\[
 r_i(z)=
 \begin{cases}
 (v_i+z_i)^{-1}-\bar v_i,& i\in I,\\
 -\bar v_i,&i\in J.
 \end{cases}
 \qquad z=Kr(z).
\]
The map \(r\) has \(\|r(0)\|\le3\sqrt E\) and Lipschitz constant at most \(5\) in Euclidean norm on \(\|z\|_\infty\le a\). On the additional ball \(\|z\|\le4q\sqrt E\) this gives \(\|r(z)\|\le4\sqrt E\). The two balls are preserved by \(Kr\), since its row estimate is \(4B\sqrt{E/L}\le a\). Contraction by \(5q\) proves existence and uniqueness there.

Take \(u=C^Tr(z),\ w=v+z,\ b_i=1/w_i\) on \(I\), \(b_i=0\) on \(J\). Then \(C^T\bar v=0\) gives
\[
 u=C^Tb,\quad Cu=z,\quad u^Tu=r(z)^T z,\quad
 \|u\|\le4\sqrt q\sqrt E .
\]
The Gaussian shift identity for polynomials \(\mathbb EP(\zeta)=e^{-u^Tu/2}\mathbb E[e^{-u^T\zeta}P(\zeta+u)]\) is valid also for complex \(u\) by the generating function. It yields
\[
 G_x=N_x\,\mathbb E
 \left[\prod_{i\in I}(1+b_i X_i)e^{-b_iX_i}
 \prod_{i\in J}(w_i+X_i)\right],\qquad
 N_x=e^{(L-\|x\|^2-u^Tu)/2}\prod_{i\in I} w_i .
\]
Combining this factor with the small-coordinate weights gives
\[
\begin{aligned}
 \log\left(|N_x|\prod_{i\in J}(|w_i|+a)\right)
 &\le \tfrac12(L-\|v\|^2+\|u\|^2)+\sum_i(|w_i|-1)+as\\
 &=\tfrac12(\|z\|^2+\|u\|^2-E(w))+as\le -0.45 E .
\end{aligned}
\]
For the equality use \(v^*z=0\), and for the final inequality use \(\sqrt{E(w)}\ge(1-4q)\sqrt E\). No lower bound on a bad coordinate is required.

## 3. A uniform marked disk estimate

This is the step that permits all \(s\) small-coordinate factors at once. For any fixed \(S\subseteq J\), put \(m=|S|\), \(D=\operatorname{diag} b\), \(Y=\sqrt t X\), and
\[
 R_S(t)=\mathbb E\left[\prod_{i\in I}(1+b_iY_i)e^{-b_iY_i}
                         \prod_{i\in S}(Y_i/a)\right],\qquad
 F_S(t)=\det(I+tDKD)^{1/2}R_S(t).
\]
The determinant branch starts at one. The estimate will be uniform even if \(m\) is linear in \(L\). In particular, no free constant is raised to \(s\) in the final tail bound.

On \(|t|\le 2\), use \(|1+y|e^{-\Re y}\le e^{|y|^2/2}\), \(|y|\le e^{|y|^2/2}\), \(\|D\|\le1/a\) and \(I\cap S=\varnothing\). The absolute integrand is at most \(e^{\|X\|^2/a^2}\). Its expectation is at most \(\exp(B\sqrt L/(a^2-2q))\). This also justifies analytic integration and the sign symmetry in \(\sqrt t\). Both square-root determinant factors of exponents \(1/2,-1/2\) are bounded by a constant depending only on \(\beta\). Indeed \(M=DKD\) has \(|\operatorname{tr}M|\le B/a^2,\ \|M\|_F\le B/a^2,\ 2\|M\|\le2q/a^2<1\), and \(|\operatorname{tr}M^j|\le\|M\|_F^2\|M\|^{j-2}\) for \(j\ge2\). Apply the trace-log power series.

As a formal Taylor identity at zero, the quadratic Gaussian tilt in \(F_S\) leaves Wick covariance
\[
 K_t=tK-t^2KD(I+tDKD)^{-1}DK .
\]
Indeed integrating \(e^{-Y^TD^2Y/2+\lambda^TY}\) gives the inverse square root determinant times \(e^{\lambda^TK_t\lambda/2}\) by the real Gaussian formula with a complex symmetric quadratic perturbation of norm \(<1\). Differentiation proves the polynomial version. The remaining formal expression to pair is
\[
 \prod_{i\in S}(Y_i/a)\ 
 \exp\!\left(\sum_{i\in I}\sum_{j\ge3}(-1)^{j-1}b_i^jY_i^j/j\right).
\]
The logarithmic expansion is used only coefficientwise. At Taylor order \(l\), total leg degree at most \(2l\) suffices on both sides since \(Y\) scales as \(\sqrt t\) and \(K_t=O(t)\). There is no analytic expansion of logarithms at unbounded Gaussian samples.

For an ordered list of \(v'\) ordinary vertices of degrees \(j_\nu\ge3\), include the \(m\) marked legs and let
\[
 2k=m+\sum_\nu(j_\nu-2),\qquad e=k+v'\le3k .
\]
Only integer \(k\) survives. Write \(A_{k,S}(t)\) for the Wick sum at this excess, with the factor \(1/v'!\) from exponentiation. In particular \(A_{0,S}=\mathbf1_{S=\varnothing}\). One has \(A_{k,S}=O(t^k)\), including the case of no ordinary vertices. On the larger disk the row norm of \(K\) gives
\[
 |(K_t)_{ij}|\le\kappa/L,\qquad
 \kappa=2B+\frac{4B^2/a^2}{1-2q/a^2}.
\]
For fixed \(m,k\) the count of all ordered degree lists over all lengths is at most \(4^k\) by compositions of \(2k-m\), including the empty list when \(2k=m\). There are at most \(L^{v'}\) label assignments. Coefficients per leg cost at most \(1/a\), including every marked leg. Finally
\[
 (2e-1)!!/v'!\le2^e e!/v'!\le2^e(3k)^k .
\]
Thus even the sum of absolute terms at fixed \(k\ge1\) is bounded by
\[
 (B_1 k/L)^k,\qquad B_1=12\max(1,2\kappa/a^2)^3 .
\]

Take \(P=\lfloor L/(4\mathrm e B_1)\rfloor\). These bounds decrease with ratio at most \(1/4\) up to \(P\). The difference \(F_S-\sum_{k<P}A_{k,S}\) vanishes to order at least \(P\). Dividing by \(t^P\) and applying the maximum principle shows its modulus on the unit disk is at most \(2^{-P}\exp(O_\beta(\sqrt L))\), hence at most \(e^{-c_\beta L}\) for sufficiently large \(L\). If \(m>2P\) the truncated sum is simply empty. In all cases the division by \(t^P\) is justified. This is a finite analytic remainder argument.

Consequently, for \(1\le p\le P\), writing \(D_0=\det(I+DKD)^{-1/2}\),
\[
 |R_S(1)|\le C,\qquad
 \left|R_S(1)-D_0\sum_{k<p}A_{k,S}(1)\right|
 \le C\big[(B_1p/L)^p+e^{-c_\beta L}\big].
\]
The actual marked expectation carries \(a^m\). Sum over \(S\subseteq J\) with weights \(a^{|S|}\prod_{i\in J\setminus S}w_i\). The absolute weight sum is exactly \(\prod_{i\in J}(|w_i|+a)\). Section 2 therefore proves the uniform bound \(|G_x|\le C e^{-E/8}\) for all \(x\), and for \(E\le\eta L\) the truncation error is at most
\[
 C e^{-0.45E}\big[(B_1p/L)^p+e^{-c_\beta L}\big].
\]
This controls the modulus of the expectation, without claiming a comparable bound for the expected absolute integrand.

## 4. Complexity and cutoff

Let \(T=\log(1/\epsilon)+(d+2)\log(2L)+C_\beta\) with a sufficiently large fixed additive constant. The exact hafnian recurrence that pairs the first surviving label with each other surviving one costs \(O(L2^L)\) operations with memoization. Use it for all bounded \(L\) and whenever \(T\ge c_0L\), with \(c_0>0\) a sufficiently small fixed constant. This cost is polynomial in \(L,1/\epsilon\) on that branch because \(2^L\le e^{(\log2)T/c_0}\).

Otherwise discard grid points where an estimate of \(E\) within \(1/4\) exceeds \(8T+1\). The total normalized discarded error is \(O_\beta(L^d e^{-T})\). All retained points satisfy \(E\le 8T+2\le\eta L\) and \(s\le 32T+8\). Choose the least \(1\le p\le P\) with
\[
 p\log(L/(B_1p))\ge T.
\]
Such a \(p\) exists by the size of \(P\) and smallness of \(c_0\). Also ensure \(c_0<c_\beta\). One may round \(T\) up by a bounded amount and use comparisons of rational powers against a dyadic tolerance. Summing the previous per-node estimates and the quadrature error gives the requested bound with room for arithmetic errors. Minimality implies \(p\log(\mathrm e(L+6p)/(6p))=O_\beta(T)\). For \(p\ge2\) use the failed test at \(p-1\), the monotonicity of \(\log(L/(B_1p))\) and its positive constant lower bound in this range. For \(p=1\) use \(T\ge\log L\).

An explicit computation uses a variable \(z_0\) recording \(2k\). In each good coordinate form the univariate series
\[
 \exp\!\left(\sum_{j=3}^{6p}(-1)^{j-1} b_i^j Y_i^j z_0^{j-2}/j\right)
\]
and use the factor \(w_i+z_0Y_i\) at each bad coordinate. Multiply retaining powers of \(z_0\) below \(2p\) and total \(Y\)-degree at most \(6p\). This already includes cancellation of each factor \(a\) against its marked division by \(a\). Apply the Wick recurrence with covariance \(K_1\), extracting and summing the even powers of \(z_0\) below \(2p\). In multi-index notation, \(M_0=1\), odd moments vanish, and for \(\alpha_i>0\),
\[
 M_\alpha=\sum_{j:\alpha_j>\mathbf1_{i=j}}
 (\alpha_j-\mathbf1_{i=j})(K_1)_{ij}\,M_{\alpha-e_i-e_j}.
\]
Finally multiply by \(N_xD_0\). The number of multi-indices needed is at most \(\binom{L+6p}{6p}=\exp(O_\beta(T))\). Even naive truncated convolution is polynomial in this count and \(L\). An extra \(2^s\) is affordable but unnecessary when storing all coordinates in the same degree table. This computation avoids enumerating the pairings themselves.

## 5. A deterministic bit implementation

The following details avoid assuming a computable separation between distinct positive singular values. Allow the high cutoff to vary between \(q/4\) and \(q/2\), which changes the bound on \(d\) to \(D_*=\lceil16\beta^2/q^2\rceil\) and the row norm squared bound to \(4\beta^2/(qL)\). The slack in \(B\) already covers this.

**High subspace.** Form the real symmetric rational matrix
\[
 T_0=\begin{pmatrix}\Re H&\Im H\\ \Im H&-\Re H\end{pmatrix}.
\]
Under the real-to-complex map \(J_0=[I\ \ iI]\) this acts by \(z\mapsto H\bar z\). Its positive eigenvalues are the positive Takagi singular values, with negative partners given by multiplication of eigenvectors by \(i\). Thus orthonormal real eigenvectors of positive eigenvalues go to complex orthonormal vectors, since their imaginary inner products use the orthogonal negative eigenspaces.

Use \(D_*+1\) disjoint closed intervals of equal positive length inside \([q/4,q/2]\), separated by equal gaps. One interval contains no eigenvalue, by the Frobenius bound. This is decidable by rational inertia counts at the endpoints, including nullities. Symmetric elimination with nonzero diagonal pivots or nonsingular two-by-two off-diagonal pivots computes inertia via congruence. Intermediate Schur complement entries are ratios of minors of the original rational matrix, hence have polynomial bit length. Let \(\lambda_0\) be the midpoint of an empty interval and \(\rho>0\) its half-length, a constant depending only on \(\beta\). Let \(P_+\) denote the projector onto eigenvalues above \(\lambda_0\), of known rank \(d\). With \(V=(T_0-\lambda_0 I)/2\), the rational matrices
\[
 R_m=(I+V)^m\big[(I+V)^m+(I-V)^m\big]^{-1}
\]
approximate \(P_+\) in norm within \(e^{-m\rho}\), by the scalar ratio on either side of the gap. They cost polynomial bit time in \(m,L\) and the input length by rational matrix powers and elimination.

If \(d=0\), take \(K=H\) directly. Otherwise the sum of the order-\(d\) principal minors of \(P_+\) is one. By maximizing the corresponding principal determinant of \(R_m\) for \(m=O_\beta(\log(2L))\) sufficiently large, choose \(d\) columns indexed by \(J_1\) so that \(W=(P_+)_{:J_1}\) has \(\det W^TW\ge1/(2\binom{2L}d)\). Indeed \(W^TW=(P_+)_{J_1J_1}\), and each determinant changes by \(O_d(e^{-m\rho})\). The search is polynomial since \(d\) is bounded. As \(\|W\|\le1\), the Gram inverse has polynomial norm.

Take the real Cholesky factor \(U_0U_0^T=(W^TW)^{-1}W^TT_0W(W^TW)^{-1}\). Its defining matrix is bounded below by \((q/4)I\) and has polynomial norm. Then \(A_0=J_0 WU_0\) is an exact high factor since \(WU_0U_0^TW^T=P_+T_0P_+\). In an orthonormal positive eigenbasis \(WU_0\) differs from the eigenvectors times square roots of eigenvalues by a right real orthogonal matrix. Thus \(A_0\) has all the Section 1 properties with the modified cutoff. Replacing \(P_+\) by \(R_m\), taking \(m=O_\beta(\log(2L)+\log(1/\tau))\) sufficiently large, and rounding the fixed-size Cholesky computation gives a rational complex approximation to \(A_0\) within \(\tau\) in operator norm. This follows directly from the polynomial bounds on the Gram inverse and the Cholesky pivots bounded below by \(q/4\) before square roots. The Gram inverse and Cholesky matrices have dimension bounded independently of \(L\).

**Restore exact orthogonality.** Divide the rational approximation by \(1+\tau\) for dyadic \(\tau\) to give \(A\), so \(\|A\|\le1\). Set
\[
 P_0=I-A(A^*A)^{-1}A^*,\quad K=P_0 H P_0^T,\quad H'=AA^T+K .
\]
These are exact rational operations and \(A^*K=0\). A Takagi factor \(C\) for the nonzero part of \(K\) then satisfies \(A^*C=0\). It never needs to be computed. For the unrounded \(A_0\), the same projection yields exactly the original low part. Since the smallest singular value of \(A_0\) is at least \(\sqrt{q/4}\), the elementary inverse perturbation identity bounds the change in the projection, the low part and the total \(H\) by \(O_q(\tau)\) in operator norm. Take this less than \(q/2\) and \(1/L\). All of Section 1's needed properties hold for the rounded split, in particular the entry bound on \(K\). Orthogonality on both left and conjugate right spaces gives \(\|H'\|\le1\). As entries of both matrices have modulus at most one, telescoping each matching product yields
\[
 |\operatorname{haf}H'-\operatorname{haf}H|
 \le (L-1)!!\,(L/2)\,\|H'-H\| .
\]
Taking \(\log(1/\tau)=O_\beta(L\log(2L)+\log(1/\epsilon))\) sufficiently large makes this error at most \(\epsilon e^{-L/2}/8\).

**Evaluate each node.** Grid nodes are rational, so comparisons with \(1/2\) in the definition of \(J\) can use exact squared moduli. Estimate \(E\) by square-root bisection. Compute \(z\) by rounded iteration from zero. The exact iterates remain in the balls of Section 2. In the larger ball \(\|z\|_\infty\le 2a\) the contraction constant remains at most \(5q\). Thus per-step Euclidean error \(\delta_0\) accumulates to at most \(\delta_0/(1-5q)\), keeping rounded iterates inside the larger ball for small enough \(\delta_0\). Reaching error \(2^{-b_0}\) costs \(O(b_0+\log(2L))\) iterations with \(b_0+O(\log(2L))\) fractional bits.

For clarity on precision, one can now use exact rational arithmetic on the rounded \(z\) in the finite sum, computing \(u^Tu\) as \(r(z)^Tz\). The good denominators have moduli at least \(0.48\). The inverse in \(K_1\) has norm bounded by \(2\). The determinant factor uses the trace-log series with norm ratio below \(1/2\), so \(O(b_0+\log(2L))\) terms suffice for log error \(2^{-b_0}\) even with the crude trace bound by \(L\) times the operator norm power. This avoids choosing a square-root sign from a principal scalar root. Matrix inverses have polynomial bit lengths by minors. With a common denominator for the finitely many rational entries, each polynomial term of the truncated sum uses \(O(L+p)\) factors, and the numerical coefficient denominators divide a power \(((6p)!)^{O(1+p)}\) by the exponential expansion. Thus the rational sums have polynomial bit length. The same reasoning covers matrix powers in the trace-log series. The real Gaussian constant and scalar exponentials can be evaluated to polynomial bit accuracy by convergent elementary series with range reduction.

Finally, on the larger ball the basic rational factors \(w_i,b_i,(K_1)_{ij}\) and their first derivatives have polynomial size by the denominator and inverse bounds. The trace-log derivative is a trace of the product of a bounded inverse and a polynomial-size derivative, and the exponent \(r(z)^Tz\) and its derivative have polynomial size. On the grid, \(\|x\|\le8\sqrt{dL}\), so the scalar exponential has modulus at most \(e^{O_\beta(L)}\). Even the ungrouped polynomial has at most \(\exp(O_\beta(L\log(2L)))\) products of \(O(L)\) polynomial-size factors, by direct expansion and pairing. These estimates also bound its first derivatives by \(\exp(O_\beta(L\log(2L)))\). Hence \(b_0=O_\beta(L\log(2L)+T)\) sufficiently large controls all arithmetic errors to \(O(e^{-T})\) per node. The accuracy budget follows by enlarging the fixed additive constant in \(T\) and performing the final rescaling with the same precision.

This proof checks existence of a deterministic approximation scheme under the stated promise. The powers of \(L\), the threshold for the asymptotic branch, and the constants in the precision estimates may be very large. No practical speed comparison, independent external review, or priority assessment follows from this argument.
