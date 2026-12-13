# Arbitrarily flat global maxima for the variance ratio

For a polynomial with positive coefficients on its support in the positive integers, write
\(D=x\partial_x\), \(F(t)=P(e^t)\) and
\[
r(t)=\frac{(\log F)''}{((\log F)')^2}=\frac{FF''}{(F')^2}-1.
\]
It is the variance divided by the squared mean of the degrees tilted by \(e^{kt}\).

**Exact examples.** Each identity certifies a unique global maximum at zero with a deficit of order four. The first has consecutive degrees. The second has the minimum possible number of terms.
\[
\begin{aligned}
P&=x^3(44+205x+240x^2+110x^3+20x^4+6x^5),\\
25(DP)^2-24P D^2P&=16x^6(x-1)^4(1089+4356x+9355x^2+10390x^3+5305x^4+1236x^5+144x^6),\\
r(0)&=1/24.\\[4pt]
P&=572x^3+297x^{13}+13x^{33},\\
243(DP)^2-143P D^2P&=18404100x^6(x^{10}-1)^4(x^{20}+4x^{10}+16),\\
r(0)&=100/143.
\end{aligned}
\]

**Theorem.** For each integer \(m\ge1\) and rational \(c>0\), there exists such a polynomial with integer coefficients, lattice span one and at most \(2m+2\) terms satisfying
\[
r(t)<c\quad(t\ne0),\qquad c-r(t)=b t^{2m}+O(t^{2m+1}),\quad b>0.
\]
The quotient \(((1+c)(DP)^2-P D^2P)/(x-1)^{2m}\) can even have strictly positive coefficients between its lowest and highest degrees, inclusive. At least \(m+1\) terms are necessary even with arbitrary positive real weights.

**Proof.** Put \(n=m+1\), \(a=1/c\), and let \(\gamma\) be the gamma probability measure with density proportional to \(x^{a-1}e^{-x}\) on \((0,\infty)\). Its moments \(M_j\) satisfy \(M_0=1\), \(M_{j+1}=(a+j)M_j\) by integration by parts.

First take the \(n\)-node Gaussian quadrature for \(\gamma\), with nodes \(0<z_1<\dots<z_n\) and weights \(w_i\). For completeness, the monic degree-\(n\) polynomial \(\pi\) orthogonal to lower degrees exists by positive definiteness. It has \(n\) distinct positive roots, since multiplying it by the product over its sign-changing roots in the open interval gives a polynomial of constant sign with nonzero integral. Integrate the Lagrange basis on these roots to obtain the weights. Division by \(\pi\) gives exactness through degree \(2n-1\), and applying exactness to each squared basis polynomial gives \(w_i>0\).

Use \(F(t)=\sum_i w_i e^{z_it}\) for now. The key residual is
\[
R=aF+(t-1)F',\qquad (R/F')'=1-a r.
\]
Its \(j\)-th derivative at zero is \((a+j)F^{(j)}(0)-F^{(j+1)}(0)\). These vanish through \(j=2n-2\). At \(j=2n-1\) the value is \(C=\int\pi^2\,d\gamma>0\), by exactness on \(x^{2n}-\pi^2\).

Set \(p=2n-2\). Then
\[
H=(F')^2(1-a r)=F'R'-F''R=\sum_i w_i z_i e^{z_i t}(R'-z_iR).
\]
Let \(y_0,\ldots,y_p\) list the nodes twice each with one copy of \(z_i\) removed. Since \(R\) is a sum of linear polynomials times exponentials,
\(\prod_{j=0}^p(\partial_t-y_j)(R'-z_iR)=0\). The function \(R'-z_iR\) has zero initial derivatives below order \(p\) and derivative \(C\) at order \(p\). Consequently
\[
R'-z_iR=C t^p\int_{\Delta_p}\exp\!\left(t\sum_{j=0}^p y_j u_j\right)\,du_1\cdots du_p,
\quad \Delta_p=\{u_j\ge0,\; u_0=1-\textstyle\sum_{j=1}^p u_j\ge0\}.
\]
Indeed for \(t>0\) the right side is \(C\) times the convolution of the \(p+1\) exponentials on the positive half-line, which solves this initial value problem by \((\partial_t-y)(e^{yt}*f)=f\). Analyticity extends the formula to all real \(t\). This proves strictness and the exact order for the real nodes.

**Integer degrees.** For each sufficiently large integer \(N\), replace \(z_i\) by
\[
l_i=(\lfloor Nz_i\rfloor-1)/N,\qquad h_i=l_i+d_i/N,\qquad d_1=3,\quad d_i=4\ (i>1).
\]
Choose the unique weights matching \(M_0,\dots,M_{2n-1}\). They are rational by the Vandermonde system. Each weight is the integral of its degree-\((2n-1)\) Lagrange polynomial, hence equals its original quadrature sum. At \(z_i\) the two basis values for pair \(i\) are \((h_i-z_i)/(h_i-l_i)\) and \((z_i-l_i)/(h_i-l_i)\), each times \(1+O(N^{-1})\). At every other original node both are \(O(N^{-1})\), since two numerator factors are small and only one denominator factor is small. Both main fractions are at least \(1/4\), so the new weights stay bounded away from zero and their pair sums converge to \(w_i\).

**Coefficient certificate.** Write \(H(t)=\sum_{ij}h_{ij}e^{(z_i+z_j)t}\), where
\(h_{ij}=w_iw_j[z_i z_j-a(z_i-z_j)^2/2]\).
The continuous function
\[
B(v)=\sum_{ij} h_{ij}\frac{(v-z_i-z_j)_+^{p-1}}{(p-1)!}
\]
is supported on \([2z_1,2z_n]\) since the first \(p\) Taylor coefficients of \(H\) vanish. Integrating against \(e^{tv}\) for \(t<0\) gives \(H(t)/t^p\). The simplex formula identifies \(B(v)\,dv\) as the sum of pushforwards of positive constant multiples of simplex volume by \(u\mapsto z_i+\sum y_j u_j\), since compactly supported measures are determined by their moments. Thus \(B>0\) on each open interval \((z_i+z_1,z_i+z_n)\). Indeed each interior value has a preimage interior point, where a small ball projects with density bounded below locally. These intervals cover \((2z_1,2z_n)\) except when \(n=2\) at the single point \(z_1+z_2\), where directly \(B=h_{11}(z_2-z_1)>0\).

Form \(H_N\) identically from the paired nodes and new weights, writing \(H_N(t)=\sum_s b_s e^{st/N}\). Moment matching forces \(H_N=O(t^p)\), so
\[
Q_N(x)=\frac{\sum_s b_s x^s}{(1-x)^p},\qquad
N^{1-p}[x^k]Q_N=N^{1-p}\sum_{s\le k} b_s\binom{k-s+p-1}{p-1}
=B(k/N)+O(N^{-1})
\]
is a polynomial with the displayed estimate uniform for bounded \(k/N\). Indeed the scaled binomial differs from \(((k-s)/N)^{p-1}/(p-1)!\) by \(O(N^{-1})\), and the pair sums and locations differ from their limits by \(O(N^{-1})\). Thus the coefficients are positive on every fixed compact subinterval of the open support for large \(N\). In a fixed small neighborhood of the lower endpoint only the bottom pair contributes to the sum, and its pairwise factors \(z z'-a(z-z')^2/2\) are positive. This gives positivity from the first degree onward there. Reversing the polynomial gives the identical argument at the upper endpoint.

For the polynomial \(P\) with integer degrees obtained by multiplying the paired nodes by \(N\), the claimed quotient is \(N^2Q_N/a\) before clearing weight denominators. Both denominator clearing and rescaling preserve strictness and order, and gaps 3 and 4 ensure span one.

One may fill any subset of missing interior degrees, even all of them, with sufficiently small positive rational weights before clearing denominators. Readjust the original weights by the same invertible moment system. Both their positivity and strict positivity of the finitely many quotient coefficients persist by continuity, since the extreme degrees stay fixed.

Finally, for any proposed example normalize \(F(0)=1\) and rescale time so \(F'(0)=a\). The residual identity forces \(R=O(t^{2m+1})\), hence the moments through degree \(2m+1\) match \(\gamma\). With at most \(m\) nodes the square of their vanishing polynomial would have positive gamma integral and zero discrete integral, a contradiction. ∎

**Reproducibility.** From this directory run `python3 flat/verify.py` for the identities or `python3 flat/construct.py 3 1/24` for a sixth-order peak of height 1/24. The generator doubles the grid until all weights are positive and exact repeated division by \((1-x)\) confirms the coefficient certificate. It uses only Python integer and rational arithmetic. No bound on the grid size or runtime is claimed.
