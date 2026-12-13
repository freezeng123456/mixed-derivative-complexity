# Ordinary quadratic powers with complex coefficients near a balanced matrix

Private proposed theorem, 13 December 2026. The result concerns an individual high-order derivative, all edge derivatives, and the corresponding permanent or hafnian. It uses the [disk estimate for linear and quadratic exponents](CircleAudit.md). The new step here transfers that expansion through a scalar moment ratio. A fixed-order expansion and an algorithm at arbitrary requested precision have different costs.

## Statement

Let \(J\) be the all-ones matrix of size \(n\). Work in either of two settings.

* For a permanent take \(A(t)=J/n+tB\), where \(B\) is complex, \(B\mathbf1=B^\top\mathbf1=0\).
* For a hafnian take \(n\) even and \(A(t)=J/n+tB\), where \(B=B^\top\) is complex and \(B\mathbf1=0\). Its diagonal is used in the hypotheses and ignored by the hafnian.

Assume fixed \(\delta>0,\beta<\infty\) with
\[
             \|B\|_{2\to2}\le1-\delta,\qquad \max_{ij}|B_{ij}|\le\beta/n.
\]
Here the norm uses complex conjugation. Matrix symmetries and pair contractions use ordinary transposes. Arbitrarily many rows and columns can repeat.

Fix \(s\ge0\). Remove any \(s\) rows and \(s\) columns of the permanent or any \(2s\) labels of the hafnian. Normalize the answer by the same minor at \(t=0\), respectively \((n-s)!/n^{n-s}\) or \((n-2s-1)!!/n^{n/2-s}\). Call the ratio \(P(t)\). Define
\[
 H=\begin{cases}
 \begin{pmatrix}0&B\\B^\top&0\end{pmatrix} &\text{permanent},\\
 B &\text{hafnian},
 \end{cases}
 \qquad G(t)=\det(I+tH)^{-1/2},
\]
with branch from zero. For all sufficiently large \(n\), uniformly in \(|t|\le1\), all these minors are nonzero and
\[
 P(t)=G(t)+O(1/n).
\]
For a permanent, \(G(t)=\det(I-t^2 B^\top B)^{-1/2}\). More generally there are explicit analytic functions \(V_r\) with \(V_0=G\) and
\[
 \left|P(t)-\sum_{r=0}^{p-1}V_r(t)\right|\le (Cp/n)^p,\qquad 1\le p\le c n.       \tag{1}
\]
The constants depend only on \(\beta,\delta,s\). The same assertion holds on any fixed larger disk of radius strictly below \(1/(1-\delta)\), by rescaling \(B\). Negative real and complex entries are allowed.

**Sharp threshold.** Choose even \(n\) and a balanced sign vector \(a\) with half of each sign. For \(B=aa^\top/n\), the full polynomial \(P\) has constant term one and leading coefficient of modulus one. Each matching uses every label exactly once, which proves the latter assertion in either setting. The product of the moduli of the roots is one. Some root lies in the closed unit disk. Multiplying \(B\) by that root gives a zero at \(t=1\) with norm at most one and \(\beta=1\). In the hafnian case \(n=2\bmod 4\) already gives a zero at \(t=1\) by the two odd blocks. Thus replacing the fixed strict margin by a closed norm bound of one fails.

## From mixed derivatives to label matchings

A quadratic \(x^\top Qx/2\) with multiplicities \(N_i\) of sum \(2m\) gives
\[
 \partial^N e^{x^\top Qx/2}(0)
 =\frac{1}{m!}\partial^N(x^\top Qx/2)^m(0)
 =\operatorname{haf} Q[N].
\]
Here \(Q[N]\) repeats row and column \(i\) exactly \(N_i\) times. This follows from the exponential series by pairing the labeled derivatives. A bilinear exponent \(x^\top A y\) gives the permanent with separately repeated rows and columns of equal total size. Inserting a monomial of degree \(2s\) deletes its labels and multiplies by the falling factorial of each population. For a bilinear exponent counts deleted on the two sides must match. Infeasible insertions give zero. These formulas include all ordinary edge derivatives for \(s=1\), with a factor of one half for a diagonal matrix parameter in the symmetric convention. For block-constant \(B\) one checks the singular norm on the compressed matrix with square roots of the two class sizes multiplying the corresponding entry. The remaining singular values are zero. In this paragraph, \(Q\) denotes the full type-level quadratic matrix including its constant part.

## Proof of (1)

Let \(L=\nu n\) be the number of labels, \(\nu=2\) for a permanent and \(1\) for a hafnian. Let \(S\) denote the surviving labels, \(m=|S|/2=L/2-s\). Realize \(X\) as a complex linear image of real standard normals with bilinear covariance \(tH\), using a Takagi factorization of \(H\). Centering implies \(\sum X_i=0\) identically, separately on each side in the bipartite case. In fact each real indicator of a full side belongs to the kernel of \(H\) and so has zero transpose pairing with every nonzero Takagi column.

Define the polynomial
\[
          F(t)=\mathbb E\prod_{i\in S}(1+X_i).
\]
This is exactly the fixed-marker quantity of [the disk proof](CircleAudit.md) with all populations one, because the missing exponential \(e^{-\sum X_i}\) is identically one. With a marker on each removed label, that proof gives a uniform approximation
\[
       F(t)=\sum_{l=0}^{p-1}G(t) A_{l,S}(t)+O((C_0p/n)^p),\qquad A_{0,S}=1,       \tag{2}
\]
on a fixed disk \(|t|\le R\), \(1<R<(1-\delta)^{-1}\). Here \(A_{l,S}\) uses **all** Wick pairings with the additional factor \(\prod_i(1+y_i)^{-b_i}\), including components disjoint from the distinguished vertex. Equivalently convolve the fixed-marker ratio coefficients with the unmarked coefficients at total index \(l\). For marker degree \(h'\) retain \(h'+\sum_j(m_j-2)=2l\). The marker is feasible even on an exhausted singleton. For repeated labels use the normalized grouped deletion from the disk proof, with the falling factors removed. The estimates hold in absolute value since \(G,G^{-1}\) are bounded on this disk. Indeed \(|\operatorname{tr}H|\le\nu\beta\) and \(|\operatorname{tr} H^k|\le\|H\|_F^2\|H\|^{k-2}\) for \(k\ge2\), so the trace log converges with a uniform bound.

The coefficient of \(t^k\) in \(F\) sums all partial matchings with \(k\) edges of \(B\). Complete them with constant edges and divide by the unperturbed count. This gives the exact identity
\[
 [t^k]P=D_k(1/n)[t^k]F,\quad
 D_k(w)=\prod_{j=0}^{k-1}\frac{1}{1-(h+\ell j)w},\qquad
 (h,\ell)=\begin{cases}(s,1)&\text{permanent},\\(2s+1,2)&\text{hafnian}.\end{cases}             \tag{3}
\]
Both polynomials have degree at most \(m\). The factors in (3) can be large near \(k=m\). A separate estimate is essential.

### Larger disk bound for perfect matchings

Use an independent standard real normal \(Z\) for the hafnian and a standard circular complex normal with \(\mathbb E|Z|^2=1\) for the permanent. Put \(Z_i=Z\) except on the second side of the permanent, where \(Z_i=\bar Z\). Wick pairing gives the unnormalized answer as \(\mathbb E\prod_{i\in S}(Z_i/\sqrt n+X_i)\). By arithmetic-geometric mean on squared moduli, including the removed coordinates only in the numerator of the average, the product modulus is bounded by
\[
 \left(\frac L{L-2s}\right)^m n^{-m}
             (|Z|^2+\|X\|^2/\nu)^m.
\]
Centering cancels the cross terms on the full label set. The first factor is at most \(e^s\). Divide by \(n^{-m}\mathbb E|Z|^{2m}\). For a permanent the binomial expansion in \(\|X\|^2\) has coefficients \(1/(2^k k!)\). For a hafnian the coefficient at \(k\) is
\[
 \frac1{2^k k!}\prod_{j=m-k+1}^m\frac{2j}{2j-1}
 \le \frac{2m+1}{2^k k!}.
\]
The inequality follows by increasing each fraction to \((2j+1)/(2j-1)\). Consequently
\[
 \sup_{|t|\le R}|P(t)|\le e^s(2m+1)\prod_a(1-R\sigma_a(H))^{-1/2}
                         \le \exp(O(\sqrt n)).
\]
The last step uses the strict spectral margin and \(\sum\sigma_a\le\sqrt L\|H\|_F\). Thus degrees \(k\ge\eta n\) have exponentially small total contribution on the unit disk for every fixed \(\eta>0\).

### An operator for the finite size correction

Write \(d_j(k)=[w^j]D_k(w)\), and let \(\Theta=t\,d/dt\). For fixed \(j\), \(d_j\) is a polynomial of degree at most \(2j\) in \(k\). Indeed \(d_0=1,\ d_j(0)=0\) for \(j>0\) and
\[
       d_j(k+1)-d_j(k)=(h+\ell k)d_{j-1}(k+1).
\]
We claim the terms in (1) are
\[
 V_r(t)=\sum_{j+l=r} n^{-j}d_j(\Theta)\big[G(t)A_{l,S}(t)\big].                 \tag{4}
\]
In particular \(V_1=G A_{1,S}+n^{-1}[h\Theta+\ell\Theta(\Theta-1)/2]G\).

Here are uniform estimates justifying the use of this differential operator. Choose \(a>0\) so small that \(1/(1-a(h+\ell))\le R^{1/4}\). On \(|w|\le a/k\) for \(k>0\), \(|D_k(w)|\le R^{k/4}\). Cauchy's estimate gives \(|d_j(k)|\le R^{k/4}(k/a)^j\). Consequently any analytic \(U\) bounded by \(M\) on the larger disk satisfies
\[
 \|n^{-j}d_j(\Theta)U\|_{|t|\le1}
       \le C_R M(C_R' j/n)^j
\]
with the zeroth power taken as one. This follows by summing \(k^jR^{-3k/4}\) and bounding \(k^jR^{-k/4}\) by its maximum over real \(k\ge0\).

For \(k\le an/2\) the Taylor tail of \(D_k(1/n)\) after degree \(p-1\) is at most \(2R^{k/4}(k/(an))^p\). Multiply by the coefficients of \(F\), which are \(O(R^{-k})\) by (2), and sum for error \(O((Cp/n)^p)\). For \(k>an/2\), (3) is bounded in total by the larger disk estimate for \(P\). The truncated terms there are also exponentially small since
\((k/(an))^j\le\exp(jk/(an))\) and \(j\le p\le cn\) with \(c\) small. An error \(O(e^{-bn})\) is absorbed by enlarging \(C\), using \(\min_{p>0}(Cp/n)^p=e^{-n/(Ce)}\).

We have proved (1) with the approximation \(\sum_{j<p}n^{-j}d_j(\Theta)F\). Apply (2) through \(l<p-j\) in each summand. The operator estimate bounds each error by \(C_R(C_R'j/n)^j(C_0(p-j)/n)^{p-j}\). Summing and increasing the constant proves (4) and (1). The assertion on zeros follows from \(p=1\) and the lower bound on \(|G|\).
