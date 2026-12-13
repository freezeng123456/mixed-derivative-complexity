# A positive integral reduction for monomer–dimer weights

Private internal review, 13 December 2026. The reduction works conditional on the additive hafnian theorem in [NoGap](NoGap.md) and the deletion lemma with bounded prescribed deletions in [Graph](Graph.md), §§1–5 and 7. I checked the transfer separately. This note makes no priority claim. The proof below uses a rational quadrature rule. The proposed Gauss–Laguerre version also works.

## Scope and verdict

Let \(Q=Q^\top\ge0\) and \(a\ge0\) be rational with \(Q\mathbf1+a=\mathbf1\) and \(Q_{ij}\le\beta/n\), for fixed \(\beta\). For a prescribed deletion of at most \(d\) original labels, sum the weights of all partitions of the remaining labels into monomers of weight \(a_i\) and dimers of weight \(Q_{ij}\). Diagonal entries enter the balance condition only. The expanded-order sum \(Z\) has a relative deterministic FPTAS including support detection, for fixed \(d\). One can also suppress any family of dimers and monomers covered by a fixed number of original labels. For the latter convention, a suppressed monomer must itself lie in the cover.

Arbitrary further suppression of terms is allowed for the additive subproblems and upper bounds below. It would require a new argument as a relative input promise. Starting with \(Q=\mathbf1\mathbf1^\top/n\) and \(a=0\), arbitrary masking realizes every simple graph, with a common factor \(n^{-n/2}\) on its perfect matchings. Mask down to one perfect matching. After deleting any bounded number of its edges' endpoints, the residual weight is \(n^{-n/2+O(1)}\). This contradicts the required deletion lower bound for a masked matrix, even though the initial stochastic promise holds.

## 1. Exact normalization

Use \(D=3n\), \(N=n+D\), \(S=\sum_i a_i\), \(t_*=(D-S)/2\), all computed **before** deletions or masks. For \(t\ge0\) put
\[
 B(t)=\begin{pmatrix}
 Q&a\mathbf1_D^\top/D\\
 \mathbf1_Da^\top/D&(2t/D^2)\mathbf1_D\mathbf1_D^\top
 \end{pmatrix}.
\]
Keep \(m=D\) dummy labels for an even number of prescribed original deletions and \(m=D-1\) otherwise. Impose the given masks by zeroing original edges or the whole cross row of a suppressed monomer, symmetrically. Write \(B_0(t)\) for this instance, \(I=\int_0^\infty e^{-t}\operatorname{haf}B_0(t)\,dt\). Then
\[
                         Z=\frac{D^m}{m!} I .
\]
Indeed, if a configuration uses \(s\) monomers, write \(m-s=2r\). There are \((m)_s\) distinct dummy assignments and \((2r)!/(2^r r!)\) dummy pairings. Their weight factor is
\[
 (m)_s D^{-s}\frac{(2r)!}{2^r r!}\left(\frac{2t}{D^2}\right)^r
 =\frac{m!}{D^m}\frac{t^r}{r!}.
\]
Every \(r\) is a nonnegative integer and \(\int_0^\infty e^{-t}t^r dt=r!\). Arbitrary original-label masks leave this identity intact. Support at any positive \(t\) is the same. A polynomial-time perfect matching test at \(t_*\) detects zeros.

## 2. A common scale for lower and upper bounds

At \(t_*\) the full \(B(t_*)\) is symmetric stochastic and has entry bound \(b/N\) for a constant \(b=b(\beta)\). Its dummy diagonal entries count toward this claim. The lower bound uses the original matrix at this point only.

For every positive perfect matching \(F\) of \(B_0(t_*)\), the deletion lemma supplies a witness \(R\subseteq F\) of at most \(K\) edges such that
\[
 \operatorname{haf}B_0(t_*)[V\setminus V(R)]\ge N^{-C}e^{-N/2}.
\]
Here \(V\) denotes the surviving labels. If there is a bounded cover of suppressed terms, first include in \(R\) all edges of \(F\) incident to the cover and prescribe their endpoints as additional deleted labels in Graph §7. The residual matrix then has no remaining masks. Constants may be maximized over the bounded deletion counts. As usual handle bounded small orders by exact enumeration.

Write \(w_R(t)=\prod_{e\in R} B_e(t)\), let \(W_*\) be the maximum \(w_R(t_*)\) over the eligible witnesses, and put \(\Lambda=e^{-N/2-t_*}\). Eligibility is only used in the analysis. Monotonicity of every term on \([t_*,\infty)\) and the exact integral of \(e^{-t}\) there imply
\[
                       I\ge W_* N^{-C}\Lambda.                    \tag{1}
\]
There is no need to locate the maximizing witness.

At a general \(t\) set
\[
 c=c(t)=\max\{1/4,(S+2t)/D\},\qquad
 L=\operatorname{diag}(\mathbf1_n,c^{-1/2}\mathbf1_D).
\]
Then \(H=LB(t)L\) has norm at most one. Indeed \(Hy\le y\) with \(y=L^{-1}\mathbf1\), so \(\operatorname{diag}(y)^{-1}H\operatorname{diag}(y)\) is substochastic, and \(H\) is symmetric nonnegative. The scaled cross and dummy entries are at most \(2/D\) and \(1/D\) respectively. The same norm and cap hold on every principal submatrix after arbitrary symmetric suppression by restricting the positive witness. Scaling a hafnian with \(m'\) remaining dummies multiplies it by \(c^{-m'/2}\).

Individual row sums of \(H\) can exceed one, so a substochastic upper bound needs a small extension. For any symmetric nonnegative \(l\times l\) matrix \(G\) with norm at most one and cap \(b/N\), \(l\le N\), let \(r_i\) be its row sums. The mean of the \(r_i\) is at most one by the norm bound. One has
\[
              \operatorname{haf}G\le N^{C_b} e^{-l/2}                 \tag{2}
\]
for even \(l\), taking the empty case separately. Indeed \(\operatorname{haf}(G)^2\le\operatorname{per}G\), by mapping ordered pairs of matchings to the even cycles of a permutation with the same total weight as in GraphAudit §7. Assume every row is nonzero. Enlarge each row of \(NG/b\) inside the unit cube to integer sum \(k_i=\lceil Nr_i/b\rceil\le l\). Maximize the permanent row by row at the zero-one vertices of these polytopes. The entropy argument of GraphAudit §7 with row-dependent degrees gives the Brégman bound \(\prod_i(k_i!)^{1/k_i}\). Using \(\log k!\le k\log k-k+1+\log k\) gives
\[
 (k!)^{1/k}\le e^{-1}\{k+2(1+\log k)\}.
\]
Indeed \((1+\log k)/k\le1\) and \(e^x\le1+2x\) for \(0\le x\le1\). Thus
\[
 \operatorname{per}G\le e^{-l}\prod_i\left(r_i+\frac{3b(1+\log N)}{N}\right)
 \le e^{-l}\exp(3b(1+\log N)),
\]
by AM–GM. This proves (2).

The elementary integral estimate needed to undo scaling is
\[
 \int_0^\infty e^{-t}c(t)^{p/2}\,dt\le O_j(D+1)e^{-t_*},
                    \qquad D-j\le p\le D,\quad j=O(1).             \tag{3}
\]
Since \(c\ge1/4\) it suffices to prove this for \(p=D\), losing at most \(2^j\). On the affine branch \((D/2)\log c\le t-t_*\), and on the floor branch \(-D\log 2\le -t_*\). This bounds the integral up to \(3D\). For \(t\ge3D\), \(\log c\le\log(1/3+2t/D)\le t/D\), so the remaining integral is at most \(2e^{-3D/2}\). Exactly this bound, with the same order constant, also holds for any finite uniform right sum of mesh \(h\le1\). On the tail use the decreasing exponential starting at \(3D-h\).

## 3. Tiny edges and witnesses that depend on the node

Call an edge tiny if \(0<B_e(t_*)<\tau\), with \(\tau<1/(2D)\). No dummy-dummy edge is tiny since \(2t_*/D^2\ge2/(3D)\). Tiny products are independent of \(t\). A witness can still contain \(k\) dummy-dummy edges. The factor to carry in the upper bound is
\[
 w_R(t)=w_R(t_*) (t/t_*)^k\le w_R(t_*) (3/2)^k c(t)^k.             \tag{4}
\]
This uses \(D-S\ge 2D/3\). An eligible \(R\) and an additional disjoint tiny edge \(e\) leave \(l=N-O(1)\) labels and \(m'\) dummies. By (2)–(4) the integral of all matchings containing these edges is at most
\[
 \begin{aligned}
  & w_R(t_*)\tau (3/2)^K N^{C_b} e^{-l/2}
           \int_0^\infty e^{-t} c(t)^{(m'+2k)/2}\,dt\\
  &\hspace{2em}\le W_*\tau N^{C_1}\Lambda .
 \end{aligned}
\]
The exponent uses \(m'+2k=D-O(1)\le D\) since the \(k\) edges have already consumed \(2k\) dummies. This is why replacing every witness product by its value at \(t_*\) without correction is unnecessary and generally invalid.

Every matching with more than \(K\) tiny edges has such a pair \((R,e)\). The number of choices is at most \((K+1)N^{2K+2}\). Choose, for example,
\[
          \tau=\epsilon/[8(K+1)N^{C+C_1+2K+2}]
\]
with nonnegative integer exponents increased as needed. By (1) the omitted contribution is at most \(\epsilon I/8\).

Enumerate all submatchings \(T\) of at most \(K\) tiny edges. Delete their endpoints and suppress **all** remaining tiny edges. Use the support test on this residual instance and skip infeasible cases. Every retained matching occurs in exactly one case. For a feasible case take an extension \(F\) with exact tiny set \(T\). Its witness satisfies
\[
       W_*\ge w_R(t_*)\ge w_T\tau^K .
\]
The second inequality holds because \(R\cap T\subseteq T\), all weights at \(t_*\) are at most one, and the other witness edges weigh at least \(\tau\). Thus each coefficient \(w_T\) is controlled even when the input contains arbitrarily small nonzero rationals.

## 4. Rational positive quadrature and bit costs

Every residual hafnian \(P(t)\) has nonnegative coefficients and degree at most \(\lfloor D/2\rfloor\). This remains true after all the suppression steps. The following quadrature has relative error at most \(\epsilon/8\) simultaneously for all such polynomials. Set
\[
 H_0=\lceil64/\epsilon\rceil,\quad h=1/H_0,\quad
 U=2(D+2+\lceil\log_2(64/\epsilon)\rceil),\quad
 t_j=jh,\quad \omega_j=(1-h/U)^{jU},\quad 1\le j\le U H_0 .
\]
Use \(h\sum_j\omega_j P(t_j)\). For \(f_r(t)=e^{-t}t^r\), the total variation on the positive line is at most \(2r!\) by unimodality and \(e^{-t}t^r\le r!\). Its right sum on \([0,U]\) differs from the integral there by at most \(2h r!\), using the oscillation on each interval. The omitted tail is at most \(2^{r+1}e^{-U/2}r!\le(\epsilon/64)r!\). Finally
\[
                     e^{-h}e^{-jh}\le\omega_j\le e^{-jh}
\]
because \(-x-x^2\le\log(1-x)\le-x\) for \(x=h/U\le1/2\) and \(jU x^2\le h\). Add these errors for one monomial and then use coefficient positivity. Zero polynomials are preserved exactly by the rule.

At each node choose a dyadic \(q_j\ge\sqrt{c(t_j)}\) by rounding upward to a grid of width at most \(1/(8D)\), with integer square comparisons on rationals. Replace the dummy scale by \(1/q_j\). This only decreases the entries, so the norm and cap bounds remain valid. Undo the scaling **exactly** using \(q_j^{m'}\), which is at most \(e^{1/4}c(t_j)^{m'/2}\) as \(\sqrt c\ge1/2\). Apply NoGap with tolerance \(\eta\) on the scaled \(l\)-label residual matrix. Its cap \(b/N\le b/l\) suffices. The absolute error per integrated residual before multiplication by \(w_T\) is at most
\[
   \eta e^{-l/2} h\sum_j\omega_j q_j^{m'}\le\eta N^{C_2}\Lambda          \tag{5}
\]
by the right-sum form of (3) and \(N-l=O(1)\). The exponent \(C_2\) is independent of \(\epsilon\). Choose
\[
               \eta=\frac{\epsilon\tau^K}{8(K+1)N^{C+C_2+2K}}.
\]
Summing (5) over at most \((K+1)N^{2K}\) cases and applying (1) gives at most \(\epsilon I/8\) total additive error. The quadrature error on the retained cases is at most \(\epsilon I/8\), independently of these additive approximations. Adding the omitted tail still leaves slack. Multiply by \(D^m/m!\) **once**, with the original surviving dummy count.

There are \(O((D+\log(1/\epsilon))/\epsilon)\) nodes and each rational weight uses \(O(U^2 H_0\log(U H_0))\) bits or fewer by direct powering. Scale powers require polynomially many bits as well. The exact normalization factor, matching products and even exact rational sums of polynomially many polynomial-bit terms have polynomial bit cost. The reciprocal of \(\eta\) is polynomial in \(N,1/\epsilon\) for the fixed parameters. No approximation to an exponentially small unknown answer enters the choice of tolerances.

## 5. Check of the proposed Gauss–Laguerre alternative

Use \(M\ge2\) with \(2M-1\ge\lfloor D/2\rfloor\). The finite Laguerre Jacobi matrix for the probability density \(e^{-t}\) has zero-based diagonal \(2i+1\) and entries \(i+1\) between \(i\) and \(i+1\). These come from the orthonormal polynomials
\[
     p_i(t)=(-1)^i\sum_{j=0}^i(-1)^j\binom ij t^j/j! .
\]
The recurrence follows by comparing coefficients. Orthogonality and unit norms follow by integrating the Rodrigues formula \(p_i=(-1)^i e^t(d/dt)^i(e^{-t}t^i)/i!\) by parts. The finite matrix is positive definite by integration of \(t|p(t)|^2\), with eigenvalues \(x_j\le4M\) by row sums. The first-coordinate spectral weights \(v_j\) are positive. In a moment of degree \(r\), truncation deletes only nonnegative walks and none for \(r<2M\), so \(\sum_j v_jx_j^r\le r!\) with equality through degree \(2M-1\). Therefore
\[
        \sum_j v_j e^{x_j}\le e^4\sum_j v_j e^{(1-1/M)x_j}\le e^4 M.
\]
This supplies (5) by the tangent bound alone, without a quadrature truncation term.

For bit implementation one can round the nodes **up** multiplicatively within \(1+\epsilon/(64D)\), and the positive weights within that same relative tolerance. The resulting evaluation of each nonnegative \(P\) has multiplicative distortion at most \((1+\epsilon/(64D))^{\lfloor D/2\rfloor+1}\), and the exponential moment bound changes by a constant for \(M=O(D)\). The polynomial \(M!p_M\) has integer coefficients of bit length \(O(M\log M)\). The positive roots have product \(M!\), so every node is at least \(M!/(4M)^{M-1}\). Their pairwise separation is at least \(2^{-O(M^2\log M)}\) by the nonzero integer discriminant and the upper bound on all root differences. The weights are \(1/\sum_{i<M}p_i(x_j)^2\). On \([0,4M+1]\) that denominator is at least one and it and its derivative are at most \(2^{O(M\log M)}\) by the coefficients. Thus ordinary polynomial-time real-root isolation followed by rational interval refinement suffices. The rational rule in §4 avoids this step at the cost of more nodes.

## 6. Optional extension when the total removed weight is bounded

One can allow a mask with no bounded vertex cover if the total weight removed is bounded by a fixed constant. In fact the relative theorem holds when
\[
 Q\mathbf1+a\le\mathbf1,\qquad
 \sum_i \bigl(1-a_i-(Q\mathbf1)_i\bigr)\le A
\]
for fixed \(A\). This statement uses the **proof** of Graph rather than only its black-box deletion lemma. Complete the original row deficits as extra monomer weights, writing \(\bar a=\mathbf1-Q\mathbf1\). Set \(S=\sum_i\bar a_i\) for the reference stochastic matrix and the scaling throughout. In the actual integrand use the desired \(a\). At \(t_*\) the total loss over ordered entries of the augmented matrix is \(2\sum_i(\bar a_i-a_i)\le2A\). The lower bound follows from the extension of the Graph lemma below. All upper bounds and algorithmic steps remain unchanged by domination and positivity. A bounded cover can be handled in addition by prescribing the corresponding endpoints as before.

**Extension of the deletion lemma.** Suppose \(B\) is the original stochastic matrix on \(N\) labels and \(0\le B'\le B\) is symmetric with \(\sum_{uv}(B_{uv}-B'_{uv})\le L\), for fixed \(L\). Use the original fine partition, constants for thick paths, and original directed masses in Graph §§1–3. Take any matching \(F\) covering the allowed surviving labels and supported on \(B'\). For a sufficiently small fixed \(\lambda>0\), include in the initial removals every edge of \(F\) incident to a label with lost row mass greater than \(\lambda\). This increases the witness size by at most \(L/\lambda\) before imbalance correction. The parity, imbalance and concentration arguments allow these extra prescribed deletions. They supply the same good signings computed with the original retained entries \(S_{uv}=2 B_{uv}\).

Use instead \(S'_{uv}=2 B'_{uv}\) in the construction of the doubly stochastic correction in Graph §4. Three changes suffice.

* Each surviving row and column loses at most \(2\lambda\), and the total entry loss is at most \(2L\). The sum of squared degree errors remains \(O(\log N)\), since the sum of squared degree changes over both sides is at most \(8\lambda L\). The total retained mass still differs from the desired size by \(O(1)\).
* Every large retained arc has lost at most \(2L\), so its mass still differs from the full original half-mass by \(O(\sqrt{M_{ij}}+K+L+1)\). Use the same tree targets based on the original masses and the desired counts. Increasing the large threshold after choosing \(K\) makes all multiplier changes as small as required, and each such arc still has bounded quadratic cost. Discarding the small arcs can only have less cost and less degree loss than before.
* From the paths of length \(2\le\ell\le\ell_0\) in Graph §3 discard any path that uses an originally thick edge now below \(\theta/(2N)\) in \(B'\). Each offending edge costs at least \(\theta/(2N)\) of removed weight. A fixed surviving endpoint is incident to at most \(2\lambda N/\theta\) such edges. Each rules out at most \(O_\beta(N^{\ell-2})\) paths between the given endpoints. At most \(2LN/\theta\) offending edges occur anywhere, and each interior occurrence rules out at most \(O_\beta(N^{\ell-3})\) paths. There are no interior edges at length two. The total loss is thus at most \(O_\beta(\lambda N^{\ell-1}+L N^{\ell-2})\). With \(\lambda\) small and \(N\) sufficiently large this leaves at least \((\rho/2)N^{\ell-1}\) paths whose retained weights in \(S'\) are at least \(\theta/N\).

To fix the order of choices, first use the original path constants \(\rho,\theta,\ell_0\). Set the tolerances for the flow estimate of Graph §4 using \(\rho/2,\theta/2\). Choose \(\lambda\) sufficiently small for the path loss and for the additional \(2\lambda\) maximum degree error. Choose the small-arc tolerance and multiplier tolerance small enough that their combined degree errors and \(2\lambda\) still permit internal corrections smaller than \(\theta/(2N)\). For each lower mass threshold choose the new deletion bound, then the large mass threshold. The sufficiently large order condition may depend on these fixed choices. The path routing and the entropy estimate now apply to \(S'\) itself. They give the claimed polynomial-loss lower bound on the residual hafnian of \(B'\).
