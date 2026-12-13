# Exact threshold at fixed polynomial coefficients

Private proposed theorem, 13 December 2026. The word *exact* refers to the boundary of an approximation guarantee. The outputs are relative approximations. This theorem uses [fixed-dimensional integer counting](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Barvinok/barvinokpolytime.pdf#page=1) and [summation of a log-concave sequence](LogSum.md). A [separate lower bound](CircuitCrit.md) treats the same fixed coefficients.

[Combined deterministic and randomized statement](Threshold.md) · [Fresh internal equality review](EqualityRef.md) · [Exact test with a missing order](toric/README.md) · [Second check and query bound](ToricRef.md) · [Alternative elementary estimates](ToricCrit.md)

## 1. Question and answer

Fix a matrix \(V=(v_1,\ldots,v_r)\) of nonnegative integers with no zero columns. Let \(w_i\) be positive rationals given by ordinary binary numerators and denominators and put
\[
 P(z)=\sum_i w_i z^{v_i},\qquad
 Z_N=[z^N]g(c+P(z))
     =\sum_{Vk=N,\ k\in\mathbb Z_{\ge0}^r}
               G_s\prod_i w_i^{k_i}/k_i!,\qquad
 s=\mathbf1^\top k,\quad G_j=g^{(j)}(c).
\]
For the raw mixed derivative multiply by \(N!=\prod_i N_i!\). The total order \(n=\|N\|_1\) is given through binary \(N\). Assume the possibly empty interval of positive outer derivatives has known binary endpoints. The oracle supplies every index there, including unattainable orders. Values outside are zero. Require these promises through the largest requested shifted index. The cost and length of a relative-\(\delta\) reply are polynomial in input length and \(1/\delta\). Fix \(C\ge0\). On all interior triples of positive values assume
\[
                     G_{j-1}G_{j+1}\le(1+C/j)G_j^2 .
\]
This includes finite Taylor data. The unknown outer function need only be differentiable through the required orders. Evaluation may use a mantissa and a signed binary exponent.

If \(\mathbf1\) is in the row space of \(V\), then \(s\) is determined by \(N\). Use a single jet and the fixed-order procedure of §5. Otherwise define
\[
 \begin{split}
 {\cal R}(a)&=(\mathbf1^\top a)
        \min_{\substack{Vh=0\\\mathbf1^\top h=1}}\sum_i h_i^2/a_i,\\
 C_*(w)&=\inf_{\xi>0}{\cal R}\big((w_i\xi^{v_i})_i\big).
 \end{split}                                                        \tag{1}
\]

**Upper bound including equality.** For \(C\le C_*(w)\), deterministic relative approximation including exact zeros costs polynomial time in the input bit length and \(1/\epsilon\), assuming the same bound for the jet oracle. Here \(V\) is fixed. The coefficients \(w\) can even be input rationals. A rational proposed \(C\) can be tested against (1) by fixed-variable real feasibility after clearing the positive denominators. The algorithm itself needs no numerical threshold test and no positive margin below the boundary.

**Converse for point access.** For each fixed \(V,w\) and any \(C>C_*(w)\), [the fixed-coefficient construction, §3](CircuitCrit.md) forces \(\Omega_{V,w,C}(\min(n,\sqrt{n/\epsilon}))\) deterministic queries along an interior ray. That construction allows a hidden table. With only a single hidden integer, \(\Omega_{V,w,C}(\sqrt{n/\log n})\) still suffice as a lower bound at fixed accuracy. These lower bounds allow the algorithm to know all coefficients of \(P\). They do not apply if it also sees a formula for \(g\).

**Parameters.** A coefficient derivative with multi-index \(\beta\) substitutes \(N'=N-V\beta,\ G'_s=G_{s+|\beta|}\) in \(Z\), retaining the original prefactor \(N!\). Discard negative residual coordinates. The shifted jet satisfies the same curvature bound. A derivative in \(c\) only shifts the jet. The algorithm includes all such fixed-order gradients. Terms with zero inner coefficients can first be differentiated symbolically and then removed.

## 2. The profile that absorbs the outer curvature

Set \(B=(V;\mathbf1^\top)\), meaning the last row is appended. Write \(b(s)=(N,s)\), \(e\) for the unit vector of the last coordinate, and define
\[
 F(s)=\min_{\substack{x\ge0\\Bx=b(s)}}\sum_i
                \{x_i\log(x_i/w_i)-x_i\}.                          \tag{2}
\]
Use \(0\log0=0\). Real feasibility gives a closed rational interval of \(s\) in \([0,n]\), possibly empty or a point. Empty intervals give zero. A point permits direct evaluation if integral. Treat the two endpoints separately when integral. The case \(n=0\) is immediate.

For the open interval remove columns that are identically inactive on \(Vx=N,\ x\ge0\), by linear programming. The remaining set \(I\) admits a simultaneous positive feasible vector by averaging. It admits one at every interior \(s\) by mixing with an endpoint. The unique minimizer of (2) is strictly positive on \(I\) by the infinite inward derivative improvement at a zero. It satisfies
\[
                 x_i=x_i(s)=w_i\exp(v_i^\top y+t),\qquad i\in I.
\]
Take independent rows of \(V_I\) and the total row. Their Gram matrix with weights \(x_i\) is positive definite. Differentiating the balance equations and using the first-order conditions gives
\[
       F''(s)=\min_{\substack{V_I u=0\\\mathbf1^\top u=1}}
                                     \sum_{i\in I} u_i^2/x_i(s).
\]
Indeed, \(x'\) satisfies the constraints, and \(\operatorname{diag}(1/x)x'\) belongs to the row space, proving minimality. The second derivative of the objective along the minimizing curve has no contribution from \(x''\), since \(Bx''=0\). Invertibility on the selected rows justifies the differentiations.

For a proper active face there is \(v\) with \(v^\top v_i=0\) on \(I\) and \(v^\top v_i>0\) off it. For example the projections of the inactive columns onto the orthogonal complement of the active span have convex hull excluding zero. Otherwise introduce a small positive amount of a combination of inactive columns, compensating it on a strictly positive active solution, which is impossible. Separate this convex hull from zero. Apply (1) to the full tilt with log parameters \(y-A v\), extend the active trial direction by zero, and let \(A\to\infty\). A common scalar in the rates cancels from \({\cal R}\). This proves
\[
                            s F''(s)\ge C_*(w).                       \tag{3}
\]
On every interior integer triple, integration against the triangular second-difference kernel gives \(\Delta^2 F(s)\ge C_*(w)/s\) by convexity of \(1/s\). Thus
\[
                        f_s=G_s\exp(-F(s))
\]
is log concave on its positive interior interval, **even at equality**. It remains log concave when restricted to an arithmetic progression.

This step alone is insufficient. Even with \(G_s=1\) the actual coefficient sequence at successive \(s\) can have holes or violate log concavity. For \(V=(1,2,3)\), \(N=3\), \(w=(1,1/4,1)\), the successive positive coefficients are \(1,1/4,1/6\).

## 3. What is left after the profile

For \(i\in I\) take independent Poisson variables \(X_i\) of means \(x_i(s)\). Exponential tilting is constant on the fiber, giving exactly
\[
               Z_{\rm int}=\sum_{s\ {\rm interior}} f_s p_s,\qquad
               p_s=\Pr(B_I X=b(s)).                                \tag{4}
\]
Indeed \(\sum_i k_i\log(x_i/w_i)=\sum_i x_i\log(x_i/w_i)\) there. We show that the positive orders split into polynomially many intervals and bounded-step residue classes on which \(p_s\) is either identically zero or varies by a factor \(1+O(\epsilon)\). Polynomial here allows dependence on \(1/\epsilon\). The proof compares individual probabilities by integer translations. No local central limit approximation is required.

### Algebraic partition

On the active face the graph of \(s\mapsto x(s)\) is given by \(B_Ix=b(s),\ x>0\) and the binomials
\[
                      \prod_i(x_i/w_i)^{u_i}=1
\]
for a fixed integral basis of the real kernel of \(B_I\), clearing negative powers. This is equivalent to the first-order condition. Degrees and numbers of variables are fixed. At an integer \(s\) each active coordinate lies between \(2^{-P}\) and \(n\), with an effective polynomial \(P\) in input length. For instance eliminate all but one coordinate in the fixed-variable real formula. The unique real coordinate is an endpoint of a sign cell, so is a root of an integer polynomial of bounded degree and polynomial logarithmic height. Apply the elementary nonzero root bound after removing powers of the variable. The same complexity bounds apply to algebraic comparisons and rational enclosing intervals, by [fixed-variable real feasibility](https://www.cs.columbia.edu/~rocco/Public/dds-khintchine-journal.pdf#page=33) or ordinary fixed-dimensional elimination.

### A uniform lower bound at feasible targets

Fix any integer \(s\) in the real interval, including its endpoints when needed. Use the support admitting positive **real** counts by linear programming at that order, with its own entropy minimizer. Retain a coordinate even if every feasible integer count there is zero. The corresponding binomial equations and height bound still apply, by removing identically zero columns. For any feasible integer point \(k\), the vector \(k-x\) lies in the kernel of \(B\) in a specified closed orthant. This rational pointed cone is generated by a fixed finite list of integer rays. Express \(k-x\) as a nonnegative real combination of the rays and subtract the integer parts of the coefficients times the rays from \(k\). The resulting \(k^0\) is integral, lies coordinatewise between \(k\) and \(x\), and satisfies
\[
                B k^0=b(s),\qquad \|k^0-x\|_\infty\le D_B .
\]
One can take the maximum sum of the ray norms over the finitely many orthants and active subsets. Consequently feasibility is decidable by testing a constant-size cube.

For \(x_i>2D_B+2\), Stirling's bounds give a log mass of at least \(-O_B(1+\log(n+2))\) at \(k_i^0\). For smaller positive \(x_i\), use \(x_i\ge2^{-P}\) and \(k_i^0\le3D_B+2\) directly. Thus at all feasible orders
\[
                p_s\ \ge\ \exp[-C_B(1+P+\log(n+2))].               \tag{5}
\]
This bound can be small. Its logarithm is sufficient. The proof is also valid for a fixed order when the real interval is a singleton. When the total row is redundant, check feasibility and integrality of the forced order first. Zero means are deterministic zero counts.

### Bins of comparable means

Take \(0<\epsilon\le1/4\) and an integer \(U\) at least a sufficiently large fixed multiple of \(1+P+\lceil\log_2(n+2)\rceil+1/\epsilon\). Take \(H=U^{12}\), \(K=8(r+1)H\) and a dyadic \(\theta\) within a factor two below \(\epsilon/U^{16}\). All constants below depend only on the fixed support. Cut each active coordinate into geometric bins from \(2^{-P}\) to \(n\) with ratio \(1+\theta\). For each cut the projected comparison on the \(s\)-line is semialgebraic of bounded complexity by the fixed-degree equations above. Collect its endpoints by univariate root isolation. Split the integer interval at those endpoints, treating equality separately. There are polynomially many cells with polynomial-bit data, and on each
\[
                     |\log(x_i(s')/x_i(s))|\le\theta.              \tag{6}
\]
One can use floors on real algebraic numbers by comparisons with integers. No exact floor of a transcendental value is required.

In one such cell call a coordinate large if its mean at the first integer is at least \(H\). Throughout the cell the large means are at least \(H/2\), and the others are at most \(2H\). Write \(L,S\) for the two index sets, and use the original rows of \(B\). If \(e\) lies outside the span of \(B_L\), apply a fixed linear form vanishing on that span and equal to one on \(e\) to \(b(s')-b(s)\). It follows that \(|s'-s|=O_B(H\theta)\), so only boundedly many orders need individual evaluation there.

Otherwise \(De\in\Lambda=B_L\mathbb Z^{|L|}\) for a positive integer \(D\) depending only on this subset, by clearing denominators. Split the cell into \(D\) residue classes of \(s\). On each such progression no small counts need to be changed to adjust the target by a difference of orders.

## 4. Translating the large counts

At any feasible order the inequalities
\[
              |X_S|_1\le K,\qquad
              |X_i-x_i|\le U\sqrt{x_i}\quad(i\in L)
\]
retain at least \(1-\epsilon/100\) of the probability contributing to \(p_s\). Indeed the omitted unconditional probability is at most
\[
                \exp(2rH(\exp(1)-1)-K)+2r\exp(-U^2/3)
\]
by the Poisson exponential moment at one for the first term and the optimized two-sided bound for each large entry, using \(U\le\sqrt{x_i}\). Apply (5) and enlarge the multiplier in \(U\) if needed.

For two orders \(s,s'\) on one progression write \(x,x'\) for their means. Choose an integer \(z\) on the large indices with
\[
          B_L z=(s'-s)e,\qquad
          \|z-(x'_L-x_L)\|_\infty=O_B(1+H\theta)=O_B(1).           \tag{7}
\]
Indeed the image discrepancy of the real difference is \(B_S(x'_S-x_S)=O_B(H\theta)\). Correct it by a fixed right inverse on the image of \(B_L\). An integer solution exists by the residue choice. Subtract any such solution, round the resulting kernel vector in a fixed integral basis spanning the real kernel, and restore the integer solution. This proves (7).

Add \(z\) to every retained configuration on the large entries and keep the small counts unchanged. The translated counts are positive on \(L\) and meet the new target. This injection shows feasibility propagates throughout the progression, even when the original matrix has many arithmetic restrictions on the possible counts.

The change in log probability from all small entries is \(O_B((H+K)\theta)\). For a large count \(k=x+d\), Stirling gives
\[
 \log\Pr(\operatorname{Pois}(x)=k)
       =-\tfrac12\log(2\pi x)-d^2/(2x)+O((1+U)^3/\sqrt x)
\]
for \(|d|\le U\sqrt x,\ U/\sqrt x\le1/2\). The translated displacement differs by a bounded amount by (7), so the same estimate holds with \(2U\). Using (6), the change over all coordinates is at most
\[
      O_B\left((H+K+U^2)\theta+(1+U)^3/\sqrt H\right)<\epsilon/100
\]
for the specified choice of \(U\). Use the injection in both directions, allowing the omitted fraction on each source. Thus for any feasible progression
\[
                         |\log(p_{s'}/p_s)|\le\epsilon/20.         \tag{8}
\]
This argument compares probabilities on individual integer fibers. Replacing them by a continuous density without testing the lattice could destroy exact zeros.

## 5. Evaluating one representative and recovering the sum

Here is a direct procedure using only ordinary integer counts in fixed dimension for the discrete summation step. At one feasible order per progression, or at a separately treated order, compute its real minimizer and use the same large and small thresholds. Enumerate all nonnegative small counts of total at most \(K\). For a large mean \(x\), split the retained integer interval \(|k-x|\le U\sqrt{x}\) into groups of at most
\[
                 \max\left(1,\left\lfloor
                    \frac{\epsilon\sqrt x}{10^4(r+1)U}
                         \right\rfloor\right)
\]
consecutive integers. The number of groups is \(O_r(1+U^2/\epsilon)\), including when the floor is below two. On such a group the successive log probability differences \(\log(x/(k+1))\) have absolute value at most \(4U/\sqrt x\) between retained neighbors. Thus on any product of groups the log mass varies by less than \(\epsilon/100\).

Count the integer points in that box subject to \(Bk=b(s)\) by [Barvinok's fixed-dimensional counting theorem](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Barvinok/barvinokpolytime.pdf#page=1). Multiply by the product of local masses evaluated at the lower endpoints. Those endpoints need not themselves meet the linear constraints. Sum over the polynomially many boxes. The preceding tail and variation bounds and a log evaluation budget \(\epsilon/100\) give a positive estimate of \(p_s\) with absolute log error below \(\epsilon/20\). If infeasible, return zero for the entire progression by §4.

Sum \(G_s e^{-F(s)}\) on each surviving progression by [the log-concave rule](LogSum.md) at tolerance \(\epsilon/8\) and use the one estimate of \(p_s\) for that whole progression. Individual isolated orders use the same evaluation procedure and their own jet. Equation (8) and positivity allow the same relative budget across all groups.

Algebraic mean bounds ensure \(\log(x_i/w_i)\) has polynomial magnitude. Computing \(F(s)\), or a log Poisson mass including its log factorial, to small absolute error requires only polynomially many bits. Refine the positive algebraic isolating intervals, use binary range reduction for logs and exponentials, and use Stirling with remainder bounded by \(1/(12k)\) or direct factorials for \(k=O_r(1/\epsilon)\). In particular cancellations after multiplication of logs by binary orders only require additional precision logarithmic in the order. For real algebraic interval endpoints used to define integer boxes use exact algebraic comparisons. Combine the positive terms by keeping a binary exponent and rounding relative to the largest with enough guard bits for the number of summands. The remaining budget covers this and the derivative prefactor.

The bit bound is polynomial with exponents depending on the fixed support, and makes no assertion of machine-precision speed. The fixed-support and fixed-nullity statements have different hypotheses. The [fixed-nullity result](SparseJet.md) permits growing numbers of monomials and binary exponent matrices, under a coefficient-independent threshold.
