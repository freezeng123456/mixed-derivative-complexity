# Independent check of the coefficient-specific threshold

Private internal mathematical review, 13 December 2026. I started from the proposed mechanism and the definition in [CircuitCrit §3](CircuitCrit.md). I then checked the large-count translation argument in the replacement proof. I find the upper bound valid, including the critical value. The fixed support, exact interval of positive jets, binary exponent output and polynomial cost of relative jet queries are essential qualifications to the complexity claim. I did not independently recheck the lower bound here.

The two main risks were a rare arithmetic residue and an exponentially small mean. A fixed-distance integer witness resolves both after taking logs. Below is a version with elementary constructions for the height bound, partition, profile evaluation, integer counts and noisy summation. They permit the proof to dispense with local limit estimates and symbolic real elimination. All dimension-dependent constants below are computable from the fixed matrix. This does not imply a practical floating-point algorithm.

## 1. Curvature, faces and arithmetic holes

Write \(V\) for the fixed nonnegative integer matrix with \(r\) nonzero columns, \(B\) for \(V\) with a final total row of ones, \(e\) for the final coordinate vector, \(b(s)=(N,s)\), \(n=|N|_1\), and \(w_i>0\) for binary rational weights. On \(x\ge0,\ Bx=b(s)\) minimize
\[
  F(s)=\sum_i x_i(\log(x_i/w_i)-1),
\]
with continuous extension at zero. The real totals form a compact interval in \([0,n]\), or the constraints are infeasible. Enumerating basic solutions suffices for all these linear questions. Handle an empty interval, \(n=0\), and a singleton directly. When \(\mathbf1\) belongs to the row space of \(V\) there is at most one total whatever the target.

On the open interval the indices simultaneously admitting positive coordinates are exactly the indices \(I\) admitting positive coordinates anywhere on \(Vx=N\). Average witnesses and then interpolate toward an endpoint. The derivative into a previously zero coordinate is minus infinity, so the unique minimizer uses every available coordinate. Independent rows of \(V_I\) together with the total row give a matrix \(A\) of full row rank. The total row is independent here since the total varies. Write \(a_i\) for its columns. On this support
\[
 x_i=w_i e^{a_i^\top\lambda},\qquad Q=A\operatorname{diag}(x)A^\top\succ0 .
\]
The implicit function theorem gives \(\lambda'=Q^{-1}e\) using the reduced row coordinates. Consequently
\[
 F''(s)=e^\top Q^{-1}e=\min_{V_I h=0,\ \mathbf1^\top h=1}\sum_{i\in I}h_i^2/x_i.
\]
Indeed \(x'\) meets the constraints and is orthogonal to the kernel for this quadratic form.

For the full-support threshold put
\[
 R(z)=\Big(\sum_i z_i\Big)\min_{Vh=0,\ \mathbf1^\top h=1}\sum_i h_i^2/z_i,
 \qquad C_*=\inf_{\xi>0}R((w_i\xi^{v_i})_i).
\]
There is a linear form \(u\) vanishing on active columns of \(V\) and strictly positive on the rest. Otherwise zero lies in the convex hull of the inactive columns projected orthogonally to the complement of the active span. A small multiple of such a combination could be added while compensating on a strictly positive active solution. This contradicts inactivity. Apply the full tilt with a log parameter that agrees with the active multiplier for \(V\), then subtract \(t u\) and send \(t\) to infinity. A common scale cancels from \(R\). Test the full minimum with the active minimizer extended by zeros. This proves \(C_*\le sF''(s)\) without continuity of an inverse at rank loss or attainment of the infimum.

At any integer triple strictly inside the real interval, integrating the second derivative against \(1-|t|\) on \([-1,1]\) gives \(\Delta^2 F(s)\ge C_*/s\) by Jensen's inequality. Thus
\[
 \Delta^2\log(G_s e^{-F(s)})\le\log(1+C/s)-C_*/s\le0
\]
for \(0\le C\le C_*\) on positive jet triples. A nonnegative shift of the jet index preserves the inequality. Integral endpoints can be treated separately with their own active supports. No derivative assertion at the endpoints is required.

For independent \(X_i\sim\operatorname{Pois}(x_i)\) put \(p_s=\Pr(BX=b(s))\). The order-\(s\) summand equals \(G_s e^{-F(s)}p_s\), by constancy of \(\sum_i k_i\log(x_i/w_i)\) over the fiber on its active support. Inactive counts vanish. The log-concavity just proved applies before multiplication by \(p_s\), including at orders where the integer fiber is empty. The zeros of \(p_s\) must be handled separately.

## 2. A single geometric argument for heights and relative tails

In a closed orthant the kernel of any column restriction of \(B\) is a pointed rational polyhedral cone after intersection with the orthant. Its generators can be found by cutting with \(\|z\|_1=1\), linear in that orthant, enumerating vertices and clearing denominators. Use primitive integer vectors. There are finitely many lists. Fix \(D\ge1\) greater than the sum of the one-norms in any one list. All rays in a decomposition of a vector have its weak coordinate signs and vanish on its zero coordinates if used with positive coefficients.

**Heights.** At an integral total, basic feasible solutions have denominators bounded by a constant from minors of \(B\). Averaging at most \(r\) witnesses gives a feasible \(y\) with every active \(y_i\ge c_B>0\). Choose an integer \(a\ge1\) such that \(c_B,w_i\ge 2^{-a}\) and \(n,w_i\le2^a\). For \(x_i<c_B\), decompose \(y-x\) as above and choose a used ray \(d\) with \(d_i>0\). Where \(d_j<0\), one has \(x_j\ge c_B\). Stationarity gives
\[
   \prod_{d_j>0}(x_j/w_j)^{d_j}
      =\prod_{d_j<0}(x_j/w_j)^{-d_j}.
\]
Each factor base on the right is at least \(2^{-2a}\), and the bases on the left are at most \(2^{2a}\). Therefore every active \(x_i\ge2^{-P}\), with \(P=(2D+1)a\). This argument works on any active face, including an integral endpoint. A bound at the integer orders suffices.

**Proximity.** If \(k\) is an integer witness, write \(k-x=\sum_d \alpha_d d\) in its orthant and set \(k^0=k-\sum_d\lfloor\alpha_d\rfloor d\). Then \(k^0\) is an integer witness between \(k\) and \(x\) coordinatewise, with \(\|k^0-x\|_\infty\le D\). Testing all nonnegative integers within \(D+1\) of a rational approximation to \(x\) accurate to \(1/4\) therefore decides feasibility exactly.

**Probability.** For \(n\ge1\) and any active mean, the mode at \(\lfloor x_i\rfloor\) has mass at least \(1/(2(2n+1))\) by Markov's inequality on the interval \(0,\ldots,2n\). The probability ratio in either direction of a unit step toward \(k_i^0\) is at least \(2^{-P}/(n+D+1)\). At most \(D+1\) steps suffice. Thus every nonempty fiber has
\[
 p_s\ge
 \left[\frac{1}{2(2n+1)}
 \left(\frac{2^{-P}}{n+D+1}\right)^{D+1}\right]^r \ge e^{-M},
 \qquad M=O_B(P+\log(n+2)).
\]
One can round the negative log up using binary lengths. Unconditional tail estimates now suffice at a logarithmic cost even for exceptionally unlikely residues.

## 3. Elementary evaluation at an integer order

This section and §4 give alternatives to the fixed-degree algebraic description of the mean curve. For the latter description one uses positivity, \(Bx=b(s)\) and one binomial for each vector of an integral spanning set of the real kernel. Logarithms show equivalence with stationarity on that support. Vanishing coordinates must first be deleted. At integer \(s\), §2 already provides the required lower bound without any algebraic root-size estimate.

For a direct numerical proof take independent rows \(A\) of the active restricted matrix at this order, with right side \(b_A\), and minimize
\[
             \Phi(\lambda)=\sum_i w_i e^{a_i^\top\lambda}-b_A^\top\lambda.
\]
The unique minimizer \(\lambda^*\) satisfies \(\min\Phi=-F(s)\). Solving \(A^\top\lambda^*=\log(x/w)\) with a fixed left inverse bounds \(\|\lambda^*\|_\infty=O_B(P+a)\). On that rational box the absolute values and derivatives of \(\Phi\) are bounded by \(2^{O_B(P+a)}\). The coefficient in the exponent can be chosen by absolute sums of entries of the fixed matrices.

A candidate within additive \(\delta\) of the minimum is computable in time polynomial in \(P+a+\log(1/\delta)\). Minimize successively over coordinates. Each section minimum as a function of the current coordinate is convex and inherits the same Lipschitz bound from the rectangular domain. Trisect the interval and discard the outer third with the larger estimated value at its adjacent trisection point. Use recursive minimization to error \(\delta/64\) in the other coordinates and evaluate the returned candidate to \(\delta/64\). If a minimizer is first lost, the discarded-side sample has true section minimum at most \(2(\delta/32)\) above optimum, by monotonicity of secant slopes. Otherwise shrink to width \(\delta/(8L)\) for Lipschitz bound \(L\ge1\) and sample an endpoint. Retain the best evaluated candidate among all samples. This gives the desired error, and recursion has fixed depth. Rational arithmetic with exponential series on bounded arguments and range reduction computes the objective to the specified precision with polynomial bit sizes.

Writing \(u_i=a_i^\top(\lambda-\lambda^*)\), the exact objective gap is \(\sum_i x_i(e^{u_i}-1-u_i)\). For \(0<h\le1\) and \(|u_i|\ge h\) the bracket is at least \(h^2/6\). Taking \(\delta<2^{-P}h^2/6\) controls all log means to \(h\). A polynomial number of bits therefore gives any required absolute precision in the means and profile, even after multiplication by binary orders. This high precision is needed only for the known smooth data. It places no extra demand on the unknown jet.

## 4. A rational partition of the mean curve

For every subset \(J\) of the interior support with \(e\notin\operatorname{span} A_J\), fix a rational linear functional \(\ell_J\) vanishing on this span with \(\ell_J(e)=1\). Mark the rational total \(t_J\) at which \(\ell_J(b_A(t_J))=0\). Include the two real endpoints as marks. They are rational by vertex enumeration. The number of marks depends only on \(B\). Write \(d(s)>0\) for distance from an unmarked \(s\) to this set, retaining even marks outside the interval.

Choose a fixed \(C_0>1+\max_J\sum_i|\ell_J(a_i)|\). Columns with \(x_i(s)\ge d(s)/C_0\) span \(e\). Otherwise taking this set as \(J\) gives
\[
  d(s)\le|s-t_J|=\left|\sum_{i\notin J}\ell_J(a_i)x_i(s)\right|<d(s).
\]
Express \(e\) using those columns with uniformly bounded coefficients, by a fixed choice for every possible set.

For every column \(a_i\), the entries of \(\operatorname{diag}(x)A^\top Q^{-1}a_i\) are bounded by a constant independent of the means. In fact for any fixed right side \(v\) this solution is the average of the basic solutions \(A_T^{-1}v\), padded by zeros, with weights
\[
             (\det A_T)^2\prod_{i\in T}x_i/\det Q.
\]
Differentiate the Cauchy–Binet expansion of \(\det Q\) under a perturbation of column \(a_j\) by \(t v\). On the matrix side the derivative divided by \(2\det Q\) is \(x_j a_j^\top Q^{-1}v\). The other side is precisely the weighted basic coordinate. Vanishing minors have zero derivative after squaring.

Now use the high-mean representation of \(e\) and symmetry of \(Q^{-1}\). Uniformly in the interior off the marks,
\[
                |(\log x_i)'(s)|=|a_i^\top Q^{-1}e|\le C_1/d(s).
\]
Thus geometric bins require no exact comparisons with algebraic functions. Between consecutive marks in the real interval split at the midpoint and use shells at distance \([u,2u]\) from the nearer mark, starting at the midpoint and halving down to a remaining length at most one. Handle the end pieces and any integral marks individually. Each shell cut into \(\lceil C_1/\eta\rceil+1\) equal pieces gives \(|\log(x_i(s')/x_i(s))|\le\eta\) on every piece. Assign boundaries consistently and intersect with integer orders and the jet interval. The resulting \(O_B((1+\log(n+2))/\eta)\) pieces have rational endpoints of polynomial bit size.

## 5. Residue classes and comparison by translations

For \(0<\epsilon\le1/4\) choose an integer \(U\) at least a sufficiently large fixed multiple of \(1+M+1/\epsilon\). For definiteness use
\[
 H=U^{12},\qquad K=8(r+1)H,\qquad 0<\eta\le\epsilon/U^{16}
\]
with \(\eta\) a power of two within a factor two of the displayed upper bound. In a piece of §4, estimate the means at the first integer to absolute error \(1/8\). Declare estimated means at least \(H\) large, with index set \(L\). The complementary active set is \(S\). Large means stay above \(H/2\) and small means stay below \(2H\). All constants depend only on \(B\), and all these numerical thresholds are polynomial in input length and \(1/\epsilon\).

If \(e\notin\operatorname{span}B_L\), a fixed separating linear form, normalized to one on \(e\), applied to \(b(s')-b(s)\) yields \(|s'-s|=O_B(H\eta)\). The piece has boundedly many orders. Otherwise choose a positive integer \(m_L\) with \(m_L e\in B_L\mathbb Z^{|L|}\) by clearing denominators. Split the piece by the \(m_L\) residues. Both the modulus and the relevant matrix constants are fixed once the support is fixed.

Retain counts with \(\sum_{i\in S}k_i\le K\) and \(|k_i-x_i|\le U\sqrt{x_i}\) for every \(i\in L\). By the exponential moment at one and the Poisson Chernoff bound for deviations at most the mean, the unconditional missed mass is at most
\[
    e^{2rH(\exp(1)-1)-K}+2r e^{-U^2/3}.
\]
The second estimate follows by optimizing the exponential moment and using \((1+t)\log(1+t)-t\ge t^2/3\) for \(0\le t\le1\), with the lower tail stronger. By §2 this bound is at most \(\epsilon p_s/100\) on every feasible order, on increasing the fixed multiplier in \(U\). This argument includes \(L=\varnothing\) and \(S=\varnothing\).

Within one residue let \(x,x'\) be the means at \(s,s'\). There is \(z\in\mathbb Z^{|L|}\) with
\[
 B_L z=(s'-s)e,\qquad
                 \|z-(x'_L-x_L)\|_\infty=O_B(1+H\eta)=O_B(1).
\]
Indeed \(B_S(x'_S-x_S)\) lies in the image of \(B_L\) and has norm \(O_B(H\eta)\). Use a fixed right inverse on that image to correct the real large-coordinate difference. Subtract any integral particular solution, round the resulting kernel coefficients in an integral real basis, and restore the particular solution. A basis of the full integer kernel is unnecessary.

Keep the small counts and add \(z\) to the large ones. Images of retained counts are nonnegative since \(U/\sqrt{x_i}\) is small and translated displacements differ by a constant. This map injects the retained part into the entire new fiber. Nonempty fibers have positive retained mass. Feasibility therefore propagates along the whole residue, including across holes in the original set of totals.

For small counts the total log probability changes by \(O_B((H+K)\eta)\). The Gaussian expansion in the proposed translation proof is uniform in this regime. The following exact recurrence also suffices. Write \(p_x(k)=e^{-x}x^k/k!\) in this paragraph. For a single large count let \(k=x+d\). At fixed displacement,
\[
 \log\frac{p_{x+1}(k+1)}{p_x(k)}
   =-1+(x+d)\log(1+1/x)-\log(1+d/(x+1))
   =O((1+U^2)/x).
\]
The linear terms in \(d/x\) cancel. Telescope in either direction for \(|z_i|=O_B(\eta x+1)\) unit steps. All intermediate means are comparable to \(x\) and all counts are positive. Correct the final mean by \(O_B(1)\) at derivative \(k_{\rm new}/x_{\rm current}-1=O_B(U/\sqrt H)\). This compares the two individual masses in log scale within
\[
    O_B\big((H+K+1+U^2)\eta+U/\sqrt H\big)<\epsilon/100
\]
after summing over coordinates. The telescoping identity is only an estimate, and does not require executing a large number of steps. Apply the injection from each side, allowing the omitted fraction each time. It follows that on a feasible progression
\[
                           |\log(p_{s'}/p_s)|<\epsilon/20.
\]
A requirement that the image lie inside the new retained window would complicate the argument needlessly. The comparison uses the entire receiving fiber.

## 6. Direct evaluation of a representative

At one order per residue, or any separately treated integer order, first apply the feasibility test in §2. For a feasible order enumerate the small counts of total at most \(K\). For a large coordinate use a rational estimate \(\widehat x\) to absolute error \(1/8\), and let \(T=1+\lceil\sqrt{\widehat x}\rceil\), computed by rational comparisons. Keep all integers with \(|k-\widehat x|\le2UT\), clipped to \([0,n]\). For large \(U\) this contains all needed retained counts and lies within \(4U\sqrt{x}\) of the true mean. This enlargement prevents dependence on exact floors of unknown real means.

Split into consecutive groups with at most
\[
              \max(1,\lfloor\epsilon T/(10^5(r+1)U)\rfloor)
\]
integers each, using this size except possibly in the last group. There are \(O_r(1+U^2/\epsilon)\) groups per coordinate. Between adjacent included integers \(|\log(x/(k+1))|\le10U/\sqrt x\). By the Poisson recursion, the product of coordinate masses varies by less than \(\epsilon/100\) in log scale on a product of groups, since \(T\le2\sqrt x\). Multiply the value at one corner by the exact number of solutions of \(Bk=b(s)\) in the integer box. The corner need not satisfy the equation. Summing these products counts only solutions, with positive weights and controlled relative error.

### Exact counts with fixed coefficients

Here is an elementary replacement for general polytope counting. Handle \(Bk=b\) as pairs of inequalities, include all coordinate bounds, and start with polynomial weight one. At each step eliminate the last integer variable. Its possible values run from the maximum of finitely many lower bounds to the minimum of upper bounds, each a floor or ceiling of a rational affine form in the other variables. Split the others into residue classes modulo the least common multiple of the nonzero coefficient magnitudes of the eliminated variable. After writing them as this modulus times new integers plus residues, all bounds are integer affine in the new variables. Split according to the first maximizing lower bound and first minimizing upper bound, and impose lower \(\le\) upper. Strict ties are resolved by integer unit shifts. Keep the inequalities independent of the eliminated variable.

Sum the polynomial weight over that integer interval by taking polynomial finite differences in reverse, obtaining another polynomial in the remaining variables. For example the binomial basis obeys \(\binom{t+1}{j+1}-\binom t{j+1}=\binom tj\). Recurse to dimension zero. At fixed depth all coefficient matrices, moduli, degrees and branching counts range over fixed finite lists. Right sides and polynomial weight coefficients retain polynomial bit size. Coordinate bounds ensure finite intervals throughout. The procedure counts disjoint cases exactly in polynomial bit time and also covers lower-dimensional boxes.

### Mass arithmetic

The log of a corner factor is \(-x+k\log x-\log(k!)\). For a direct elementary calculation of the factorial term, divide \([1,k]\) into integer dyadic bands \([A,2A-1]\), truncating the last one. Expand \(\log t=\log(2A)-\sum_{j\ge1}(1-t/(2A))^j/j\). The tail after degree \(d\) is at most \(2^{-d}\). Summing the resulting polynomial over each interval by finite differences gives additive error \(k2^{-d}\), in addition to the approximation of \(\log 2\). Degree \(O(1+\log(n+2)+\log(1/\epsilon))\) suffices with guard bits. The triangular change of polynomial bases and powers of binary integers use polynomial bit size. The same series after range reduction evaluates logs of positive data. Use §3 for enough accuracy before multiplication by \(k\). The tail, variation and an arithmetic budget \(\epsilon/100\) permit a log error below \(\epsilon/20\) for the representative probability.

## 7. Jet precision and conclusion

Use [LogSum](LogSum.md) on \(f_s=G_s e^{-F(s)}\) separately on each surviving progression. Restriction to an arithmetic progression preserves log concavity by summing first differences. Here is a shorter self-contained rule sufficient for polynomial time. With \(\tau=\epsilon/256\), use log lower estimates \(a_i\in[\log f_i-\tau,\log f_i]\) at indices of a progression of length \(l\). This needs only relative jet accuracy proportional to \(\epsilon\), plus the smooth calculation of §3. Tercile search retaining the best sample \(p\) gives \(\max\log f\le a_p+2\tau\). Indeed, compare the two points at distances \(\lfloor(\text{right}-\text{left})/3\rfloor\) from the ends. If the discarded outer third first contains the maximum, its adjacent sample is within \(\tau\) of the maximum by concavity and the comparison. Evaluate the final constant-size interval directly.

For \(j=1,\ldots,1+\lceil\log(l/\tau)/\tau\rceil\) use threshold \(\theta_j=a_p-j\tau\). An integer upper bound on the number of levels using binary lengths is sufficient. Bisect on both sides from \(p\) to artificial failing endpoints until passes and failures of \(a_i\ge\theta_j\) are adjacent. Between passing endpoints the true logs are at least \(\theta_j\). Outside they are below \(\theta_j+\tau\), since the adjacent failures have true logs strictly below that level, which is at most \(\log f_p\). Concavity forces all farther values lower still. These intervals therefore nest even with noisy answers. Weight the successive differences by \(e^{\theta_j}\). This loses at most \(3\tau\) in log scale on retained terms and omits at most \(\tau e^{a_p}\) total. The number of calls is polynomial in \(\log(l+1)\) and \(1/\epsilon\).

For binary exponents take logarithms of mantissas and compute exponent times \(\log2\) to absolute precision using extra bits proportional to the exponent's bit length. To exponentiate a computed log, approximate its quotient by \(\log2\), take the floor of the approximation and evaluate only the bounded residual exponential. Drop summands more than \(\lceil\log_2(J/\tau)\rceil+2\) exponents below the largest of \(J\) positive scaled summands before alignment. This bounds relative loss by \(\tau\). Positive addition and multiplication by the representative probability leave ample room for rounding within the requested \(\epsilon\). Empty intersections, infeasible integer totals and zero jets are decided separately. The oracle must supply polynomial-length replies at that accuracy, and polynomial bit time requires the corresponding time guarantee. No curvature comparison based on finite-precision jet differences is needed.
