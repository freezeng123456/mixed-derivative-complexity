# Independent internal review of the fixed-support threshold

13 December 2026. Private mathematical review of the version of [Toric.md](Toric.md) with the single cutoff \(H=U^{12}\). The review is internal. No external referee has checked these arguments.

**Verdict.** I found no obstruction to the conditional upper bound at equality. Two small qualifications concern negative curvature constants and the jet range for derivatives in the constant term. For arbitrary input positive rational weights, §§2.1–2.2 and §3 give \(O_V(\log(n+2)+\epsilon^{-1/2})\) jet calls per output. The argument uses the probability computation in Toric and the interpolation estimates in LogSum. Sections 2.3–2.4 give a self-contained alternative for the jet approximation with \(O_V(\epsilon^{-1/2}\log(n+2))\) calls.

## 1. Checks on the proof

* **Formula and promises.** On multiplying the order-\(s\) Taylor term by the multinomial expansion, \(s!\) cancels and the denominators are precisely \(\prod k_i!\). The sum is finite since \(|k|\le n\). A positive interval for the jets, known to the algorithm, is important and can be intersected with the available orders. Zero tests on the inner fibers do not require relative jet estimates. The bound is for binary mantissas with signed binary exponents of polynomial bit length. Expanding the answer as a binary integer or an ordinary rational numerator and denominator would invalidate that bound in general.
* **Faces and singleton orders.** Compactness follows from the no-zero-column condition. The allowable real totals are the linear image of a compact rational polytope. If the total row is redundant, check feasibility and integrality of the forced total before evaluating it. Even when that row is independent globally the particular target may force one order. Remove coordinates forced to zero by **real** feasibility at such an order, or at each separately treated integral endpoint. Removing coordinates that vanish only on all integer solutions would be inappropriate for computing the interior profile. For a nondegenerate interval the simultaneous positive solution on the union of real supports has strictly interior total, since the total varies on that support. Mixing toward either endpoint preserves positivity strictly before reaching it. A proper active set is an exposed face by the projected-column separation argument in Toric, which only needs strict positivity on the union. The cases \(N=0\), no surviving columns and empty jet range are direct.
* **Curvature.** With independent rows, the multiplier Jacobian is \(B\operatorname{diag}(x)B^\top\succ0\). The derivative of the minimizer is the unique weighted minimum-norm solution, since \(\operatorname{diag}(1/x)x'\) lies in the row space. In restricting (1) to a face the full minimum is bounded **above** by the trial direction extended by zero. Passing to the exposing limit gives \(C_*\le sF''\), the required direction. Scaling all rates does not change \({\cal R}\). Cauchy gives \({\cal R}\ge1\), so one can always enlarge a negative \(C\) to zero. With this convention \(\Delta^2\log G_j\le\log(1+C/j)\le C/j\) and the triangular integral of \(F''\) is at least \(C_*/j\). This uses only triples strictly inside the real interval. Restricting to a progression preserves concavity of the log even at intervening integer orders with empty fibers, since the profile exists independently of integer feasibility.
* **Algebraic calculations.** Positivity turns the kernel binomials into the exact row-space equations by taking logs. A basis spanning the real kernel suffices. The unique projected coordinate at an integer order is isolated in the real formula. With fixed numbers and degrees of polynomials, eliminating variables, isolating univariate roots, and comparing algebraic numbers use polynomial bit length. The root bound after removing powers of the variable applies to the positive root. A ratio cut \(2^{-P}(1+\theta)^j\) has polynomial bit length because there are only polynomially many cuts. Project each comparison separately to keep the degree and number of variables fixed. Whole intervals of equality, isolated contacts and endpoints between integers are handled by the sign cells. Only the bounds at integer arguments enter the binning. These steps need algebraic comparisons, never the sign of a numerically computed difference of logarithms.
* **Rounding and feasibility.** For the cone containing \(k-x\), taking the integer part of every ray coefficient leaves each coordinate between \(x_i\) and \(k_i\), including equality at zeros. The norm of the remainder is bounded by the sum of the norms of the finitely many rays, independently of the center. This proves both the finite cube test and the uniform lower bound on a positive fiber mass. No integrality of the entropy minimizer or normality of the semigroup is used.
* **Binning and the translates.** If \(e\notin\operatorname{im}B_L\), the annihilating functional applied to the difference of the two means gives a bound \(O_B(H\theta)\) on the order difference. Otherwise clearing denominators gives \(De\in B_L\mathbb Z^L\) even with redundant rows. The correction for an image discrepancy under translation is \(+T_L B_S(x'_S-x_S)\), where \(B_L T_L\) acts as the identity on the image. Its norm is \(O_B(H\theta)\). Subtract an arbitrary integer solution and round the remaining real kernel coefficients in a fixed integral spanning basis. Restoring the solution leaves an integer vector within \(O_B(1)\) of the desired real displacement. No bound on the first integer solution is needed. This map is injective and targets the whole new fiber. Its image need not obey the new tail cutoff.
* **Error in mass.** The unconditional discarded probability is at most \(e^{-\Omega_B(H)}+2r e^{-U^2/3}\). With (5) it is a small relative error when the multiplier in \(U\) is large. In the large entries \(x'\asymp x\) and the translated displacement is \(d'=d+O_B(1)\). Thus \(|d'^2/x'-d^2/x|=O_B(U^2\theta+(1+U)/\sqrt H)\). Both Stirling remainders together cost \(O_B((1+U)^3/\sqrt H)\). At \(H=U^{12}\) this last term is \(O_B(U^{-3})\). The small-count error is \(O_B(\epsilon U^{-4})\). The two injections and the two source tail bounds imply (8). In particular a feasible progression cannot acquire an undetected hole.
* **A representative and the bit model.** Within a retained large-coordinate block, the exact consecutive mass ratio is \(x/(k+1)\). The bound \(4U/\sqrt{x}\) on its absolute log is enough. A floor below two in the proposed block length implies \(\sqrt{x}=O_r(U/\epsilon)\), so even individual enumeration there is polynomial. Counts on boxes have at most \(O_r(\log(n+2))\) bits. A lower corner may violate a linear constraint but its product mass compares to every point in the box. Algebraic bounds on \(x\) and Stirling with a remainder or a direct factorial suffice for absolute log accuracy. Guard bits logarithmic in \(n+2\) cover multiplying logs by orders. For a log of large absolute value \(u\) and a desired small error \(\delta\), use an integer within one of \(u/\log 2\), then exponentiate the bounded residual. The integer need not be its exact floor. Polynomial bit length of \(u\) before the binary point and \(O(\log(1/\delta))\) guard bits suffice. Never align mantissas over an exponentially large shift. For a sum of \(m\) positive terms drop terms below \(\delta/m\) times the largest only with that budget, or round each positive addition to relative error \(O(\delta/m)\).
* **Parameter gradients.** For \(h\) derivatives in \(c\) and multi-index \(\beta\) in the coefficients, the new target is \(N-V\beta\), and the jet shift is \(h+|\beta|\). The original \(N!\) is unchanged for raw derivatives. A negative coordinate yields zero. The jet promise must cover the shifted indices, for example through \(n+h\) since \(\|V\beta\|_1\ge |\beta|\). The shifted curvature claim uses \(C\ge0\), or the enlargement to zero above. Literally a negative constant need not survive a shift. For example \(C=-1/2\) and positive jets with equality at \(j=2\) yield a shifted ratio \(3/4\) at \(j=1\), larger than \(1/2\). At zero polynomial coefficients differentiate first, then discard the zero columns in the remaining coefficient sum. The threshold is for the surviving positive support. If none survive only the residual target zero contributes.

The counterexample in Toric to log concavity of the actual order coefficients has \((1/4)^2<1/6\), as required. The lower bound is a separate point-access argument. The upper bound here does not assert a corresponding time lower bound for a visible formula, nor stability at machine precision.

## 2. A weight-independent bound on jet queries

Under the upper-bound assumptions of Toric, for **arbitrary input positive rational weights** and \(0<\epsilon\le1/4\), the number of jet calls per output can be bounded by
\[
            O_V\!\left(\min\{n+1,\epsilon^{-1/2}\log(n+2)\}\right).        \tag{A}
\]
Each call uses relative accuracy a fixed constant times \(\epsilon\). The other bit costs stay polynomial in the input length and \(1/\epsilon\), with degrees depending on the support. The bound holds with adversarial errors in the requested accuracy range. It carries over to all the fixed-order coefficient and constant-term derivatives by the substitutions in §1.

The fine partition in Toric is useful for the bit algorithm but need not be visible to the jet oracle. We first group orders in a bounded number of much larger progressions. We then approximate the log-concave profile on each of those and use the fine partition only for the final weighted sums.

### 2.1. Coarse progressions with polynomial variation in probability

Use the active columns and real interior orders of Toric. On the integer interval of positive jets write
\[
               f_s=G_s e^{-F(s)},\qquad p_s=\Pr(BX=b(s)),\qquad
               X_i\sim\operatorname{Pois}(x_i(s))
\]
with independent coordinates. There is a computable constant \(D\) depending only on \(B\) and a partition into \(O_B(1)\) progressions, including possible singletons, such that on each either every \(p_s=0\), or
\[
                    \max_s p_s/\min_s p_s\le(n+2)^D.              \tag{B}
\]
This statement is uniform in \(w\). A bound on \(1/\min p_s\) alone would give a dependence on the coefficient bit lengths.

Let \(d\) be the uniform rounding distance of Toric §3. For every split into large and small columns \(L,S\), choose a linear right inverse \(T_L\) of \(B_L\) on its image, extended linearly to the ambient space. Choose a fixed integer \(R\ge1\) bounding both \(\|T_LB_S\|_{\infty\to\infty}\) and the distance needed to round a real kernel vector in an integer spanning basis of \(\ker B_L\), over all splits. Fix integer thresholds
\[
           W_0=1,\qquad W_{j+1}=4(R+1)(W_j+d+1),\quad 0\le j\le r.
\]
Partition by the comparisons of each \(x_i(s)\) with these fixed thresholds. The algebraic relation in Toric has bounded complexity on the real line, so there are \(O_B(1)\) interval cells, computable in polynomial bit time. On a cell one of the \(r+1\) disjoint open gaps contains no coordinate. Taking \(W=W_j\) and \(H=W_{j+1}\) from that gap, we have throughout the cell
\[
                         x_S\le W,\qquad x_L\ge H
\]
coordinatewise. If \(e\notin\operatorname{im} B_L\), a linear form annihilating \(B_L\) and taking value one on \(e\) shows that order differences are \(O_B(W)=O_B(1)\). Use singletons. Otherwise pass to residues modulo a fixed positive integer \(a\) with \(ae\in\Lambda_L=B_L\mathbb Z^{L}\).

On such a progression the bounded set
\[
          Y=\{y\in\mathbb Z_{\ge0}^{S}:\|y\|_\infty\le W+d,
                           \ b(s)-B_S y\in\Lambda_L\}
\]
is independent of \(s\). It is computable by finite enumeration and integer linear algebra. For \(y\in Y\) the vector \(x_L+T_LB_S(x_S-y)\) has image \(b(s)-B_S y\). Subtract an integer solution guaranteed by lattice membership, round the kernel difference, and add back that solution. This yields an integer completion \(k_L\) with
\[
              \|k_L-x_L\|_\infty\le R(W+d+1)\le H/4.
\]
In particular the counts are positive. Each large-coordinate mass at this completion is at least \(c_B(n+2)^{-1/2}\) for a computable \(c_B>0\), by Stirling and the bounded displacement. All thresholds are fixed constants here.

Conversely any integer configuration \(k\) in the fiber has a conformally rounded \(k^0\) with \(k^0_S\in Y\). The independent Poisson mass at \(k^0\) is at least that at \(k\), because moving integer counts toward the mean without crossing it never decreases Poisson mass. This follows immediately from the adjacent ratio \(x/(k+1)\). Writing \(P_s(y)=\Pr(X_S=y)\), we obtain, for nonempty \(Y\),
\[
          c'_B(n+2)^{-r/2}\max_{y\in Y}P_s(y)
            \ \le\ p_s\ \le\ (n+1)^r\max_{y\in Y}P_s(y).           \tag{C}
\]
The upper bound counts at most \((n+1)^r\) configurations and bounds each by the mass of its rounded small part. Empty \(Y\) means every order on the progression is infeasible.

For \(s,s'\) on the same progression let \(x=x(s)\), \(x'=x(s')\), and \(\Delta\ell=\log(x'/x)=B^\top\alpha\) by the multiplier equations. We have \(\|\Delta\ell_L\|_\infty\le\log(n+2)\), while the analogous small-coordinate bound could depend on the input weights. For each fixed \(y\in Y\),
\[
\begin{aligned}
 \log\frac{P_{s'}(y)}{P_s(y)}
     &=y^\top\Delta\ell_S-\mathbf1^\top(x'_S-x_S)\\
     &\le(y-x_S)^\top\Delta\ell_S\\
     &=\big(T_LB_S(y-x_S)\big)^\top\Delta\ell_L
       \le rR(W+d)\log(n+2).
\end{aligned}                                                       \tag{D}
\]
The inequality uses \(\log t\le t-1\). The equality uses \(B_S(y-x_S)\in\operatorname{im} B_L\), by the definition of \(Y\) and the balance equations. Reversing \(s,s'\) gives the other direction. This avoids any assumption that the individual tiny rates are comparable. Taking maxima in (D) and applying (C) proves (B). All constants are effective, for example by using the explicit Stirling upper bound on the factorial in (C) and enlarging the final integer \(D\). Each coarse arithmetic progression inherits log concavity of \(f_s\).

### 2.2. Localization with noisy probes

Cache all jet answers, using the finer requested tolerance from the outset if a later stage requires it. If \(\epsilon<(n+1)^{-2}\), direct enumeration of orders meets (A) and has polynomial bit cost in \(1/\epsilon\). Use the same direct option whenever it is cheaper. Otherwise choose a dyadic \(\epsilon/8192<\eta\le\epsilon/4096\). Index one positive coarse progression consecutively and write \(h_i=\log f_i\), where the subscript now refers to the progression. Obtain a dyadic \(u_i\) within \(\eta\) of \(h_i\) from a relative jet probe and absolute log computations. The magnitudes of the logarithms may be large, but their binary lengths to this precision are polynomial.

Here is the full localization argument. On an available interval \([a,b]\) of width at least three put \(t=\lfloor(b-a)/3\rfloor\), \(x=a+t\), \(y=b-t\). Probe \(x,y\). If \(u_x\le u_y\) discard through \(x\) from the left. Otherwise discard from \(y\) to the right. In the first case \(h_x-h_y\le2\eta\) and \(h_i-h_x\le2\eta\) for \(i\in[a,x]\) by concavity and \(x-a\le y-x\). The other case is symmetric. Probe the final interval in full and let \(M=u_p\) be the greatest recorded value, including discarded probes. With \(O(\log(n+2))\) calls this gives
\[
                 M-\eta\le h_p\le\max_i h_i\le M+3\eta .
\]
No error accumulates across comparisons since each discarded value is compared to a recorded probe.

On each side of \(p\), measured in increasing distance, clip the exact log to \(g_i=\min(h_p,h_i)\) and use \(v_i=\min(M,u_i)\). Then \(g\) is concave and nonincreasing on the side, \(|g_i-v_i|\le\eta\), and \(0\le h_i-g_i\le4\eta\). Write
\[
         A=(D+1)\lceil\log_2(n+2)\rceil+\lceil\log_2(1/\eta)\rceil.
\]
This is \(O_B(\log(n+2))\) in the present regime. By bisection between the peak and a fictitious exterior value \(-\infty\), find adjacent probes with \(v_i\ge M-A\) and \(v_{i+1}<M-A\). The endpoints of a bisection bracket always have opposite answers, even if the noisy answers are not monotone. Keep the side up through \(i\). Monotonicity of the exact clipped log gives range at most \(A+2\eta\) on the retained side. Every omitted actual log is below \(M-A+\eta<h_p\), since a clipped value strictly below \(h_p\) equals the original. Relative to the single peak contribution, the omitted mass on both sides together is at most
\[
                (n+1)(n+2)^D e^{-A+2\eta}\le 2\eta .               \tag{E}
\]

### 2.3. Adaptive secants on an integer interval

Consider one retained side indexed by \([0,m]\). The case \(m=0\) is direct. Split off \([m-1,m]\). Use the remaining blocks
\[
        [m-\min(m,2^{j+1}),\ m-2^j],\qquad j\ge0,\quad 2^j<m .
\]
These cover the side with overlaps only at endpoints. Put \(s_i=g_i-g_{i+1}\) for \(0\le i<m\), so \(0\le s_0\le\cdots\le s_{m-1}\). For a block \([a,b]\) of width \(l\), put \(V=s_{b-1}-s_a\). The construction and telescoping give
\[
         \sum_{\rm blocks} lV
            \le\sum_{i=1}^{m-1}(m-i)(s_i-s_{i-1})
            \le g_0-g_m\le A+2\eta .                             \tag{F}
\]
Indeed \(l\le m-i\) for internal jumps of its block, and its terminal width-one block has \(V=0\).

On a current subinterval \([a',b']\) of width at least two, probe the floor midpoint and compare \(v\) there with the secant joining the endpoint \(v\) values. Accept that secant if the noisy midpoint defect, value minus secant, is at most \(4\eta\). Otherwise split at this midpoint and recurse. Width one is always accepted. On acceptance the true midpoint defect is at most \(6\eta\). Concavity makes the true defect nonnegative, concave and zero at both ends. Its maximum is at most three times the midpoint defect, by interpolation from a maximizer to the opposite endpoint and the middle-third position of the floor midpoint. The stored secant \(q\) therefore satisfies
\[
                          |g_i-q(i)|\le19\eta
\]
at every integer of its interval. All tests are on computed rational numbers.

For a block of width \(l\) at depth \(j\), there are at most \(2^j\) failures. A failed interval of width \(u\ge2\) has true midpoint defect greater than \(2\eta\) and at most \(u\) times its internal slope variation, since the secant slope lies between the extreme slopes. We have \(u\le\lceil l/2^j\rceil\le 2l/2^j\). The internal slope variations of disjoint intervals at this depth sum to at most \(V\). Thus the number of failures is at most
\[
                         \min\{2^j,lV/(2^j\eta)\}.
\]
Summing the geometric bounds before and after their crossing gives \(O(\sqrt{lV/\eta})\) failures. Including their children and the first test costs \(O(1+\sqrt{lV/\eta})\) probes on that block. By (F) and Cauchy, the whole side costs
\[
        O\!\left(\log(n+2)+
           \sqrt{(A+2\eta)\log(n+2)/\eta}\right)
             =O_B(\epsilon^{-1/2}\log(n+2)).
\]
There are only \(O_B(1)\) sides. Caching and the direct treatment of the real endpoints give (A).

### 2.4. Finish without further jet queries

Count the peak and each shared endpoint once. Refine the accepted secant intervals by the fine probability cells and their residue conditions in Toric §§3–5, computed at tolerance \(\epsilon/4\). Intersections of two arithmetic progressions in an interval are empty or arithmetic progressions, found by integer congruences. The estimator for \(p\) at a fine representative requires no jet and has absolute log error below \(\epsilon/40\) throughout its positive fine progression, including the transfer error. For a secant clipped onto one intersection, the remaining factor to sum is exactly of the form
\[
                  e^{q(i_0)}\sum_{j=0}^{l-1} (e^b)^j,
\]
where \(b\) is the secant increment on that intersection. Singleton intersections need only the first factor.

Use positive repeated doubling for the geometric sum. For \(r=e^b\) maintain pairs \((r^u,S_u)\), \(S_u=\sum_{j<u}r^j\), combining indices \(u,v\) by
\[
          (r^u,S_u),(r^v,S_v)\longmapsto
                      (r^u r^v,S_u+r^u S_v).
\]
No division at a nearly unit ratio is needed. For instance with absolute log error \(\delta\) per primitive operation and in the initial positive ratio, the power errors are at most \((2u-1)\delta\), and the sum errors at most \(4u\delta\) for \(u\ge1\). This follows by induction, since positive addition before rounding inherits the larger input log error. Taking \(\delta=\eta/[100(n+1)]\) suffices and costs only logarithmically many extra bits. All secant increments are known rationals computed from the noisy probes. Polynomially many intersections, polynomial-bit binary exponents, and the summation rule of §1 keep the bit cost polynomial.

For clarity, discarding the tails costs at most \(2\eta\) relative by (E), clipping and the secants at most \(23\eta\) in log, and the probability estimates at most \(\epsilon/40\) in log. Allowing another \(\epsilon/16\) in log for arithmetic and the known derivative prefactor still gives total absolute log error below \(\epsilon/4\), sufficient for the claimed relative guarantee. Empty fibers, empty jet ranges and nonintegral singleton orders are detected exactly. The constants refer to the fixed column matrix only. Nothing in the jet bound controls the large polynomial degrees in the work needed to approximate the unweighted fibers.

## 3. Stronger bound by trimming the ends

The same assumptions give the improved bound
\[
          O_V\!\left(\min\{n+1,\log(n+2)+\epsilon^{-1/2}\}\right)      \tag{G}
\]
on jet calls, still uniform in the positive rational weights. This argument uses §§2.1–2.2 above and the univariate interpolation estimates of [LogSum.md](LogSum.md). Sections 2.3–2.4 give an alternative proof of the weaker (A) without those estimates. No lower bound matching (G) is asserted here.

### 3.1. Two bounds independent of the weights

First, \(C_*(w)\) is uniformly bounded above in terms of \(V\) when the total row is independent. Use independent rows of \(V\) and the entire column set in this paragraph. The polyhedron
\[
            \log w_i+v_i^\top y\le T\qquad(1\le i\le r)
\]
in \((y,T)\) is nonempty and has no line because the appended matrix \(B\) has full row rank. Hence it has a vertex. Equivalently, start at any point, move in a direction preserving all tight equalities until a new independent inequality binds, and repeat. One of the two signs must meet a new constraint if the tight rows do not span. At a vertex the tight columns contain a basis \(J\) of \(B\). The tilt \(a_i=w_i e^{v_i^\top y}\) has all entries at most \(e^T\), with equality on \(J\). Test the direction \(h_J=B_J^{-1}e\) supported there in (1) of Toric to obtain
\[
                C_*\le r\max_J\|B_J^{-1}e\|_2^2=O_B(1).           \tag{H}
\]
Adding back redundant rows with zero tilt parameters does not change this upper bound.

Second, on the interior real face use its own active columns and independent rows of \(V\). There is a uniform bound
\[
                |(\log x_i)'|\le C_B F''\qquad\text{for all }i.    \tag{I}
\]
Indeed the multiplier of the total row is \(F'\), by differentiating (2) and using the balanced constraints. Thus \((\log x)'=F''\mathbf1+V^\top y'\), with \(F''>0\). Since \(Vx'=0\), the vector \((\log x)'/F''=\mathbf1-V^\top u\) is the residual of the weighted least squares fit of the ones vector by \(V^\top u\), using weights \(x_i\). Write \(X=\operatorname{diag}(x)\). By Cramer's rule and Cauchy–Binet,
\[
 u=(VXV^\top)^{-1}V X\mathbf1
   =\frac{\sum_J \det(V_J)^2\big(\prod_{j\in J}x_j\big)(V_J^\top)^{-1}\mathbf1}
           {\sum_J \det(V_J)^2\prod_{j\in J}x_j},
\]
where \(J\) ranges over column bases of \(V\). For each numerator coordinate, replace the corresponding column in the rightmost factor \(V^\top\) by ones before applying the determinant expansion. The result is a convex combination of finitely many fixed fits. This proves (I) uniformly over active faces, even when some active rates are extremely small.

### 3.2. A local comparison for the probabilities

Retain the coarse split, thresholds and witness set \(Y\) of §2.1. Assume \(Y\ne\varnothing\) and \(e\in\operatorname{im} B_L\). Put
\[
       M_L(x)=\max_{J\text{ column basis of }B_L}\prod_{j\in J}x_j .
\]
Then throughout this progression
\[
                p_s\asymp_B M_L(x)^{-1/2}\max_{y\in Y}P_s(y).       \tag{J}
\]
All constants are uniform and effective. In particular (J) can replace (C) to give (B).

For the upper bound, take a maximizing basis \(J\). Given all small counts and the large counts outside \(J\), at most one completion on \(J\) is possible. The modal probability at each such coordinate is at most a constant times \(x_j^{-1/2}\) by Stirling. It remains to bound the sum of the small-count masses over the vectors \(y'\) admitting some completion. For each such \(y'\), rounding a completed fiber point toward \(x\) as in §2.1 produces a witness \(y\in Y\) coordinatewise between \(x_S\) and \(y'\). For fixed \(y_i\), the sum of individual mass ratios at \(y_i'=y_i+t\ge y_i\) is bounded by \(\sum_{t\ge0}W^t/t!=e^W\). For \(y_i'<y_i\) the between condition gives individual ratios at most one, with at most \(W+d\) choices. Multiply these bounds over small coordinates and sum over the bounded set \(Y\). This gives the upper bound in (J), regardless of how small the largest witness mass is.

For the lower bound take a maximizing witness and its completion \(k_L\) within \(R(W+d+1)\le H/4\) of \(x_L\), as in §2.1. For each \(i\in L\setminus J\) take an integral kernel vector \(u^{(i)}\) for \(B_L\) supported on \(J\cup\{i\}\), with positive \(i\)-th coordinate. These can be fixed for each basis and column by clearing denominators. If \(u^{(i)}_j\ne0\) for \(j\in J\), then replacing \(j\) by \(i\) still gives a basis. Hence \(x_i\le x_j\) by maximality. Translate \(k_L\) by
\[
                \sum_{i\in L\setminus J} t_i u^{(i)},\qquad
                0\le t_i\le \lfloor c_B\sqrt{x_i}\rfloor,
                  \quad t_i\in\mathbb Z.
\]
With \(c_B>0\) small enough, each coordinate \(j\) changes by at most \(\sqrt{x_j}/4\), including those outside \(J\). All counts remain at least \(x_j/2\) and within \(O_B(\sqrt{x_j})\) of their means. The shifts give distinct solutions, numbering at least a constant times \(\prod_{i\in L\setminus J}\sqrt{x_i}\), with empty product one. Each large-coordinate joint mass is at least a constant times \(\prod_{i\in L} x_i^{-1/2}\) by Stirling. Summing at this fixed witness proves (J). The proof uses only fixed rational linear algebra and inequalities with computable constants.

Consequently, whenever the large-coordinate log rates on a subinterval of a coarse progression vary by \(O_B(1)\), positive \(p_s\) there have bounded ratio \(K_B\). Indeed (D) with this improved log-rate bound gives constant variation in all the witness masses, and the maximum basis products in (J) are comparable.

### 3.3. The remaining center has comparable probabilities

Apply the localization in §2.2 on the entire positive coarse progression and concatenate its two retained sides at the peak. By construction the original \(h=\log f\) has range at most \(A+4\eta\) on this interval. Directly evaluate the first and last \(\lceil A+10\rceil\) entries, taking each only once. There are \(O_B(\log(n+2))\) such probes. If the remaining interval is empty or a singleton the claim is immediate. Otherwise write its original orders as \(a, a+q,\ldots,b\), with coarse progression step \(q\ge1\). The first difference \(h_a-h_{a-q}\) is at most one by concavity and the available number of previous entries. Indeed all those previous differences are at least this one and their sum is bounded by the log range. Likewise \(h_{b+q}-h_b\ge-1\).

By convexity of \(F\) and \(F=\log G-h\),
\[
\begin{aligned}
 F'(b)-F'(a)
   &\le \frac{F(b+q)-F(b)}q-\frac{F(a)-F(a-q)}q\\
   &\le \frac2q+\sum_{j=a-q+1}^{b+q-1}\frac Cj
     =O_B(1).                                                      \tag{K}
\end{aligned}
\]
The order-\(q\) secants of \(\log G\) are averages of unit increments, and every increase between an earlier and a later increment is bounded by the sum of the indicated positive curvature allowances. All intervening jets are positive, by the interval promise. For the last bound use (H) and \(n/\max_i\|v_i\|_1\le s\le n\) on real feasible orders. This also explains why excluding zero columns matters here. Integrating (I) now gives a constant bound on all log-rate changes across the center. Equation (J) gives \(\max p_s/\min p_s\le K_B\) there, with a computable constant independent of the rational weights.

### 3.4. Weighted interpolation at bounded ratio

Here is the required extension of [LogSum.md](LogSum.md). Its algorithm for a log-concave positive sequence \(f_i\) of length \(l\) gives a nonnegative piecewise linear reconstruction \(\widehat f_i\), zero on omitted indices, satisfying
\[
             \sum_{i=1}^l|\widehat f_i-f_i|
                   \le 256\tau\sum_{i=1}^l f_i                     \tag{L}
\]
using \(O(\log(2l)+\tau^{-1/2})\) probes of relative accuracy a fixed constant times \(\tau\), for \(0<\tau\le1/512\). Use the lower noisy samples of that proof as exact stored binary numbers in defining the reconstruction. No common grid rounding is needed for (L).

To check (L), use its clipping and interval construction verbatim. Let \(R=1+\tau\), let \(F_i\) denote that proof's clipped sequence, and write \(H=\sum F_i\) just in this paragraph. Clipping costs at most \((R^2-1)H\) in total absolute difference. The omitted points and the interpolant at exact retained endpoints together cost at most \(192\tau H\) also in **sum of absolute differences**. Specifically the proof's hinge kernel on \([x,y]\) has one sign at all the interior integers for each individual hinge \((z-i)_+\), since a convex hinge lies below its chord. The sum of its absolute chord errors is exactly \((i-x)(y-i)/2\). Thus the triangle inequality at each point followed by summation gives precisely the same bound as in LogSum §3 for the absolute-error sum. The gap estimates already bound omitted positive mass. Finally replacing the retained exact values by the lower noisy endpoint values can only decrease the nonnegative interpolant, by at most \(\tau\) times its exact total mass, which is at most \((1+192\tau)H\). These three terms give (L).

Apply (L) to the original profile on the remaining center with \(\tau\le\epsilon/(2^{14}K_B)\) within a factor two. Then
\[
 \left|\sum_i p_i\widehat f_i-\sum_i p_i f_i\right|
      \le 256 K_B\tau\sum_i p_i f_i\le (\epsilon/64)\sum_i p_i f_i .
\]
Compute the left sum with the same fine probability estimates as in §2.4. On each intersection of a retained linear segment and a fine arithmetic progression the sum of interpolated values equals the count times the average of its first and last values. Use nonnegative endpoint weights, keep shared endpoints only once and charge the \(\epsilon/40\) log error of the probability estimates to the resulting positive sum. There is no need to query the jet at a fine endpoint. The separately enumerated terms use the same positive probability estimates and accurate jet probes. The tail cost (E), the interpolation cost, the probability error and another \(\epsilon/16\) log budget for arithmetic and the derivative prefactor fit inside relative tolerance \(\epsilon\).

This proves (G). The proof applies to every output covered by the shifted jet promise. The advance is in oracle calls. The fixed-dimensional bit algorithm for the known part of the sum may still have large polynomial degrees.
