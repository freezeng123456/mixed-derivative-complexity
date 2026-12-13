# A threshold for adaptive queries in high-order differentiation

Private research note · 13 December 2026 · Internal mathematical review only

[Variable-accuracy extension](RandomAccuracy.md) · [An exact stress test at equality](toric/README.md)

## 1. Problem and theorem

Fix \(V=(v_1,\ldots,v_r)\in\mathbb Z_{\ge0}^{d\times r}\) with nonzero columns and fix \(w\in\mathbb Q_{>0}^r\). The inner polynomial is known. Write
\[
 P(z)=\sum_i w_i z^{v_i},\quad n=\|N\|_1,\quad
 D_N=\left.\partial^N g(c+P(z))\right|_{z=0},\quad G_j=g^{(j)}(c).
\]
Given the nonnegative multi-index \(N\) in binary, the objective is one raw derivative. Access to the outer function consists solely of its individual derivative values. On \(0,\ldots,n\) the positive values occupy a known integer interval, possibly empty. Other values vanish. For a fixed real \(C\ge0\), require at each interior triple
\[
                       G_{j-1}G_{j+1}\le(1+C/j)G_j^2 .                 \tag{1}
\]
All indices in the interval are available, even those making no contribution. No access to normalized samples, a symbolic formula for the outer function or evaluations of that function elsewhere is assumed. There is no supplied location of a maximum, normalization, or bound on the dynamic range. All finite data used below are realized by actual polynomials \(\sum_j G_j(t-c)^j/j!\).

One query requests one index. Queries and stopping may depend on earlier answers. The lower bounds allow **exact** answers and unlimited arithmetic. The upper bounds also work with a sufficiently small constant relative error at fixed target accuracy. The reply supplies only the value, with no additional information in the choice of representation. For bit complexity use a binary mantissa and signed binary exponent, ordinary binary numerator and denominator inputs, and charge the length and cost of a relative-\(\delta\) reply, assumed polynomial in input length and \(1/\delta\). The precision of a query concerns the individual outer value. The objective has its own relative tolerance.

For an order ceiling \(L\ge2\) take the worst case over all \(N\) with \(1\le n\le L\) and all admissible jets. Deterministic algorithms must attain relative error at most \(1/4\). Randomized algorithms must do so with probability at least \(2/3\) on **each** input. In the latter case the cost is the supremum over inputs of the expected number of queries on that input. A zero answer must be recognized exactly. The constructions below decide zero before randomized approximation.

If \(\mathbf1^\top\in\operatorname{row}V\), all representations of \(N\) use the same number of monomials. At most one jet is needed. Otherwise define
\[
 \boxed{\displaystyle
 C_*(V,w)=\inf_{\xi\in\mathbb R_{>0}^{d}}
   \left(\sum_i a_i\right)
   \min_{\substack{Vh=0\\\mathbf1^\top h=1}}
              \sum_i\frac{h_i^2}{a_i},\qquad a_i=w_i\xi^{v_i}.}       \tag{2}
\]
The minimum is over real \(h\). The number is finite and at least one. Constants in the theorem can depend on \(V,w,C\).

**Theorem.** In the nonconstant-order case the optimal worst-case query counts have the following orders.

| Curvature allowance | Deterministic | Randomized, worst-case expected |
|---|---:|---:|
| \(0\le C\le C_*(V,w)\) | \(\Theta(\log(2L))\) | \(\Theta(\log(2L))\) |
| \(C>C_*(V,w)\) | \(\Theta(\sqrt L)\) | \(\Theta(\sqrt{L/\log(2L)})\) |

At and below equality the method also gives a deterministic relative approximation scheme with bit cost polynomial in the input length and \(1/\epsilon\), \(0<\epsilon\le1/4\). That bit assertion allows **input** rational weights with \(V\) still fixed and the threshold evaluated at those weights. The table fixes the weights and the tolerance. The lower bounds hold on rays of orders, which is why the worst case is stated with an order ceiling. The randomized upper bound counts queries, not a polynomial-in-\(\log L\) total runtime above the threshold.

**Quadratic specialization.** For \(P(z)=az+bz^2\) with \(a,b>0\), \(h=(2,-1)\) is forced. The ratio \(u=a_2/a_1\) in (2) runs through all positive numbers. Thus
\[
               C_*=\min_{u>0}(1+u)(4+1/u)=9.
\]
The same table with threshold 9 holds in the worst case over the two multivariate quadratic classes in §6. A higher-degree example is \(P(z)=z+2z^2+z^3\). Normalize the three tilted weights to probabilities. The degree then has law \(X=1+\operatorname{Binomial}(2,p)\), \(p=\xi/(1+\xi)\). Least squares in (2) gives \(1+(\mathbb E X)^2/\operatorname{Var}X\). Its minimum is 7 at \(p=1/4\). The uniform guarantee over all positive choices on those three monomials reaches 4.

## 2. Reduction, real orders and integer obstructions

The coefficient identity is
\[
               Z=D_N/N!=\sum_{Vk=N,\ k\ge0\ {\rm integral}}
                          G_s\prod_i w_i^{k_i}/k_i!,\qquad
               s=\mathbf1^\top k,\quad N!=\prod_j N_j!.
                                                                    \tag{3}
\]
It follows by Taylor expansion and the multinomial formula. All estimates are positive sums with this known prefactor. A parameter derivative of multi-index \(\beta\) in the listed weights replaces \(N\) by \(N-V\beta\) and \(G_s\) by \(G_{s+|\beta|}\) in the sum, **retaining \(N!\)**. Negative residual orders give zero. Differentiating in \(c\) only shifts the jet. For these outputs assume the same promises through every required shifted index. Condition (1) is preserved for \(C\ge0\). The table concerns one scalar output.

Here and below the detailed auxiliary proofs are linked at the points of use. Let \(B\) append the total row to \(V\), and let \(b(s)=(N,s)\). For feasible **real** \(s\) minimize
\[
             F(s)=\min_{x\ge0,\ Bx=b(s)}
                     \sum_i x_i(\log(x_i/w_i)-1).
\]
Treat integral endpoints separately. In the open interval use the active columns \(I\) on which some real solution of \(Vx=N\) is positive. They have a simultaneous positive solution at every interior order by convex mixing. Even a column that vanishes on every integer solution must be kept if active over the reals. At the unique minimum \(x_i=w_i\exp(v_i^\top y+t)\) on \(I\). Differentiating the balance equations on independent rows gives
\[
                 F''(s)=\min_{V_I u=0,\ \mathbf1^\top u=1}
                              \sum_{i\in I}u_i^2/x_i
                         \ \ge\ C_*(V,w)/s.                       \tag{4}
\]
For a proper face use a linear functional zero on \(I\) and strictly positive on the inactive columns. Send the full log tilt to minus infinity in that direction and extend the trial \(u\) by zero. The common scalar \(e^t\) cancels. This proves the inequality also on the face. See [the profile calculation](Toric.md).

With independent Poisson variables of means \(x_i(s)\), the contribution at integer \(s\) is exactly \(f_s p_s\), where
\[
             f_s=G_se^{-F(s)},\qquad p_s=\Pr(BX=b(s)).
\]
At \(C\le C_*\), \(f_s\) is log concave by (1) and (4), since the triangular average of \(1/s\) is at least its central value. This remains true on any arithmetic progression. **The probability \(p_s\) may vanish or be arbitrarily small.** The proof does not presume log concavity of the actual contributions.

The [integer translation lemma and bit algorithm](Toric.md) provide three facts without any jet queries.

1. Feasibility is decidable exactly. For any feasible integer \(k\), write \(k-x\) as a nonnegative sum of fixed integral rays of the kernel in its orthant. Subtract the floor of each coefficient times its ray. The remaining integer point lies between \(x\) and \(k\), within fixed distance of \(x\). The real minimizer is algebraic by its fixed-degree kernel binomials. At integer \(s\), its positive coordinates have polynomial logarithmic height. With fixed \(V,w\), they are at least \((n+2)^{-O_{V,w}(1)}\). Indeed fixed-degree elimination uses boundedly many coefficient operations on polynomials of bounded size once \(V,w\) are fixed. The integer coefficients start at height \((n+2)^{O(1)}\) and keep that bound, so the logarithmic height is \(O(\log(n+2))\). Thus every positive \(p_s\) is at least \((n+2)^{-O_{V,w}(1)}\) by the mass of the rounded point.
2. For any internal tolerance \(\delta\), the feasible set splits into polynomially many arithmetic progressions of bounded steps. Here the polynomial is in the input bit length and \(1/\delta\), hence only polylogarithmic in \(n\) for fixed data and tolerance. On each progression \(p_s\) has one computable relative-\(\delta\) representative. To see the mechanism, bin the algebraic means multiplicatively. Separate small and large coordinates at a polynomial cutoff. If the large columns do not span the total direction, the bin has only boundedly many orders. Otherwise split by that direction's period in the large column lattice. Translate large counts by an integer vector within bounded distance of their change of mean. Poisson tail bounds relative to the rounded witness and Stirling compare the two probabilities in both directions. In particular a nonempty fiber propagates to the whole progression. Recompute the lattice at each change of large columns.
3. A representative can be evaluated by counting lattice points in bounded dimension in boxes of nearly constant Poisson mass. No oracle for a tiny probability is assumed. The finite-precision argument uses relative masses, scaled outputs and ordinary integer feasibility. The [fresh equality check](EqualityRef.md) gives an example with a missing order and a change of lattice period from three to one. The [independent arithmetic check](ToricCrit.md) supplies alternative elementary constructions.

These facts give the bit scheme at equality by positive [log-concave summation](LogSum.md). For the sharper fixed-accuracy query count one must avoid searching for a mode on every fine progression. The following observation achieves this.

For fixed \(V\), integer feasibility in \(s\) is a union of **boundedly many** progressions with bounded steps. Eliminate the count coordinates successively in \(Bk=b(s),\ 0\le k_i\le n\). At each elimination split the remaining variables, including \(s\), into residue classes modulo the least common multiple of nonzero coefficient magnitudes of the eliminated variable. Substitute each current congruence \(k_i=r_i+M_i t_i\) before eliminating its replacement variable. Rounded lower and upper bounds become affine on each class. Enforce every lower bound against every upper bound. All left-hand coefficient matrices and moduli come from fixed finite lists since \(V\) and the number of eliminations are fixed. Refine the final intervals with a common modulus to eliminate overlaps.

On each such coarse progression localize the log-concave \(f_s\) from noisy probes by recorded tercile search and bisection. The polynomial lower bound on positive \(p_s\) permits discarding a tail with \(f_s\) below its maximum by a factor \((n+2)^{-O_{V,w}(1)}\). On the rest the log oscillation is \(O_{V,w}(\log(2n))\). Approximate \(\log f_s\) by secants to small constant absolute error. Split a monotone side into dyadic intervals measured from the low end. For a block of width \(l\) and slope variation \(v\), midpoint refinement to constant error costs \(O(1+\sqrt{lv})\) probes. At depth \(j\) the number of failures is \(O(\min(2^j,lv/2^j))\) by summing disjoint slope changes. On the side \(\sum lv\) is at most a constant times the log oscillation, by telescoping. Cauchy–Schwarz gives \(O(\log(2n))\) probes. Integrate each exponential secant against the fine representative weights by geometric sums, without further outer queries. The [noisy proof, §§2.2–2.4](ToricRef.md) handles the approximate mode, endpoint conventions and near-unit ratios.

## 3. Upper bounds above the threshold

On every fine progression of §2, indexed by consecutive integers \(i\), let \(y_i=\log_2 f_s\). The step is bounded, \(s\ge n/\max_i\|v_i\|_1\), and \(F\) is convex. Hence for fixed \(\kappa\ge1\)
\[
                        \Delta^2 y_i\le\kappa/n.                    \tag{5}
\]
This holds across missing intermediate integer fibers because the real profile and the jet are defined there. Use a sufficiently accurate constant relative representative for each \(p_s\). The [deterministic weak-curvature rule](WeakSum.md) on progressions of lengths \(l\) costs \(O(\log(2l)+1+l/\sqrt n)\) at fixed accuracy. Since their lengths add to at most \(n+1\), the total is \(O(\sqrt n)\).

For the randomized rule put \(T=\lfloor(\log_2 n)/32\rfloor\) and take the largest dyadic integer \(W\) with \(\kappa W^2/n\le T\), for large \(n\). Cover a progression by aligned cells of width \(W\), decompose the remainder dyadically, and handle the last index separately. At any sampled point take \(f_i\le U_i\le2f_i\), and let \(p_s\le P\le2p_s\) throughout the progression. For a cell \([x,x+d)\), try these two tests in order. A neighbor exists whenever its grid endpoints are in range, meaning \(x-d\ge0\) on the left or \(x+2d\le l-1\) on the right. It may lie within a coarser leaf.

* If the preceding cell exists and \(U_x\le 2^T U_{x-d}\), use the constant envelope \(2^{2T+1}P U_x\).
* If the following cell exists with its far endpoint and \(U_{x+d}\le2^T U_{x+2d}\), use \(2^{2T+1}P U_{x+d}\).

Bisect when neither applies. At unit width use \(P U_x\). Under the first test, subtract \(\kappa i^2/(2n)\) from \(y_i\) and use concavity. Secant extrapolation gives \(y_{x+t}\le y_x+2T+1\) on the cell, while interpolation gives \(y_{x-t}\ge y_x-2T-1\) on its neighbor. Reversal proves the other test. Thus the envelope dominates the terms and each accepted cell's envelope mass is at most \(2^{4T+4}\) times the actual mass of its neighbor. Each index receives at most two such charges per level.

The cost of finding that envelope is controlled by the same curvature. At width \(d\) write \(A_j=y_{jd}-y_{(j-1)d}\). An interior bisection at \(x=jd\) requires \(A_j>T-1\) and \(A_{j+2}<-(T-1)\). Since \(A_{j+1}-A_j\le\kappa d^2/n\), two such bisections of the same index parity require at least \(2(T-1)n/(\kappa d^2)\) grid steps of recovery. At length \(l\) there are \(O(1+l\kappa d/(nT))\) bisections per level. With \(J=\operatorname{polylog}(n)\) progressions, total construction cost is
\[
                 O(J\log n+n/W+\kappa W/T)
                             =O(\sqrt{n/\log n}).
\]
The envelope mass divided by \(Z\) is at most \(R=O(n^{1/8}\log n)\). Sample independently in proportion to the envelope **after** building it. Each ratio of term to envelope is in \([0,1]\) with mean at least \(1/R\) and variance at most its mean. Chebyshev gives relative error \(1/8\) with probability at least \(3/4\) using \(256R\) samples. This is lower order. [The sampling proof](PeakUpper.md) gives finite dyadic rounding, classification of incomplete cells and an explicit budget for error in replies and random draws.

## 4. Lower bound with one hidden peak

Fix \(C>C_*\). Choose a positive rational tilt in (2) with strict slack, write \(a_i=w_i\xi^{v_i}\), take \(N=mVa\) along denominator multiples, and \(s_0=m\sum a_i\). Choose an integral \(z\in\ker V\) with \(d=\mathbf1^\top z>0\). On a small fixed interval about \(s_0/m\) the optimizer for the tilted weights is smooth and strictly positive. At \(s_0\) its curvature satisfies \(s_0F''(s_0)={\cal R}(a)<C\). By continuity and scaling, a baseline proportional to \(e^{F(s)}\) for the tilted weights has second log difference below \(\log(1+C/s)\) by at least \(2\sigma/m\) on a band of length \(\Theta(m)\). Outside the band extend by a sufficiently steep geometric taper. The tilt changes the target sum only by the known factor \(\xi^N\).

The [fixed-weight baseline proof](CircuitCrit.md) bounds its total by \(O(m)m^{-\operatorname{rank}(B)/2}\) in tilted units, while every central progression site \(s_0+dt\) contributes at least a constant times \(m^{-\operatorname{rank}(B)/2}\). For the upper bound condition on nonbasis Poisson counts. For the lower bound vary an integer basis of the kernel over ranges of size \(c\sqrt m\) about a rounded central solution. Counts stay positive and within \(O(\sqrt m)\) of their means. The baseline can be rounded to positive dyadics with log error \(m^{-3}\), leaving strict slack.

Set \(h=4\lceil\log_2m\rceil\). Before the algorithm draws its coins choose one of \(M=\Theta(\sqrt{m/\log m})\) disjoint blocks uniformly and an independent fair height \(H\in\{h,2h\}\). Inside the chosen block centered at \(s_0+dt_0\), multiply the baseline by
\[
                 2^{H(1-u^2)_+^2},\qquad
                 u=((s-s_0)/d-t_0)/W_0,\quad
                 W_0=\left\lceil\sqrt{16hm/(\sigma d^2)}\right\rceil .
\]
This is a function of the actual queried order, including infeasible residues. The log multiplier has continuous first derivative and second derivative at most \(\sigma/m\). Set it exactly to one outside the block and exactly to \(2^H\) at the center. Dyadic rounding within log error \(m^{-3}\) preserves (1). The high-peak center alone exceeds \(5/3\) times the full low-peak sum for large \(m\). Their relative-\(1/4\) intervals are disjoint. One private integer of \(O(\log m)\) bits selects the input.

Fix the random tape and run the valid baseline. If it probes \(t\) distinct candidate blocks, the two height transcripts with the same center coincide unless the center was among those \(t\). This induction includes adaptive choices, requested precision and stopping. Thus for worst-case expected cost \(B_0\)
\[
 d_{\rm TV}(\mathcal L(\mathrm{transcript}\mid h),
              \mathcal L(\mathrm{transcript}\mid 2h))\le B_0/M,\qquad
 \Pr(\mathrm{success})\le\tfrac12+B_0/(2M).
\]
In particular \(B_0\ge M/3\). The [coupling proof](PeakProb.md) also gives \((M+1)/6\) when budgeting only the preselected distribution of peaked inputs. This argument is valid for exact replies. Changing every missed block after seeing the random tape would not prove it.

For deterministic queries one may instead use \(\Theta(\sqrt n)\) blocks of width \(\Theta(\sqrt n)\) with a sufficiently large constant peak multiplier. Activating all missed blocks changes a constant fraction of the sum. The [multiple-block proof](CircuitCrit.md) gives \(\Omega(\sqrt n)\) at this tolerance. It permits a hidden table.

## 5. A logarithmic lower bound even under log concavity

Again choose integral \(z\in\ker V\) with \(d=\mathbf1^\top z>0\), now take \(a_i=1+|z_i|,\ N=mVa\). The orders \(s_0+dt,\ 0\le t\le m\) are feasible. Put \(K=\lfloor\log_4(m/2)\rfloor\). On a root interval of length \(2d4^K\) beginning at \(s_0\), use independent fair bits to follow one of two disjoint child intervals in relative positions \([1/8,3/8]\) or \([5/8,7/8]\). Give equal log-base-two jet heights to the current endpoints. At depth \(j\) raise the child endpoints by \(5^{K-j}n^2\) times one eighth of the parent length. Interpolate the exposed gaps linearly. Extend outside the root with inward slopes of magnitude \(5^K n^2\). A final fair bit either keeps the leaf flat or raises its midpoint by \(dn^2\).

The slopes are nonincreasing, including joins. Every leaf midpoint is feasible. The boost dominates the \(O(n\log n)\) possible log variation of the known weights and factorials. The two flag choices therefore have disjoint accuracy intervals. Given a query, expose the as yet unknown path only until it exits a chosen child or reaches the leaf. Since the children are disjoint, this costs at most two new bits in conditional expectation. An algorithm that enters the leaf with probability \(p\) has expected cost at least \(Kp/2\), by summing the nonnegative exposures over the random stopping time. Pairing the two flags gives success at most \(1/2+p/2\). Thus at least \(K/6\) expected queries are needed. [Full argument and exact representation](TreeCrit.md).

## 6. Growing quadratic inputs and scope

Take ordinary binary rational inputs, and for the scalar output drop coordinates of order zero before checking the hypotheses. For positive linear coefficients \(a_i\) and a symmetric entrywise nonnegative quadratic matrix \(Q\) in \(P(z)=a^\top z+z^\top Qz/2\), put \(W_{ij}=Q_{ij}/(a_i a_j)\). The second assertion of §1 is a **worst case over classes**, allowing the dimension to grow. Fix constants \(\beta,\kappa\ge1\). Require either \(WN=\lambda\mathbf1\) with \(\lambda>0,\ \max W_{ij}\le\beta\lambda/n\), or \(0<u\le W_{ij}\le\kappa u\) including the diagonal. This is separate from claiming the threshold 9 for each sparse support.

With \(k\) pairs the varying part of the sum is \(m_k G_{n-k}\), where \(m_k\) is a weighted matching count. The [quadratic reduction](Composition.md) supplies the point estimates and detects zeros under the stated promises. The [variance and curvature proof](Curvature.md) gives in the bulk
\[
 \Delta^2\log(m_k G_{n-k})
 \le -\frac{9-C}{n-k}
      -\frac{(n-4k)^2}{k(n-2k)(n-k)}+O(n^{-2}).
\]
Newton's inequalities control the ends. At \(C\le9\) the [compensated summation proof](SharpComposition.md) gives \(O(\log n)\) queries at fixed accuracy and a relative bit scheme for variable accuracy. Above nine, Newton alone gives (5) in the index \(k\) on a single interval, with \(p_s=1\). The deterministic and randomized rules of §3 apply. The scalar \(V=(1,2)\) belongs to both classes and supplies the lower bounds. The growing-dimension bit claim uses the separate [binary matching theorem](BinaryGraph.md) and, for comparable weights, [scaling](ScaleCrit.md). The query bound alone permits exact enumeration of the known matching coefficients. The proof for fixed \(V\) does not depend on that theorem.

**Precedents.** [Holzmüller and Bach, Theorem 8 and Proposition 9](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=11) yield the same logarithmic saving for continuous univariate log-partition approximation with two-sided smoothness. [Braun, Guzmán and Pokutta](https://arxiv.org/pdf/1407.5144#page=6) use related nested-interval and first-mismatch arguments in optimization. The [comparison](RandomPrior.md) distinguishes these results from the one-sided lattice inequalities, attainable orders, prescribed polynomial and success model used here.

**Review status.** [Assembled statement](JointReview.md) · [Randomized proof](BoundsRef.md) · [Equality audit](EqualityRef.md). All reviews here were internal AI checks. No external referee has evaluated these claims. The [matching literature](SharpPrior.md) and [sparse-jet precedents](JetPrior.md) separate known identities and estimates from the proposed complexity statements. These are access-model bounds. A symbolic outer formula can expose information hidden by a point oracle. Neither speed on present hardware nor numerical stability of an arbitrary fixed-precision implementation follows from the query table.
