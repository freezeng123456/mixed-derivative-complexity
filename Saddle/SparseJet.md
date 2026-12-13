# Sparse compositions with an unknown outer jet

Private proposed argument, 13 December 2026. The proof uses the fixed-dimensional algorithms in [WeightConvex](../Fiber/WeightConvex.md). The point oracle is assumed to satisfy the promise. There is no efficient verification claim and no runtime claim for ordinary floating point.

## Statement

Let \(V\) have \(r\) columns \(v_i\in\mathbb Z_{\ge0}^m\), and let \(\dim\ker V\le d\) for fixed \(d\). Both \(r,m\) may grow. Take binary \(V,N\), positive rational \(w_i\), a nonnegative binary shift \(q\), and
\[
 Z=\sum_{k\in\mathbb Z_{\ge0}^r,\ Vk=N}
      G_{s+q}\prod_i\frac{w_i^{k_i}}{k_i!},\qquad s=\mathbf1^\top k.
\]
A binary cap \(U\ge1\) on contributing \(s\) is available. For nonzero columns take \(U=\max(1,|N|_1)\). In the presence of zero columns a bounded support suffices. On \(q,\ldots,q+U\) the positive \(G_j\) form a known interval, with other entries zero. For a nonnegative \(C\), on consecutive positive triples assume
\[
 G_{j-1}G_{j+1}\le (1+C/j)G_j^2,\qquad
 \rho=\min_y\max_i |1-v_i^\top y|,\qquad C\rho^2\le1.              \tag{1}
\]
The oracle gives relative approximations at requested orders, with binary mantissas and signed binary exponents, in deterministic time polynomial in input length and reciprocal tolerance. One-sided answers are sufficient. Empty inputs with no columns are direct.

Then \(Z\) admits a deterministic relative FPTAS, with exact zero detection and binary mantissa and exponent output. For \(\rho>0\) we may always use \(C=\rho^{-2}\), computed by rational linear programming. Only its bit size enters. For \(\rho=0\) the order \(s=y^\top N\) is fixed and the factorial-sum algorithm and a single jet query suffice whenever the lattice is nonempty. If all column degrees lie in \([a,b]\) with \(0\le a<b\), taking \(y=2\mathbf1/(a+b)\) gives the sufficient condition \(C\le((a+b)/(b-a))^2\).

For \(P(x)=\sum_i w_i x^{v_i}\) with nonzero columns, \(N!Z\) is the requested mixed derivative at zero of \(g^{(q)}(c+P(x))\), with \(G_j=g^{(j)}(c)\). Keeping the original prefactor \(N!\), applying \(\partial_w^\beta\) to the sum replaces \((N,q)\) by \((N-V\beta,q+|\beta|)\). A negative residual coordinate gives zero. Make this substitution before dropping zero weights. Thus the same bound covers all first coefficient gradients by polynomially many calls. The proof concerns point access, without assuming an efficient closed formula for \(g\).

## 1. Splitting the curvature

Remove the possible \(s=0\) summand directly. Its count vector must be zero. Intersect the remaining polytope with \(1\le s\le U\) and the translated jet interval. Write \(g_0(t)=t\log t-t\) with \(g_0(0)=0\), and set
\[
 F_0(k)=\sum_i(g_0(k_i)-k_i\log w_i)-C g_0(s),\qquad
 \psi(j)=C g_0(j)-\log G_{q+j}.
\]
Extend \(\psi\) by linear interpolation between integer orders. Both \(F_0\) and \(\psi\) are convex on their respective domains. Indeed for any \(u\in\ker V\) supported on positive counts,
\[
 (\mathbf1^\top u)^2
 =\left(\sum_i (1-y^\top v_i)u_i\right)^2
 \le\rho^2s\sum_{k_i>0}u_i^2/k_i .
\]
This proves nonnegative second derivatives along every open segment in a face, and continuity handles the endpoints. Also
\[
 \Delta^2g_0(j)=\int_{-1}^1\frac{1-|t|}{j+t}\,dt\ge1/j,\qquad
 \Delta^2\log G_{q+j}\le C/(q+j).
\]
Here \(j\ge1\), and the possible endpoint singularity is integrable. Thus \(F=F_0+\psi(s)\) is convex even at equality in (1). At every retained lattice point with summand \(W\),
\[
                 |-\log W-F|\le E=r(2+\lceil\log_2(U+1)\rceil)         \tag{2}
\]
by integral comparison of log factorials. A large \(C\) introduces no error in (2).

Use polynomial-time integer normal forms with transformations to substitute all solutions \(k=k_0+Tz\), \(z\in\mathbb Z^{d'}\), \(d'\le d\), detecting inconsistency. Partition positive \(k_i,s\) into dyadic bands \([A,2A-1]\), and permit separate zero cells for counts. The polynomially many cuts give polynomially many cells in fixed dimension by the half-integer arrangement argument of [Nullity](../Fiber/Nullity.md). Each lattice point belongs to exactly one cell. At the start of each node test integer feasibility and pass to lattice coordinates on the affine hull. Reject empty nodes and evaluate zero-dimensional ones directly. Write \(P\) for the current real polytope of dimension \(n\le d\).

On \(P\) a rational polynomial \(p_0\) with \(|p_0-F_0|\le1/64\) is computable in polynomial time. Approximate \(\log t\) on each real dyadic band by the series around \(2A\) in \(1-t/(2A)\), with enough extra bits for \(r,U,C\). The geometric remainder after degree \(D\) is at most \(2^{-D}\) before multiplication. The same range reduction handles rational weights. Polynomial degrees, expanded term counts and coefficient bit sizes are polynomial at fixed dimension.

## 2. Computing a real level slab with coarse jets

Let \(m_*=\min_P F\), \(K_h=\{x\in P:F(x)\le m_*+h\}\). For a rational \(t\in s(P)\) write
\[
                  \phi(t)=\min_{x\in P,\ s(x)=t}F_0(x)+\psi(t).
\]
This is convex. A value to absolute error \(\delta=1/16\) follows by minimizing \(p_0\) on the section to \(1/64\) by bisection and fixed-variable real feasibility, then adding \(\psi(t)\) to \(1/64\). The latter takes at most two integer jet calls. For instance a one-sided reply \(Y\le G\le(1+\tau)Y\) costs at most \(\tau\) absolute log error. Use half the desired error for this and the rest for arithmetic. A two-sided relative reply can first be divided by \(1+\tau\) and \(\tau\) reduced by a constant factor.

There are computable bounds \(R\ge 2+\sup_P|F|\), \(L\ge1\) on the absolute slopes of \(\phi\), each with polynomial bit length. Here is a construction to avoid an assumed magnitude or conditioning bound on the oracle.

* Evaluate \(\psi\) at the endpoints and midpoint of its integer support interval after the shift and truncation, allowing rational interpolation there. If their absolute values are at most \(B\ge1\) including errors, then \(-3B\le\psi\le B\) everywhere by convexity, pairing a point with its reflection. Integer knots imply slopes bounded by \(4B\). A singleton is constant. Bounds on \(F_0\) and its derivatives on each positive cell follow directly from the formula, since every positive argument is between one and \(U\). Use these and \(B\) to obtain \(R\) and a Lipschitz constant \(L_0\) for \(F\) in the original counts.
* If \(s(P)\) is nonconstant, enumerate vertices in current coordinates and let \(g>0\) be the least positive difference of vertex \(s\)-values. To increase \(s\) by \(u\) at a point, express it as a vertex mixture and transfer mass to a maximizing vertex from vertices with smaller \(s\). Each unit moved gains at least \(g\), so at most \(u/g\) mass need move. Decreases use a minimizing vertex. Apply this to minimizing witnesses in each direction. Thus \(L=1+L_0\,\mathrm{diam}(P)/g\) suffices, using an upper bound on diameter in the original counts. Binary lengths stay polynomial by rational vertex enumeration.

Compute a rational \(c\) with \(m_*\le c\le m_*+1/4\) and a sampled \(t_*\) with \(\phi(t_*)\le c\). Trisect \(s(P)\) using noisy values and keep every sample. Discard the outer third at the larger estimate. If a true minimizer is first lost, the sample adjacent to the discarded third has true value at most \(m_*+2\delta\) by monotonicity of secant slopes. Otherwise trisection down to width \(\delta/L\) and sampling an endpoint suffices. Take the best estimated value plus \(\delta\) as \(c\). The same choice works for a singleton.

For integer \(h\ge16\) obtain a rational interval \([\alpha,\beta]\) containing \(s(K_h)\), with
\[
             \phi(\alpha),\phi(\beta)\le m_*+h+3.                   \tag{3}
\]
On each side start from the pass \(t_*\), using the test \(\widehat\phi\le c+h+1\). If the extreme endpoint passes, take it. Otherwise bisect to a pass and an exterior failure at distance at most \(1/L\), and take the **failure**. A failure has true value \(>m_*+h\), excluding all farther points by convexity. Its distance from the pass proves (3). This uses polynomially many constant-precision queries even if the range of possible log values is exponential. No feasible integer projections are required between the endpoints.

## 3. The chord bound and a lattice-width test

Let \(\ell\) be the true chord of \(\psi\) on this interval, constant on a singleton. The crucial bound is
\[
                    0\le\ell(t)-\psi(t)\le h+3.                    \tag{4}
\]
Choose minimizing witnesses at the two endpoints in (3) and mix them to order \(t\). The Jensen gap of \(F\) on this segment is at most \(h+3\) since its value is at least \(m_*\). The gap of \(F_0\) is nonnegative, leaving (4). In particular, an arbitrarily steep affine part of the jet has no effect.

On the clipped polytope \(P'=P\cap\{\alpha\le s\le\beta\}\) form \(p=p_0+\widehat\ell(s)\) using \(1/64\)-accurate endpoint values. Then
\[
 F-1/8\le p\le F+h+4,\qquad
 K_h\subset\Omega_h=\{x\in P':p(x)\le c+3h\}\subset K_{4h}.
\]
In polynomial time in the data and \(\log(2+h)\) we can construct a rational full-dimensional simplex \(S_h=v+T_h\Delta_n\) such that
\[
        K_h\subset v+T_h[-4,4]^n,\qquad S_h\subset K_{4h}.           \tag{5}
\]
For clarity, contract \(P\) about an \(F\)-minimizer by \(1/(4R)\). The result lies in \(K_h\). Thus a nonzero vertex simplex determinant of \(P\), divided by \((4R)^n\), bounds the maximal absolute simplex determinant for vertices in \(\Omega_h\) from below. Use fixed-variable real feasibility to find a dyadic lower bound \(D\) within a factor two of this maximum, and bisect boxes for a tuple attaining at least \(D\). Round each point within its box and the linear \(P'\) to a rational, changing its \(p\)-value by at most 1 and its determinant by at most \(D/4\), including replacements by any one point of \(P\). Polynomial-bit derivative bounds on a bounding box of \(P\) suffice. The rounded vertices have \(F\le m_*+4h\), hence so does their hull. For a point of \(K_h\) the absolute barycentric coordinates are at most \((2D+D/4)/(D-D/4)=3\) by determinant replacement. This proves (5) without requiring \(\Omega_h\) itself to be convex.

Fix \(0<\epsilon\le1/4\), \(M=(U+1)^r\), and
\[
 H=16\big(E+\lceil\log_2 M\rceil+\lceil\log_2(1/\epsilon)\rceil+d+10\big).
\]
Test integer feasibility of \(S_h\) at \(h=H,4H,16H,\ldots\) until success or the first scale with \(h\ge2R\), inclusive. A success gives a lattice witness of weight at least \(\exp(-m_*-4h-E)\). By (2), all points outside \(K_{8h}\) together have weight at most \(M\exp(-4h+2E)\) times this witness, below \(\epsilon/(64(d+1))\).

Use the lattice-free simplex step of [WeightConvex](../Fiber/WeightConvex.md) whenever \(S_t\) fails. In current lattice coordinates, LLL on \(T_t^{-1}\mathbb Z^n\) gives a nonzero integer covector \(z\) with \(\|T_t^\top z\|=O_d(1)\). Indeed reverse nearest-plane rounding to the preimage of the simplex would succeed if every Gram–Schmidt length were at most \(1/(n\sqrt n)\), since the standard simplex contains a ball of radius \(1/(2n)\). LLL then bounds the last length below by \(2^{-(n-1)/2}/(n\sqrt n)\). The last orthogonal vector divided by its squared length is a dual vector of bounded norm. By (5) an explicit rational interval \(I\) of bounded length contains \(z\cdot K_t\).

* If every test fails, \(K_t=P\) at the last scale. Recurse on the integer levels in \(I\).
* On first success \(h>H\), use \(t=h/4\). Contraction about an \(F\)-minimizer by \(1/32\) sends \(K_{8h}\) into \(K_t\), hence \(z\cdot K_{8h}\subset32I-31I\). Recurse on all integer levels in this interval, intersecting the original \(P\) with the level equations. The omitted mass satisfies the witness bound.
* On success at \(H\), retain the full slab from (3) applied to \(8H\). It contains \(K_{8H}\). No nonlinear cuts are imposed on the lattice sum.

Each descent has boundedly many disjoint children and drops the affine dimension. Recompute all data there. Bit growth stays polynomial at bounded depth. At a given depth the losses sum to at most the specified fraction of the original total by disjointness.

## 4. Fine jet calls only on the terminal slab

Let \([\alpha,\beta]\) be the retained slab, \(D_*=8H+3\). By (4),
\[
          J(t)=\ell(t)-\psi(t)\quad\text{is concave},\qquad 0\le J\le D_*.
\]
Use \(\eta=\epsilon/1024\). Split at the midpoint, and on each half split the distance from the outer endpoint into intervals \([a,2a]\) obtained by repeatedly halving. Stop when the residual outer piece has length at most one. Such pieces need only direct evaluations at their at most two integer orders. Every other shell has width \(a\) and distance at least \(a\) from both endpoints, so the absolute secant slopes of \(J\) there are bounded by \(D_*/a\).

On a shell test the chord gap at the midpoint of the current interval, evaluating \(\psi\) at each of the three points to absolute error \(\eta\). Split if the estimated gap exceeds \(4\eta\). Otherwise the true midpoint gap is at most \(6\eta\). The gap is concave and zero at the two endpoints, so its maximum is at most twice the midpoint value. The chord of the approximate endpoint values therefore approximates \(\psi\) to \(13\eta\) everywhere. At width at most one use direct integer evaluations instead. Assign shared endpoints consistently and convert each interval to closed integer-order bounds. This gives disjoint slabs with rational affine approximations \(\widetilde\psi\) of the required accuracy.

At depth \(j\), each tested interval has length \(a2^{-j}\). Its true midpoint gap for \(\psi\) equals the midpoint excess of \(J\) over its chord, or \(a2^{-j}/4\) times the drop between the first and second half secant slopes of \(J\). These drops sum to at most \(2D_*/a\) over disjoint intervals. A split requires true gap \(>2\eta\), so the number split is at most
\[
                     \min\{2^j,D_*2^{-j}/(4\eta)\}.
\]
Summing gives \(O(1+\sqrt{H/\epsilon})\) tests per shell. Rational midpoint evaluations still need at most two integer jet queries.

The available polynomial summation theorem now applies on every resulting polytope. The negative log to use is
\[
        \sum_i\big(\log(k_i!)-k_i\log w_i\big)
             -C g_0(s)+\widetilde\psi(s).                         \tag{6}
\]
The affine-factorial construction of [WeightConvex](../Fiber/WeightConvex.md) gives an explicit rational polynomial approximating (6) to \(\eta\) at lattice points. The term \(C g_0(s)\) uses the uniform real approximation from §1 with increased precision. On the real polytope the polynomial differs by a polynomially bounded amount from the convex function \(F_0+\widetilde\psi(s)\). To recall why, summing the truncated log series over integer bands gives a polynomial for each \(\log(k_i!)\). Its difference from the polynomial for \(g_0(k_i)\) is \(O(1+\log U)\) at integer arguments. On a band of length at least \(8D^2\), where \(D\) bounds the degrees, Markov's derivative inequality and rounding to a nearest integer bound its real supremum by twice the integer bound. Shorter bands are refined into singleton arguments before applying the theorem. The number of refinements remains polynomial by the same arrangement argument. Thus the real convex approximation hypothesis holds without needing convexity of the approximating polynomial.

Compute each positive polynomial-exponential sum to relative tolerance \(\epsilon/32\). The combined log-model error is at most \(14\eta\), hence the relative model error is at most \(28\eta\). Restore binary scales and sum the polynomially many positive results with relative rounding error below \(\epsilon/32\) as in the terminal step of WeightConvex. These errors and the total depth loss below \(\epsilon/64\) fit within \(\epsilon\). Exact zero follows by the original linear integer feasibility test. In particular, there is no comparison of two jets to an exponentially small relative tolerance to decide feasibility.

## 5. Query and transfer bounds

Besides direct evaluations in the singleton and constant-order cases, only the tests and final approximations in §4 require jet tolerance \(\Theta(\epsilon)\). Each initial dyadic cell has \(O_d(1)\) nodes and hence at most
\[
              O_d\big(\log(U+2)\sqrt{H/\epsilon}\big)                \tag{7}
\]
such calls. A constant precision suffices for the initial range bounds and every level-slab test. A node uses \(O((1+\log R)(1+\log(2+UL)))\) coarse calls by §2 and the geometric scale search. The per-cell bound uses the maximum \(R,L\) encountered. Their bit lengths are polynomial in the input and \(\log(1/\epsilon)\), assuming polynomial answer lengths at constant precision. The number of initial cells is \(O_d((1+r\log(U+2))^d)\) by the arrangement bound. Cache fine calls at integer orders across cells, giving also a cap of \(U+1\) fine queries. Bit costs of arithmetic, polynomial summation and the jet oracle need not be proportional to the query count. When the order range is large and \(\epsilon\) tiny, direct caching can be used without allocating an array of length \(U+1\).

**Bounded smooth corrections.** The argument permits an explicit rational polynomial added to the terminal negative log, of polynomial degree, coefficient bit size and absolute bound on the real cell. Increase \(E\) by this bound for the witness calculation and add it to the permitted continuous convex approximation error at the end. More generally an explicit smooth polynomial within a known polynomial additive bound \(B_0\) of a convex function can be used directly in (6). For the geometry of §§2–3 one needs a convex reference that can be evaluated or sandwiched at coarse scale. The bounded-correction case just described has that reference explicitly. An abstract version without access to the convex reference is given below.

**Above the threshold.** For \(\rho>0\), put \(C_0=\min(C,\rho^{-2})\) and \(\Delta=C-C_0>0\). On each dyadic order band \(D\le s<2D\) split into consecutive integer intervals with left endpoint \(u\) and diameter at most \(\sqrt{D/\Delta}\), allowing singleton intervals. Take \(C_0\) in place of \(C\) in \(F_0\). On the current interval define
\[
 \psi(j)=C_0g_0(j)-\log G_{q+j}+Q(j),\qquad
 Q(t)=\frac{\Delta}{2D}(t-u)^2 .
\]
Then \(\Delta^2\psi(j)\ge C_0/j-C/(j+q)+\Delta/D\ge0\), writing \(\Delta^2\psi\) here for the second difference. The correction \(Q\) lies in \([0,1/2]\) throughout. Add one to \(E\), subtract \(Q(s)\) in (6), and use the same algorithm. Across all bands the number of intervals is
\[
                O\big(\log(U+2)+\min\{U,\sqrt{\Delta U}\}\big).
\]
Indeed one band costs \(O(1+\min(D,\sqrt{\Delta D}))\) by integer square-root rounding and these terms sum geometrically. Apply the cell count and (7) on each interval, retaining the global cap by caching. For fixed \(r,d\) this gives \(O((1+\sqrt{\Delta U})/\sqrt{\epsilon})\) fine calls up to factors polynomial in \(\log(U+2)\) and \(\log(1/\epsilon)\). This extension incurs dependence on the numerical order bound when excess curvature is fixed and positive.

**Unknown convex reference.** Here is a reduction for the more general smooth-polynomial promise, if needed. Let \(p_0\) be any supplied polynomial within \(B_0\ge1\) of a convex \(F_0\) on the bounded rational polytope. Assume \(B_0\) is integer and polynomially bounded. Replace \(F_0\) by the lower convex envelope of the supplied polynomial, formed by minimizing
\[
        \sum_{i=0}^{n+1}\lambda_i p_0(x_i),\qquad
        x_i\in P,\quad\lambda_i\ge0,\quad
        \sum\lambda_i=1,\quad\sum\lambda_i x_i=x .
\]
Carathéodory in dimension \(n+1\) gives this representation, with compactness giving attainment. Convexity of the promised function places the envelope between \(F_0-B_0\) and \(p_0\), hence within \(2B_0\) of \(p_0\). Define this envelope anew on each node. Its section minima can be evaluated to constant absolute precision by the same fixed-variable real feasibility method with the current polytope in the envelope definition. To get a polynomial-bit Lipschitz bound **for the projected minimum**, observe that its projected minimum is the lower convex envelope of the univariate section minimum of \(p_0\) on that node. This follows by projecting the convex hull of the graph. The latter section minimum has the bound of §2 by the vertex-mass argument and an absolute derivative bound for \(p_0\). Taking the univariate lower convex envelope preserves the Lipschitz bound, since any mixture with a given mean can have its entries increased or decreased to reach another mean at total weighted displacement exactly the mean change. Add the known bound for \(\psi\). Rebuilding the envelope at a child is harmless since tail estimates compare the original weights at each node.

With this reference use \(E\) increased by \(2B_0\) and \(H\ge16(2B_0+1)\). In §3 the error between \(p\) and \(F\) lies between \(-1/8\) and \(h+4+2B_0\), so the same two inclusions hold. At the terminal stage \(p_0+\widetilde\psi(s)\) is within \(2B_0\) of a convex function. This abstract variant assumes the supplied polynomial is the desired smooth negative log at the lattice points, or that a separate lattice-accurate polynomial for the last stage with the corresponding real convex approximation guarantee is available. A bounded but otherwise unknown error in the log of a weight would not suffice.

## 6. Optional removal of the dynamic range from the query count

The endpoint argument below makes the **number** of coarse calls independent of the answer exponent length. Reading an answer still incurs its actual bit cost. It applies on any initial dyadic cell, or on one of the shorter supercritical intervals. Use the geometric \(F_0,\psi\) in force there. Fix an integer \(R_0\ge2+\sup |F_0|\) from the known data. Begin with the closed integer interval containing the relevant orders and lying inside the positive jet support.

Find an integer \(p\) with \(\psi(p)\le\min_{\mathbb Z}\psi+1\) on this interval by discrete trisection to width at most two, sampling the last points and retaining all comparison values. At width \(b-a\ge3\) use \(a+h,b-h\), \(h=\lfloor(b-a)/3\rfloor\). The deleted outer segment has length at most the spacing of the comparison points. The secant argument of §2 with the same \(\delta\) applies. This takes \(O(\log(U+2))\) coarse calls. Split into \(s=p\), \(s<p\), \(s>p\). Treat \(s=p\) directly by factorial summation with one fine jet. Integer feasibility and ordinary bisection find the nearest feasible order \(r_*\) to \(p\) on each nonempty side without any jet calls.

For clarity consider the right side. For every real \(t\) from \(r_*\) to the outer endpoint,
\[
                   \psi(t)\ge\psi(r_*)-1 .
\]
If \(\psi(r_*)\ge\psi(p)\), this follows from the slope of the chord from \(p\) to \(r_*\). Otherwise it holds by the choice of \(p\), since the piecewise linear curve attains its minimum at an integer. Take estimates with errors at most \(\delta\). Retain a closed integer interval starting at \(r_*\), using the threshold
\[
             \widehat\psi(t)-\widehat\psi(r_*)\le 2R_0+H .
\]
If the extreme end fails, use integer bisection to obtain adjacent pass and failure and retain through the pass. Any failure has true value \(>\psi(r_*)+2R_0+H-2\delta\), so all farther values are also above this threshold. Compared with a lattice witness at \(r_*\), all discarded weights together are bounded by \(M\exp(-H+2E+2\delta)\) times the witness weight, below \(\epsilon/64\) of the side. Here \(E\) includes any optional correction. The left side uses the reversed order. These clipping losses combine over disjoint sides and cells.

Subtract the **same rational constant** \(\widehat\psi(r_*)\) from \(\psi\) throughout the geometric calculation on this side. By the lower bound and convexity between the retained endpoints the shifted function lies in \([-2,2R_0+H+1]\), even at infeasible orders. Its slopes are at most \(2R_0+H+3\) in absolute value since the endpoints and all knots are integers. Thus §2 and subsequent descendants can use \(R=3R_0+H+4\) and a derivative bound independent of jet exponents. The geometry and witness ratios are unchanged by this common shift. Use the original \(\psi\) in §4 to obtain the actual sum. All extra coarse calls number \(O(\log(U+2))\) per initial cell. Scaling a witness or a final result never requires writing a long string of zero digits.
