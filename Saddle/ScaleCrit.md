# Removing exact rational balance by scaling

Private internal review. This is a conditional reduction. The only counting input it uses is a relative algorithm on exactly balanced rational data. Its proof does not assume a bound on the smallest singular value.

The [binary algorithm for linear and quadratic terms](Pinned.md) supplies the required counting input. For related work on approximate dual solutions, see [Straszak and Vishnoi, Theorem 7](https://proceedings.mlr.press/v99/straszak19a/straszak19a.pdf#page=9). The argument here bounds an exact log tilt on its active face using the arity-two incidence columns.

## Statement

Let \(P(z)=\sum_{e\in E}w_e z^e\) list just the positive rational weights, on singletons, unordered pairs and loops \(2e_i\). Write \(A\) for the matrix of these columns, \(m=|E|\), \(N\in\mathbb Z_{>0}^d\) in binary, and \(n=\sum_i N_i\). For rates \(u\) define
\[
 Q_{ij}(u)=\frac{(1+\mathbf1_{i=j})u_{ij}}{N_iN_j},\qquad
 a_i(u)=u_i/N_i .
\]
Missing entries are zero. The polynomial with coefficients \(u_e/N^e\) is \(a(u)^\top z+z^\top Q(u)z/2\). Its exact balance is \(Au=N\), equivalently \(a+QN=\mathbf1\).

Suppose an algorithm gives relative approximations, including exact zeros, of
\[
 T_b(P)=\partial^N[z^b\exp P(z)](0)
\]
for this balanced rational input with \(\max Q_{ij}\le B/n\) and the desired set of nonnegative marks \(b\), for a fixed rational \(B>0\). The same guarantee extends to the original \(P\) under the promise
\[
 \exists y_*\in\mathbb R^d,\qquad
 \lambda_e^*=w_e\exp(e^\top y_*),\qquad
 A\lambda^*=N,\qquad \max Q_{ij}(\lambda^*)\le B/n.             \tag{1}
\]
There is no need to provide the tilt. The additional preprocessing and conversion per requested answer cost polynomial time in the binary input length and \(\log(1/\epsilon)\), for \(0<\epsilon\le1\). Use mantissas and binary exponents. A base FPTAS therefore gives an FPTAS. If the base theorem holds for every fixed constant, an arbitrary fixed real cap can be rounded up once to an integer. For a specified rational cap the proof preserves it exactly, including equality. This is a promise reduction. Exact recognition of the cap on the unknown real rates is unnecessary. Section 6 extends the reduction to the boundary for bounded marks.

## 1. A polynomial box for a log tilt

Take an integer \(L\ge1\) with \(m,n\le2^L\) and \(2^{-L}\le w_e\le2^L\). One may take the total input bit length plus one. Project a witness in (1) onto \((\ker A^\top)^\perp\), preserving all rates. Order its coordinate magnitudes decreasingly and append zero. A gap \(g>2L+2\) would yield a vector \(s\) with entries \(\operatorname{sign}y_{*,i}\) above that gap and zero elsewhere. If \(s^\top e\ne0\), then \(e^\top y_*\) has that sign and magnitude at least \(g\). Indeed, two coordinates above the gap with opposite signs give zero signed sum, and a coordinate below the gap cannot cancel more than the lower endpoint of the gap.

A positive signed sum would give \(\lambda_e^*>2^{-L}2^{2L+2}>n\), impossible by balance. All negatively signed columns together contribute in magnitude less than \(2m2^L2^{-2L-2}<1\) to \(s^\top N\). Since this is an integer and no contributions are positive, all signed sums vanish. That contradicts \(s^\top y_*>0\) and the projection. Consequently
\[
 \|y_*\|_\infty\le R=d(2L+2).
\]
This step uses both the integral target and the arity bound two. Throughout \(C=[-S,S]^d\), \(S=R+1\), the functions \(\lambda_e(q)=w_e\exp(e^\top q)\) lie between \(\delta=2^{-L-4S}\) and \(U=2^{L+4S}\).

## 2. Search with a rational acceptance test

Choose a dyadic \(\epsilon/(256n)<\tau\le\epsilon/(128n)\). Put
\[
 h=\delta\tau^2/4,\quad G=n+2mU,\quad
 \rho=h/(4G),\quad \alpha=\delta\tau^2/(128dSm).
\]
The promise implies \(m\ge1\). At a rational trial point \(q\in C\), compute dyadic \(v_e\) with \(|v_e-\lambda_e(q)|\le\alpha\). Then \(|\log(v_e/\lambda_e(q))|\le2\alpha/\delta\le\tau\). Test feasibility over the rationals:
\[
 A\mu=N,\qquad (1-4\tau)v_e\le \mu_e\le(1+4\tau)v_e,
 \qquad Q_{ij}(\mu)\le B/n.                                    \tag{2}
\]
Keep all missing entries zero. On success take any such \(\mu\) and stop.

An exact polynomial implementation of (2) uses a bipartite circulation. Intersect each pair interval with its cap, double the diagonal intervals, and use these as lower and upper capacities of the arcs from row \(i\) to column \(j\). For singleton interval \([l_i,u_i]\), require row and column totals in \([N_i-u_i,N_i-l_i]\cap[0,N_i]\), with missing singletons assigned \([0,0]\). Empty intervals cause rejection. Add a source feeding rows, a sink receiving columns and a return arc of capacity \(n\). Any feasible arc matrix can be averaged with its transpose, preserving all intervals. Halve the new diagonal and take singleton rates equal to the row deficits. This gives (2), and every solution of (2) gives a symmetric feasible flow. Clearing denominators has polynomial bit cost because the bit lengths add. The usual lower-bound transformation and an integral maximum-flow algorithm give polynomial bit complexity even when (2) has no interior.

On failure use the central cut with normal \(g=Av-N\), retaining \(g^\top(u-q)\le0\). To justify it, define
\[
 F(q)=\sum_e\lambda_e(q)-N^\top q,\qquad r_e=e^\top(q-y_*).
\]
By exact balance
\[
 F(q)-F(y_*)=\sum_e\lambda_e^*(\exp r_e-1-r_e).
\]
If every \(|r_e|\le\tau\), the ratios \(\lambda_e^*/v_e\) lie between \(\exp(-2\tau)\) and \(\exp(2\tau)\), hence within \([1-4\tau,1+4\tau]\). The witness would make (2) feasible. Therefore on failure some \(|r_e|>\tau\), and the displayed difference exceeds \(h\) by monotonicity on both sides of zero and \(\exp(-\tau)-1+\tau\ge\tau^2/3\).

The ball of radius \(\rho\) around \(y_*\) lies in \(C\). For any \(u\) in it, \(F(u)\le F(y_*)+G\rho\) because \(\|\nabla F\|_2\le G\) in the box. Convexity gives
\[
 \nabla F(q)^\top(u-q)<-3h/4,\qquad
 |(g-\nabla F(q))^\top(u-q)|\le4dSm\alpha=h/8 .
\]
In particular the normal is nonzero and this entire ball survives every failure. Outside \(C\), use a central coordinate cut towards the box. The search only needs to retain that fixed ball. Success need not identify the original real rates.

## 3. Bit cost of the search

At points inside the box the exponential arguments have magnitude at most \(2S\). Truncating the Taylor series with first omitted index \(k\ge12S\) gives absolute error at most \(2^{1-k}\), using \(k!\ge(k/\mathrm e)^k\) and the geometric bound on the tail. Increase \(k\) to make this at most \(2^{-L}\alpha/2\), then round the weighted value to dyadic error at most \(\alpha/2\). These rational calculations take polynomial time in the point's bit length and the input precision.

For completeness a rounded central-cut ellipsoid implementation follows. In dimension one use interval halving. For \(d\ge2\) begin with center zero and shape \(H=(dS)^2 I\), representing \(\{q+H^{1/2}v:\|v\|_2\le1\}\). Use at most
\[
 T=8d^2(1+\lceil\log_2(dS/\rho)\rceil)
\]
cuts. The exact update for a rejected center is
\[
 q'=q-\frac{Hg}{(d+1)\sqrt{g^\top Hg}},\qquad
 H'=\frac{d^2}{d^2-1}\left(H-\frac{2Hgg^\top H}{(d+1)g^\top Hg}\right).
\]
In unit-ball coordinates with first axis along the transformed normal, containment follows from \(((d+1)t+1)^2+(d^2-1)(1-t^2)\le d^2\) for \(-1\le t\le0\). The log volume ratio is
\[
 \frac d2\log\frac{d^2}{d^2-1}+\frac12\log\frac{d-1}{d+1}\le -1/(3d).
\]
Also \(H/4\preceq H'\preceq 4H/3\).

Set \(p=1/(100d^2)\) and take a dyadic grid of step \(a\le p4^{-T}/(2d)\), using the largest such power of two. Round \(H'\) symmetrically entrywise to error \(a\) and add \(daI\) to get \(J\). Inductively \(H'\succeq4^{-T}I\), hence \(H'\preceq J\preceq(1+p)H'\). Round \(q'\) to the grid with coordinate errors at most \(a\), computable by rational comparisons after squaring with sign checks. Its displacement in the \(J^{-1}\) norm is at most \(\sqrt d\,a2^T\le p\). Use the rounded center and shape \((1+p)^2 J\). This preserves containment and adds at most \(3dp/2\) to the log volume ratio. Each cut still shrinks volume by a factor at most \(\exp(-1/(4d))\). After \(T\) failures the volume would be smaller than the retained ball, a contradiction.

Each new shape is bounded above by twice the previous shape. The center moves by at most the previous longest semiaxis plus \(\sqrt d\,a\). These bounds and the fixed grid keep all stored entries polynomial in bit length. Each unrounded update uses polynomially many bits because its inputs are these rounded entries and the polynomial-bit rational cut normal. All of \(T,\log(1/a),\log(1/\alpha)\) are polynomial in the stated parameters.

## 4. Transfer of every marked coefficient

Given success, run the balanced algorithm on
\[
 \widehat P(z)=\sum_e(\mu_e/N^e)z^e
\]
at tolerance \(\epsilon/16\). For \(b\le N\) multiply its answer by
\[
 M_b=\exp\big((N-b)^\top(\log N-q)\big).                         \tag{3}
\]
The logarithm is coordinatewise. If \(b\not\le N\), return zero directly. The comparison is termwise in
\[
 T_b(P)=\left(\prod_i N_i!\right)
 \sum_{k\in\mathbb Z_{\ge0}^m:\,Ak=N-b}\prod_e\frac{w_e^{k_e}}{k_e!}.
\]
For every feasible \(k\), \(\sum k_e\le n\). The ratio of its rescaled surrogate term to its original term is exactly \(\prod_e (\mu_e/\lambda_e(q))^{k_e}\), whose absolute log is at most \(9n\tau\) by (2). All weights on the support stay positive. The sums vanish on precisely the same marks, and the same log bound applies to every positive sum. This argument includes marks at absent input monomials, as needed for gradients. The exponent in (3) uses \(N-b\) even if the unmarked answer vanishes.

On positive outputs allow an additional \(\epsilon/16\) absolute log error for (3) and final rounding together. The balanced call contributes at most \(\epsilon/8\) absolute log error. The total is less than \(\epsilon/2\), sufficient for relative error \(\epsilon\). For example, compute the scalar \(D=(N-b)^\top(\log N-q)\) to absolute error \(\epsilon/1024\) by range reducing each integer logarithm to \([1,2]\) and using the atanh series there. Its magnitude is at most \(n(L+S)\). Use \(\log 2\) to absolute error \(\epsilon/[4096(1+n(L+S))]\), pick the nearest integer to the approximate quotient \(D/\log 2\), and subtract that multiple of the approximate \(\log 2\). Exponentiate the bounded remainder and round the mantissa product with relative errors at most \(\epsilon/1024\) each. Integer exponents require only polynomially many bits. No exact decision at a power of two is needed.

## 5. Scope of the promise

Existence of a finite tilt before the cap test is equivalent to a strictly positive solution of \(Au=N\) on the listed support. For sufficiency maximize \(\sum_e u_e(1+\log w_e-\log u_e)\) on the compact nonnegative balance polytope, continuously extending at zero. Moving toward a strictly positive feasible point has infinite positive one-sided derivative at any boundary zero. At the positive maximizer the gradient annihilates \(\ker A\), giving the asserted exponential representation. Strict concavity gives uniqueness of the rates even when the log tilt is nonunique.

The same flow construction tests this positivity exactly. In the unconstrained support flow, use capacities \([0,n]\) for allowed matrix entries and singleton deficits, zero for absent entries. The circulation polytope is integral. If a real strictly positive solution exists, each coordinate is positive after symmetrization of some integral flow, hence at least \(1/2\) there. Averaging one witness for each coordinate gives all rates at least \(1/(2m)\). Thus the test can impose this rational lower bound in the original rate coordinates.

Failure of strict feasibility alone never certifies a zero marked answer. For example \(P=z_1+z_1z_2\) and \(N=(1,1)\) force zero singleton rate under balance, yet \(T_0=T_{e_2}=1\). Deleting that forced-zero monomial loses the latter answer. The next argument recovers the missing contributions on the boundary.


## 6. Boundary extension for bounded marks

Assume the base theorem is available for each fixed mark bound. Fix \(|b|_1\le s\). Replace (1) by this weaker condition:
\[
 \mathcal P=\{u\ge0:Au=N\}\ne\varnothing,\qquad
 \max Q_{ij}(u^*)\le B/n,
\]
where \(u^*\) maximizes the entropy objective of §5 on \(\mathcal P\). Then a relative FPTAS, including exact zeros, still follows. The largest mark needed at the balanced algorithm is \((1+2\lfloor B/2\rfloor)s\).

Let \(F\) be the set of columns positive in at least one feasible solution. It is computable by testing each coordinate individually for feasibility at level \(1/2\), by the integral-flow argument in §5. Averaging witnesses gives simultaneous positivity on \(F\). The entropy maximizer is therefore positive on exactly \(F\), and is a finite tilt of the restricted polynomial \(P_F\). Sections 1–4 apply there with the original target \(N\) and the original cap.

**Bounded use of discarded columns.** There is an integral vector \(v\) with
\[
 v^\top e=0\quad(e\in F),\qquad
 v^\top e\ge1\quad(e\in E\setminus F),\qquad
 \|v\|_\infty\le\lfloor B/2\rfloor.                             \tag{4}
\]
If \(E=F\) take zero. Otherwise project the discarded columns orthogonally onto \((\operatorname{span} F)^\perp\). Their convex hull excludes zero. Indeed, a convex combination projecting to zero would equal \(A_F h\) for some real \(h\). One could subtract a small positive multiple of \(h\) from a strictly positive solution on \(F\) and introduce that multiple of the discarded combination, contradicting the definition of \(F\). The nearest point \(v_0\) of the projected hull to zero annihilates \(F\) and satisfies \(v_0^\top e\ge\|v_0\|_2^2>0\) for each discarded column, by the derivative of squared distance along segments in the hull.

For any coordinate \(i\) with \(v_{0,i}=t\ne0\), its singleton and loop are absent from \(F\). Its entire balanced row pairs with coordinates at level \(-t\). Thus
\[
 1=\sum_{j:\ v_{0,j}=-t}Q_{ij}(u^*)N_j
 \le (B/n)\sum_{j:\ v_{0,j}=-t}N_j .
\]
Both signed levels occur, and each has mass at least \(n/B\). Consequently there are at most \(\lfloor B/2\rfloor\) distinct nonzero magnitudes. Replace those magnitudes by their increasing integer ranks, preserving signs and zeros. The sign of every singleton and two-coordinate sum is preserved, including ties between opposite signs. This proves (4).

Since \(v^\top N=0\), every integer configuration \(Ak=N-b\) satisfies
\[
 \sum_{e\notin F} k_e\le -v^\top b\le \lfloor B/2\rfloor s=:K .
\]
There is no need to compute \(v\). Expand only the discarded terms to obtain the exact positive identity
\[
 T_b(P)=
 \sum_{\substack{h\in\mathbb Z_{\ge0}^{E\setminus F}\\ |h|_1\le K}}
 \left(\prod_{e\notin F}\frac{w_e^{h_e}}{h_e!}\right)
 T_{b+A_{E\setminus F}h}(P_F).
\]
Here the derivative order stays \(N\), so no further factorial is introduced. The sum has at most \(\binom{m+K}{K}\) terms. All marks have degree at most \(s+2K\), and one scaling of \(P_F\) serves all of them. Each rational prefactor has polynomial bit length. Support is the union of the positive summands.

For example, use relative tolerance \(\epsilon/2\) per term, and multiply by its rational prefactor exactly in the mantissa. If any terms are positive, normalize them to mantissas in \([1,2)\), take out the largest binary exponent and round each scaled term down to \(p\) fractional bits with \(2^{-p}\le\epsilon/(32M)\), where \(M\) counts positive terms. Exponent differences larger than \(p+1\) can be discarded directly. The scaled sum before rounding is at least one, so the resulting relative loss is at most \(\epsilon/32\). This proves the claimed bit and relative guarantees. If \(\mathcal P\) is empty the boundary theorem does not apply.

**Sharpness example.** Take \(r\ge1\), \(M\ge s\ge1\), and equal orders \(M\) on \(x_i,y_i\) for \(1\le i\le r\) and one extra variable \(z\). Set
\[
 P_F=z+\sum_{i=1}^r x_i y_i,\qquad
 P=P_F+x_1 z+\sum_{i=2}^r x_i y_{i-1}.
\]
The vector taking values \(i,-i,0\) on \(x_i,y_i,z\) annihilates the proposed face and pairs to one with every discarded column. The unique balanced solution has rates \(M\) on \(F\), zero elsewhere, and saturates the cap for \(B=2r+1\). For \(b=s e_{y_r}\), the degree constraint at \(y_r\) forces \(M-s\) copies of \(x_r y_r\). The constraint at \(x_r\) forces \(s\) copies of its discarded edge. Repeating backwards forces \(s\) copies of every discarded edge and \(M-s\) copies of every active monomial. Thus the discarded multiplicity is \(rs\) and the transformed mark has degree \((2r+1)s\), attaining both bounds. The exact derivative is
\[
 \frac{(M!)^{2r+1}}{((M-s)!)^{r+1}(s!)^r}.
\]
