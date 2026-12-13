# Width at a critical curvature for any fixed polynomial

Private proposed proof · 13 December 2026 · Internal research only

The [fixed-accuracy theorem](Threshold.md) uses an infimum over tilts of the given polynomial. This note determines the concentration scale at that infimum, including on proper faces. The scale is used in [the variable-precision query theorem](RandomAccuracy.md). No smoothness of the actual lattice correction is presumed. [Independent internal review](ContactRef.md).

## 1. Intrinsic exponent

Fix the support \(V\) and weights \(w\) of Threshold, with the total row independent. Delete redundant rows for the regression only. Keep \(n=\|N\|_1\) in the original rows. Let \(\mathcal P\) be the closure in the probability simplex of the normalized vectors \((w_i \xi^{v_i})_i\) for \(\xi>0\). Define
\[
 q(b)=\min_u\sum_i b_i(1-v_i^\top u)^2,\qquad
 r_i=1-v_i^\top u,\qquad b\in\mathcal P.
\]
Only residuals on the positive support are intrinsic. There \(\sum b_i r_i=\sum b_i r_i^2=q\) by the normal equations. The reciprocal of the threshold is \(q_*=\max_{\mathcal P}q>0\). Indeed, for an admissible \(h\) in Threshold (2), \(\sum r_i h_i=1\). Weighted Cauchy is sharp at \(h_i=b_i r_i/q\) when \(q>0\). Continuity at the boundary follows below.

Consider the differential equation on each positive support, with zeros kept fixed,
\[
              \dot b_i=b_i(r_i-q),                                \tag{1}
\]
using time \(\alpha\). If \(0\le C<C_*\), set \(p=2\). At \(C=C_*\), set
\[
 p=2+\max_{q(b)=q_*}
     \operatorname{ord}_{\alpha=0}\big(1-C_*q(b(\alpha))\big),
 \qquad b(0)=b .                                                   \tag{2}
\]
We prove this is a finite even integer. Put \(H=n^{1-1/p}\). The two conclusions needed are as follows.

* Uniformly over all targets of order \(n\), on each interval of the entropy profile the log of \(f_s=G_s e^{-F(s)}\) falls below its near-maximum by at least a constant times \((d/H)^p\) up to additive constants, at distance \(d\). Section 3 gives a stronger bound on sums.
* For an unbounded sequence of targets with orders comparable to every sufficiently large ceiling, there are admissible jets with \(f_s\) bounded above and below by constants on a band of width proportional to \(H\). On a wider band they have explicit slack for perturbations at every index.

## 2. A uniform analytic argument, including rank loss

For full support use the column bases \(J\) of \(V\), \(u_J=(V_J^\top)^{-1}\mathbf1\), and
\[
 \pi_J=\frac{\det(V_J)^2\prod_{i\in J} b_i}
                 {\sum_K\det(V_K)^2\prod_{i\in K} b_i}.
\]
Then \(u=\sum_J\pi_J u_J\) by Cauchy–Binet applied to Cramer's rule as in [ToricRef §3.1](ToricRef.md). This bounds the residuals uniformly. Use the compact closure \(\mathcal K\) of the pairs \((b,\pi)\) from strictly positive tilts. At every point the normal equations persist with this same formula for \(u\). Fitted values on positive coordinates are unique even at rank loss. Thus \(q\) is continuous on \(\mathcal P\), by compactness and uniqueness.

On \(\mathcal K\), evolve (1) together with
\[
 \dot\pi_J=\pi_J\left(\sum_{i\in J} r_i-
                         \sum_K\pi_K\sum_{i\in K}r_i\right).
                                                                    \tag{3}
\]
Use \(q=\sum b_i r_i\). This is a polynomial vector field tangent to both simplices and preserving their coordinate faces. The compact product gives a solution analytic locally at every finite time and defined for all real times. At positive tilts (1) preserves the tilted form by integration, since \(r_i-q=1-q-v_i^\top u\). Equation (3) is the log derivative of the normalized basis products. Continuity of the flow preserves \(\mathcal K\). On a boundary support, the projected path solves the unique smooth equation on that support, using independent rows there. In particular every time derivative of \(q\) is continuous on the compact lift, regardless of whether the fitted vector \(u\) is unique.

No such path can have \(q\) constant and positive on an open time interval. Otherwise analyticity gives the same constant for all times, while
\[
                  (Vb)^{\boldsymbol{\cdot}}=-q Vb.
\]
The 1-norm of \(Vb\) always lies between 1 and the largest column degree, contradicting exponential decay. At each point of the compact lift some finite derivative, including derivative zero, of \(D=1-C q\) is nonzero. Finite subcover gives a uniform finite bound on the first such index. At a zero, nonnegativity forces an even positive order. This proves (2). For rational \(w\) the exponent is in principle computable. The lift is semialgebraic, the maximum is algebraic and one tests successive vanishing derivatives of the polynomial field by real quantifier elimination. This is a fixed-data assertion.

**Uniform integral estimate.** For \(0<h\le1\), along any lifted path,
\[
                \int_a^{a+h} D(\alpha)\,d\alpha
                            \ \ge\ c h^{p-1}.                      \tag{4}
\]
Indeed the maximum of the absolute derivatives of orders 0 through \(p-2\) is bounded below by some \(\nu>0\) on the compact set. All derivatives through \(p-1\) are bounded. On an initial interval of length \(h_0=\delta h\) for sufficiently small fixed \(\delta>0\), a derivative of some order \(j\le p-2\) has constant sign and absolute value at least \(\nu/2\). For \(j=0\) integrate directly. Otherwise take the forward difference of order \(j\) with spacing \(b_0=h_0/(j+1)\), starting anywhere in the first subinterval of length \(b_0\). By repeated integration its absolute value is at least \(\nu b_0^j/2\). Integrate over this first subinterval and bound the absolute stencil by \(2^j\int_a^{a+h_0}D\), using nonnegativity. This proves (4). No separation between distinct critical points is required.

## 3. From elapsed time to a lattice tail

Take a target \(N\) of total order \(n\) with nondegenerate feasible real interval. For interior \(s\) put \(x=x(s)\) as in [Threshold §2](Threshold.md), \(b=x/s\), \(\alpha=F'(s)\). The active columns form a face exposed by a functional zero on them. Thus \(b\in\mathcal P\). Differentiating \(x_i=w_i\exp(\alpha+v_i^\top y)\) on this support at constant \(Vx=N\) gives
\[
             dx_i/d\alpha=x_i r_i,\qquad
             ds/d\alpha=s q,\qquad F''=1/(s q).
\]
In particular (1) applies and \(q>0\). The time spent crossing \([a,b']\) of length \(l\) in the interior is at least \(l/n\). By (4) on the first \(l/n\) units of time,
\[
  \int_a^{b'} (F''(s)-C/s)\,ds
         =\int_{F'(a)}^{F'(b')}D(\alpha)\,d\alpha
         \ \ge\ c(l/n)^{p-1}.                                     \tag{5}
\]
Let \(J(s)=F(s)-C(s\log s-s)\). The sequence \(\log G_s-C(s\log s-s)\) is concave on the positive jet interval away from zero, by triangular integration of \(C/s\) and the jet promise. Thus for \(\log f_s\) the excess above a chord is at least the chord deficit of \(J\), also on any arithmetic progression. For two sites at distance \(d\), take a middle site \(z\) with relative position between \(1/3\) and \(2/3\). The chord deficit of \(J\) equals the integral of \(J''\) against the tent kernel
\[
   \frac{(\min(z,s)-a)(b'-\max(z,s))}{b'-a}.
\]
The kernel is at least \(d/16\) on the middle half, giving excess at least \(c' d^p/n^{p-1}\) by (5). Endpoints can be isolated or approached by interior limits.

In any subprogression where known positive multipliers \(P_s\) have ratio bounded by a constant \(K\), choose \(a_0\) with \(f_{a_0}\ge\max f/2\). Pair each site at least two progression steps away with its midpoint rounded toward \(a_0\). The chord inequality implies \(f_s\le 2 f_z\exp(-c'(d/H)^p)\), for \(d=|s-a_0|\). Each midpoint has at most two preimages on a side. For \(R\) at least two steps this proves
\[
        \sum_{|s-a_0|\ge R} P_s f_s
          \ \le\ 8K\exp(-c'(R/H)^p)\sum_s P_s f_s .                \tag{6}
\]
There is no extra factor \(n\) in this estimate.

## 4. Reaching the scale with integer targets

At equality select a maximizer of the order in (2), denoted \(b^*\). Below equality use any positive tilt. Write \(S\) for the support. Its columns admit a nonconstant total since \(q(b^*)>0\). On \(S\) the limiting distribution is an ordinary finite tilt of the restricted weights. Indeed log ratios to a reference coordinate in \(S\) converge in the image of a finite linear map, which is closed. Decompose the approaching log tilts into the row span of the differences \(v_i-v_{\rm ref}\) on \(S\) and its orthogonal complement. The former components are bounded. In the latter components every outside log ratio tends to minus infinity. A sufficiently late such component gives a functional constant on \(S\), strictly smaller outside. Its constant must be zero, since a nonzero value would put the total row in the row space of \(V_S\). Hence **every** representation of a target generated by \(S\) uses only \(S\), even when the order is allowed to change.

Round \(m b_i^*\) to integers \(k_i^0\) on \(S\) and put \(N=Vk^0,\ s_0=\sum k_i^0,\ n=\|N\|_1\asymp m\). Taking \(m\) a small fixed multiple of the ceiling, rounded down, gives \(n\) within a fixed factor of that ceiling. On \(|x|=|s-s_0|\le\delta n\) for small fixed \(\delta\), the entropy solution divided by \(m\) is analytic in independent normalized constraints \((N/m,s/m)\), with all active means comparable to \(m\) before division. This follows from the positive definite Jacobian \(B\operatorname{diag}(b^*)B^\top\) on independent rows of the augmented matrix. The scale \(m\) is absorbed by the total multiplier. Hence on this band
\[
             0\le F''(s)-C/s
                  \le A_0\{n^{-2}+|x|^{p-2}/n^{p-1}\}.             \tag{7}
\]
For \(p=2\) use the constant one in the numerator. For higher \(p\), on the unrounded target the time coordinate is analytic in \(s/m\) with nonzero derivative at the center. The contact gives \(D=O(|s/m-1|^{p-2})\). Rounding changes normalized parameters by \(O(1/m)\), hence changes \(D\) by \(O(1/m)\). Divide by \(sq\asymp n\) to obtain (7).

With \(r=\operatorname{rank}B_S\), the actual probability \(p_s\) of Threshold satisfies \(p_s=O(n^{-r/2})\) throughout this band and \(p_s\gtrsim n^{-r/2}\) at all \(s_0+d j\) there, for some integer \(d>0\). Choose an integral kernel vector of \(V_S\) of total \(d\) and move \(k^0\) along it, shrinking \(\delta\) if necessary. Conditioning on nonbasis counts gives the upper bound. Rounding an integral witness toward the means and moving by \(O(\sqrt n)\) along each of a fixed set of integral kernel vectors spanning \(\ker B_S\) gives the lower bound by Stirling, as in [CircuitCrit §2](CircuitCrit.md).

Use on a subinterval of the band the baseline
\[
     G_s^0=e^{F(s)}D_x,\qquad
     D_x=\exp\{-A[(x/H)^2+(x/H)^p]\}.                              \tag{8}
\]
For large fixed \(A\) the second log differences of \(G^0\) are at most \(\log(1+C/s)-4/H^2\). Indeed triangular integration of (7) and \(C/s\) costs \(O(n^{-2}+(|x|+1)^{p-2}/n^{p-1})\) above \(\log(1+C/s)\). The quadratic in (8) absorbs the constant errors and the even power absorbs the growing term. In particular \(\sum D_x=O(H)\), while \(D_x\gtrsim 1\) on \(|x|\le H\).

Perturbations used in the query proof have fixed endpoints and factors \(Y_s\in[1/2,2]\) with \(\Delta^2\log Y_s\le2/H^2\) at every interior triple, including joins. These properties are checked separately for each construction. Pointwise relative rounding with \(c_0\le1/16\) adds at most \(1/(2H^2)\) to the second log differences. After rounding the central jets to relative error at most \(c_0/H^2\) with sufficiently small fixed \(c_0\), extend both endpoints outward by the successive factors \(2^{-n^2}\). Central log magnitudes are \(O(n\log n)\). Thus the two seams have nonpositive log second differences and the additional normalized mass \(n^{r/2} Z_{\rm tails}\) is \(o(1)\) by the factorial sum. These tails are independent of the perturbations. The construction works with a full positive interval of exact dyadic values, each with \(O(\log(2n))\)-bit mantissa and signed exponent. There is no restriction to succinct hidden data.

This establishes the width and the perturbation margin used for the matching lower bounds. In particular a rank drop in a limiting covariance matrix does not imply a new, fractional contact exponent.

