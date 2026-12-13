# A matching randomized query bound by charging neighboring intervals

Private internal proof, 13 December 2026. This uses the progression decomposition of [Toric §§2–5](Toric.md). For **fixed** \(V,w,C\) and fixed relative tolerance \(1/4\), the required number of point queries is \(O_{V,w,C}(\sqrt{n/\log n})\) in the worst case for success at least \(2/3\). Together with [the one-peak lower bound](PeakProb.md), this gives the same order for worst-case expected queries along the hard target ray when \(C>C_*(w)\). The construction works for other fixed smaller positive tolerances by adjusting sampling and accuracy constants.

## Reduction to positive sequences

Use the setting of Toric §1, with a fixed nonnegative integer matrix of nonzero columns, positive rational weights, known positive jet interval and fixed \(C\ge0\). Apply the algebraic partition and integer feasibility tests of Toric, including the isolated endpoints, at a sufficiently small constant tolerance. These steps are independent of the curvature inequality \(C\le C_*(w)\). Return zero if there is no feasible positive order. Otherwise we have \(J=\mathrm{poly}(\log n)\) disjoint arithmetic progressions including singletons, with bounded steps \(D\le D_{\max}(V)\) and at most \(n+1\) terms in total. A singleton can always use step one. For the finitely many orders where the parameters below are undefined one can query directly.

On a progression write \(s=s_{\min}+Di\), \(0\le i<L\), and
\[
  a_i=G_s e^{-F(s)},\qquad y_i=\log_2 a_i,\qquad z_i=a_i p_s,
\]
so \(Z=\sum z_i\) over all progressions. The same factorization applies to isolated orders by using their own active face. By the representative estimate and variation bound in Toric, compute one positive dyadic \(P\) per progression with \(p_s\le P\le 2p_s\) everywhere on it. For each queried point compute a positive dyadic \(U_i\) with \(a_i\le U_i\le 2a_i\) by inflating a constant-relative-accuracy estimate, and cache it. One can also evaluate \(z_i\) to relative error \(1/100\) at any sampled location by increasing the constant precision of these estimates and using the representative. The preliminary computations need no jet queries.

Let \(v_{\max}=\max_i\|v_i\|_1\). Real feasibility implies \(s\ge n/v_{\max}\). By convexity of \(F\), the unit-step second differences of \(\log G_s-F(s)\) are at most \(Cv_{\max}/n\) wherever needed. All intermediate orders on a progression are in the positive jet interval and the real feasible interval, including those with empty integer fibers. Thus
\[
                        \Delta^2 y_i\le \kappa/n                          \tag{1}
\]
for any fixed integer \(\kappa\ge\max(1,2C v_{\max}D_{\max}^2)\). In fact a step-\(D\) second difference sums unit differences with triangular weights of total \(D^2\). Equivalently \(y_i-\kappa i^2/(2n)\) is a concave sequence on each progression.

## An envelope from adjacent cells

Take \(T=\lfloor(\log_2 n)/32\rfloor\ge2\), and let \(W\) be the largest power of two with \(\kappa W^2/n\le T\), for sufficiently large \(n\). In the progression index \(i\), cover \([0,L-1)\) by full cells of width \(W\) followed by the binary decomposition of the remainder in decreasing widths. Include \(L-1\) separately. Every cell \([x,x+d)\) starts at a multiple of its width \(d\) and has \(x+d\le L-1\). At width one, or on a singleton, set \(E_i=P U_i\). At greater widths apply either available rule below, in the order given.

* If \(x-d\ge0\) and \(U_x\le2^T U_{x-d}\), set \(E_i=2^{2T+1}P U_x\) throughout the cell. Charge it to \([x-d,x)\).
* If \(x+2d\le L-1\) and \(U_{x+d}\le2^T U_{x+2d}\), set \(E_i=2^{2T+1}P U_{x+d}\) throughout the cell. Charge it to \([x+d,x+2d)\).
* Otherwise bisect and continue on both children.

For the first rule let \(A=y_x-y_{x-d}\le T+1\). Extrapolation of the preceding secant of the concave sequence in (1), and interpolation on that preceding cell, give for \(0\le t\le d\)
\[
 \begin{aligned}
 y_{x+t}&\le y_x+(t/d)A+\kappa t(t+d)/(2n)\le y_x+2T+1,\\
 y_{x-t}&\ge y_x-(t/d)A-\kappa t(d-t)/(2n)\ge y_x-2T-1 .
 \end{aligned}
\]
Reversing the sequence proves the second rule. Hence \(z_i\le E_i\) throughout, and each charged cell's envelope sum is at most \(2^{4T+4}\) times the **actual** mass on its neighboring cell. This neighbor need not be a leaf of the subdivision. On a given grid each index receives at most two charges. Singletons cost at most four times their own mass. Thus
\[
                 Z\le S=\sum E_i\le [4+2(1+\log_2 W)2^{4T+4}]Z.        \tag{2}
\]

## Counting refinements

At width \(d\) put \(A_j=y_{jd}-y_{(j-1)d}\) where defined. A cell starting at \(jd\) that is bisected has
\[
        A_j>T-1,\qquad A_{j+2}<-(T-1)
\]
unless a neighboring grid point is missing. There are at most two boundary cells per progression and level. The coarse differences satisfy \(A_{j+1}-A_j\le\kappa d^2/n\). Split the remaining bisected indices into even and odd \(j\). In either class, successive indices \(j<k\) must obey
\[
               (k-j-2)\,\kappa d^2/n>2(T-1).
\]
Indeed \(k\ge j+2\), and the grid slope must rise from \(A_{j+2}\) to \(A_k\). Thus there are \(O(1+L\kappa d/(n T))\) bisections at that width. This proof counts even cells whose neighbors were never refined to the current level.

Summing the geometric widths \(d\le W\) over the progressions gives \(O(J\log n+\kappa W/T)\) bisections. There are \(O(J\log n+n/W)\) initial cells, two children per bisection and at most four point queries per visited cell. The total is
\[
       O(J\log n+n/W+\kappa W/T)=O_{V,w,C}(\sqrt{n/\log n}).
\]
The bound uses fixed weights to absorb the progressions' polynomial dependence on input bit length.

## Sampling and finite precision

Within each final cell \(E_i\) is constant. To avoid expanding distant exponents put
\[
 q=2^{\lfloor\log_2\max E_i\rfloor-\lceil\log_2(n+1)\rceil},
 \quad b_i=\lceil E_i/q\rceil,\quad Q=q\sum b_i .
\]
Use compressed mantissas and binary exponent comparisons. Each \(b_i=O(n)\) is an integer, and \(S\le Q\le S+(n+1)q\le2S\). Write \(R=2[4+2(1+\log_2 W)2^{4T+4}]\). After fixing the envelope, use fresh random bits to sample independent indices with probabilities \(q b_i/Q\), using integer cell totals \(d b_i\) and drawing uniformly within the selected cell. The cell counts and all cumulative weights have \(O(\log n)\) bits. Exact uniform integers can be drawn by rejection with fewer than two trials in expectation. This uses no point queries.

Conditionally on the constructed envelope, \(X=z_i/(q b_i)\in[0,1]\) has mean \(\mu=Z/Q\ge1/R\) and variance at most \(\mu\). With \(\lceil 256R\rceil\) samples, Chebyshev gives relative error at most \(1/8\) for the exact sample mean with probability at least \(3/4\). Evaluate each ratio to relative error \(1/100\), then round down with additive loss at most \(1/(100R)\) using a fixed binary grid. This works for arbitrary allowed errors, even if the evaluated ratios are not independent. The exact ratios in the concentration argument depend only on independently drawn locations and the fixed input. The stored mean differs from \(\mu\) by at most \((1/8+9/800+1/100)\mu\) on the good event. Multiply by \(Q\) with final relative error at most \(1/100\), within the requested \(1/4\). If a deterministic bit cap is desired, truncate the rejection loops after enough trials for total failure probability at most \(1/12\).

The additional query count \(O(R)=O(n^{1/8}\log n)\) is of smaller order than the construction cost. With polynomial-bit replies the bit work beyond progression setup is at most the number of queries times a polynomial in \(\log n\) and the reply bit bound, using prefix sums and binary search. This is a query bound with finite arithmetic, independent of any exact-log comparisons.
