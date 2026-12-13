# Summing on an integer lattice with noisy log values

Private proposed argument, 13 December 2026. This gives a different proof of the relative FPTAS in [SparseJet](SparseJet.md), using only its entropy splitting step. The sum theorem here is more general in its oracle and weaker in its precision dependence than the [explicit polynomial theorem](../Fiber/WeightConvex.md). I adapt the extremal lattice sample of [Veselov, Gribanov, Zolotykh and Chirkov, Lemmas 4–5](https://arxiv.org/pdf/2011.00598#page=9). The quantitative noise argument, approximate counting and application below are internal deductions.

## Statement

Fix \(d\ge1\). For a bounded rational polytope \(P\subset\mathbb R^d\) let \(f\) have a finite convex extension to \(P\). Suppose for each integer \(x\in P\) we can query a binary rational additive approximation to \(f(x)\). Then
\[
                  Z=\sum_{x\in P\cap\mathbb Z^d}e^{-f(x)}
\]
has a deterministic relative \(\epsilon\)-approximation for \(0<\epsilon\le1/8\) using polynomially many bit operations and queries, in the input length, maximum reply length and \(1/\epsilon\). All absolute errors can be \(c_d\epsilon\) with a fixed positive \(c_d\), even adversarially varying across queries. Empty domains are detected exactly. The result uses a signed binary exponent and a dyadic mantissa. There is no required bound on real slopes and no call at nonintegral points.

The external ingredients are [Lenstra's algorithm](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf) for linear integer feasibility and [LLL lattice reduction](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf). Every recursion on a rational affine space uses integer coordinates for its induced affine lattice by elementary integer normal forms. All strict rational linear inequalities can be made closed on lattice points by clearing denominators. A zero-dimensional node is handled directly.

## 1. Normalization

In current dimension \(n>0\), suppose an oracle for extra linear restrictions must return a witness from an outer set \(T\subseteq P\cap\mathbb Z^n\) satisfying the restrictions if any inner point from \(S\subseteq T\) satisfies them. It may otherwise report failure or return such an outer witness.

Start with one witness. If none exists then \(S=\varnothing\). Extend the affine span of the witnesses by trying both strict violations of each defining equation of the span. On failure the span contains \(S\) and one can restrict to it. Once there is a simplex, ask if any barycentric coordinate can be greater than 2 or less than \(-2\). Each successful witness replaces the corresponding vertex and more than doubles the absolute determinant of the difference matrix. That determinant is a positive integer bounded by a box bound of polynomial bit length, so there are polynomially many replacements. On termination write the simplex as \(a+D\Delta_n\), with \(\Delta_n\) the standard simplex. In coordinates
\[
      z=(D^{-1}(x-a)-c)/(4n),\qquad c=\mathbf1/(2n),
\]
the simplex contains \(B_b\), the Euclidean ball about zero of radius \(b=1/(8n^2)\). The box \(D^{-1}(x-a)\in[-2,2]^n\) contains all inner points and lies in \(B_1\) in \(z\) coordinates. The transformed affine lattice is \(\xi+L\), \(L=(4n)^{-1}D^{-1}\mathbb Z^n\).

For a rational \(0<h<1\), LLL-reduce a basis of \(L\) with parameter \(3/4\). If every basis vector has norm at most \(2h/n\), the centered fundamental parallelepiped lies in \(B_h\), so coordinate rounding finds a lattice point within \(h\) of any target. Otherwise the final Gram–Schmidt vector \(u\) has norm \(\Omega_n(h)\), by size reduction and \(\|b_{i+1}^*\|^2\ge\|b_i^*\|^2/2\). Its normalized dual vector \(v=u/\|u\|^2\in L^*\) has norm \(O_n(1/h)\). The integer \(v^\top(z-\xi)\) ranges over \(O_n(1/h)\) consecutive possibilities in \(B_1\), bounded with rational arithmetic using \(\|v\|_1\). Branch on those linear equations. They cover the inner points with no duplication. All matrices and covectors have polynomial bit length in fixed dimension.

## 2. Minimization with noisy values

Here \(S=T\) is the set of integer points in the current linear domain, so the normalization uses Lenstra. Intersect the current polytope with the normalizing box, which retains these integer points. Work in \(z\) coordinates. Set
\[
 \beta=b/(2n),\quad R=\beta/2,\quad \lambda=R^2,\quad
 r=R(1-R^2/4),\quad h=(R-r)/8.
\]
In the coarse lattice case branch as in §1 with this constant \(h\). In the fine case find a bounded set \(A\) of affine lattice points in \(B_R\) with \(B_r\subseteq\operatorname{conv} A\). Specifically, round the points of a rational grid of mesh \(h/n\) in \(B_{R-h}\) to the affine lattice. Every point of the sphere of radius \(R-3h\) has a grid point within \(h\) there. Its rounded point is within \(2h\), giving the support function bound \(R-5h\ge r\). All these points lie in the current simplex.

Query the values on \(A\) to additive error \(\eta\). Let \(x\in A\) have greatest reported value. If \(x\ne0\) retain the halfspace
\[
                 x^\top z\le\beta\|x\|_1.
\]
For \(x=0\) retain \(z_1\le\beta\). The distance of either cutting plane from zero is at most \(b/2\). For any excluded \(z\in B_1\),
\[
 \|x-\lambda z\|^2
 \le\max\{\lambda^2,R^2-2\lambda R\beta+\lambda^2\}
 \le(1-\lambda)^2 r^2.
\]
Indeed maximize the quadratic in \(\|x\|\) on \([0,R]\). The two candidates are \(R^4,R^2-3R^4\), while \((1-R^2)^2(1-R^2/4)^2\ge 1-5R^2/2\). Hence \(x=(1-\lambda)y+\lambda z\) for \(y\in B_r\). Convexity gives \(f(y)\le f(x)+2\eta\), so \(f(z)\ge f(x)-2\eta/\lambda\) for excluded feasible points.

Repeat the normalization on the retained rational polytope. Each cut removes at least a fixed positive volume fraction, since it removes a cap of \(B_b\) and the normalized polytope is in \(B_1\). A full-dimensional integer simplex has volume at least \(1/n!\) in the original current coordinates. Thus after \(O_n(\log(2M))\) cuts with coordinates bounded by \(M\), there is a dimension drop or termination. Each pulled-back cut uses only integer simplex vertices and samples bounded by \(M\) in those coordinates, with fixed rational constants. Its bit size stays polynomial independently of previous cut count. Dimension drops have fixed depth and bounded branching here.

Keep the least reported value \(\widehat m\) over all calls including terminal nodes. If \(m\) is the true minimum on the lattice, then
\[
 m-\eta\le\widehat m\le m+(K-1)\eta,\qquad
 K=\max_{1\le n\le d}(2+2/\lambda_n).
\]
For this inequality follow a true minimizing point up to the first cut losing it. The maximizing sample at that cut is already a witness for the upper estimate. The error therefore does not accumulate. If the minimum survives to a terminal node use its own query. Empty domains are first rejected by linear feasibility.

## 3. Approximate sublevel counts

Write \(N(t)=\#\{x\in P\cap\mathbb Z^d:f(x)\le t\}\). Fix \(\delta=\epsilon/64\) and \(\eta=\delta/K\). The preceding algorithm on any extra linear restrictions supplies the oracle of §1 with inner set \(f\le t\) and outer set \(f\le t+\delta\). Return the witness for \(\widehat m\) if \(\widehat m\le t+(K-1)\eta\), and otherwise fail. We compute a rational \(A(t)\) satisfying
\[
         N(t)/(1+\delta)\le A(t)\le (1+\delta)N(t+\delta).          \tag{1}
\]

Use §1 with these weak witnesses and \(h=b\delta/(20n)\). An empty inner certificate gives zero. For deficient span or coarse lattice, recurse and add the results on disjoint slices. The slices cover every inner point and cannot count any outer point twice, so (1) survives without multiplying the error. In dimension zero use the weak witness indicator.

In the fine case partition \([-1,1]^n\) in normalized coordinates into rational boxes of diameter at most \(h\), assigning boundary points consistently. Ask for a weak witness in each. Let \(Q\) be the convex hull of all the returned points and the normalizing simplex. Then \(B_b\subseteq Q\), all points of \(Q\) satisfy \(f\le t+\delta\) by convexity, and every inner lattice point lies in \(Q+B_h\). Return \(A(t)=\operatorname{vol}(Q)/\det L\). Rational polytope volume in fixed dimension is computed by triangulation.

The tiles centered at inner points lie inside \(Q+B_{2h}\subseteq(1+2h/b)Q\). Conversely \((1-h/b)Q\) is covered by the tiles centered in \(Q\), since translating a point of this contraction by any vector in \(B_h\) stays in \(Q\). Thus
\[
 N(t)\le(1+2h/b)^n A(t),\qquad
 (1-h/b)^n A(t)\le N(t+\delta).
\]
The chosen \(h\) implies (1). The number of slices or grid boxes is polynomial in \(1/\delta\) at fixed dimension.

## 4. Positive summation

In the nonempty case take \(a=\widehat m-\delta\), so \(m-2\delta\le a\le m\). Let \(M_0\) bound the number of lattice points by a coordinate box. Put \(t_j=a+j\delta\) and choose \(J\) with \((J+1)\delta\ge\log(M_0/\delta)+2\delta\) using a binary length upper bound. Compute
\[
             \sum_{j=0}^{J}(e^{-t_j}-e^{-t_{j+1}})A(t_j).
\]
Replacing \(A(t_j)\) by \(N(t_j)\) gives at least \(e^{-\delta}Z-M_0e^{-t_{J+1}}\) by rounding each cost up to the next level. Replacing it by \(N(t_j+\delta)\) gives at most \(e^\delta Z\). Since the tail error is at most \(\delta Z\), (1) bounds the relative error by \(4\delta\). Monotonicity of the approximate counts is unnecessary. Factor each weight as \(e^{-a}e^{-j\delta}(1-e^{-\delta})\). Compute the first exponential in scaled arithmetic using range reduction by \(\log 2\) with \(O(\log(2+|a|)+\log(1/\delta))\) working bits, the others by ordinary series and range reduction, with guard bits for the number of positive summands. There is ample slack for rounding.

## 5. Application to sparse jets

Use the convex \(F\) of [SparseJet §1](SparseJet.md), accessible on the lattice by one jet query and elementary logarithms. For \(g_0(n)=n\log n-n\), \(D(n)=\log(n!)-g_0(n)\) satisfies
\[
 0\le D(n+1)-D(n)=1-n\log(1+1/n)\le 1/(n+1),\qquad n\ge1.
\]
For each of the \(r\) counts separate zero and successively take integer bands \([A,\lfloor (1+\delta/r)A\rfloor]\) starting at \(A=1\). Each has \(D\)-oscillation at most \(\delta/r\). There are \(O((r/\delta)\log(2U))\) bands per count, giving polynomially many nonempty joint cells by the hyperplane arrangement bound in fixed nullity, with half-integer separators. On each cell replace \(\sum_i D(k_i)\) by its value at the individual lower band endpoints. The error is at most \(\delta\). Those constants can be computed to total error \(\delta\) via Stirling with remainder \(1/(12n)\), using exact factorials for \(n=O(r/\delta)\). Apply §§1–4 to \(F\) on each cell, restore the positive constant factors and sum. The cumulative relative error is below \(\epsilon\) with the chosen slack. This proof does not require exact log-concavity of the summands or their layer masses.

## 6. Why the general oracle needs polynomial dependence on inverse error

For \(d\ge1\) the worst-case number of exact deterministic point queries is at least
\[
             \Omega_d\!\left(\min\{(M+1)^d,\epsilon^{-d/2}\}\right)
\]
on \(P=[0,M]^d\), even for a convex cost bounded between 0 and \(d\). Here \(M\ge1\) is integral. This concerns the general log-value oracle of this note. It supplies no such conclusion for sparse jets. The exponent has a continuous precedent in the integration of convex functions by [Katscher, Novak and Petras](https://doi.org/10.1006/jcom.1996.0003), also summarized by [Hinrichs, Novak and Woźniakowski, (4)](https://users.fmi.uni-jena.de/~novak/hnw_moncon.pdf#page=6).

Reply with \(f_0(x)=\|x\|^2/M^2\) at every query. Let \(S\) be the set of queried points and the origin. Another possible input with precisely the same replies is
\[
 f_S(x)=\max_{a\in S}(2\langle a,x\rangle-\|a\|^2)/M^2
       =f_0(x)-\operatorname{dist}(x,S)^2/M^2.
\]
It is convex as a maximum of affine functions, nonnegative by the origin and bounded above by \(f_0\). For \(r=\lceil M\sqrt{8e^d\epsilon}\rceil\), at most \(|S|(2r-1)^d\) grid points have distance less than \(r\) from \(S\). If this is at most half the grid size, the sum for \(f_S\) exceeds that for \(f_0\) by at least
\[
 \tfrac12(M+1)^d e^{-d}\,8e^d\epsilon
       \ \ge\ 4\epsilon \sum_{x\in P\cap\mathbb Z^d} e^{-f_0(x)} .
\]
The allowable relative error intervals are disjoint. Since \(2r-1=O_d(1+M\sqrt\epsilon)\), the bound follows, with the trivial one-call lower bound covering bounded right-hand sides.
