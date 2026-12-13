# Dense stochastic hafnians and the regularized signless Laplacian

Private internal derivation, 13 December 2026. The lower estimate uses [GraphConstant.md](GraphConstant.md). The upper estimate uses the small covariance lemma and the centering calculation in [NoGap, §§2–3](NoGap.md). No external review is implied.

**Theorem.** Fix \(\beta\ge1\). For every symmetric nonnegative stochastic matrix \(A\) of even order \(n\) with entries at most \(\beta/n\), set
\[
         \mathcal S(A)=e^{-n/2}\det(I+A+n^{-1}I)^{-1/2}.
\]
Then
\[
                        \operatorname{haf}A\le C_\beta\mathcal S(A).
\]
If \(A\) is a convex combination of perfect matching matrices, then also
\[
                        \operatorname{haf}A\ge c_\beta\mathcal S(A).
\]
More generally for every prescribed pairing \(F\) there exists \(R\subset F\), \(|R|\le K_\beta\), with
\[
              \operatorname{haf}A_{[n]\setminus V(R)}
                   \ge c_\beta\mathcal S(A).
\]
Only the determinant of the original matrix enters the last bound. Constants can absorb bounded orders, since \(I+A+n^{-1}I\) is positive definite, and the bounded-order arguments in GraphConstant apply.

**Permanent corollary.** For an \(m\times m\) nonnegative doubly stochastic matrix \(B\) with entries at most \(\beta/m\),
\[
          \operatorname{per}B\asymp_\beta
          \frac{e^{-m}}{\sqrt{\det((1+1/(2m))^2 I-B^TB)}} .
\]
Indeed, use the bipartite dilation with off-diagonal blocks \(B,B^T\), of order \(2m\) and entry parameter \(2\beta\). Its hafnian equals the permanent. Its perfect matching decomposition follows from the doubly stochastic decomposition of \(B\) into permutation matrices, and the determinant is a block elimination. Thus a single determinant gives an estimate within constant factors even when several singular values equal or approach one. No specific multiplicative tolerance follows from the unspecified constants.

**Public overlap.** The permanent corollary has a public precedent. [Davis, 12 December 2026, equation (1)](https://itsdavis.com/solved-conjectures/results/gyires-rank-two/moment/bounded/) states a more general constant-factor estimate under a bounded squared Frobenius norm, with a diagonal regularizer. For a doubly stochastic matrix with maximum entry at most β/m, the diagonal of its Gram matrix lies between 1/m and β/m. Replacing that diagonal by the scalar regularizer above changes the determinant by a bounded factor. Along the interpolation its log derivative is bounded by O(1/m) times the trace of the inverse, which is O(m) since only O(1) singular values exceed 1/2. Stirling supplies the same normalization. This is independent of the relative approximation algorithm.

## 1. The common size factor

Use the mirror-invariant fine partition, external types, retained masses \(M_h\), columns \(b_h\in\mathbb Z^p\) and greedy column basis \(P\) of GraphConstant §§1–2. There are \(p\) bipartite pieces and a bounded number of ordinary pieces. All class sizes are comparable to \(n\). Define
\[
                     W=n^{p/2}\prod_{h\in P}M_h^{-1/2}.
\]
In the lower bound of GraphConstant §4, retain the factor \(c_\beta/\sqrt{L_h}\) at each prescribed basis count. Since \(L_h\le C_1 M_h\), the balanced regular probability is at least \(c_\beta\prod_{h\in P} M_h^{-1/2}\). All subsequent estimates there are unchanged. The internal completions supply \(n^{p/2}\), so both lower bounds hold with \(e^{-n/2}W\).

We show
\[
                  \det(I+A+n^{-1}I)\asymp_\beta W^{-2}.                \tag{1}
\]
Here \(\asymp_\beta\) denotes upper and lower estimates by positive constants depending only on \(\beta\). For real vectors \(r,s\) set
\[
  Q(r,s)=r^T(I-A)r+s^T(I+A)s
       =\tfrac12\sum_{ij} A_{ij}\big((r_i-r_j)^2+(s_i+s_j)^2\big).
\]
Let \(Z_r\) be the vectors constant on each piece, with the same value on both sides of a bipartite piece. Let \(Z_s\) be the vectors zero on ordinary pieces and constant with opposite signs on the two sides of each bipartite piece. The internal edges alone show
\[
     Q(r,s)\ge c_\beta\left(\operatorname{dist}(r,Z_r)^2
                               +\operatorname{dist}(s,Z_s)^2\right).    \tag{2}
\]
Indeed give the left and right copies of label \(i\) values \(r_i+s_i\) and \(r_i-s_i\), respectively. The full double-cover energy is \(2Q\), since the cross terms cancel by symmetry. Its internal energy has a gap off the vectors constant on each double-cover part, by the minimum internal degree and normalized expansion. The displayed map is a scaled isometry and those piecewise constants pull back exactly to \(Z_r\oplus Z_s\).

Write \(K=I+A+n^{-1}I\) in the decomposition \(Z_s\oplus Z_s^\perp\). Its compression \(K_{22}\) to the complement has spectrum in \([c_\beta,3]\), \(|\operatorname{tr}(K_{22}-I)|=O_\beta(1)\), and \(\|K_{22}-I\|_F=O_\beta(1)\). These follow from (2), \(\operatorname{tr}A\le\beta\), \(\|A\|_F^2\le\beta\) and bounded codimension. Thus \(\log\det K_{22}=O_\beta(1)\) by the scalar second-order bound for \(\log\) on this interval. The Schur complement on \(Z_s\) is between \(c'_\beta K_{11}\) and \(K_{11}\). For the lower estimate minimize \((z+w)^T K(z+w)\) over \(w\in Z_s^\perp\). By (2) this form controls \(\|w\|^2\), hence also \(z^T Kz\) by the triangle inequality in the \(K\)-norm and \(\|K\|\le3\). The Schur complement has bounded dimension \(p\), so its determinant is comparable to \(\det K_{11}\).

For \(z_i=v_i^T x\) in the notation of GraphConstant §2, \(\|z\|^2\asymp_\beta n\|x\|^2\) and
\[
          z^T K z\asymp_\beta \|x\|^2+\sum_{h\ {\rm retained}}M_h(b_h^T x)^2 .
\]
The regularizer gives the first contribution. Internal edges contribute zero. Discarded edges and diagonal entries have bounded total weight. Therefore
\[
     \det K_{11}\asymp_\beta
       n^{-p}\det\left(I_p+\sum_{h\ {\rm retained}} M_h b_h b_h^T\right)
       \asymp_\beta n^{-p}\prod_{h\in P} M_h .
\]
The last determinant expands by Cauchy–Binet over independent subsets of the columns, with positive integer coefficients bounded in terms of \(\beta\). All retained masses exceed one and the decreasing greedy basis maximizes the product. Indeed its first \(j\) choices have masses coordinatewise at least the first \(j\) masses of any other independent set in decreasing order, by the rank of each initial segment. This proves (1).

## 2. A Gaussian integral with a loss away from unit modulus

Take the real eigenvectors \(u_j\) of \(A\) for \(|\lambda_j|>\sigma=1/64\). Their number \(d\) is bounded by \(\beta/\sigma^2\). For \(x\in\mathbb R^d\) put
\[
 v=\sum_{\lambda_j>\sigma}\sqrt{\lambda_j}u_j x_j
       +i\sum_{\lambda_j<-\sigma}\sqrt{-\lambda_j}u_j x_j =r+i s,
 \qquad D(v)=\sum_i(|v_i|-1)^2 .
\]
Use the remaining eigenvectors with the same square-root convention to form \(C\) and set \(f(v)=\mathbb E_\zeta\prod_i(v_i+(C\zeta)_i)\) for a standard real normal \(\zeta\). Wick's formula gives \(\operatorname{haf}A=\mathbb E_x f(v)\) for independent standard real normal \(x\).

We need the following slightly stronger reading of NoGap §§2–3, before dropping the losses in its inequalities,
\[
        |f(v)|\le C_\beta
         \exp\left((\|v\|^2-n)/2-c_\beta D(v)\right)                   \tag{3}
\]
for **all** real \(x\). For \(D(v)\ge\eta n\), the large-deviation bound there gives \(e^{-D(v)/4+O_\beta(\sqrt n)}\) after scaling by \(e^{(n-\|v\|^2)/2}\). Orthogonality \(C^*v=0\) suffices, regardless of \(\|x\|\). For smaller \(D(v)\) take the same good set \(|v_i|\ge1/2\), exceptional set and shift \(w=v+Cu\). The shift construction uses only \(D(v)\), \(C^T\bar v=0\) and the norm and entry bounds on the residual. In particular \(\|w-v\|\le4\sigma\sqrt{D(v)}\), so \(D(w)\ge(1-4\sigma)^2D(v)\). Also \(\|g(w)-\bar v\|\le4\sqrt{D(v)}\) on the fixed-point box, so \(\|u\|^2\le16\sigma D(v)\) by \(u=C^Tg(w)\) and \(C^T\bar v=0\). The uniform bound for the marked expectations in NoGap (3), followed by the product estimate there with \(\|v\|^2\) in place of \(\|x\|^2\), gives
\[
 \log\left(e^{(n-\|v\|^2)/2}|f(v)|\right)
  \le O_\beta(1)+\frac{1+\sigma}{2}\|u\|^2-\frac14 D(w)
  \le O_\beta(1)-\frac{95}{1024}D(v).
\]
The coefficient in parentheses is positive. This proves (3) with no quadrature restriction.

Let \(V\subset\mathbb R^{2n}\) be the image of \(x\mapsto(r,s)\), equipped with Euclidean Lebesgue measure. The Jacobian and its reciprocal are bounded by constants depending only on \(\beta\). Since
\[
 \|x\|^2-\|v\|^2=\sum_j(1-|\lambda_j|)x_j^2
        \ge\sum_j |\lambda_j|(1-|\lambda_j|)x_j^2=Q(r,s),
\]
(3) yields
\[
     |\operatorname{haf}A|\le C_\beta e^{-n/2}
              \int_V e^{-c_\beta E(v)}\,dv,
        \qquad E(v)=D(v)+Q(r,s).                                   \tag{4}
\]

## 3. Reduction to phases

Set \(Z=Z_r\oplus Z_s\) in complex notation. Integrals on subspaces below are with their induced real Euclidean measure. All dimensions involved are bounded in terms of \(\beta\). For any perturbation \(u\),
\[
                 E(v+u)\le 2E(v)+6\|u\|^2                            \tag{5}
\]
by the reverse triangle inequality for moduli and the quadratic norm bound. Integrate over the unit ball in \((V+Z)\cap V^\perp\). By (5), the integral in (4) is bounded by a constant times the integral over \(V+Z\) with its exponent constant halved. Now write points of that sum as \(z+w\) with \(z\in Z\), \(w\perp Z\). By (2) and (5),
\[
           E(z+w)\ge c_\beta\big(E(z)+\|w\|^2\big).
\]
Gaussian integration in \(w\) therefore bounds the integral in (4) by \(C_\beta\int_Z e^{-c'_\beta E(z)}\,dz\). No angle bound between the two subspaces is needed.

On an ordinary piece \(a\) of size \(n_a\), write the value of \(z\) as \(\rho_a e^{i\delta_a}\) with \(\delta_a=0\) or \(\pi\), \(\rho_a\ge0\). On the two sides of bipartite piece \(j\) write its values as \(\rho_j e^{\pm i\theta_j}\). In these coordinates
\[
             D(z)=\sum_a n_a(\rho_a-1)^2
\]
where the sum includes both kinds of pieces. Let \(z_0\) set all radii equal to one with the same phases. Then \(\|z-z_0\|^2=D(z)\) and (5) shows \(E(z)\ge c(D(z)+Q(\Re z_0,\Im z_0))\).

The radial measure on an ordinary piece is \(\sqrt{n_a}\,d\rho_a\) for each sign and on a paired piece is \(n_j\rho_j\,d\rho_j\,d\theta_j\). Integrating the radial Gaussian bounds thus costs at most a constant on each ordinary piece and \(C\sqrt n\) on each paired piece. For fixed ordinary signs, each retained type contributes exactly
\[
           M_h\left|1-e^{i(b_h^T\theta+\delta_h)}\right|^2
\]
to \(Q(\Re z_0,\Im z_0)\), with \(\delta_h\) the sum of the ordinary endpoint phases. Indeed an unordered edge contributes \(A_{ij}|(z_0)_i-\overline{(z_0)_j}|^2\). Drop all terms except those of the basis \(P\). Under uniform torus measure the phases \(b_h^T\theta+\delta_h\), \(h\in P\), are independent uniform angles. Every nonconstant joint Fourier character integrates to zero by linear independence of the integer columns. Each remaining angle integral is bounded by
\[
         \int_{-\pi}^{\pi} e^{-c_\beta M_h|1-e^{it}|^2}\,dt
                       \le C_\beta M_h^{-1/2}.
\]
There are only boundedly many ordinary sign choices. Combining with the radial factors bounds the integral in (4) by \(C_\beta W\). Together with (1) this proves the theorem.

As checks, the uniform off-diagonal matrix has a bounded determinant factor and hafnian of order \(e^{-n/2}\). A uniform balanced complete bipartite matrix has a single eigenvalue \(-1\), determinant factor of order \(\sqrt n\) and hafnian of order \(\sqrt n e^{-n/2}\). Two odd disconnected cliques with arbitrarily weak connecting weights show why the lower estimate for the full hafnian requires an extra hypothesis.

## 4. A finite correction for every dense stochastic matrix

Keep the same construction, choosing the interval ratio large enough for the extra deletion bound below. Write \(H_0,H_1\) for the discarded and retained external types, and \(B_d,B_0\) for their incidence columns \(b_h\). Write \(C_d,C_0\) for their incidence counts on the ordinary pieces, with each column counting its endpoints in each ordinary piece. Let \(m\) denote the vector of original ordinary piece sizes, \(\Delta_* =\sum_i v_i\) the original bipartite imbalance. A matching \(S\) of discarded edges with type counts \(x\) is **compatible** when some integer vector \(f\) on retained types satisfies
\[
        B_0 f=\Delta_*-B_d x,\qquad
        C_0 f\equiv m-C_d x\pmod2.                                 \tag{6}
\]
The auxiliary vector may have negative entries. Its residue class is all that will enter the construction. For a sufficiently large constant \(L_\beta\) independent of the interval ratio define
\[
        T(A)=\sum_{\substack{S\text{ compatible}\\|S|\le L_\beta t}}
                              \prod_{ij\in S} A_{ij}.
\]
The empty matching is included when compatible. **Bounded-order convention.** This sum is used only for \(n\ge n_0(\beta)\), with the threshold large enough for all preceding estimates including GraphConstant §§3–5 at the chosen constants. For \(n<n_0(\beta)\) define \(T(A)=\operatorname{haf}A\) by direct enumeration. The spectral factor is uniformly comparable to one on these bounded orders. This convention matters, since a small odd-branch obstruction can occur inside one expanding piece at small orders. Then every dense stochastic matrix under consideration satisfies
\[
                \operatorname{haf}A\asymp_\beta T(A)\,\mathcal S(A).    \tag{7}
\]
This description depends on a choice of partition and mass interval. It captures arbitrarily small support obstructions and gives zero exactly when the hafnian vanishes. Section 5 gives a constructive choice of partition.

**Bounded witness.** Every positive full matching has a compatible submatching of its discarded edges of size at most \(L_\beta t\). To see this, let \(x\) be all its discarded counts. They satisfy (6) with the original retained counts. Take an integer matrix \(J\) with kernel equal over the reals to \(\operatorname{im}B_0\), of bounded dimensions and entries. Such matrices can be fixed in advance for the finitely many possible \(B_0\) by rational elimination. By stochasticity, \(\|J\Delta_*\|=O_\beta(t)\), as in GraphConstant (3) before deletions. Reduce \(x\) coordinatewise modulo \(D\) from GraphConstant §2 to \(y\in[0,D-1]^{H_0}\). Choose a smallest nonnegative integer vector \(z\le(x-y)/D\) in total count solving
\[
                  J B_d z=J(\Delta_*-B_d y)/D .
\]
The full available vector is feasible. The right side has size \(O_\beta(t)\) independently of the interval ratio. The nonnegative kernel argument of GraphAudit §2 with these bounded columns gives \(\|z\|_1=O_\beta(t)\). Thus \(x'=y+Dz\le x\) has bounded total size \(L_\beta t\) for a ratio-independent constant, and \(B_d(x-x')\in\operatorname{im}B_0\). Since \(x-x'\) is divisible by \(D\), Cramer's rule on independent rows and columns gives an even integer vector \(u\) with \(B_0u=B_d(x-x')\). Replacing \(f\) by \(f+u\) preserves (6) for \(x'\). Select these edges from the original matching.

**Lower bound.** For every compatible \(S\) in the sum, delete its endpoints. Equation (6) gives exactly the retained reference counts used for integrality and parity in GraphConstant §2. Their nonnegativity was never needed. The new row deficits and imbalance errors are \(O_\beta(t)\) in total with ratio-independent constants. Choose the interval ratio with these bounds included in GraphConstant §4. The argument of GraphConstant (11), keeping the basis factors as in §1 above, gives completions avoiding all other discarded edges of weight at least \(c_\beta\mathcal S(A)\). Restoring the weights of \(S\) and summing counts disjoint families of full matchings.

**Upper bound.** For any bounded set of \(2s\) removed labels, let \(A'\) complete the surviving principal matrix to stochasticity by adding the row deficits to its diagonal. Its hafnian is unchanged and its entry bound is at most \((1+2s)\beta/n\). The upper theorem, already proved without any compatibility assumption, applies with enlarged fixed parameter. For \(n>2s\) the new regularized matrix dominates in positive semidefinite order the surviving principal compression of \(K=I+A+n^{-1}I\). The determinant of that compression is at least \(3^{-2s}\det K\), by the Schur complement on the removed coordinates and \(\|K\|\le3\). Consequently each such minor has hafnian at most \(C_{\beta,s}\mathcal S(A)\), including the empty case by enlarging constants. Cover all full matchings by their bounded witnesses, sum over \(S\), and use this minor bound. This proves (7).

For large orders the finite correction is bounded above by \(\exp(\sum_{h\in H_0}M_h)=O_\beta(1)\). On the perfect matching polytope the independent endpoint argument of GraphConstant §6 also bounds it below by a positive constant, increasing \(L_\beta\) to include \(2q^2\) if necessary.

## 5. A constructive choice of fine parts

For orders above the threshold in §4, the partition objective in GraphConstant §1 need not be globally optimized. Here is a polynomial procedure for explicitly expanded rational input and fixed integer upper bound \(\beta\), rounding the given bound upward if necessary. Use the same objective \(\Phi\) and coefficient \(c\) on the double cover. Start with one part. Maintain invariance under the swap. Let \(u=1/(2\beta)\), \(a=cu/8\), \(g=a^2/2\).

* If the smallest part \(C\) has size \(x<un\), its average internal degree is below \(1/2\). Some other part \(D\) therefore has \(w(C,D)>x|D|/(4n)\). The appropriate merge from GraphConstant §1 increases \(\Phi\) by at least \(x|D|/(8n)\), by the same bounds on penalty and lost internal weight. In the mirror-halves case choose the orientation of each label pair in \(C\) maximizing the gain in edges to \(D\) and its mirror. Their total gain is at least the random-orientation expectation.
* Otherwise all parts have size at least \(un\). If a vertex has internal degree below \(a\), split off its singleton and refine by the mirror cut, in the same or corresponding part. For \(un\ge2\) this saves penalty at least \(cu/2\) and loses weight at most \(2a\).
* With adequate degrees, test each part for a normalized gap at least \(g\). Its weighted adjacency \(W\), degree vector \(d\) and degree diagonal \(D_1\) give the exact rational test
\[
   D_1-W-g\left(D_1-\frac{dd^T}{\mathbf1^T d}\right)\succeq0 .
\]
If the test fails, symmetric rational elimination produces a vector with negative quadratic form. The median and level-set argument in GraphAudit §1 applied to this vector gives a nonempty proper subset \(S\) with cut weight below \(a\min(|S|,|C\setminus S|)\). Indeed at least one median part has energy below \(g\) times its squared degree norm, and a threshold cut of its square has conductance below \(\sqrt{2g}=a\). Scan the level sets to find one. Refining by this cut and its mirror saves penalty at least \((cu/2)\min(|S|,|C\setminus S|)\) and loses weight at most \(2a\min(|S|,|C\setminus S|)\).

Every improvement is at least a fixed positive multiple of \(1/n\), and the range of \(\Phi\) is \(O(n)\). Thus \(O_\beta(n^2)\) iterations suffice. All tests use rational arithmetic of polynomial bit length, since the tested matrices are formed afresh from subsets of the input and elimination can use ratios of minors. The terminal size, degree and gap guarantees are the only properties of the fine partition used in the estimates. Very small orders may be enumerated directly.

For fixed sufficiently large constants in §4, enumeration of the bounded matchings there is polynomial in the expanded order. Compatibility can be checked by trying residues modulo \(D\) for all nonbasis columns and solving on a column basis. Indeed any two choices in the same residues have solutions differing by even integers on the basis whenever one has an integer solution, by Cramer's rule. This includes rank zero. Thus the finite correction entails no further partition optimization. The constants in the comparison remain unspecified.

## 6. A bridge in a dense regular graph

The determinant alone can miss a polynomial factor even with equal nonzero weights and a positive perfect matching count. Take two disjoint cliques of odd order \(m\), \(n=2m\). In each clique remove a path of two edges and a perfect matching on the other \(m-3\) vertices. Join the two middle vertices of the paths by one bridge. The resulting graph is \((m-2)\)-regular. Normalize its adjacency by \(m-2\).

Every perfect matching uses the bridge. On each side after the bridge endpoints are removed, a uniform perfect matching of the remaining complete graph hits a forbidden edge with probability at most \((m-3)/(2(m-2))<1/2\) by a union bound. Consequently
\[
        \operatorname{haf}A\asymp \frac{((m-2)!!)^2}{(m-2)^m}
              \asymp n^{-1}e^{-n/2}.
\]
The perturbation of the original two clique adjacency matrices has absolute row sums at most three before normalization. Thus \(\lambda_{\min}(A)\ge-4/(m-2)\), and the trace and Frobenius argument of §1 gives \(\det(I+A+n^{-1}I)\asymp1\) for large \(m\). Hence the finite correction in (7) has order \(1/n\) here.
