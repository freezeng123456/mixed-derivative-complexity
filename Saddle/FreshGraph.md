# Independent internal audit of the dense weighted matching claim

Private working note, 13 December 2026. I reviewed Graph.md and NoGap.md from their stated hypotheses, including the formal Gaussian tilt and the Wick recurrence they invoke. I find no unproved step for a **fixed entry constant on an explicitly listed nonnegative symmetric stochastic matrix**. This is an internal mathematical check. It establishes neither novelty nor useful practical running times. A graph of large minimum degree with no stochastic normalization satisfying the entry bound is outside the claim.

There are two useful simplifications. The upper bound needed for the tiny-edge argument follows from Brégman–Minc alone. The entropy loss in the deletion lemma can be made constant in the matrix order. Below I give constants as a check on uniformity. They are intentionally poor.

## An elementary bound for all the minors

Use an integer \(b\ge\max(1,\beta)\), fixed throughout. Let \(B\) be any \(l\)-vertex principal minor of the original \(n\)-vertex matrix with any additional edges zeroed symmetrically. It is substochastic. For \(n\ge2b\), take \(d=\lfloor n/b\rfloor\). Then
\[
 \operatorname{haf}(B)^2\le\operatorname{per}(B)
 \le\big((d!)^{1/d}/d\big)^l.
\]
For the first inequality group ordered pairs of perfect matchings by their union. A doubled edge contributes one transposition. Each longer alternating cycle admits two orders of the two colors and two orientations as a permutation cycle. Symmetry preserves the weight. This accounts exactly for the permutations with all cycles even. All other terms are nonnegative.

For the second inequality the rows of \(dB\) lie in the unit cube cut out by row sum at most \(d\). Its vertices are integral, since two interior coordinates admit a compensating perturbation and one interior coordinate would force slack in the row sum. By row multilinearity some zero-one matrix with degrees at most \(d\) has at least this permanent. Apply Brégman–Minc and monotonicity of \((j!)^{1/j}\), treating zero rows separately. The argument works for \(l<d\). As \(\log(d!)\le d\log d-d+1+\log d\),
\[
 \operatorname{haf}(B)\le e^{-l/2}\exp\{b(1+\log n)\}
 \le n^{3b} e^{-l/2}.
\]
This also handles the empty minor by convention. The theorem on the absolute approximation of a hafnian is still needed to compute the individual terms.

## Checking the deletion lemma with explicit choices

Write \(k=4b\), \(\gamma=3/(64b)\), \(\theta=\gamma/8\), \(\kappa=\gamma/(2b)\). In the undirected double cover a maximizing partition has external weight at most \(|C|/4\) per cell. Its internal average degree is at least \(3/4\), hence \(|C|\ge3n/(4b)\). Splitting a cell gives the claimed cut constant \(\gamma\). Discarding light edges *only for paths* loses at most \(2\theta\) in weighted degree. The resulting unweighted cut bound is at least \(\kappa n\) times the smaller size.

### Choose path constants before the mass thresholds

Set
\[
 \delta=\kappa^2/8,\qquad L_0=\lceil2/\delta\rceil+3,\qquad
 \nu=(\delta/L_0)^{L_0},\qquad \rho=\nu 2^{-L_0-1}.
\]
From a chosen starting copy mark its neighbors as reached at length one. While at least \(\kappa n/2\) vertices remain unreached, there are at least \(4\delta n^2\) crossing edges. Fewer than \(2\delta n^2\) meet unreached vertices with fewer than \(\delta n\) reached neighbors. At least \(\delta n\) new vertices thus have at least \(\delta n\) reached neighbors. For each new vertex take a common preceding length among at least \(\delta n/L_0\) of those neighbors. At termination any destination has at least \(\kappa n/2\) reached neighbors and admits a final extension, including when it was reached earlier. Thus for each ordered pair of distinct endpoints there are at least \(\nu n^{l-1}\) walks of one length \(2\le l\le L_0\). Parity is automatic since these walks occur in a bipartite graph.

After at most \(K\) matching edges are removed, fix any pairing of the surviving labels within their types. Discard walks with an internal label deleted, with an internal coin equal to either endpoint coin, or with any internal coin repeated. At most
\[
 L_0(4K+8+4L_0)(2n)^{l-2}
\]
walks are lost by specifying one constrained slot and then counting the other slots freely. For large enough \(n\) this leaves at least half the stated walks. Conditional on both endpoints retained, when compatible, each remaining walk survives with probability \(2^{1-l}\). They are simple paths. Each coin changes the count by at most \(4L_0 2^{L_0}n^{l-2}\). Bounded differences gives failure probability at most \(\exp[-2\rho^2 n/(4L_0 2^{L_0})^2]\) for the target \(\rho n^{l-1}\). The union bound over at most \(4n^2\) endpoint pairs costs less than \(1/16\) for sufficiently large \(n\). Sharing a coin between the two endpoints is harmless. Conditioning on two incompatible endpoints is never required.

Take
\[
 C_f=(1+8b+2L_0)/\rho,\qquad d_0=\theta/(6C_f),\qquad \xi=d_0/8 .
\]
The constants so far are independent of all subsequent mass thresholds and the deletion count. Only the lower threshold on \(n\) in the walk argument depends on \(K\).

### Bound the deletions before choosing the large mass threshold

For a proposed lower endpoint \(t\ge1\) of an empty mass interval let
\[
 R_0=\lceil2k^2t/\xi\rceil+k^4,\quad
 B_0=2k^2t+4R_0,\quad V=17^k,\quad D=(8(k+1))^{k+1}.
\]
The coarse imbalance vector is the sum of the left-minus-right vectors over labels. Each cross-coarse arc of mass \(M\) contributes \(M(e_i-e_j)\), so the initial one-norm is at most \(2k^2t\). Removing a matching edge changes that norm by at most four. Removing pairs containing offenders and then one matching edge in each odd type-pair group costs at most \(R_0\) edges. Every remaining group now has even size. Remaining matching edges can be paired by group, yielding integer vectors in \([-8,8]^k\) of one-norm at most eight, with total of one-norm at most \(B_0\). Pad by zeros when needed.

Take a smallest subcollection of these vectors with the same total. It contains no nonempty zero-sum subcollection. If the types appearing at least \(D\) times had zero in their convex hull, a minimal convex representation would use linearly independent augmented columns \((v,1)\). Solving a nonsingular square subsystem and clearing denominators gives a nonzero nonnegative integer dependence with each multiplicity at most \(D\) by the determinant bound. Hence for the high multiplicities the system \(a\cdot v\ge1\) is feasible by strict separation. A feasible \(a\) of infinity norm at most \(D\) exists by minimizing \(s\) with \(-s\le a_j\le s\), then using an optimal vertex and the same determinant bound. The low multiplicities contribute fewer than \(DV\) vectors. Applying \(a\) to the total bounds the high multiplicities by \(D(B_0+8DV)\). With no high types the low bound suffices. Thus one may take
\[
 K=R_0+2\lceil DV+D(B_0+8DV)\rceil.
\]
Removing these selected pairs preserves even group sizes, hence even label counts within each ordered type. The coarse imbalance is now exactly zero. No invariance of the fine partition under exchange of copies was used.

Let \(B_2=2K+k^2t\), \(s=2K+b+32k+B_2\) and take
\[
 T=\lceil(16s/d_0)^2\rceil+1 .
\]
Use \(k^2+1\) intervals starting at \(t=1\), each next lower endpoint the preceding upper endpoint. One open interval misses all oriented masses between distinct fine cells. All constants needed for the algorithm can be maximized over this finite list without computing the partition. In the existence proof keep the local \(K(t)\) with its own \(T(t)\).

### Choose good signings with constant total squared degree error

Condition on any preliminary pairing within the types. Orient the coins independently. The following four estimates hold together with the walk estimate with probability at least one half. Averaging over uniform preliminary pairings gives the uniform distribution on all balanced signings within types.

* For retained mass \(b_{ij}\) in weights \(S=2A\), the expectation differs from \(M_{ij}/2\) by at most \(2K+b\). Deleted labels cost at most \(2K\) in half-mass and at most \(2n\) same-coin ordered entries cost at most \(b\). A coin's incident mass in the original arc is at most four and these incident masses sum to at most \(2M_{ij}\). Multiplying the sensitivity by two for \(S\) bounds the variance by \(32M_{ij}\). Chebyshev gives \(|b_{ij}-M_{ij}/2|\le 2K+b+32k\sqrt{M_{ij}}\) simultaneously on the large arcs except with probability at most \(1/32\).
* Conditional on a copy retained, its degree has bias from one at most \((2K+2)b/n\). Changing another coin changes that degree by at most \(2b/n\). Thus the maximum degree error is at most \(5b\sqrt{\log n/n}\le d_0/4\) except with probability at most \(4n^{-7}\) for large enough \(n\). Every signing has degree at most two at every vertex by the initial row and column sums.
* By the same calculation the expected **sum of squares** of the degree errors is at most \(4b^2+(2K+2)^2b^2/n\le5b^2\) for large enough \(n\). Markov gives a sum at most \(160b^2\) except with probability at most \(1/32\). This extra estimate allows constant entropy loss.
* For signs \(\epsilon_u\) of the surviving labels,
\[
 \sum S=\tfrac12\sum_{u,v\text{ surviving}}A_{uv}(1-\epsilon_u\epsilon_v).
\]
The linear terms cancel by symmetry. The constant term, including the same-coin pairs, differs from \(m\) by at most \(K+b\). Each distinct pair of coins has combined coefficient at most \(4b/n\) in absolute value. Orthogonality gives variance at most \(2b^2\), so \(|\sum S-m|\le K+17b\) except with probability at most \(1/128\).

The concentration is only used for existence. The deterministic algorithm does not sample the pairing or the signing.

### Signs and positivity of the two flow corrections

Discard small arcs. On the large arcs assign initial masses \(M_{ij}/2\). Desired divergence is retained left count minus retained right count in each fine cell, since internal edges contribute one unit to each side per unit of mass. Its difference from the initial divergence has one-norm at most \(B_2\). This counts deletions in half-units of copies and discarded arcs in half-units of mass. Discrepancies sum to zero separately in each coarse component. For a tree edge to a parent, add the subtree discrepancy for a child-to-parent arc and subtract it for the reverse orientation. Either choice has magnitude at most \(B_2\). Each target differs from its actual retained mass by at most \(s\sqrt{M_{ij}}\), and \(b_{ij}\ge M_{ij}/4\) by the bound on \(T\). Consequently each multiplier differs from one by at most \(d_0/4\). The entire intercell quadratic cost is at most
\[
 Q=2k^2t+4k^2s^2.
\]
The first term covers complete removal of the small arcs.

At each left copy take \(h=1-\mathrm{degree}\), at each right copy \(h=\mathrm{degree}-1\) after the intercell changes. Their sum is zero on each fine cell by the corrected divergence. The maximum absolute value is at most \(d_0/4+2\xi+2d_0/4=d_0\). For each vertex the squared degree change is at most twice the incident quadratic cost by weighted Cauchy–Schwarz. Summing over the two sides gives \(\sum h_i^2\le320b^2+8Q\).

The number \(N\) of retained copies in each fine cell lies between \(n/(4b)\) and \(n\) when \(n\ge16bK\), since exactly half of each surviving type remains on each side. Send signed flow \(h_i/N\) from \(i\) to every other \(j\), distributed uniformly over their selected paths. At \(i\) the divergence is \(((N-1)h_i-\sum_{j\ne i}h_j)/N=h_i\). Using left-to-right signs therefore adds the desired amount on a row and its negative on a column.

For a fixed edge the proportion of selected paths that use it is at most \(1/(\rho n)\) when the source or destination is an endpoint. For an interior occurrence the proportion is at most \(2L_0/(\rho n^2)\), since two internal slots are then fixed. These counts use \(N\le n\) and simplicity. Summing the contributions where the source is an endpoint, where the destination is an endpoint, and where neither is, gives
\[
 |\Delta_{uv}|\le C_f\left(\frac{|h_u|+|h_v|}{n}+\frac{\sum_{i\text{ in cell}}|h_i|}{n^2}\right)
 \le \frac{\theta}{2n}.
\]
Every used entry originally had \(S_{uv}\ge2\theta/n\). Thus the correction preserves nonnegativity and costs at most \((3C_f^2/\theta)\sum h_i^2\) by squaring the display and summing. Intercell and internal costs have disjoint supports.

### Entropy and multiplicity

For the corrected doubly stochastic matrix \(X\),
\[
 \sum X\log(X/S)\le m-\sum S+\sum (X-S)^2/S
 \le H_0=K+17b+Q+(3C_f^2/\theta)(320b^2+8Q).
\]
Only supported positions enter. The entropy lower bound on the permanent is valid even on a reducible support. Discard positions outside every perfect matching, which are also absent in every feasible doubly stochastic matrix by Birkhoff. Moving toward the average supported permutation matrix gives positivity of the entropy maximizer on the remaining support by the infinite right derivative at zero. Row and column multipliers exist since the tangent space is the kernel of the linear marginal map, regardless of redundant constraints. Undoing diagonal scalings in van der Waerden gives \(\operatorname{per}(S/2)\ge(2e)^{-m}e^{-H_0}\).

At least \(2^{2m-1}/(n+1)^{k^2}\) good signings exist. A given matching crosses at most \(2^m\) signings, including when the preliminary coin pairing varies. Hence the remaining hafnian is at least
\[
 \frac{e^{-H_0}}{2(n+1)^{k^2}}e^{-m}.
\]
For instance \(C=k^2+1\) works in the original deletion lemma when \(n\ge 2^{k^2+1}e^{H_0}\) in addition to the earlier finite lower bounds. Use the maximum over the finite interval list. All lower thresholds can be replaced by larger integers. For tail estimates involving \(\log n\) one can use \(\log n\le\sqrt n\). For the exponential tail in the path union bound one can use \(e^x\ge x^4/24\).

## Relative conversion and its dependence on tiny entries

Keep the eligible \(R\)'s purely existential. Write \(W_*\) for their maximum product, so \(\operatorname{haf}(A)\ge W_*n^{-C}e^{-n/2}\) once existence of a support matching is known. If a full matching contains more than \(K\) tiny edges, at least one such edge lies outside its eligible \(R\). With \(C'=3b\) from the elementary bound the omitted relative mass is at most
\[
 (K+1)e^{K+1}n^{C+C'+2K+2}\tau.
\]
Thus \(\tau=\epsilon n^{-(C+C'+2K+3)}\) works after increasing the finite threshold on \(n\) to at least \(3(K+1)3^{K+1}\).

For a retained case with tiny set \(T\), first require a feasible completion after deleting *all* other tiny edges. For any such completion and its eligible \(R\),
\[
 \prod_{e\in R}A_e
 =\prod_{e\in R\cap T} A_e\prod_{e\in R\setminus T} A_e
 \ge\tau^K\prod_{e\in T} A_e.
\]
This uses \(A_e\le1\), even if some tiny edges are missing from \(R\). Consequently no dependence on the inverse smallest weight survives the relative error estimate. The additive call with tolerance \(\epsilon\tau^K/[6 n^{C+2K}(K+1)3^K]\) gives combined relative error at most \(\epsilon/6\). Every retained matching appears exactly once. Rational products and sums may be kept exact after rounding each additive answer to a suitable dyadic. Even a product of all case denominators has polynomial bit length because the case count is polynomial. Returning zero on an infeasible support and taking the exact routine below a fixed threshold finish the exceptional cases.

## Independent check of the additive theorem at the spectral boundary

Use the notation of NoGap.md in this section. Set \(\sigma=1/64\), \(a=1/100\), \(B=b+64b^2\). There is a gap only on the *remaining* singular values after taking all directions with singular value strictly above \(\sigma\). The number of high directions is bounded by \(b^2/\sigma^2\). This includes all singular values equal to one. From Takagi orthogonality,
\[
 \|A_{i:}\|_2^2\le \|H_{i:}\|_2^2/\sigma,\quad
 |J_{ij}|\le B/L,\quad \|J\|_F\le b,\quad J\bar v=0,\quad C^*A=0.
\]
The row inequality uses the singular values *squared* in the row norm of \(H\). The real Gaussian representation pairs by ordinary transpose, including for negative eigenvalues of a real symmetric input.

### Quadrature

The degree in each high Gaussian is at most \(L\). For the \(M=L+1\) Jacobi truncation, a closed walk from the first basis index reaching the first omitted index requires at least \(2M\) steps. Nonnegative walk weights prove exactness through degree \(2M-1\) and domination for every later even moment. As \(|x_j|\le2\sqrt M\),
\[
 \sum_j\omega_j e^{x_j^2/2}\le e^2\sum_j\omega_j e^{(1-1/M)x_j^2/2}\le e^2\sqrt M.
\]
The scaling in (2) then leaves total rescaled weight at most \((8M)^r\), including \(r=0\). In particular the estimate does not introduce any inverse gap for a high singular direction.

### Explicit residual constants

For the small covariance lemma take
\[
 K_0=40B^2,\qquad A_0=2^{2(6B+60b^2)},\qquad
 B_1=96\cdot100^6 K_0^3 A_0,\qquad c_1=1/(8B_1).
\]
On \(|t|\le2\), the dilated expectation has modulus at most \(100^h e^{8b\sqrt L}\). Indeed \(1/|w_i|^2\le(16/7)^2<6\) on regular indices. The absolute Gaussian integrand is bounded by \(100^h e^{6\|C\zeta\|^2}\). Integrating the diagonal real quadratic form costs at most \(\exp(6\operatorname{tr}(C^*C)/(1-12\sigma))\), with trace at most \(b\sqrt L\). The same domination gives analyticity in the dilation parameter after symmetry removes the odd powers of its square root.

Let \(D\) have regular entries \(1/w_i^2\) and zero elsewhere. The determinant factor and reciprocal are bounded by \(A_0\). Indeed \(\|tJD\|\le3/16\), \(\|tJD\|_F\le12b\), \(|\operatorname{tr}(tJD)|\le12B\). The half trace-log is bounded by \(6B+(12b)^2/[4(1-3/16)]\). The identity
\[
 K=tJ-t^2JD(I+tJD)^{-1}J
\]
gives \(|K_{ij}|\le K_0/L\). This uses operator and row bounds, without assuming normality.

The quadratic tilt identity can be proved directly, by inserting a generating vector \(s\) and completing the real Gaussian integral with matrix \(I+tC^TDC\). Its perturbation norm is less than one. Differentiating the resulting
\[
 \det(I+tJD)^{-1/2}\exp(s^TKs/2)
\]
gives the tilted moments. Only the Taylor series at zero needs the logarithmic expansion of \((1+y)e^{-y}\). At any given Taylor degree \(j\) in \(t\), degrees above \(2j\) in the Gaussian variables vanish on both sides, since \(K=O(t)\). For a list of \(v'\) ordinary vertices and \(h\) marks in index \(k\), the number of pairs is \(e=k+v'\le3k\). The mark-only list with \(h=2k\) contributes at order \(t^k\). The total absolute bound at positive index is
\[
 A_0\,2^{2k}100^{6k}K_0^{3k} 2^{3k}(3k)^k L^{-k}
 \le (B_1k/L)^k.
\]
This counts all ordered lists, their label choices, the reciprocal factorial of the list length, and all Wick pairings. In particular no factorial enumeration is required to use this estimate algorithmically.

Choose
\[
 \eta=\min\{c_1/512,1/(4096 B^2)\},\qquad P=\lfloor c_1 L\rfloor.
\]
The successive positive-index bounds decrease by a factor at most \(\mathrm e/8\) up to \(P\), so the partial sum below \(P\) is bounded on the disk by \(A_0+1\) for sufficiently large \(L\). All omitted terms are divisible by \(t^P\) as formal series. Dividing the analytic difference by \(t^P\) and applying the maximum principle bounds the error at one by
\[
 2^{-P}(100^h e^{8b\sqrt L}+A_0+1)\le2^{-c_1L/4}.
\]
For this last inequality use \(h\le4\eta L\), \(L\ge(256b/c_1)^2\), \(c_1L\ge8\), \(A_0+1\le2^{c_1L/8}\). Thus \(|U_S|\le A_0+2\) uniformly. An earlier cutoff \(p\) costs at most \(2(B_1p/L)^p+2^{-c_1L/4}\). Since \((32 B_1p/L)^p\ge e^{-L/(32\mathrm e B_1)}\), one can take \(C_1=64 B_1\) and \(c=1/(8C_1)\) in the residual estimate. No assertion about convergence of an infinite diagram series at one is needed.

### Translation and exceptional entries

The discarded-node estimate follows from \(\log y\le y-1\) and orthogonality of the two Takagi blocks. If \(D_v\ge\eta L/2\), the normalized conditional product is at most \(e^{-\eta L/8+8b\sqrt L}\le 2^{-\eta L/16}\) for \(L\ge(128b/\eta)^2\).

For \(D_v\le\eta L\) the proposed box for \(w\) is invariant. On it the Lipschitz constant of \(g\) is at most \((16/7)^2\). Since \(\|g(v)-\bar v\|\le3\sqrt{D_v}\), the image displacement has two-norm at most \(4\sigma\sqrt{D_v}\) and infinity norm at most \(4B\sqrt\eta\le1/16\). The contraction factor is below \(6\sigma\). When \(D_v=0\), the exact fixed point is simply \(v\).

The correct complex Gaussian translation is
\[
 \mathbb E P(\zeta)=e^{-u^Tu/2}\mathbb E[e^{-u^T\zeta}P(\zeta+u)].
\]
Testing exponentials proves this for polynomials by differentiation. Thus all marked subsets use the same \(u=C^Tg(w)\) and the same \(w=v+Cu\). The modulus prefactor multiplying the common residual error after summing the marks is at most one. Indeed \(a\le(1-|w_i|)^2/4\) on the exceptional set, so its log is bounded by
\[
 (1+\sigma)\|u\|^2/2-D_w/4.
\]
Since \(C^T\bar v=0\) and \(C^T\bar C=C^*C\) is real diagonal, one has
\[
 (1-\sigma)\|u\|\le\sqrt\sigma\,\|g(w)-\bar w\|\le4\sqrt{\sigma D_w}.
\]
The coefficient \(8\sigma(1+\sigma)/(1-\sigma)^2\) is strictly less than \(1/4\). This verifies the required suppression even when an exceptional shifted entry vanishes. The number of exceptional subsets does not multiply the error.

### Bit cost

One convenient decision rule uses the least integer \(q\) with \(2^{-q}\le\epsilon/[4(8M)^r]\). Take \(c_2=\min(c/2,\eta/32)\). For \(q>c_2L\) use exact subset recursion. In this branch \(L=O_b(1+\log(1/\epsilon))\), since \(r\) is fixed and \(\log(L+1)=o(L)\). Also use exact recursion below all fixed lower thresholds. Otherwise the discarded-node error is at most \(2^{-q-1}\), and \(p=\lfloor cL\rfloor\) would meet the same target for the residual. Take the least such \(p\). Failure at \(p-1\) gives \(p\log(\mathrm e L/p)=O_b(q+\log L)\), treating \(p=1\) separately.

There are only \(\exp(O(p\log(\mathrm e L/p)))\) marked subsets and monomials of total degree at most \(6p\), even after multiplying the two counts. The recurrence from a specified occurrence of \(i\) is
\[
 M_\alpha=\sum_{j:\alpha_j>\mathbf1_{i=j}}(\alpha_j-\mathbf1_{i=j})K_{ij}M_{\alpha-e_i-e_j},
 \qquad M_0=1.
\]
It sums the Wick pairings exactly in formal arithmetic, with no extra factorial enumeration.

For a bit implementation only a fixed number of positive eigenvectors above the cutoff in the real block matrix and quadrature nodes per evaluation need algebraic representations. The characteristic polynomials have polynomial degree and logarithmic height after clearing denominators. Repeated high eigenvalues have bounded multiplicity. Nullspaces from minors, normalization and Gram–Schmidt use only a bounded number of algebraic generators of polynomial degree and logarithmic height. Hermite weights can use the sum of squares of the normalized polynomials, computable from integer Hermite values divided after squaring by factorials. Thus exact comparisons to \(\sigma\) and \(1/4\) for squared regular-entry tests need no conditioning promise. Estimate \(D_v\) to \(\eta L/8\) and discard above \(3\eta L/4\), as proposed.

For rounded iteration one can use a tube of Euclidean radius \(1/32\) about the exact orbit. Within it the regular entries have modulus above \(3/8\), giving contraction bound \(8\sigma\) for the exact map there. Local rounding errors bounded by \(\delta\) then cause total error at most \(\delta/(1-8\sigma)\), keeping iterates in the tube for sufficiently small \(\delta\). This avoids any need to preserve a box of radius proportional to a vanishing \(\sqrt{D_v}\) in finite precision. The inverse and determinant use \(\|JD\|<1/4\) in the same tube. Leading Schur pivots of \(I+JD\) have positive real part by applying the accretive form to a vector with last coordinate one and preceding outputs zero. The product of inverse principal pivot roots follows the correct branch.

All intermediary truncated coefficients and moments admit crude exponential bounds by counting subsets, degree lists and at most \((6L)!\) pairings, with inputs bounded by constants depending on \(b\). The exponentials have arguments \(O_b(L)\). Gate-wise error propagation using bounded derivatives on the indicated tube thus requires polynomially many guard bits in the input length and \(1/\epsilon\), including the number of arithmetic gates. The same applies to positive rescaled quadrature weights and the final summation. There is unused error margin in the choice of \(q\). This checks a bit-complexity result only. It gives no fixed-precision stability or relative estimate for a small signed hafnian.
