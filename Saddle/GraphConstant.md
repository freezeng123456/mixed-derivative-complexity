# Constant lower bounds from dense matching decompositions

Private proposed extension of [GraphAudit.md](GraphAudit.md), 13 December 2026. This is an internal derivation. The earlier polynomial lower bound and its conditional algorithmic consequence are independent of this extension.

**Claim.** Fix \(\beta\ge1\). Let \(A\) be a symmetric nonnegative stochastic matrix of even order \(n\) with entries at most \(\beta/n\).

1. For any prescribed pairing \(F\), some \(R\subset F\) with \(|R|\le K_\beta\) satisfies
\[
                  \operatorname{haf} A_{[n]\setminus V(R)}
                       \ge c_\beta e^{-n/2}.                       \tag{1}
\]
2. If \(A\) belongs to the convex hull of perfect matching matrices, then
\[
                       \operatorname{haf} A\ge c_\beta e^{-n/2}.    \tag{2}
\]

The constant is unspecified. All estimates are uniform for fixed \(\beta\). Bounded orders can be handled by deleting all pairs for (1). For (2) some matching in a convex representation has weight at least \(1/(n-1)!!\) in that representation, so that each of its entries is at least this large.

The proof separates internal perfect matchings from a random partial matching between pieces. Enforcing every independent bipartite imbalance of the partial matching costs at most a factor of order \(\sqrt n\). The permanent bound in that piece supplies the same factor.

## 1. Fine parts respecting the two copies

In the double cover of [GraphAudit, §1](GraphAudit.md) let \(\sigma\) exchange the two copies of each label. Optimize the same objective over partitions permuted by \(\sigma\), with \(c=1/(512\beta)\). For a part \(C\) exchanged with another part, split both in parallel. For a part fixed by \(\sigma\), refine by both a cut and its image. The latter refinement cuts at most twice the weight of the first cut and saves at least its penalty. Thus
\[
            w(S,C\setminus S)\ge c|S||C\setminus S|/(2n).
\]

For a smallest part \(C\), every other part \(D\) satisfies \(w(C,D)\le |C||D|/(8n)\). Indeed if both parts are fixed, exchanged with one another, or in distinct two-element orbits, merge them and perform the mirror merge where necessary. If \(C\) has a mate and \(D\) is fixed, merge all three, with penalty increase \(c(2|C||D|+|C|^2)/n\). If \(C\) is fixed and \(D\) has a mate, the analogous merge suffices when \(|D|\le32\beta|C|\). Otherwise split \(C\) into two mirror halves by fair choices for its label pairs. Merge one half into \(D\) and the other into its mate. The expected gain in cross edges is \(w(C,D)\), the lost internal weight is at most \(\beta|C|^2/(2n)\), and the penalty increase is at most \(c|C||D|/n\). These bounds prove the assertion. Hence the average internal degree of \(C\) is at least \(3/4\), so all parts have size at least \(n/(2\beta)\). Their number is at most \(q=\lceil4\beta\rceil\).

Call the part containing the left copy of a label its class. Its right copy belongs to the mirror class. Each fixed class gives one ordinary symmetric piece. Each pair of exchanged classes gives a bipartite piece, whose two vertex sets are the two classes. Internal edges are exactly the entries of \(A\) from a class to its mirror. Let \(d_i\) be their row sums, including any internal diagonal. There are constants \(a,g>0\) with \(a\le d_i\le1\), and the internally normalized adjacency on each double-cover part has second largest eigenvalue at most \(1-g\), by the cut calculation of GraphAudit §1.

All other **off-diagonal** edges are external. Group them by their unordered pair of classes \(h\), allowing equal classes. Write \(M_h\) for their total weight, counting each unordered edge once. Use the empty interval construction of GraphAudit §2 with a ratio \(B\) large enough below. Every type is either discarded with \(M_h<t\) or retained with \(M_h\ge Bt\), where \(1\le t\le B^{q^2}\). External diagonal weight at most \(\beta\) is ignored.

## 2. Deletions and integer constraints

Write \(p\) for the number of bipartite pieces. Each label \(i\) has a vector \(v_i\in\mathbb Z^p\) equal to \(+e_j\) or \(-e_j\) for the two sides of piece \(j\), and zero for an ordinary piece. The column \(b_h=v_i+v_j\) is constant on an external type. Write \(B_0\) for the matrix of retained columns. Set \(D=2\cdot(2^q q!)!\), divisible by twice every possible nonzero absolute square minor of \(B_0\). We delete \(O(t)\) pairs initially and denote the surviving labels by \(V\), the sum of their vectors by \(\Delta\). All constants in the deletion bounds are independent of the interval ratio.

For (1), take weak components of the double-cover parts joined by retained external edges. The total absolute left-minus-right imbalance of the components is at most \(4q^2t+2\beta\). Group the prescribed pairs by their two classes. Delete the remainder modulo \(D\) from each group, then delete blocks of \(D\) equal-type pairs until component imbalance is zero, choosing a minimum submultiset. The kernel argument of GraphAudit §2 applies unchanged after dividing the surviving imbalance by \(D\), giving \(O(t)\) deletions. Thus each class size remaining is a multiple of \(D\). Moreover \(\Delta\in\operatorname{im} B_0\). Indeed a left null vector of \(B_0\) assigns antisymmetric values to paired classes and zero to fixed classes, with equal values at the ends of each retained double-cover link. It is constant on each component. Pairing it with the surviving double-cover imbalance gives twice its pairing with \(\Delta\), hence zero.

For (2), draw a perfect matching with marginals \(A\). Its expected number of discarded external edges is at most \(q^2t\). Fix a vector of counts on these types with total at most \(2q^2t\) and probability bounded below in terms of \(\beta\), by Markov's inequality and the bounded number of count vectors. Delete exactly the discarded edges of any matching realizing that vector. For the moment fix such a deletion. There is an integer vector \(f\) of retained counts with \(B_0 f=\Delta\) and with the correct parity of incidences on every ordinary piece, witnessed by the rest of the matching. For (1) set \(f=0\), where only the parity and divisibility facts will be used.

With \(M\) the vector of retained masses, in both cases
\[
           \Delta\in\operatorname{im}B_0,\qquad
           \|\Delta-B_0 M\|_1=O(t).                                \tag{3}
\]
This follows by summing stochastic rows against \(v_i\). Internal contributions cancel, including those for ordinary pieces. Deletions and ignored entries cost \(O(t)\).

Choose independent columns \(P\) greedily in order of decreasing \(M_h\), spanning \(\operatorname{im}B_0\). If every nonbasis count \(x_h\) is congruent to \(f_h\pmod D\), then the unique basis counts solving \(B_0x=\Delta\) are integers congruent to \(f_h\pmod 2\). This follows by Cramer's rule on independent rows, using (for (1)) divisibility of \(\Delta\) by \(D\). Thus all ordinary pieces retain even order after any such partial matching. If, in addition, nonbasis counts satisfy
\[
 |x_h-M_h|\le C(\sqrt{M_h}+t),
\]
the basis counts satisfy the same bound with a larger constant independent of \(B\). Indeed every nonbasis column uses only basis columns of mass at least its own, and all coefficients are bounded in terms of \(q\). Apply (3) to the residual. The number of basis counts is at most \(p\).

## 3. The partial matching law

On \(V\) give retained external edges activities \(\lambda_{ij}=A_{ij}/(d_i d_j)\). There are no loops in this law. Its normalization \(Z\) is the sum of activity products over all partial matchings. Write \(N_i\) for the indicator that \(i\) is free, setting \(N_i=0\) on previously deleted labels. For \(i\in V\) let \(u_i\) be the total discarded or missing weight in its row, so
\[
               d_i+\sum_{j\in V:\,ij\ {\rm retained}} A_{ij}=1-u_i,
        \qquad \sum_{i\in V}u_i=O(t).
\]
Here internal weight is counted in \(d_i\) even when its other endpoint has been deleted.

We record uniform estimates for this law. Throughout the activities have row sums at most \(a^{-2}\) and entries at most \(\beta/(a^2 n)\).

**Cavity estimates.** For an induced graph \(G\) and activities scaled by \(0\le z\le1\), the free probability has the exact recursion
\[
 p_i(G)=\left(1+z\sum_{j\in G-i}\lambda_{ij}p_j(G-i)\right)^{-1}.
\]
It lies in \([\rho,1]\), \(\rho=(1+a^{-2})^{-1}\). In log coordinates the right side after taking logs has sum of absolute first derivatives at most \(1-\rho\). Deleting one other vertex changes \(\log p_i\) by \(O(1/n)\), by induction on graph size. The omitted summand costs \(O(1/n)\) and all recursive differences are contracted. A mixed deletion difference for two distinct other vertices is \(O(1/n^2)\). For detail, interpolate the four child log probabilities bilinearly on the deletion square, extending the child corresponding to a deleted vertex constantly along its own deletion coordinate. Multiply its summand by the linear presence indicator. Single partials of child logs are \(O(1/n)\), and derivatives of presence indicators occur on only two summands of size \(O(1/n)\). In the mixed derivative of the log recursion all products of first derivatives cost \(O(1/n^2)\) in total. The remaining terms are bounded by \(1-\rho\) times the maximum child mixed difference. Integrating and inducting proves the assertion.

Let \(y_i(z)\) solve the same equation on \(V\) with child probabilities replaced by \(y_j(z)\) on the whole graph. The log contraction gives a unique solution and \(p_i(V)=y_i(z)+O(1/n)\). The fixed point is differentiable by invertibility of the linearized equation. At \(z=1\), the log residual of \(d\) in that equation is \(O(u_i)\). The derivative matrix in absolute values has row sums at most \(1-\rho\) and entries \(O(1/n)\). In the geometric series for the error, the first application of that matrix maps the residual to \(O(t/n)\) uniformly, with further applications contracting in sup norm. Thus
\[
       |p_i(V)-d_i|\le C(u_i+t/n),\qquad
       \sum_{i\in V}|y_i(1)-d_i|=O(t).                              \tag{4}
\]

**Normalization.** For scaled activity \(z\lambda\),
\[
 \frac{d}{dz}\log Z(z)=\sum_{i<j}\lambda_{ij}p_i(V)p_j(V-i)
                     =\sum_{i<j}\lambda_{ij} y_i y_j+O(1).
\]
The last sum without the error is the derivative of
\[
                 -\sum_{i\in V}\log y_i-\tfrac12\sum_{i\in V}(1-y_i).
\]
Indeed differentiate \(\sum(1-y_i)=2z\sum_{i<j}\lambda_{ij} y_i y_j\) and use the fixed point equation. At zero both primitives vanish. Integration and (4) give
\[
            \log Z+\sum_{i\in V}\log d_i
                  =-\tfrac12\sum_{i\in V}(1-d_i)+O(t).               \tag{5}
\]

**Free-vertex moments.** For distinct labels in \(V\), joint free probabilities equal successive products of the corresponding \(p_i\) after deleting earlier labels. In particular the covariance of distinct indicators is \(O(1/n)\). For up to four distinct labels, the mixed deletion estimate gives
\[
 \mathbb E\prod_{i\in I}N_i
 =\prod_{i\in I}p_i(V)\left(1+\sum_{i<j\in I}c_{ij}+O(n^{-2})\right),
 \qquad c_{ij}=\log p_j(V-i)-\log p_j(V)=O(1/n).
\]
Use increasing label order. Thus a product of four distinct centered indicators has expectation \(O(n^{-2})\), by cancellation of constant and pair terms. For a symmetric matrix \(T\) with entries \(O(1/n)\),
\[
            (N-d)^T T(N-d)=O_{\mathbb P}(1).                          \tag{6}
\]
Here tightness is uniform at fixed \(\beta\), including the bounded range of \(t\). To verify it, first center at the actual means. In the second moment, four distinct indices cost \(O(n^{-2})\) each. Three distinct indices cost \(O(1/n)\), by expressing the squared centered Bernoulli as an affine function of that indicator and using the same expansion. Two or fewer cost \(O(1)\). Multiplying by the two matrix entries and summing gives a bounded second moment. Changing the center costs \(O(t)\) deterministically by (4) and the bounded number of deletions.

For any deterministic weights \(|w_i|\le C/n\), the sum \(\sum w_i(N_i-d_i)\) has variance \(O(1/n)\), mean \(O(t/n)\), and tails about its mean at most \(2e^{-c' n s^2}\) at deviation \(s\). Reveal the matched or free status and partner of the next remaining vertex. The residual law is the same law on an induced graph. Two reveal outcomes change a bounded number of terms directly and other conditional means by \(O(1/n)\) each by the one-deletion estimate. The martingale increments are therefore \(O(1/n)\) for at most \(n\) reveals. This proves the tail bound.

## 4. Exact balance at local probability cost

Call a partial matching regular for this proof if it satisfies the following estimates. For each internal piece take \(T_{ij}=A_{ij}/(d_i d_j)\) on its internal entries and zero elsewhere, symmetrically on the original labels. Require
\[
 \|T(N-d)\|_\infty=o(1),\quad \|T(N-d)\|_2=O(1),\quad
 |(N-d)^T T(N-d)|=O(1).                                             \tag{7}
\]
For each class require \(\sum(N_i-d_i)=o(n)\) there. Also, in each double-cover part let \(U\) have the orthonormal eigenvectors of the internally normalized adjacency for eigenvalues at least \(\gamma=ag/32\). Require
\[
              U^T\operatorname{diag}(N_i/d_i)U=I+o_{\rm op}(1),      \tag{8}
\]
using the label of each copy. The columns number \(O(1)\) and have entries \(O(n^{-1/2})\), as in GraphAudit §4. The estimates of §3 give all these requirements with arbitrarily high fixed probability by increasing the bounded constants. In particular, the squared row errors have bounded sum in expectation. The little-oh errors may be taken of order \(O(\sqrt{\log n/n})\) after normalizing class sums by \(n\).

We show that with probability at least \(c_\beta n^{-|P|/2}\) the matching is regular, allowing larger constants, and all unmatched internal pieces have the needed sizes. These are equal left and right sizes in paired classes and even sizes in fixed classes.

Write \(X_h\) for the number of occupied edges of retained type \(h\). By (4) and the exact edge probability \(\lambda_{ij}p_i(V)p_j(V-i)\),
\[
       |\mathbb E X_h-M_h|=O(t),\qquad \operatorname{Var}X_h=O(M_h).
\]
For the mean use bounded row sums of \(\lambda\) and the \(O(t)\) total errors, including deleted endpoints. For the variance, intersecting distinct edges have nonpositive covariance. Disjoint edges have covariance \(O(\lambda_e\lambda_f/n)\) by the one-deletion estimate on endpoint free probabilities, and \(M_h\le n\).

**Extra independent choices.** After sampling the partial matching, add each unoccupied retained edge independently with probability \(\lambda_e\), valid for large \(n\). Call the resulting graph \(G\). Conditional on \(G\), the original matching is uniform on all matchings of \(G\), since the joint probability is proportional to
\[
                   \prod_{e\in G}\lambda_e\prod_{e\notin G}(1-\lambda_e).
\]
Expose also the original matching on every component other than isolated single edges. Call all exposed information the environment. Each isolated edge then has an independent fair occupation bit. Let \(L_h\) be the number of isolated edges of type \(h\), and \(F_h\) the exposed occupied count of that type.

With high fixed probability, simultaneously for all retained types,
\[
 c_1 M_h\le L_h\le C_1 M_h,\qquad
 |X_h-M_h|\le C_1(\sqrt{M_h}+t),\qquad
 |X_h-F_h-L_h/2|\le C_1\sqrt{M_h}.                                 \tag{9}
\]
The constants can be chosen independently of \(B\), once \(B\) exceeds a fixed threshold. For the lower bound count only isolated edges created by noise between two free vertices. Each such candidate has probability at least \(c_2\lambda_e\) because the two free probabilities are bounded below, and the product of the adjacent noise-avoidance probabilities is bounded below by the activity row bound. The expected count is at least \(c_2(M_h-O(t))\). For disjoint candidates joint probabilities differ from the product by \(O(\lambda_e\lambda_f/n)\), using the free indicator estimate and at most four shared noise-avoidance factors. Intersecting candidates are mutually exclusive. Hence variance is \(O(M_h)\). Use Chebyshev and \(M_h\ge Bt\). The upper bound follows by Markov from the expected number of original plus noise edges. The remaining inequalities follow by the count variance bound and conditional binomial variance. Choose the constants to make the joint event of (7)–(9) have probability at least \(1/2\).

Consider environments where (9) is possible, so \(F_h+L_h/2\) is within \(O(\sqrt{M_h}+t)\) of \(M_h\). Resample target counts as follows.

* For each nonbasis type independently, take \(F_h+\mathrm{Bin}(L_h,1/2)\) conditioned to lie within \(\sqrt{L_h}\) of its mean and to be congruent to \(f_h\pmod D\). Each event has probability at least a positive constant depending on \(D\), for large enough \(B\), by the binomial formula and Stirling's bounds.
* Solve for the basis counts by §2. Their distance from the corresponding conditional means is \(O(\sqrt{M_h}+t)\) with constants independent of \(B\). Choose \(B\) sufficiently large that this is at most \(L_h/4\) for every type. This is possible by (9), since \(t/M_h\le1/B\). After \(B\) has been fixed it is also at most \(C_\beta\sqrt{L_h}\), since \(t\le B^{q^2}\). Each prescribed basis count therefore has conditional probability at least \(c_\beta/\sqrt{L_h}\) by Stirling's bounds.

Conditional on these targets let the isolated occupied sets be uniform with the specified counts, independently across types. For every event under this resampling, the original conditional probability dominates the resampled probability times \(c_\beta n^{-|P|/2}\). This follows by comparing count probabilities and using the common uniform conditional subset laws. There are at most \(q^2\) types. The choice of \(B\) uses only ratio-independent bounds in §§1–4 and does not involve the constants in (7).

**Preservation of regularity.** Couple the resampling to the original independent bits by uniformly flipping just enough occupied or unoccupied bits of each type to meet its new target. The targets are drawn independently of the original bits given the environment. Exchangeability gives exactly the desired uniform subsets, without conditioning the original bits to be good. On (7)–(9), each original bit value occurs at least \(L_h/4\) times for large enough \(B\). At most \(C_\beta\sqrt{M_h}\) flips are needed per type. Thus the change \(w\) in \(N\) has at most \(O(\sqrt n)\) nonzero entries of magnitude one. This preserves the linear estimates in (7), the class sums and (8), and gives \(|w^T T w|=O(1)\).

For the mixed term, conditional on the original assignment and target counts, every eligible edge of type \(h\) is flipped with probability \(O_\beta(1/\sqrt{M_h})\). Its two endpoints are among at most \(2L_h\) distinct labels. Therefore
\[
  \mathbb E\big|w^T T(N-d)\big|
       \le \sum_h O_\beta(1/\sqrt{M_h})\sqrt{2L_h}\,\|T(N-d)\|_2=O(1).
\]
By Markov over the flips, all the quadratic estimates in (7) persist with conditional probability at least \(1/2\) after increasing the constants. Integrating the coupling over good original assignments shows that the resampled regular balanced event has mass at least \(1/4\), measured with the original environment distribution on the indicated environments. The probability comparison proves the asserted lower bound. This step uses an unconditional coupling in each environment, so no independence after conditioning on regularity is needed.

## 5. Internal completions

Fix a regular balanced partial matching. An internal piece has \(2m\) free labels with \(m\) of order \(n\). In a bipartite piece the original two class sizes are both of order \(n\) by the minimum internal degree and entry cap, and balance gives \(m\) free on each side. Let \(X\) be the matrix of \(T\) from its free left to free right labels. In an ordinary piece take a uniformly balanced cut of the free labels and put \(X=2T_{+,-}\).

For the bipartite piece, and for at least half the balanced cuts of an ordinary piece, we have
\[
 \begin{split}
 &\text{all row and column sums of }X\text{ differ from 1 by }o(1)
       \text{ with bounded total squared error},\\
 &\sum X_{ij}=2m-\tfrac12\sum_{i\text{ in piece}}d_i+O(1),\\
 &\text{the normalized bipartite adjacency of }X
       \text{ has second eigenvalue at most }1-g/2 .
 \end{split} \tag{10}
\]
For the first assertion use \(Td=\mathbf1\) in the piece and (7). In the ordinary case the extra cut errors follow from pairing free labels and assigning independent opposite signs, exactly as in GraphAudit §4. For the mass, symmetry gives \(\sum X_{ij}=N^T T N/2\) in a bipartite piece. In an ordinary piece subtract the extra signed quadratic form divided by two, bounded with arbitrarily high fixed probability by the paired sign second moment in GraphAudit §4. Expanding \(N=d+(N-d)\) and using (7) proves (10). The sum of \(d_i\) here includes originally deleted labels in that piece.

For the spectral assertion, start with the original normalized double-cover adjacency \(H\). In the bipartite case select copies according to \(N_i\) and put \(S_{ii}=N_i/d_i\). In the ordinary case put \(S_{ii}=2/d_i\) on free copies selected by the cut and zero elsewhere. Then \(S^{1/2} H S^{1/2}\) on selected copies is exactly the unnormalized bipartite adjacency of \(X\). In both cases \(U^T S U=I+o_{\rm op}(1)\) by (8), in the ordinary case with high cut probability by the paired-sign variance estimate for the bounded number of delocalized eigenvectors. The smaller positive eigenvalues contribute at most \(2\gamma/a\) in norm. Negative eigenvalues only decrease the second eigenvalue. The high positive block is compared through \(\Lambda^{1/2}U^T S U\Lambda^{1/2}\) as in GraphAudit §4. Actual sampled degree normalization changes the matrix by \(o_{\rm op}(1)\). This proves (10).

Apply the Laplacian correction of GraphAudit §5 directly to \(X\). The residual margins have bounded Euclidean norm, vanishing sup norm and zero signed sum. The normalized gap and degrees give a potential of bounded Euclidean norm. Since entries are \(O(1/n)\), the potential has vanishing sup norm. The corrected matrix is doubly stochastic, nonnegative and has weighted squared change \(O(1)\). The entropy and capacity bound of GraphAudit §§5–6 now gives
\[
 \operatorname{per}X\ge\frac{m!}{m^m}\exp\left(\sum X_{ij}-m-O(1)\right)
       \ge c_\beta\sqrt n\exp\left(-\tfrac12\sum_{i\text{ in piece}}d_i\right).
\]
In an ordinary piece sum over cuts as in GraphAudit §6. The central binomial coefficient divided by \(4^m\) costs only order \(n^{-1/2}\). Thus the product of the internal completion sums in the rescaled weights \(T\) is at least
\[
               c_\beta n^{p/2}\exp\left(-\tfrac12\sum_i d_i\right).
\]
Restoring the original weights multiplies every full surviving matching by \(\prod_{i\in V}d_i\). Multiply by \(Z\) and the probability in §4, and use (5). Since \(|P|\le p\), this proves the uniform lower bound
\[
 \sum_{\substack{\text{perfect matchings on }V\\
                 \text{using no discarded external edge}}}
              \prod_{ij\text{ occupied}} A_{ij}
       \ge c_\beta e^{-n/2}.                                          \tag{11}
\]
In particular (1) follows.

## 6. Returning the discarded edges for a convex combination

In case (2), the count vector fixed in §2 specifies \(s=O_\beta(1)\) discarded edges. If \(s=0\), (11) suffices. Otherwise, order the discarded edges in a sampled matching deterministically by type and then lexicographically, and orient each lexicographically. The initial conditioning on the count vector had probability bounded below. Further condition repeatedly whenever an unfixed endpoint coordinate takes some value with conditional probability at least \(1/(8s^2)\), fixing that coordinate. At most \(2s\) such steps occur. The final event still has probability bounded below in terms of \(\beta\).

Independently draw one edge from each of the \(s\) resulting marginal distributions. Fixed endpoint values are distinct and cannot collide with other coordinates, since all original tuples were disjoint. For each pair of unfixed endpoints on different sampled edges the probability of collision is at most \(1/(8s^2)\). Thus with probability at least \(1/2\) the independent choices are disjoint. Each marginal probability for an edge \(ij\) is at most \(C_\beta A_{ij}\), by the original perfect matching marginals and the lower bound on the conditioning probability. Consequently the sum of weight products over disjoint sets of discarded edges with the fixed count vector is at least a positive constant, dividing by at most \(s!\) for ordering.

A disjoint tuple produced in this way need not have occurred jointly in the original distribution. Only its class counts enter (3), the integer and parity constraints, and the bounds on the deleted mass. The same reference vector \(f\) therefore works for all such tuples. Apply (11) to each deletion and restore its edge weights. No full matching is counted twice, because (11) uses no other discarded edge. This proves (2).
