# Relative approximation of dense weighted perfect matchings without expansion

Private proposed result, 13 December 2026. This proof uses [the additive hafnian algorithm](NoGap.md) as a lemma. The structural part below has no spectral assumption. It works on an expanded vertex set. Constants and polynomial degrees may be very large. A [separate internal proof](GraphAudit.md) gives an alternative correction by a graph Laplacian. External review and priority remain open.

## Theorem

Fix \(\beta\ge1\). Let \(A=A^\top\ge0\) be an \(n\times n\) stochastic matrix, \(n\) even, \(A_{ij}\le\beta/n\). Diagonal entries contribute to row sums but cannot participate in a perfect matching. For rational inputs the hafnian admits deterministic approximation to relative error \(\epsilon\in(0,1)\) in time polynomial in the bit length of the input and \(1/\epsilon\). Zeros are recognized exactly. Multiplying the result by \(d^{n/2}\) handles every simple \(d\)-regular graph with \(d\ge cn\) for a fixed \(c>0\).

The main issue is that a matching can be forced to use an arbitrarily small weight. The following statement localizes this issue. All constants in its proof depend only on \(\beta\).

**Deletion lemma.** There are constants \(K,C\) such that for all sufficiently large even \(n\), every perfect matching \(F\) on the positive support contains a submatching \(R\) of at most \(K\) edges for which
\[
           \operatorname{haf} A[V\setminus V(R)]\ \ge\ n^{-C}e^{-n/2}.                \tag{1}
\]
In particular a graph of the indicated degree with at least one perfect matching has at least \(n^{-O_c(1)}(d/e)^{n/2}\) perfect matchings. The removed edges in (1) can have any positive weight. They are excluded from the hafnian in that inequality.

## 1. Two partitions of the double cover

Make one left and one right copy of each original label. Connect left \(u\) to right \(v\) with weight \(A_{uv}\), treating this as an undirected edge for connectivity. Each copy has total weight one, and each weight is at most \(\beta/n\).

Take a partition into nonempty cells maximizing internal weight minus
\[
                    \frac{1}{8n}\sum_i\binom{|C_i|}{2}.
\]
This is only an existence argument. Splitting a cell into parts of sizes \(a,b\) shows that the internal cut weight is at least \(ab/(8n)\). Merging two cells gives the reverse bound on the weight between them. Summing the merge bounds shows that a cell of size \(a\) sends weight at most \(a/4\) outside. Its average internal degree is therefore at least \(3/4\), giving \(a\ge3n/(4\beta)\) by the entry bound. Thus the number of cells is bounded by \(k_0=\lceil4\beta\rceil\). Each internal cut has weight at least \(\gamma\) times the smaller side with \(\gamma=3/(64\beta)\).

Call this the fine partition. Within every fine cell discard edges of weight below \(\theta/n\) for the **path construction only**, choosing \(\theta<\gamma/4\). Every smaller side loses at most \(2\theta\) per vertex. In the remaining simple graph the minimum degree is at least \(\kappa n\), and every cut has at least \(\kappa n\) times its smaller size in crossing edges, for a fixed \(\kappa>0\).

For distinct fine cells \(i,j\), let \(M_{ij}\) be the mass from left members of \(i\) to right members of \(j\), measured before any deletion. Choose two constants \(t,T\), \(T\) sufficiently large as a function of \(t\), so each such oriented mass is either at most \(t\) or at least \(T\). This is a finite pigeonhole step. Take more than \(k_0^2\) disjoint intervals with lower endpoints starting at one and successive upper endpoints chosen to meet the bounds below. One open interval is empty of these masses. All final bounds can be maximized over this finite list. Join fine cells sharing a large arc in either direction. The components are called coarse cells. Their boundaries have total weight \(O(k_0^2 t)\), so in each the numbers of left and right vertices differ by at most this much, by subtracting the two sums of unit degrees.

## 2. Fixing parity and imbalance at bounded cost

The type of an original label is the ordered pair of fine cells of its left and right copies. Write \(z_v\) for the difference between the two corresponding **coarse** unit vectors. Before grouping, fix a small constant \(\xi>0\) depending only on the path estimates in §3 and the edge threshold \(\theta\). Remove the label of any copy incident to more than \(\xi\) mass on small intercell arcs, together with its partner in \(F\). There are at most \(2k_0^2t/\xi\) offending copies. Count the removed edges in \(R\) and keep all original arc masses and partitions for reference. This protects the remaining vertices from a large individual loss when discarding small arcs. The imbalance increases by only \(O_{\beta,\xi}(t)\). The path estimates below are unchanged by deleting any fixed number of labels.

Group the remaining edges of \(F\) by the unordered pair of endpoint types. Remove one edge from each group of odd size. Pair off the remaining edges inside each group. Each pair of edges has an integer vector equal to the sum of its four \(z_v\)'s. Its one-norm is at most eight. The total of these vectors has bounded norm depending only on \(t,k_0\), by the coarse imbalance bound and the bounded number of removals.

Choose a subcollection of these pairs of minimum size with the same vector sum as the total. Its size is bounded solely in terms of \(t,k_0\). To see this, a minimal collection contains no nonempty zero-sum subcollection. Among the finite possible vector types, any subset with zero in its convex hull has a nonzero nonnegative integer dependence, by rational linear feasibility and clearing denominators. Bound all these chosen multiplicities by one fixed integer \(D\). The types occurring at least \(D\) times in the minimal collection therefore lie in an open half-space through zero. Choose a separating functional taking values at least one there. Its norm is bounded uniformly by taking the maximum over finitely many subsets. The remaining types occur fewer than \(D\) times, so the bound on the total vector sum bounds the number of high-multiplicity terms as well. The empty high-multiplicity set is immediate. This supplies effective constants by finite enumeration.

Remove the selected pairs too and let \(R\) contain all removed edges. We have \(|R|\le K(t,k_0,\xi)\). Now each original type has even multiplicity, and the two sides in each coarse cell have equal remaining sizes. These are the only constraints on \(F\) needed below. In particular the partition need not respect the involution that exchanges the two copies.

## 3. Many good cuts of the original labels

Let \(2m=n-2|R|\). Independently within each original type, assign plus to exactly half its surviving labels, uniformly. Keep the left copies of plus labels and right copies of minus labels. The two retained parts each have size \(m\), and the two totals inside any coarse cell agree. The number of possible signings is at least
\[
             2^{2m}/(n+1)^{k_0^2}.
\]
Give every retained edge base weight \(S_{uv}=2A_{uv}\). With probability bounded below by a positive constant the following conditions hold simultaneously.

1. The total of \(S\) differs from \(m\) by \(O(1)\). Each retained vertex has degree \(1+O(\sqrt{\log n/n})\) in these weights.
2. For every large arc \(i\to j\), the retained mass \(b_{ij}\) differs from \(M_{ij}/2\) by \(O(\sqrt{M_{ij}}+K+1)\).
3. Within each fine cell, between any two distinct retained copies there are at least \(\rho n^{l-1}\) simple paths of some length \(2\le l\le l_0\) using retained internal edges of original weight at least \(\theta/n\). The length can depend on the endpoints. All constants \(\rho,l_0\) are fixed.

Here are details. Generate the signing by uniformly pairing labels within each type and orienting the pairs independently by fair coins. Conditional on any such pairing, a retained edge indicator is a polynomial of degree at most two in independent signs. For arcs with distinct labels in distinct pairs its mean is \(1/4\). The \(O(n)\) arcs between copies of the same label or of paired labels cause a total error \(O(\beta)\), and deleted labels account for \(O(K)\) mass. The variance of the retained mass of any given arc is \(O(M_{ij})\). Indeed flipping one pair affects at most the incident mass of its two labels up to a constant factor. This is \(O(1)\) and its sum over pairs is \(O(M_{ij})\). The bounded differences variance estimate proves the claim. Chebyshev on the bounded list gives condition 2. Row and column concentrations in 1 follow by conditioning on the endpoint sign. Each remaining coin changes a degree by \(O(\beta/n)\), its expectation differs from one by \(O_\beta((K+1)/n)\), and the bounded differences tail permits a union bound. For the total, on surviving labels with signs \(\epsilon_u\),
\[
             \sum S_{uv}=\tfrac12\sum_{u,v} A_{uv}(1-\epsilon_u\epsilon_v),
\]
where the left sum runs over retained edges and the right sum over all remaining ordered labels. Symmetry cancels all linear terms. The terms belonging to a single coin are constant and of total size \(O(\beta)\). Each distinct pair of coins has combined coefficient \(O(\beta/n)\). Orthogonality bounds the variance by a constant. This proves condition 1 with probability arbitrarily close to one by increasing the constants.

For condition 3 the internal simple graph from §1 has the asserted path counts before deletions. Start at a fixed vertex with its at least \(\kappa n\) neighbors reached in one step. While at least \(\kappa n/2\) vertices are unreached, expansion gives a constant times \(n^2\) crossing edges. At least a constant times \(n\) new vertices each have a constant times \(n\) reached neighbors. Give each such vertex a length for which many of these neighbors share a previous length. Inductively their walks of that length, extended by one edge, number at least a constant times \(n^{l-1}\). The process takes boundedly many rounds. At the end, any prescribed destination has at least \(\kappa n/2\) reached neighbors. Use the same extension once more to end there at length at least two.

Fix the pairing, and condition on both endpoints retained whenever compatible. Discard walks with an internal vertex in a deleted label, repetitions of labels or coin pairs among internal vertices, or any internal label in an endpoint coin. At most \(O_{\beta,K}(n^{l-2})\) walks are lost. The endpoints themselves may share a coin. Each surviving path has conditional probability \(2^{-(l-1)}\) of retention. Changing a remaining coin affects at most \(O_\beta(n^{l-2})\) paths. Bounded differences gives an exponentially small lower tail for losing a fixed fraction of the mean. A union bound over all endpoints proves 3. These arguments are uniform over the preliminary pairing and yield a constant fraction of all signings.

## 4. Correcting the retained matrix at low entropy cost

We construct a doubly stochastic matrix \(X\) on the retained support with
\[
                \sum_{S_{uv}>0}(X_{uv}-S_{uv})^2/S_{uv}=O(\log n).           \tag{2}
\]
First discard all small intercell arcs at total cost \(O(k_0^2t)\). Start each large arc at target mass \(M_{ij}/2\). The desired outflow minus inflow in each fine cell is the difference between its retained left and right counts. This differs from the initial target net flow by \(O(k_0^2t+K)\), because the full directed masses have exactly the full count imbalance and the retained counts are halves of their surviving counts. The discrepancy sums to zero per coarse cell. Adjust one large arc per edge of a spanning tree in each coarse cell by the corresponding signed subtree discrepancy. The adjustments have size \(O_{k_0}(t+K)\). Multiply the weights on each large retained arc by the ratio of its adjusted target to \(b_{ij}\).

By 2 in §3, for \(T\) sufficiently large in terms of \(t,K\), every multiplier is positive and as close to one as a fixed small constant chosen below requires. Each such arc contributes \(O(1)\) to (2), since the cost is its squared change of mass divided by \(b_{ij}\). Denote the resulting matrix by \(S'\). The order of constant choices is important. First use \(\beta\) to fix the path bounds and \(\xi\). For each proposed lower endpoint \(t\), fix \(K=K(t,k_0,\xi)\) by §2 and only then take \(T\) sufficiently large.

For each fine cell, define the signed demands \(h\) as one minus the current row sum on the left and the current column sum minus one on the right. Their sum is zero by the arc adjustment. The maximum of \(|h|\) is arbitrarily small by the preceding choice, condition 1 and the multiplier bounds. Also \(\sum h^2=O(\log n)\) by condition 1 and Cauchy-Schwarz at each vertex applied to the already bounded quadratic cost of the intercell changes. The initial retained weighted degrees are bounded.

In a cell with \(N\) retained vertices send \(h_i/N\) from each vertex \(i\) to each other vertex \(j\), sharing it equally over the paths in condition 3. Signed amounts are allowed. Net divergence equals \(h_i\). Orienting edges from left to right gives the required additive correction to the retained internal entries. For edge \(uv\) its absolute value is bounded by
\[
 C_\beta\left(\frac{|h_u|+|h_v|}{n}
                     +\frac{\sum_i|h_i|}{n^2}\right).
\]
Indeed \(N\) is of order \(n\). With one endpoint of a path fixed at the edge, a proportion \(O(1/n)\) of the paths to a given other endpoint can use it. For an interior occurrence that proportion is \(O(1/n^2)\), by counting the remaining free vertices and using condition 3. Paths of length two have no interior edge. The bound makes the corrections smaller than \(\theta/n\) by choosing \(\xi\) and the multiplier errors sufficiently small. The used entries had weight at least \(2\theta/n\). Summing squares and dividing by these weights gives \(O(\sum h_i^2)\). All final entries are nonnegative, which proves (2).

## 5. Entropy and the lower bound

For a nonnegative square matrix \(W\) and a doubly stochastic \(X\) supported on it,
\[
 \operatorname{per} W\ \ge\ \frac{m!}{m^m}
                  \exp\left(\sum X_{uv}\log(W_{uv}/X_{uv})\right).        \tag{3}
\]
Use the convention that terms at \(X_{uv}=0\) vanish. To see this, discard positions not belonging to any perfect matching. They cannot appear in a doubly stochastic matrix by the Birkhoff decomposition. The maximizing \(X\) is positive on the remaining positions, by moving toward an average of the supported permutation matrices. The multiplier equations give \(X_{uv}=a_u W_{uv} b_v\) there with positive factors. Apply the van der Waerden bound to \(X\) and undo these factors. This proves (3).

For \(W=S/2\), use \(\log z\le z-1\) and (2) to obtain
\[
        \sum X\log(X/S)\le m-\sum S+\sum (X-S)^2/S=O(\log n).
\]
Thus each good signing has weighted crossing perfect matching count at least \(n^{-O(1)}(2e)^{-m}\). There are at least \(2^{2m}n^{-O(1)}\) good signings. Each perfect matching on the remaining original labels crosses at most \(2^m\) signings, choosing one orientation per matched edge. This proves (1).

## 6. Summing the small edges exactly once

Detect absence of a perfect matching first by the ordinary polynomial-time matching algorithm. For the analysis only, let \(W_*\) be the maximum product of the edges of a submatching \(R\) of size at most \(K\) for which (1) holds. By the lemma every positive matching contains such an \(R\), and
\[
                \operatorname{haf}A\ge W_* n^{-C}e^{-n/2}.
\]
The algorithm never has to recognize these submatchings. Every principal submatrix, even after zeroing entries symmetrically, has norm at most one by the row and column sums. Its entry bound at its own size still holds. The [even-cycle comparison and entropy argument](GraphAudit.md) in §7 give the uniform upper bound \(n^{C'}e^{-l/2}\) on its hafnian at size \(l\le n\). Include the empty case by convention.

Choose \(D\) a sufficiently large fixed integer and call an edge tiny when \(0<A_{ij}<\tau=\epsilon n^{-D}\). A matching with more than \(K\) tiny edges contains an eligible \(R\) and another tiny edge. Overcount these matchings by summing over at most \((K+1)n^{2K+2}\) choices for those edges. Their product is at most \(W_*\tau\), and the remaining hafnian is at most \(n^{C'}e^{-n/2+K+1}\). Dividing by the full lower bound gives at most
\[
                   (K+1)e^{K+1} n^{C+C'+2K+2}\tau.
\]
Choose \(D\) so this is at most \(\epsilon/3\) for all sufficiently large \(n\).

Enumerate all submatchings \(T\) of at most \(K\) tiny edges, including the empty set. On the remaining vertices remove **all** tiny edges. Skip infeasible cases by testing for a perfect matching. The empty vertex set counts as one. Every retained full matching belongs to exactly one case according to its entire set \(T\) of tiny edges. If a completion exists, apply (1) to it together with \(T\). Its eligible \(R\) uses only tiny edges from \(T\) and at most \(K\) further edges of weight at least \(\tau\). Since all weights are at most one, this proves
\[
              \prod_{e\in T} A_e\le \tau^{-K} W_*.
\]
For each case multiply its tiny product by the additive approximation on the remaining vertices with tolerance
\[
      \epsilon'=\epsilon\tau^K/[6\,n^{C+2K}(K+1)e^K].
\]
Summing over at most \((K+1)n^{2K}\) cases gives additive error at most \(\epsilon/6\) times the full answer. The case count is polynomial in \(n\) alone and \(1/\epsilon'\) is polynomial in \(n,1/\epsilon\). Products of rational weights have polynomial bit length. Rational upper bounds for the constants and ordinary guard bits cover rounding. For \(n\) below a fixed threshold use exact enumeration. This completes the reduction.

## 7. Raw coefficient gradients

Fix a constant \(s\). The same relative approximation applies simultaneously to any polynomial list of principal submatrices deleting at most \(2s\) vertices. Apply §1 to the original matrix and begin §2 by deleting the specified vertices. Take a positive matching \(F\) on the remaining labels. Removing the prescribed copies changes every coarse imbalance by at most \(2s\), which only increases \(K\) by a constant depending on \(\beta,s\). All concentration and path estimates in §3 allow bounded prior deletions. The proof through §6 is unchanged. Principal minors can be zero even if the full answer is positive, so each support must be tested separately.

Let \(Q\) be a nonnegative symmetric matrix of type weights and \(N\) a positive multi-index of total order \(n\). If \(Q N=\mathbf1\) and \(\max Q_{ij}\le\beta/n\), its expanded matrix meets the hypotheses. The derivative of \(\exp(x^\top Q x/2)\) at zero of order \(N\) equals the full hafnian. A gradient in a monomial coefficient inserts \(x_i x_j\), giving the corresponding two-label deletion multiplied by \(N_i(N_j-\mathbf1_{i=j})\). Divide by two for a diagonal matrix parameter itself. Higher coefficient derivatives insert further marks and multiply by the corresponding falling factorials. For \((x^\top Qx/2)^{n/2}\), multiply the answers by \((n/2)!\). Thus the algorithm includes **all coefficient gradients** with independent relative accuracy, preserving exact zeros. The cost in this statement is polynomial in the expanded order, not its bit length.
