# A bounded deletion lemma for dense stochastic hafnians

Private internal audit, 13 December 2026. The proposed conclusion survives the checks below. The proof uses the permanent lower bound of van der Waerden. The last section gives a reduction conditional on an additive approximation routine. No claim of external review or priority is made.

**Lemma.** Fix \(\beta\ge1\). For an even \(n\), let \(A\) be a symmetric nonnegative row-stochastic matrix with \(\max A_{ij}\le\beta/n\). For **every** pairing \(F\) of the labels there is a subpairing \(R\subset F\) of at most \(K_\beta\) pairs such that
\[
 \operatorname{haf} A_{[n]\setminus V(R)}
    \ \ge\ c_\beta (n+1)^{-q^2} e^{-n/2},
 \qquad q=\lceil4\beta\rceil,\quad c_\beta>0.               \tag{1}
\]
Here a subscript denotes a principal submatrix. The edges of \(F\) need not have positive weight. Diagonal entries of \(A\) may contribute to the stochastic sums and are ignored in the hafnian.

All implicit constants below depend only on \(\beta\). It suffices to prove (1) for large \(n\). For smaller orders enlarge \(K_\beta\) and delete the entire pairing, with the empty hafnian equal to one.

## 1. Dense expanding pieces

Make a weighted undirected bipartite graph on \(2n\) vertices with edge \(i_Lj_R\) of weight \(A_{ij}\). Its degrees are one. Write \(w(U,V)\) for the weight between disjoint sets. Maximize over partitions the sum of the internal edge weights minus
\[
           \frac{c}{n}\sum_C\binom{|C|}{2},\qquad c=1/8 .
\]
Splitting a part and merging two parts give respectively
\[
 w(S,C\setminus S)\ge c|S||C\setminus S|/n,\qquad
 w(C,D)\le c|C||D|/n.
\]
Every part has average internal degree at least \(1-2c\), hence size at least \(u n\) with \(u=3/(4\beta)\). There are \(k\le q\) parts. Each vertex has internal degree at least \(a=cu/2\) for large \(n\), and every internal cut has weight at least \(a\) times the smaller cardinality.

For later use, write \(H=D^{-1/2} W D^{-1/2}\) for a part's internally normalized adjacency matrix. Its entries are bounded by \(\beta/(an)\) and \(\lambda_2(H)\le1-g\) with \(g=a^2/2\), ordering eigenvalues algebraically. Indeed the cut inequality bounds conductance below by \(a\) since degrees are at most one. For nonnegative \(f\) supported on at most half the degree volume, integrating cuts of \(f^2\) gives
\[
 a\sum d_i f_i^2\le \sum_{i<j} W_{ij}|f_i^2-f_j^2|
 \le \left(2\sum d_i f_i^2\ \sum_{i<j}W_{ij}(f_i-f_j)^2\right)^{1/2}.
\]
Subtract a weighted median and apply this to the positive and negative parts. Their energies sum to at most the original energy, and the sum of their squared norms is at least the weighted variance. This proves the eigenvalue bound.

## 2. Coarse balance with a prescribed pairing

Write \(\ell(i),r(i)\) for the fine parts of \(i_L,i_R\). An arc \(b\to d\) has mass \(M_{bd}=\sum_{\ell(i)=b,r(j)=d} A_{ij}\). Choose a fixed large ratio \(B>1\) as specified below. Among \(q^2+1\) consecutive intervals \([B^j,B^{j+1})\), starting with \(j=0\), some interval \([t,Bt)\) contains no off-diagonal arc mass. Retain all internal arcs and the external arcs of mass at least \(Bt\). The discarded arcs together have mass at most \(q^2t\). Coarse parts are the weak components of the retained external arcs.

Let \(\Delta\) count left copies minus right copies by coarse part. Its \(\ell^1\) norm is at most \(2q^2t\) by stochasticity, since only discarded arcs can cross coarse parts. Give each label the fine type \((\ell(i),r(i))\). Group pairs of \(F\) by the unordered pair of types. Each group has a fixed coarse imbalance column \(h\) with \(\|h\|_1\le4,\ \|h\|_\infty\le2\). There are at most \(D_0=q^4\) groups. Remove one pair from each odd group. Every remaining group is even. To cancel the surviving imbalance remove further pairs two at a time within groups. Equivalently, choose a smallest submultiset of the available two-pair blocks whose columns \(h\) sum to the surviving imbalance divided by two, denoted \(v\). All available blocks together are feasible and \(\|v\|_1\le q^2t+2D_0\).

Here is a quantitative justification of boundedness. Append \(|v_j|\) units of column \(-\operatorname{sgn}(v_j)e_j\) to the chosen multiplicities. The resulting nonnegative kernel vector decomposes into at most \(D_0+q\) positive multiples of nonnegative integer kernel vectors of norm at most \(P=(q+1)!2^q\) in \(\ell^1\). To see this, take a smallest support for a nonzero nonnegative kernel vector inside the current support. Its kernel on that support is one-dimensional, since otherwise one could perturb to a smaller support. The signed minors on at most \(q+1\) columns yield the claimed integral generator, including a unit vector for a zero column. Subtract its largest possible multiple and repeat, losing at least one coordinate each time. Coefficients of generators touching appended columns sum to at most \(\|v\|_1\). Any other coefficient must be below one by minimality of the chosen submultiset. Thus the number of removed pairs satisfies
\[
 |R|\le L t,\qquad
 L=D_0+2P(3D_0+q+q^2).
\]
The survivors have zero coarse imbalance and even multiplicity in every fine type. This argument uses only the ratio-independent constant \(L\).

## 3. Target flows

Let \(2m=n-2|R|\). We will select exactly half of each surviving type as plus labels, the rest as minus. Each plus label contributes its left copy, each minus its right. Let \(s_b\) be the selected left count minus selected right count in fine part \(b\). These counts are deterministic and sum to zero in each coarse part.

The original full arc flow \(M/2\) has divergence equal to half the original fine imbalance. Use its retained external entries as preliminary targets. The discrepancy from \(s\) has \(\ell^1\) norm at most \(q^2t+2|R|\) and sums to zero within every coarse part. Route this discrepancy on a spanning tree in each coarse part, choosing one retained directed arc on each tree link and allowing either sign of correction. A tree correction is a signed subtree sum. The resulting targets \(Z_{bd}\) have divergence \(s\) and satisfy
\[
 |Z_{bd}-M_{bd}/2|\le J t,\qquad J=q^2+2L .
\]
Large \(B\) ensures positive targets. Only the **net** external flow has to match \(s\).

## 4. Many cuts work simultaneously

Take a uniform independent half-subset in each surviving type. This is equivalently a random pairing within each such type followed by independent fair opposite signs on each pair. The estimates below hold conditional on every fixed such pairing. Let \(S\) denote twice the diagonal indicator of the selected copies, with both copies of deleted labels unselected. Put \(X=2A_{+,-}\), and write \(Y_{bd}\) for its selected contribution on each external arc. With probability at least \(1/2\), all the following hold.

* Every full row or column sum of \(X\) differs from one by \(o(1)\) uniformly. The sum of squares of these errors is \(O(1)\). The total mass of \(X\) is \(m+O(1)\).
* Each retained external arc of mass \(M\) satisfies
\[
 |Y-M/2|\le U\sqrt M+2Lt+\beta,\qquad U=64q .
\]
* Each selected internal graph with weights \(2W\) has degrees at least \(a/2\) and second normalized adjacency eigenvalue at most \(1-g/2\).

For the first two statements, a full row sum before restricting to the selected rows is a sum of independent pair contributions, of mean \(1+O(|R|\beta/n)\) in total and total variance at most \(\sum_j A_{ij}^2\le\beta/n\). The column bound is identical. Hoeffding's inequality and a union bound give uniform errors \(O(\sqrt{\log n/n})\), and Markov's inequality gives a bounded sum of squares with arbitrarily high fixed probability. For the total mass use symmetry. If \(z_i\) are the surviving signs and \(A'\) the surviving principal matrix, then
\[
 \sum X_{ij}=\tfrac12(\mathbf1^T A'\mathbf1-z^T A'z).
\]
The constant term is \(m+O(|R|)\). Write \(z=P_0\xi\) using independent pair signs and columns of \(P_0\) equal to differences of coordinate unit vectors. The trace of \(P_0^T A'P_0\) is \(O(\beta)\) by the entry bound. The variance of the quadratic form is at most \(2\|P_0^T A'P_0\|_F^2\le8\|A'\|_F^2\), which is bounded.

For each arc the expectation of \(Y\) differs from \(M/2\) by at most \(2|R|+\beta\). Deletions account for the first term. Loops and paired entries account for the second, since there are at most \(2n\) such entries and the change in the coefficient of each is at most \(1/2\). Flipping one pair changes \(Y\) by at most twice the incident arc mass of that pair. These incident masses are each at most four and sum to at most \(2M\). The bounded differences variance estimate gives \(\operatorname{Var}Y\le32M\). Chebyshev and a union bound suffice. In particular, concentration on arcs of fixed mass does not require a logarithmic factor or conditioning a tail bound on a rare balance event.

For internal expansion, the degree estimate follows by the same row calculation applied inside each part. In the normalized internal matrix \(H\), retain only the positive eigenvalues at least \(\gamma=g/16\), writing that part as \(U_1\Lambda U_1^T\). There are \(O(1)\) such eigenvectors by the Frobenius bound. Each has entries \(O(n^{-1/2})\) by its eigen-equation and the row Euclidean norm bound. Restrict \(S\) to this part. Then
\[
                U_1^T S U_1=I+o_{\rm op}(1)
\]
with high probability. Indeed each of the finitely many entries is a sum of independent pair contributions with ranges \(O(1/n)\) and deletion bias \(O(|R|/n)\). The nonzero spectrum of \(S^{1/2}U_1\Lambda U_1^T S^{1/2}\) equals that of \(\Lambda^{1/2}U_1^T S U_1\Lambda^{1/2}\). Its second eigenvalue, allowing zeros, is at most \(1-g+o(1)\). The remaining positive spectrum of \(H\) contributes norm at most \(2\gamma\) after sampling. Its negative part can only lower the second eigenvalue. Thus \(S^{1/2} H S^{1/2}\) has second eigenvalue at most \(1-7g/8+o(1)\). Restoring the actual sampled degrees changes the normalized matrix on the selected vertices by \(o_{\rm op}(1)\), by the degree estimate and the original lower degree bound. This proves the third statement, including the case of a bipartite eigenvalue \(-1\).

## 5. A doubly stochastic witness on each good cut

Set \(\eta=a/64\). We may take \(B\) so large that
\[
       U/\sqrt B+(2L+\beta+J)/B\le\eta/4 .
\]
This choice preceded the interval search. All constants on the left except \(B\) depend only on \(\beta\). For each retained external arc, \(Y\ge M/4\) and \(|Z/Y-1|\le\eta\). Multiply its entries of \(X\) by \(Z/Y\), zero the discarded arcs and leave internal weights alone for now. Call the matrix obtained \(X'\). The total weighted squared change is bounded,
\[
 \sum_{X_{ij}>0}(X'_{ij}-X_{ij})^2/X_{ij}
 \le 2q^2t+\sum_{\rm retained\ external}(Z-Y)^2/Y=O(1).
\]
Here \(1\le t\le B^{q^2}\), and the numerator of each summand is \(O(M+t^2)\).

At each selected vertex let \(r_i\) be one minus its new row or column sum. Then \(\|r\|_2=O(1)\) by the first cut bound and weighted Cauchy–Schwarz along each row and column. Also \(r_i\ge-2\eta\) since the old sums are \(1+o(1)\) and only the multipliers above one could increase them. A discarded arc could have taken substantial weight from one row, so a two-sided uniform smallness estimate would be unjustified.

On each selected internal graph let \(W_*\) be its symmetric weighted adjacency, \(D_*\) its degree diagonal, and \(b\) equal to \(r\) on the left and \(-r\) on the right. By the target divergence condition, \(\sum b_i=0\) in that part. Solve
\[
                     (D_*-W_*)p=b,\qquad p\perp\mathbf1 .
\]
The normalized gap and minimum degree give an unnormalized gap at least \(ag/4\) by weighted variance. Hence \(\|p\|_2=O(1)\). Since every internal edge weight is at most \(2\beta/n\) and row sums are bounded,
\[
             p_i=b_i/(D_*)_{ii}+O(n^{-1/2})
\]
uniformly, by Cauchy–Schwarz on \((W_*p)_i\). Multiply an internal edge from left \(i\) to right \(j\) by \(1+p_i-p_j\). The multiplier is at least \(1-8\eta/a-o(1)>0\), even with large positive residuals. The change adds exactly the required margins, with weighted squared cost \(p^T b=O(1)\) per part.

The resulting matrix \(Q\) is doubly stochastic, supported on \(X\), and satisfies
\[
 \sum Q_{ij}\log(Q_{ij}/X_{ij})
 \le m-\sum X_{ij}+\sum_{X_{ij}>0}(Q_{ij}-X_{ij})^2/X_{ij}=O(1)
\]
as an upper bound, using \(\log u\le u-1\) and interpreting zero terms by continuity.

## 6. From permanent to hafnian

For any doubly stochastic \(Q\) supported on a nonnegative square matrix \(X\), the weighted arithmetic–geometric mean inequality in each row gives
\[
 \inf_{x>0}\frac{\prod_i(Xx)_i}{\prod_j x_j}
     \ge\exp\left(-\sum Q_{ij}\log(Q_{ij}/X_{ij})\right).
\]
For strictly positive \(X\) this infimum is attained after imposing \(\prod x_j=1\), since the numerator tends to infinity if \(\max x_j\to\infty\). Differentiating in log coordinates gives a doubly stochastic scaling \(X_{ij}x_j/(Xx)_i\). Apply van der Waerden to the scaling and undo it. For zeros apply the positive result to \(X+\delta\mathbf1\mathbf1^T\) and let \(\delta\downarrow0\). This gives \(\operatorname{per}X\ge (m!/m^m)e^{-O(1)}\ge e^{-m-O(1)}\) on every good cut.

The number of balanced cuts is at least \(2^{2m}(n+1)^{-q^2}\), by the central binomial bound in each fine type. At least half are good. Summing \(\operatorname{per}(2A_{+,-})\) over **all** cuts with \(m\) plus labels gives \(4^m\operatorname{haf} A'\). Every perfect matching admits \(2^m\) orientations and each product gains another \(2^m\). Nonnegativity allows restriction to the good cuts, proving (1).

Deleting some pairs can be essential. Take two disconnected odd cliques, each of order \(n/2\) with equal off-diagonal weights \(1/(n/2-1)\), and mix with an arbitrarily small amount of the stochastic matrix of a bijective pairing between the cliques. For \(n\ge6\) and sufficiently small mixture weight the entry bound holds with \(\beta=3\). Every perfect matching uses a cross edge and the hafnian tends to zero at fixed \(n\).

## 7. Conditional transfer to a relative algorithm

Assume a deterministic additive scheme with error \(\tau e^{-d/2}\) and cost polynomial in the input length and \(1/\tau\) for symmetric nonnegative substochastic matrices of even order \(d\) with entries at most \(\beta/d\). All principal minors and entrywise truncations here satisfy those promises. The following reduction tolerates tiny positive entries of arbitrary bit length.

First, any such matrix \(H\) satisfies
\[
          \operatorname{haf}(H)\le C_\beta(d+1)^{\lceil\beta\rceil}e^{-d/2}.
\]
Indeed \(\operatorname{haf}(H)^2\le\operatorname{per}(H)\) by decomposing an ordered pair of matchings into doubled edges and alternating even cycles. On each cycle of length at least four the two alternations correspond to the two orientations, preserving weight by symmetry. Put \(k=\lfloor d/\beta\rfloor\) for \(d\ge2\beta\). Enlarge each row to sum one with cap \(1/k\), then maximize the permanent row by row at extreme points having \(k\) entries \(1/k\). For a zero-one support with \(k\) ones per row, the number of permitted permutations is at most \((k!)^{d/k}\). To see this in the positive-count case, reveal a uniform permitted permutation in independent uniform random row order. Conditional entropy at each row is at most the expected log number of free permitted columns. Given the permutation, that number at the row's reveal is uniform on \(1,\ldots,k\), by the relative order of the \(k\) rows using those columns. The entropy chain rule gives the bound. Finally \(\log(k!)\le k\log k-k+1+\log k\) and \(d/k\le2\beta\). Bounded smaller orders are absorbed in the constant.

Write \(h=\operatorname{haf}(A)\), \(K=K_\beta\), and \(w(S)=\prod_{ij\in S}A_{ij}\). For every positive-weight matching \(F\) covering all labels, (1) supplies a witness \(S\subset F\) with
\[
             w(S)\le c_\beta^{-1}(n+1)^{q^2} e^{n/2}h .             \tag{2}
\]
This follows by retaining all completions of \(S\) in the original matrix.

Choose a threshold \(0<\delta<1\) and call entries below it tiny. The weight of perfect matchings using more than \(K\) tiny edges is at most
\[
 C'_\beta (n+1)^{2K+2+q^2+\lceil\beta\rceil}\delta h.
\]
Indeed each positive such matching has a witness \(S\) and a disjoint additional tiny edge \(e\). Sum over all possible witness sets that satisfy (2) and over all such edges, using the upper bound above for the remaining minor. The ratio of exponential factors is at most \(e^{K+1}\). This argument only bounds the tails and needs no way to find witnesses. Take \(\delta\) small enough to make this bound at most \(\epsilon h/2\), with \(1/\delta\) polynomial in \(n,1/\epsilon\).

Enumerate all tiny partial matchings \(U\) of size at most \(K\), including the empty one. For each, multiply \(w(U)\) by the additive estimate for the remaining minor with **all tiny entries zeroed**. This partitions the other matchings by their exact tiny set. Take certified real estimates and replace each by its nonnegative lower endpoint, clipped at zero. This kills exact zeros and costs at most twice the additive error. For every contributing \(U\), a positive extension has a witness \(S\) satisfying \(w(S)\ge w(U)\delta^K\), since all edges outside \(U\) have weight at least \(\delta\) and weights are at most one. Consequently, by (2), the sum of approximation errors is at most
\[
       C''_\beta(n+1)^{2K+q^2}\delta^{-K}\tau h .
\]
Choose \(\tau\) with reciprocal polynomial in \(n,1/\epsilon\) to bound this by \(\epsilon h/2\). The construction returns zero on zero input hafnian and a relative approximation otherwise. It uses neither a lower bound on nonzero entries nor an algorithm to maximize the partition objective in Section 1. The implicit degrees and constants of the polynomial can be very large.
