# Mixed derivatives at binary orders without a singular value gap

Private proposed theorem, 13 December 2026. This argument compresses a large repeated matching problem to one of polynomial expanded order. It uses [relative approximation for expanded nonnegative matrices](Graph.md), including a fixed number of vertex deletions. The analytic part below is a lattice estimate with elementary Fourier bounds. All constants can depend on the fixed entry bound and the allowed number of insertions. No claim of practical speed.

## Theorem

Let \(N\in\mathbb Z_{>0}^d\) be supplied in binary, \(n=\sum N_i\), and let \(Q=Q^\top\) have nonnegative rational entries with
\[
                     Q N=\mathbf1,\qquad \max Q_{ij}\le\beta/n
\]
for fixed \(\beta\). For any fixed \(b_0\), all
\[
 T_b=\partial^N\big[z^b\exp(z^\top Qz/2)\big](0),
                         \qquad |b|\le b_0,
\]
can be approximated deterministically within relative error \(\epsilon\in(0,1)\), preserving exact zeros, in bit time polynomial in the input length and \(1/\epsilon\). Use a binary mantissa and exponent. This includes ordinary coefficient gradients. For \(n\) even multiply the value and the degree-two insertions by \((n/2)!\) to obtain the corresponding derivative of the ordinary quadratic power and its monomial coefficient gradients. A diagonal matrix parameter has an additional factor \(1/2\). A known positive diagonal rescaling is admissible by the monomial change of variables. Arbitrary unbalanced data are outside the statement.

Remove impossible \(b\) and odd \(n-|b|\) first. A matrix of polynomial total order can be expanded directly. For odd total \(n\) and an odd marker, the [expanded proof](Graph.md) also applies. Its partition uses no parity of the original order. Perform the prescribed deletions before choosing the matching in §2, leaving even order. The same reasoning applies to any reduced instance below.

## 1. Exact probability representation

Write \(a=e_i+e_j\) for an unordered pair, allowing a loop \(2e_i\). Take independent Poisson counts with rates
\[
                 \lambda_{ij}=Q_{ij}N_iN_j/(1+\mathbf1_{i=j}).
\]
Let \(Y\) be the sum of the counts times their columns \(a\). The mean is \(N\), and the total rate is \(n/2\). By scaling the exponential generating function,
\[
            T_b=N!\,e^{n/2}N^{b-N}\Pr(Y=N-b).                        \tag{1}
\]
Here \(N!=\prod N_i!\). All combinatorial conventions, including the two occurrences at a loop, are contained in (1). The same prefactor applies when \(b\) uses a coordinate of order one.

Use an internal tolerance \(\rho=\epsilon/100\), decreased by another absolute constant if needed. Scales below are polynomial in \(d,1/\rho\) for fixed \(\beta,b_0\). Whenever \(n\) is below a stated polynomial threshold use [the expanded algorithm](Graph.md).

## 2. Finding a stable lattice

For threshold \(t\ge1\) take the graph on \(V_t=\{i:N_i\ge4dt\}\) using edges of rate at least \(t\) between its vertices. Include loops. The anchors are the types with \(N_i\ge n/(8\beta d)\). They contain all but \(n/(8\beta)\) of the labels. We will use only thresholds for which all anchors lie in \(V_t\). Every vertex of \(V_t\) has a threshold edge to an anchor. Indeed at most \(N_i/8\) of its expected incident degree goes outside the anchors, and edges of rate less than \(t\) account for at most \(2dt\le N_i/2\). The remaining incident mass implies that its component contains anchor types of combined size at least \(3n/(8\beta)\), by the entry bound. Thus there are at most \(c_\beta=\lceil8\beta/3\rceil\) components.

The integer span of the columns in a connected component is determined by its bipartition or its odd cycle. On a bipartite component the sums of the two sides must agree. On any other component the total must be even. For a basis use the columns of a spanning tree, and in a nonbipartite component add one edge joining equal tree colors, possibly a loop. Indeed elimination on a tree leaves only the alternating sum at the root. The additional edge changes that sum by two up to sign. This also proves that the coordinates of every basis inverse on the span are signed sums with bounded coefficients, as each subtree contributes its alternating sum and the additional edge is solved first. In particular every incidence vector in the lattice or difference of two equivalent unit vectors has basis coordinates bounded by an absolute constant per coordinate.

Choose \(W,H\) with \(H\) a sufficiently large fixed polynomial in \(d,W,1/\rho\), \(H>W\), such that the two graphs give identical connectivity and bipartition data on anchors. Paths through nonanchors are allowed. This compares the lattices **intersected with the anchor-supported subspace**. Start at \(W=1\) and use adjacent levels of the polynomial iteration. On lowering the threshold, anchored components can only merge, and a bipartition can only be lost within an unmerged component. The labels of two sides within an unchanged bipartite component are determined up to exchange. There are at most \(2c_\beta\) strict changes. Taking \(2c_\beta+2\) adjacent intervals suffices. All levels are still polynomial at fixed \(\beta\). Use the largest level to set all preliminary lower bounds on \(n\), including \(\beta(4dH)^2/n<1\).

## 3. Regular edges and exceptions

Use \(V=V_H\) as the core. Call the other types satellites. Let \(\Lambda\) be the lattice in the core from threshold \(H\). Write \(\pi\) for the quotient map. There is a signed integer coordinate for each bipartite component and a parity coordinate for every other one. A core label has class \(+e_j,-e_j\) or a single parity unit. Equivalence means equality of these classes.

* Inside the core keep as regular **all** edges with column in \(\Lambda\). Every other edge there has rate below \(W\), since adding it at level \(W\) would change the anchor data.
* For each satellite take all its links to one core class as default, choosing a class of greatest total rate \(\mu_i\). This satisfies \(\mu_i\ge c N_i\) for fixed \(c>0\) by the anchor mass and the bounded number of classes. Denote this class by \(\gamma_i\) and the distribution of its individual endpoints by \(p_i\).
* All remaining edges are exceptional. Their total rate \(M\) is \(O_\beta(d^2 W)\). In fact a satellite in \(V_W\) can have rates at least \(W\) to only one class, or an anchor connection or bipartition would change. Even if a different class wins the default selection, the total rate outside the chosen class is at most \(dW\). Satellites outside \(V_W\) have total degree below \(4dW\) each. Satellite-satellite rates are below one.

Let \(X\) be the exceptional counts and \(d_i(X)\) their incident degrees. After prescribing \(b\), the remaining satellite totals are \(m_i=N_i-b_i-d_i(X)\). Only nonnegative \(m_i\) are allowed. The exceptional weight is
\[
 w_b(X)=\prod_{a\ {\rm exceptional}}\Pr\{\operatorname{Poi}(\lambda_a)=X_a\}
                  \prod_{i\notin V}\Pr\{\operatorname{Poi}(\mu_i)=m_i\}.
\]
Conditional on these totals the default endpoints are \(m_i\) independent draws from \(p_i\). The required quotient test is
\[
              \pi(N_V-b_V-d_V(X))=\sum_{i\notin V} m_i\gamma_i.          \tag{2}
\]
Call \(X\) admissible if \(w_b(X)>0\), all satellite totals are nonnegative and (2) holds. The test includes no bound on the remaining core coordinates. That issue is resolved below for the retained range.

## 4. Relative tails, including arbitrarily small rates

Put \(Z_b=\sum_{X\ {\rm admissible}}w_b(X)\). There is a constant \(C\) such that, for \(k\ge C(1+M+b_0)\),
\[
       \sum_{\substack{X\ {\rm admissible}\\ |X|>k}}w_b(X)
                         \le e^{C(1+M+b_0)-k} Z_b.                      \tag{3}
\]
Indeed each exceptional edge has a bounded quotient column \(\pi(a_V)-\sum_{i\notin V}a_i\gamma_i\). The integer part of the required right side has norm \(O(M+b_0)\), by taking expectations at the original balance. The group has bounded dimension. From any admissible \(X\) keep a submultiset \(R\le X\) of size \(O(1+M+b_0)\) with the same quotient sum. Group by quotient column, keep the odd remainders, and use pairs to solve the remaining integer sum. The finite zero-sum argument in [Graph, §2](Graph.md) has a linear bound in the norm of the sum, since the separating functionals come from a fixed finite list. All parity coordinates are preserved by taking pairs. The satellite constraints only improve on reducing \(X\).

Writing \(Y=X-R\), the Poisson ratios give
\[
        w_b(X)/w_b(R)\le\prod_a (c^{-2}\lambda_a)^{Y_a}/Y_a!.
\]
This uses \(N_i/\mu_i\le c^{-1}\) at each satellite slot. Sum over possible \(R\) and over all \(Y\) with the exponential Markov bound at one to obtain (3). No lower bound on \(Z_b\) enters this comparison.

## 5. A local lattice estimate in the core

Use the basis above to express the core columns of the regular Poisson variables as integer vectors \(u_a\in\mathbb Z^r\). Subtract one fixed endpoint from each default draw before taking coordinates. The resulting jumps \(U_i\) are integral because all its alternatives have the same class. All these vectors have Euclidean norm \(O(\sqrt d)\). Take
\[
 B=\sum_{\rm regular}\lambda_a u_a u_a^\top,\qquad
 \Sigma=B+\sum_{i\notin V} N_i\operatorname{Cov}(U_i),\qquad
 L_0=(2\pi)^{-r/2}(\det\Sigma)^{-1/2}.
\]
The basis columns themselves have rate at least \(H\), so \(B\succeq HI\). The total satellite population is at most \(4d^2H\). Thus \(\Sigma\preceq(1+C d^3)B\). Conditional on an admissible \(X\), the probability \(P_b(X)\) of the remaining core event satisfies
\[
        P_b(X)\le e^{O_\beta(d\log(2d))}L_0,\qquad
        P_b(X)=(1\pm\rho)L_0\quad\text{for }|X|\le k.                 \tag{4}
\]
The second estimate requires \(H\) sufficiently large polynomially in \(d,k,1/\rho\), with \(k\ge1+M+b_0\). The target in basis coordinates is integral by (2). Its displacement from the conditional mean has norm \(O(\sqrt d\,k)\) by the original balance and the bounded basis map, since only \(O(k)\) expected or actual incidences and default totals change. The true covariance differs from \(\Sigma\) by \(O(dk)\) in operator norm.

Here is a Fourier proof that avoids any upper bound on \(n/H\). In the cube \([-\pi,\pi]^r\) use the modulus bound from the Poisson terms
\[
       \exp\big(-c_0\sum_a \lambda_a
                        \operatorname{dist}(u_a^\top t,2\pi\mathbb Z)^2\big).
\]
On a ball of radius \(c_1/\sqrt d\) no phases wrap, and this is at most \(e^{-c_0 t^\top B t}\). Outside that ball the basis columns alone pay \(e^{-c H/d}\) using half the exponent. For the other half partition by the nearest multiples for each regular column. There are at most \((C d)^{d(d+1)/2}\) assignments. On each, complete the square with Hessian proportional to \(B\) and extend the integral to all space, giving at most \(C^r/\sqrt{\det B}\). This bounds the outer contribution by \(\rho L_0/10\) once \(H\) is a sufficiently large polynomial. It also gives the first estimate on combining with the inner Gaussian bound. The argument includes all possible exact periodicities because the lattice basis was chosen from the strong columns.

For the central approximation restrict next to \(\|\Sigma^{1/2}t\|\le R\) with \(R\) sufficiently large polynomially in \(d,1/\rho\). The rest of the unwrapped ball costs at most \(\rho L_0/10\) by the preceding Gaussian bound and \(\Sigma\preceq(1+C d^3)B\). The same holds for the omitted standard Gaussian. On this ellipsoid the log characteristic function after subtracting the target phase is \(-t^\top\Sigma t/2\) up to a uniform error
\[
 O\left(\frac{\sqrt d\,k R}{\sqrt H}
           +\frac{dk R^2}{H}+\frac{\sqrt d\,R^3}{\sqrt H}\right).
\]
For the cubic remainder bound the largest phase by \(C\sqrt d\,R/\sqrt H\) and sum the variances. For a centered categorical variable of modulus at most \(a<1/4\) in the phase, its log differs from minus half the variance by at most \(C a\) times the variance, by expanding the exponential and then the logarithm. This proves (4) by integration. It implies positivity at every retained admissible target, even though (2) by itself is only necessary.

Choose \(k=C_\beta(1+d^2W+b_0+d\log(2d)+\log(1/\rho))\) sufficiently large that (3) times the first factor in (4) costs at most \(\rho\). Then choose the polynomial \(H=H(d,W,1/\rho)\) in §2 to meet the displayed conditions. This order of choices is possible because the bound on \(M\) uses \(W\) alone. We have proved
\[
                     \Pr(Y=N-b)=(1\pm 3\rho)L_0 Z_b .                 \tag{5}
\]

## 6. A polynomial-size replacement

The sum \(Z_b\) itself could be expensive to enumerate. Replace all core labels of each class by one new type. Keep every satellite with its original order. Map every nonregular rate to the corresponding pair of new types, summing coincidences. This keeps the exceptional Poisson law after aggregation and the satellite default totals. Every default class corresponds to just one type. Different exceptional edges with the same image have identical quotient and satellite effects. No default edge merges with an exceptional one.

For each bipartite component add an internal edge of rate \(R_c\) between its two new types. For a nonbipartite component add a loop of rate \(R_c/2\). In both cases choose \(R_c\in[R,R+2]\) so the resulting mean orders \(N'_g=R_c+u_g\) are integers, where \(u_g\) is the expected nonregular incidence in class \(g\). In a bipartite component \(u_+-u_-\) is the original integral count difference, since regular edges use one slot on each side. In a nonbipartite component choose the parity of \(N'_g\) to match the original component total. Both choices are therefore possible. Prescribe \(b'_g\) as the original total marker count in the class and leave the satellite markers unchanged. The remaining quotient constraint is exactly (2).

Take an integer \(R\) much larger than \((1+d^2H+k+b_0)^2/\rho\), polynomial in these quantities. For \(|X|\le k\) the required background counts differ from their means by at most \(C(d^2H+k+b_0)\). On an admissible event, each is a nonnegative integer. Stirling's formula for a single Poisson atom, or a direct factorial ratio from its mode, gives for their joint mass
\[
        (1\pm\rho)L_1,\qquad
        L_1=\prod_{c\ {\rm bipartite}}(2\pi R_c)^{-1/2}
             \prod_{c\ {\rm other}}(\pi R_c)^{-1/2}.
\]
There are only \(O_\beta(1)\) components. For arbitrary \(X\) the same product is at most \(C_\beta L_1\) by the modal upper bound, taking impossible counts to give zero. Increase \(k\)'s constant for (3) accordingly. Thus the replacement probability satisfies
\[
             \Pr(Y'=N'-b')=(1\pm3\rho)L_1 Z_b.                       \tag{6}
\]
In particular both probabilities are zero together.

Use \(Q'_{ij}=(1+\mathbf1_{i=j})\lambda'_{ij}/(N'_i N'_j)\). The new mean equations give \(Q'N'=\mathbf1\). Its order \(n'\) is \(O_\beta(R)\), and \(\max Q'_{ij}=O_\beta(1/n')\). Indeed core-core rates are \(O_\beta(R)\), a satellite-core rate is at most the satellite order, and the old satellite-satellite entries are unchanged. Impose \(n\ge R\) in the preliminary size test. This costs only a polynomial threshold even at the last possible scale. All new orders have polynomial magnitude. The expanded algorithm therefore applies, including the fixed markers. Unlike truncating the rare-event table outright, this procedure computes every remaining satellite constraint in one ordinary matching problem.

## 7. Recovery and bit complexity

Compute the normalized probabilities in (6) from the expanded derivative and (1) for the replacement. Multiply by \(L_0/L_1\) and the original prefactor in (1). Approximate the expanded result and scalar factors to relative error \(\rho\) each. Equations (5)–(6) leave enough error margin. Large factorials and powers are evaluated on logarithmic scales as in [PerfectAlgorithm](PerfectAlgorithm.md). The rational covariance, the basis and its determinant require only bit lengths polynomial in the original input length and precision, by rational arithmetic and determinant bounds. The replacement uses only sums, products, comparisons and rounding rational means to integers of the required parity. All adjustment constants are effective by the inequalities above. Their dependence on \(\beta\) can be very large.

The number of scale comparisons is bounded independently of \(d\) and the orders. The largest polynomial threshold can be formed before examining the instance. For smaller \(n\) direct expansion costs polynomial time in \(d,1/\epsilon\) under that threshold. For larger \(n\) all replacements have polynomial total order. The number of marker choices is polynomial for fixed \(b_0\), and all use the same replacement and determinant. Each feasible raw derivative is approximated separately, with no relative accuracy guarantee for arbitrary signed combinations.
