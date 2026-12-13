# Binary multiplicities with arbitrary nonnegative singleton weights

Private internal proof of a conditional reduction, 13 December 2026. The only algorithmic hypothesis is the expanded-order theorem **with singleton terms**, including a bounded number of prescribed deletions, relative error and exact zeros. A result for perfect matchings alone does not supply that hypothesis. The proof adapts the local estimate in [BinaryGraphAudit](BinaryGraphAudit.md).

The expanded hypothesis is supplied by the [positive integral reduction](LaguerReview.md), which uses [the additive theorem](NoGap.md) and the [deletion lemma](Graph.md). For each type give the repeated labels separate variables and substitute their sum for the type variable. Keep the diagonal of the resulting matrix in its row normalization **before** any deletions, even though a label cannot pair with itself in the squarefree derivative. [Independent check of this interface and the reduction](ErasureCrit.md) · [Numerical checks](monomer/README.md).

## Statement and normalization

Fix an integer \(\beta\ge1\) and a nonnegative integer \(s\). Let \(N\in\mathbb Z_{>0}^d\) be given in binary, \(n=\sum_iN_i\), and take rational \(Q=Q^\top\ge0\) entrywise and \(a\ge0\) with
\[
                 QN+a=\mathbf1,\qquad Q_{ij}\le\beta/n.
\]
Suppose the expanded-order algorithm works for each fixed entry-bound constant and deletion budget. Then all
\[
 T_b=\partial^N[z^b\exp(a^\top z+z^\top Qz/2)](0),\qquad |b|_1\le s,
\]
admit deterministic relative approximation with exact zeros in bit time polynomial in the input length and \(1/\epsilon\) for \(0<\epsilon<1\). Use a binary mantissa and exponent. No parity filter on \(n-|b|_1\) is valid in general. Return zero if \(b\nleq N\).

Take independent Poisson counts on singleton and pair columns \(I_e\) with rates
\[
       \lambda_i=a_iN_i,\qquad
       \lambda_{ij}=\frac{Q_{ij}N_iN_j}{1+\mathbf1_{i=j}}\quad(i\le j).
\]
A loop has column \(2e_i\). The random incidence vector \(Y\) has mean \(N\), and \(\ell=\sum_e\lambda_e=(n+a^\top N)/2\). Substituting \(z_i=N_i x_i\) gives
\[
          T_b=F_b P_b,\qquad
          F_b=e^\ell\prod_i N_i!\,N_i^{b_i-N_i},\qquad
          P_b=\Pr(Y=N-b).                                             \tag{1}
\]
In particular the factorial in \(F_b\) uses \(N_i\). An expanded algorithm returning the value after deleting specified labels gives \(\partial^{N-b}\exp(a^\top z+z^\top Qz/2)(0)\), which must be multiplied by \(\prod_i N_i!/(N_i-b_i)!\) to get \(T_b\).

## 1. Pinning and the scale choice

Put \(D=d+1,\ c=\lceil8\beta/3\rceil,\ \eta=\epsilon/100\). Let \(J=J(c)\ge1\) be the effective finite constant in §2. Use
\[
 u=\left\lceil 10^4(1+D+\beta+c+s+J)/\eta\right\rceil,\quad
 t_0=1,\quad t_{j+1}=(ut_j)^{32}\quad (0\le j\le 2c).
\]
For \(n<(ut_{2c+1})^{20}\) use the expanded algorithm directly. Otherwise at level \(t_j=t\) keep vertices with \(N_i\ge4Dt\), pair edges between them of rate at least \(t\), including loops, and singletons on retained vertices of rate at least \(t\). Call a connected component of the pair graph pinned if any retained singleton lies in it.

All anchors \(N_i\ge n/(8\beta d)\) survive at all levels. At each vertex the expected degree contributed by pair neighbors outside the anchors is at most \(N_i/8\). At an unpinned retained vertex the singleton and all subthreshold pairs together contribute at most \((d+2)t\le N_i/2\), counting the loop twice. Thus at least \(3N_i/8\) comes from strong pairs to anchors. Their neighboring anchors have combined multiplicity at least \(3n/(8\beta)\) by the entry bound. There are at most \(c\) unpinned components. Pinned components need no anchors and can be numerous.

As \(t\) increases, each unpinned component retains an anchor and has only unpinned descendants. Bipartite unpinned components have only bipartite unpinned descendants. Hence the number of unpinned components plus the number of bipartite unpinned components is nondecreasing and bounded by \(2c\). Choose consecutive levels \(W,H\) with equal sum. Then the unpinned components correspond bijectively with bipartiteness unchanged. No higher unpinned component can come from a lower pinned one. Tree signs on a surviving bipartite component agree up to one flip. Write
\[
           T=uW,\qquad H=T^{32},\qquad K=T^6,\qquad L=(uH)^{10}.
\]

The retained vertices at \(H\) form the core \(C\). The rest form the satellites \(S\), with \(\sum_{i\in S}N_i\le4D^2H\). The quotient of \(\mathbb Z^C\) by the lattice of strong columns is
\[
       G=\mathbb Z^p\oplus(\mathbb Z/2)^q
\]
with one signed unit coordinate for each unpinned bipartite component and one parity unit for each other unpinned component. A core unit has class \(g_i\) given by its side's signed unit, its parity unit, or **zero** in any pinned component. These classes agree at \(W,H\) on every vertex of \(C\).

Indeed choose a spanning tree per component. Elimination from the leaves solves a vector with tree columns precisely when the alternating signed sum is zero. For a pinned component take one strong singleton as an extra column and root the tree there. Its coefficient is the signed sum up to sign. For an unpinned nonbipartite component take a strong equal-color edge, possibly a loop, whose coefficient must be half that sum up to sign. This is integral exactly for even total. These columns give a lattice basis \(B\) with
\[
                 \|B^{-1}y\|_\infty\le2\|y\|_1
\]
on its real span, by subtracting the extra column contribution and taking signed subtree sums. This proof allows singleton-only components of size one.

## 2. Satellite choices and relative tails

Call all core-supported singleton or pair columns of class zero regular. Every other core-supported column has rate below \(W\) since a strong column at \(W\) would give a relation there. For each satellite group its core links and its own singleton by the class of the other endpoint, treating a singleton as an absent endpoint with class zero. Thus links to *all* pinned vertices and the satellite singleton belong to one group. Make a group of greatest total rate \(\mu_i\) the default, with endpoint class \(\gamma_i\). All terms outside the regular and default sets are exceptional.

The available groups contain at least \(7N_i/8\) expected slots since the anchors are in the core. Thus \(\mu_i\ge 7N_i/[8(2c+1)]\ge N_i/(4c)\). If \(N_i\ge4DW\), all its individual choices of rate at least \(W\) have the same class, the negative of its own class at \(W\). This includes any strong singleton. The total rate outside that group is at most \(DW\), and maximizing can only improve this bound. Smaller satellites cost at most \(4DW\) each. All satellite-satellite pairs together have rate at most \(\beta(4D^2H)^2/(2n)<1\). Including irregular core terms yields
\[
                       M=\sum_{e\ {\rm exceptional}}\lambda_e\le7D^2W.       \tag{2}
\]

Write \(X\) for the exceptional counts, \(D_i(X)=\sum_e I_{ie}X_e\) their incident degrees, and \(m_i=N_i-b_i-D_i(X)\) for satellites. Define \(\tau(i)=g_i\) in \(C\) and \(\tau(i)=-\gamma_i\) in \(S\). Set \(v_e=\sum_i I_{ie}\tau(i)\). Call \(X\) admissible if supported on positive rates, all \(m_i\ge0\), and
\[
              \sum_e X_ev_e=z:=\sum_i(N_i-b_i)\tau(i)\quad\text{in }G.      \tag{3}
\]
Regular and default columns have zero image. Given the default totals \(m_i\), every allocation therefore leaves a target in the regular lattice exactly when (3) holds. Core capacities are addressed in §3. By balance in the free coordinates, \(\|z_{\rm free}\|_1\le2M+s\). Put
\[
 w(X)=\prod_{e\ {\rm exceptional}}\Pr(\operatorname{Pois}(\lambda_e)=X_e)
       \prod_{i\in S}\Pr(\operatorname{Pois}(\mu_i)=m_i),\qquad
 Z=\sum_{\substack{X\ {\rm admissible}\\|X|_1\le K}}w(X).
\]

Every admissible \(X\) contains an admissible \(R\le X\) of size at most \(J(1+M+s)\). Group by the finitely many possible \(v_e\), retain one from each odd group, and pair the rest within groups to kill parity. The free sum of the pairs has norm at most \(2M+s+O_c(1)\). Choose a minimum subcollection realizing this sum. It has no nonempty zero-sum subcollection. For each subset of the finite list of pair vectors with zero in its convex hull, clear denominators of a rational convex representation of zero. Choose an integer bound on all resulting multiplicities. Vectors occurring at least that many times in the minimum subcollection have convex hull avoiding zero. If any occur, a linear functional taking value at least one on them exists by separation, with norm bounded over the finitely many possible subsets. The lower multiplicities have bounded total contribution. Applying the functional bounds the number of remaining pairs by \(O_c(1+M+s)\), also immediate if there are no high multiplicities. This gives an effective \(J\) by finite enumeration and rational linear feasibility. Satellite capacities improve on passing to \(R\).

For \(Y_*=X-R\), cancelling factorials and using \(N_i/\mu_i\le4c\) at each released satellite slot gives
\[
 \frac{w(X)}{w(R)}\le\prod_e\frac{((4c)^2\lambda_e)^{Y_{*,e}}}{Y_{*,e}!}.
\]
Choose one witness for each \(X\). Its size is below \(K/2\). Sum over witnesses and all remainders and apply the exponential bound at one to get
\[
           \sum_{\substack{X\ {\rm admissible}\\|X|_1>K}}w(X)
           \le Z\exp[-K/2+e(4c)^2M]\le Ze^{-K/3}.                       \tag{4}
\]
In particular there is no lower bound assumption on a forced singleton or pair weight.

## 3. Local mass in the original core

Conditionally on their totals, defaults at \(i\) make \(m_i\) independent draws of a core incidence \(E_i\), with probabilities given by individual rates divided by \(\mu_i\). A link to \(j\) draws \(e_j\) and a singleton draws the actual vector \(0\). Choose any possible outcome \(f_i\). Then
\[
      U_i=B^{-1}(E_i-f_i),\qquad h_e=B^{-1}(I_e|_C)\quad(e\text{ regular})
\]
are integral vectors of infinity norm at most four, even when a draw can choose between a singleton and vertices in different pinned components. Let \(r\) be the number of basis columns. Given admissible \(X\) and the default totals, the remaining probability \(P_C(X)\) is the mass of the sum of regular Poisson counts times \(h_e\) and the independent copies of \(U_i\) at
\[
       z_X=B^{-1}\left(N_C-b_C-D_C(X)-\sum_{i\in S}m_i f_i\right).
\]
This target is integral by (3). Define
\[
 \begin{aligned}
 V_i&=\operatorname{Cov}(U_i),\quad
 S_0=\sum_{\rm regular}\lambda_e h_eh_e^\top,\quad
 S_X=S_0+\sum_{i\in S}m_iV_i,\quad
 S_*=S_0+\sum_{i\in S}\mu_iV_i,\\
 L_0&=(2\pi)^{-r/2}(\det S_*)^{-1/2}.
 \end{aligned}
\]
Only at the replacement stage may one forget the endpoint differences in the zero class. Here the covariance includes them. The basis rates yield \(S_0\succeq HI\). Since \(\|V_i\|\le16D\), both \(S_X,S_*\) lie between \(S_0\) and \((1+64D^3)S_0\). If \(|X|_1\le K\), put \(A=s+2(M+K)\). Then \(\sum_i|m_i-\mu_i|\le A\), \(\|S_X-S_*\|\le16DA\) and the log determinants differ by at most \(16D^2A/H\). The target differs from the conditional mean by at most \(4\sqrt D\,A\) in Euclidean norm. Indeed before changing basis the difference is
\[
         -b_C+D_C(\lambda-X)+\sum_{i\in S}(\mu_i-m_i)\mathbb E E_i
\]
of one-norm at most \(2A\), with \(\lambda\) restricted to exceptional columns.

Here are details of the uniform estimate
\[
    P_C(X)\le (100D)^{4D}L_0,\qquad
    P_C(X)=(1\pm\eta)L_0\quad(|X|_1\le K).                              \tag{5}
\]
Use the centered characteristic function \(\phi\) in the cube \([-\pi,\pi]^r\) with measure \(d\theta_0=(2\pi)^{-r}d\theta\). Take an independent \(r\)-tuple of regular columns of maximum rate product \(P\). The integer matrix of this tuple induces a surjection of the torus preserving uniform measure. Retaining its factors, using \(1-\cos x\ge2x^2/\pi^2\) on the interval and integrating a Gaussian gives
\[
       \int|\phi|^{1/2}d\theta_0\le P^{-1/2}\le(100D)^{4D}L_0.
\]
Indeed at most \(D^2\) columns enter \(S_0\). Cauchy–Binet and the column norm bound give \(\det S_0\le(16D^3)^r P\). Fourier inversion proves the first bound in (5).

Outside \(\|\theta\|_2\le1/(1000\sqrt D)\), the basis factors give \(|\phi|^{1/2}\le\exp[-H/(10^6\pi^2D)]\). Inside, with \(q=\theta^\top S_X\theta\), the centered logarithm is \(-q/2\) up to \(100\sqrt D\,\|\theta\|_2 q\). For Poisson terms this follows from the cubic exponential remainder. A centered categorical phase has absolute value at most \(h=8\sqrt D\,\|\theta\|_2\), so its characteristic function differs from one minus half its variance by at most \(h/6\) times the variance. The logarithm costs at most another \(2h^2\) times the variance. Thus for \(q>T^4\) inside the ball, \(|\phi|^{1/2}\le e^{-T^4/8}\). Each suppression times the integral of the other half bounds the two tails together by \(\eta L_0/10\).

On \(q\le T^4\) one has \(\|\theta\|_2\le T^{-14}\), and for \(|X|_1\le K\) the log error including the target phase is at most
\[
        100\sqrt D\, T^{-10}+4\sqrt D\, A T^{-14}<\eta/100.
\]
The fraction of the full Gaussian integral omitted is at most \(2^{r/2}e^{-T^4/4}\) by the exponential moment. Integrating and using the determinant comparison gives (5), including positivity of every retained admissible target. From (4) and (5),
\[
                      P_b=(1\pm2\eta)L_0 Z.                            \tag{6}
\]

## 4. Erasing pinned vertices and restoring balance

Retain satellites individually and introduce one new vertex type per **nonzero** core class. Discard regular terms. In every other column erase pinned core endpoints and replace each remaining core endpoint by its class. In particular a pair meeting one erased endpoint becomes a singleton. No such column disappears entirely since a term supported only on pinned vertices was regular. Sum coincident rates. For analysis keep their original independent labels. This reproduces exactly the same \(X,m_i,w(X),Z\) when conditioning, by additivity of independent Poisson variables. Each default now supplies a deterministic class endpoint, or none for class zero.

For a nonzero class \(g\) let \(u_g\) be the incident mean from the retained terms and \(C_g=\sum_{i:g_i=g}N_i\). For each opposite pair of classes choose \(L_j\in[L,L+1)\) so \(L_j+u_g\) is integral. This works for both because \(C_g-u_g=C_{-g}-u_{-g}\) is the original regular rate across the pair. Add a pair of rate \(L_j\) between them. For a parity class choose \(L_j\in[L,L+2)\) so \(L_j+u_g\) is integral and congruent to \(C_g\bmod2\), and add a loop of rate \(L_j/2\). Set
\[
   N'_g=L_j+u_g,\quad b'_g=\sum_{i:g_i=g}b_i,\qquad
   N'_i=N_i,\quad b'_i=b_i\quad(i\in S).
\]
Markers on erased vertices need no replacement. They have zero quotient and their bounded displacement was covered in (5). Their contribution to (1) remains in the original prefactor.

Given the exceptional counts and default totals, the residual degrees are equal across opposite classes and even in each parity class precisely under (3). Each new Poisson count must be this common residual degree or half the even residual degree. For \(|X|_1\le K\) the count differs from its mean \(\nu_j=L_j\) or \(L_j/2\) by at most \(2A\), using the same incidence subtraction as in §3. It is nonnegative. Write \(L_1=\prod_j(2\pi\nu_j)^{-1/2}\). Stirling's bounds give absolute log error at most \(4(1+|k-\nu_j|^2)/\nu_j\) against the corresponding Gaussian factor when \(|k-\nu_j|\le\nu_j/2\), by expanding \(k\log(k/\nu_j)-k+\nu_j\) and the log prefactor. Thus the joint mass is \((1\pm\eta)L_1\) for retained \(X\), since \(8c(1+4A^2)/L<\eta/2\). At arbitrary counts it is at most \(2^c L_1\) from the Poisson modes, taking impossible counts to have mass zero. Equation (4) gives
\[
                       P'_{b'}=(1\pm2\eta)L_1 Z.                      \tag{7}
\]
If there are no nonzero core classes, the product is one and all retained terms are on satellites. For an empty replacement use \(P'_{b'}=F'_{b'}=T'_{b'}=1\). Equations (6) and (7) imply exact equivalence of zeros.

Invert the rates with the new multiplicities, using \(a'_i=\lambda'_i/N'_i\) and \(Q'_{ij}=(1+\mathbf1_{i=j})\lambda'_{ij}/(N'_iN'_j)\). Then \(Q'N'+a'=\mathbf1\). The total \(n'\le(2c+1)L\le n\) follows from \(\sum_g u_g\le4D^2H+2M\). Satellite pair entries are unchanged. Satellite-to-class entries are at most \(1/L\) by the satellite degree, regular class entries at most \(1/L\), and exceptional class pair entries at most \(2M/L^2\). A regular class pair cannot merge with an exceptional pair since their quotient images differ. Hence the expanded theorem applies with fixed bound \(\beta+2c+2\) for nonempty replacements, including when all remaining terms are singletons.

## 5. Recovery and complexity

Use the expanded approximation at tolerance \(\eta\), converting deletions to markers if needed, and return
\[
                 \widehat T_b=\widehat T'_{b'}\,
                             \frac{F_b}{F'_{b'}}\,\frac{L_0}{L_1}.
\]
Compute \(F'_{b'}\) with the replacement's own total rate in (1). The two relative factors from (6) and (7), the expanded error and a further relative error \(\eta\) in computing the scalars give error below \(\epsilon\). Ambient derivatives with respect to a linear coefficient use \(b=e_i\), to an off-diagonal symmetric parameter \(b=e_i+e_j\), and to a diagonal parameter \(b=2e_i\) with an additional factor \(1/2\). This includes derivatives at zero weights.

All thresholds have polynomial magnitude in \(d,1/\epsilon\) for fixed \(\beta,s\). Rational rate aggregation, basis construction, endpoint covariances, determinant evaluation and adjusted means use polynomial bit length, by denominator clearing and minor bounds. Neither the exceptional sum nor the maximizing tuple in §3 is enumerated. There are polynomially many markers sharing the replacement and determinants. For the two prefactors use exact factorials up to \(1000(D+2c)/\eta\) and the first Stirling log formula above it, with total remainder below \(\eta/100\). Compute logs with absolute precision \(O(\eta/[(n+n'+1)(D+2c)])\) with a sufficiently small constant, using binary range reduction and the convergent atanh series on reduced arguments. All precision lengths are polynomial in the input and \(\log(1/\epsilon)\). An integer within one of the estimated base-two logarithm gives a binary exponent, leaving a bounded remainder to exponentiate. This bit model gives no claim of stable fixed-precision arithmetic or practical speed.

## 6. Two checks on the endpoints

**A zero quotient class with nonzero conditional variance.** For \(\beta=2\), take the first adjacent levels \(W=1,H=u^{32}\) and an integer \(m\) sufficiently large for the binary branch. Use only rates
\[
    \lambda_{12}=m,\qquad \lambda_1=H,\qquad
    \lambda_{13}=H,\qquad \lambda_3=H .
\]
Then \(N=(m+2H,m,2H)\), \(Q_{12}=2/n\), \(Q_{13}=1/n\). All components are pinned at both levels, and type 3 is a satellite at \(H\). At \(b=0\) the exact probability is
\[
 \Pr(\operatorname{Pois}(2H)=2H)
 \Pr(\operatorname{Pois}(m)=m)
 \Pr(\operatorname{Pois}(H)+\operatorname{Bin}(2H,1/2)=2H),
\]
using independent variables in the last factor. Conditioning on the satellite total gives the binomial. In basis \(e_1+e_2,e_1\), \(S_*=\operatorname{diag}(m,3H/2)\). Merging the singleton with the link before computing this covariance would replace \(3H/2\) by \(H\), overestimating the leading probability by \(\sqrt{3/2}\). The last probability is asymptotic to \((3\pi H)^{-1/2}\) directly by Fourier inversion. With frequency \(x/\sqrt H\), the centered characteristic function tends to \(e^{-3x^2/4}\) and is dominated on the expanding integration interval by \(e^{-2x^2/\pi^2}\) from the Poisson factor.

**A forced tiny singleton.** For one large odd order \(N=n\) and rational \(0\le\delta<1\), take \(\lambda_1=\delta\), \(\lambda_{11}=(n-\delta)/2\). Then \(a_1=\delta/n\), \(Q_{11}=(n-\delta)/n^2\). The strong quotient is parity. The undeleted probability requires an odd singleton count and is positive exactly when \(\delta>0\). With one deletion it requires an even count and remains positive at \(\delta=0\). In the replacement the singleton survives at its original rate and the reservoir order is odd. Both assertions are preserved without dividing by the undeleted value.
