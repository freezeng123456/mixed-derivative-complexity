# A sharp curvature threshold for outer derivative queries

Private proposed theorem, 13 December 2026. This is an oracle result about differentiation, conditional for its bit complexity on the [fixed-size coefficient algorithms](Composition.md). The central inputs are the [matching curvature estimate](Curvature.md), the [positive quadrature rule](LogSum.md) and the [point-query lower bounds](ConcaveBound.md). The query counts concern a single requested output. They give no lower bound on an algorithm supplied with a symbolic formula for the outer function.

The [independent audit](SharpReview.md) checks the original proof and gives uniform estimates approaching nine from both sides. See also [precedents and remaining distinctions](SharpPrior.md) and [algebraic and numerical tests](composition/README.md).

## The model and result

Use the two quadratic input classes of [Composition, §1](Composition.md), with total binary order \(n\), fixed marks \(b,h\), \(l=n-|b|\), and a known interval of positive jets \(G_j=g^{(j)}(c)\). The outer oracle recognizes zero and returns positive values to requested relative precision with binary exponents. For every consecutive triple of positive jets with \(j\ge1\) assume
\[
             G_{j-1}G_{j+1}\le(1+C/j)G_j^2                         \tag{1}
\]
for a fixed \(C\ge0\). The case \(j=1\) can be omitted because an interior triple of contributing indices always has \(j\ge2\). Put
\[
 p=\begin{cases}2&C<9,\\4&C=9,\end{cases}\qquad
 H=n^{1-1/p},\qquad
 T=\min\left\{n,\epsilon^{-1/2},
 H\left(1+\log_+\frac1{\epsilon H^2}\right)^{1/p}\right\}.
\]
Here \(\log_+ x=\max(0,\log x)\). For \(0\le C\le9\) and \(0<\epsilon\le1/8\) the worst-case deterministic number of outer queries to relative error \(\epsilon\) is
\[
                          \Theta_C(\log(2n)+T).                     \tag{2}
\]
Constants may also depend on the two input promises and the mark budget. Upper bounds use only precision proportional to \(\epsilon\) or coarser. Lower bounds already apply to the unmarked derivative of a function of one variable. The estimates count the worst case over allowed instances, including the unmarked derivative. All prescribed fixed-order coefficient gradients follow individually from the upper bound. Polynomially many such outputs preserve a polynomial bit bound when the point oracle is efficient.

For **every fixed \(C>9\)** the sharp deterministic order in the same point-query model is
\[
                     \Theta_C(\min\{n,\sqrt{n/\epsilon}\}).
\]
Indeed \(\Delta^2\log f_k\le C/j\le 2C/l\) by Newton alone, so [the estimate for positive second log differences](WeakSum.md) on the support gives the upper bound. The reverse bound follows from [the independent audit, §§1 and 5](SharpReview.md) by modifying all missed intervals. This stronger adversary can use a hidden table.

Even with a single hidden center, for every \(C>9\) relative error \(1/4\) can require \(\Omega_C(\sqrt{n/\log n})\) deterministic queries. [The hidden bump construction](CompositionCrit.md) gives this last assertion with strictly positive jets. It does not assume a computational hardness conjecture.

## 1. Where 9 enters

Remove impossible marks and handle bounded \(n\) directly. Use [equation (2) of the composition proof](Composition.md) to discard the known prefactor. We must sum \(f_k=m_k G_{l-k+h}\), where \(m_k\) is the weighted matching sum at size \(k\). Intersect the positive support intervals. Its endpoints require no outer queries. Write \(j=l-k+h\). In case 1 rescale the matching weights by \(1/\lambda\). In case 2 rescale them by \(1/(lw)\). These changes contribute geometric sequences in \(k\) and leave all second log differences unchanged. The surviving graph satisfies the respective [bulk estimate](Curvature.md) with fixed constants.

Use \(\Delta^2 y_k=y_{k-1}+y_{k+1}-2y_k\). For \(l/100\le k\le(1/2-1/100)l\),
\[
 \begin{split}
 \Delta^2\log f_k
 &\le-\frac1k-\frac4{l-2k}+\frac C{l-k}+\frac{B}{l^2}\\
 &=-\frac{9-C}{l-k}-
       \frac{(l-4k)^2}{k(l-2k)(l-k)}+\frac{B}{l^2}.                \tag{3}
 \end{split}
\]
The equality is exact. At either end Newton's inequalities give
\(\Delta^2\log m_k\le-1/(k+1)-1/(K-k+1)\), where \(K\le l/2\) is the maximum matching size. For \(l\ge100\) and \(k\) outside this middle interval, one denominator is at most \(l/50\), whereas \(C/j\le18/l\). Thus after increasing \(B\) to a fixed nonnegative integer and taking a small fixed \(a>0\), throughout the interior of the positive support we have
\[
       \Delta^2\log f_k\le B/l^2-
           a\,\frac{|k-l/4|^{p-2}}{l^{p-1}} .                    \tag{4}
\]
Use the constant one when \(p=2\). All constants can be chosen from the input promises. If \(C<9\) the constants can deteriorate as \(C\) approaches nine.

## 2. Computing an interval sum

For completeness here is a direct transfer of [the positive quadrature rule](LogSum.md). Put \(u_k=f_k e^{-B k^2/l^2}\). This sequence is log concave by (4). The known multiplier \(w_k=e^{B k^2/l^2}\) lies between one and \(W=e^B\). To approximate a sum over any subinterval to relative tolerance \(\rho\), apply the rule to \(u_k\) with internal tolerance a sufficiently small constant times \(\rho/W\). Use the resulting clipped piecewise linear interpolant, but sum it against \(w_k\).

The proof of the rule bounds the **sum of absolute pointwise errors** as well. Indeed the chord errors of each hinge in §3 have one sign throughout a cell, so the triangle inequality gives exactly the same bound. Dropped terms are nonnegative. Clipping, downward rounding and endpoint errors each decrease the interpolant pointwise. Multiplication by \(w_k\) therefore increases the absolute error bound by at most \(W\), and \(\sum w_k u_k\ge\sum u_k\). All search comparisons use \(u_k\), obtained as lower answers by multiplying with downward approximations of the known exponential.

To avoid enumerating a long interval, replace the multiplier by its positive Taylor sum to uniform absolute error \(O(\rho/W)\) on \([0,B]\). Its degree is \(O_B(1+\log(1/\rho))\). On each cell multiply that polynomial in \(k^2/l^2\) by the two linear endpoint weights and sum the powers of consecutive integers exactly. The usual triangular identity from \((k+1)^{j+1}-k^{j+1}\) suffices. The weights are nonnegative on the cell, and rational arithmetic has polynomial bit length. For example one can clear the common factorial, powers of \(l\), and the cell width before summing. The count is \(O_B(\log(2n)+\rho^{-1/2})\) point queries, also valid on a singleton or empty interval. Straight enumeration gives the competing bound \(n+1\).

## 3. The high-accuracy range

If \(\epsilon H^2\ge1\), use §2 directly. Otherwise find \(q\) with \(u_q\ge\max u/2\) by the recorded tercile search. There exist constants \(c_1,c_2>0\) such that for \(r\ge16\)
\[
   \sum_{|i-q|\ge r} f_i\ \le\
         c_1 e^{-c_2 r^p/n^{p-1}}\sum_i f_i .                       \tag{5}
\]
Here is the discrete proof. Let \(d=|i-q|\ge16\) and take the integer midpoint \(z\) a distance \(\lfloor d/2\rfloor\) from \(q\). At \(z\) the excess of \(\log u\) over its chord from \(q\) to \(i\) is a sum of the negative second differences at interior distances \(t\), with weights
\[
     \frac{\min(t,\lfloor d/2\rfloor)(d-\max(t,\lfloor d/2\rfloor))}{d}.
\]
This identity follows by checking the second difference and endpoints. The weights are at least \(d/16\) on the middle half. There the sum of \(|k-l/4|^{p-2}\) over the integer positions is at least a constant times \(d^{p-1}\), since a fixed fraction are at distance at least \(d/16\) from \(l/4\). By (4), \(u_i\le2u_z\exp(-c_2d^p/n^{p-1})\). Each midpoint has at most two preimages on each side. Restore the bounded multiplier to get (5).

Take \(r=O_C(H(1+\log(1/(\epsilon H^2)))^{1/p})\) sufficiently large to bound the two tails by \(\epsilon H^2\sum f_i\). Enumerate the central interval using point answers of relative error at most \(\epsilon/8\). Approximate each tail using §2 at relative tolerance \(1/(8H^2)\). The total error is at most \(\epsilon\sum f_i/4\) before rounding. This costs \(O_C(\log(2n)+r)\) queries. Choose the cheapest of this rule, §2 at the original tolerance and enumeration. Approximate powers of the integer \(n\) and logs in the cutoff by constant-factor rational bounds, rounding the radius upward. The prescribed prefactor and the remaining arithmetic fit the slack as in [Composition](Composition.md). This proves the upper bound of (2).

## 4. Realizing difficult sequences as outer derivatives

For a lower bound take \(P(z)=z+z^2/2\), \(b=h=0\) and \(d=1\). Then
\[
              m_k=\frac{n!}{2^k k!(n-2k)!}.
\]
Let \(c_0=\lfloor n/4\rfloor,\ x=k-c_0\), and restrict attention to \(|x|\le n/32\). On this band,
\[
 \log\frac{m_k^2}{m_{k-1}m_{k+1}}
 =\log(1+1/k)+\log\left(1+\frac{4t+2}{t(t-1)}\right),\quad t=n-2k .
\]
Using \((4t+2)/(t(t-1))=4/t+6/(t(t-1))\) and (3), this log is \(O(1/n)\). For \(C=9\) it exceeds \(\log(1+9/(n-k))\) by at most \(O(1/n^2+x^2/n^3)\). Choose a sufficiently large fixed integer \(A\). For large \(n\) take
\[
 D_k=(1-A/\lceil H^2\rceil)^{x^2}
 \begin{cases}
  1 & p=2,\\
  (1-A/n^3)^{x^4} & p=4.
 \end{cases}
\]
Thus \(0<D_k\le1\). Using \(\Delta^2 x^4=12x^2+2\) and \(\Delta^2 x^2=2\), the baseline \(G_{n-k}=D_k/m_k\) has log curvature at most \(\log(1+C/(n-k))-2/H^2\) throughout the band. For \(p=2\) this follows even at \(C=0\) by choosing \(A\) large. In both cases
\[
       D_k\ge\exp[-O_A((x/H)^2+(x/H)^p)],\qquad
       \sum_{|x|\le n/32}D_k=O_A(H).                              \tag{6}
\]
Every subinterval of the band may be used as the positive support by setting the other jets to zero. Any such finite jet is realized by the polynomial \(\sum_j G_j z^j/j!\). These formulas have efficient individual relative-value oracles using log factorials and binary powering in logs. The lower bound counts black-box queries even if an oracle can return values exactly.

Choose an interval around \(c_0\) of length \(\Theta_A(H)\) sufficiently short that \(D_k\in[0.99,1]\). For any positive log-concave sequence \(Y\) on it, multiply the baseline jets there by \(Y_k\). This preserves (1), and the target is exactly \(\sum_k D_kY_k\). In the [lower bound constructions](ConcaveBound.md), the logarithmic search adversary leaves a constant-factor mass separation, unaffected by these weights. The chord construction orders the two candidate sequences pointwise, so their difference in mass decreases by at most 1% while their larger mass cannot increase. It follows that
\[
             \Omega_C\big(\log(2n)+\min(H,\epsilon^{-1/2})\big)
\]
queries are necessary. The support is given to the algorithm. Each adversary can be used on an interval of a compatible length within a constant factor of \(H\).

## 5. Lower bound at very high precision

Put \(\eta=\epsilon H^2\). For \(\eta\) below a small fixed constant take the full band in §4. Answer according to the baseline. Consider all integer points \(|x|\le r\) with
\[
      r=\left\lfloor\min(n/32,\gamma H(\log(1/\eta))^{1/p})\right\rfloor
\]
for a sufficiently small fixed \(\gamma>0\). By (6) we have \(D_k\ge\sqrt\eta\) there. If fewer than \(r\) jets were queried, multiply every unqueried jet in that interval by \(1+1/(2H^2)\), or by \(1+1/(2\lceil H^2\rceil)\) for rational factors. The change in any second log difference is at most \(1/H^2\), so the slack in §4 suffices. Both oracles agree identically at all requested indices.

The mass difference divided by the baseline is at least a fixed positive constant times \(r\sqrt\eta/H^3\), hence at least a constant times \(\sqrt\eta/H^2\). For sufficiently small \(\eta\) this exceeds \(3\epsilon\), giving disjoint relative-error intervals. Thus \(\Omega_C(r)\) queries are necessary. When \(\eta\) lies between that fixed small constant and one, the bound from §4 already suffices up to a constant. This proves (2).

The worst-case lower examples may depend on the queries asked. They concern the stated point-value access model. The matching computation inside an upper-bound query and any reuse between different derivatives are separate issues.
