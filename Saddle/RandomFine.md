# Randomized accuracy lower bounds at and below nine

Private internal argument, 13 December 2026. This proves the lower half of the variable-accuracy conjecture for the growing quadratic classes of *Threshold*, §6. Both classes contain the same scalar hard instance. No external review is claimed.

**Claim.** Fix \(0\le C\le9\). Set \(p=2\) for \(C<9\), \(p=4\) for \(C=9\), \(H=n^{1-1/p}\), and \(\eta=\epsilon H^{5/2}\). For every integer \(n\ge1\) and \(0<\epsilon\le1/4\), take \(P(z)=z+z^2/2\), \(c=0\) and the unmarked \(n\)-th derivative of \(g(P(z))\) at zero. The jets \(G_j=g^{(j)}(0)\) are positive on the entire disclosed interval \(0\le j\le n\) and satisfy
\[
   G_{j-1}G_{j+1}\le(1+C/j)G_j^2\qquad (1\le j<n).
\]
Access is by individual jet values. Even with exact replies and free computation, an adaptive randomized algorithm attaining relative error at most \(\epsilon\) with probability at least \(2/3\) on **each** input has worst-case expected query count
\[
 \Omega_C\!\left(\log(2n)+
 \min\left\{ n,\ \epsilon^{-2/5},\
 H\left(1+\log_+\frac1\eta\right)^{1/p}\right\}\right).
 \tag{1}
\]
Here \(\log_+x=\max(0,\log x)\). One may require exact dyadic values with \(O(\log(2n))\) bits each for mantissa and signed exponent. The accuracy examples use a hidden table of independent bits. They do not give this lower bound with a short private seed. Every input is realized by the polynomial \(\sum_{j=0}^n G_j t^j/j!\).

## 1. Conditional uncertainty after adaptive sampling

Suppose \(M\ge256\) independent fair bits are drawn before the algorithm starts. Each index has a fixed label, either blank or one of the bits, and its reply depends only on that label's bit. Suppose the target is
\[
 S=S_0+\sum_{i=1}^M d_i B_i,\qquad d_i\ge d>0,\qquad 0<S\le U.
\]
If \(\epsilon U\le d\sqrt M/32\), then the average expected query count is at least \(5M/24\).

Indeed fix the random tape and reveal the bit of every requested label, even if its reply could hide that bit. Each finite stopped history fixes only its exposed bits, since changing any unexposed bits cannot alter the queries, answers or stopping decision. The remaining bits are independent and fair. Infinite expected cost already proves the claim.

At a history of \(Q\le M/2\) queries there are \(m\ge M/2\) unexposed bits. For any fixed output the successful values of \(S\) lie in an interval of length at most \(2\epsilon U\), by absolute error. Arrange the \(m\) indices in uniform random order and take successive prefixes. Along this chain each step adds at least \(d\), so at most \(1+2\epsilon U/d\) prefixes succeed. At size \(j\) the prefix is a uniform \(j\)-subset. Averaging first over chains and then taking the binomial mixture over sizes bounds the conditional probability by
\[
 \left(1+\frac{2\epsilon U}{d}\right)2^{-m}\binom{m}{\lfloor m/2\rfloor}
 \ \le\ \frac2{\sqrt M}+\frac{4\epsilon U}{d\sqrt M}\ \le\ \frac14 .
\]
The central binomial probability at \(m=2a\) is \(\prod_{i=1}^a(1-1/(2i))\le1/\sqrt{a+1}\) by taking logs, and at \(2a+1\) it is smaller. Hence success is at most \(1/4+\Pr(Q>M/2)\le1/4+2\mathbb E Q/M\). Per-input success \(2/3\) proves the assertion. This uses a distribution of fixed inputs with no dependence on the random tape.

## 2. A scalar baseline with slack

The target is \(S=\sum_{k=0}^{\lfloor n/2\rfloor}m_kG_{n-k}\) with \(m_k=n!/(2^k k!(n-2k)!)\). Write \(x=k-\lfloor n/4\rfloor\). On \(|x|\le n/32\), let
\[
 D_k=(1-A/\lceil H^2\rceil)^{x^2}
 \begin{cases}1 & p=2,\\
 (1-A/n^3)^{x^4} & p=4.
 \end{cases}
\]
As in *SharpComposition*, §4, for a large fixed integer \(A\) and sufficiently large \(n\), \(D_k/m_k\) has second log difference at most \(\log(1+C/(n-k))-2/H^2\). To verify this, put \(t=n-2k\). The second log difference of \(1/m_k\) is
\[
 \log(1+1/k)+\log\!\left(1+\frac{4t+2}{t(t-1)}\right)
 =\frac1k+\frac4t+O(n^{-2}).
\]
For \(p=2\) this is \(O(1/n)\). For \(p=4\), subtracting \(\log(1+9/(n-k))\) gives \((n-4k)^2/[kt(n-k)]+O(n^{-2})\). The second differences \(2\) and \(12x^2+2\) of the powers in the exponents give the desired slack. Also, with fixed \(K\),
\[
 \exp\!\big[-K((x/H)^2+(x/H)^p)\big]\le D_k\le
 \exp\!\big[-A(x/H)^2/2\big],\qquad \sum D_k=O_A(H).
 \tag{2}
\]

On a subinterval of the band set \(G_{n-k}=D_kY_k/m_k\), with \(1/2\le Y_k\le2\) and endpoints independent of the bits. Outside this interval extend each endpoint in the jet coordinate by the successive factors \(2^{-n^2}\) per step. These tails have zero log curvature internally. At the two joins the second log differences are negative since the central log values are \(O_A(n\log n)\) in absolute value. As \(1\le m_k\le n!\), the added target mass is \(o(1)\), independent of all bits. This makes the support full even in the accuracy examples.

## 3. Independent chord choices

Choose fixed \(0<\lambda<1\) small enough that \(D_k\ge1/2\) for \(0\le x\le\lambda H\). For a sufficiently small fixed \(a\le\lambda/4\) take
\[
 M=\lfloor a\min(H,\epsilon^{-2/5})\rfloor.
\]
If \(M<256\) a constant lower bound suffices. Otherwise put \(h=\lfloor\lambda H/M\rfloor\), \(N=Mh\). Use \(0\le x\le N\), splitting at multiples of \(h\ge2\). On each cell independently use the curve \(Y=1-x^2/(2N^2)\) for bit one and its endpoint chord for bit zero. These choices form the linear interpolant of a concave function on a subset of the knots, so the positive sequence is concave and log concave. Each queried value depends on at most one bit.

At offset \(i\) in a cell the increase from the chord to the curve is \(i(h-i)/(2N^2)\). With the weights \(D_k\), each bit adds at least
\[
 \frac{h^3-h}{24N^2}\ \ge\ \frac{N}{32M^3}.
\]
Even allowing the rounding in §5, take \(d=N/(64M^3)\), \(U=4N\). Then \(\epsilon U/(d\sqrt M)\le256\epsilon M^{5/2}\le256a^{5/2}\). Choosing \(a\) small gives §1 and hence \(\Omega_C(\min(H,\epsilon^{-2/5}))\).

## 4. The expanding interval

For \(0<\eta\le\eta_0\) with \(\eta_0\) a sufficiently small constant put
\[
 r=\left\lfloor\min\!\left(n/32,\ \gamma H(\log(1/\eta))^{1/p}\right)\right\rfloor.
\]
For small fixed \(\gamma>0\), (2) gives \(D_k\ge\sqrt\eta\) throughout \(|x|\le r\). Indeed for \(L=\log(1/\eta)\ge1\), the exponent loss is at most \(K(\gamma^2+\gamma^p)L\). On this interval take \(Y=1\) at both endpoints and independently \(Y=1+B_x/(2\lceil H^2\rceil)\) at all \(M=2r-1\) interior points. The second log difference of \(Y\) is at most \(1/H^2\), leaving \(1/H^2\) slack.

Each bit adds at least \(\sqrt\eta/(4H^2)\). Allowing rounding, take \(d=\sqrt\eta/(8H^2)\), \(U=K' H\) by (2) and the tails. For sufficiently large \(n\), \(M\gtrsim_\gamma H\), so
\[
 \frac{\epsilon U}{d\sqrt M}
 \le 8K'\sqrt\eta\sqrt{H/M}
 \le 1/32
\]
after fixing \(\eta_0\). Thus §1 gives \(\Omega_C(r)\), including when the radius reaches the linear cap. For \(\eta\ge\eta_0\) the accuracy term in (1) is \(O_{\eta_0}(\min(H,\epsilon^{-2/5}))\), already covered by §3.

## 5. Exact representation and the logarithmic term

Round each central jet independently by a fixed value-only dyadic rule to relative error at most \(1/(100H^2)\), then attach the tails to the rounded endpoints. Central second log differences change by less than \(1/H^2\). Every nonzero pointwise change of \(Y\) between the bit choices is at least \(1/(4H^2)\), since \(N\le H\) in §3. The total rounding error in the two choices in units of \(D_k/m_k\) is at most \(4/(100H^2)\). Thus at least half of each increment survives. The tails have exact dyadic ratios. The logarithms of all values are \(O_A(n^3)\) in magnitude. Both the mantissa and the signed exponent fit in \(O(\log(2n))\) bits, with no information about other bits in a reply.

For completeness the nested-interval construction of *TreeCrit* works for **each** \(n\). All jet indices from \(\lceil n/2\rceil\) to \(n\) are feasible. Put a root of width \(2\cdot4^J\) there with \(J\) maximal. On the base-two log scale give its endpoints height zero and extend outwards at slope magnitude \(5^Jn^2\), decreasing away from the root. At depth \(i<J\) choose independently the child in relative positions \([1/8,3/8]\) or \([5/8,7/8]\). Raise its equal endpoint heights above the parent's by \(5^{J-i}n^2\) times one eighth of the parent width and interpolate the gaps. The inward slopes have magnitudes \(5^{J-i}n^2\) and \(5^{J-i-1}n^2\) in some order. The final fair flag keeps the width-two leaf flat or raises its midpoint by \(n^2\). All slopes are nonincreasing, and the sampled log heights are integers of polynomial magnitude.

For a fixed path and flat leaf height \(b\), the low sum is at most \((n+1)n!2^b\) and the high sum at least \(2^{b+n^2}\), giving disjoint accuracy intervals for large \(n\). Simulate a query by exposing path bits only while the queried position remains inside the current open interval. Since the children are disjoint, touching at least \(\ell\) new bits has conditional probability at most \(2^{1-\ell}\). Summing expected increments over issued calls gives at most \(2\mathbb E Q\) exposed bits, even under random stopping. Entering the open leaf requires exposing \(J\) bits. Coupling the two flags on the same path and tape therefore bounds success by \(1/2+\mathbb E Q/J\). Hence \(\Omega(\log n)\) expected calls are necessary. For bounded cases two constant jets with scales \(1\) and \(4\) give an absolute positive lower bound by the same coupling before the first query.

Taking the maximum of the separate lower bounds proves (1). The argument also holds with a ceiling on \(n\) by taking \(n\) equal to that ceiling.
