# Uniform query complexity of smooth log-partition estimation

Private transfer check · 13 December 2026 · Internal mathematical analysis

## Question and model

Does the grouped construction in [VariableLower](VariableLower.md) close the stochastic log-partition gap in [Holzmüller and Bach, JMLR 26 (2025), article 249](https://www.jmlr.org/papers/v26/24-1494.html)? Following their [Definition 2](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=2) and [§2.2, equation (2)](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=10), fix integers \(d,m\ge1\) and let
\[
 \mathcal F_{d,m,B}
 =\left\{ f\in C^m([0,1]^d):\max_{|\alpha|\le m}
           \|\partial^\alpha f\|_\infty\le B\right\},
 \qquad L(f)=\log\int_{[0,1]^d}e^{f(x)}\,dx .
\]
The norm includes \(f\) itself. Randomized algorithms make \(n\) adaptive exact point evaluations of \(f\) and may do unlimited further computation. Loss is worst-case expected absolute error in \(L\). Write \(R_n\) for its minimax value. The symbol \(\epsilon\) here denotes tolerance in \(L\), distinct from physical temperature.

[Theorem 8 and Proposition 9, p. 11](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=11) give, for \(p=m/d\) and \(t=B n^{-p}\),
\[
 c t-d\log(1+3B)\le R_n\le C\min\{t,e^{Ct}t/\sqrt n\}.
\]
The authors leave lower bounds outside the optimization regime open, conjecturing a lower bound of order \(t/\sqrt n\).

## Result

For all \(B>0\) and integers \(n\ge1\), put
\[
 F_n(u)=\log\left(1+\frac{e^u-1}{\sqrt n}\right).
\]
There are constants \(c,C>0\) depending only on \(m,d\) such that
\[
                   F_n(ct)\ \le\ R_n\ \le\ F_n(Ct).                 \tag{1}
\]
The same bounds, with possibly different constants, hold for minimax error at confidence \(2/3\), and the lower bounds allow a worst-case **expected** budget \(n\). Since \(F_n\) is convex on \([0,\infty)\), \(F_n(0)=0\) and \(F_n'(0)=n^{-1/2}\), this implies the conjectured lower bound. The estimates are sharp up to constant factors in query count. They allow different constants in the exponential at fixed \(n\).

For \(0<\epsilon<B\), write \(b=e^\epsilon-1\). The minimum fixed budget to attain either expected absolute error \(\le\epsilon\) or success probability \(\ge2/3\) at tolerance \(\epsilon\) is
\[
 \boxed{\displaystyle
  \Theta_{m,d}\!\left(
     1+\left(\frac{B}{\log(2+B^{1/p} b^2)}\right)^{1/p}
       +\left(\frac{B}{b}\right)^{1/(p+1/2)}
                  \right).}                                         \tag{2}
\]
For \(0<\epsilon\le1\) one can replace \(b\) by \(\epsilon\). For \(\epsilon\ge B\) zero queries suffice. The expected-budget endpoints are treated below. At \(m=2,d=1\) the two nonconstant terms for small tolerances are
\[
 \sqrt{B/\log(2+B\epsilon^4)}+(B/\epsilon)^{2/5}
\]
up to constants, since \(\log(2+\sqrt x)\asymp\log(2+x)\) for \(x\ge0\). A finite jet has a separate ceiling on its number of distinct entries.

## Lower bound

**Packing.** Partition the cube into \(M=s^d\) congruent cubes, where \(s=\lceil(128n)^{1/d}\rceil\). Thus \(128 n\le M\le 2^d128n\). Fix \(\psi\in C_c^\infty((0,1)^d)\) with \(0\le\psi\le1\) and \(\psi=1\) on a cube of positive volume \(\rho\). In cube \(j\) of lower corner \(x_j\) use
\[
       f_j(x)=h\,\psi(s(x-x_j)),\qquad h=c_0 B n^{-p}.
\]
Choose \(c_0>0\) small enough that \(h s^m\|\psi\|_{C^m}\le B\). Any subset sum belongs to the class by disjoint supports. Let \(g=e^h-1\). Each activated cube adds exactly the same amount \(A\) to the integral, with
\[
                  \rho g/M\le A\le g/M .                             \tag{3}
\]
Assign boundary probes to one cube by a fixed rule. Granting all derivatives at a queried point would preserve locality on this family.

**Hidden groups.** For \(1\le K\le M\) partition the cubes into \(K\) groups of sizes \(r_i\) differing by at most one. Independently in each group choose a uniformly random cube and a fair bit \(X_i\). Include that cube's bump exactly when \(X_i=1\). Then
\[
                 L=\log(1+A\textstyle\sum_i X_i).
\]
A group is hit if a query visits its selected cube, even if its bit vanishes. Let \(H\) count hit groups and \(Q_i\) count queries to group \(i\). Holding the random tape and other groups fixed, run with group \(i\) inactive. If \(v\) distinct cubes of that group are visited, the conditional hit probability is \(v/r_i\). Until the first hit the actual transcript is identical. Thus the conditional mean of \(Q_i\) is at least
\[
 \frac{1+\cdots+v+(r_i-v)v}{r_i}
 \ \ge\ \frac{r_i+1}{2}\frac v{r_i}.
\]
Every inactive choice has positive prior probability. This argument applies to a random stopping time as well. Consequently, if \(\mathbb E Q\le n\) under the prior,
\[
              \mathbb E H\le 2Kn/M,\qquad
              \Pr(H>K/2)\le 4n/M\le 1/32.                            \tag{4}
\]
Condition on all selected cubes, the tape, the final transcript and the hit bits. Any fill of the unseen bits produces the same run, by induction over probes. Hence the remaining \(\ell=K-H\) bits are independent and fair.

**Moderate increments, \(g\le n\).** Take \(K=\lfloor n/\max(1,g)\rfloor\ge1\). On \(H\le K/2\), adjacent values of \(L\) as the unseen count varies have spacing at least \(A/(1+KA)\), by the derivative of the logarithm. For any output the conditional probability of absolute error at most
\[
                       \delta=\frac{A\sqrt K}{64(1+KA)}
\]
is therefore at most
\[
 \left(1+\frac{\sqrt K}{32}\right)
   2^{-\ell}{\ell\choose\lfloor\ell/2\rfloor}
 \ \le\ \frac12+\frac{\sqrt2}{32}.
\]
Here the central binomial mass is at most both \(1/2\) and \(1/\sqrt\ell\) for \(\ell\ge1\), by its elementary recurrence. Including (4) keeps the success probability strictly below \(2/3\). From (3) and \(KA\le1\),
\[
 \delta\gtrsim_{m,d} \frac{\min(g,\sqrt g)}{\sqrt n}
  \ \ge\ \frac{e^{h/2}-1}{\sqrt n}\ \ge\ F_n(h/2).
\]

**Large increments, \(g>n\).** Take \(K=1\). With no hit the two possible log-integrals have gap \(\log(1+A)\). At tolerance \(\delta=\log(1+A)/4\) the conditional success probability is at most \(1/2\). By (3), concavity of the logarithm and \(g/n>1\),
\[
        \delta\gtrsim_{m,d}\log(1+g/n)
        \ \ge\ \log(1+\sqrt{g/n})\ \ge\ F_n(h/2).
\]
In each case some input has failure probability exceeding \(1/3\), so worst-case mean error is at least \(\delta/3\). Convexity gives \(F_n(\alpha u)\le\alpha F_n(u)\) for \(0\le\alpha\le1\), absorbing the constants into \(c\) in (1).

## Upper bound

Here is the approximation and importance-sampling argument of [Holzmüller and Bach, Appendix B.2](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=40) in a form convenient for inversion. Interpolate \(f\) with at most \(n/2\) evaluations to obtain \(q\) with \(\|f-q\|_\infty\le a=C_0 Bn^{-p}\). For \(n\ge 2m^d\) partition each axis into \(\lfloor(n/(2m^d))^{1/d}\rfloor\) intervals. On each cube use tensor interpolation at \(m\) fixed distinct nodes per coordinate, scaled to that interval. The univariate remainder is bounded by \(B\) times the interval length to the power \(m\), divided by \(m!\). Telescoping the product of the coordinate interpolation operators and using their finite univariate sup norms gives the claimed error. For smaller \(n\), \(q=0\) works by increasing \(C_0\).

With \(J=\lceil n/2\rceil\) fresh independent samples from density \(e^q/\int e^q\), output \(L(q)+\log\overline Y\) where \(Y=e^{f-q}\). Integration and sampling of the known surrogate are free in this information model. Since \(e^{-a}\le Y\le e^a\), the absolute error is at most \(2a\). The log Lipschitz constant \(e^a\) on that interval and the standard deviation bound \((e^a-e^{-a})/2\) also give mean error at most \(u=(e^{2a}-1)/\sqrt n\). If \(u\le1\) then \(u\le2F_n(2a)\). Otherwise \(F_n(4a)=\log(1+(e^{2a}+1)u)\ge2a\). This proves the upper half of (1) by convexity. Markov's inequality suffices for confidence \(2/3\).

## Inversion and budget conventions

With \(b=e^\epsilon-1\), \(F_n(C B n^{-p})\le\epsilon\) means \(C B\le n^p\log(1+b\sqrt n)\). Write \(D(u)=u^p\log(1+b\sqrt u)\) and let \(v>1\) solve \(D(v)=B\). This exists for \(0<\epsilon<B\) since \(D(1)=\epsilon\). For \(\lambda\ge1\), \(D(\lambda u)\ge\lambda^pD(u)\). Hence the constants in (1) and rounding cost only constant factors in \(v\). For \(z=b\sqrt v\),
\[
          B^{1/p}b^2=z^2[\log(1+z)]^{1/p}.
\]
When \(z\le1\), \(v\asymp_p(B/b)^{1/(p+1/2)}\) and the logarithmic term of (2) is at most \(v\). When \(z\ge1\), \(\log(2+B^{1/p}b^2)\asymp_p\log(1+z)\), giving the first nonconstant term of (2), and the power term is at most \(v\) since \(\log(1+z)\le z\).

For worst-case expected query count, the same argument with ceilings works whenever a constant lower bound on cost is available. For \(f\equiv\pm B\), the event of making no probe has common probability \(r\) on both inputs, and the conditional output law there is identical. For \(\epsilon<B\), confidence \(2/3\) implies \(r\le2/3\), hence (2) still holds. For mean error \(\le\epsilon\), averaging the two inputs gives \(rB\le\epsilon\). Thus (2) holds for \(\epsilon\le B/2\). When \(B/2<\epsilon<B\) the sharp expected cost for mean error is \(\Theta_{m,d}(1-\epsilon/B)\). With probability \(2(1-\epsilon/B)\) run a deterministic \(O_{m,d}(1)\)-probe approximation to accuracy \(B/2\) using the above interpolant and \(L(q)\), and otherwise return zero.

For relative error \(\eta\le1/4\) in the integral at confidence \(2/3\), exponentiating a log estimate at tolerance \(\eta/2\) suffices. Conversely a successful relative estimate gives log error \(\le2\eta\), using any fallback on nonpositive outputs. For \(B\ge1\), (2) therefore holds with \(b\) replaced by \(\eta\) for this criterion as well.

## Prior work and scope

* [Cai and Scarlett, AAAI 2024, Theorem 1 and Appendices B–C](https://arxiv.org/pdf/2401.05716#page=11) already reduce normalizing constant estimation to independent disjoint bump bits. Their theorem treats a Matérn RKHS, controls relative error in the integral, and in the noiseless lower proof bounds the scaled bump height. Their [Appendix C](https://arxiv.org/pdf/2401.05716#page=16) explicitly compares the preprint of Holzmüller and Bach. The dense small-height part above follows the same statistical idea. The adjustable number of hidden occupied groups keeps \(KA=O(1)\) as the heights grow, until one unknown peak alone suffices.
* A targeted search of indexed literature, including the OpenAlex citation lists for [Holzmüller and Bach](https://openalex.org/W4323571925) and [Cai and Scarlett](https://openalex.org/W4393159905), found no exact match to (1)–(2). [He and Zhang](https://arxiv.org/abs/2502.06200) address sampling under smoothness and moment assumptions. [Ou and Wang](https://arxiv.org/abs/2609.12590) address strongly log-concave sampling with a stochastic gradient oracle. Neither states the above log-integral result. This is a limited search and supplies no guarantee of priority.
* The result concerns information complexity. It assumes uncharged operations on a known surrogate and exact point values. It gives no arithmetic-cost, log-concave sampling, or numerical-stability guarantee. For the derivative problem, both the discrete change of baseline and the one-sided-curvature upper algorithm need their own proofs.
