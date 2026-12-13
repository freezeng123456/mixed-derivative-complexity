# Query complexity of a mixed derivative at variable accuracy

Private proposed theorem · 13 December 2026 · Internal derivations and checks only

## 1. Statement

Use [Threshold §1](Threshold.md). Fix nonnegative integer columns \(v_i\ne0\), positive rational \(w_i\), \(V=(v_i)\), and \(C\ge0\). The known polynomial is \(P=\sum_i w_i z^{v_i}\). For a given binary multi-index \(N\), \(1\le n=\|N\|_1\le L\), approximate the single number
\[
 \left.\partial^N g(c+P(z))\right|_{0}
 =N!\sum_{Vk=N,\ k\in\mathbb Z_{\ge0}^r}G_{|k|}\prod_i w_i^{k_i}/k_i!.
\]
The only outer data are individual queried derivatives \(G_s=g^{(s)}(c)\), nonnegative with a known positive interval in \(0,\ldots,n\), satisfying
\[
        G_{s-1}G_{s+1}\le (1+C/s)G_s^2
\]
on interior triples of that interval. Queries may include orders with empty integer fibers. There is no supplied normalization, maximum location or dynamic range bound. All hard inputs have full positive intervals and are realized by polynomials.

Take \(0<\epsilon\le1/4\), relative error \(\epsilon\) on nonzero outputs, and exact zero detection. Deterministic algorithms must succeed on every input. Randomized algorithms must succeed with probability at least \(2/3\) **on each input**, and pay the supremum of expected calls, over all allowed targets and jets. Calls and stopping may be adaptive. Lower bounds allow exact replies. The upper bounds work with relative reply error at most a sufficiently small fixed multiple of \(\epsilon\), even with adaptive errors. Constants may depend on the fixed data. Count only individual outer derivative queries. Known coefficients can be processed separately.

If the total row is in the row space of \(V\), at most one call suffices. Otherwise take the [weight-dependent threshold](Threshold.md)
\[
 C_*^{-1}=\sup_{\xi>0}\min_y
       \sum_i\frac{w_i\xi^{v_i}}{\sum_j w_j\xi^{v_j}}(1-v_i^\top y)^2.
\]
The following bounds hold for all sufficiently large \(L\), uniformly for \(0<\epsilon\le1/4\). Let \(\log_+ t=\max(0,\log t)\).

**At or below the threshold** use \(p=2\) for \(C<C_*\). At equality take \(p\) from [Contact (2)](Contact.md), a computable even integer at least four. It is two plus the largest order of vanishing of the curvature deficit along the entropy path, over all maximizing tilts including their limits. Write \(H=L^{1-1/p}\). Define
\[
 A_b(L,\epsilon)=\log(2L)+
   \min\left\{L,\epsilon^{-1/b},\
       H\left(1+\log_+\frac{1}{\epsilon H^b}\right)^{1/p}\right\}.
\]
**Above the threshold** the rates no longer depend on that contact order.

| Assumption | Optimal deterministic queries | Optimal randomized queries |
|---|---:|---:|
| \(0\le C\le C_*\) | \(\Theta(A_2(L,\epsilon))\) | \(\Theta(A_{5/2}(L,\epsilon))\) |
| \(C>C_*\) | \(\Theta(\min\{L,\sqrt{L/\epsilon}\})\) | \(\displaystyle\Theta\!\left(\min\left\{L,\sqrt{\frac{L}{\log(2+L\epsilon^4)}}+(L/\epsilon)^{2/5}\right\}\right)\) |

Both rows also hold in the worst case over either growing quadratic class in [Threshold §6](Threshold.md), taking \(C_*=9\) and \(p=4\) at equality. The threshold need not be nine for an individual prescribed multivariate quadratic.

**Examples.** For strictly positive coefficients on degrees one and two, the critical width is \(L^{3/4}\). For \(572z^3+297z^{13}+13z^{33}\) it is \(L^{5/6}\) at \(C_*=243/100\). Every even \(p\ge4\) occurs, even with fixed integer coefficients and degree differences of greatest common divisor one. Thus the constant-error transition is common to these problems while the high-accuracy behavior at equality can distinguish them.

## 2. Two estimation rules

For integer \(s\) let \(F(s)\) minimize \(\sum_i x_i(\log(x_i/w_i)-1)\) under \(Vx=N,\sum x_i=s,\ x\ge0\). Write \(f_s=G_s e^{-F(s)}\) and \(p_s\) for the probability that independent Poisson counts with these minimizing means obey both constraints. The divided derivative is \(\sum_s p_s f_s\). Use [Threshold §2](Threshold.md) to decide zero before any sampling. On certified positive inputs replace any aborted computation or nonpositive output by one, counting that trial as potentially failed. The following rules use weights \(p_s\) comparable within each input string, with a fixed ratio bound. The weights are known independently of outer queries. They may have unrelated scales between strings.

**Local rule.** On \(l\) consecutive positive entries with \(\Delta^2\log f\le B/l^2\), for fixed \(B\), one needs
\[
                 O_B(\log(2l)+\epsilon^{-1/b})
\]
calls for either \(b=2\) deterministically or \(b=5/2\) with randomization. Here and below a string is indexed consecutively, including when its original orders form a progression. For a proof, [HighAccuracy §§3–4](HighAccuracy.md) builds a surrogate \(a_i\) and bounds \(E_i,H_i\) with
\[
 |f_i-a_i|\le E_i,\qquad 0\le a_i,f_i\le H_i,\qquad
 \sum E_i=O(\rho S),\qquad \sum H_i=O(S),\qquad S=\sum f_i.           \tag{1}
\]
It uses \(O_B(\log(2l)+\rho^{-1/2})\) calls. The construction locates a near-maximum, then uses quadratic spacing toward each end of a height band. The log-concavity after subtracting a small quadratic makes the midpoint departure from each secant an upper bound, up to constants, for all interior departures. This gives a pointwise error estimate even at a corner. For \(B>1\) apply it on a bounded number of shorter intervals as in [NoiseRef](NoiseRef.md). Multiplying all four arrays by the known weights preserves (1), now with \(S\) the weighted sum. The constants change by at most the weight ratio.

For deterministic summation take \(\rho\) a sufficiently small multiple of \(\epsilon\) and return the surrogate sum. For randomized summation sample from probabilities \(\pi_i\) proportional to \(E_i+\rho H_i\). Correct the surrogate by an average of \((f_i-a_i)/\pi_i\). The absolute bound on these variables is \(O(\rho S)\), and \(f_i/\pi_i=O(S)\). With \(O((\rho/\epsilon)^2)\) draws Chebyshev gives constant success probability. The latter bound controls the effect of adversarial relative errors. Set \(\rho\asymp\epsilon^{4/5}\). These arguments use fresh random indices after the construction and apply to the exact, fixed input even with noisy observations. See [HighAccuracy §1](HighAccuracy.md) for the joint error estimate.

**Long strings.** If instead \(\Delta^2\log f\le\kappa/n\) and the positive strings have total length \(O(n)\) and number bounded by a fixed polynomial in \(\log(2n)\), constructing (1) needs
\[
                         O(\sqrt{n/\rho})                            \tag{2}
\]
calls for fixed \(\kappa\). Indeed each string of length \(l\) costs \(O(\log(2l)+(1+l\sqrt{\kappa/n})\rho^{-1/2})\). [HighAccuracy §2](HighAccuracy.md) groups nearly equal values in each block and certifies the omitted tail by a geometric bound. The log search costs telescope by the neighboring secants, avoiding one logarithm per block. This proof of (1)–(2) uses only a sufficiently small multiple of \(\rho\) in the input tolerance and \(0<\rho\le1/2\). For deterministic summation use \(\rho\asymp\epsilon\). For randomization with \(x=n\epsilon^4\le1\), balance (2) against \((\rho/\epsilon)^2\) at \(\rho\asymp x^{1/5}\). Both costs have order \((n/\epsilon)^{2/5}\). Direct enumeration always gives an \(O(n)\) alternative.

## 3. At and below equality

**Upper bound.** In this paragraph use \(H=n^{1-1/p}\). On the positive real feasible interval \(f_s\) is log concave. The [coarse lattice and trimming argument](ToricRef.md) reduces the calculation to a bounded number of progression centers with \(p_s\) comparable on each. On each coarse progression use §§2.1–2.2 and §3 there, **omitting the direct enumeration cutoff of §2.2**. Tercile search and bisection still take \(O(\log(2n))\) calls regardless of the requested precision. Use the drop threshold \(A=O(\log(2n)+\log(1/\epsilon))\) in that proof to discard tails of total relative size at most \(\epsilon/32\). Evaluate the first and last \(\lceil A+10\rceil\) retained terms directly, or the entire retained interval if shorter.

This costs \(O(\min\{n,\log(2n)+\log(1/\epsilon)\})\) calls and fits **each** option in the asserted bound. Indeed \(\log(1/\epsilon)=O_b(\epsilon^{-1/b})\). Set \(t=\log_+(1/(\epsilon H^b))\). Then \(\log(1/\epsilon)\le b\log H+t\) and \(\min(n,t)\le H t^{1/p}\), since \(H=n^{1-1/p}\). This accounts also for requests much smaller than any power of \(1/n\).

On what remains, the endpoint slopes of \(\log f\) give a bounded change in \(F'\). The least-squares formula and lattice witnesses in that proof imply a constant ratio bound for the positive \(p_s\), even if adjacent residues of the original orders differ sharply. Integral endpoints of the real feasible interval are handled separately.

The local rule at accuracy a small multiple of \(\epsilon\) gives the second option in the minimum defining \(A_b\). To obtain the third when \(\eta=\epsilon H^b<1\), find a point with \(f\) within a factor two of its maximum on each center by recorded tercile comparisons. By [Contact (6)](Contact.md), outside radius
\[
                   R=K H(1+\log(1/\eta))^{1/p}
\]
the remaining mass is at most \(\eta\) times the mass on that center for sufficiently large fixed \(K\). Sum the inner interval directly and apply the local rule on each of the two outer intervals at relative error \(1/(16H^b)\). Their combined absolute error is at most \(\epsilon/16\) times the center mass. These tail calls cost \(O(\log(2n)+H)\). The rule also covers an empty interval. Increase sampling constants for the bounded number of subproblems, then sum their outputs. A sufficiently small fixed multiple of \(\epsilon\) suffices for relative reply errors. Internal arithmetic is refined as needed, including absolute \(O(\epsilon)\) accuracy for log probes and guard bits for accumulated sums. For \(\eta\ge1\) the second option is already at most \(H\).

**Lower bound.** Use [Contact §4](Contact.md) on its integer targets. Write \(s=s_0+x\). Measure contributions in units multiplied by \(n^{r/2}\) there. On a band they are bounded above by a constant times \(D_x=\exp(-A[(x/H)^2+(x/H)^p])\), and below by a positive constant times \(D_x\) on the fixed sublattice \(x\in d\mathbb Z\). Initial log-curvature slack is at least \(4/H^2\). To obtain a lower bound, modify the baseline by factors \(Y_x\) and round as in that proof, with endpoints fixed.

First take \(M=\lfloor a\min(H,\epsilon^{-1/b})\rfloor\), for small constant \(a\). Use \(0\le x\le l=Mh\) with \(h=d\lfloor \lambda H/(Md)\rfloor\ge 2d\), where \(\lambda>0\) is small and fixed. On each cell of width \(h\), independently take \(Y_x=1-x^2/(2l^2)\) or its chord connecting the endpoints. All these choices give a positive concave sequence. Each queried index depends on at most one bit. The contribution difference per cell is at least \(c l/M^3\), by summing \(i(h-i)/(2l^2)\) on its interior progression sites. The total is at most \(C_0 l\). Rounding with a sufficiently small fixed constant times \(H^{-2}\) preserves at least half of every nonzero pointwise increment. Constants may depend on the fixed step \(d\).

For deterministic algorithms answer all chords. Changing the untouched half to curves gives relative separation \(\gtrsim M^{-2}\). For randomized algorithms use independent fair bits. Whenever \(M\ge256\), increments are at least \(v\) and totals at most \(U\), the condition \(\epsilon U\le v\sqrt M/32\) implies \(\Omega(M)\) worst-case expected probes. Conditional on any stopped transcript, unexposed bits stay independent. With at least \(M/2\) unseen bits, a uniform permutation chain of subsets crosses an interval of length \(2\epsilon U\) at most \(1+2\epsilon U/v\) times. The maximal binomial probability is at most \(2/\sqrt M\). Markov's inequality then gives the claim, including adaptive stopping. See [RandomFine §1](RandomFine.md). The required ratio here is \(O(\epsilon M^{5/2})\). Choose \(a\) sufficiently small in either argument. Bounded \(M\) needs only a constant lower bound.

To reach the enlarging band when \(\eta=\epsilon H^b\) is small, take
\[
               R=\left\lfloor\min(\delta n,a' H(\log(1/\eta))^{1/p})\right\rfloor.
\]
Choose \(a'\) sufficiently small that \(D_x\ge\sqrt\eta\) for \(|x|\le R\), including at the cap. On interior multiples of \(d\), independently take \(Y_x=1\) or \(1+1/(2H^2)\), keeping other factors one. This uses at most \(1/H^2\) of the curvature slack. With \(M\asymp R\gtrsim H\), each bit adds at least \(c\sqrt\eta/H^2\) and the total is \(O(H)\). For \(b=2\) changing half the bits dominates the tolerance by a factor \(\gtrsim 1/\sqrt\eta\). For \(b=5/2\) the ratio \(\epsilon U/(v\sqrt M)\) is \(O(\sqrt{\eta H/M})\). Thus both give \(\Omega(R)\) for sufficiently small \(\eta\). Other \(\eta\) are covered up to constants by the chord construction.

Finally the independent [nested-path lower bound](TreeCrit.md) supplies the \(\Omega(\log(2L))\) term at every tolerance. The hard targets can differ between the two arguments. The ceiling convention accommodates both. Replacing \(n\) by \(L\) in the upper bound changes constants at most, since \(t(1+b\log(1/t))^{1/p}\) is bounded for \(0<t\le1\), with \(t=H(n)/H(L)\).

## 4. Above equality

On the constant-accuracy progression split of [PeakUpper](PeakUpper.md), the known weights are comparable, and the second log differences of \(f\) in progression coordinates are bounded above by \(\kappa/n\) with fixed \(\kappa\). Section 2 gives the deterministic result and the randomized result for \(x=n\epsilon^4\le1\). Known weights can be refined at individual orders without jet calls.

For \(x\ge1\) take \(T=\max(2,\lfloor\log_2(2+x)/32\rfloor)\). Start from cells of dyadic width \(W\asymp\sqrt{nT/\kappa}\), with \(\kappa W^2/n\le T\). By the neighboring secant test and subdivision count of [PeakUpper](PeakUpper.md), at cost \(O(\sqrt{n/\log(2+x)})\) every nonsingleton leaf \(A\) gets an envelope \(E_A\) dominating each weighted term there, bounded by \(2^{4T+4}\) times **every** term on an adjacent interval of the same length. Singletons cost a constant factor. The envelope sum is \(O(2^{4T})\) times the true mass. Indeed at height \(t\) each such neighbor lying in the superlevel set belongs to a component whose enlargement by its own length on each side contains the leaf. The leaves are disjoint. Integrate this factor-three bound over \(t\). This removes a potential extra factor from counting subdivision levels.

Importance sampling from the envelope needs \(O(2^{4T}/\epsilon^2)=O(\sqrt{n/\log(2+x)})\) more calls by the variance bound for a random variable in \([0,1]\). See [VariableLower, addendum](VariableLower.md) for the finite sampling details. The use of a constant fraction of the target tolerance in any branch changes rates by bounded factors, including at \(x=1\).

For the **randomized lower bound** the [grouped construction](VariableLower.md) works on a fixed ray with \(m\asymp n\). A rational tilt with strict slack permits a baseline with \(O(1)\) normalized mass per site and \(\Omega(1)\) on a fixed progression across a band of length \(\Theta(m)\). One can insert a flat-topped bump of log height \(h\lesssim W^2/m\) in a block of width proportional to \(W\), adding \(\asymp W(2^h-1)\) in normalized units. At fine accuracy take \(M\asymp\min\{m,(m/\epsilon)^{2/5}\}\) blocks and an independent bit per block, \(W\asymp m/M,\ h\asymp\min(1,W^2/m)\). At coarse accuracy take \(M\asymp\sqrt{m/\log(2+m\epsilon^4)}\) blocks, \(h\asymp\log(2+m\epsilon^4)\) and \(K\asymp\epsilon^{-2}\) groups, each with one uniform secret location and one fair activation bit. The constant choices are given in the linked proof. The expected number of groups found is \(O(K\mathbb E Q/M)\) for \(Q\) adaptive probes. Condition on their locations and exposed bits, then use the permutation-chain bound on the rest. At fixed accuracy a single location suffices. [Independent check](VariableCrit.md).

For the **deterministic lower bound** take \(M=\lfloor a\min(m,\sqrt{m/\epsilon})\rfloor\) blocks, \(W\asymp m/M\). Use the same bumps simultaneously, with log height \(h=\alpha W^2/m\) as in [VariableLower (2)](VariableLower.md). When fewer than half the blocks are touched on the baseline, activating the others changes the answer by a relative amount at least \(c(2^h-1)\gtrsim m/M^2\). Choose \(a\) small enough for disjoint success intervals. For this choice \(h\) remains bounded as \(m,\epsilon\) vary for sufficiently large \(m\). No randomized conclusion relies on this last adversary.

## 5. Scope and checks

For the growing quadratic classes, [SharpComposition (4)–(5)](SharpComposition.md) supplies the compensated log concavity, bounded multiplier and tail estimate of §3 with \(p=2\) below nine and \(p=4\) at nine. Use the local rule for the two tails and for the unconstrained interval. Above nine use the one-string curvature bound in [Threshold §6](Threshold.md). The fixed scalar polynomial \(z+z^2/2\) belongs to both classes and provides all lower bounds. See also the separate [scalar construction](RandomFine.md) and [audit](FineCrit.md).

For the univariate examples let \(\mu,\sigma^2\) be the mean and variance of the degree under the normalized tilt \(w_i e^{t v_i}\). Then \(q=\sigma^2/(\mu^2+\sigma^2)\). Equation (1) of Contact gives \(dt/d\alpha=-\mu/(\mu^2+\sigma^2)\ne0\) at a positive tilt, so the order of contact is unchanged. The positive degree assumption makes the variance ratio zero at the two infinite limits. For degrees one and two the maximum of \(\sigma^2/\mu^2\) is \(1/8\) with quadratic deficit. The [two polynomial identities and general construction](Flat.md) prove the other examples by matching gamma moments, with strict global control away from the origin.

All rates refer to calls. No claim is made here of small arithmetic cost for the known coefficient arrays, a short seed for every hard input, or stability in machine precision. For bit representations take ordinary binary rational data and dyadic answers with signed binary exponents. The lower constructions can use \(O(\log(2L))\) bits each for mantissa and signed exponent. Their rounded values define the input itself. No further information is conveyed by the encoding. For upper bounds, exact coefficient enumeration with positive summation is allowed. Alternatively [Toric](Toric.md) approximates the known weights on progressions, and [HighAccuracy §6](HighAccuracy.md) describes compact array operations. Multiply by the original \(N!\) only at the end. The [prior-work comparison](RandomPrior.md) concerns the fixed-accuracy result. An analogous [continuous smooth-function calculation](Continuous.md) uses a different input class.

