# Variable-accuracy lower bound for randomized jet queries

Private proof · 13 December 2026 · Internal analysis only

## Statement

Use the model of [Threshold §1](Threshold.md). Fix a nonnegative integer matrix \(V\) with nonzero columns and \(\mathbf 1^\top\notin\operatorname{row}V\), positive rational weights \(w\), and \(C>C_*(V,w)\). Write \(n=\|N\|_1\) and
\[
 Z(G)=\sum_{Vk=N,\ k\in\mathbb Z_{\ge0}^q}
                 G_{|k|}\prod_i w_i^{k_i}/k_i!.
\]
The jet is accessible only by requests for individual indices \(0\le s\le n\). Every jet used below is positive throughout this interval and satisfies
\(G_{s-1}G_{s+1}\le (1+C/s)G_s^2\). No computational restriction is placed on the algorithm. Replies may be exact.

There exists one fixed rational ray in the relative interior of the column cone on which, for all sufficiently large orders in a fixed arithmetic progression and **every** \(0<\epsilon\le 1/4\), the worst-case expected number of queries of any randomized adaptive algorithm with success probability at least \(2/3\) on each input at relative error \(\epsilon\) is
\[
 \boxed{\displaystyle
 \Omega_{V,w,C}\!\left(\min\!\left\{n,
   \sqrt{\frac{n}{\log(2+n\epsilon^4)}}+
   (n/\epsilon)^{2/5}\right\}\right).}                       \tag{1}
\]
The constants and the starting order are uniform in \(\epsilon\). Multiplication by \(N!\) preserves the relative-error problem. For the order ceiling \(L\) of Threshold §1, take the largest available order at most \(L\), giving the same formula with \(L\) in place of \(n\). The proof bounds even the expected query count under a preselected distribution at mean success \(2/3\).

## Common family on a fixed ray

By [CircuitCrit §§2–3](CircuitCrit.md) take the rational tilt \(a_i=w_i\xi^{v_i}\) with strict slack, \(N=mVa\), and \(s_0=m\sum_i a_i\), using denominator multiples \(m\) so \(n\asymp m\). Set \(r=\operatorname{rank}(V;\mathbf1^\top)\). Normalize sums by \(S(G)=m^{r/2}\xi^N Z(G)\). The positive dyadic baseline \(D\) there has the following properties for fixed constants \(\sigma,\delta,b,B>0\), integer \(d>0\), \(T=\lfloor\delta m\rfloor\), and \(I=[s_0-dT,s_0+dT]\).

* Its log second difference is at most \(\log(1+C/s)-2\sigma/m\) in the interior of \(I\), and the original jet promise holds off that interior.
* The contribution of **each** integer \(s\in I\) to \(S(D)\) is at most \(B\). At \(s=s_0+dt\) for integers \(|t|\le T\), it is at least \(b\). Also \(S(D)\le Bm\) after increasing \(B\).

For the pointwise upper bound condition on all nonbasis coordinates of the tilted Poisson vector. The remaining \(r\) independent variables of means comparable to \(m\) have at most one possible count vector, of probability \(O(m^{-r/2})\). Missing residues can have contribution zero. No lower bound on their mass is needed.

Use \(t=(s-s_0)/d\) even for nonintegral \(t\). Pack disjoint blocks \([j-W,j+W]\) of integer centers and integer half-width \(W\ge1\) in \([-T+1,T-1]\), with successive centers separated by at least \(2W+1\). For each activated block multiply \(D_s\) there by a dyadic approximation to
\[
 2^{h\phi((t-j)/W)},\qquad
 \phi(u)=\left(1-\big((2|u|-1)_+\big)^2\right)_+^2 .
\]
Here \(h>0\) is the log-base-two height. The profile is one on \([-1/2,1/2]\), zero off \((-1,1)\), continuously differentiable, and has second derivative at most 32 on every smooth piece. Choose a fixed rational \(0<\alpha\le1\) with \(32\alpha\log 2\le \sigma d^2\). We only use
\[
                  \alpha/m\le h\le \alpha W^2/m.                 \tag{2}
\]
The combined log multiplier has second derivative at most \(\sigma/m\) wherever smooth. Its first derivative is continuous even at all joins, so the triangular average gives the same upper bound for log second differences. Round multipliers with natural-log error at most \(m^{-3}\), clamp below at one and use exactly one where the profile is zero. The added second difference from rounding is at most \(4m^{-3}\). The endpoints of \(I\) and their immediate neighbors are unchanged. All choices of activations therefore obey the promise.

The normalized increase \(A_j\) from activating block \(j\) satisfies
\[
             a_*:=c_1 W(2^h-1)\le A_j\le D_*a_*                 \tag{3}
\]
with fixed \(c_1>0,D_*\ge1\). Indeed there are at least \(W\) feasible progression sites on the plateau and only \(2dW+1\) integer orders in the block. The rounding error is negligible uniformly since \(h\ge\alpha/m\). Constants in (3) are independent of the choice of height. This use of a plateau keeps the constants bounded when \(h\) grows.

## Information from a random number of adaptive queries

Let \(M\) be the number of blocks and \(1\le K\le M\). Partition the blocks into \(K\) groups of sizes \(r_i\in\{\lfloor M/K\rfloor,\lceil M/K\rceil\}\). Independently in each group select a uniform block \(J_i\) and an independent fair bit \(X_i\), activating only \(J_i\) if \(X_i=1\). All choices precede all queries. Then
\[
                 S=S(D)+\sum_{i=1}^K A_{J_i}X_i.
\]
Count a group as hit upon probing anywhere in its selected block, even if the bit is zero or the probed index is infeasible. Write \(H\) for the number of hit groups, \(Q_i\) for the number of probes in group \(i\), \(Q\) for all probes. Then
\[
             \mathbb E H\le \sum_i \frac{2\mathbb E Q_i}{r_i+1}
                   \le \frac{2K}{M}\mathbb E Q.                   \tag{4}
\]
To prove this, fix the random tape and other groups, and run with group \(i\) entirely inactive. If this run visits \(t_i\) distinct candidate blocks in that group, the conditional hit probability is \(t_i/r_i\). The actual run is identical up to its first hit or stopping, including the choice of precisions. Thus
\[
 \mathbb E[Q_i\mid\text{tape, other groups}]
 \ge \frac{t_i(t_i+1)/2+(r_i-t_i)t_i}{r_i}
 \ge\frac{r_i+1}{2}\frac{t_i}{r_i}.
\]
This argument costs only queries on the prescribed distribution. Infinite mean cost already implies the lower bound. Otherwise, since every inactive choice has positive probability and the support is finite, all required runs terminate almost surely under the convention that nontermination has infinite cost. If nontermination after finitely many probes is allowed, count it as failure and use all probes ever made.

Condition now on the tape, all selected locations, and the final transcript augmented by the bits of the hit groups. The \(l=K-H\) unseen bits remain independent and fair. Indeed all completions of these bits reproduce every query, answer and stopping decision by induction. This conditioning is only for analysis and does not reveal the locations to the algorithm.

For any fixed output and any uniform upper bound \(S_{\max}\) on the sums, success forces \(S\) to lie in an interval of length at most \(2\epsilon S_{\max}\), since \(|S-\widehat S|\le \epsilon S_{\max}\). When \(l\ge1\), the conditional probability of this is at most
\[
       \left(1+\frac{2\epsilon S_{\max}}{a_*}\right)
           2^{-l}\binom{l}{\lfloor l/2\rfloor}
       \le \frac12+\frac{2\epsilon S_{\max}}{a_*\sqrt l}.          \tag{5}
\]
To see this, traverse the subsets of unseen bits along a maximal chain from a uniform permutation. Each added bit increases the sum by at least \(a_*\), so at most \(1+2\epsilon S_{\max}/a_*\) subsets on the chain qualify. A subset of size \(j\) occurs with probability \(1/\binom lj\). Summing gives the first inequality. The central binomial mass is at most both \(1/2\) and \(1/\sqrt l\) for \(l\ge1\), by its elementary recurrence.

It suffices to obtain conditional success at most \(7/12\) whenever \(H\le K/2\). Indeed (4) and Markov give unconditional success at most
\[
                   7/12+4\mathbb E Q/M,
\]
so mean success \(2/3\) requires \(\mathbb E Q\ge M/48\).

## Fine accuracy, \(m\epsilon^4\le1\)

Take
\[
 M=K=\left\lfloor c\min\{m,(m/\epsilon)^{2/5}\}\right\rfloor,
 \quad W=\left\lfloor T/(4M)\right\rfloor,
 \quad h=\min\{1,\alpha W^2/m\}.
\]
The fixed \(c>0\) can be made small enough that \(W\ge1\), \(W\asymp m/M\) and all \(M\) blocks fit. The comparison constants can be chosen independently of all smaller \(c\). Each group has a single block. By (3), \(a_*\gtrsim Wh\) and \(S_{\max}\lesssim m\). For \(l\ge M/2\),
\[
 \frac{\epsilon S_{\max}}{a_*\sqrt l}
   \lesssim \epsilon\sqrt M/h
   \lesssim \epsilon\sqrt M+\epsilon M^{5/2}/m
   \le \sqrt c+c^{5/2}
\]
up to a fixed constant. The first term uses \(\epsilon\le m^{-1/4}\) and \(M\le c(m/\epsilon)^{2/5}\). Choose \(c\) small enough for (5) to give the required \(7/12\). This includes the linear saturation at \(\epsilon\le m^{-3/2}\) using the same mantissa precision for every accuracy in that range.

## Coarser accuracy, \(x=m\epsilon^4\ge1\)

Choose a large fixed integer \(g\), put \(\gamma=2^{-g}\), \(h_0=2g\), and take
\[
 \begin{aligned}
 h&=h_0+\lceil\log_2(2+x)\rceil,&
 W&=\lceil\sqrt{mh/\alpha}\rceil,\\
 M&=\left\lfloor\frac{2T-1}{2W+1}\right\rfloor,&
 K&=\max\{1,\lfloor\gamma/\epsilon^2\rfloor\}.
 \end{aligned}
\]
Then (2) holds, the blocks fit, and \(M\asymp\sqrt{m/h}\) uniformly for sufficiently large \(m\). Constants in this last comparison can be fixed independently of \(\gamma\), letting the starting order depend on \(\gamma\). In particular
\[
 \frac{K}{M}\lesssim\sqrt{h/m}+\gamma\sqrt{h/x}
       \lesssim o_m(1)+\gamma\sqrt{1+h_0},
 \qquad
 \frac{Ka_*}{m}\gtrsim
       \gamma 2^{h_0}\frac{(2+x)\sqrt h}{\sqrt x}.
\]
The second inequality uses \(K\ge\gamma/(2\epsilon^2)\). Hence a sufficiently small fixed \(\gamma\) guarantees both \(K\le M\) and \(Ka_*\ge S(D)\), since \(\gamma 2^{h_0}=1/\gamma\). Take \(S_{\max}=(1+D_*)Ka_*\).

For \(K\ge2\), \(l\ge K/2\), the second term of (5) is at most \(2\sqrt2(1+D_*)\epsilon\sqrt K\le2\sqrt2(1+D_*)\sqrt\gamma\). Choose \(\gamma\) small enough that this is at most \(1/12\) as well. For \(K=1\) and no hit the two sums have ratio at least two, since \(a_*\ge S(D)\). Their relative-error intervals are disjoint for every \(\epsilon\le1/4\). Thus the same success bound holds. The cost is \(\Omega(M)=\Omega(\sqrt{m/\log(2+x)})\).

Finally \((m/\epsilon)^{2/5}=\sqrt m\,x^{-1/10}\). For \(x\ge1\), \(x^{-1/10}\sqrt{\log(2+x)}\) is bounded. For \(x\le1\), the power term dominates up to constants. Combining the regimes and using \(m\asymp n\) proves (1).

## Access and scope

The jet is realized by \(\sum_{s=0}^nG_s(t-c)^s/s!\). The private data may be a table, with one location and one bit per group. At fixed tolerance only boundedly many groups are needed, even one for \(\epsilon=1/4\). Each multiplier uses rational log-base-two input of \(O(\log m)\) bits and height \(O(\log m)\). Elementary rounded exponential evaluation and dyadic multiplication as in [PeakProb](PeakProb.md) give exact dyadic values with \(O(\log m)\)-bit mantissas and signed binary exponents. Unchanged values have identical encoding. No timing, memory-address or representation information is exposed. Exact replies suffice for every coupling, and any fixed relative-precision rounding rule can be simulated from them. The lower bound makes no claim about bit complexity of summation or access to a visible symbolic formula.

## Addendum. Matching upper bound for \(x=n\epsilon^4\ge1\)

Use the constant-accuracy progression setup of [PeakUpper](PeakUpper.md), independently of the desired final precision. Write \(z_i=p_s f_i\), \(y_i=\log_2 f_i\), \(\Delta^2 y_i\le\kappa/n\), with \(p_s\le P\le2p_s\) on each progression and cached probes \(f_i\le U_i\le2 f_i\). This needs only constant relative precision at this stage. For sufficiently large \(n\) take
\[
 T=\max\{2,\lfloor \log_2(2+x)/32\rfloor\},\qquad
 W=\max\{2^j:j\ge0,\ \kappa 2^{2j}/n\le T\}.
\]
Use the same dyadic cells, neighbor tests and bisections as in PeakUpper. Its proof uses only \(T\ge2\) and \(\kappa W^2/n\le T\). Thus \(J=\operatorname{polylog}(n)\) progressions cost \(O(J\log n+n/W+\kappa W/T)=O(\sqrt{n/\log(2+x)})\) probes.

For every nonsingleton accepted leaf \(A\) with adjacent equal-length charging interval \(B_A\), the secant proof there gives the stronger **pointwise** inequality
\[
               z_i\le E_A\le 2^{4T+4}\min_{j\in B_A}z_j
                    \qquad(i\in A).
\]
Indeed the anchor log value exceeds any neighbor's by at most \(2T+1\), and the envelope is \(2^{2T+1}P U_{\mathrm{anchor}}\). The leaves are disjoint across all scales. At any height \(t>0\), each \(B_A\) with \(\min_{B_A} z\ge t\) lies inside one consecutive component of \(\{i:z_i\ge t\}\). Its leaf lies inside that component enlarged on both sides by the component's own length. Thus all such leaves together have length at most three times the size of the superlevel set. Integrating in \(t\) and adding singletons at factor four gives
\[
             \sum_A |A|E_A\le R Z,\qquad R=4+3\cdot2^{4T+4}.
\]
There is no sum over refinement depths in this ratio.

Round envelope weights upward as in PeakUpper to give total \(Q\le2RZ\), and sample proportionally to the rounded weights using fresh randomness. For the exact sampled ratio \(X\) of term to rounded envelope, \(0\le X\le1\) and \(\mu=\mathbb E X=Z/Q\ge 1/(2R)\). Take \(\lceil128 R/\epsilon^2\rceil\) draws. Chebyshev gives relative error at most \(\epsilon/2\) with failure probability at most \(1/16\). Evaluate sampled ratios to relative error \(\epsilon/32\) and round with additive error at most \(\epsilon/(64R)\), then round the final product with \(Q\) to relative error \(\epsilon/32\). This fits relative error \(\epsilon\) even for adversarial errors. Request individual jets to relative precision \(\epsilon/256\) at sampled points and recompute the known coefficient factors there to this precision or better. No fine repartition is required. The additional query count is
\[
 O(R/\epsilon^2)=O\!\left(\sqrt n\,(2+x)^{1/8}/\sqrt x\right)
      =O\!\left(\sqrt{n/\log(2+x)}\right)
\]
for all \(x\ge1\). Zero detection uses only the known support and integer feasibility. The addendum concerns query counts in the coarser regime.
