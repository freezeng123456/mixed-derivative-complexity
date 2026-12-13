# One hidden peak against randomized adaptive queries

Private internal proof, 13 December 2026. The input construction uses [CircuitCrit §§2–3](CircuitCrit.md) and [CircuitJet §§2,5](CircuitJet.md). The probability argument below uses only point access. A [matching upper bound](PeakUpper.md) is separate.

Fix a nonnegative integer matrix \(V\) with nonzero columns and \(\mathbf1\notin\operatorname{row} V\), any fixed positive rational weights \(w\), and any fixed \(C>C_*(w)\) as in [Toric §1](Toric.md). On a fixed target ray in the relative interior of the column cone, for every sufficiently large order in a fixed arithmetic progression, estimating
\[
 Z(G)=\sum_{Vk=N,\ k\in\mathbb Z_{\ge0}^q}G_{|k|}\prod_i w_i^{k_i}/k_i!
\]
to relative error \(1/4\) with success probability at least \(2/3\) on every input requires worst-case expected \(\Omega_{V,w,C}(\sqrt{n/\log n})\) jet queries, \(n=\|N\|_1\). This holds for adaptive queries with exact replies, even on a uniform distribution supported entirely on inputs with exactly one hidden peak in the multiplier relative to the baseline.

## Construction independent of the algorithm

Use the rational tilt \(a_i=w_i\xi^{v_i}\) with \(R(a)<C\) from CircuitCrit §3. Let \(m\) run through multiples of its denominator, \(N=mVa\), \(s_0=m\sum_i a_i\), and use the positive dyadic baseline \(D\) there. Then \(n\asymp m\). For fixed \(d,\delta,\sigma,b,B_0>0\), with \(d\) integral, \(T=\lfloor\delta m\rfloor\), \(I=[s_0-dT,s_0+dT]\), and \(r=\operatorname{rank}(V;\mathbf1^\top)\), the needed facts are
\[
 \begin{aligned}
 &\Delta^2\log D_s\le\log(1+C/s)-2\sigma/m &&(s\text{ interior to } I),\\
 &\xi^N Z(D)\le B_0(2T+1)m^{-r/2},\\
 &\xi^N D_s\sum_{Vk=N,\ |k|=s}\prod_i w_i^{k_i}/k_i!\ge b m^{-r/2}
       &&(s=s_0+dt,\ |t|\le T,\ t\in\mathbb Z).
 \end{aligned}
\]
The unperturbed curvature promise holds everywhere else. In particular feasibility is needed only at the displayed progression, where \(k=ma+tz\) with \(Vz=0,\ \mathbf1^\top z=d\) remains positive by the choice of \(\delta\). The upper bound includes all other orders. Multiplying by the common \(\xi^N\) is valid term by term.

Put \(h=4\lceil\log_2 m\rceil\), \(W=\lceil\sqrt{16hm/(\sigma d^2)}\rceil\). Pack
\[
 M=\left\lfloor\frac{2T-1}{2W+1}\right\rfloor=\Theta(\sqrt{n/\log n})
\]
consecutive disjoint integer blocks \([j-W,j+W]\) inside \([-T+1,T-1]\). Draw the center \(J\) uniformly from the \(M\) centers and independently draw \(H\) uniformly from \(\{h,2h\}\). At each integer \(s\in[0,n]\), multiply \(D_s\) by a dyadic approximation to
\[
  2^{H\phi(((s-s_0)/d-J)/W)},\qquad \phi(y)=(1-y^2)_+^2.
\]
Use absolute natural-log error at most \(m^{-3}\), clamp to \([1,2^H]\), and return exactly one off the open block and exactly \(2^H\) at its center. Use the same canonical encoding as the baseline whenever the value agrees. The ideal log multiplier is continuously differentiable and has second derivative at most \(8H\log(2)/(d^2W^2)\le\sigma/m\) on each smooth piece. Triangular averaging and rounding give at most \(\sigma/m+4m^{-3}\) extra second difference. The endpoints of \(I\) and their nearest neighbors are unchanged. Hence all inputs are positive and obey the curvature promise. Counts at missing residues are harmless since the multiplier is defined even there.

Every low-height sum is at most \(2^h Z(D)\). Each high-height sum is at least \(2^{2h} b m^{-r/2}/\xi^N\) by its center alone. Their ratio is at least \(2^h b/[B_0(2T+1)]>5/3\) for large \(m\). The two relative-error intervals are disjoint.

## Coupling and cost

Fix all algorithmic randomness. Run the baseline transcript and let \(t\le M\) count distinct blocks probed before stopping, counting a query whenever its real coordinate \((s-s_0)/d\) lies in that block. Every query hits at most one block. If \(J\) was missed, both height choices give the same transcript and output as the baseline, by induction on adaptive queries. Thus even with exact replies,
\[
 d_{\rm TV}(\mathcal L(\text{transcript}\mid H=h),
              \mathcal L(\text{transcript}\mid H=2h))
 \le \mathbb E_D[t]/M,\qquad
 \Pr(\text{success})\le\tfrac12+\mathbb E_D[t]/(2M).
\]
The coupling uses the same random tape and center in the two worlds. It includes requested precisions, stopping and output, with no timing or representation side channels. A fixed answer rule for rounded requests gives the same argument.

If the expected number of queries on every valid input, including \(D\), is at most \(B\), then \(\mathbb E_D[t]\le B\), giving \(B\ge M/3\) at success \(2/3\). Even if one budgets only the uniform peaked distribution, on a fixed tape the \(i\)-th distinct block reached needs at least \(i\) queries before the two executions can differ, and a missed block needs at least \(t\) queries. The mean query cost there is therefore at least
\[
 \mathbb E_D\left[\frac{t(t+1)/2+(M-t)t}{M}\right]
 \ge \frac{M+1}{2M}\mathbb E_D[t].
\]
This gives \(B\ge(M+1)/6\) for mean success \(2/3\) under this single preselected distribution. The argument still applies if the baseline is outside a promised family by treating a nonterminating run as a failure and counting all distinct blocks ever reached.

## Representation

The private integer \(2\,\mathrm{index}(J)+\mathbf1_{H=2h}\) needs \(O(\log n)\) bits. The fixed tilt and all regular packing parameters can be public. CircuitCrit §2 computes the baseline with polynomial cost in \(\log n\) using a fixed contraction and rounded elementary series. The ideal multiplier's binary logarithm is a rational of \(O(\log n)\) bits. Split off its integer part and evaluate the remaining power on \([0,1]\) to the stated accuracy with guard bits, then clamp. The product of dyadics still has an \(O(\log n)\)-bit mantissa and a signed binary exponent of \(O(\log n)\) bits, since the baseline log magnitude is \(O(n\log n)\). Returning a requested \(p\)-bit approximation costs \(\mathrm{poly}(\log n+p)\). These jets occur at zero for the polynomial \(\sum_{s=0}^n G_s X^s/s!\). The oracle hides its private integer, as required by point access.
