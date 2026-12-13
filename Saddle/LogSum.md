# Summing a discrete log-concave sequence in few point queries

Private proposed lemma, 13 December 2026. This improves the last step of [the composition algorithm](Composition.md). The lemma concerns oracle calls. Each call to an underlying matching algorithm can be expensive.

## Statement

Let \(f\) be positive and log concave on a known interval of \(L\) integers. Given \(0<\epsilon\le1/2\), suppose a query at any index gives \(u_i\le f_i\le R u_i\), \(R=1+\tau\), \(\tau=\epsilon/256\). Oracle errors may be adversarial. With
\[
                O\left(\log(2L)+\epsilon^{-1/2}\right)
\]
deterministic point queries one can approximate \(\sum f_i\) to relative error \(\epsilon\). Exponents in the point answers may be stored in binary. The number of extra bit operations is polynomial in \(\log(2L),1/\epsilon\) and the answer lengths. Oracle calls require relative precision proportional to \(\epsilon\). Empty intervals give zero.

## 1. Find the scale

Use the tercile search of [§4](Composition.md), recording both points compared and all final candidates. The largest observed lower answer \(M=u_p\) obeys \(M\le f_p\le\max f\le R^2M\). Cache the observations. On each side of \(p\), use distances \(0\le i\le l\) and write
\[
           F_i=\min(f_p,f_{p\pm i}),\qquad v_i=\min(M,u_{p\pm i}).
\]
Then \(v_i\le F_i\le Rv_i\) and \(f_{p\pm i}/R^2\le F_i\le f_{p\pm i}\). The log of \(F\) is concave as the minimum of two concave functions. It is nonincreasing since it starts at its maximum. Extend it by zero outside its interval of support. Let \(H\) be the sum of \(F\) on both sides counting \(p\) only once.

Bisect between \(0\) and \(l+1\) on each side at threshold \(M/2\) to get adjacent indices \(d-1,d\) with \(v_{d-1}\ge M/2,\ v_d<M/2\), using a zero sentinel. Monotone oracle answers are unnecessary. For the two resulting distances,
\[
 H\ge (d_++d_-) M/2,\qquad F_{jd}\le M(R/2)^j\quad(j\ge1).          \tag{1}
\]
Indeed the first \(d-1\) side entries are at least \(M/2\), and a log-concave sequence has nonincreasing ratios at step \(d\). Use \(F_d<RM/2,\ F_0\ge M\).

## 2. Separate the ranges of values

On one side put \(\theta_j=M 2^{-j}\) and \(J=4\lceil\log_2(1/\tau)\rceil\). We use increasing brackets \((a_j,b_j)\) for the levels \(1\le j\le J\), with
\[
       v_{a_j}\ge\theta_j,\quad v_{b_j}<\theta_j,\quad
       1\le b_j-a_j\le w=\max(1,\lfloor\tau d\rfloor).
\]
Set \((a_1,b_1)=(d-1,d)\). At the next level reuse the previous bracket if its upper index is still below threshold. Otherwise start there as an inside point and bisect against \(\min(l+1,2jd)\) until the width is at most \(w\). The latter endpoint is outside by (1) since \((R/2)^2<1/2\). Both sequences of indices are nondecreasing. The work after finding \(d\) is \(O(\sum_{j\le J}\log(2j/\tau))\) queries because \(d/w\le2/\tau\).

Keep each nonempty interval \([b_{j-1},a_j]\) using \(b_0=1\). These intervals are disjoint. Their left and right endpoint values have ratio at most \(2R\) and their left value is at most \(R M 2^{1-j}\). This follows by monotonicity of \(F\) and the two bracket inequalities. The same upper bound applies to the following gap when a bracket advances. Repeated brackets leave the old gap unchanged. There are fewer than or equal to \(\tau d\) skipped indices per advancing bracket, so all such gaps cost at most \(2R\tau dM\). At and beyond the last upper endpoint the mass is at most
\[
      dM\left[2JR 2^{-J}+\frac{(R/2)^{2J}}{1-R/2}\right]\le\tau dM.
\]
Use monotonicity to \(2Jd\), then (1). The final inequality follows from \(R\le9/8,\ \tau\le1/16\) and the choice of \(J\).

## 3. Quadratic spacing on a single retained interval

For \([a,b]\) with \(D=b-a>0\), suppose \(F_a/F_b\le 2R\). Put \(A=\log(2R)<1\). For integer \(m\ge1\) take the distinct nodes
\[
              b-\left\lfloor D k^2/m^2\right\rfloor,\quad 0\le k\le m.
\]
Sum the linear interpolant of the endpoint values at all integers, counting each shared endpoint once. This uses nonnegative weights. On an interval \([x,y]\) the sum over the integers strictly between its endpoints is \((y-x-1)(F_x+F_y)/2\). A singleton interval needs just one value.

The absolute error for exact queries is at most
\[
                            9A F_a D/m^2.                          \tag{2}
\]
To prove it, put \(s_i=\log(F_i/F_{i+1})\), \(u_i'=1-e^{-s_i}\), and \(d_i=F_i-F_{i+1}=F_i u_i'\) for \(a\le i<b\). The \(s_i\) are nonnegative, nondecreasing and sum to at most \(A\). It follows that
\[
 \sum_{i=a+1}^{b-1}(b-i)|d_i-d_{i-1}|
 \le F_a\sum_i (b-i)(u_i'-u_{i-1}')+\sum_i(b-i)d_{i-1}u_i'
 \le 2 A F_a .
\]
The first sum telescopes and \(\sum u_i'\le A\). The second uses \((b-i)u_i'\le A\).

For any two consecutive nodes \(x<y\), the error in the sum is bounded by
\[
             \tfrac12\sum_{x<i<y}(i-x)(y-i)|d_i-d_{i-1}|.
\]
This follows by decomposing the sequence into an affine part and the hinges \((z-i)_+\), whose summed interpolation error is exactly \((i-x)(y-i)/2\). Set \(t=D/m^2\). The interval corresponding to \(k=1\) has width at most \(t\), giving \((i-x)(y-i)\le t(b-i)\). If \(k\ge2\) and the width is at least two, then \(y-x\le(2k-1)t+1\le2(2k-1)t\) and \(b-i>(k-1)^2t\). Consequently \((i-x)(y-i)\le(y-x)^2/4\le9t(b-i)\). Duplicate nodes add zero. Summing proves (2).

## 4. Query and error budgets

For a retained interval of positive length \(D_j=a_j-b_{j-1}\) use
\[
            m_j=\left\lceil\sqrt{D_j/(\tau d)}\,(3/4)^{j-1}\right\rceil.
\]
Since \(D_j\le2jd\), the sum of node counts is \(O(J+\tau^{-1/2})\) per side. Integer comparisons suffice to take the ceilings. The accumulated interpolation error per side is at most
\[
            9R\tau dM\sum_{j\ge1}(8/9)^{j-1}<92\tau dM .
\]
Adding the skipped mass costs less than \(4\tau dM\) per side. Include the peak once. By (1) the ideal rule has error at most \(192\tau H\). Replacing all samples by \(v_i\) decreases this positive rule by at most a factor \(R\). The clip defining \(F\) costs at most \(R^2\). Thus the lower ratio to the original sum is at least \((1-192\tau)R^{-3}\), and the upper ratio is at most \(1+192\tau\).

For finite arithmetic divide each \(v_i\) by \(M\), discard only by downward rounding to a multiple of \(2^{-P}\le\tau/L\), and multiply by \(M\) once at the end. The weights add to at most \(L\), since the rule integrates constants exactly on the retained indices. This costs at most \(\tau M\) and avoids ever aligning exponentially distant binary exponents. The available slack covers this and final rounding. The bracket costs in §2 are \(O(\log^2(1/\tau))=O(\tau^{-1/2})\). The initial peak and two half-height searches cost \(O(\log(2L))\). This proves the bound.

The guarantee uses discrete log concavity of the exact sequence only. The noisy values themselves may violate both log concavity and monotonicity.
