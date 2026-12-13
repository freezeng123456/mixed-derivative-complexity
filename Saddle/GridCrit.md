# Internal audit of the discrete summation rule

I checked [LogSum.md](LogSum.md) and the tercile search in [Composition.md §4](Composition.md). The rule passes for exact and adversarial one-sided relative answers. This is a mathematical check internal to the project. No claim of priority or external review is intended.

The rule survives a larger class of inputs. For a known interval of \(L\) integers and a fixed known upper bound \(C\ge0\), assume
\[
 h_i>0, \qquad \Delta^2\log h_i\le 2C/L^2,
 \qquad \Delta^2 v_i=v_{i-1}-2v_i+v_{i+1}.
\]
In particular \(h_i=f_i\exp(C i^2/L^2)\) works for log-concave \(f\), even at an arbitrary integer origin. With only queries \(u_i\le h_i\le(1+\tau)u_i\), where \(\tau=\epsilon/256\) and \(0<\epsilon\le1/2\), the sum has a deterministic relative \(\epsilon\) approximation using
\[
 O\big((1+\sqrt C)(\log(2L)+\epsilon^{-1/2})\big)
\]
queries. The extra bit cost is polynomial in \(\log(2L),1/\epsilon\), and the input and answer lengths for fixed \(C\). An integer bound on \(C\) suffices, so no oracle for the multiplier or its derivatives is needed.

## Audit of the original argument

Write \(R=1+\tau\). The proof also permits using a search oracle of ratio \(R'\le1+2\tau\) while retaining the same grid parameter \(\tau\). Below, set \(R'=R\) for the original theorem. The estimates use only \(R'\le9/8\) until the final relative-error conversion.

**Peak and threshold searches.** For tercile points \(x<y\), the discarded length on the left of \(x\) is at most \(y-x\). If \(u_x\le u_y\) then concavity gives
\[
 f_i/f_x\le(f_x/f_y)^{(x-i)/(y-x)}\le R' \quad(i\le x\text{ discarded}).
\]
Each discarded value thus has a recorded witness within a factor \((R')^2\), also for a right discard after reflection. This uses the maximum over *all* recorded answers. Choosing just the final surviving index would lose that guarantee. Clipping at \(f_p\) preserves discrete log concavity since the minimum of two concave logs is concave. The clipped sequence \(F\) on each side starts at its maximum. Cache repeated answers, take \(M=u_p\), and let \(v_i=\min(M,u_{p\pm i})\).

Bisection needs opposite labels at its two ends only. The last inside point \(d-1\) guarantees the true lower bound on all earlier indices by monotonicity of \(F\). The first outside point in the resulting adjacent pair gives \(F_d<R'M/2\). If it is a sentinel, extend \(F\) by zero, avoiding any ratio with a zero denominator. Step-\(d\) ratios on the positive part decrease, so \(F_{jd}\le F_0(F_d/F_0)^j\le M(R'/2)^j\) for \(j\ge1\). Counting the center at least \(M\) and the other \(d_++d_- -2\) inner entries at least \(M/2\) proves the mass estimate. A side with no entries gives \(d=1\).

**Brackets.** The new outside endpoint \(\min(l+1,2jd)\) is valid since \((R'/2)^2<1/2\). If the previous upper endpoint is still outside, its lower endpoint remains inside the weaker threshold. Reusing the bracket adds no retained points and no new gap. Otherwise \(a_j\ge b_{j-1}\), so the new retained part and the gap advance the covered prefix exactly. If \(\tau d<1\), width one leaves *zero* skipped integers. In general there are at most \(w-1\le \tau d\) skipped integers per advance. Neither bracket monotonicity nor this accounting requires monotone oracle answers. From the preceding outside value and the new inside value the retained ratio is at most \(2R'\), including a first interval starting at distance one. The first interval can be empty when \(d=1\).

Gaps cost at most \(2R'\tau dM\). Put \(r=\lceil\log_2(1/\tau)\rceil\), \(J=4r\). The final tail in units of \(dM\) is bounded by \((9r+3)2^{-4r}\le\tau\), using \((R'/2)^2<1/2\), \((1-R'/2)^{-1}<3\), and \((9r+3)2^{-3r}<1\) for \(r\ge4\). Bisection after the two half-height searches costs \(O(\sum_{j\le J}\log(2j/\tau))\), since \(d/w\le2/\tau\). This is \(O(\tau^{-1/2})\).

**Interpolation.** For a retained interval \([a,b]\) let \(A=\log(2R')\), \(z_i=1-F_{i+1}/F_i\), \(d_i=F_i-F_{i+1}\). Then \(0\le z_i\le z_{i+1}\), \(\sum z_i\le A\), and \((b-i)z_i\le A\). The identity
\[
 d_i-d_{i-1}=F_i(z_i-z_{i-1})-d_{i-1}z_{i-1}
\]
justifies replacing the last \(z_{i-1}\) by \(z_i\) in the absolute bound of LogSum. The first contribution, weighted by \(b-i\), is at most \(F_a\sum z_i\) by telescoping. The second is at most \(A\sum d_{i-1}\le AF_a\). Thus
\[
 \sum_{a<i<b}(b-i)|\Delta^2 F_i|\le 2AF_a. \tag{1}
\]
On a cell \([x,y]\), summing the chord minus a hinge \((z-i)_+\) at interior integers gives exactly \((i-x)(y-i)/2\). This proves the stated bound for any sequence on the cell, with no sign constraint on second differences.

Set \(t=(b-a)/m^2\). Every nontrivial cell between consecutive distinct nodes comes from some consecutive \(k-1,k\) in the original list, even with duplicates. Its width is \(q=\lfloor tk^2\rfloor-\lfloor t(k-1)^2\rfloor\). Widths zero and one contribute no error. For \(k=1\), \(q\le t\) and \(y=b\), so \((i-x)(y-i)\le t(b-i)\) directly. For \(k\ge2\), \(q\ge2\) implies \((2k-1)t>1\), hence \(q<2(2k-1)t\). Every interior integer satisfies \(b-i\ge \lfloor t(k-1)^2\rfloor+1>t(k-1)^2\). Thus for \(k\ge2\),
\[
 (i-x)(y-i)\le q^2/4\le9t(b-i).
\]
This includes \(t<1\) and the largest ratio at \(k=2\). With (1) the absolute error is at most \(9AF_a(b-a)/m^2\). Singletons require one sample. The cell weights are nonnegative half-integers after counting each shared endpoint once.

**Budget.** The proposed ceiling for \(m_j\) gives \(D_j/m_j^2\le\tau d(16/9)^{j-1}\). Since \(F_a\le R'M2^{1-j}\), even replacing \(A\) by one gives error at most \(81R'\tau dM<92\tau dM\) per side. The sample count follows from \(D_j\le2jd\) and convergence of \(\sum\sqrt j(3/4)^{j-1}\). The skipped mass costs less than \(4\tau dM\). The center is included just once. Each ideal rule thus has absolute error at most \(192\tau\) times the clipped mass. This holds for every resulting grid, so dependence of the grid on the oracle transcript causes no extra error. Using observed clipped values and returning to the original mass gives the stated interval \([(1-192\tau)R^{-3},1+192\tau]\) for the estimate divided by the true sum, before rounding.

## Extension when only the product is observed

Choose an integer \(K\ge C\), for example \(\lceil C\rceil\) if supplied. Split the support into \(B=\min(L,\max(1,\lceil\sqrt{32K}\rceil))\) consecutive blocks of sizes differing by at most one. Return zero for an empty support. Singletons can be queried directly. On a block starting at \(s\) of diameter \(D_0>0\), put
\[
 W_i=\exp\big(K(i-s)^2/L^2\big),\quad g_i=h_i/W_i,\quad
 \alpha=K D_0^2/L^2\le1/32,\quad E=e^\alpha\le32/31 .
\]
Indeed \(D_0\le\lceil L/B\rceil-1<L/B\). Now \(\Delta^2\log g\le0\). The recentering leaves any large linear tilt inside \(g\).

At a queried index compute a rational upper bound \(W_i\le U_i\le (1+\tau/2)W_i\). Search on \(q_i=u_i/U_i\) with ratio \(R'=R(1+\tau/2)\le1+2\tau\). Use \(q\) exactly as the unweighted search used \(u\), including clipping for the brackets, while keeping the grid tolerance \(\tau\). For the sum use the same positive rule directly on the *original* answers \(u\), including the peak. No sum of exponential weights needs evaluation.

To verify this, let \(F_i=\min(g_p,g_i)\) and \(V_i=W_iF_i\), indexed on either side by distance from the selected peak. Then
\[
 V_i\le h_i\le(R')^2V_i,\qquad V_i/R\le u_i\le (R')^2 V_i .
\]
The gap and tail costs for \(V\) are bounded by \(E(2R'+1)\tau d M<4\tau dM\). Since \(W\ge1\), the lower bound on block mass still holds for \(V\).

It remains to check the interpolation estimate on \(V\). Along either orientation, \(W\) is convex, lies in \([1,E]\), has consecutive differences of one sign, and has step differences bounded in magnitude by \(2\alpha E/D_0\) by differentiation. On a retained interval \([a,b]\), write
\[
 \Delta^2 V_i=W_i\Delta^2F_i+F_i\Delta^2W_i
 +\sum_{\sigma=\pm1}(W_{i+\sigma}-W_i)(F_{i+\sigma}-F_i).
\]
The first term has weighted absolute sum at most \(2AEF_a\) by (1). For the second, \(\sum_{a<i<b}\Delta^2 W_i\) equals the last first difference minus the first. They have the same sign, so the sum is at most \(2\alpha E/D_0\). Multiply by at most \(D_0F_a\). For the cross terms use \(b-i\le D_0\) and total variation of \(F\) at most \(F_a\) in each direction. Consequently
\[
 \sum_{a<i<b}(b-i)|\Delta^2V_i|
 \le E(2A+6\alpha)F_a
 \le \frac{32}{31}\left(\frac53+\frac6{32}\right)F_a<2F_a ,
\]
where \(A\le\log(9/4)<5/6\). Hence the same \(9F_aD_j/m_j^2\) bound and the same \(192\tau\) budget hold for the ideal rule applied to \(V\). Positivity of the weights gives, before rounding, for \(T=\sum h_i\),
\[
 \frac{1-192\tau}{R(R')^2}
 \le\frac{\widehat T}{T}
 \le(1+192\tau)(R')^2.
\]
The bound holds blockwise and thus globally. It lies inside \([1-197\tau,1+198\tau]\) for \(\tau\le1/512\). Exact answers are a special case.

## Finite arithmetic

For \(x=K(i-s)^2/L^2\in[0,1/32]\) the exponential series through degree \(n=\lceil\log_2(4/\tau)\rceil\) has residual at most \(2(1/32)^{n+1}\le\tau/2\). Add \(\tau/2\) to this rational partial sum to obtain \(U_i\). Its bit length is polynomial in \(\log(2L),\log(1/\tau)\) and the supplied rational tolerance length for fixed \(K\). All search comparisons can use rational mantissas with separate binary exponents. Check bit lengths first and align mantissas only when exponents are sufficiently close. The grid ceiling is the least positive integer \(m\) satisfying \(m^2\tau d\ge D_j(9/16)^{j-1}\) and requires no floating point square root.

Take \(M_*\) to be the maximum of the block search peaks \(M\), using \(u_i\) for a singleton. Then \(T\ge M_*\) and every positive-rule sample satisfies \(u_i\le E(R')^2 M_*<2M_*\). Round each \(u_i/M_*\) down to multiples of \(2^{-P}\le\tau/L\). An exponent comparison alone suffices for ratios far below the cutoff. The sum of the weights is at most \(L\), giving absolute loss at most \(\tau M_*\). Multiply back once, with another relative \(\tau\) if a dyadic output is required. The total relative error is below \(256\tau=\epsilon\). The same arithmetic applies to the unweighted clipped samples. Query indices may be given locally on the support, or the starting index length included in the input length.
