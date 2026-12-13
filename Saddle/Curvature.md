# Bulk curvature of weighted matching numbers

Private internal derivation, 13 December 2026. All estimates below concern labelled matchings. They use no spectral gap, no parity condition on the order, and no limiting graph. The argument proves the needed estimate directly, without any claim of priority.

The local Bernoulli estimate in §3 also follows from previously published expansions. See [the literature comparison](SharpPrior.md). Here the direct Fourier proof supplies explicit constants.

## Statement

Let \(W=W^\top\) be an entrywise nonnegative matrix of order \(l\) with \(W_{ij}\le B/l\). Write \(m_k\) for the sum of products of the weights of disjoint unordered pairs of distinct labels, over matchings of size \(k\). The diagonal is ignored in matchings. Assume either

1. \(\left|\sum_j W_{ij}-1\right|\le R/l\) at every vertex, or
2. \(W_{ij}\ge b/l\) for every \(i\ne j\), with \(b>0\).

For fixed \(0<\delta\le1/4\), all sufficiently large \(l\), and every integer \(\delta l\le k\le(1/2-\delta)l\), the three coefficients are positive and
\[
 \log\frac{m_{k-1}m_{k+1}}{m_k^2}
 \le -\frac1k-\frac4{l-2k}+\frac{C}{l^2}.                       \tag{1}
\]
In case 1 this is equality up to \(O(l^{-2})\). Deleting at most \(s\) labels from a stochastic matrix of order \(n\) with entries at most \(B/n\) gives case 1 with \(R=sB\), \(l=n-\#\text{deletions}\). All constants and thresholds can be computed from the displayed hypotheses.

## 1. Deleting a label and bounding the tilt

Write \(Z_H(z)=\sum_j m_j(W_H)z^j\) for any induced set \(H\). Give each matching probability proportional to its weight times \(z^{\#\mathrm{pairs}}\). Use the constants
\[
 L=\begin{cases}\delta^{-2}&\text{in case 1},\\
                 1/(b\delta^2)&\text{in case 2},\end{cases}
 \qquad T=LB,\quad a=(1+T)^{-1},\quad q=1-a .
\]
For \(0<z\le L\) let \(p_i^H=Z_{H-i}/Z_H\) be the probability that \(i\) is unmatched, \(h_i^H=-\partial_{\log z}\log p_i^H\), and \(x_j=zW_{ij}p_j^{H-i}\) for \(j\in H-i\). Separating the partner of \(i\), then differentiating, gives
\[
 p_i^H=\frac1{1+\sum_jx_j},\qquad
 h_i^H=\frac{\sum_j x_j(1-h_j^{H-i})}{1+\sum_j x_j}.              \tag{2}
\]
Thus \(a\le p_i^H\le1\), and induction gives
\(a(1-p_i^H)\le h_i^H\le1-p_i^H\le q\).

Let \(D_p,D_h\) be the maxima of the absolute changes of \(\log p_i^H,h_i^H\), respectively, under deleting any one other vertex from any induced set. Removing its summand in (2) costs at most \(T/l\) for each expression. For the remaining summands interpolate linearly in \(\log p_j^{H-i}\), dropping zero weights. For the first expression take its logarithm. The absolute sums of the derivatives in those coordinates are at most \(q\) for both expressions, since for the second the derivative is \(x_j(1-h_j^{H-i}-h_i^H)/(1+\sum x_j)\). Varying the child values of \(h\) costs at most \(qD_h\). Hence
\[
 D_p\le T/l+qD_p,\qquad D_h\le T/l+qD_p+qD_h,
 \qquad D_p\le T/(al),\quad D_h\le T/(a^2l).                     \tag{3}
\]

On the full set suppress \(H\). In case 1 let \(u=(1+zu)^{-1}\) be the positive solution. Comparison of (2) to this scalar equation gives
\[
 E:=\max_i|\log p_i-\log u|\le q(E+D_p)+L(R+B)/l,
 \qquad E\le K/l,\qquad K=LR/a+T/a^2 .                           \tag{4}
\]
Indeed replacing all child probabilities by \(u\) leaves only the row sum error and the dropped diagonal. At \(z=L\), \(u<\delta\), so if \(l\ge K/\delta\) the expected unmatched count is below \(2\delta l\).

In case 2 write \(M\) for the unmatched count. Adding or removing a pair gives
\[
 l-\mathbb E M=z\,\mathbb E\sum_{i\ne j\ \mathrm{unmatched}}W_{ij}
 \ge (zb/l)\mathbb E[M(M-1)].
\]
At \(z=L\), \(\mathbb E M\ge2\delta l\) would force the right side to be at least \(2l\) for \(l\ge1/\delta\).

In either case the mean matching size at \(L\) exceeds \(k\). The largest positive index is at least \(k+1\), and taking subsets proves positivity at all smaller indices. The derivative of the mean in \(\log z\) is the variance and is positive, so there is a unique \(z\in(0,L)\) with mean exactly \(k\). Fix this tilt.

## 2. The variance and its deficit

Let \(P_{ij}=z W_{ij}p_i p_j^{-i}\) for \(i\ne j\), where \(-i\) denotes deletion, and set \(P_{ii}=0\). This is the symmetric matrix of actual pair occupation probabilities. Put \(d=P\mathbf1=\mathbf1-p\), \(A=I+P\), \(\rho=2k/l\), and \(v=d-\rho\mathbf1\). Then \(aI\preceq A\preceq (2-a)I\). Equations (2) and (3) give
\[
 Ah=d+r,\qquad r_i=\sum_j P_{ij}(h_j-h_j^{-i}),\qquad
 \|r\|_\infty\le T/(a^2l),                                       \tag{5}
\]
with diagonal terms omitted. The vector \(y=A^{-1}\mathbf1\) lies in \([a,1]^l\) since \(y\mapsto\mathbf1-Py\) is a contraction preserving this box. The matching size variance \(V\) satisfies
\[
 \begin{aligned}
 V&=\tfrac12 p^\top h\ge a^2 k,\\
 V&=\mathbf1^\top h-k-\tfrac12\mathbf1^\top r
   =l-k-\mathbf1^\top A^{-1}\mathbf1+(y-\tfrac12\mathbf1)^\top r .
 \end{aligned}
\]
Here we differentiated \((l-\sum_i p_i)/2\), used \(p=2\mathbf1-A\mathbf1\), and solved (5). Since \(A\mathbf1=(1+\rho)\mathbf1+v\) and \(\mathbf1^\top v=0\), expansion of \(v^\top A^{-1}v\) gives the exact decomposition
\[
 V=V_*-\Delta+e,\qquad
 V_*=\frac{k(l-2k)}{l+2k},\qquad
 \Delta=\frac{v^\top A^{-1}v}{(1+\rho)^2}\ge0,\qquad
 |e|\le T/(2a^2).                                                 \tag{6}
\]
In case 1, (4) gives \(\|v\|_2^2\le\sum_i(p_i-u)^2\le K^2/l\), so \(\Delta\le K^2/(al)\). Case 2 allows a deficit of order \(l\). For example take \(W_{ij}=u_i u_j/l\), with \(u_i=1,2\) on two groups of equal size. By (2) and (3), \(p_i^{-1}=1+zu_i s+O(1/l)\) with \(s=l^{-1}\sum_j u_j p_j\ge a\). Since \(2k/l\le zB\), the two groups' unmatched probabilities differ by a positive constant for large \(l\). Thus \(\|v\|_2^2=\Omega(l)\), which gives the same lower bound for \(\Delta\).

## 3. Local coefficient inequality

The tilted size \(S\) is a sum of independent Bernoulli variables. For completeness, \(F_H(t)=t^{|H|}Z_H(t^{-2})\) satisfies
\[
 F_H/F_{H-i}=t+\sum_{j\in H-i} W_{ij}/(F_{H-i}/F_{H-i-j}).
\]
Induction for \(\Re t>0\) proves that all these ratios have positive real part and no denominator vanishes. Every nonzero complex argument outside the negative real axis has the form \(t^{-2}\) there. Hence all roots of \(Z\) are negative real and factoring \(Z(zs)/Z(z)\) proves the assertion.

For any such sum of integer mean \(k\), let \(Q_j=\Pr(S=k+j)\) and \(\phi(t)=\mathbb E e^{it(S-k)}\) on \([-\pi,\pi]\), extended by zero outside. Write \(c=2/\pi^2\), \(G=e^{-Vt^2/2}\). The identity \(|1-p+p e^{it}|^2=1-4p(1-p)\sin^2(t/2)\) implies \(|\phi|\le e^{-cVt^2}\). For \(V\ge1\), uniformly on the real line,
\[
 |\Re\phi-G|\le(2V t^4+8V^2t^6)e^{-cVt^2},\qquad
 |\Im\phi|\le4V|t|^3 e^{-cVt^2}.                                 \tag{7}
\]
To see this on \(|t|\le1\), set \(w=p e^{it}/(1-p+p e^{it})\) for one Bernoulli factor. Its centered log has third and fourth derivatives \(-i w(1-w)(1-2w)\) and \(w(1-w)(1-6w(1-w))\). The denominator of \(w\) has modulus at least \(1/2\), so the derivative bounds are \(20p(1-p)\) and \(28p(1-p)\). Summing and applying Taylor's theorem to the log modulus and continuous phase gives \(|\log|\phi|+Vt^2/2|\le2Vt^4\) and \(|\arg\phi|\le4V|t|^3\). Use \(1-\cos x\le x^2/2\) and the modulus bound. For \(|t|\ge1\) the modulus bound suffices directly.

Let \(M_j(c)=\int_{\mathbb R}|x|^j e^{-cx^2}\,dx\), \(g=\sqrt{2\pi}\),
\[
 C_0=2M_4(c)+8M_6(c),\quad
 C_2=M_6(c)+4M_8(c)+M_4(1/2)/24,\qquad
 C_F=4(C_2+C_0/2)/g .
\]
For \(D=\int\Re\phi\), \(N=\int(1-\cos t)\Re\phi\), equation (7) yields
\[
 |D-gV^{-1/2}|\le C_0V^{-3/2},\qquad
 |N-(g/2)V^{-3/2}|\le C_2V^{-5/2},
\]
using \(|1-\cos t-t^2/2|\le t^4/24\). For \(V\ge V_0=\max(1,2C_0/g)\) this gives \(|2N/D-1/V|\le C_F/V^2\). Fourier inversion and the arithmetic-geometric mean inequality now give
\[
 \log\frac{Q_{-1}Q_1}{Q_0^2}
 \le 2\log\frac{Q_{-1}+Q_1}{2Q_0}
 = 2\log(1-N/D)\le -\frac1V+\frac{C_F}{V^2}.                    \tag{8}
\]
For the two-sided version, (7) gives
\(|Q_1-Q_{-1}|/(2Q_0)\le8M_4(c)/(gV)\).
Thus \(|Q_{\pm1}/Q_0-1|\le C_3/V\) with \(C_3=(1+C_F)/2+8M_4(c)/g\). At \(V\ge2C_3\), use \(|\log(1+x)-x|\le x^2\) for \(|x|\le1/2\) to obtain the absolute error bound \((C_F+2C_3^2)/V^2\) around \(-1/V\).

## 4. Conclusion

The tilt cancels from \(Q_{-1}Q_1/Q_0^2\). Since \(V\ge a^2\delta l\), \(V_*\ge\delta^2 l\), and \(-1/x\) is concave on the positive axis, (6) and (8) imply
\[
 \log\frac{m_{k-1}m_{k+1}}{m_k^2}
 \le -\frac1{V_*}-\frac{\Delta}{V_*^2}
 +\frac1{l^2}\left(\frac{T}{2a^2\delta^4}
                     +\frac{C_F}{a^4\delta^2}\right).
\]
This proves (1) since \(1/V_*=1/k+4/(l-2k)\). In addition to the order bound in §1 it suffices to take \(l\ge V_0/(a^2\delta)\). In case 1 the two-sided assertion follows from (6) and the two-sided estimate after (8) once \(l\ge2C_3/(a^2\delta)\). These thresholds favor transparency over size. For a check on the leading constant, constant off-diagonal weight \(w>0\) gives \(m_k=l!w^k/((l-2k)!2^k k!)\), which has the same bulk curvature to first order.

For first differences in case 1, (4) gives \(u=1-\rho+O(1/l)\). Hence \(z=(1-u)/u^2=\rho/(1-\rho)^2+O(1/l)\) and \(m_{k+1}/m_k=z^{-1}Q_1/Q_0=(1-\rho)^2/\rho+O(1/l)\).
