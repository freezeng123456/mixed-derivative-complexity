# Counting matchings of a prescribed size

Private internal check, 13 December 2026. I found no deterministic relative FPTAS covering every size in every regular graph of degree at least \(cn\), for arbitrary fixed \(c>0\). The interesting extra range is **\(n-2k=o(n)\) with no fixed spectral gap**. The reduction itself is classical. This search does not establish priority.

## Conditional corollary

Let \(m_k(P)\) sum products of edge weights over labelled \(k\)-matchings. Take nonnegative rational symmetric stochastic \(P\), with \(\max P_{ij}\le\beta/n\). Put \(r=n-2k,\ a=2k/n,\ N=n+r\), and let \(J\) denote an all-ones block. For \(1\le k\le\lfloor n/2\rfloor\),
\[
 B=\begin{pmatrix}aP&J_{n,r}/n\\J_{r,n}/n&0\end{pmatrix},
 \qquad \operatorname{haf} B=a^k\,r!\,n^{-r}m_k(P).
\]
This is [Friedland–Levy, Theorem 3.1, pp. 5–6](https://arxiv.org/pdf/cs/0607135#page=5) with scaled weights. Each matching leaves exactly \(r!\) assignments to the labelled dummies. Both row sums are one and \(N\max B_{ij}\le\max(\beta,2)\) since \(a(2-a)\le1\). Omit empty blocks. Return \(m_0=1\). For a \(d\)-regular graph use \(P=A/d\) and multiply by \(d^k\).

Thus the proposed hafnian theorem gives a deterministic relative FPTAS preserving zeros. All sizes and any nonnegative weighted sum follow for explicit graphs. For a fixed set of \(q\) deleted vertices, form the same \(B\) on the original input, delete those vertices and \(q\) dummies, and replace \(r\) by \(r-q\) **only in the factorial and the exponent of \(n\)**. Reject \(q>r\). In particular \(\partial_{P_{ij}}m_k=m_{k-1}(P_{-\{i,j\}})\) for one undirected edge parameter. In the binary multiplicity model the dummies add one type. One requested \(k\) in binary suffices, with a binary exponent for the output. Compute the scale in logs using Stirling with remainder at most \(1/(12r)\) or exact factorials for \(r=O(1/\epsilon)\). Listing all sizes can require exponential output.

## Coverage from existing work

For explicit loopless \(P\), the following are deductions from earlier theorems. [Yi, Theorem 3.1 and Appendix D](https://arxiv.org/pdf/2609.04079#page=15) use real arithmetic for the symmetric matrix statement and supply the finite-precision analysis. Outside the constant vector, \(B\) has eigenvalues \(a\lambda_j(P)\) for \(j\ge2\), plus \(-r/n\) and \(r-1\) zeros if \(r>0\). Subtracting Yi’s reference shifts these eigenvalues by \(1/(N-1)\).

* For \(k,r=\Omega(n)\) there is a fixed gap for every \(P\). For \(k=\Omega(n)\) a two-sided fixed gap of \(P\) also suffices through the perfect endpoint. Bounded orders can be solved exactly.
* For bipartite graphs on two parts of size \(m\), [Friedland–Levy, Theorem 2.1](https://arxiv.org/pdf/cs/0607135#page=3) pads each part by \(m-k\). The same block formula for the biadjacency matrix, replacing \(n\) by \(m\) and \(a\) by \(k/m\), has nontrivial singular values \(a\sigma_j\), \(1-a\) and possible zeros, omitting dummy modes at \(k=m\). [Yi, Remark 3.2](https://arxiv.org/pdf/2609.04079#page=15) applies to fixed-gap bipartite expanders for \(k=\Omega(m)\). Disjoint unions of covered components allow positive convolution.
* Small \(k\) follows separately below. Consequently prior results together reach all \(k\le(1-\delta)n/2\) at fixed \(\delta>0\). An example outside these gap deductions joins two arbitrary \(d\)-regular graphs of order \(m\), \(d\sim 3m/4\), by a perfect matching. The connected regular graph has a block-sign eigenvalue \((d-1)/(d+1)\) after normalization. Take \(k=m-\lfloor\sqrt m\rfloor\), \(m-1\), or \(m\). This tests a growing cut with vanishing gap. It gives no hardness claim.

## Why small sizes already follow

Write \(Z(t)=\sum m_j(P)t^j\). For \(0\le t\le1/200\), use [Yin–Zhang, Theorem 3, pp. 4 and 11](https://arxiv.org/pdf/2611.41741#page=4) on the line graph with activities \(tP_e\). The neighboring occupation probabilities sum to at most \(2t\). Restore the product of \(1+tP_e\). The log \(F(z)=\log Z(z/200)\) vanishing at zero is bounded by \(n\log2\) on \(|z|\le50\). Indeed the vertex deletion recurrence inductively bounds each ratio \(Z_H/Z_{H-v}\) within \(1/2\) of one since every row sum is at most one. Telescope the logs.

Interpolate \(F\) at \(L+1\) equispaced points of \([0,1]\), fixing \(F(0)=0\). On the unit disk the sum of absolute Lagrange weights is at most \((4e)^L\). Taylor truncation at \(L\) has error at most \(n\log(2)\,50^{-L}/49\). Thus \(L=O(\log(n/\epsilon))\) and inverse-polynomial node errors give a rational polynomial \(p\) with uniform error \(\epsilon/(4(n+1))\). Compute the first \(\lfloor n/1000\rfloor\) coefficients of \(\exp p\) by formal series arithmetic, then undo the power of 200. A common denominator raised to the truncation order times its factorial suffices.

For \(1\le k\le n/1000\), extending a \((k-1)\)-matching leaves edge mass at least \(n/2-2(k-1)\). Hence \(\lambda=m_{k-1}/m_k\le k/(n/2-2(k-1))\le1/200\). [Real negative roots](https://arxiv.org/pdf/cs/0607135#page=5) imply log concavity, so \(Z(\lambda)\le(n+1)m_k\lambda^k\). On \(|z|=200\lambda\), the error in \(\exp p\) is at most \(\epsilon Z(\lambda)/(2(n+1))\). Cauchy’s estimate gives relative error below \(\epsilon\) for coefficient \(k\). The algorithm never needs \(\lambda\).

For comparison, [Jain–Perkins–Sah–Sawhney, Theorem 1.1](https://arxiv.org/pdf/2108.01161#page=2) fix the maximum degree and slack from maximum size. [Jing–Rafiey, Theorem 1.3](https://arxiv.org/pdf/1807.04803#page=4) study a lower bound for maximal near-perfect matchings across sizes. [OpenAI, Corollary 10.1(i)](https://mathcommunity.github.io/oai-math-revised/papers/A-Fully-Polynomial-Randomized-Approximation-Scheme-for-Perfect-Matchings-in-General-Graphs-September-23-2026/main.pdf#page=41) already gives a randomized relative scheme for every size in every simple graph.
