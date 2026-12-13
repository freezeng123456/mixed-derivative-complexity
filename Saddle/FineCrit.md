# Adversarial check of the randomized lower bounds through nine

Private internal mathematical review, 13 December 2026. I checked [RandomFine](RandomFine.md) against the scalar unmarked specialization of *Threshold* §6. The lower bound in (1) survives the checks below. I found no need to weaken the stated success, precision or expected-call guarantees. The input model is essential. The lower bound uses exact individual values with no auxiliary information, and the accuracy construction can use a private table of independent bits.

## Scalar reduction and quantitative slack

The scalar case has \(W=1,\lambda=n\) and belongs to both promised classes for every allowed comparability constant. Taylor expansion gives \(m_k=n!/(2^k k!(n-2k)!)\). In particular \(1\le m_k\le n!\) on the feasible interval, by the counting interpretation or by inspecting the ratio. Reversing from \(k\) to \(j=n-k\) does not change the second difference.

Here are sufficient constants, to make the uniformity in \(n,\epsilon\) explicit. Use \(A=128\) and start with \(n\ge512\). Throughout the band, \(k\ge n/5,\ t=n-2k\ge2n/5,\ t-1\ge7n/20,\ n-k\ge2n/3\). The exact log ratio in §2 obeys
\[
 \Delta^2\log(1/m_k)\le 1/k+4/t+6/[t(t-1)]\le16/n.
\]
At equality, \(\log(1+u)\ge u-u^2/2\) for \(u\ge0\) gives
\[
 \begin{aligned}
 \Delta^2\log(1/m_k)-\log(1+9/(n-k))
 &\le \frac{(n-4k)^2}{kt(n-k)}
       +\frac6{t(t-1)}+\frac{81}{2(n-k)^2}\\
 &\le \frac{600x^2}{n^3}+\frac{140}{n^2}.
 \end{aligned}
\]
Indeed \((n-4k)^2\le32x^2+18\), including the shift by the floor. The quadratic exponent of \(D_k\) contributes at most \(-128/H^2\) and, for \(p=4\), the quartic contributes at most \(-1536x^2/n^3\). This proves the stated \(2/H^2\) slack for both choices of \(p\), including \(C=0\). No constant needs to diverge on approach to equality in this lower bound.

For \(0\le v\le1/2\), \(-2v\le\log(1-v)\le-v\). Thus (2) holds with \(K=256\) and \(D_k\le\exp(-64x^2/H^2)\). The sum over the band is at most \(1+H\sqrt\pi/8\) by integral comparison. These estimates apply before choosing any bits.

## Seams, dyadic values and target increments

* The mixed chord/curve sequence is the restriction to integer points of a polygonal line through a subset of samples of the same concave parabola. Include every knot and all interior samples of every bit-one cell. The ordered secant slopes decrease, also where the bit changes. Positivity then gives log concavity by the arithmetic-geometric mean inequality. The chord gain at every changed point is at least \(1/(2N^2)\). Summing the gains with \(D_k\ge1/2\) gives \((h^3-h)/(24N^2)\ge N/(32M^3)\) for \(h\ge2\).
* In the expanding interval each \(\log Y\) is in \([0,1/(2\lceil H^2\rceil)]\). Its worst second difference is bounded by \(1/H^2\), including a zero bit with two high neighbors and the triples next to fixed endpoints.
* Before attaching tails, round the normalized mantissa down to \(s=\lceil\log_2(100\lceil H^2\rceil)\rceil\) fractional bits. This deterministic value-only rule has relative error at most \(1/(100H^2)\). Even two-sided errors of that size change a log second difference by at most \(4/(99H^2)\). A nonzero gain in \(Y\) is at least \(1/(4H^2)\), while the two rounding losses together are at most \(4/(100H^2)\) in the same units. Every increment therefore retains at least half its size. On a shared knot both unrounded values agree and rounding gives the identical dyadic. Each rounded contribution remains an affine function of its one bit. Exponents as well as mantissas are covered by the one-bit dependence.
* Only the two joins need a replacement curvature test. At a rounded endpoint \(e\) let \(u\) be its inward neighbor. With the outward extension the second log difference there is \(-n^2\log 2+\log G_u-\log G_e<0\) for large \(n\), uniformly in the bits. On the band \(|\log G|\le n\log n+O(n)\). At the first and every further exterior point the second log difference is exactly zero whenever defined. The total feasible mass outside is at most \(6n!2^{-n^2}/(1-2^{-n^2})=o(1)\) since both rounded endpoint jets are at most 3. It is independent of every bit. This mass need not be smaller than the requested absolute error. It is included in \(S_0\).
* The accuracy constructions have \(|\log G|=O(n^3)\). Their signed exponents and mantissas take \(O(\log(2n))\) bits each. The separate path construction uses the larger bound \(|\log_2G|\le n^3 5^J\), still polynomial, so the same exponent bit bound holds. The cubic magnitude assertion in §5 should be read locally to the accuracy constructions. The proof needs no efficient preprocessing of the hidden table. If desired the table can store the two rounded choices per index in advance, with a private bit per cell or point selecting the reply. A representation chosen canonically from the returned value has no extra information channel.

## Uniformity of the accuracy regimes

One compatible choice is \(\lambda=\gamma=1/32,\ a=1/128,\ \eta_0=2^{-26}\). In the chord construction \(256(\lambda^2+\lambda^p)\le1/2<\log2\) ensures \(D\ge1/2\), and \(h\ge4\) whenever the construction runs. After rounding \(U=4N\) suffices. Then \(256a^{5/2}<1/32\). If \(M<256\) the claimed chord order is bounded by \(256/a\), so a constant lower bound is enough for that part.

For \(L=\log(1/\eta)\ge1\), \(r/H\le\gamma L^{1/p}\) gives
\[
 256((r/H)^2+(r/H)^p)\le256(\gamma^2+\gamma^p)L\le L/2 .
\]
The cap only decreases the left side. Thus \(D_k\ge\sqrt\eta\) even when \(L\) is arbitrarily large. For \(H\ge8192\) one has \(M=2r-1\ge H/32\ge256\). The integral bound above, rounding and the fixed tails allow \(U=4H\). Consequently
\[
 \frac{\epsilon U}{d\sqrt M}\le32\sqrt{32\eta}\le1/32\qquad(\eta\le2^{-26}).
\]
In particular minute \(\epsilon\) does not require any additional mantissa bits. The relative increment is fixed at each index before weighting by \(D_k\). For this choice of \(\gamma\) the linear cap begins at \(L\ge n\), since \(H^p=n^{p-1}\). Throughout the small-\(\eta\) range, \(r\) is bounded below by an absolute multiple of \(\min(n,H(1+L)^{1/p})\) for large \(n\). For larger \(\eta\), the advertised minimum is at most a fixed multiple of \(\min(H,\epsilon^{-2/5})\). The finitely many smaller \(n\) are harmless uniformly over \(\epsilon\), since the minimum never exceeds \(n\).

## Random stopping and exact transcripts

Fixing the random tape, enlarge the transcript by every distinct bit pointed to by a query. Any stopped history is a cylinder event on the exposed bits, since changing any unexposed bit preserves every reply, the stopping decision and the output. Thus after stopping with \(Q\le M/2\) actual calls there remain \(m\ge M/2\) independent fair bits, also if queries repeat or touch blanks. Nontermination with no output contributes no success.

The random-prefix proof counts at most \(1+2\epsilon U/d\) acceptable subsets on each chain. A uniform random subset is a uniform prefix of an independent binomially chosen size. Its conditional success probability is bounded by \((1+2\epsilon U/d)\cdot2/\sqrt M\le1/4\). Hence per-input success gives
\[
 2/3\le\Pr(\mathrm{success})\le1/4+\Pr(Q>M/2)
      \le1/4+2\mathbb E Q/M .
\]
The expectation averages inputs and tapes. The worst per-input expectation dominates it and is at least \(5M/24\). This argument does not condition on a budget chosen independently of the transcript.

For the logarithmic family, the open-child rule also handles boundary queries. If the parent interval is entered, its path bit suffices for replies on either gap or either selected endpoint. Conditional on the exposed prefix, the unexposed suffix remains fair. Write \(D_i=0\) if query \(i\) is never issued and otherwise let it count newly exposed path bits. The disjoint open children give \(\mathbb E D_i\le2\Pr(Q\ge i)\). For the event \(E\) of touching the open leaf, summing nonnegative increments yields \(J\Pr(E)\le\sum_i\mathbb E D_i\le2\mathbb E Q\). Coupling the two flags gives \(\Pr(\mathrm{success})\le1/2+\Pr(E)/2\), forcing \(\mathbb E Q\ge J/6\) for large \(n\). The leaf midpoint is feasible because every split width before the last leaf is divisible by eight and the root lies in the full feasible integer interval. For bounded cases the two constant positive jet scales 1 and 4 similarly force a first query with probability at least \(1/3\).

These are separate hard distributions. Taking the maximum of their worst-case bounds costs at most a constant factor against the sum in (1). This audit concerns the lower bound alone. It does not establish a matching algorithm or a short-seed version of the accuracy family.
