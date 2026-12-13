# Independent check of the conditional binary reduction

Private internal review of [Pinned](Pinned.md), 13 December 2026. I assumed the expanded-order algorithm and checked the reduction separately. I found no counterexample to the reduction under the interface below. This review gives no evidence for the expanded-order algorithm itself or for fixed-precision stability.

## One dependency to state explicitly

For each type \(i\) give its \(N_i\) labels separate variables and substitute their sum for \(z_i\). Taking the squarefree coefficient differentiates once for each surviving label. Its matrix is \(\widetilde Q_{uv}=Q_{i(u)i(v)}\), including the diagonal in the row sums. The hypothesis needs to accept this normalization **before deleting labels** and allow singleton weights and specified deletions. The squarefree coefficient after deleting \(b\) labels by type must be multiplied by \(\prod_i(N_i)_{b_i}\), using falling factorials. The same convention applies to primed data.

If the hypothesis instead requires a loopless matrix with exact row sums after dropping the clone diagonal, there is a gap in that invocation. Take \(d=1\), \(N=n\) odd, \(Q_{11}=1/n\), \(a=0\). The target is zero. Removing the clone diagonal leaves row sums \(1-1/n\). Filling the deficit with singletons makes the all-singleton contribution positive. This test applies also to the odd parity reservoir. A theorem allowing the original diagonal for normalization passes this test without any change in input. A statement allowing row deficits would need to cover these particular deficits and the prescribed deletions.

## Quotient and erasure

At every level, each unpinned vertex has strong links to anchors of total multiplicity at least \(3n/(8\beta)\), counting an anchor only once even for a loop. This follows by subtracting \(N_i/8\) for nonanchors and \((d+2)t\le N_i/2\) for the singleton and weak terms. Every unpinned component therefore has an anchor surviving the next level. Its descendants are unpinned, and bipartiteness persists downward along this refinement. Equality of the two-level index forces exactly one descendant per unpinned component, unchanged bipartiteness, and no newly unpinned component. In particular an unpinned bipartite component has both sides present since there must be a strong edge.

With alternating signs on a spanning tree, the signed sum vanishes on tree edges. It takes value \(\pm1\) on a pin and \(\pm2\) on the extra equal-side edge. Subtracting the extra column with coefficient chosen by that sum costs at most \(\|y\|_1\) in one-norm. Tree elimination then bounds every coefficient by \(2\|y\|_1\). This proves the claimed lattice, including its index two on nonbipartite unpinned components. For a pinned isolated vertex the pin itself is the basis. Thus all core classes agree at the chosen levels, even when one pinned component splits into several pinned components.

An independent way to check the replacement is to let \(d_g\) be the realized total incidence on class \(g\ne0\) from exceptional and default terms only. It is fixed once \(X,m_i\) are given. Write \(B_g=\sum_{i:g_i=g}b_i\) and \(r_g=C_g-B_g-d_g\). The quotient test is precisely \(r_g=r_{-g}\) for opposite classes and \(r_g\) even for parity classes. In the replacement each \(r_g\) changes by \(L_j+u_g-C_g\). This shift is the same integer on each side of an opposite pair, and an even integer for a parity class. Therefore the quotient test is unchanged, in both directions. The new residual differs from \(L_j\) by at most \(2A\) on retained counts, so nonnegativity costs no further condition. There is no constraint from a pinned class.

Erasure commutes with adding independent Poisson rates if the old labels are retained as latent counts. At one satellite all choices merging into the same label have the same default status. This includes the zero class where a singleton and several pinned links can merge. Core-only nonregular pairs have nonzero quotient and cannot merge with a reservoir pair. Satellite pairs retain their labels, even those of quotient zero. Thus the same truncated weight \(Z\) works on both sides.

## Conditioning, local mass and zeros

The covariance of a default draw must be computed before erasure. The difference of any two possible draws lies in the regular lattice, even across pinned components or between a pinned link and a singleton. Its coordinates in the chosen basis are bounded by four. The pre-basis displacement in §3 need only lie in the real span **as a sum**, which follows by subtracting the regular-coordinate mean from the lattice target. Bounding the one-norm before applying the inverse avoids applying that inverse to individual vectors outside its domain.

For an independent check on the nonuniform spectrum, let \(P\) be the maximum product of rates over independent regular \(r\)-tuples. The corresponding integer torus map preserves Haar measure even for determinant different from one. Each one-dimensional factor for \(|\phi|^{1/2}\) has integral at most \(\sqrt\pi/(2\sqrt{\lambda})\) with normalized measure. Cauchy–Binet gives
\[
 \frac{P^{-1/2}}{L_0}
 \le [2\pi(1+64D^3)16D^3]^{r/2}\le (81D^3)^r.
\]
Thus the integrated Fourier tail can be made small relative to \(L_0\) independently of \(n\). A bound on the supremum alone would lose this uniformity. The actual basis columns give the separate suppression outside the small ball. The central categorical log estimate follows from \(|\mathbb E e^{ix}-1|\le\mathbb E x^2/2\) for centered \(x\), the cubic Taylor remainder, and \(\mathbb E x^2\le h^2\).

The witness argument uses only the finite set of sums of two signed, parity or zero classes. Pairing equal images after reserving odd copies kills torsion. A shortest subcollection realizing the remaining free sum contains no positive integral zero relation. The finite convex-hull argument bounds its length uniformly, including when the free part is empty. Passing to a subcount releases satellite slots and can never violate their upper capacities. The increase in the ratio \(w(X)/w(R)\) from any released slot is bounded by \(N_i/\mu_i\le4c\). Consequently the relative tail estimate needs no lower bound on positive rates. If \(Z=0\), there was no admissible positive-weight count at any size. If \(Z>0\), the uniform central estimate supplies positive original mass and the residual calculation supplies positive replacement mass. This also covers a completely empty replacement, for which the quotient is trivial and \(Z=1\).

## Constants and bit costs

One can check all slack using \(T\ge10^6\), \(D,c,J,s,W\le T\) and \(\eta\ge10^4/T\). Then
\[
 M\le7T^3,\quad J(1+M+s)\le9T^4<K/2,\quad
 e(4c)^2M\le305T^5<K/6,\quad A\le3T^6.
\]
The Fourier prefactor \((100D)^{4D}\) is at most \(e^{T^2}\), whereas both tail suppressions are at most \(e^{-T^4/8}\). The central log error is bounded by \(100T^{-19/2}+12T^{-15/2}\), the log determinant error by \(48T^{-24}\), and the reservoir log error by \(296T^{-307}\). The reservoir order satisfies \(n'\le 2c(L+2)+8D^2H+2M\le(2c+1)L\le L^2\le n\). Scaled by \(n'\), satellite pairs stay bounded by \(\beta\), and all new pair entries by \(2c+1\).

For fixed \(\beta,s\) the number of scale steps is constant. Both the direct branch cutoff and \(L\) have polynomial magnitude in \(d,1/\epsilon\), with extremely large fixed exponents. Neither a maximizing tuple nor a witness is an algorithmic search over the input. The rational determinant can use a common denominator whose bit length is at most the sum of the entry denominator lengths, followed by integer minor bounds. For large multiplicities compute the combined log term as
\[
 \log(N_i!)+(b_i-N_i)\log N_i
 =-N_i+(b_i+\tfrac12)\log N_i+\tfrac12\log(2\pi)+R_i,\qquad
 0<R_i<1/(12N_i).
\]
The two Stirling remainders summed over large types are below \(\eta/100\) at the stated cutoff. With binary range reduction of a rational of bit length \(B\), allow \(O(\log(B+1))\) extra bits on \(\log 2\) for multiplication by the extracted exponent. Keep the expanded result's binary exponent separate when multiplying by the scalar. These operations take polynomial bit time even if a forced weight is extremely small. The binary conclusion depends on the mantissa/exponent output convention and the expanded routine's corresponding bit guarantee.
