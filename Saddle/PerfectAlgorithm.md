# A total-degree algorithm for binary multiplicities

Private internal proposal. This is the algorithmic consequence of [the expansion for perfect matchings](Perfect.md) and [the disk estimate](CircleAudit.md). The latter also applies with a balanced linear term. The [source comparison](PerfectPrior.md) is essential for interpreting the scope.

## Output and cost

Assume the data of the perfect matching theorem are given by rational real and imaginary parts at the type level. Each class size is a positive binary integer. In the permanent case the two lists sum to the same \(n\). In the hafnian case the list sums to an even \(n\). The centered matrix is constant on every class pair, including the filled diagonal. The promised singular margin, entry bound and maximum number of labels removed are fixed. Return the complex mixed derivative in binary mantissa and exponent form to modulus-relative error at most \(\epsilon\in(0,1)\), including a zero flag. The same algorithm gives all edge gradients. The bit cost is polynomial in the input length and \(1/\epsilon\). It can be exponential in the number of requested accuracy bits. Constants in the proof need not be practical.

In particular, no expansion into \(n\) labels is required for a very large repeated class. For \(d\) distinct classes on the combined label set, a single expansion through index \(p-1\) for a fixed minor uses at most
\[
 \operatorname{poly}(d,p)\binom{d+6(p-1)}{6(p-1)}
\]
arithmetic operations on rational numbers of polynomial bit length, plus a determinant square root and scalar normalization. The coefficient formulas also make sense at fixed order \(p\) independently of the worst-case approximation scheme.

## Coefficient construction

Use the symmetric block matrix of the perturbation in the permanent case. Let \(Q\) be its type-level entries or those of the hafnian perturbation, \(N_i\) the original multiplicities, \(D=\operatorname{diag} N\), and \(b_i\) the numbers removed in the chosen minor. Retain the original \(N\) in the following calculation. Work in the truncated ring at \(t=1+x\) through \(x^{2p-2}\), with
\[
 K=(I+tQD)^{-1}tQ,\qquad
 G(t)=\det(I+tQD)^{-1/2}.
\]
The determinant equality with the labeled version follows from Sylvester's identity. A Gaussian with that block covariance may use one variable per class. This is also immediate coefficientwise by amalgamating equal labels. No spectral square roots are needed for \(K\).

Use a second formal variable \(v\) and form
\[
 R(y,v)=\prod_{i=1}^d (1+v y_i)^{-b_i}
 \exp\!\left(\sum_{m=3}^{2p}(-1)^{m-1}N_i v^{m-2} y_i^m/m\right),
\]
where the exponential is inside the product for each \(i\). Truncate through \(v^{2p-2}\). At \(v\)-degree \(j\) the total \(y\)-degree is at most \(3j\). Compute the single-coordinate polynomials by the exponential recurrence or ordinary series multiplication. A monomial coefficient \([y^\alpha]R\) is the product of the corresponding univariate coefficient lists, convolved only in \(v\).

Fill a table in increasing total degree, starting at \(M_0=1\). With any \(i\) such that \(\alpha_i>0\), use
\[
 M_\alpha=\sum_{j:\alpha_j>\mathbf1_{i=j}}
              (\alpha_j-\mathbf1_{i=j})K_{ij}M_{\alpha-e_i-e_j}.
\]
Odd total degrees give zero. This is Wick pairing by the partner of one specified slot. Then
\[
 A_{l,S}=\sum_{|\alpha|\le6l} M_\alpha [y^\alpha v^{2l}]R.
\]
With normalized determinant jet \(G(t)/G(1)\), apply the polynomial operators in (4) of the perfect matching theorem to recover the requested sum divided by \(G(1)\). The needed \(\Theta^k\) at one use precisely the first \(k\) derivatives. Obtain \(d_j\) recursively by tabulating at \(0,\ldots,2j\) and interpolating. For the balanced problem with linear terms simply omit the \(d_j\) operators and evaluate at \(t=1\). The dynamic program sums the Wick contractions without enumerating pairings. Even the highest-degree terms have only \(2p-2\) vertices.

## Why the bit bound follows

Use accuracy \(2^{-b}\) with \(b=\lceil\log_2(1/\epsilon)\rceil\) plus a fixed number of guard bits. The theorem bounds the normalized answer away from zero by a fixed constant for large \(n\), uniformly in admissible fixed deletions. Increase the guard by a constant accordingly. For \(n\) below the theorem threshold or \(b\ge c_0 n\), use exact rational recurrence on the labeled matching polynomial or its compressed version. The latter has at most \(\prod_i(1+N_i)\le2^{\sum_i N_i}\) states. The usual pairing recurrence picks one available label, then takes one partner with its remaining multiplicity. With linear terms it can also leave that label as a singleton. Denominators divide powers of the common input denominator of degree \(O(n)\) and numerator lengths are polynomial in \(n\) and the input length. In this branch \(n=O(1+b)\) with fixed constants. This handles any exceptional zeros at small sizes.

Otherwise take the least positive \(p\le cn\) with \((Cp/n)^p\le2^{-b}\), enlarging \(C\) and shrinking \(c\) so \(Cp/n\le e^{-2}\) on that range. Such \(p\) exists for sufficiently small fixed \(c_0\). For \(p=1\) the table has one entry. For \(p\ge2\), failure at \(p-1\) implies \(p\log(en/p)=O(b)\). Therefore the displayed binomial count is \(\exp(O(b))\) since \(d\le2n\). This is the cutoff principle also used in [Yi, Lemma 2.10](https://arxiv.org/pdf/2609.04079#page=14). The separate treatment of \(p=1\) avoids a factor polynomial in \(n\) for a binary class size.

All formal calculations can use rational pairs exactly. Clear one common denominator in \(I+tQD\). The determinant and cofactors have polynomial bit length by the product expansion, and the inverse jets are polynomials in powers of the inverse constant matrix and the linear term. Determinant jets follow by polynomial interpolation, and the normalized inverse square root by its binomial series at one. Their denominators divide a common integer of bit length polynomial in input length and \(p\). Each moment has at most \(3p\) covariance factors. The number of pairings contributes only \(O(p\log(p+1))\) bits. The exponential and insertion coefficients use products of at most \(2p\) terms, powers of integers of size at most \(2p\), factorials and the input counts. After common denominators are used, the number of nonzero summands adds a polynomial number of bits. These explicit degree bounds prevent repeated fraction operations from requiring exponential precision. The rational sums for the differential operators have the same property.

For the branch of \(G(1)\), use the pivots of \(I+D^{1/2}QD^{1/2}\), identical to those of \(I+QD\) by diagonal similarity. Each leading block is strictly accretive along the real path \(0\le t\le1\). Its scalar Schur pivot has positive real part by applying the quadratic form to the vector with last coordinate one and the preceding outputs zero. Thus a product of inverse principal square roots has the desired branch. Rational square-root bisection with relative guard bits polynomial in the input length, \(d\) and \(b\) suffices.

Finally the unperturbed factors are factorials, powers of \(n\), and for the hafnian the identity \((2m-1)!!=(2m)!/(2^m m!)\). Compute their logs to absolute error \(O(2^{-b})\), then reduce by \(\log 2\) and exponentiate a bounded remainder, allowing a mantissa interval that straddles a binary boundary. For integers larger than a sufficiently large constant times \(b+1\), the first \(O(b+1)\) terms of Stirling's formula suffice. This follows from the first-omitted-term bound and \(|B_{2k}|\le4(2k)!/(2\pi)^{2k}\) for Bernoulli numbers. Smaller factorials are calculated exactly. The large logarithmic terms need \(O(b+\log(n+1)+\log d)\) working bits up to fixed factors. Standard convergent scalar series with range reduction give polynomial bit cost. A minor insertion restores a fixed number of falling factors. The derivative of a homogeneous power includes the further factorial of its exponent. Repeating for every edge costs only a quadratic number of calls at the type level.

The same balanced calculation for linear and quadratic exponents includes a known complex scalar exponential. Computing its phase modulo \(2\pi\) to the requested accuracy uses the bit length of the input phase plus the desired precision. No relative error is claimed for an arbitrary external linear combination of the gradients.
