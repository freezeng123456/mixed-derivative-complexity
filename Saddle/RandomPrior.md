# Randomized point queries for positive weighted sums

Private internal comparison, 13 December 2026. The logarithmic improvement in [PeakProb](PeakProb.md) and [PeakUpper](PeakUpper.md) has a close continuous precedent. A bounded search found no exact match for the one-sided discrete curvature hypothesis, its implementation for sparse compositions, or the fixed-polynomial transition. This search establishes no priority.

## Closest rate match

[Holzmüller and Bach, JMLR 2025, Definition 2](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=2) study \(\log\int_0^1 e^{f(x)}\,dx\) in the univariate case with \(\|f\|_{C^2}\le B\). For \(q\) exact adaptive evaluations and worst-case expected absolute log error \(e_q\), [equation (2), Theorem 8 and Proposition 9](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=10) give
\[
 cB/q^2-\log(1+3B)\ \le\ e_q\ \le\
 O\!\left(\min\{u,e^{Cu}u/\sqrt q\}\right),\qquad u=B/q^2 .
\]
Thus any fixed positive expected log-error target costs \(\Theta(\sqrt{B/\log B})\) as \(B\to\infty\). Take \(q=A\sqrt{B/\log B}\) rounded up. For \(A^2>4C\) the second upper bound tends to zero, and for a sufficiently small multiplier the lower bound diverges. Their [Theorem 6](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=9) gives \(\Theta(\sqrt B)\) for deterministic points. Their [Theorem 12 and proof](https://www.jmlr.org/papers/volume26/24-1494/24-1494.pdf#page=44) use a hidden bump for a sampling lower bound.

On the grid \(i/n\), their smoothness implies \(|\Delta^2 f|\le B/n^2\), giving our scale at \(B\asymp n\). The reverse implication fails. The allowed \(y_i=-K|i-j|\) has second difference \(-2K\) at \(j\) for arbitrarily large \(K\). Uniform interpolation error of order \(B/q^2\) therefore cannot be assumed. PeakUpper instead bounds the **total** envelope mass by charging neighboring cells and counting slope recoveries. The continuous expected-error upper bound gives fixed success for the integral by Markov's inequality. Its expected-error lower bound alone gives no fixed-success lower bound under expected stopping cost. PeakProb uses two heights, a single randomly placed block and exact agreement outside it to supply this conclusion for the discrete coefficient.

## What the oracle reveals

* [Braun, Guzmán and Pokutta, §§III–IV.A, Lemmas III.5 and IV.4–5](https://arxiv.org/pdf/1407.5144#page=6) encode a binary path in nested intervals for one-dimensional convex optimization. A local query is simulated by revealing the prefix through the first mismatch. This closely anticipates the information argument in [TreeCrit](TreeCrit.md). Locating an extremum and estimating a sum are different objectives. A path-independent minimum value would give no two-value test. The final flag changes the leaf height at a feasible order, making the coefficient itself distinguish the cases.
* [Chewi et al., Definitions 1 and 5, Theorem 5](https://proceedings.mlr.press/v151/chewi22a/chewi22a.pdf#page=4) obtain \(\Theta(\log\log N)\) for constructing a rejection envelope of mass at most twice the target mass for a discrete log-concave law with mode known at one. The upper bound also suffices for constant relative error by estimating the acceptance rate. Its lower bound concerns construction of the envelope. [Sheldon, Proposition 1 and §3.1.2](https://people.cs.umass.edu/~sheldon/papers/discrete_ars.pdf) gives discrete tangent upper bounds and secant lower bounds for log-concave targets.
* [Beretta and Tětek, SODA 2022](https://arxiv.org/abs/2110.14948) give \(O(N^{1/3}\epsilon^{-4/3})\) samples for arbitrary nonnegative weights with uniform and proportional sampling and access to sampled weights. The oracle here provides only individual \(G_s\). A draw proportional to the **final summands by order** would hit the hidden block of PeakProb with probability at least \(1-B_0(2T+1)/(b\,2^h)=1-O(m^{-3})\), by comparing the outside baseline mass with the center alone. One more point query at the center then identifies the height. The algorithm in PeakUpper pays to construct its proposal.
* [Hu et al., NeurIPS 2024, equations (11)–(12)](https://proceedings.neurips.cc/paper_files/paper/2024/file/dd2eb5250696753ea37141bbd89bb569-Paper-Conference.pdf#page=6) randomize input jets to estimate derivative tensor contractions using Taylor-mode AD. [Imoto, 2026](https://arxiv.org/abs/2609.03768) propagates mixed derivatives on downward-closed index sets with Bell recurrences and a reverse pass. Neither establishes minimax relative error for one coefficient from queries to individual orders of an unknown univariate outer function.

## A separation for envelopes

The following deduction concerns plain positive sequences. Fix \(\kappa>0\), require \(\Delta^2\log a_i\le\kappa/n\) on \(0,\ldots,n\), and demand with probability at least \(2/3\) an explicit envelope \(E\ge a\) with \(\sum E\le2\sum a\). Even exact point values require \(\Omega_\kappa(\sqrt n)\) expected queries on the flat input.

Indeed take \(H=2\log64\), \(W=\lceil\sqrt{8Hn/\kappa}\rceil\), and pack \(M=\lfloor(n+1)/(2W+1)\rfloor\) disjoint blocks of radius \(W\). Each alternative has log weight \(H(1-((i-j)/W)^2)_+^2\) centered at one block's center \(j\). Its second difference is at most \(8H/W^2\), and at least \(W\) entries have weight at least \(64\). A successful flat-input envelope can cover at most \(2(n+1)/(64W)\le M/8\) alternatives for large \(n\). Couple the flat run to a uniform alternative using the same random tape. If \(Q\) is its flat-input query count, success on the alternative is bounded above by
\[
 \Pr(\text{flat failure})+1/8+\mathbb E Q/M .
\]
On a missed block the outputs coincide. Hence \(\mathbb E Q\ge5M/24\). The growing mass ratio allowed in PeakUpper escapes this restriction.
