# Sparse jets and weighted integer fibers

Private literature comparison, 13 December 2026. The chain rule, the fixed-order partition polynomial, the support statistic up to reparametrization and the geometry of the optimization step all have precedents. I found no exact match for the paired [FPTAS](SparseJet.md) and [point-query obstruction](CircuitJet.md) at the same support-dependent threshold. This is a bounded search, with no priority claim.

## What already matches

* [Hardy, Propositions 1–2](https://arxiv.org/pdf/math/0601149#page=4) give the labelled chain rule with repeated variables. At fixed order \(s\) the inner coefficient is exactly the \(A\)-hypergeometric polynomial \(Z_A((N,s);w)\) for \(A=(V;\mathbf1^\top)\). [Mano, (2.8)–(2.11)](https://arxiv.org/pdf/1607.03569#page=5) identifies the one-row case with the partial Bell polynomial after factorial rescaling. [Takayama, Kuriki and Takemura, (1)–(4), Theorem 6](https://arxiv.org/pdf/1510.02269#page=1) treat the conditional Poisson law, moments and fixed-parameter scaling asymptotics. Their ray asymptotic does not give a uniform relative error algorithm on arbitrary binary fibers.
* For nonzero nonnegative columns put \(E=\sup\{|u|_1/|v|_1:Vu=Vv,\ u,v\in\mathbb N^r\setminus\{0\}\}\), allowing zero coordinates. For columns forming the distinct atoms this is precisely the **elasticity** of the affine monoid, as in [Philipp, Definition 1 and Proposition 14(2)](https://arxiv.org/pdf/1002.4130#page=4). With redundant columns use the *listed* generators. For example \((1,2)\) has \(E=2\) although its monoid has only the atom 1. By linear programming duality
\[
 \rho=\min_y\|\mathbf1-V^\top y\|_\infty
      =\max_{Vz=0,\ \|z\|_1\le1}\mathbf1^\top z
      =\frac{E-1}{E+1}.
\]
Indeed cancel common coordinates on the longer side and the shorter side simultaneously, which can only increase a ratio at least one. Conversely clear denominators of a nonzero rational maximizer with unit norm and use its positive and negative parts. When all lengths agree both sides vanish. Thus the statistic is classical in the atomic case. The conversion into a curvature and query threshold is an additional assertion.
* [Veselov, Gribanov, Zolotykh and Chirkov, Lemmas 4–5 and §5](https://arxiv.org/pdf/2011.00598#page=9) derive shallow cuts from the worst sampled lattice point under **exact comparisons** and minimize a wider class of discrete functions. Their theorem does not sum weights or allow inexact comparisons. [Barvinok](https://arxiv.org/pdf/2208.05405#page=1) gives randomized schemes for Gaussian lattice sums with spectral assumptions. [De Loera et al., Lemmas 3.1 and 3.3](https://arxiv.org/pdf/math/0410111#page=3) sum polynomial weights, while the [histogram reduction](../Fiber/WeightPrior.md) addresses some fixed-support exponential coefficients. An independent [adaptation to noisy values](JetOracle.md) below uses the shallow-cut idea for genuinely convex extensions and a second geometric argument to count levels.

## Two counterexamples to exact log-concavity

For \(V=(1,2,3), N=3, w=(1,1/4,1), G\equiv1\), the coefficients as \(s=1,2,3\) are \(1,1/4,1/6\). Thus even a gap-free marginal need not be log-concave.

Even a single lattice line can fail. For \(V=[I_3\mid\mathbf1_3], N=2\mathbf1_3\), unit weights and \(G_0=1, G_j/G_{j-1}=\binom{j+3}{4}\), the jet bound holds with equality at \(C=4=\rho^{-2}\). The three fiber points \((t,t,t,2-t)\), \(t=0,1,2\), have weights \(G_2/2,G_4,G_6/8\). The ratio of the endpoint product to the middle square is \((7/3)2^2(9/5)/16=21/20\). Convexity of the entropy approximation in SparseJet §1 survives this example.
