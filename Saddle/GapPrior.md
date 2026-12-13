# Permanent and hafnian approximation at a vanishing gap

Internal literature check, 13 December 2026. I found no exact public match for either target in the sources checked. This is a scoped search, not a priority claim.

## Doubly stochastic permanent

The target is deterministic relative error ε in time polynomial in input length and 1/ε, for each fixed β and every nonnegative doubly stochastic n by n matrix D with max entry ≤ β/n.

- [Yi, Theorem 3.1 and Remark 3.2, p. 15](https://arxiv.org/pdf/2609.04079#page=15) proves this with σ₂(D) ≤ 1−κ for fixed κ>0. Running-time exponents depend on κ. [Corollary 3.5(b), p. 17](https://arxiv.org/pdf/2609.04079#page=17) retains the same gap for regular bipartite graphs of linear degree. Theorem 3.1 treats real symmetric centered perturbations of two specific reference matrices. Its signed extension still requires the spectral margin.
- [Divoux–Wang, Proposition 3.1, p. 8](https://arxiv.org/pdf/2610.23755#page=8) gives a uniform 1+o(1) determinant estimate assuming ‖D−J/n‖op ≤ ρ<1 fixed, where J is all ones. [McCullagh, p. 4](https://arxiv.org/pdf/1205.5723#page=4) states a moderate-deviation asymptotic. Its absolute eigenvalue wording needs care for nonsymmetric D. For balanced orthogonal sign vectors u,v, D=(J+uvᵀ)/n has centered spectral radius zero yet σ₂=1 and a singular determinant. [Manners–Zhu, UCSD seminar, June 2026](https://cse.ucsd.edu/research/freddie-manners-theory-seminar) announces a 1+o(1) formula excluding almost disconnected graphs.
- General deterministic guarantees include [Dong–Jain, Theorem 1.1, p. 1](https://arxiv.org/pdf/2609.11049#page=1), factor (1+δ)ⁿ with exponent depending on δ, and [Kudria–Luo–Majid, Theorem 1.1, PDF p. 4](https://arxiv.org/pdf/2609.10516#page=4), factor exp(o(n)). [arXiv:2609.20717, Corollary 2, p. 3](https://arxiv.org/pdf/2609.20717#page=3) attains arbitrary relative precision via randomization.

**Where coverage ends.** For 1<β<2, (βJ/n−D)/(β−1) is doubly stochastic, hence σ₂(D)≤β−1. At β=1, D=J/n. Disconnected bipartite support factors into balanced blocks of size at least n/β on each side. Yi applies componentwise if all blocks have a fixed gap.

**Connected test at β=2.** Start with two copies of Kₘ,ₘ. Delete one edge from each and cross-connect the four endpoints, preserving degrees and bipartition. Divide the biadjacency matrix by m to get D of order n=2m. Testing the opposite block signs gives σ₂≥1−2/m². A matching uses either both cross edges or neither, so

$$
\operatorname{per}(D)=\frac{(m!-(m-1)!)^2+((m-1)!)^2}{m^{2m}}.
$$

Consequently per(D)/(n!/nⁿ) ∼ √(πm), while the determinant factor ∏_{j≥2}(1−σⱼ²)⁻¹ᐟ² ≥ m/2. This rules out extrapolating the single determinant formula. The example itself is easy to count.

## Complex symmetric hafnian

Target additive error ε exp(−n/2) for even order n, max |Aᵢⱼ|≤β/n, ‖A‖op≤1. [Lim–Oh, Corollary 2, p. 4](https://arxiv.org/pdf/2502.12882#page=4) gives a randomized ε‖A‖op^(n/2) bound. At norm one, substituting the target precision incurs exponential cost in their guarantee. [Their earlier Theorem 1, p. 6](https://arxiv.org/pdf/2211.07184#page=6) estimates the squared modulus. [Barvinok, Theorems 2.1–2.2, pp. 5–6](https://arxiv.org/pdf/1601.07518#page=5) gives quasipolynomial approximation under entrywise positivity and a restricted complex zero-free region.

**Elementary fixed-margin case.** If ‖A‖op≤1−κ, choose fixed t>1 with t(1−κ)<1. Takagi factorization and Wick's identity represent the hafnian by the expected product of coordinates of U diag(√σ)g for real standard Gaussian g. AM–GM and x^(n/2)≤(n/(et))^(n/2) exp(tx/2) yield

$$
|\operatorname{haf} A|\le e^{-n/2}t^{-n/2}\prod_j(1-t\sigma_j)^{-1/2}.
$$

The product is exp(O_{β,κ}(√n)) by ∑σⱼ≤√n‖A‖F≤β√n. Return zero once this bound meets tolerance and otherwise use a singly exponential exact subset algorithm, polynomial in 1/ε in the remaining regime. The demanding case permits norm one or a shrinking margin. A uniform result there implies the permanent target by applying it in dimension 2n to the symmetric dilation of D and using per(D)≥n!/nⁿ≥exp(−n).
