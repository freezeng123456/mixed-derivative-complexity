# How many outer derivatives does a mixed derivative require?

**Private AI-assisted research draft · 13 December 2026.** The bounds below are proposed results with internal reviews. External verification and priority remain open.

Let $P$ be a fixed polynomial with nonzero monomial exponents and positive rational coefficients. The target is one derivative $\partial^N g(c+P(z))$ at zero, with binary order $1\leq\lVert N\rVert_1\leq L$. Each query returns one outer derivative $G_s=g^{(s)}(c)$. The positive entries occupy a known interval and satisfy $G_{s-1}G_{s+1}\leq(1+C/s)G_s^2$ on interior triples.

## Proposed transition

For fixed relative accuracy, the worst-case number of queries changes at a threshold $C_*$ determined by the exponents **and** coefficients. For a scalar polynomial with both a linear and a quadratic term, $C_*=9$.

| Regime | Deterministic calls | Randomized calls |
|---|---:|---:|
| $C\leq C_*$ | $\Theta(\log L)$ | $\Theta(\log L)$ |
| $C>C_*$ | $\Theta(\sqrt L)$ | $\Theta(\sqrt{L/\log L})$ |

The table covers a nonconstant contributing order. When the exponent constraints already fix that order, at most one call suffices. Randomized costs count worst-case expected calls, with success probability at least two thirds on each input. The model charges only for individual queries. It gives no runtime guarantee for a full implementation and no lower bound when a formula for $g$ is available.

## Read the argument

1. [Threshold and access model](Saddle/Threshold.md) and [assembled proof review](Saddle/JointReview.md) give the fixed-accuracy result. [Prior work](Saddle/RandomPrior.md) describes closely related continuous estimates.
2. [Variable accuracy](Saddle/RandomAccuracy.md) gives the full rate table. At equality, the width depends on the [order of contact](Saddle/Contact.md). [Explicit polynomials](Saddle/Flat.md) exhibit widths beyond the quadratic example.
3. [Accuracy review](Saddle/AccuracyRef.md) documents the corrected cost of searching at very small tolerances. [Equality review](Saddle/EqualityRef.md) and [boundary review](Saddle/ContactRef.md) spell out assumptions on arithmetic progressions and vanishing terms.

## Reproduce selected checks

The [integer identities](Saddle/flat/verify.py) need only Python. The two numerical examples used Python 3.12 with `python-flint==0.9.0` and SymPy. Run in a disposable copy from the repository root with assertions enabled. The numerical scripts regenerate their JSONL files in the current directory.

```sh
python3 -B Saddle/flat/verify.py
(cd Saddle/composition && python3 -B threshold.py)
(cd Saddle/toric && python3 -B equality.py)
```

At $n=2^{128}$ the [quadratic example](Saddle/composition/README.md) used 2,056 point queries at equality with relative discrepancy below 0.091%. The [missing-order example](Saddle/toric/README.md) checks a lattice obstruction at $n=2^{102}$. These are checks of individual arguments. An end-to-end implementation of the general randomized estimator is still missing.
