# Singleton and pair terms together

[Expanded integral](../LaguerReview.md) · [Binary compression](../Pinned.md) · [Review](../ErasureCrit.md) · [Program](check.py) · [Summary](check.log) · [Full results](monomer.jsonl)

Use Python 3.12 and python-flint 0.9.0. Run the program from a scratch directory to regenerate the JSON lines there. Arithmetic uses 500-bit balls. Each profile includes the value and all degree-one and degree-two monomial insertions, even when the corresponding coefficient is zero. A diagonal matrix gradient would divide its monomial result by two.

## The positive integral

Four profiles give 28 entries including eight zeros. The first recurrence applies the derivative product rule at an original label. An independent recurrence pairs a dummy first until no dummy remains and computes the resulting polynomial exactly in rational arithmetic. Integrating its monomials using factorials gives identical results after multiplying by the dummy normalization and the falling factorials on marked labels. The mixed profile includes an impossible insertion exceeding a coordinate order. The remaining exact tests include an odd block with an optional singleton of weight \(2^{-340}\) and a pure singleton model.

A coarse mesh with \(h=1/64\), \(U=2(D+10)\) and rational weights \((1-h/U)^{jU}\) gave a maximum relative error below 0.001395 among positive outputs. This tests the quadrature, using exact pairing coefficients in place of the general approximate hafnian routine.

## Compression

The other 26 outputs include two zeros. The profiles implement specialized replacements from [the proof](../Pinned.md), using the original prefactor for each insertion.

* In the three-type example of §6 take \(m=2^{130}\), \(H=512\). An exact binomial sum conditioned on the satellite total gives the reference. Dropping the variance from choosing between a singleton and a pair overestimates the unmarked value by 22.48%. Including that variance gives a maximum discrepancy below 0.003516 over ten entries.
* At order \(2^{225}+1\) a singleton of rate \(2^{-8192}\) keeps the value and both coefficient derivatives positive. Setting it to zero kills the value and pair insertion, leaving a positive singleton gradient. The first feasible term and the explicit ratio bound in the program enclose the remaining log tail. The proxy uses order \(2^{109}+1\).
* When all three types have singleton coefficient one and no pairs, the entire replacement is empty. The reference is a product of falling factorials. The largest discrepancy is below \(8\cdot10^{-43}\).

The intervals enclose evaluation and reference tail errors for these formulas. These probes use selected scales, with no implication for universal constants, speed or stability at machine precision.
