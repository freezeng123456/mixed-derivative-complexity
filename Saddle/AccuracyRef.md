# Adversarial check of the variable-accuracy table

Private internal AI review, 13 December 2026. I reviewed [RandomAccuracy](RandomAccuracy.md) and the local proofs cited below. No outside assessment is implied.

**Verdict.** I found one genuine error in the original localization budget. The revised §3 fixes it. I find the table supported for all sufficiently large ceilings, uniformly in the requested tolerance, with fixed support, fixed positive rational weights, fixed curvature allowance and individual jet queries. The quadratic corollary takes a worst case over each stated class with fixed promise constants. None of these conclusions requires an efficient bit algorithm for computing the known coefficients.

## What broke and how it was resolved

The original cutoff enumerated all orders for \(\epsilon<(n+1)^{-b}\). For \(p=b=2\), \(\epsilon=n^{-3}\) and a scalar linear plus quadratic polynomial, this spends \(\Theta(n)\) calls against a claimed \(O(\sqrt{n\log n})\). The revised argument drops that cutoff. Put \(t=\log_+(1/(\epsilon H^b))\). The bisections still take \(O(\log(2n))\) probes. The extra trimming fits every option because
\[
 \log(1/\epsilon)\le b\log H+t,\qquad
 \min(n,t)\le H t^{1/p},\qquad \log(1/\epsilon)=O_b(\epsilon^{-1/b}).
\]
Large ceilings matter. For \(V=(3,4)\) and \(L=2\) the optimum is zero.

## Checks of the proof dependencies

* **Holes, tiny weights and equality.** ToricRef §§2.1–2.2, 3.1–3.3 use a separate lattice for each large-column set. Witness membership is constant on a residue class. The large-column completion and conformal rounding control both directions in (J). The logarithmic comparison (D) uses only the large rates. This covers arbitrarily small positive fixed coefficients. The trimmed endpoint slopes bound the change in \(F'\) as needed. Contact (6) then applies on each center, never across an arbitrary set of holes.
* **Contact and integer targets.** The basis-product lift retains the normal equations under rank loss. A zero of infinite order forces constant positive \(q\), contradicting \((Vb)'=-qVb\). A maximizing support with positive \(q\) is an exposed cone face, so omitted columns cannot reenter when orders vary. Rounding its target costs \(O(n^{-2})\) in (7), absorbed by \(H^{-2}\). The geometric taper and shared endpoint values leave every bit local. Both listed identities in Flat passed the supplied exact integer verifier.
* **Lower bounds at and below equality.** Skip the chord formula when \(M<256\) to avoid dividing by zero. For \(h=kd\ge2d\), the summed progression gain before fixed weight factors is \(d^2(k^3-k)/(12l^2)\ge l/(16dM^3)\). Every positive pointwise gain is at least \(1/(2l^2)\), so the prescribed rounding preserves a constant fraction. The expanding band gives the randomized ratio \(O(\sqrt{\eta H/M})\), even at the linear cap. The separate tree family supplies the logarithm. For \(n\asymp L\) all three minimum arguments are comparable, since the positive log changes by at most a fixed additive constant.
* **Upper estimators.** HighAccuracy §§1–4 and NoiseRef give the required weighted certificates. Use one sampler across strings. Conditional on the construction, fresh draws give independent exact residuals. The added \(\rho H_i\) controls adaptive reply errors pathwise. For \(x=n\epsilon^4\ge1\), PeakUpper's secants control each neighbor point, which justifies the factor-three superlevel argument. For \(x\le1\) the balanced cost dominates the other term. For \(x\ge1\), \(x^{-1/10}\sqrt{\log(2+x)}\) is bounded.
* **Supercritical lower bounds.** CircuitCrit §3 supplies the strict tilt at the prescribed weights. In VariableLower, conditioning on the tape and other groups makes the inactive first-visit list independent of the selected location. A group of size \(r\) costs at least \((r+1)/2\) times its hit probability in expectation. Conditioning on all locations and the stopped history augmented by hit bits leaves the unseen bits fair. The chain bound and Markov therefore apply to random stopping, including exact replies. The \(K=1\) branch has ratio at least two. The deterministic missed-block proof uses no random tape.
* **Growing classes.** SharpComposition (4)–(5), via Curvature, supplies the compensated log-concave sequence and bounded multiplier. Newton's inequality alone suffices above nine. The scalar example satisfies both promises.

**Implementation conventions.** Decide zero from the known support and integer feasibility. Return a positive fallback on any failed random branch of a certified positive instance. Relative \(O(\epsilon)\) concerns jet answers. Refine internal logs, sums and ratios as necessary. No uniform per-operation rounding tolerance or machine-precision stability follows.
