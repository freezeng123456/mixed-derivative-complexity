# Internal review of noisy randomized summation

Private, 13 December 2026. I reviewed [HighAccuracy](HighAccuracy.md), §§1–6. The bounds stand under the stated fixed slack in the oracle error. I found no counterexample from a log corner, an endpoint, an adversarial error sequence, or the finite proposal distribution. This is an internal mathematical check. It assumes the progression and coefficient guarantees in the application and does not establish them independently.

## Single-interval consequence

Fix a known constant \(B\ge0\) and \(0<c\le1\). On \(L\ge1\) consecutive integers let \(f_i>0\) have \(\Delta^2\log f_i\le B/L^2\) at all internal indices. Each chosen value has relative error at most \((1-c)\epsilon\), possibly adversarial and dependent on the past. For \(0<\epsilon\le1/8\), per-input success probability at least \(2/3\) in relative approximation of \(\sum_i f_i\) costs
\[
 \Theta_{B,c}\!\left(\min\{L,\ \log(2L)+\epsilon^{-2/5}\}\right)
\]
point queries. The upper bound is worst case, the lower bound holds for worst-case expectation even with exact values. The input is fixed and the sampler uses fresh private randomness. No restriction on \(L\epsilon^4\) is needed. The claim counts value queries with arbitrary dynamic range.

Choose a fixed integer \(R\ge\max(1,\sqrt B)\). Enumerate if \(L<R\). Otherwise split into blocks of length \(w=\lfloor L/R\rfloor\) and one possible shorter block. There are at most \(2R\) blocks. In each block of length \(l\) use \(\lambda=1/w^2\). Then \(B/L^2\le\lambda\) and \(\lambda l^2\le1\). Choose a dyadic power \(\epsilon^{4/5}/2\le\rho\le\epsilon^{4/5}\). The local construction of §§3–4 uses only \(\epsilon\le2\rho\), \(\rho\le1/2\) and the displayed local curvature condition. It costs \(O(\log(2l)+\rho^{-1/2})\) per block. Use one sampler for the union, costing \(O_c((\rho/\epsilon)^2)\). Both powers equal \(\Theta(\epsilon^{-2/5})\). Direct summation gives the length cap. The compact implementation in §6 applies with \(N=L\). The proof requires no estimates of slopes from outside these blocks.

## Details of the adverse checks

**Secants and cliffs in the general theorem.** Write \(d_i=\log f_{i+1}-\log f_i\). Then \(d_v\le d_u+(v-u)\kappa/n\) for \(v\ge u\). For an internal difference in a block, all \(w\) differences used for the left secant lie earlier by at most \(2w\), and all \(w\) for the right secant lie later by at most \(2w\). Averaging before scaling by \(w\) loses at most \(2w^2\kappa/n\le2\) on either side. The log error from the two endpoint replies is at most \(\log(9/7)<1\), leaving room for computing each secant to total absolute error one. Thus the padding four suffices. A missing point at \((j+2)w\) rules out the shortcut even if the current block is full. The first, last two full blocks and the remainder cover all exceptions. The eligible indices are consecutive. Reusing each cached secant for the two occurrences is essential for telescoping. With \(V\le U\) the signed clipped log difference before padding equals the log ratio when both signs agree and dominates it when they differ. The 1-Lipschitz bound adds at most eight. This includes arbitrarily steep negative jumps.

Ordering downhill when \(D>0\) is justified by the interval of true slopes. For \(t<w\), \(e^{-Dt/w}\le e^{-J_0}\le2^{-J_0}=\rho\). Iterating the comparison with the same offset in the first group of \(t\) terms certifies the final partial group as well. For grouping the retained prefix, \(q=1\) has zero variation within a group, even when the slope exceeds \(\rho\). Otherwise \((q-1)A/w\le\rho\). Reversal preserves second differences and the spacing-\(q\) second difference has nonnegative triangular weights of sum \(q^2\). The representatives satisfy \(q^2(l')^2\le w^2\). The lift to each member costs at most \((e^\rho-1)H\le2\rho H\). A shorter final group is charged using its own length. At a single point \(|f-y|\le\epsilon y/(1-\epsilon)\le(16/7)\rho y\), so the factor three is safe.

**Search with inconsistent comparisons.** With the modified replies \(v\) to the log-concave sequence \(g\), a left discard at \(x<z\) has \(g_x/g_z\le5/3\). For any discarded \(i<x\), concavity implies \(g_i/g_x\le(g_x/g_z)^{(x-i)/(z-x)}\le5/3\), since the exponent is at most one. Each discard is charged once against a recorded point. Thus \(\max g\le(20/9)M\le3M\), even if the true peak is lost in the first comparison. The opposite side follows by reversal.

A level-\(j\) failure forces a true value below the center. The true values thereafter are nonincreasing regardless of later replies. Bisection needs only opposite decisions at the ends. Both true endpoint lower bounds propagate throughout a retained band by log concavity. In the first band the center supplies the missing left endpoint. At a real first failure \(d\), \(g_d/g_0\le5/12\), and
\[
 v_{3jd}\le (5/3)M(5/12)^{3j}<M4^{-j}.
\]
If this index is absent the sentinel suffices. The case \(d=1\) leaves an empty first band, covered by half the center in the mass estimate. A repeated failure omits no new interval. Each advancing gap has at most \(\rho d\) open indices and costs at most \(2U_j\rho d\). At a real last failure \(b\), log concavity gives \(g_{kb}\le g_b(g_b/g_0)^{k-1}\), with \(g_b/g_0\le5/12\). Since \(e^{Q_i}\le e^{1/2}\), \(e^{1/2}(4/3)<3\) proves the tail envelope. Its total is bounded by \(6bM4^{-J_0}\le18J_0\rho^2dM\le9\rho dM\).

**Corners at every scale.** For a log chord on \([x,y]\) the nonnegative defect \(d\) is concave with zero endpoints. A maximizer to the left of the midpoint \(z\) bounds \(d_z\) below by joining that maximizer to \(y\), and conversely on the other side. The distance ratio is at least \(1/3\), including a width-three gap. The two chords from \(z\) to the endpoints have total interior sum \((y-x)d_z/2\). Therefore even an isolated corner next to a knot is covered by three times its midpoint defect. The noisy logs after clipping have error at most
\[
 \rho+2\epsilon/(1-2\epsilon)\le(19/3)\rho<7\rho.
\]
The positive part in the measured defect is nonexpansive. The true log error is at most \(3\widehat d+49\rho\), so the exponential Lipschitz factor two and Taylor error \(\rho/128\) fit within \(6\widehat d+100\rho\).

On each half of the mesh an open interior integer has distance to the nearer outer endpoint equal to its offset, also for odd diameter. If offsets repeat, take the final generating index \(k\) for the left offset of the gap in inward order. For \(k\ge1\), width at least two implies \((2k+1)m/r^2>1\). The width is then at most \(6km/r^2\), and the interior offset strictly exceeds \(mk^2/r^2\). The case \(k=0\) uses the product of the width and the offset. Hence the claimed weight bound \(9Dw_i/r^2\) holds. Discrete summation by parts gives the weighted curvature budget six because the clipped range of the **true** normalized log lies in \([-3,0]\) and its slopes change sign at most once. There is no bound on the individual second differences of the noisy samples. Multiplying by the exact quadratic Green weights gives \(\sum (y-x)d_z\le54D/r^2\), with singleton bands handled separately.

For numerical constants, the interior cost per side in units of \(\rho dM\) is at most
\[
 9\left(324/(1-4/9)^2+184/(1-1/4)^2\right)<12393.
\]
The knots add at most \(16\cdot3(9/8)e^{1/2}<90\) units. Gaps, tails and center fit within the stated local allowances using \(S_{\rm local}\ge(d_++d_-)M/5\). The local cap of §6 adds at most \((3/2)\rho dM\) per side. For the downhill tail the cap adds at most \(N\rho^K\max H_u\le\rho\sum H_u\) over retained offsets. Using the quoted prefix bounds gives \(\sum E\le(201000+3\cdot512)\rho S\), \(\sum H\le512(1+3\rho)S\). Thus a proposal total at most \(10^6\rho S\) after doubling is safe in the unweighted case.

**The signed residual and adaptive noise.** Condition on all construction queries and replies. Let \(P_i'\ge E_i+\rho H_i\) be the rounded proposal masses, \(W=\sum P_i'\le C\rho S\), \(\pi_i=P_i'/W\). With fresh independent indices, \(X=(f_I-a_I)/\pi_I\) and \(Y=f_I/\pi_I\) are exact random variables of magnitudes at most \(W\) and \(W/\rho\). For \(m\) as in §1 the two Chebyshev failure bounds are at most \(1/32\) and \(\epsilon^2/(32\rho^2)\le1/8\). On their joint good event, the actual noisy average differs from the exact one by at most \((1-c)\epsilon\overline Y\) pathwise. This step does not require independence of repeated answers, mean-zero noise, or different indices in the sample. The \(\rho H_i\) component of the proposal is what controls \(Y\) even where the residual vanishes. Coupling to the untruncated integer sampler loses at most another \(1/12\) for its stopping cap. The total failure bound \(5/32+1/12\) is below \(1/3\).

For compact arithmetic round **per index**, then multiply each constant mass by its interval length. Each integer count is \(O(N)\) per index, so the cumulative count is \(O(N^2)\). The capped tails need only \(O(\log(2N))\) pieces per cut. On an interpolation gap the polynomial uses the original local coordinate in \(Q\) even if coordinates have been reversed for the search. Power sums of its terms require only polynomial bit length in the degree and index length, with the common height exponent kept separately. Working in units of \(W\) controls the rounded sampled summands individually by \(O(1/\rho)\), despite possible cancellation in their average. Dyadic answers of bounded mantissa and signed-exponent length give the stated polynomial overhead. For arbitrary comparable weights the query proof goes through by positivity. A compact runtime requires extra structure or access to weighted interval sums.

## Lower bounds and a refinement for varying noise

Allow a prescribed relative answer error \(0\le\eta\le\epsilon\) and write \(\gamma=\epsilon-\eta\). For \(\gamma>0\) the same upper argument gives
\[
 O_B\!\left(\min\left\{L,\ \log(2L)+\gamma^{-2/5}+(\epsilon/\gamma)^2\right\}\right).
\]
Indeed, choose \(\rho\) within a factor two below \(\max(\gamma^{4/5},\epsilon)\), and use \(c=\gamma/\epsilon\) in the explicit sample count. The construction requires \(\epsilon\le2\rho\) and its constants are independent of \(c\). This matches the following lower bound whenever \(\gamma\gtrsim\epsilon^{5/4}\). For smaller positive slack these estimates alone do not settle the dependence on \(\gamma\).

**Accuracy.** The following uses the chord choices and conditional counting idea of [RandomFine](RandomFine.md). For each positive log-concave table \(y\), give replies \(y_i\) on both inputs \(f_i=y_i/(1+\eta)\) and \(f_i=y_i/(1-\eta)\). The same random tape gives identical transcripts. Per-input success at least \(2/3\) forces simultaneous success with probability at least \(1/3\). Write \(S_y=\sum y_i\le U\). A simultaneous successful output \(o\) forces
\[
 \frac{o(1+\eta)}{1+\epsilon}\le S_y\le
 \frac{o(1-\eta)}{1-\epsilon}.
\]
Intersecting with \([0,U]\) leaves length at most \(4\gamma U\) because \(o\le(1+\epsilon)U/(1+\eta)\) whenever the intersection is nonempty.

Set \(N=L-1\), and for \(N\ge1\) choose \(M=\lfloor\min(N,\gamma^{-2/5})/256\rfloor\), interpreting the second term as infinite at zero. For \(M\ge4096\), partition \([0,N]\) at the rounded multiples \(\lfloor jN/M\rfloor\). Each width \(h\ge N/(2M)\) is at least two. Take \(y_i=1-\beta i^2\) with dyadic \(1/(4N^2)\le\beta\le1/(2N^2)\). In each cell independently use this curve or its endpoint chord with equal probabilities. This is a positive concave polygon on a subset of the original integer knots, so it is log concave. Even the chord values have short dyadic representations since their deficits at offset \(i\) are \(\beta i(h-i)\). Each bit adds at least
\[
 d=\frac{N}{256M^3}
 \quad\text{since}\quad
 \frac{\beta(h^3-h)}{6}\ge\frac{h^3}{32N^2}.
\]
Use \(U=2N\).

At a stopped history with fixed tape and \(Q\le M/2\) queries, reveal the bit in each cell touched in its interior. At least \(m\ge M/2\) unexposed bits remain independent and fair. Under a uniformly random ordering of them, the sequence of successive prefixes increases the target by at least \(d\) at each step. At most \(1+4\gamma U/d\) prefixes can lie in the required interval. A random prefix with independent binomial size \(\operatorname{Bin}(m,1/2)\) has exactly the fair subset law and its largest size probability is at most \(2/\sqrt M\), by the central binomial bound. The conditional probability of simultaneous success is therefore at most
\[
 \frac2{\sqrt M}+4096\gamma M^{5/2}\le1/8.
\]
Thus \(1/3\le1/8+2\mathbb E Q/M\), proving \(\Omega(\min\{L,\gamma^{-2/5}\})\). For bounded cases, coupling constant tables of values one and four forces a query with probability at least \(1/3\). At \(\eta=0\) this argument uses exact replies throughout.

**Location.** For clarity, the nested-interval family of [TreeCrit](TreeCrit.md) works directly on the sequence. Start with width \(2\cdot4^J\le L-1\) maximal and equal base-two log heights zero at the endpoints. Extend to the right with slope \(-5^J H\), where \(H=\lceil\log_2(4L)\rceil\). At depth \(j<J\), for parent width \(b\) and endpoint height \(A\), choose uniformly and independently the child \([1/8,3/8]\) or \([5/8,7/8]\) in relative coordinates. Give its endpoints height \(A+5^{J-j}Hb/8\) and interpolate the gaps. Each inward slope has magnitude \(5^{J-j}H\) or one fifth of it. At the width-two leaf use a fair bit to keep the midpoint flat or raise it by \(H\). In all cases the log slopes are nonincreasing. For fixed path the two sums differ by a factor at least four because all flat-table heights are at most the leaf endpoint height.

Expose path bits during each call only while the location is strictly inside the current open interval. The two child interiors are disjoint, so conditionally the chance of exposing at least \(k\) new bits is at most \(2^{1-k}\). This remains true given the tape and exposed history. Summing over calls that occur gives at most \(2\mathbb E Q\) exposed bits in expectation. Accessing the hidden midpoint requires all \(J\) bits. Coupling the two leaf flags thus bounds success by \(1/2+\mathbb E Q/J\) for \(J\ge1\). This proves \(\Omega(\log(2L))\) with the scale argument for small lengths. Together the two lower bounds give the claimed single-interval order at fixed slack.

**Endpoint.** At \(\eta=\epsilon\) there is a direct \(L/3\) expected lower bound. Fix one strictly positive strictly log-concave table \(y\). On input \(y/(1+\epsilon)\) answer \(y\). For each possible index \(i\), perturb \(y_i\) upwards by an arbitrarily small positive amount preserving strict log concavity. Use this perturbed table divided by \(1-\epsilon\) as the second input and answer with the perturbed table. The two acceptable intervals are disjoint because the upper end for the first input is \(\sum y\), strictly below the second lower end. Coupling tapes implies each \(i\) is hit on the first input with probability at least \(1/3\). Summing proves the assertion. The length cap at this endpoint assumes the sum of all replies can be output without further error. For \(\eta>\epsilon\), two different constant tables can give identical replies and disjoint success intervals even with unlimited calls.
