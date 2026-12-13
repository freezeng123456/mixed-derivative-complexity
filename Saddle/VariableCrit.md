# Internal adversarial review of the variable-accuracy bound

13 December 2026 · Private mathematical check by a separate AI reviewer

**Verdict.** [VariableLower](VariableLower.md) proves its randomized lower bound in the [fixed-weight point model](Threshold.md) with one wording correction. Say **relative interior of the column cone** throughout. For example, two identical rows \((1,2)\) satisfy the nonconstant-order hypothesis but their cone has empty ambient interior. The construction already gives relative interior because every tilted coefficient is positive. The proposed removal of the logarithm in [PeakUpper](PeakUpper.md) also holds. The conclusions below concern point queries only.

## 1. Valid inputs and scale of each perturbation

The normalization \(m^{r/2}\xi^N\) multiplies every outcome by a fixed positive scalar. The strict inequality above the infimum admits a rational positive tilt by continuity. In [CircuitCrit §§2–3](CircuitCrit.md), conditioning on the nonbasis Poisson counts gives the required upper bound at **every** central site, since each of the \(r\) remaining modal probabilities is \(O(m^{-1/2})\). The lower bound uses only sites \(s_0+dt\). At those sites \(ma+tz\) is integral and positive. Rounding in the kernel from an integral witness and varying a fixed integer real basis by \(O(\sqrt m)\) gives \(\Omega(m^{(q-r)/2})\) distinct witnesses of mass \(\Omega(m^{-q/2})\) each. This includes nullity zero. The taper costs a geometric tail bounded by \((O(m^{-3}))^{|s-u|}\) from the nearest endpoint \(u\). Thus missing residue classes and arbitrarily small **fixed** weights affect only constants.

On the nonconstant part of the plateau profile write \(v=2|u|-1\). Its second derivative is \(16(3v^2-1)\le32\). Its derivative vanishes at both joins. Only one bump can contribute at any real point. The log multiplier therefore has upper second derivative \(32h\log(2)/(dW)^2\le\sigma/m\) piecewise and no singular jump. Integrating against the unit tent covers even triples spanning two blocks. The seam triples are unchanged, including \(d=1\) because the endpoint multiplier is exactly one.

With log rounding error \(\eta=m^{-3}\), the error relative to the *increase* on the plateau is bounded by
\[
 (e^\eta-1)\frac{2^h}{2^h-1}
 \le (e^\eta-1)(1+1/(h\log 2))=O_\alpha(m^{-2}).
\]
The same expression bounds any point's absolute rounding error divided by the plateau increase. Clamping at one preserves nonnegativity. At least \(2\lfloor W/2\rfloor+1\ge W\) progression sites have plateau height, and at most \(2dW+1\) indices can change. This proves (3) uniformly in the height. The second-difference error \(4\eta\) fits the remaining slack. Even when the required output tolerance is much smaller than \(\eta\), the rounded jets themselves are the actual inputs.

## 2. Adaptive queries and conditional success

Fix a random tape and all groups except group \(i\). List the \(t\) distinct blocks of that group in order of first visit on the inactive run. Its locations have no effect on this run. If the selected location has rank \(j\le t\), the first hit costs at least \(j\) probes in this group regardless of the bit. If absent, the cost is at least \(t\). A hit includes a probe returning the baseline. Thus
\[
 \Pr(\mathrm{hit}_i)=t/r_i,\qquad
 \mathbb E Q_i\ge t(2r_i-t+1)/(2r_i)
                \ge (r_i+1)\Pr(\mathrm{hit}_i)/2.
\]
These are conditional statements, with the other groups and tape fixed. Since \(r_i+1\ge M/K\), summing after averaging gives (4). No bound on an out-of-distribution stopping time is needed. An inactive group has positive probability under the distribution itself. Nontermination with finitely many queries can also be counted as failure using all visits ever made.

Fix the tape and all locations. Augment each transcript by the bits of the hit groups. Its preimage in the bit cube is **exactly** the subcube specified by those bits. Every change to unseen bits leaves all replies, subsequent queries, precision choices and stopping unchanged by induction. Conversely the augmentation fixes every hit bit. This argument survives queries at infeasible or rounded-to-baseline sites. Conditioning on this augmented transcript therefore leaves independent fair bits, even when the algorithm stops early.

For \(l\) unseen bits a uniform maximal chain visits an allowed interval of length \(2\epsilon S_{\max}\) at most \(1+2\epsilon S_{\max}/a_*\) times. A subset of size \(j\) occurs with probability \(1/\binom lj\), giving (5) after averaging. For clarity, the central masses \(b_l\) obey \(b_{2j+1}=b_{2j+2}=b_{2j}(2j+1)/(2j+2)\). Induction gives \(b_{2j}\le(2j+1)^{-1/2}\), and \(b_l\le1/2\) for \(l\ge1\). Markov applied to \(H\) then gives success at most \(7/12+4\mathbb E Q/M\), hence \(\mathbb E Q\ge M/48\). This is a distributional expected-cost bound, which implies the claimed worst-case expected bound.

Exact replies simulate any fixed rounding rule depending on the value and requested precision. Independent oracle randomness can be included in the tape. For a guarantee against arbitrary admissible errors, one fixed admissible rule suffices for the lower bound. An oracle allowed to encode unseen bits in its choice of rounding or representation would violate the access assumptions.

## 3. Uniformity at both crossovers

Write \(x=m\epsilon^4\). For \(x\le1\), choosing \(c\le\delta/16\) gives \(T/(4M)\ge2\) for large \(m\) and \(W\asymp m/M\) with constants independent of smaller \(c\). The blocks fit since \(M(2W+1)\le T/2+M\). The integer \(M\) grows at least on the scale \(c\sqrt m\), uniformly in this regime. Because \(MW=O(m)\) and \(h\le1\), \(S_{\max}=O(m)\). The two terms controlling the extra conditional probability in (5) satisfy
\[
 \epsilon\sqrt M\le\sqrt c\,x^{1/5},
 \qquad \epsilon M^{5/2}/m\le c^{5/2}.
\]
Both can be made small uniformly, including \(x=1\) and the saturation \(\epsilon\le m^{-3/2}\) where \(M=\lfloor cm\rfloor\). The latter needs no increase in the jet mantissa length.

For \(x\ge1\), \(h=2g+\lceil\log_2(2+x)\rceil\). With \(g\) fixed first, \(W=o(m)\) uniformly since \(x\le m/256\). The comparison constants for \(M\asymp\sqrt{m/h}\) can be chosen independently of \(g\) by increasing the starting order. As \(\log(2+x)/x\) is bounded here,
\[
 K/M\lesssim \sqrt{h/m}+2^{-g}\sqrt{1+g},
 \qquad Ka_*/m\gtrsim 2^g(2+x)\sqrt{h/x}.
\]
The second inequality uses \(K\ge 2^{-g}/(2\epsilon^2)\), including when \(K=1\). Thus one choice of \(g\) makes \(K\le M\), \(Ka_*\ge S(D)\), and \(2\sqrt2(1+D_*)2^{-g/2}\le1/12\). For \(K=1\) the conditional no-hit sums have ratio at least two, strictly above the required \(5/3\). For \(K\ge2\) one has \(\epsilon\sqrt K\le2^{-g/2}\). No gap occurs at the integer switch.

The two proposed rates compare by \((m/\epsilon)^{2/5}=\sqrt m\,x^{-1/10}\). Replacing \(m\) by a fixed positive multiple changes \(\log(2+x)\) by bounded factors uniformly in \(x\). For an order ceiling \(L\), the last ray order is at least \(L/2\) for large \(L\), and its logarithm in the denominator is no larger than the one at \(L\). This verifies the order-ceiling version.

## 4. Removing the level count in the upper envelope

Use progression **index** coordinates separately on each progression. Write \(I\) for a leaf, \(d_I=|I|\), and \(J_I\) for the adjacent charged interval of the same length. For unit leaves set \(J_I=I\). The hypotheses needed are pointwise. In either acceptance test the interpolation bound on the neighbor gives \(a_i\ge 2^{-2T-1}a_{\rm anchor}\) there. Since \(p_i\ge P/2\) and \(a_{\rm anchor}\ge U_{\rm anchor}/2\), the constant leaf envelope is bounded by
\[
 E_I\le F\min_{i\in J_I}z_i,\qquad F=2^{4T+4}.
\]
Unit leaves satisfy this with factor four. A bound by the neighbor's average alone would not justify the following step.

At level \(t>0\), each \(J_I\) with minimum at least \(t\) belongs to one component \([a,b]\) of \(\{i:z_i\ge t\}\). Put \(u=b-a+1\). Then \(d_I\le u\), and its adjacent or identical leaf lies in \([a-u,b+u]\) of cardinality \(3u\). Since leaves are disjoint, the total lengths assigned to that component are at most \(3u\), regardless of overlaps among the neighbors or the expanded components. Sum over components and integrate in \(t\) to obtain
\[
 \sum_I d_I\min_{J_I}z\le 3\sum_i z_i.
\]
Consequently \(S\le 3FZ\), and the rounded proposal mass in PeakUpper obeys \(Q\le6FZ\). The constant three is sharp for the geometric lemma alone. Take two consecutive tall sites as self-charged unit leaves. Place one leaf of length two on each side and charge each to the central pair. At a level selecting just that pair, six sites charge two.
