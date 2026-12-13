# A missing order and a change of period at equality

[Adversarial family](../EqualityRef.md) · [Program](equality.py) · [Run summary](equality.log) · [Enclosures](equality.jsonl)

Run the program with Python 3.12, python-flint 0.9.0 and SymPy from a scratch directory. It writes its JSON lines to that directory. The example checks the integer factor in [the fixed-polynomial proof](../Toric.md). It does not benchmark or implement the general scheme.

Take \(m=17,\ n=2^{6m}=2^{102}\), \(P(x)=x^2+x^5+\eta x^3,\ \eta=2^{-5m}\). Write \(a,b,c\) for the counts of the three displayed monomials. At order \(s\), the constraints are \(a+b+c=s,\ 3b+c=n-2s\). The entropy minimizer has coordinates proportional to \(1,t^3,\eta t\), where \(t\) is the positive root of
\[
             (3s-u)t^3+(s-u)\eta t-u=0,\qquad u=n-2s .
\]
Compute the root by integer bisection and evaluate the profile in ball arithmetic. For the actual coefficient start with the least nonnegative \(c\equiv u\bmod 3\). Increasing \(c\) by three decreases \(a\) by two and \(b\) by one. The weight ratio is
\[
                  \frac{\eta^3 a(a-1)b}{(c+1)(c+2)(c+3)} .
\]
It decreases until the sum stops. A geometric bound encloses any remaining tail.

* At \(s=(n+1)/5\), the equality \(3a+2c=1\) rules out every integer solution. All three real means are positive.
* At \(s=n/2-1\) there is just one term. Near \(s_0=n/2-2^m\) the third mean is about 0.0002133. The integer probability factors across three successive orders differ by a factor exceeding 43.9 million. Three pairs of orders spaced by three have maximum relative difference less than 0.00001145.
* Near \(\lfloor2n/7\rfloor\), the third mean is about 18,724.6. All three means are large at this scale. The largest observed relative difference between adjacent probability factors is below \(7\cdot10^{-31}\). These numerical sizes illustrate the two regimes. They do not assert that the conservative general cutoffs select this exact partition.

To check equality in the **jet** condition, minimize \(1+(\mathbb E X)^2/\operatorname{Var}X\) for the three tilted probabilities. Rational root counting verifies one positive stationary point. At the minimum \(C_*\) exceeds \(49/9\) by about \(6.58\cdot10^{-26}\). Set
\[
 G_s=\big((s+13)!/13!\big)^{C_*}
 \left(\frac{1+C_*/s_0}{(1+1/(s_0+13))^{C_*}}\right)^{(s-s_0)_+}.
\]
The consecutive ratio is exactly \(1+C_*/s_0\) at \(s_0\). At other interior indices its log is at most \(C_* /(s+13)\le\log(1+C_*/s)\), since \(C_*<6\). The script also verifies the equality numerically by overlapping ball enclosures. It records the log contribution of each feasible test order.
