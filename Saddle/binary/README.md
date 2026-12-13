# Special cases of the binary-order reduction

[Derivation](../BinaryGraph.md) · [Internal audit](../BinaryGraphAudit.md) · [Program](check.py) · [Summary](check.log) · [Log intervals](binary_logs.jsonl)

Use Python 3.12 with python-flint 0.9.0. In a scratch directory run the program by its full path. It writes `binary_logs.jsonl` there. The intervals bound numerical error and the indicated explicit reference tails. The program checks specialized reductions at selected scales. It does not implement the full algorithm, certify its asymptotic constants or measure performance.

Each profile tests the raw derivative and one insertion for every unordered pair of indices, including diagonal monomials. The seven profiles give 43 outputs with seven exact zeros.

* **Conditional variance.** Two large classes have a common pair count of mean \(L=2^{120}\), the first has an additional loop rate \(H\), and a class of order \(M=4H\) allocates its incidences between them with equal probability. Condition on the satellite count and sum the exact binomial probabilities times two Poisson masses. The compressed estimate uses determinant \(4HL+M(L+H)\) and lattice covolume two. With \(H=512\) its largest relative discrepancy among seven entries is below \(0.000753\). Dropping the categorical variance leaves \(4HL\) and causes about 41.4% error on the value. Smaller \(H\) gives larger discrepancies in the saved log.
* **Rare parity correction.** Each order is \(2^{256}+1\). A cross rate \(r=2^{-10000}\) gives a nonzero value even though a single cross edge is required. The first feasible term and a geometric tail bound \(4r^2\) on the log error suffice for a reference. With \(r=0\), the value and both diagonal insertions vanish, while the off-diagonal insertion survives. The proxy uses order \(2^{115}+1\).
* **Exact balance.** A common rate \(2^{160}\) and two small incidence rates \((3,2)\) or \((1,0)\) determine the three counts uniquely. Four outputs vanish for the second profile. The largest discrepancy among positive outputs is below \(1.37\cdot10^{-29}\).

A separate integer recurrence checks two odd complete blocks of sizes three, five and seven per block joined by a bridge of weight \(1/(m2^{500})\). Removing the bridge annihilates the value and preserves its coefficient gradient.
