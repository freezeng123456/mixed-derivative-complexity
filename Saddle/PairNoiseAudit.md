# Internal adversarial check of signed widths

13 December 2026. I found no counterexample to [NoiseGap](NoiseGap.md) with a fixed true input, cached pilot values, adaptive replies within the stated interval, and fresh private sampling. I checked its search in [HighAccuracy](HighAccuracy.md) §3 and the lower bounds in [NoiseRef](NoiseRef.md). The query bound is uniform as the positive slack tends to zero. This is an internal review.

## The critical sign

Condition on the complete history through one hat's pilot. Write \(x^\pm=R_I(Z^\pm,t)\). Concavity and the pilot inequalities give \(x^-\le M_I=C_I+D_I/2\) and \(x^+\ge A_I=C_I-D_I/2\). For any radius \(p\ge0\), clipping changes a lower comparison by at least \(\min(0,C_I+p-x^-)\) and an upper one by at most \(\max(0,C_I-p-x^+)\). If \(D_I>0\), this proves (4) for \(p\le D_I/2\). For \(D_I\le0\), the proposed radius is zero, so the two changes are respectively at least \(-D_I/2\) and at most \(D_I/2\). This second case supplies the credit used on the first. In total,
\[
 \sum_I w_I(p_I-D_I/2)=(N-P)_+/2.
\]
Thus the lower comparison mean is at least the target lower sum, and the upper comparison mean is at most the target upper sum. If \(P\le N\), the deterministic center already lies in the target interval.

Uniform mirrored sampling counts each end with weight one half and each interior integer once, after multiplying by the width. This includes odd widths and width one. The overlapping cells cover every unit edge with weight one even for \(k=1\), when both copies must remain. With \(e=m-kh<h\), telescoping gives at most \(Ah(2h+e)/(2m)\) on the double cells. The rest costs at most \(2Ah(h+e)/m\). This uses a single cached value for each shared grid point. In particular \(2W\le 6Am/r^2\).

For \(W>0\), the two comparison estimators use the same random locations as the actual estimator. They bracket it for each realization even if two calls to the same index differ. Only the comparison estimators need independent summands conditional on the pilot. Their expectations include the zero-radius cells through the deterministic center. Each has standard deviation at most \(W/\sqrt r\), proving (1) by adding the two one-sided losses. No noise-dependent bias remains.

## Endpoints and constants

A failing level need not be the first true crossing. Its true height lies below the peak's, so all later true values are bounded by it. A passing pair of ends supplies a lower bound throughout the interval. The first real failure satisfies \(g_d/g_p\le5/12\), which proves the subsequent search cap. Gaps cost at most \(8\tau Md\) per side and the final tail at most \(18J\tau^2 Md\le9\tau Md\). A sentinel has no tail.

The central knot gap lies in \([t,4t)\). For peak distance \(a\ge2\) the shortest adjacent gap is at least \(a/2\), the support length at most \(9a/2\), and each edge is at least \(a/2\) from either outer boundary in the edge indexing of §2. At \(a=1\) the length is at most five. This verifies the log slope bound \(27/m+1/l\le28/m\). The product curvature bound is \(2355+2\cdot9\cdot84=3867<4096\). Omitted mass is at most \(1210\tau S_0\). The geometric bound for exponent \(1/6\) is below 1792, and even using 2000 gives a conditional loss coefficient \(12600\cdot5\cdot2000/2^{32}<1/32\). Conditioning in sequence and Markov's inequality suffice across hats and blocks.

The lower bound's simultaneous-success coupling gives probability at least \(1/3\) under the two rescalings. The random chord bits left unqueried are still fair at a stopped history. The increasing-chain estimate therefore applies to worst-case expectation. The separate hidden-location construction and the single-coordinate perturbation at zero slack also pass.

For finite arithmetic, state that the accuracy parameters have finite rational encodings. When enumerating directly without constructing \(H\), use the largest reply as scale and round each normalized term within \(\gamma/(32L)\). Total extra error is at most \((1+\eta)\gamma S/32\). This clarification does not affect query complexity. At zero slack the exact-output proviso is essential.
