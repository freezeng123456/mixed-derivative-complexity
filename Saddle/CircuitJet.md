# A circuit obstruction for outer derivative queries

Private internal proof, 13 December 2026. The argument uses elementary linear programming, the Poisson mass formula and Stirling's estimate. It generalizes the block construction in [SharpReview, §1](SharpReview.md). It proves the lower bound above the specified threshold. A matching algorithm at or below the threshold is a separate question.

## Statement and access model

Fix \(V\in\mathbb Z_{\ge0}^{p\times q}\) with nonzero columns \(v_i\), and let
\[
 \rho=\min_{y\in\mathbb R^p}\|\mathbf1-V^\top y\|_\infty>0 .
\]
Given \(N\) and positive rational weights \(w_i\) in binary, consider
\[
  Z=\sum_{k\in\mathbb Z_{\ge0}^q:\, Vk=N}
       G_{|k|}\prod_i w_i^{k_i}/k_i!,\qquad n=\|N\|_1 .
\]
Here \(|k|=\sum_i k_i\) for a nonnegative vector. Since the columns are nonzero, \(|k|\le n\). The only access to \(G\) is an individual jet value at a requested index, possibly to any requested relative precision. The support is known, and on consecutive positive triples with \(s\ge1\) assume
\[
            G_{s-1} G_{s+1}/G_s^2\le 1+C/s.                 \tag{1}
\]

For every fixed \(C>1/\rho^2\) and \(0<\epsilon\le1/4\), worst-case deterministic relative error \(\epsilon\) requires
\[
          \Omega_{V,C}\!\left(\min\{m,\sqrt{m/\epsilon}\}\right)
                                                                 \tag{2}
\]
point queries on a family with \(n=\Theta_V(m)\), for all large integer \(m\). This holds even for exact replies and strictly positive rational jets at **every** index \(0,\ldots,n\). In particular fixed error \(1/4\) requires \(\Omega(\sqrt m)\) queries. The input weights have \(O_V(\log m)\) bits, and each jet has an \(O_{V,C}(\log m)\)-bit rational mantissa and a binary exponent of that size.

The family for (2) uses a hidden table of bits, with at most one lookup per jet evaluation. A separate construction below needs only one hidden integer of \(O(\log m)\) bits and yields \(\Omega_{V,C}(\sqrt{m/\log m})\) queries at error \(1/4\). Neither statement concerns algorithms given the formula, the table, or access to other functionals of the jets.

## 1. Selecting the circuit

Duality for distance to a subspace gives
\[
   \rho=\max\{\mathbf1^\top z:Vz=0,\ \|z\|_1\le1\}.
\]
Take an extreme maximizer. It has unit norm. If the kernel restricted to its support \(A\) has dimension at least two, there is a nonzero kernel vector \(h\) supported there and orthogonal to the sign vector of \(z\). Then \(z\pm\delta h\) are both feasible for small \(\delta>0\), a contradiction. Thus \(A\) is a minimally dependent column set. Rescale \(z\) to its primitive integral generator with positive sum. Put
\[
   a_i=|z_i|,\qquad L=\sum_i a_i,\qquad d=\sum_i z_i=\rho L>0,
   \qquad J=A^c .
\]
Both signs occur since every column is nonzero and nonnegative. In particular \(d<L\). Use
\[
     N=mVa,\qquad s_0=mL,\qquad
     w_i=ma_i\ (i\in A),\qquad w_i=m^{-4}\ (i\in J).
\]
The active integral solutions with \(k_J=0\) are \(k=ma+tz\) for \(t\in[-m,m]\cap\mathbb Z\), by primitivity. Their totals are \(s_0+dt\). The two endpoints show \(0\le s_0-dm<s_0+dm\le n\).

For any real \(u\) let \(x_i(u)=ma_i+z_i(u-s_0)/d\) on \(A\). For any fixed total \(s\) and inactive vector \(b=k_J\), at most one active vector occurs. In fact
\[
 \begin{pmatrix}V_A\\ \mathbf1^\top\end{pmatrix}(k_A-x(u))
   =\binom{-V_J b}{s-u-|b|}.
\]
The stacked matrix is injective because \(d\ne0\). Its fixed left inverse gives
\[
          \|k_A-x(u)\|_1\le K_V(|s-u|+|b|).                 \tag{3}
\]
This also handles totals outside the active residue class.

## 2. A smooth baseline and its precision

Choose a small fixed rational \(0<\delta<1/2\), set \(T=\lfloor\delta m\rfloor\), and let \(I=[s_0-dT,s_0+dT]\). On this real interval write
\[
 F(u)=\sum_{i\in A}\left[x_i\log(x_i/w_i)-x_i+
                             \tfrac12\log x_i\right],
      \qquad x_i=x_i(u).
\]
Every \(x_i\asymp_V m\), so the formula is regular even at nonintegral \((u-s_0)/d\). Direct differentiation gives
\[
 F''(u)=\sum_{i\in A}\frac{z_i^2}{d^2}
        \left(\frac1{x_i}-\frac1{2x_i^2}\right)
       \le \frac{L}{d^2m(1-\delta)} .
\]
At \(\delta=0\), \(L/d^2=(1/\rho^2)/L<C/L\). Hence one may fix \(\delta\) and a rational \(\sigma>0\) so that
\[
           \frac{L}{d^2(1-\delta)}+4\sigma
               <\frac{C}{L+d\delta}.
\]
At every interior integer \(s\) in \(I\), the central second difference of \(F\) is the integral of \(F''(s+r)\) against \(1-|r|\) on \([-1,1]\). Since \(\log(1+C/s)\ge C/s-C^2/(2s^2)\), this leaves at least \(3\sigma/m\) of slack in the log of (1) for all sufficiently large \(m\).

For integers \(s\in I\) fix deterministic dyadics \(D_s>0\) satisfying
\[
                    |\log D_s-F(s)|\le m^{-3}.
\]
For \(s\in[0,n]\) outside \(I\), let \(u\) be its nearest endpoint and put
\[
            D_s=D_u\,2^{-H|s-u|},\qquad H=4\lceil\log_2 m\rceil .
\]
The interior log second difference changes by at most \(4m^{-3}\), leaving at least \(2\sigma/m\). Outside it is zero, and at the two endpoints it is \(-H\log2+O_V(1)<0\) since \(F'\) is uniformly bounded on \(I\). This gives an everywhere positive baseline on the stated support with ample room for perturbations confined to its interior.

These dyadics are actual input values. For example, approximate \(F(s)/\log 2\) to absolute error \(m^{-3}/8\), split the rational approximation by its integer floor, then approximate the power of two of its fractional part by a positive dyadic to absolute error \(m^{-3}/8\). Here \(F=O_V(m)\). The required \(O_V(\log m)\) working bits up to a constant factor suffice because the log arguments are positive rationals of \(O_V(\log m)\) bits and their multipliers are \(O_V(m)\). More explicitly, range-reduce each argument to \([1,2]\) by a binary shift, use the series for \(2\,\mathrm{atanh}((r-1)/(r+1))\) with ratio of successive terms at most \(1/9\), and use the exponential Taylor series on a bounded interval. Truncations of length \(O_V(\log m)\) with rational arithmetic give polynomial bit cost in \(\log m\). There is no need to resolve which side of an integer the exact logarithm lies on. The tail exponent has magnitude \(O_V(m\log m)\).

## 3. Controlling every inactive contribution

For an integer \(s\in[0,n]\), let \(u\) be its projection onto \(I\), \(r=|s-u|\), and \(x=x(u)\). With \(P_x(k)=e^{-x}x^k/k!\), a direct identity is
\[
 e^{F(u)}\prod_{i\in A}\frac{w_i^{k_i}}{k_i!}
   =\prod_{i\in A}\sqrt{x_i}\,P_{x_i}(k_i)\,
         \exp\left[-\sum_{i\in A}(k_i-x_i)\log(x_i/w_i)\right].    \tag{4}
\]
For \(x\asymp m\), the maximum of \(P_x(k)\) over integer \(k\ge0\) is \(O(m^{-1/2})\). The ratio of successive masses puts a mode at \(\lfloor x\rfloor\), where Stirling's estimate proves the bound. At integral \(x=k\), \(\sqrt{x}P_x(k)=(2\pi)^{-1/2}(1+O(1/m))\).

The logs in (4) are bounded, so (3) bounds the exponential by \(B^{r+|b|}\) for a fixed \(B\ge1\). Including all factors, each feasible \(b\) contributes at most
\[
             K(B2^{-H})^r
                  \prod_{i\in J}\frac{(B m^{-4})^{b_i}}{b_i!}.
\]
No additional multiplicity occurs by (3). Summing over \(b\ne0\) costs the factor \(e^{|J|B m^{-4}}-1=O_V(m^{-4})\). Thus leakage is \(O_V(m^{-4})\) per index in \(I\), even at a missing residue. The total mass outside \(I\), including \(b=0\), is \(O_V(m^{-4})\) by a geometric series.

On each of the \(P=2T+1\) active totals \(s=s_0+dt\) in \(I\), the contribution with \(b=0\) equals \(c(1+O_V(1/m))\) by (4), where \(c=(2\pi)^{-|A|/2}\). In particular each is at least \(c/2\) and the full baseline sum \(Z_0\) is at most \(2cP\) for all large \(m\).

## 4. Disjoint perturbations

Let \(e\) be the smallest power of two at least \(\max(\epsilon,1/m)\). Use
\[
 A_0=2048e,\qquad
 w=\max\left(1,\left\lceil\sqrt{\frac{8A_0 m}{\sigma d^2}}\right\rceil\right),
 \qquad \phi(y)=\big(\max(1-y^2,0)\big)^2 .
\]
Pack \(M=\lfloor(P-2)/(2w+1)\rfloor\) consecutive disjoint integer blocks \([j-w,j+w]\) in \([-T+1,T-1]\). For all large \(m\), \(M\ge P/(8w)\) uniformly in \(\epsilon\). For any subset \(U\) of centers, at every integer \(0\le s\le n\) set
\[
          G_s=D_s\left(1+A_0\sum_{j\in U}
                   \phi\left(\frac{(s-s_0)/d-j}{w}\right)\right).   \tag{5}
\]
The multiplier is positive and rational. Its log as a function of real \(s\) has continuous first derivative, and its second derivative on each smooth piece is at most \(8A_0/(d^2w^2)\le\sigma/m\), since \(\phi''\le8\) and at most one bump is nonzero. Triangular averaging proves the same log second-difference bound. The endpoints of \(I\) and their neighbors are unchanged. Thus (1) holds. Every jet vector is realized by the polynomial \(\sum_{s=0}^n G_s X^s/s!\) at zero.

Run a deterministic algorithm on \(D\). If it makes fewer than \(M/2\) queries, choose \(U\) to contain every block missed by its queries, counting even queries at nonintegral \(t=(s-s_0)/d\) inside a block as hits. All its replies remain identical. At least \(w\) integral \(t\)'s per untouched block satisfy \(|t-j|\le w/2\), so the active contributions alone give
\[
  \frac{Z_U-Z_0}{Z_0}
       \ge \frac{9 A_0 w M}{128 P}
       \ge \frac{9 A_0}{1024}
       >\frac{2\epsilon}{1-\epsilon}.
\]
The acceptable intervals are disjoint. This proves (2) since \(w=O_{V,C}(\max(1,\sqrt{m\epsilon}))\).

The regular packing allows the queried block to be located by integer division, with one hidden bit per block. All rational factors in (5) have \(O_{V,C}(\log m)\) bits. After a single random access to the table, a reply to \(p'\) relative bits costs \(\mathrm{poly}_{V,C}(\log m+p')\) bit operations using a binary exponent. This oracle has \(M\) bits of auxiliary data. Counting those bits as part of a formula supplied to the algorithm, or requiring only \(\mathrm{poly}(\log m)\) total oracle storage, changes the model.

## 5. A succinct single-center variant

Put \(h=4\lceil\log_2 m\rceil\) and take the same packing with \(w=\max(1,\lceil\sqrt{8hm/(\sigma d^2)}\rceil)\). For a single hidden center \(j\), multiply \(D_s\) by a positive dyadic approximating
\[
                     2^{h\,\phi(((s-s_0)/d-j)/w)}
\]
to absolute log error at most \(m^{-3}\), returning exactly one when the exponent vanishes and exactly \(2^h\) at the center. The same range reduction as in §2 suffices. The log second differences increase by at most \(\sigma/m+4m^{-3}\), within the remaining slack. At the active center the incremental mass is at least \((c/2)(2^h-1)\), exceeding \(Z_0\) for large \(m\). A missed block therefore defeats relative error \(1/4\). Now \(M=\Omega_{V,C}(\sqrt{m/\log m})\), with a uniform oracle taking only the hidden center or a baseline flag in addition to the public data. This last construction does not give the larger query count in (2).
