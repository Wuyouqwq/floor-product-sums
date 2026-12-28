# VI. The first improvement at an original integer budget

Use [Part I](01-stable.md) for $F_c$. Here $k$ is the **original** budget, so $F_0(k)=C(k)$ but positive shifts can increase the score. Write $h=\sqrt2$, $\sigma=h-1$,
```math
\lambda_0=2\sigma,\qquad \lambda_J=2(13/\sqrt5-5),\qquad
c_*(k)=\inf\{c\gt 0:F_c(k)\gt C(k)\}.
```
The first improvement can come from a triple at the stable price or from a vector with many small entries. The rescaled threshold $`k c_*(k)`$ has a limiting distribution with an atom of mass $0.71746\ldots$ and a sharp lower edge governed by a negative Pell equation.

## Exact first shift

For all sufficiently large $k$, set
```math
Z=1+(2k-1)/h,\quad P=1+\left\lceil\sqrt{2k(k-1)+4}\right\rceil,\quad
m=2(P-1)^2-(2k-1)^2.
```
Let $n$ be the **largest** nonnegative integer of the parity of $P$ such that $2(n-1)^2\le m-7$. Define $`c_J,c_R`$ by
```math
\frac{k}{\sqrt{1-c_J}}-k=\frac{13+10\delta_J}{\sqrt{5+4\delta_J}}-5,
\quad \delta_J=\frac{c_J}{1-c_J},
\qquad
P=\frac{2k}{\sqrt{2-c_R}}+\frac{n c_R}{2-c_R}.
```
Take the small positive roots. Then
```math
\boxed{c_*(k)=\min(c_J,c_R),\qquad F_{c_*(k)}(k)\gt C(k).}
```

**Proof.** We use the [exact envelope in Part II](02-transition.md). The normalized budget is $T=k/\sqrt{1-c}$. At $c=O(1/k)$ the first stable price is the right side in the equation for $c_J$. Its derivative is bounded and $T'\ge k/2$. Taylor expansion gives
```math
k c_J=\lambda_J+
\left(\frac{48\lambda_J}{5\sqrt5}-\frac{3\lambda_J^2}{4}\right)k^{-1}
+O(k^{-2})
```
with positive coefficient. In particular $`k\le T<k+1`$ up to this first crossing.

For $`0<c\le c_J`$, pass to a subsequence with $kc\to\lambda\le\lambda_J$. For $`d\in\{3,5,6,7\}`$ the largest possible gain divided by $k$ has upper limit at most
```math
\frac{\lambda}{2d}-\frac{\sqrt d-1}{2}\lt 0
```
by Part II, (3) or (20) applied to the corresponding branches. The exceptional main value near 2 would require $\lambda/8\ge2/3$ by its price expansion. This leaves $d=2$.

Its phase is $\theta=2k/\sqrt{2-c}$. Any winning numerator $p$ satisfies
```math
Z-O(k^{-1})\le p\le \theta+O(k^{-1/2})\le Z+\frac{\lambda_J-\lambda_0}{2h}+o(1).
```
Indeed $H_2(p)=\lfloor(p-1)^2/4\rfloor$ and any ordinary bonus is at most 3. An extra numerator requires at most $O(\sqrt k)$ small entries to remain competitive, by the exact score below. The width $`(\lambda_J-\lambda_0)/(2h)=0.28253\ldots`$ is below every positive ordinary bonus price for $d=2$, whose limits are at least $`17\sqrt{10}/5-10>0.75`$. Thus the ordinary numerator has no bonus if it wins. The least integer with $`H_2(p)>C(k)`$ is exactly $P$, and $P\ge Z$. No larger integer can win in this interval.

With numerator $P$ and $l$ small entries, take $(P-l)/2$ copies of $\sqrt{2-c}$ and $l$ copies of $(1-c)/\sqrt{2-c}$ in the original coordinates. Feasibility and gain are
```math
P\le \theta+\frac{lc}{2-c},
\qquad
\frac{(P-1)^2-(l-1)^2}{4}-C(k)=\frac{m+1-2(l-1)^2}{8}.
```
The ordinary value uses $l=0$ or $1$ according to parity. These expressions also cover the extra numerator, by Part II, Section 1.2. To obtain at least one point as early as possible one takes $l=n$. Such an integer exists by the ordinary value, and $`n=O(\sqrt k)<P`$. The right side of the feasibility test increases strictly with $c$. This proves the formula and attainment.

## Distribution and the second term in the count

Write $y=P-Z$, $L(y)=\lambda_0+2hy$. Uniformly in $k$,
```math
k c_R=L(y)-2L(y)\sqrt{h y/k}+O(k^{-1}).
```
Indeed $y\in(0,1+O(1/k))$, $n=\sqrt{2h k y}+O(1)$ by the formula for $m$, and substitution in the increasing equation for $c_R$ gives the expansion. It follows that $`kc_*(k)`$ converges in empirical law to
```math
\boxed{\min\{\lambda_J,\lambda_0+2hU\}},\qquad U\ \text{uniform on }[0,1].
```
The upper atom has mass $`1-(\lambda_J-\lambda_0)/(2h)`$. Indeed $`y=\{-Z\}`$ except when $`\{-Z\}=O(1/k)`$, since the unrounded threshold defining $P$ exceeds $Z$ by $O(1/k)$. The exceptional set has $O(\log K)$ members up to $K$. Within a dyadic block $`M\le k<2M`$, the phases are separated by $\gg1/M$ by the nonzero integer norm of $a+b\sqrt2$.

For every fixed $`\lambda_0<\lambda\le\lambda_J`$, put
```math
x=\frac{\lambda-\lambda_0}{2h},\qquad b=\frac{\lambda\sqrt{h x}}{h}.
```
Then
```math
\#\{k\le K:F_{\lambda/k}(k)\gt C(k)\}
= xK+2b\sqrt K+O_\lambda(K^{1/4}\log(2K)).
```
Only $`k>\lambda`$ are counted. In particular the upper endpoint still excludes the stable candidate since $`kc_J>\lambda_J`$. The $\sqrt K$ term measures the effect of the small entries.

To prove the count, the expansion shows that $kc_R\le\lambda$ is sandwiched between $y\le x+b/\sqrt k\pm O_\lambda(1/k)$, by first restricting the uncertain range to $y=x+O(k^{-1/2})$. The phases $`\{-Z\}`$ in any block of $N$ consecutive indices have interval counts with error $O(\log(2N))$. For a direct proof take the denominators $q$ of the approximants $p/q$ given by $(1+\sqrt2)^j=p+q\sqrt2$. The error in the slope is $O(q^{-2})$, so each block of $q$ consecutive phases lies within $O(1/q)$ of a translated uniform grid, using $\gcd(p,q)=1$. Greedily decomposing $N$ uses $O(\log(2N))$ such blocks since the denominators grow geometrically with bounded ratios.

Split each dyadic block starting at $M$ into $O(M^{1/4})$ intervals of length at most $M^{3/4}$. On each interval the two thresholds vary within a common interval of width $O_\lambda(M^{-3/4})$. Replacing them by constants costs $O_\lambda(1)$ in expected count there, in addition to the interval discrepancy. Summing and using $\sum_{k\le K} k^{-1/2}=2\sqrt K+O(1)$ proves the claim.

## All corrections on the scale $k^{-2}$

For any fixed real $\gamma$, take
```math
c=\lambda_0/k+\gamma/k^2.
```
Use $P,m$ from the exact first-shift formula and define
```math
\Gamma(m,l)=\frac m2-\frac{3\sigma^2}2-2h\sigma l.
```
For all sufficiently large $k$ the **exact gain** is
```math
F_c(k)-C(k)=
\max\left(\{0\}\cup\left\{
\frac{m+1-2(l-1)^2}{8}:
\begin{array}{l}
l\ge1,\ l\equiv P\pmod2,\\
7+2(l-1)^2\le m,\ \Gamma(m,l)\le\gamma
\end{array}\right\}\right).
```
Only $m\le5\gamma$ can contribute. Thus all exceptional indices come from finitely many equations $(2k-1)^2-2(P-1)^2=-m$, giving $O_\gamma(\log K)$ indices up to $K$ by the unit orbits of $3+2\sqrt2$. For each fixed admissible $m$, all sufficiently large positive solutions with odd first coordinate do give the specified $P$, since $P-Z=O_m(1/k)$ and $m\ge7$. Both parities are preserved by the unit. To see the finite orbit assertion, multiply by an integral power of the unit until the positive element lies in $`[1,3+2\sqrt2)`$. Its conjugate is bounded by $m$ in absolute value, leaving only finitely many representatives.

Set $`\gamma_*=7\sqrt2-8`$. For fixed $`\gamma<5\sigma`$ the answer is eventually $C(k)$, with exactly the following exception. If $`\gamma\ge\gamma_*`$ and
```math
2k-1+Q\sqrt2=3(1+\sqrt2)(3+2\sqrt2)^j
\qquad(j\in\mathbb Z_{\ge0},\ Q\in\mathbb Z_{\gt 0}),
```
the answer is $C(k)+1$. In particular
```math
\boxed{\liminf_{k\to\infty} k^2(c_*(k)-\lambda_0/k)=7\sqrt2-8.}
```

**Proof.** Only the root candidate can have been reached. The choice $l=0$ for even $P$ can be replaced by $l=2$ at equal score and smaller cost. For any positive gain the feasibility test gives $P-Z=O_\gamma((l+1)/k)$, hence $m=O_\gamma(l+1)$. Since $m\ge7+2(l-1)^2$, both $m,l$ are bounded. Conversely, on the whole range $l\ge1$, $m\ge7+2(l-1)^2$ one has
```math
\Gamma(m,l)\ge m/5
```
by substituting the least $m$ in $\Gamma(m,l)-m/5$ and minimizing the resulting quadratic at integer $l=2$. This bounds the candidate pairs in the formula as well.

For each fixed pair,
```math
P-Z=\frac{m}{4hk}+\frac{m}{8hk^2}+O_m(k^{-3}).
```
Comparing the $k^{-1}$ coefficients in the feasibility test gives the condition $\gamma\ge\Gamma(m,l)$ away from equality. At equality the coefficient of $k^{-2}$ on its right side is
```math
\frac{3h\sigma\gamma}{8}+\frac{5h\sigma^3}{16}
+l(\gamma/2+\sigma^2)\gt \frac{m}{8h},
```
since $`l\gamma/2\ge m/10>m/(8h)`$. Thus all endpoints are included.

The lower bound for $\Gamma$ obtained at $m=7+2(l-1)^2$ has unique integer minimum at $l=2$, with next value $5\sigma$ at $l=1$. Thus for $`\gamma<5\sigma`$ the only possible pair is $l=2,m=9$, with lower endpoint $`\gamma_*`$. With $Q=P-1$, the equation $(2k-1)^2-2Q^2=-9$ forces divisibility of both entries by 3. The positive solutions of the reduced equation of norm $-1$ are $(1+\sqrt2)(3+2\sqrt2)^j$, by descending with $3-2\sqrt2$ to $1+\sqrt2$. Conversely these solutions have $Q$ odd, so $l=2$ gives exactly one point above $C(k)$ throughout the stated exceptional range.
