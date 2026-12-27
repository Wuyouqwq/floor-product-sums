# Frequencies of minimum sums and counting errors

**For $1\le M\le10^{12}$, the function $g(M)$ takes 5,258,430 distinct values.** The leading asymptotic term is about 5,258,407.25, differing from the actual count by less than 23. How can this difference be bounded as the target cutoff $X$ increases?

The dimension is unrestricted. For a positive integer $M$, $g(M)$ is the minimum sum of a nonnegative vector $x$ subject to the constraint $\Phi(x)\ge M$ on the sum of floored pairwise products. For example, $g(5)=g(6)=4$. Each distinct minimum sum corresponds to a maximal interval of constancy of $g$, called a plateau. Counting plateaus counts the minimum sum 4 once. Counting targets counts 5 and 6 separately. The two errors have different orders.

- **Counting plateaus and other sparse events.** All seven counts in the [frequency table of minimum sums](../04-computations/plateau-and-mixed-radical-frequencies.md) have leading terms of order $\sqrt X$ and errors $O_\epsilon(X^\epsilon)$.
- **Counting qualifying targets.** If $g(M)$ must lie on a specified lattice and exceed the lower bound by more than a threshold, the leading term is $X$ times the corresponding limiting proportion, with error $O_\epsilon(X^{1/2+\epsilon})$ uniform in the threshold.

For instance, write $Z,R,M_{\mathrm{mix}}$ for the respective coefficients in the frequency table of zero-offset values on the six lattices, positive-offset values with a single radical and values with mixed radicals. For any $\epsilon>0$,

```math
\#\{g(M):1\le M\le X\}=(Z+R+M_{\mathrm{mix}})\sqrt X+O_\epsilon(X^\epsilon).
```

The coefficients must be used in exact form, since rounding errors are amplified by $\sqrt X$. We do not give the implicit constants. The difference of less than 23 above applies only to $X=10^{12}$ and cannot serve as a general bound.

## 1. Error bounds for the two counts

Use the notation of [The error distribution of the minimum sum](error-distribution.md). Write $F(t)$ for the maximum at a given sum. Relaxing the sum constraint to $T(x)\le t$ leaves the maximum of $\Phi(x)$ unchanged. Write $F(t^-)$ for the maximum when $T(x)<t$. For an integer $k\ge2$, $D(k)+1=\binom k2-F(k^-)$ is the number of targets on the plateau $g(M)=k$. For $M\ge1$ set $W_M=g(M)-(1+\sqrt{1+8M})/2$. Define

```math
S=\{1,2,3,5,6,7\},\quad a_d=\frac{\sqrt d-1}2,\quad
c=\sqrt2-\frac12,\quad q_d(x)=[1-\sqrt d(x-a_d)]_0^1 .
```
Square brackets indicate truncation to $[0,1]$. Define
```math
R(x)=\prod_{d\in S\setminus\{1\}} q_d(x),\qquad
J_d(x)=\sqrt d\int_{\max(x,a_d)}^c\prod_{e\ne d}q_e(v)\,dv .
```
Take the integral to be zero if its lower limit exceeds its upper limit. The tail probability $R(x)$ here is distinct from the constant $R$ in the frequency table.

In the following two sets of estimates $K,X$ tend to infinity, $d\in S$, and the implicit constants are independent of the real threshold $x$. Formula (1) counts by integer values $k$ of the minimum sum, while (2) counts by positive integer targets $M$. The condition $g(M)\sqrt d\in\mathbb Z$ means the minimum sum belongs to the lattice $`\{p/\sqrt d:p=1,2,\ldots\}`$.

```math
\boxed{\#\{2\le k\le K:D(k)/k>x\}=K R(x)+O_\epsilon(K^\epsilon),} \tag{1}
```
```math
\boxed{\begin{aligned}
\#\{M\le X:g(M)\sqrt d\in\mathbb Z,\ W_M>x\}
&=XJ_d(x)+O_\epsilon(X^{1/2+\epsilon}),\\[0pt]
\#\{M\le X: W_M>x\}
&=Xq_1(x)R(x)+O_\epsilon(X^{1/2+\epsilon}).
\end{aligned}} \tag{2}
```

We can now estimate how many targets have $W_M$ near its supremum. Fix any $0<\lambda<1/2$. Among $1\le M\le X$, the number satisfying $W_M>c-X^{-\lambda}$ is
```math
(C_W+o(1))X^{1-\lambda},\qquad C_W\approx 0.000841048247 .
```
Among these targets the proportion for which $g(M)$ is of the form $p/\sqrt2$ tends to 1. Take $\epsilon<1/2-\lambda$ in (2) and use $q_2(c-u)=\sqrt2 u$ together with the fact that the other five lattice integrals are all $O(u^2)$. When counting by integer minimum sums $k$, formula (1) allows an interval of width $K^{-\lambda}$ near the supremum for any $0<\lambda<1$.

## 2. A box counting lemma

Let $\alpha=(\alpha_1,\ldots,\alpha_s)$ have real algebraic entries, with $1,\alpha_1,\ldots,\alpha_s$ linearly independent over the rationals. For any $N$ consecutive integers $n$, any translation $v$ and any axis-parallel box $B\subset[0,1)^s$, we have
```math
\#\{n:\{n\alpha+v\}\in B\}=N\,\operatorname{vol}(B)+O_{\alpha,\epsilon}(N^\epsilon). \tag{3}
```
Braces denote coordinatewise fractional parts. The constant is independent of the position and widths of the box, the inclusion or exclusion of its endpoints and the starting integer.

**Step 1. Distance of an integer linear combination to the nearest integer.** Write $`\|x\|`$ for the distance to the nearest integer and $H=\max(2,\max |h_j|)$. For each $\eta>0$ all nonzero integer vectors $h$ satisfy
```math
\|h\cdot\alpha\|\prod_j\max(1,|h_j|)\gg_{\alpha,\eta} H^{-\eta}. \tag{4}
```
Apply [Schmidt's subspace theorem, Theorem 7.1 in Evertse's notes](https://pub.math.leidenuniv.nl/~evertsejh/dio12-7.pdf#page=2). Let $m$ be the nearest integer and $L(m,h)=m-h\cdot\alpha$. Treat each support separately. In the corresponding rational coordinate space use $L$ and the nonzero coordinates $h_j$ as linear forms. When their product in absolute value is below $H^{-\eta}$, all but finitely many points lie in finitely many proper rational subspaces. Indeed, the height is comparable to $H$, so we can first replace the exponent by $\eta/2$.

On each nonzero subspace $L$ remains nonzero as a form, and its restriction together with those of the $h_j$ still spans the dual space. Keep $L$ and complete it to a basis using some of the $h_j$. Every discarded factor has magnitude at least 1, preserving the small-product condition. Choose a rational basis and clear denominators to express the integer points of the subspace in integer coordinates of comparable height, then apply the subspace theorem again. Descend to lines, on which $L$ grows linearly along integer multiples, leaving only finitely many exceptions. Since $L$ is nonzero at every nonzero rational point, these exceptions can be absorbed into the implicit constant.

**Step 2. Group frequencies by individual coordinate magnitudes.** Classify each $h_j$ as zero or in $H_j\le |h_j|<2H_j$, with $H_j$ a power of 2. Fix a nonzero block and let $P$ be the product of the $H_j$ for its nonzero coordinates, with $B_0$ their maximum. Applying (4) to frequency differences shows that the values of $h\cdot\alpha$ in this block modulo 1 are separated from one another and from zero by at least a constant times $B_0^{-\eta}/P$. Summing harmonically in order of distance gives
```math
\sum_{\text{this block}}\|h\cdot\alpha\|^{-1}
\ll_{\alpha,\eta} P B_0^\eta \log(2B_0).
```

Enlarge or shrink each coordinate interval of the box by $1/N$ at each end, taking the whole circle or the empty set if necessary. Convolve coordinatewise with a smooth probability density supported on $[-1/N,1/N]$, obtained by rescaling a fixed function. The two functions bound the original indicator from above and below with integral error $O_s(1/N)$. Integrating over the intervals and integrating by parts twice bounds every Fourier coefficient in the block in absolute value by
```math
O_s\big(P^{-1}(1+B_0/N)^{-2}\big).
```
For each frequency the finite geometric sum has magnitude at most $`\|h\cdot\alpha\|^{-1}`$. Multiplying the last two estimates cancels $P$ exactly. The number of blocks with a fixed $B_0$ is at most $O_s((1+\log B_0)^s)$. Sum over dyadic levels of $B_0$ and take $0<\eta<\min(1,\epsilon)$. All nonzero frequencies together contribute $O_{\alpha,\epsilon}(N^\epsilon)$. The zero frequency gives the main term of (3).

## 3. From distinct minimum sums to targets

**Distinct values.** Use the [row-by-row comparison in the frequency table](../04-computations/plateau-and-mixed-radical-frequencies.md). Fix $d$, a residue $j$ and an offset $\delta$, and set $p=dn+j$ and $T=(p+\delta)/\sqrt d$. Apart from $O(\log X)$ boundary points, the row gives the minimum sum precisely when the following holds for every $e\ne d$.

```math
\{T\sqrt e\}>\sqrt e\left(\frac{\sqrt d}2+\frac{\delta}{\sqrt d}\right)-\frac e2.
```

The five conditions define a box. As $n$ increases by 1, the step is $`(\sqrt{de})_{e\in S,\ e\ne d}`$. Any rational relation with 1, multiplied by $`\sqrt d`$, would give a rational relation among six distinct squarefree radicals, so (3) applies. Each row has only $`O(\sqrt X)`$ candidates. Summing over finitely many rows absorbs even the boundary error into $`O_\epsilon(X^\epsilon)`$. The seven counts are fixed weighted sums over the rows, with weights given in the frequency table.

**Counting plateaus with integer minimum sum.** By (3) in the error distribution article,
```math
D(k)=k V_k+O(1),\qquad
V_k=\min_{d\ne1}\big(a_d+\{k\sqrt d\}/\sqrt d\big).
```
The condition $V_k>x$ defines a box. On returning to $D(k)/k$, for $N\le k<2N$ only a boundary strip of width $O(1/N)$ in each coordinate needs separate treatment. Since $`\|m\sqrt d\|\gg1/m`$, each strip contains only $O(1)$ points, totaling $O(\log K)$. This proves (1).

**Targets per minimum sum.** Fix $d$ and for $p=1,2,\ldots$ consider the candidate $T=p/\sqrt d$. Let
```math
V_{d,p}=\min\left(a_d+1/\sqrt d,\ \min_{e\ne d}
       (a_e+\{T\sqrt e\}/\sqrt e)\right).
```
By the [unified formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md), for any sum bound the maximum $\Phi$ from the six elementary families differs from the true maximum by at most 3. In row $e$, for a sum strictly below $T$, the largest numerator is $p_e=\lceil T\sqrt e\rceil-1$. If $e=d$, this equals $p-1$. The other rows have $p_e=\lfloor T\sqrt e\rfloor$. Substituting $p_e$ into the sum of floored pairwise products of family $e$, namely $H_e(p_e)=p_e^2/(2e)-p_e/2+O(1)$, and maximizing gives
```math
F(T^-)=(T^2-T)/2-TV_{d,p}+O(1).
```
Relaxing the strict inequality to allow sums up to $T$ changes the largest numerator only in row $d$. Hence
```math
F(T)=(T^2-T)/2-T\min(a_d,V_{d,p})+O(1).
```
The targets with $g(M)=T$ are exactly the integers in $F(T^-)<M\le F(T)$, possibly none. For $0\le x\le c$ impose the additional condition $M<(T-x)(T-x-1)/2$. The number satisfying both conditions is
```math
T(V_{d,p}-\max(x,a_d))_++O(1).
```
Here $`y_+=\max(0,y)`$. For $x$ outside the range first truncate to $[0,c]$. At the left end, when $x<0$, add back the $O(\sqrt X)$ targets attaining the lower bound.

For each $d$ we have $V_{d,p}\le c\le a_d+1/\sqrt d$. The left inequality comes from the candidate for $e=2$ or its preceding lattice point. We can therefore express the positive part as the integral from $\max(x,a_d)$ to $c$ of the indicator $\mathbf1_{V_{d,p}>v}$, taking zero if the lower limit exceeds the upper.

As $p$ increases, the step is $(\sqrt{e/d})_{e\ne d}$, which meets the hypotheses of (3). This gives the following count uniformly in the threshold $v<c$.

```math
\sum_{p\le P}\mathbf1_{V_{d,p}>v}
=P\prod_{e\ne d}q_e(v)+O_\epsilon(P^\epsilon).
```

Weight by $p/\sqrt d$ and use partial summation to obtain error $O_\epsilon(P^{1+\epsilon})$. Taking $T\le\sqrt{2X}$, that is $P=\lfloor\sqrt{2dX}\rfloor$, affects at most a constant number of candidates relative to the exact cutoff, each accounting for $O(\sqrt X)$ targets, since $g(X)=\sqrt{2X}+O(1)$. The weights sum to $`\sqrt d\, X+O(\sqrt X)`$. Integrating in $v$ gives the first estimate in (2), with error expressible as $O_\epsilon(X^{1/2+\epsilon})$.

The six lattices are disjoint, and only $O(\sqrt X)$ targets have $g(M)$ outside them by [formula (4) for the error distribution](error-distribution.md). Summing the six terms and using $\sum_{d\in S}J_d(x)=q_1(x)R(x)$ gives the second estimate.

[Error distribution of the minimum sum](error-distribution.md) · [Proportions of two types of exact optimizers on integer plateaus](../04-computations/proportions-on-integer-plateaus.md)
