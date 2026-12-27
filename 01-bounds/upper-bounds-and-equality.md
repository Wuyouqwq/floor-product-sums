# Upper bounds and equality for sums of floored pairwise products in fixed dimension

Fix a dimension $n\ge2$ and a sum $t\ge0$. Consider nonnegative vectors $x$ with at most $n$ entries and $T(x)=\sum_i x_i=t$. We seek the maximum $F_n(t)$ of the sum of floored pairwise products $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. Pad shorter vectors with zeros to length $n$ and abbreviate $T=T(x)$ and $\Phi=\Phi(x)$.

**The continuous upper bound is $F_n(t)\le(n-1)t^2/(2n)$.** Equality holds precisely when every entry equals $t/n$ and $(t/n)^2$ is an integer. Relaxing the constraint to $T(x)\le t$ still gives maximum $F_n(t)$, since one can add $t-T(x)$ to any entry without decreasing $\Phi$. The relaxation can admit additional maximizers, so any enumeration must still check the sum.

For example, with $n=6$, if $\Phi\ge36$ then the continuous lower bound gives $T^2\ge86.4$. Integrality of the sum of floored products across a cut improves this to $T^2\ge88$, and the equality conditions rule out equality. The [full proof for target 36 in dimension six](../02-fixed-dimension/dimensions-5-to-7.md) gives the minimum sum $19/2$, whose square is $90.25$.

For a positive integer target $M$ denote the minimum sum subject to $\Phi\ge M$ by $g_n(M)$. Since $F_n(t)\ge M\iff g_n(M)\le t$, upper bounds on $F_n$ give lower bounds on $g_n$. Write

```math
C_n=\binom n2,\qquad c_n=\frac{2n}{n-1}.
```

We compare **squares of minimum sums** below. Combining with the [unrestricted lower bound](bounds-in-unrestricted-dimension.md) $L(M)$ gives $`g_n(M)\ge\max\{L(M),\sqrt{c_nM}\}`$.

## The continuous upper bound and equal-coordinate construction

```math
c_n M\le g_n(M)^2\le n^2\left\lceil M/C_n\right\rceil .
```

The lower bound follows from

```math
\Phi(x)\le\sum_{i \lt j}x_ix_j=\frac12\left(T^2-\sum_i x_i^2\right)
\le\frac{n-1}{2n}T^2.
```

Taking every entry equal to $\sqrt{\lceil M/C_n\rceil}$ gives the upper bound. The square of the minimum sum differs from the continuous lower bound by less than $n^2$. Divide this difference by the sum of the two square roots to obtain, in fixed dimension,

```math
g_n(M)=\sqrt{c_n M}+O_n(M^{-1/2}).
```

**Equality.** If $M=C_na$ with $a$ a positive integer, the bounds coincide. Conversely, equality in the continuous lower bound requires equal entries and integral pairwise products, so $M$ must be a multiple of $C_n$. The unique optimizer then consists of $n$ copies of $\sqrt a$, and $g_n(M+1)>g_n(M)$.

**Fixed versus unrestricted dimension.** Since $g(M)=\sqrt{2M}+O(1)$, for fixed $n$ we have

```math
\lim_{M\to\infty}\frac{g_n(M)}{g(M)}=\sqrt{\frac n{n-1}}>1.
```

Thus for all sufficiently large $M$ we have $g_n(M)>g(M)$. The [first strict inequality](../02-fixed-dimension/when-dimension-matters.md) occurs at $M=\binom{n+1}2$. Equality may still occur at finitely many later targets.

## A lower bound from balanced cuts in even dimension

Let $n=2m$. Partition the indices into two sets with coordinate sums $A,B$. The total weight across the cut is at most $AB\le T^2/4$, counting $\lfloor x_ix_j\rfloor$ once for each pair of indices on opposite sides. For a uniformly random partition with $m$ indices on each side, a given pair is separated with probability $m/(2m-1)$. Thus some partition has weight across the cut at least the average. Integrality of the weights gives

```math
\boxed{g_{2m}(M)^2\ge4\left\lceil\frac{mM}{2m-1}\right\rceil.}
```

Substituting $m=3,M=36$ gives $4\lceil108/5\rceil=88$ on the right. Another application concerns [equal minima at adjacent targets in even dimension](../02-fixed-dimension/when-dimension-matters.md). In the [proof for target 31](../03-unrestricted-dimension/01-minimum-sum/targets-31-to-36.md), if the weight across the cut equals $T^2/4$, then every product across the cut must be integral.

**Why is $g_6(36)^2>88$ in dimension six?** Suppose $T^2=88$ and $\Phi\ge36$. If one entry is zero, the remaining five satisfy $\Phi\le(2/5)\cdot88<36$, so all six are positive. Choose a balanced cut of weight at least 22. Then $22\le AB\le T^2/4=22$ and all nine products across the cut are positive integers.

These nine numbers form a rank-one matrix. Divide the first row by the greatest common divisor of its three entries to get a primitive positive integer row $b$. Every row is a positive integer multiple of $b$ because the reduced denominator of the multiplier must divide every entry of $b$. Writing the multipliers as $a_i$ gives $22=(\sum a_i)(\sum b_j)$. Both factors are integers at least 3, contradicting the factorization of 22. Thus $g_6(36)^2>88$. See [The three exact optimizers for target 36 in dimension six](../02-fixed-dimension/dimensions-5-to-7.md).

## Coordinate deviations and losses from flooring near the continuous lower bound

Let $\mu=T/n$. Measure the deviations from the mean by $V=\sum_i(x_i-\mu)^2$ and the loss from flooring by $`E=\sum_{i<j}\{x_ix_j\}`$. Braces denote fractional parts. Since $\sum x_i^2=T^2/n+V$,

```math
\Phi(x)+E+\frac12 V=\frac{T^2}{c_n}.
```

Consequently, if $\Phi(x)\ge M$ and $T^2\le c_nM+\delta$ with $0\le\delta<c_n$, setting $\epsilon=\delta/c_n$ gives

```math
\Phi(x)=M,\qquad E+\frac12 V\le \epsilon<1.
```

In particular the sum of floored pairwise products then equals the target. Further, write $z_i=x_i-\mu$. From $\sum_i z_i=0$ and Cauchy–Schwarz we have $|z_i+z_j|^2\le 2(n-2)V/n$, and also $|z_i z_j|\le V/2$. Thus

```math
|x_ix_j-\mu^2|\le \mu\sqrt{2(n-2)V/n}+V/2.
```

Write $w_{ij}=\lfloor x_ix_j\rfloor$ as well. If all $w_{ij}\le B$, then for four distinct indices we have

```math
|w_{ij}w_{kl}-w_{ik}w_{jl}|\le BE+E^2/4\le B\epsilon+\epsilon^2/4 .
```

Expand $(x_ix_j)(x_kx_l)=(x_ix_k)(x_jx_l)$. The linear error is at most $BE$ and the difference between the two products of fractional parts is at most $E^2/4$. If the right side is less than 1, the integer on the left must vanish. The [six-dimensional proof for targets 34 and 35](../02-fixed-dimension/dimensions-5-to-7.md) uses a similar estimate only for products across a cut. When the sum is an integer, [comparing the weights of pairings on four vertices](../02-fixed-dimension/integral-sums-and-integer-optimizers.md) also gives divisibility conditions.

## Gap between the squared minimum sum and its lower bound in dimension four

For every positive integer $M$,

```math
0\le g_4(M)^2-8M/3\le41/12.
```

Equality in the upper bound occurs only at $M=10$. The [six formulas in dimension four](../02-fixed-dimension/dimensions-2-to-4.md) give $g_4(10)=19/(2\sqrt3)$, so substitution yields $361/12-80/3=41/12$. The following argument uses only those six formulas and applies to every positive integer $M$.

### Proof of the upper bound by residue class

Write $M=6q+r$ and $\ell=\lfloor\sqrt q\rfloor$ and denote the gap by $E_4$. Substitution into the six formulas gives, for $r=0,2,3,5$, the respective values $0,8/3,1/(q+1),8/3$.

- For $r=1$ and $q\le\ell(\ell+1)$ we have $E_4=4(\ell+1)^2/(q+\ell+1)-8/3\le8/3$, using $q\ge\ell^2$.
- For $r=1$ and $q=\ell(\ell+1)+j$ with $1\le j\le\ell$, we have $E_4=8(\sqrt{q^2+j}-q)+4/3\le8/3$ because $j\le q/3$.
- For $r=4$ and $q\ge\ell(\ell+1)$, set $k=\ell+1$ to get $E_4=(2k+1)^2/(q+k+1)-8/3\le8/3$. Substituting the least $q$ in this branch reduces the required inequality to $4\ell^2-4\ell+5\ge0$.

In the last branch $r=4$ and $q<\ell(\ell+1)$, set $k=\ell$ and $Q=q+1=k^2+s$ with $1\le s\le k$. Putting the terms over a common denominator gives

```math
\begin{aligned}
12Q^2(Q+k)(41/12-E_4)
={}&k^4(25k^2+25k-12)+k^3(27k+2)s\\[0pt]
&-(21k^2+23k)s^2-23s^3 .
\end{aligned}
```

For $k=s=1$ the right side vanishes. For $k\ge2$ drop the positive linear term and use $s\le k$ to bound the right side below by $k^3(25k^3+25k^2-33k-46)>0$. Hence equality occurs only for $q=1,r=4$.

[Home](../README.md) · [Formulas in dimensions two to four](../02-fixed-dimension/dimensions-2-to-4.md) · [Results in dimensions five to seven](../02-fixed-dimension/dimensions-5-to-7.md) · [Bounds in unrestricted dimension](bounds-in-unrestricted-dimension.md)
