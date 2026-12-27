# When does a dimension constraint change the minimum sum?

**Restricting the dimension to at most six first changes the minimum sum at $M=21$.** At $M=22$ the two minima coincide again. We compare $g_n(M)$ and $g(M)$ at the same target. In fixed dimension we can also ask which adjacent targets have the same minimum sum, i.e. when $g_n(M)=g_n(M+1)$.

Let $x$ be a nonnegative vector of at most $n$ entries, padded with zeros if necessary. Write $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. For a positive integer target $M$, denote the minimum sum with $\Phi(x)\ge M$ by $g_n(M)$, or by $g(M)$ in unrestricted dimension. To find the minimum we may use the [merging lemma](../00-problem-and-methods.md). To list all optimizers we must also consider the vectors before merging. To count exact optimizers only, we must further check $\Phi(x)=M$. Ignore permutations and zero padding in all counts.

| Question | Results and scope |
|---|---|
| Which dimensions admit formulas for individual targets? | [Dimensions two to four](dimensions-2-to-4.md) admit formulas for all targets, and every target has an exact optimizer. |
| When do adjacent targets have equal minima? | [Dimension five has 45 adjacent equalities, and the first 36 minima are known in dimension six](dimensions-5-to-7.md). [Dimension seven has infinitely many adjacent equalities](adjacent-equalities-in-dimension-7.md), with unbounded numbers of exact optimizers at the smaller targets. |
| At an integer sum, can an integer vector maximize the sum of floored pairwise products? | [Maxima at integer sums](integral-sums-and-integer-optimizers.md) shows that through dimension eleven an integer vector always maximizes $\Phi$. In dimension twelve the integer sums for which only noninteger vectors maximize it have been determined. |

## The first target at which the minimum sum strictly increases

For any positive integer $n$ the least positive integer $M$ with $g_n(M)>g(M)$ is

```math
M=\binom{n+1}2.
```

Taking one 2 and $n-1$ ones gives $T=n+1$ and $\Phi=\binom{n+1}2-1$. Thus for $M<\binom{n+1}2$ we have $g(M)\le n+1$. Consider two cases.

- If $g(M)=n+1$, the vector above satisfies $\Phi\ge M$ with just $n$ entries.
- If $g(M)<n+1$, by the [merging lemma](../00-problem-and-methods.md) an unrestricted optimizer can be reduced to at most $n$ positive entries without decreasing $\Phi$.

In either case $g_n(M)=g(M)$. At $M=\binom{n+1}2$, the [equality conditions for triangular numbers](../01-bounds/bounds-in-unrestricted-dimension.md) show that the unique optimizer consists of $n+1$ ones, so $g_n(M)>g(M)$. In particular, for $n=1$ no positive integer target is feasible and we set $g_1(M)=+\infty$.

**Equality can recur after the first strict inequality.** For example, $g_6(21)=15/2>g(21)=7$, yet $g_6(22)=g(22)=13/\sqrt3$. Even at equal minima the numbers of exact optimizers may differ. For instance, target 30 has only one exact optimizer [in dimension six](dimensions-5-to-7.md) and two [in unrestricted dimension](../03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md). However, for fixed $n\ge2$ the [asymptotic estimate](../01-bounds/upper-bounds-and-equality.md) gives $g_n(M)/g(M)\to\sqrt{n/(n-1)}>1$, so the minima coincide at only finitely many targets.

## Infinitely many adjacent equalities in even dimension

Let $C_n=\binom n2$. For even $n=2m\ge4$ and a positive integer $a$,

```math
g_n(C_na-1)=g_n(C_na)=n\sqrt a .
```

By the [balanced cut bound](../01-bounds/upper-bounds-and-equality.md), $g_n(C_na-1)^2\ge4\lceil m^2a-m/(2m-1)\rceil=n^2a$. Conversely, the vector of $n$ copies of $\sqrt a$ has $T=n\sqrt a$ and $\Phi=C_na$.

Replace two entries by $(a-h)/\sqrt a,(a+h)/\sqrt a$ for an integer $1\le h\le\lfloor\sqrt a\rfloor$. Their total contribution with all other entries is unchanged. Their mutual product becomes $a-h^2/a$, whose floor has decreased by exactly 1. Thus target $C_na-1$ has at least $\lfloor\sqrt a\rfloor$ exact optimizers. The equal-coordinate vector also minimizes the sum, but its objective exceeds the target by 1.

## Consecutive attainable objective values at a fixed sum

Take $n-1$ copies of $\sqrt a$ and one $(a+s)/\sqrt a$, where $n\ge3$, $a$ is a positive integer and $s$ is an integer satisfying $|s|\le a-1$. This vector has $\Phi=M=C_na+(n-1)s$. Replace the numerators $a,a+s$ by $a+p,a-q$, with $p,q$ positive integers, $p-q=s$ and $q\le a$. The sum is unchanged and $\Phi$ becomes

```math
M-\left\lceil\frac{q(q+s)}a\right\rceil.
```

For each other coordinate, its two products with the modified entries may change but the two edge weights still have the same sum. Only the edge between the modified entries changes $\Phi$. To obtain $\Phi=M-1$, the smaller shift $h=\min(p,q)$ must satisfy $h(h+|s|)\le a$. This constructs $\lfloor(\sqrt{s^2+4a}-|s|)/2\rfloor$ distinct vectors.

As $q$ ranges from $\max(1,1-s)$ to $Q=\lfloor(a-s+1)/2\rfloor$, the deficit $M-\Phi$ starts at 1 and increases by at most 1 per step, because $(2q+s+1)/a\le1$ for $q<Q$. Thus every integer deficit from 1 to $\lceil Q(Q+s)/a\rceil$ is attainable. This construction establishes attainability at a given sum. Counting these vectors as exact optimizers also requires proving that this sum is minimal for the corresponding targets.

## A sufficient condition for strict increase at adjacent targets

Fix $n\ge2$ and set $c_n=2n/(n-1)$. If a vector has $\Phi=M$ and $T^2<c_n(M+1)$, its sum is strictly below the continuous lower bound for $g_n(M+1)$. Hence $g_n(M)<g_n(M+1)$ without first computing $g_n(M)$ exactly.

**Two families of examples.** Take $n-2$ entries equal to a positive integer $k$ and the other two equal to $k+\sigma$, where $\sigma=1$ or $-1$. Put $M=\Phi$. Then

```math
M=C_nk^2+2\sigma(n-1)k+1,\qquad T=nk+2\sigma.
```

Since $c_n(M+1)-T^2=4/(n-1)>0$, every such positive integer target meets the sufficient condition.

**Which integer vectors meet this condition?** For nonnegative integer entries, flooring incurs no loss. Expanding gives

```math
T^2-c_nM=\frac1{n-1}\sum_{i \lt j}(x_i-x_j)^2.
```

Thus the condition is equivalent to the sum of squared differences being less than $2n$. If the largest and smallest entries differ by at least 2, their mutual contribution and the contributions from each remaining entry to these two alone total at least $4+2(n-2)=2n$. Hence all entries must be $k$ or $k+1$. With exactly $r$ larger entries the condition becomes $r(n-r)<2n$. When it fails, the [four-point identity at integer sums](integral-sums-and-integer-optimizers.md) can give further information.

### Eventual strict increase by residue class

Set $d_n=\gcd(C_n,n-1)$ for $n\ge3$. For each fixed $n$ all sufficiently large $M\equiv0$ or $1\pmod{d_n}$ satisfy $g_n(M)<g_n(M+1)$. Such an $M$ is the right endpoint of a plateau, a maximal interval of constancy. The table lists only guaranteed residue classes. Take the greatest spacing between these residues in one period modulo $d_n$, including the spacing across the period boundary. This gives the last column, an upper bound on the number of targets in any plateau at sufficiently large targets.

| Dimension $n$ | Modulus $d_n$ | Proven right endpoint classes | Upper bound on the spacing of consecutive right endpoints |
|---|---:|---|---:|
| 5 | 2 | 0, 1 | 1 |
| 6 | 5 | 0, 1, 3 | 2 |
| 7 | 3 | 0, 1 | 2 |
| 8 | 7 | 0, 1, 3 | 4 |

The [last adjacent targets with equal minima in dimension five](dimensions-5-to-7.md) are 357 and 358. In dimension seven, $M=21m-1$ has residue 2 modulo 3 and [both adjacent targets have minimum sum 7√m](adjacent-equalities-in-dimension-7.md). Thus the upper bound of 2 on the plateau length is attained infinitely often in dimension seven.

**Origin of the residue classes.** Start with $n$ copies of $\sqrt a$ and replace $q$ of them by $(a+u_i)/\sqrt a$, where $1\le q\le n$, $a$ is a positive integer, the $u_i$ are integers and $a+u_i\ge0$. Set

```math
S=\sum_i u_i,\qquad y_i=u_i/\sqrt a,\qquad K=\sum_{i \lt j}\lfloor y_i y_j\rfloor .
```

Compute $K$ only among the changed coordinates. Put $M=\Phi$. Expanding pair by pair gives

```math
M=C_na+(n-1)S+K,\qquad
T^2-c_nM=S^2/a-c_nK.
```

Thus $M\equiv K\pmod{d_n}$. Suppose there is an open box in which every pairwise product of the entries of each point $y$ lies strictly between successive integers, $K$ is constant and $(\sum y_i)^2<c_n(K+1)$. Then all sufficiently large targets in this residue class meet the preceding strict increase condition.

Choose an interior point with coordinate sum $\sigma$. First solve the real equation $C_na+(n-1)\sigma\sqrt a=M-K$, then take the nearest positive integer $a$ satisfying $C_na\equiv M-K\pmod{n-1}$. These integers have fixed spacing $(n-1)/d_n$, so $S=(M-K-C_na)/(n-1)$ differs from $\sigma\sqrt a$ by a bounded amount. Multiply the first $q-1$ coordinates by $\sqrt a$ and round them to the nearest integers, then choose the last entry to bring the sum to $S$. After division by $\sqrt a$ all errors tend to zero, so the strict conditions persist and all constructed coordinates are positive.

One shift near zero gives $K=0$ and two shifts just above 1 give $K=1$. Taking $q$ shifts all just above 1 gives $K=\binom q2$. By the strict condition these choices are possible precisely when

```math
q^2 \lt c_n\left(\binom q2+1\right)\iff q(n-q)<2n .
```

This matches the squared-difference condition for integer vectors above. For $n\le7$ every $q$ works. For $n=8$ only $q=4$ is excluded. For $n\ge9$, the range $3\le q\le n-3$ gives $q(n-q)\ge3(n-3)\ge2n$. The remaining $q$ all work but yield only 0 and 1 modulo $d_n$. Thus only dimensions six and eight gain extra residue classes by this method, both giving residue 3 with $q=3$. In dimension seven $3\equiv0\pmod3$, so this does not cover residue 2.

The condition tests only whether these shifts can establish strict inequality. It does not give the least starting point in each residue class or exclude other constructions.

[Home](../README.md) · [Bounds in fixed dimension](../01-bounds/upper-bounds-and-equality.md) · [Attainment of the minimum sum under equality](../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md)
