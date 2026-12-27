# How many exact optimizers are there for a given target $M$?

**$`g(623\,286)=g(623\,063)=1117`$, yet the respective numbers of exact optimizers are 1 and 1,023,968.** There is no uniform upper bound on the count in general. If $g(M)<g(M+1)$, however, there are at most six exact optimizers for $M$.

Let $x$ be a vector of finitely many nonnegative real numbers, with $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. Given a positive integer target $M$, first find the [minimum sum](../01-minimum-sum/minimum-sum-formula.md) $g(M)$ subject to $\Phi(x)\ge M$. An **exact optimizer** is a vector satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Up to permutation and insertion or deletion of zeros, their number is
```math
N(M)=\#\left\{(x_1,\ldots,x_n):
\begin{array}{l}
n\ge2,\quad x_1\ge\cdots\ge x_n>0,\\[0pt]
\sum_i x_i=g(M),\quad \sum_{i \lt j}\lfloor x_ix_j\rfloor=M
\end{array}\right\}.
```
A **plateau** is a maximal interval of consecutive integers on which $g$ is constant. Its right endpoint satisfies $g(M)<g(M+1)$. If the minimum sum allows only $\Phi(x)>M$, as for [M = 58,324](../01-minimum-sum/when-exact-optimizers-do-not-exist.md), then $N(M)=0$.

We first use 17 and 18 to distinguish two counting conventions, then prove the bound of six at right endpoints. Finally we extend the example of four solutions at $M=490$ to the count of over a million in the opening example.

| Given | What can we determine? |
|---|---|
| A target $M$ | The [exact counting formula](from-the-minimum-sum-to-the-count.md) gives, for instance, [105 solutions at M = 1003](../04-structure/simultaneous-constraints.md). Filtering by largest coordinate, number of distinct positive values and number of exceptional entries can narrow the list to four. |
| Two targets on the same plateau | [Decreasing M by 1](largest-one-step-drop.md) can lower the count by at most 908. A decrease of at least 4 always raises the count. |
| A prescribed count $r$ | [13](../../reader.html#inverse/13) occurs only for $M=241$, [54](why-54-never-occurs.md) never occurs and [97](two-targets-with-97-exact-optimizers.md) occurs exactly twice. |
| A search limit $X$ | The [logarithmic estimate for the maximum count](../03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md) and the [frequency of records](../03-growth-and-records/frequency-of-records.md) describe how fast records grow and how often they are broken. |

## The two counts at $M=17$ and $M=18$

The four exact optimizers at $M=17$ have common denominator $\sqrt{12}$ and numerator lists

```math
(8,6,6,4),\ (8,6,6,2,2),\ (9,4,4,4,3),\ (6,4,4,4,3,3).
```

The four exact optimizers at $M=18$ have common denominator $\sqrt3$ and numerator lists

```math
(3,3,3,3),\ (3,3,3,2,1),\ (3,3,3,1,1,1),\ (3,3,2,2,2).
```

All eight vectors have sum $4\sqrt3$. In the last vector for $M=18$, three numerators equal to 2 replace two equal to 3. The original internal pair contributed 3, and the three new internal pairs each contribute 1. The total contribution from pairs with the other 3s is unchanged.

Thus $N(17)=N(18)=4$. If we require only $\Phi\ge M$, there are eight optimizers at $M=17$ and still just four at $M=18$. In general, on a plateau $[a,b]$, for $a\le M\le b$ the number of optimizers subject to $\Phi\ge M$ is $\sum_{s=M}^b N(s)$. Each vector is counted exactly once according to its actual value of $\Phi$. At the right endpoint the two counts coincide.

[Why these eight exhaust all possibilities](../01-minimum-sum/targets-1-to-30.md) · [Checking each pair](../../reader.html#score/17) · [Patterns in the counts](../../reader.html#compare)

## When does a right endpoint have at least three optimizers?

**This section concerns only right endpoints of plateaus.** Write $T=g(M)<g(M+1)$ and let $p$ be a positive integer. Determine the minimum sum first, then read off the count from the table. A feasible vector of sum $T$ alone does not establish minimality.

| Count | Necessary and sufficient condition |
|---:|---|
| 6 | $T=p/\sqrt d$ with $d=5,6,7$ and $p\equiv\pm1\pmod d$ |
| 5 | $T=p/\sqrt5$ and $p\equiv\pm2\pmod5$ |
| 4 | $T=p/\sqrt3,\ 3\mid p$, or $T=p/\sqrt7,\ p\equiv\pm2\pmod7$, or $T=(p+1/2)/\sqrt5,\ 5\mid p$ |
| 3 | $T=p/\sqrt6$ and $p\equiv\pm2\pmod6$ |

All other right endpoints have only one or two optimizers.

Combining the table with the [classification of other optimizers on a plateau](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) gives a necessary condition valid for every positive integer target.

```math
\boxed{N(M)\ge3\ \Longrightarrow\ g(M)^2\in\mathbb Q.}
```

In fact, on any plateau whose minimum sum requires mixed radicals, the right endpoint has a unique optimizer. For every earlier target $M$ on that plateau, $N(M)=0$.

### First occurrences

Checking through $M=785$ with the [table for M ≤ 381](../../04-computations/exact-results-through-381.md) and the [query program](../../lab/math_ai/theory/prices.py) gives the following order.

| Count | First right endpoint $M$ | Minimum sum |
|---:|---:|---:|
| 1 | 1 | $2$ |
| 2 | 2 | $2\sqrt2$ |
| 3 | **785** | $100/\sqrt6$ |
| 4 | 18 | $4\sqrt3$ |
| 5 | 308 | $58/\sqrt5$ |
| 6 | 216 | $49/\sqrt5$ |

**Among right endpoints, the first target with three optimizers exceeds the first with six by 569.**

The three exact optimizers for $M=785$ are given below. Superscripts denote multiplicities.

```math
\frac{(6^{15},3,3,4)}{\sqrt6},\qquad
\frac{(6^{15},2,2,3,3)}{\sqrt6},\qquad
\frac{(6^{14},2,3,3,4,4)}{\sqrt6}.
```

The numerator sum is 100 in each vector. A reference vector with sixteen 6s and one 4 as numerators gives $6\binom{16}2+16\cdot4=784$. In each of the three vectors $\Phi$ exceeds this value by 1. The minimum sum for the next target is

```math
g(786)=22\sqrt2+\frac{22}{\sqrt5}>\frac{100}{\sqrt6}.
```

This proves that 785 is indeed a right endpoint. The [proof for small targets over all real vectors](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) covers $M\le380$. Combining the two tables in [All optimizers at right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) for the remaining cases gives the necessary and sufficient conditions above.

## The four exact optimizers for $M=490$

With 32 ones we have $\Phi=\binom{32}2=496$. To obtain $\Phi=490$ we need to lower the objective by 6.

Merging two ones into a 2 removes the contribution of 1 from their internal pair and preserves the total contribution from pairs with other entries. Similarly, forming a 3 lowers $\Phi$ by 3 and forming a 4 lowers $\Phi$ by 6. There are four partitions of 6 into parts from $1,3,6,\ldots$.

| Partition of 6 into triangular numbers | Nonunit entries, with ones added to reach sum 32 | Number of ones |
|---|---|---:|
| $6$ | One 4 | 28 |
| $3+3$ | Two 3s | 26 |
| $3+1+1+1$ | One 3 and three 2s | 23 |
| $1+1+1+1+1+1$ | Six 2s | 20 |

All four solutions are easy to check. For completeness we must also exclude feasible vectors of sum less than 32 and other solutions of sum 32 with nonintegral coordinates. The next theorem settles both questions.

## From four optimizers to partitions into triangular numbers

Following [Minimum sums near triangular numbers](../01-minimum-sum/near-triangular-numbers.md), let $d$ denote the difference between the triangular number and the target. For positive integers $k,d$ satisfying $k\ge5d+2$, set

```math
M=\binom k2-d .
```

Then **$g(M)=k$, and every vector satisfying $T(x)=k$ and $\Phi(x)\ge M$ is integral**. The number of exact optimizers is therefore

```math
\boxed{N(M)=P_\triangle(d)
=\#\left\{(m_2,m_3,\ldots):\sum_{j\ge2}\binom j2m_j=d,\quad m_j\in\mathbb Z_{\ge0}\right\}.}
```

Here $m_j$ is the multiplicity of $j$ in the optimizer. Fill the remaining sum with ones. The condition $k\ge5d+2$ is sufficient. Extending the range to $k\ge4d$ requires an additional comparison with a candidate whose main coordinate value is $\sqrt2$. For $d=0$ the only solution consists of $k$ ones. In [Finding targets by count](why-54-never-occurs.md) the same partition number is abbreviated to $P(h)$, with $h$ playing the role of $d$ here.

| Deficit $d$ from the triangular number | Take $k=5d+2$ | Target $M$ | $N(M)$ |
|---:|---:|---:|---:|
| 3 | 17 | 133 | 2 |
| 6 | 32 | 490 | 4 |
| 9 | 47 | 1,072 | 6 |
| 12 | 62 | 1,879 | 10 |
| 20 | 102 | 5,131 | 25 |
| 50 | 252 | 31,576 | 417 |
| 100 | 502 | 125,651 | 8,676 |
| 223 | 1,117 | 623,063 | 1,023,968 |
| 1,000 | 5,002 | 12,506,501 | 1,523,408,465,249 |

**For fixed $d$ the same count recurs infinitely often.** Increasing $k$ by 1 raises the target by $k$. Appending a single 1 to every original exact optimizer gives precisely all exact optimizers for the new problem, with the count unchanged.

**For fixed $k$ the count is nondecreasing in $d$.** For instance, when $k=1117$, all 224 consecutive targets from 623,286 down to 623,063 have minimum sum 1,117. There is just one exact optimizer at the start and over a million by $d=223$. Since any partition can be extended by a part of size 1, $P_\triangle(d)$ is nondecreasing. Even the partitions of $d$ using only 1 and 3 number $\lfloor d/3\rfloor+1$, which already proves unboundedness.

**Reproducing the large counts.** Initialize an array of counters indexed from 0 to $d$ to zero, except for a 1 at index 0. Process the positive triangular numbers $b$ up to $d$ in increasing order. For $s=b,\ldots,d$ add the counter at $s-b$ to the one at $s$. Using increasing indices allows repeated parts, and each partition enters the count only when its largest part is processed. Read the final counter at $d$.

## Why every optimizer in this range is integral

This proof is independent of the general classification of minimum sums over real vectors. A vector of $k$ ones is feasible, so $g(M)\le k$. We first prove integrality for an optimizer that admits no further merges, then rule out additional solutions before merging.

**Step 1. Bound the losses from rounding down.** Take an optimizer satisfying $\Phi\ge M$. Delete zeros and [merge pairs with product less than 1](../../00-problem-and-methods.md) until all pairwise products are at least 1. The vector remains optimal. Write its sum as $T\le k$, put $\delta=k-T$ and let

```math
 S=\sum_i x_i(x_i-1),\qquad
 F=\sum_{i \lt j}\{x_i x_j\},\qquad
 u=\#\{i:x_i=1\}.
```

Braces denote fractional parts. Expanding $2\Phi=T^2-\sum x_i^2-2F$ and applying $\Phi\ge M$ gives

```math
2d\ge \delta(k+T-1)+S+2F. \tag{1}
```

**Step 2. Prove that a 1 must occur.** Put $c=\sqrt2-1$. Replace each coordinate by $x_i e^{t v_i}$ for sufficiently small positive $t$. Choose the rates as follows.

```math
v_i=\begin{cases}
x_i-\sqrt2 & x_i>1,\\[0pt]
0 & x_i=1,\\[0pt]
\sqrt2-1/x_i & 0 \lt x_i<1.
\end{cases}
```

For any pair with integral product, $v_i+v_j\ge0$. If both entries exceed 1, their integral product is at least 2, so their sum is at least $2\sqrt2$. If one equals 1, the other is a positive integer. If one is $z<1$, the other satisfies $y\ge1/z$ and their rates sum to $y-1/z\ge0$. The other products are nonintegral, so for sufficiently small $t$ the objective $\Phi$ cannot decrease. Optimality requires the first derivative of the sum to satisfy $\sum x_i v_i\ge0$.

If no entry is below 1, the derivative is $S-c(T-u)$. At most one entry can be $z<1$, and its correction to the derivative is $2\sqrt2z-z^2-1\le2c$. Thus

```math
S\ge c(T-u)-2c.
```

If $u=0$, substitution into (1) yields $2d\ge c(k-2)+\delta(k+T-1-c)\ge c(k-2)$, contradicting $k\ge5d+2$ and $5c>2$. Hence $u>0$, every entry is at least 1, the correction vanishes and $S\ge c(T-u)$.

**Step 3. Each 1 repeats the fractional loss from every nonintegral entry.** Put $`R=\sum_i\{x_i\}`$. Then $F\ge uR$. Applying (1) and $2d<c(k-2)$ gives

```math
(k+T-1-c)\delta+2uR \lt c(u-2).
```

Both coefficients on the left are at least $u$, so $0\le\delta+R<c<1$. But $\delta+R=k-\sum_i\lfloor x_i\rfloor$ is an integer and must vanish. This proves both $T=k$ and the integrality of every entry.

**Step 4. Exclude other solutions before merging.** For a positive integer vector of sum $k$,

```math
\binom k2-\Phi=\sum_i\binom{x_i}2\le d .
```

Every integer $j\ge2$ satisfies $j\le2\binom j2$, so the number of ones satisfies $u\ge k-2d$. Suppose the last merge replaced $a,b$ by an integer $a+b$, with $a,b>0$ and $ab<1$. Then $a,b$ are both nonintegral. The merge adds 1 to the contribution from pairs with each remaining 1, a total increase of at least $u-1>d$. Since after merging $\Phi$ is at most $\binom k2$, before merging we must have had $\Phi<M$.

Finally, in a partition $d=\sum_{j\ge2}\binom j2m_j$ the required integers have total $\sum j m_j\le2d\le k$, so ones always suffice to complete the sum. This gives a bijection between the partitions and the exact optimizers.

## How fast does the count grow?

In the range above, $\log N(M)=\Theta(d^{1/3})$. For the lower bound choose any subset of $3,\ldots,r$, use each selected $j$ once and make up the remaining deficit with 2s. Whenever $\binom{r+1}3\le d$, this gives at least $2^{r-2}$ partitions.

For the upper bound use the partition generating function. For every $s>0$,

```math
\log P_\triangle(d)\le sd+
\sum_{\ell\ge1}\frac1\ell\sum_{j\ge2}e^{-s\ell\binom j2}
\le sd+\sqrt{\frac{\pi}{2s}}\sum_{\ell\ge1}\ell^{-3/2}.
```

The second inequality uses $\binom j2\ge(j-1)^2/2$ and an integral bound for a decreasing function. Take $s=d^{-2/3}$ to obtain the result. In particular, along the sequence $k=5d+2$ we have $\log N(M)=\Theta(M^{1/6})$. This gives no universal growth rate for all $M$, since triangular numbers themselves always have a unique optimizer.

## Counts elsewhere on a plateau and their distribution

- **Sequences of counts recur.** [Take seven targets in descending order starting at each of 315 and 513](recurring-counts.md). Corresponding vectors differ by just four copies of $\sqrt3$. In these intervals a decrease of 1 in $M$ can lower the count, but a decrease of 3 always raises it.
- **A finer lattice can admit additional solutions.** We have $`N(2\,699\,452)=744\,980\,657\,110\,283\,814`$, and the last two solutions require $1/\sqrt8$. [Exact counts for arbitrary targets](from-the-minimum-sum-to-the-count.md)
- **At an integral minimum sum, half-integral solutions with nonintegral entries can form a majority.** As $M$ decreases from $\binom k2$, such solutions first appear at a deficit of about $k/2$. On sufficiently long plateaus, they can outnumber integral solutions only once the deficit reaches about $2k/3$. [Comparing the two counts](../03-growth-and-records/pointwise-bounds.md) · [From 580,653 to 580,652 both counts increase but their order reverses](../../04-computations/proportions-on-integer-plateaus.md)
- **Record and typical counts grow differently.** The leading term of the natural logarithm of the largest count for $1\le M\le X$ is approximately $5.53475X^{1/6}$. For $M$ sampled uniformly, the mean of $\log\max(1,N(M))/M^{1/6}$ tends to approximately $2.99589$. [Records](../03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md) · [Random targets](../../04-computations/limiting-distribution-of-counts.md)

[Home](../../README.md) · [Patterns in the counts](../../reader.html#compare) · [Periodicity on a fixed lattice](../01-minimum-sum/fixed-lattices.md) · [Conjectures and progress](../../conjectures-and-results.md)
