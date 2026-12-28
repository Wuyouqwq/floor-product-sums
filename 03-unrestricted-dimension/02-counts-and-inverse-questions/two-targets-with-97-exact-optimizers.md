# Why do exactly two targets satisfy $N(M)=97$?

Given a positive integer target $M$, first find the minimum sum $g(M)$ subject to $\Phi(x)\ge M$ over vectors with any finite number of nonnegative real coordinates. Then count the exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Write $N(M)$ for their number up to permutation and insertion or deletion of zeros, and $\mu(r)$ for the number of targets satisfying $N(M)=r$. Call two counts adjacent if they are consecutive in the increasing list of distinct attainable counts.

The targets [M = 1859](../../reader.html#score/1859) and [M = 1984](../../reader.html#score/1984) differ by 125 and their minimum sums differ by 2, yet each has 97 exact optimizers. Among **all positive integer targets**, only these two satisfy $N(M)=97$.

| $M$ | $k=g(M)$ | Reference value $\binom k2$ | $h=\binom k2-M$ | Integral solutions | Half-integral solutions with nonintegral entries | Total |
|---:|---:|---:|---:|---:|---:|---:|
| 1,859 | 62 | 1,891 | 32 | 91 | 6 | 97 |
| 1,984 | 64 | 2,016 | 32 | 92 | 5 | 97 |

Both targets lie 32 below their reference values. Merging $a$ ones into a single entry $a$ lowers $\Phi$ by exactly $\binom a2$. We therefore first count unordered partitions of 32 into positive triangular numbers, with parts $1,3,6,10,\ldots$. The answer is $P(32)=92$.

For $k=64$ every partition is realizable, including pairing 64 ones to form 32 twos. For $k=62$ this is the only excluded partition. Every other partition uses at least one entry $a\ge3$. Substituting it for $\binom a2$ twos preserves the deficit of $\Phi$ from the reference value while reducing the sum of the required nonunit entries by $2\binom a2-a=a(a-2)\ge3$. Ones can complete the sum to $k$.

**Why does losing an integral solution leave the total unchanged?** Let $J(L)$ count half-integral solutions with at least one nonintegral entry. For an integral minimum sum $k\ge12$ put $h=\binom k2-M$. This count depends only on $L=2h-k$. Section 2 of the [half-integral partition formula](from-the-minimum-sum-to-the-count.md) gives $J(0)=5,J(2)=6$. Substituting $h=32$ and the two values $k=64,62$ exactly compensates for the difference in the integral counts.

So far we have proved only $\mu(97)\ge2$. Checking the 24 columns in the [inverse counting theorem](why-54-never-occurs.md) finds 97 in none of them. Checking the finitely many exceptions leaves only the two targets in the table, so $\mu(97)=2$. [Inverse query over all targets](../../reader.html#inverse/97)

[Why do counts repeat?](why-counts-repeat.md) compares 97 with 99,723 and explains how often the same calculation accounts for every occurrence.

## Infinitely many counts occur exactly twice

Replace 32 by $h$ and take $k=2h$ and $k=2h-2$ in turn. Put $M=\binom k2-h$. If both choices of $k$ are the minimum sums for their respective targets and both are at least 12, the counts become

```math
\begin{array}{rcl}
k=2h &\longrightarrow& P(h)+5,\\[0pt]
k=2h-2&\longrightarrow& (P(h)-1)+6 .
\end{array}
```

Both candidate targets still require verification. Another lattice may admit a feasible vector of smaller sum, and a third target may give the same count. For example, for [N(M) = 874](../../reader.html#inverse/874) we have $P(60)+5=874$, with 6,843 and 7,080 forming the pair above. Yet $g(5194)=103$ with a deficit of 59 from the reference value, and still $N(5194)=874$.

Among $1\le h\le H$, as $H\to\infty$ the proportion of indices $h$ satisfying $\mu(P(h)+5)=2$ tends to approximately **22.20%**. Hence infinitely many counts occur exactly twice. More precisely, for every fixed $\epsilon>0$,
```math
\#\{1\le h\le H:\mu(P(h)+5)=2\}
=(\sqrt2-1)(4-2\sqrt3)H+O_\epsilon(H^{7/9+\epsilon}).
```
The key is to [exclude repetitions from other minimum sums and other indices](../proofs/03-inverse-counts/counts-that-occur-twice.md). The proportion 22.20% is over indices $h$, with denominator $H$. Sampling distinct attainable counts instead changes the proportion.

## Inverse results for seven consecutive integers

The table gives the number $\mu(r)$ of targets for each count $r$. Select a column heading to query that count.

| Count | [1,058](../../reader.html#inverse/1058) | [1,059](../../reader.html#inverse/1059) | [1,060](../../reader.html#inverse/1060) | [1,061](../../reader.html#inverse/1061) | [1,062](../../reader.html#inverse/1062) | [1,063](../../reader.html#inverse/1063) | [1,064](../../reader.html#inverse/1064) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Occurrences | 0 | Infinitely many | 0 | 1 | 1 | 0 | 0 |

Here $P(63)=1,059$. The next two attainable counts are 1,061 and 1,062, each at just one target, 7,938 and 7,687 respectively. **The larger count corresponds to the smaller target.**

Now consider $P(71)=1,722$. The count [1,722](../../reader.html#inverse/1722) also occurs at infinitely many targets. The next four integers are unattainable, and [1,727](../../reader.html#inverse/1727) occurs at exactly two targets, 9,659 and 9,940. The pairing mechanism is the same as for 97.

## Gaps between attainable counts on either side of $P(h)$

For any $h\ge0$ the count $P(h)$ itself recurs infinitely often. Put
```math
g_+(h)=\min\{a\ge1:\mu(P(h)+a)>0\}.
```
**We always have $g_+(h)\le12$.** It suffices to show that at least one of the offsets 2, 3, 5, 8 and 12 gives an attainable count. The smallest attainable count above the partition number need not come from these five offsets. For example, $P(6)=4$ and [5 is attainable](../../reader.html#inverse/5), so $g_+(6)=1$. Whether 12 can be reduced uniformly remains open.

As $H$ increases, apart from a proportion tending to zero among $1\le h\le H$, the only values of $g_+(h)$ are 2, 3 and 5. The three proportions are again taken over $h$ and rounded separately.

| Next attainable count | Limiting proportion |
|---|---:|
| $P(h)+2$ | 44.99% |
| $P(h)+3$ | 22.79% |
| $P(h)+5$ | 32.23% |

Below the partition number there are arbitrarily long gaps. For any fixed length, say one million, the indices $h$ for which that many consecutive integers immediately below $P(h)$ are all unattainable have natural density 1. More precisely, with at most $O_\epsilon(H^{7/9+\epsilon})$ exceptions among $1\le h\le H$, the $\lfloor P(h)e^{-(\log h)^2}\rfloor$ consecutive integers immediately below $P(h)$ are unattainable, while the next attainable count above it lies within five steps.

[Why five candidate offsets suffice](../proofs/03-inverse-counts/gaps-after-triangular-partition-counts.md) · [Bounding the frequency of finitely occurring counts](../proofs/03-inverse-counts/upper-bounds-on-finite-multiplicities.md) · [Find targets by count](../../reader.html#inverse/13)
