# How many distinct positive values are needed to minimize the number of exceptions?

[Target 39](../../reader.html#score/39) has three exact optimizers with minimum sum $g(39)=17/\sqrt3$. The first optimizer has exactly two distinct positive values and the second has exactly two exceptions. **This is the first target at which the number of distinct positive values and the number of exceptions cannot both be minimized.**

An exact optimizer satisfies $T(x)=g(M)$ and $\Phi(x)=M$, where $T(x)$ is the sum of the entries, $\Phi(x)$ is the sum of the floored pairwise products and $g(M)$ is the minimum sum subject to $\Phi(x)\ge M$. Ignore zeros and permutations. Remove all occurrences of a most frequent positive value and call the remaining entries exceptions. The table shows only numerators. Divide each by $\sqrt3$.

| All numerators | Distinct values | Remove | Exceptions |
|---|---:|---|---:|
| $3,3,3,2,2,2,2$ | **2** | Four twos | 3 |
| $4,3,3,3,3,1$ | 3 | Four threes | **2** |
| $3,3,3,3,2,2,1$ | 3 | Four threes | 3 |

The modal numerator is 2 in the first row and 3 in the other two rows. Grouping the pairs in the first row by type gives the following sum of floored pairwise products.
```math
 3\binom32+2\times3\times4+\binom42=39.
```
These three rows exhaust the possibilities, as shown by [all real solutions for the first 381 targets](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md).

## Does allowing one more positive value always reduce the number of exceptions?

[Target 514](../../reader.html#score/514) has $g(514)=33$ and $N(514)=11$, where $N(M)$ counts exact optimizers. This is the first occurrence of three mutually nondominating pairs of measures. Square brackets indicate multiplicities.

| Limit on distinct positive values | An optimizer with the fewest exceptions | Exceptions |
|---:|---|---:|
| 2 | $2^{[14]},1^{[5]}$ | 5 |
| 3 | $1^{[21]},2^{[2]},4^{[2]}$ | 4 |
| 4 | $1^{[23]},2,3,5$ | 3 |

In this table, each unit increase in the limit on distinct positive values reduces the minimum number of exceptions by one. For [target 842](../../reader.html#score/842), the same three limits give minima of **4, 4 and 3**. Nineteen twos and four ones give an optimizer with only four exceptions. Of the 24 optimizers, every one with at most three distinct positive values has at least four exceptions. Allowing four distinct values lets us take thirty ones and one copy each of 3, 4 and 5.

Both examples can be checked by hand. Let $g(M)=k$ be an integer and define the deficit $h=\binom k2-M$. The two examples have $(k,h)$ equal to $(33,14)$ and $(42,19)$, respectively. Both satisfy $2h-k<-1$, so the [half-integer deficit formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) forces every entry to be an integer. Merging $a$ ones into an entry $a$ decreases $\Phi$ by exactly $\binom a2$. Thus we need only express 14 or 19 as a sum of triangular numbers 1, 3, 6, 10, 15 and so on.

- Every optimizer in both examples contains 1. If every entry were at least 2, then $h\ge k/2$. With exactly two distinct positive values, all entries other than 1 coincide, so the corresponding positive triangular number must divide $h$. The only positive triangular divisor of either 14 or 19 is 1.
- If at most three entries remain after deleting all ones, 14 must be $1+3+10$ and 19 must be $3+6+10$ or $1+3+15$. The three terms are distinct, so together with 1 we need four distinct positive values. If we remove a different mode, all ones are exceptions. Since $a\le2\binom a2$ for $a\ge2$, there are at least $k-2h$ ones. This bound is 5 and 4 in the two examples, respectively.

**How do we find all minimal points?** An optimizer is dominated if another optimizer has both measures no larger and at least one strictly smaller. Each undominated pair gives a minimal point. Count identical pairs only once. Let $R_r$ be the minimum number of exceptions with at most $r$ distinct positive values, taking $\infty$ if no such optimizer exists. Increase $r$ successively and record the first feasible value and every subsequent strict decrease in $R_r$. This gives all minimal points $(r,R_r)$.

| Target | Minimal points, distinct values first and exceptions second |
|---:|---|
| 39 | $(2,3),(3,2)$ |
| 514 | $(2,5),(3,4),(4,3)$ |
| 842 | $(2,4),(4,3)$ |

| $1\le M\le10^6$ | One minimal point | Two minimal points | Three minimal points | No exact optimizer |
|---|---:|---:|---:|---:|
| Targets | 384,038 | 549,764 | 66,197 | 1 |
| Long-run proportion | Tends to zero | About 42.81% | About 57.19% | Tends to zero |

Among the first million targets, 3,209 behave like 842. Increasing the limit on distinct positive values from two to three leaves the minimum number of exceptions unchanged. It decreases only when the limit reaches four. These targets therefore fall in the column for two minimal points. The proportion with three minimal points is still below 7%, yet its limit exceeds one half. The [proof counting minimal points](../proofs/05-values-and-exceptions/tradeoffs-between-values-and-exceptions.md) also shows that infinitely many targets behave like 842, although their proportion tends to zero.

## Almost all targets require four distinct positive values to minimize exceptions

For each $M$ admitting an exact optimizer, define three quantities.

- $D(M)$ is the minimum number of distinct positive values.
- $E(M)$ is the minimum number of exceptions.
- $D_E(M)$ is the minimum number of distinct positive values among optimizers with $E(M)$ exceptions.

For example, at $M=39$ we have $(D,E,D_E)=(2,2,3)$. One optimizer minimizes both quantities if and only if $D_E=D$.

**Every target admitting an exact optimizer satisfies $D_E\le4$, and almost all satisfy $D_E=4$.** This also explains why there are at most three minimal points. If $D=1$, an optimizer has all positive entries equal, giving $E=0$. Otherwise the first coordinate of a minimal point must be 2, 3 or 4.

Here “almost all” means that for a target drawn uniformly from $1,\ldots,X$, the probability of the event tends to 1 as $X\to\infty$. The proportions over finite ranges may differ considerably.

| Extra distinct values $D_E-D$ needed to minimize exceptions | Targets with $M\le381$ | Limiting proportion |
|---|---:|---:|
| None | 311 | 0 |
| One more | 70 | About 42.81% |
| Two more | 0 | About 57.19% |

[Counting up to M = 10¹²](../../04-computations/simultaneous-minima.md) gives 26.20% attaining both minima, 58.65% requiring one extra value and 15.15% requiring two. These proportions are still far from their limits.

Allowing one more distinct positive value can remove thousands of exceptions. The three minimal points for [target 499,999,450,000](../../reader.html#score/499999450000) are $(2,5000),(3,5),(4,3)$. [Explicit optimizers and computations](../06-random-sampling/extremal-and-random-optimizers.md) also compare a random optimizer with the individual minima.

### Why can the number of distinct positive values jump directly from two to four?

First consider the case where all optimizers are integral and 1 must be a mode. Suppose the minimum sum $g(M)=k$ is a sufficiently large integer and $h=\binom k2-M$ satisfies $3h<k$. The half-integer deficit formula implies that every positive entry is integral. There are at most $h$ entries other than 1 and their sum is at most $2h$, so there are at least $k-2h>h$ ones.

- Using only 1 and 2, we can take $h$ twos and $k-2h$ ones. The number of exceptions is $h$, which can be arbitrarily large.
- If only three exceptions $a,b,c$ remain, then $h=\binom a2+\binom b2+\binom c2$. Gauss's triangular number theorem guarantees a representation of $h$ as a sum of three triangular numbers. We must also check $a+b+c\le k$.
- With exactly three exceptions and at most three distinct positive values, at least two exceptions coincide. Write the exceptions as $a,b,b$. Then
```math
 8h+3=(2a-1)^2+2(2b-1)^2.
```

This imposes arithmetic restrictions. For example, $5\mid8h+3$ implies $25\mid8h+3$. The only squares modulo 5 are 0, 1 and 4, so for the right side to vanish modulo 5, both bases must be divisible by 5. Infinitely many other primes impose similar restrictions.

Even when $D=2,D_E=4$, a limit of three distinct positive values may give $R_3<R_2$, as at $M=514$, or $R_3=R_2$, as at $M=842$. The full proof must also treat optimizers with mode 2, half-integer optimizers and minimum sums of other radical forms.

### Why four distinct positive values suffice

The [general construction](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) gives the upper bound 4. The key is that whenever four exceptions are necessary, some optimizer has two of those exceptions equal. When at most three exceptions are needed, including the mode gives at most four distinct values automatically. The construction also covers the exceptional cases requiring five to eight exceptions.

Let $F_3(X)$ count targets in $1\le M\le X$ that admit an exact optimizer with at most three distinct positive values and at most three exceptions simultaneously. When $E\le3$ we have precisely
```math
 D_E\le3\quad\Longleftrightarrow\quad\text{this target is counted by }F_3(X).
```
If $E=3$, achieving at most three exceptions already attains the minimum. If $E\le2$, every optimizer with the fewest exceptions has at most three distinct positive values including the mode. There are [only O(√X)](../proofs/05-values-and-exceptions/minimum-eight-exceptions.md) remaining targets with $E\ge4$. Thus by the [count of targets admitting at most three distinct positive values and at most three exceptions](../proofs/05-values-and-exceptions/three-values-coverage-increments.md),
```math
\#\{M\le X:D_E(M)\le3\}
=F_3(X)+O(\sqrt X)
\sim 6.256552\ldots\frac X{\sqrt{\log X}}.
```
This is $o(X)$. By the [classification by number of distinct positive values](minimum-number-of-distinct-values.md), the two cases $D=1,4$ each account for only $O(\sqrt X)$ targets. [About 57.19% of targets require exactly two distinct positive values at a minimum](../proofs/05-values-and-exceptions/two-values-limit-law.md), and almost all remaining targets require three. The preceding table follows. No individual target can require three extra values either, since $D=1$ implies $E=0$.

## Frequency of attaining both minima

Let $S(X)$ count targets in $1\le M\le X$ for which the two measures can attain their minima simultaneously. We have
```math
 S(X)\sim C\,\frac X{\sqrt{\log X}},\qquad 2.96018 \lt C<2.96084 .
```
Thus infinitely many targets admit both minima simultaneously, but their proportion tends to zero. Among targets counted by $F_3(X)$, the probability that a uniformly sampled target admits both minima tends to approximately 47.3%.

Split these targets according to whether three exceptions are necessary. The limiting proportions in both classes round to **47.3%**, but they differ strictly.

| Uniform sampling range | Limiting proportion admitting both minima |
|---|---:|
| Minimum of zero, one or two exceptions | 47.302% to 47.316% |
| Minimum of three exceptions attainable with at most three distinct positive values | 47.322% to 47.332% |

The [proof of the constants and error estimates](../proofs/05-values-and-exceptions/simultaneous-minima.md) explains how both intervals are computed. They bound only the limiting proportions.

## Checking the results for $1\le M\le381$

Run the following Python code from the project root. It reads all 1,454 exact optimizers from the small table and converts the square of each entry to a rational number to compare different radicals. It then finds the three quantities for each target. The first output line should give 39 and the second the counts of targets for each increase in the number of distinct positive values.

~~~python
import sys
from collections import Counter
from fractions import Fraction
sys.path[:0] = ['lab', 'lab/docs']
from build_reader import small_table
table = small_table()
extra = Counter()
conflict = []
for m in range(1, 382):
    pairs = []
    for vec, d in table[m][2]:
        terms = [(x,d) for x in vec] if d else vec
        counts = Counter(Fraction(a*a,b) for a,b in terms)
        pairs.append((len(terms)-max(counts.values()), len(counts)))
    emin, de = min(pairs)
    dmin = min(t for e,t in pairs)
    extra[de-dmin] += 1
    if de > dmin:
        conflict.append(m)
print(min(conflict))
print([extra[i] for i in range(3)])
assert min(conflict) == 39 and extra == {0:311,1:70}
~~~

If we also constrain the largest coordinate, four of [the 105 optimizers at target 1,003](simultaneous-constraints.md) can be chosen to represent the four minimal points.
