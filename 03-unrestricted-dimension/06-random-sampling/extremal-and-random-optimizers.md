# Largest coordinate and number of exceptions under optimal and random choice

Fix [target 499,999,450,000](../../reader.html#score/499999450000). Its minimum sum $g(M)$ is exactly one million, and it lies 50,000 below the right endpoint of its plateau. Even up to permutation and insertion or deletion of zeros, the number $N(M)$ of exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$ has 59 digits. **Some have only three exceptions, yet a uniformly sampled optimizer has about 1,929 exceptions on average.** We remove all occurrences of one most frequent positive value and call the remaining positive entries exceptions.

| How we select from the same set of exact optimizers | Result |
|---|---|
| Minimize the largest coordinate | 900,000 ones and 50,000 twos. The largest coordinate is 2 and there are 50,000 exceptions. |
| Minimize the number of exceptions | 999,453 ones plus 161, 185 and 201. There are 3 exceptions and the largest coordinate is 201. |
| Sample uniformly over solutions | The median largest coordinate is 76. The mean numbers of distinct positive values and exceptions are 39.57 and 1,929.13 respectively. |

The first two rows each optimize one statistic. The third samples uniformly over all solutions. Extra permutations do not make solutions with more positive entries more likely.

Why do the solutions in the first two rows both satisfy $\Phi=M$? Combining $a$ ones into a single $a$ preserves the sum and reduces $\Phi$ by exactly $\binom a2$. The three exceptions in the second row give a total reduction of
```math
12\,880+17\,020+20\,100=50\,000 .
```
In the first row each 2 reduces $\Phi$ by 1, again totaling 50,000. The integer 50,000 is neither a triangular number nor a sum of two triangular numbers. It has only 38 partitions into three triangular numbers. The second row gives the one with smallest possible largest coordinate. The last section gives an exact computation.

### How many solutions meet a limit on distinct values or exceptions?

Keep the same target. Let $K_2$ and $K_3$ count solutions with at most two and at most three distinct positive values respectively, and let $K_E$ count solutions minimizing the number of exceptions. Each condition applies separately to the entire set of exact optimizers.

| Condition | Count | Minimum number of exceptions under the condition | A solution attaining this minimum |
|---|---:|---:|---|
| At most two distinct positive values $K_2$ | 2 | 5,000 | 975,000 ones and 5,000 fives |
| At most three distinct positive values $K_3$ | 65,825 | 5 | 999,336 ones, 3 copies of 92 and 2 of 194 |
| Minimum number of exceptions $K_E$ | 38 | 3 | 999,453 ones plus 161, 185 and 201 |

For example, $`3\binom{92}2+2\binom{194}2=50\,000`$. The other solution with at most two distinct positive values is the initial vector with 50,000 twos. Both solutions counted by $K_2$ contribute to $K_3$. None of the 38 counted by $K_E$ contributes to $K_3$, since every solution with at most three distinct positive values has at least five exceptions.

**For a random target, how many solutions meet each condition on average?** Choose uniformly among the first $X$ targets. If $N(M)=0$, set all three counts to zero. The table gives the leading terms of their means as $X$ grows.

| Condition | Leading term of the mean count | Further results |
|---|---:|---|
| [At most two distinct positive values](../proofs/06-restricted-counts/counting-with-at-most-two-values.md) | $1.165818$ | The median is 1. Every fixed nonnegative count occurs with positive probability in the limit, including [a count of 54](../02-counts-and-inverse-questions/54-with-at-most-two-values.md). |
| [At most three distinct positive values](../proofs/06-restricted-counts/counting-with-at-most-three-values.md) | $0.18197949\sqrt X$ | The median is about $0.053\sqrt X$. The count has [three growth rates](../05-few-distinct-values/ratios-at-adjacent-targets.md) depending on the residue. |
| [Minimum number of exceptions](../proofs/06-restricted-counts/counting-optimizers-with-minimum-exceptions.md) | $0.19838453 X^{1/4}$ | Almost every target has $M^{1/4+o(1)}$ such solutions, each with three exceptions. |

These leading terms describe long-run averages. Counts at individual targets vary considerably. For instance, [target 2,713](../05-few-distinct-values/one-optimizer-with-at-most-three-values.md) has only one solution with at most three distinct positive values but 1,125 exact optimizers without this restriction.

## 1. Almost every target has minimum exception count 3

Write $E(M)$ for the minimum number of exceptions among all exact optimizers. **Almost every target satisfies $E(M)=3$, with exactly four distinct positive values in every solution attaining this minimum.** Here “almost every” means that the proportion among the first $X$ targets tends to 1.

Even if we raise the exception limit from 3 to any fixed constant, say 8, the proportion of admissible targets still tends to zero if we allow only three distinct positive values. With up to four, [every target admitting an exact optimizer can attain its minimum number of exceptions](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md). When we [minimize the number of distinct values alone](../04-structure/minimum-number-of-distinct-values.md), about 57.2% of targets require exactly two positive values at minimum. Almost all remaining targets require three.

We now count only targets with $N(M)>0$. Write $f_1(X)\asymp f_2(X)$ if the ratio eventually lies between two fixed positive constants. The table lists the four cases with $E(M)\ne3$.

| Condition among the first $X$ targets | Order of the number of targets |
|---|---:|
| $E(M)=0$ | $\sqrt X$ |
| $E(M)=1$ | $X^{3/4}$ |
| $E(M)=2$ | $X/\sqrt{\log X}$ |
| $E(M)\ge4$ | $\sqrt X$ |

There are approximately $2.224867 X^{3/4}$ [targets with E(M) = 1](../proofs/05-values-and-exceptions/minimum-one-exception.md) and $2.887435 X/\sqrt{\log X}$ [targets with E(M) = 2](../proofs/05-values-and-exceptions/minimum-two-exceptions.md). The latter count has a further correction modulo 7. For $M=967$ two exceptions suffice but require half-integers. For $M=1343$ the deficit meets the sum-of-two-squares criterion, yet the sign restrictions raise the minimum number of exceptions to 3.

Removing also the $O(\sqrt X)$ targets with [no exact optimizer](../01-minimum-sum/when-exact-optimizers-do-not-exist.md) leaves $X-\Theta(X/\sqrt{\log X})$ targets with $E(M)=3$. If two of three exceptions coincide, the solution has at most three distinct positive values. We prove below that the proportion of such targets tends to zero.

Among the first trillion targets about 55.69% have $E(M)=3$. The [cumulative counts](../../reader.html#compare/lead) show that the count for $E=3$ first catches up with that for $E=2$ only after the cutoff exceeds 900 million. With at most three distinct positive values we have finer estimates for [the additional targets covered by each extra exception](../proofs/05-values-and-exceptions/three-values-coverage-increments.md) and [how the exception limit may grow with the target](../proofs/05-values-and-exceptions/growing-exception-bounds.md). For the interaction of the two constraints, begin with the [three solutions for target 39](../04-structure/fewest-values-at-minimum-exceptions.md).

### Why do the counts for $E(M)=2$ and $E(M)=3$ differ so much?

Zero exceptions means that all positive entries are equal. See the [count for a single positive value](../04-structure/minimum-number-of-distinct-values.md). The upper bound on the number of targets with $E(M)\ge4$ comes from the [three-numerator construction](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md), which uses results from analytic number theory. A [uniform threshold is computable in principle](../proofs/07-three-and-four-term-constructions/effective-three-term-threshold.md), but no practical value is known. The lower bound comes from a [family requiring eight exceptions](../04-structure/positive-coordinate-values.md) with positive [plateau frequency coefficient](../../04-computations/plateau-and-mixed-radical-frequencies.md).

**With only one or two exceptional values, a quadratic equation constrains the target.** Fix $K\ge2$ and consider targets with an exact optimizer having at most three distinct positive values and at most $K$ exceptions simultaneously. We show that their number has order
```math
\asymp_K X/\sqrt{\log X}. \tag{1}
```
If all exceptions have the same value, the upper bound improves to $O_K(X^{3/4})$. When $K=2$, two exceptions and a most frequent positive value give at most three distinct positive values, so (1) also gives the order of the number of targets with $E(M)\le2$.

First remove special cases involving at most two targets per plateau, $O(\sqrt X)$ targets in all. By the [classification of real solutions](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) each remaining solution belongs to a fixed lattice $x_i=b_i/\sqrt d$ with $`d\in\{1,2,3,4,5,6,7,8\}`$. Its numerator sum is $p$ and the minimum sum is $p/\sqrt d$. For each $d$,
```math
0\le p^2-2dM=O(p).
```
This follows from $g(M)=\sqrt{2M}+O(1)$. The left side is the sum of the squared numerators plus twice the sum of the residues of pairwise products modulo $d$. Hence each numerator is $O(\sqrt p)$ and the numerators of at most $K$ exceptions sum to $O_K(\sqrt p)$. If the principal numerator $a$ occurs $s$ times, then $sa=p-O_K(\sqrt p)$ and $sa^2=O(p)$. Thus $a$ is bounded and $s$ has the same order as $p$. Since there are $\binom s2$ pairs of principal entries, for sufficiently large $p$ we must have $d\mid a^2$.

Let the two remaining numerators be $u,v$ with respective multiplicities $b,c$, where $b+c\le K$. Fix $a,b,c,d$ and the residues of $u,v$ modulo $d$. Put
```math
R=b(au\bmod d)+c(av\bmod d),\qquad L=a^2+2R .
```
Twice the sum of the residues modulo $d$ of products of pairs of exceptional numerators is a fixed integer $C$. Substituting $sa=p-bu-cv$ gives
```math
p^2-2dM=\frac La(p-bu-cv)+bu^2+cv^2+C .
```
Rearranging and completing the squares gives
```math
b(2au-L)^2+c(2av-L)^2
=4a^2(p^2-2dM-C)-4aLp+(b+c)L^2. \tag{2}
```
For fixed $p$ the right side is $O_K(p)$ and each value determines at most one $M$. For $b,c>0$, [Bernays's counting theorem for binary quadratic forms](https://arxiv.org/pdf/1003.1094#page=3) bounds the number of distinct values of the left side by $O_K(p/\sqrt{\log p})$. With one exceptional value there are at most $O_K(\sqrt p)$ possibilities. Summing over $p=O(\sqrt X)$ proves the upper bound, since there are only constantly many parameter choices.

**For the lower bound it suffices to take integral $g(M)$.** Choose a large integer $k\le\sqrt{2X}$ and $1\le h\le k/10$. The [theorem near triangular numbers](../01-minimum-sum/near-triangular-numbers.md) or the [direct proof for the initial segment](../02-counts-and-inverse-questions/counting-exact-optimizers.md) ensures that $M=\binom k2-h$ has $g(M)=k$ and that all solutions arise by merging groups of ones.

- Take $h=\binom a2$. Each plateau offers order $\sqrt k$ distinct choices, each needing only one exception.
- If $4h+1$ is a sum of two squares $r^2+s^2$, then $8h+2=(r+s)^2+(r-s)^2$ with both bases odd. Thus $h$ is a sum of two nonnegative triangular numbers. The converse also holds. Sums of two squares coprime to 4 are all $1\bmod4$. The coprime version of the same counting theorem gives $\asymp k/\sqrt{\log k}$ such values of $h$ per plateau.

Sum over $k$ and subtract the targets attainable with fewer exceptions to obtain the lower bounds in rows two and three. The latter also yields the lower bound in (1). Thus with at most three distinct positive values the proportion of admissible targets tends to zero however large a fixed constant replaces the limit of 8 exceptions.

## 2. What is typical of a random solution at a fixed target?

Fix a target $M$ and sample uniformly among its exact optimizers. Write $\ell$ for the distance from $M$ to the right endpoint of its plateau. The typical orders in the table require $\ell\to\infty$. Even a target with hundreds of digits has at most six exact optimizers if it is a right endpoint.

| Statistic | Minimum over all solutions | Typical order in a random solution |
|---|---|---|
| Largest coordinate | [Uniformly bounded](../04-structure/smallest-possible-largest-coordinate.md) | $\ell^{1/3}\sqrt{\log\ell}$ |
| Number of distinct positive values | [At most four](../04-structure/minimum-number-of-distinct-values.md) | $\ell^{1/3}$ |
| Number of exceptional entries | [At most eight](../04-structure/positive-coordinate-values.md) | $\ell^{2/3}$ |

Any fixed quantile strictly between 0 and 1 gives the indicated typical order. Consider also the multiplicities. Among the distinct positive values of a random solution the fraction occurring at least $r$ times tends to $1/\sqrt r$. For instance, the fraction occurring at least four times tends to one half, and the fraction occurring exactly once to about 29.3%.

The modes can vary across solutions. For [target 205,313](../proofs/05-values-and-exceptions/modes-and-maximum-multiplicity.md) any nonempty subset of $`\{1,2,3\}`$ can be the set of modes, including a three-way tie. Ordering the entries increasingly also lets us track [which entries contribute most to the sum and the deficit](../proofs/04-asymptotics-and-sampling/ordered-exceptions-and-their-weights.md).

The [proof for the largest coordinate](largest-coordinate-of-a-random-optimizer.md) also gives its maximum over all exact optimizers, asymptotic to $\sqrt{2\ell}$. The [proof for the number of distinct values](../proofs/04-asymptotics-and-sampling/distinct-values-in-random-optimizers.md) gives the mean, variance and normal approximation. The [proof for the exception count](../proofs/04-asymptotics-and-sampling/multiplicity-of-the-mode.md) shows that random fluctuations persist even after division by $\ell^{2/3}$.

### Why can the distribution of the number of positive entries have two peaks?

When $g(M)=k$ is integral, exact optimizers split into two branches. Integral solutions typically have close to $k$ positive entries, mostly ones. Half-integral solutions with a nonintegral entry typically have close to $k/2$ positive entries, mostly twos. When the branch counts are similar, the number of positive entries concentrates near these two locations. The mean alone obscures both peaks.

This happens on the plateau $g(M)=k$ for infinitely many integers $k$. [When the branches change order](../03-growth-and-records/pointwise-bounds.md) · [Why the combined count has a stretch of accelerating growth](../proofs/04-asymptotics-and-sampling/log-concavity-and-local-convexity.md)

We may also pool all exact optimizers of the first $X$ targets and sample uniformly over solutions. Under [pooled sampling](../proofs/04-asymptotics-and-sampling/pooled-counts-and-limit-laws.md) the target of the sampled solution has on average about one eighth of the maximal count. Under uniform target sampling the ratio tends to zero. A restriction on distinct values also leads to [differences between sampling targets first and pooling solutions](sampling-targets-or-optimizers.md).

## 3. Recomputing four examples with minimum sum one million

Let $`k=1\,000\,000`$. The four targets in the table all satisfy $g(M)=k$. Write $h=\binom k2-M$ and let $P(h)$ count partitions of $h$ into positive triangular numbers. Whenever $2h<k-1$, each partition can be completed with ones to the required sum and there are no nonintegral half-integral solutions. All four examples satisfy $3h<k$, so 1 must be the most frequent positive value.

| Deficit $h$ | Exact optimizer count | Mean distinct positive values | Mean exceptions | Median largest coordinate |
|---:|---:|---:|---:|---:|
| 100 | 8,676 | 5.39 | 28.07 | 7 |
| 1,000 | 1,523,408,465,249 | 11.05 | 137.42 | 17 |
| 10,000 | 32 digits | 23.31 | 653.80 | 41 |
| 50,000 | 59 digits | 39.57 | 1,929.13 | 76 |

For $a\ge2$ write $T_a=\binom a2$ and set $P(t)=0$ for $t<0$. Removing $j$ copies of $T_a$ from a partition shows that $P(h-jT_a)$ solutions contain at least $j$ copies of $a$. Thus
```math
\text{Mean number of distinct positive values}=1+\frac{\sum_{a\ge2}P(h-T_a)}{P(h)},\qquad
\text{Mean number of exceptions}=\frac{\sum_{a\ge2}\sum_{j\ge1}P(h-jT_a)}{P(h)}.
```
The first formula adds 1 since every solution contains a 1. Allow successively larger $a$. The first $a$ at which the cumulative count reaches half the total is the median largest coordinate.

~~~python
import sys
from math import isqrt
sys.path.insert(0,"lab")
from math_ai.theory.prices import query
from math_ai.theory.choices import choices, exceptions
from math_ai.theory.three_counts import three_count
k=10**6
losses=(100,1000,10000,50000)
H=max(losses)
P=[1]+[0]*H
history={h:[] for h in losses}
for a in range(2,2+isqrt(2*H)):
    s=a*(a-1)//2
    for t in range(s,H+1):P[t]+=P[t-s]
    for h in losses:history[h].append(P[h])

for h in losses:
    m=k*(k-1)//2-h
    assert query(m)[2]==((1,k),)
    values=history[h]
    med=next(a for a,v in enumerate(values,2) if 2*v>=P[h])
    tri=[a*(a-1)//2 for a in range(2,2+isqrt(2*h)) if a*(a-1)//2<=h]
    meanD=1+sum(P[h-t] for t in tri)/P[h]
    meanE=sum(sum(P[h-t::-t]) for t in tri)/P[h]
    print(m,h,P[h],med,meanD,meanE,len(tri)+1)

h=50000
T=[a*(a-1)//2 for a in range(2+isqrt(2*h))]
lookup={t:a for a,t in enumerate(T)}
solutions=[]
for a in range(1,len(T)):
    for b in range(a,len(T)):
        c=lookup.get(h-T[a]-T[b],0)
        if c>=b:solutions.append([x for x in (a,b,c) if x>1])
print(len(solutions),min(map(len,solutions)),min(solutions,key=max))
m=k*(k-1)//2-h
pairs, picks=choices(m)
print(len(pairs), three_count(m), [exceptions(g) if g else None for g in picks])
~~~

For simultaneous reductions in the largest coordinate, number of distinct values and exception count, the [four tradeoffs at target 1,003](../04-structure/simultaneous-constraints.md) show where the requirements conflict.
