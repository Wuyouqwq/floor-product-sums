# Why can raising the count limit reduce the largest coordinate and the number of exceptions in a random solution?

Among the first 43 targets, raising the solution count limit per target from 1 to 2 lowers the median largest coordinate of a random solution from $2$ to $\sqrt3$. Only 49 solutions need checking.

We use [uniform sampling over solutions](sampling-targets-or-optimizers.md). Let $K_3(M)$ count exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$ with at most three distinct positive values, up to permutation and insertion or deletion of zeros. **Retain only targets with $1\le K_3(M)\le A$, pool all admissible solutions and sample uniformly.** If a target exceeds the limit $A$, exclude all its solutions.

Record the largest coordinate of the sampled vector. Delete all occurrences of a most frequent positive value and record the number of remaining positive entries, the exception count. Use only the sampled solution even if the target admits another with fewer exceptions. Sort each statistic separately and take the lower middle value for an even sample size. In both examples below the middle values agree.

## Median largest coordinate for the first 43 targets

| Target range | Solutions included | Solutions with largest coordinate at most $\sqrt3$ | Median largest coordinate |
|---|---:|---:|---:|
| $K_3=1$ | 27 | 13 | $2$ |
| $1\le K_3\le2$ | 49 | 28 | $\sqrt3$ |

In the first row 13 solutions have largest coordinate below 2 and the next 11 have largest coordinate exactly 2, so the middle value at rank 14 is 2. In the second row 22 solutions have largest coordinate below $\sqrt3$ and the next 6 have largest coordinate $\sqrt3$, so the value at rank 25 is $\sqrt3$.

**The median exception count can also fall.** Among the first 19,672 targets, raising the limit from 67 to 68 adds 39 targets, the smallest being [target 2,714](../../reader.html#score/2714). Of the $`39\times68=2\,652`$ additional solutions, 1,342 have at most 11 exceptions.

| Limit $A$ | Solutions | Solutions with at most 11 exceptions | Difference from half the total | Median exceptions |
|---:|---:|---:|---:|---:|
| 67 | 327,156 | 163,575 | −3 | 12 |
| 68 | 329,808 | 164,917 | +13 | **11** |

## How much can a small increase in the limit change the medians?

For the first $X$ targets there are two positive constants $\lambda_1,\lambda_2$ such that the medians change sharply near the following two points
```math
 A_1=\lambda_1 X^{9/28},\qquad A_2=\lambda_2 X^{7/16}.
```
**Prescribe any positive relative increase, say 1%. For sufficiently large $X$, near each point one can find a pair of limits with a smaller relative increase for which the two medians change as follows.**

| Point crossed | Median exceptions | Median largest coordinate |
|---|---|---|
| $A_1$ | Rises by a factor of order $X^{5/28}$ | Falls by a factor of order $X^{1/56}$ |
| $A_2$ | Falls by a factor of order $X^{1/16}$ | Falls from order $X^{1/8}$ to a bounded value |

For 1%, fix $0<t_-<1<t_+$ with $t_+/t_-<1.01$ and compare $\lfloor t_-A_i\rfloor$ and $\lfloor t_+A_i\rfloor$. Orders in the table are up to constant factors depending on $t_-,t_+$. A smaller prescribed increase may require a larger $X$. The table does not specify the medians exactly at $A_i$.

Two other statistics move in opposite directions. **After either increase, the target of the sampled solution typically has a larger $K_3$, yet the median unrestricted count $N$ decreases.** At the second transition, for instance, the median of $\log N$ drops from order $X^{1/6}$ to order $X^{7/48}$.

## Why does the majority class change twice?

Classify targets as A, B or C by the [three growth rates](../05-few-distinct-values/ratios-at-adjacent-targets.md). For example, for lattice solutions with $g(M)=p/\sqrt2$ write each positive entry as a positive integer numerator divided by $\sqrt2$. The two numerators other than the principal numerator 2 illustrate the structure of the predominant solutions in each class.

| Class | Typical case with principal numerator 2 | Effect of raising the limit |
|---|---|---|
| C | Both other numerators are odd, say 3 and 5 | Counts grow slowly. Many targets from this class enter the sample first. |
| B | One odd and one even, say 3 and 4 | Overtakes C at the first transition and supplies over half the solutions. |
| A | Both even, say 4 and 6 | Overtakes B at the second transition and supplies over half the solutions. |

The minimum sum and deficit determine the class of a target. Individual numerator patterns may differ from the examples. The key quantity is **the proportion of the pooled sample supplied by each class**. Set $A=\lfloor t A_i\rfloor$ with $t>0$ fixed. At the first transition consider class B, and at the second class A. Their respective shares tend to
```math
 \frac{t^{7/3}}{1+t^{7/3}},\qquad
 \frac{t^2}{1+t^2}.
```
At either transition with $t=1$ both neighboring classes have limiting share one half. Fix $t$ slightly above 1. For a sufficiently large range the next class supplies a majority. Most of its solutions concentrate on a different scale, moving the median accordingly. Adjust the ratio of the limit to the critical value on the [interactive page](../../reader.html#page/turnover/s3).

## Observations for the first million targets

| Count limit | Majority class | Share of solutions | Median exceptions | Median largest coordinate |
|---:|:---:|---:|---:|---:|
| 5 | C | 67.03% | 6 | $3$ |
| 80 | B | 57.14% | 19 | $8/\sqrt3$ |
| No limit | A | 89.87% | 95 | $5$ |

Among the first million targets class C has a majority for limits 3 through 16, B for 44 through 129, and A from 153 onward. No class exceeds one half at the other limits. **In this range each class has a majority in turn, yet neither median ever decreases as the limit increases step by step.** The asymptotic formulas do not directly predict finite-range changes.

The second transition admits a stronger result. Around the actual point where class A reaches half the solutions, the relative increase in the limit may shrink with $X$ to $O(X^{-1/100})$ while the median exception count still falls by a factor of at least a constant times $X^{3/80}$. See Section 7 of [Two jumps in the medians](../proofs/06-restricted-counts/two-median-jumps.md). We do not claim such a drop for every unit increase.

The tables use [the numerators and multiplicities of each solution](../proofs/06-restricted-counts/two-median-jumps.md) to count solutions individually. Sampling specifies the probability law. All tabulated results are exact counts.
