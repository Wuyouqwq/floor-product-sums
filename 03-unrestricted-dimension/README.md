# Extremal sums of floored pairwise products in unrestricted dimension

[The problem and basic methods](../00-problem-and-methods.md) · [Guide to the proofs](proofs/README.md) · [Conjectures and progress](../conjectures-and-results.md) · [Query by target](../reader.html#score/2713) · [Reproducible examples](../lab/README.md)

The original problem asks for the maximum of $\Phi(x)$, or an estimate of it, given $t\ge0$ and subject to $T(x)=t$. Here $x=(x_1,\ldots,x_n)$ may have any finite number of nonnegative real coordinates, $T(x)=\sum_i x_i$, and $\Phi(x)=\sum_{i<j}\lfloor x_i x_j\rfloor$. We round down each pairwise product before summing.

Increasing any coordinate cannot decrease $\Phi$, so we may equivalently write $F(t)=\max_{T(x)\le t}\Phi(x)$. Given a positive integer target $M$, the inverse problem asks for $g(M)=\min_{\Phi(x)\ge M}T(x)$. The two functions satisfy $F(t)\ge M\iff g(M)\le t$.

An **exact optimizer** satisfies $T(x)=g(M)$ and $\Phi(x)=M$. Write $N(M)$ for the number of exact optimizers up to permutation and insertion or deletion of zeros. If only $\Phi(x)>M$ is possible at the minimum sum, then $N(M)=0$. A **plateau** is a maximal interval of consecutive integers on which $g$ is constant.

## 01 How do we find the minimum sum $g(M)$?

- The [uniform formula for the minimum sum](01-minimum-sum/minimum-sum-formula.md) reduces the calculation to comparing 52 families of vectors and one special case. Each feasible vector gives an upper bound. The lower bound requires [excluding all feasible nonnegative real vectors with smaller sums](proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md).
- [When no exact optimizer exists](01-minimum-sum/when-exact-optimizers-do-not-exist.md) explains when the infimum under the equality constraint is unattained. Consider a [sum of several copies of the square root of 2 and six copies of the square root of 5](01-minimum-sum/singleton-plateaus-with-six-root-5-entries.md). For $M\le10^{12}$, whenever such a sum is minimal for some target, its plateau contains two targets. The first target giving a singleton plateau of this form has 33 digits.
- For small targets start with [merging for M ≤ 30](01-minimum-sum/targets-1-to-30.md) and [exact enumeration for 31 ≤ M ≤ 36](01-minimum-sum/targets-31-to-36.md). Two special structures occur in [minimum sums near triangular numbers](01-minimum-sum/near-triangular-numbers.md) and [extrema on a fixed lattice](01-minimum-sum/fixed-lattices.md). A lattice requires every entry to be an integer multiple of a specified unit. To show its minimum sum equals $g(M)$ we must still exclude feasible vectors off the lattice with smaller sums.

## 02 Given $M$, how many exact optimizers are there?

[Each of M = 17 and M = 490 has four exact optimizers](02-counts-and-inverse-questions/counting-exact-optimizers.md). These examples show that different vectors can have the same $T$ and $\Phi$. The [exact counting formula](02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) explains when integer partitions suffice and when we must also count half-integral solutions and exceptions off the lattice.

- Fix $g(M)$ and vary $M$. Within a plateau, [decreasing M by 1 can reduce N(M) by at most 908](02-counts-and-inverse-questions/largest-one-step-drop.md). For the recurrence of identical count sequences on different plateaus, see [the roles of the deficit from the reference value and the numerator residue](02-counts-and-inverse-questions/recurring-counts.md).
- Fix the count and recover the targets. [Exactly one target has N(M) = 13 and none has N(M) = 54](02-counts-and-inverse-questions/why-54-never-occurs.md), while [exactly two targets have N(M) = 97](02-counts-and-inverse-questions/two-targets-with-97-exact-optimizers.md). If we [count only exact optimizers with at most two distinct positive values](02-counts-and-inverse-questions/54-with-at-most-two-values.md), the count can equal 54.
- [Why do counts repeat?](02-counts-and-inverse-questions/why-counts-repeat.md) The two targets with count 97 have the same deficit. The two with count 99,723 have different deficits. Of the counts that occur at least twice but only finitely often, [almost all follow the pattern of 97](proofs/03-inverse-counts/almost-all-finite-repetitions.md).
- Among the integers from 1 to $Y$, the number of attainable counts is [of order (log Y)⁶](proofs/03-inverse-counts/sparsity-of-attainable-counts.md#part-two-exact-cutoffs-and-asymptotics-for-distinct-counts). The [longest run of missing counts](proofs/03-inverse-counts/gaps-and-the-curved-cutoff.md) between $Y$ and $2Y$ has length $Y/(\log Y)^{4+o(1)}$.

## 03 How fast do counts grow, and where do new records occur?

[Pointwise estimates on a plateau](03-growth-and-records/pointwise-bounds.md) use the distance from the target to the right endpoint. [Ratios of counts at adjacent targets and locations of records](03-growth-and-records/adjacent-ratios-and-records.md) compares growth rates for different classes of optimizers. The [three-term expansion for the logarithm of the maximum count](03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md) estimates $\log\max_{1\le M\le X}N(M)$. [Record frequency](03-growth-and-records/frequency-of-records.md) treats the number of records and the gaps between consecutive records.

## 04 What structure do the coordinates of exact optimizers have?

The vector $(2,2,2,1,1)$ has five coordinates and exactly two distinct positive values. Removing the most frequent positive value, namely all three 2s, leaves two 1s, called **exceptional entries**. Minimizing the number of distinct positive values, the number of exceptions, and the largest coordinate can yield different solutions.

| Quantity | Example |
|---|---|
| Structure of solutions | [At T = g(8), requiring all positive entries to be equal reduces the maximum of Φ from 8 to 6](04-structure/positive-coordinate-values.md). [At M = 38 at least four distinct positive values are necessary](04-structure/minimum-number-of-distinct-values.md). |
| Largest coordinate | [How small can the largest coordinate of an exact optimizer be?](04-structure/smallest-possible-largest-coordinate.md) |
| Compatibility of constraints | [The first conflict between minimizing distinct positive values and minimizing exceptions at M = 39](04-structure/fewest-values-at-minimum-exceptions.md), and [joint bounds on the largest coordinate, distinct positive values, and exceptions at M = 1003](04-structure/simultaneous-constraints.md) |

## 05 How many optimizers remain with at most three distinct positive values?

First find $g(M)$, then retain only exact optimizers with at most three distinct positive values. Starting with [M = 2712,2713,2714](05-few-distinct-values/one-optimizer-with-at-most-three-values.md), we study the total count when exactly one optimizer meets the restriction. We then consider the [maximum total count when exactly two qualify](05-few-distinct-values/two-optimizers-with-at-most-three-values.md) and the [minimum number of exceptions when exactly three qualify](05-few-distinct-values/three-optimizers-with-at-most-three-values.md).

Under this restriction, [ratios of counts at adjacent targets](05-few-distinct-values/ratios-at-adjacent-targets.md) can reach several thousand. The [minimum numbers of exceptions at three consecutive targets](05-few-distinct-values/spikes-in-minimum-exceptions.md) measure how concentrated the repeated entries are. The two quantities can move in opposite directions.

## 06 How does a random optimizer compare with an extremal one?

[An example with total sum one million](06-random-sampling/extremal-and-random-optimizers.md) illustrates how far a random choice can be from an optimal choice. [Largest coordinates of random optimizers and of all optimizers](06-random-sampling/largest-coordinate-of-a-random-optimizer.md) compares the largest coordinate in a random optimizer with the largest across all optimizers. If the target is also random, distinguish [uniform sampling over targets from uniform sampling over optimizers](06-random-sampling/sampling-targets-or-optimizers.md). Raising the upper bound on the count can sometimes [reduce the median number of exceptions](06-random-sampling/effect-of-a-count-cutoff.md).

## Notation for counts and extrema

| Symbol | Definition |
|---|---|
| $N(M)$ | Number of exact optimizers, equal to 0 if there are none |
| $K_r(M)$ | Number of exact optimizers with at most $r$ distinct positive values |
| $D(M)$ | Minimum number of distinct positive values among exact optimizers, undefined if $N(M)=0$ |
| $E(M)$ | Minimum number of exceptions among exact optimizers |
| $R_r(M)$ | Minimum number of exceptions among exact optimizers with at most $r$ distinct positive values. If there are none, set it to $+\infty$. The query page displays “no solution” or a dash. |
| $K_E(M),D_E(M)$ | Number of exact optimizers attaining the minimum number of exceptions, and the least number of distinct positive values among them |

At [M = 2713](../reader.html#score/2713), we have $N=1125$, $K_2=0$, and $K_3=1$, so $D=3$. The unique optimizer with at most three distinct positive values has 14 exceptions, giving $R_3=14$. Allowing up to four distinct positive values yields exactly four optimizers attaining the global minimum of 3 exceptions, so $E=3$, $K_E=4$, and $D_E=4$.

[Project home](../README.md) · [Proof index](proofs/README.md) · [Open problems](../reader.html#goals/open)
