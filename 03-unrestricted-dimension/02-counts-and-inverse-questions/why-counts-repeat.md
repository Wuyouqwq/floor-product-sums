# Why do different targets have the same number of optimizers?

For each positive integer $M$, minimize $\sum x_i$ under $\sum_{i\lt j}\lfloor x_ix_j\rfloor\ge M$, with any finite number of nonnegative real coordinates. Call the minimum $g(M)$. Count only vectors attaining it and giving **exactly** $M$, ignoring permutations and zeros. Write $N(M)$ for their number and $\mu(r)$ for the number of targets at which $N(M)=r$.

Start with three neighboring counts. The first occurs infinitely often, the next never, and the third exactly three times.

| $r$ | All targets with $N(M)=r$ |
|---:|---|
| 53 | Infinitely many, beginning at 906 |
| 54 | [None](why-54-never-occurs.md) |
| 55 | 445, 966 and 1,199 |

What causes a number to appear twice? Does the same explanation work for a third appearance?

## Why 97 occurs twice

When the minimum sum $k$ is an integer, $k$ ones give objective $\binom{k}{2}$. Call the difference $h=\binom{k}{2}-M$ the **deficit**. For 97 the two rows are

| $M$ | $k$ | $h$ | Integral optimizers | Other exact optimizers |
|---:|---:|---:|---:|---:|
| 1,859 | 62 | 32 | 91 | 6 |
| 1,984 | 64 | 32 | 92 | 5 |

A loss of one integral solution is offset by a gain of one half-integral solution. [The calculation for 97](two-targets-with-97-exact-optimizers.md) shows why the numbers change that way. More generally, let $P(h)$ count partitions into positive triangular numbers $1,3,6,10,\ldots$. On an integer plateau with $k\ge12$ we have
```math
N(M)=P(h)+Q(2h-k).
```
Here $Q$ adds the half-integral solutions and subtracts the partitions whose entries would sum to more than $k$. The sequence begins as follows.

| $L=2h-k$ | $-1$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $Q(L)$ | 2 | **5** | 3 | **5** | 11 | 8 | 12 | 17 | 18 |

For $L\ge-1$ this is the [only repetition](../proofs/02-counts-on-a-plateau/the-only-repeated-correction.md) in the entire sequence. Whenever the proposed sums $2h$ and $2h-2$ really are minimal, the two targets have the same count $P(h)+5$. Call this a **standard pair**. To check a pair it suffices to try [two competitors involving √2 and √3](../proofs/03-inverse-counts/two-square-roots-and-five-triples.md).

## Does every finite repetition work this way?

No. The count 99,723 occurs exactly twice, with deficits 150 and 155. Nor does every triple contain a standard pair. Look at the decomposition of 337,
```math
337=295+42=320+17=332+5 .
```
These three terms come from deficits 45, 46 and 47. The candidate for a fourth occurrence fails because 65 copies of $\sqrt2$ attain more than enough at a smaller sum.

The remarkable fact is how rarely these other explanations are needed. List all $r\le Y$ for which $2\le\mu(r)\lt\infty$, counting each $r$ once. **The fraction whose only occurrences are a standard pair tends to 1.** The [proof](../proofs/03-inverse-counts/almost-all-finite-repetitions.md) estimates coincidences between different deficits and also checks the [two extra solutions on the lattice with denominator √2](../proofs/03-inverse-counts/two-extra-optimizers.md).

The finite examples remain important. In the [search through P(2000)](../proofs/03-inverse-counts/upper-bounds-on-finite-multiplicities.md) only 29, 55, 94, 337 and 874 occur exactly three times. **Each has at least one occurrence with correction 5.** We do not know whether this must always happen, whether there are infinitely many triples, or whether four occurrences are possible without infinitely many. [Where a new triple could lie](../proofs/03-inverse-counts/where-three-targets-can-lie.md) and [how many occurrences fit in a short interval](../proofs/03-inverse-counts/multiplicity-in-short-intervals.md) give restrictions.

## How long can we wait for the next pair?

List $P(h)+5$ in order of $h$. Among [any 17 consecutive indices](../proofs/03-inverse-counts/seventeen-consecutive-deficits.md) at least one value occurs at two or more targets. This includes infinite multiplicity. Sixteen would be false. The first failure starts at $h=324$.

If we track only standard pairs, the most frequent distance to the next one is 1. Nine distances occur with positive limiting frequencies. **A tenth distance first appears at $`h=1\,982\,163\,962`$.** It is just 8. A competing vector misses one target by 1 and hits the next one exactly. The [Pell equation behind the exception](../proofs/03-inverse-counts/a-gap-of-eight.md) gives a short way to find it. On the exponentially sparse list of candidate indices, [four consecutive candidates can work, but five cannot](../proofs/03-inverse-counts/four-consecutive-pell-indices.md).

## What if we skip the repeated correction?

Even after skipping $P(h)+5$, one of the next [18 integers above P(h)](../proofs/03-inverse-counts/neighbors-of-a-standard-pair.md) always occurs. At $P(101)=9013$ the only attainable counts from 9,014 through 9,031 are 9,018 and 9,031. Without the exclusion of 5, the [upper bound drops to 12](../proofs/03-inverse-counts/gaps-after-triangular-partition-counts.md). Whether the first attainable count can ever be more than 5 steps away remains open. [Three Pell sequences](../proofs/03-inverse-counts/when-five-is-not-enough.md) contain every possible exception.

There is a different question here. Can we always find **two distinct** attainable counts above $P(h)$, even when $P(h)+5$ itself is missing? [The next 28 integers suffice](../proofs/03-inverse-counts/neighbors-of-a-standard-pair.md#6-two-distinct-positive-offsets-without-assuming-a-pair). We know 18 can be necessary. Deciding whether 18 always suffices requires ruling out or finding contributions from other deficits.

These intervals start at special counts. In the interval from $Y$ to $2Y$, the [longest run of missing counts](../proofs/03-inverse-counts/gaps-and-the-curved-cutoff.md) has length $Y/(\log Y)^{4+o(1)}$. The short gaps above triangular partition numbers coexist with long gaps elsewhere.
