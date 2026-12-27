# How many exact optimizers can there be if only one uses at most three distinct positive values?

The minimum sum for [target 2,713](../../reader.html#score/2713) is $53\sqrt2$. Up to permutation and insertion or deletion of zeros, **there are 1,125 exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Only one uses at most three distinct positive values.** Write $N$ for the total number of exact optimizers and $K_3$ for the number satisfying this restriction.

To obtain this optimizer, take **13 copies of 1, 45 copies of 2 and one 3** and divide every entry by $\sqrt2$.

The numerators sum to $13+90+3=106$, so $T=53\sqrt2$. Two numerators equal to 1 contribute nothing. The pairs of types 1 and 2, 1 and 3, two 2s, and 2 and 3 contribute $13\times45$, $13$, $2\binom{45}2$ and $3\times45$, respectively, giving $\Phi=2713$.

Both neighboring targets also have minimum sum $53\sqrt2$, yet the counts differ considerably.

| Target $M$ | Total $N$ | At most two distinct positive values | At most three distinct positive values $K_3$ | Number attaining the unrestricted minimum number of exceptions |
|---:|---:|---:|---:|---:|
| [2,712](../../reader.html#score/2712) | 1,480 | 2 | 56 | 1 |
| [2,713](../../reader.html#score/2713) | 1,125 | 0 | **1** | 4 |
| [2,714](../../reader.html#score/2714) | 1,227 | 5 | 68 | 1 |

The last column imposes no restriction on the number of distinct values. Delete all occurrences of a most frequent positive value from each optimizer. The number of remaining positive entries is its number of exceptions. For $M=2713$, the unique optimizer meeting the restriction has 14 exceptions. Allowing four distinct positive values reduces the minimum to three exceptions, attained by exactly four optimizers. Their exceptional numerators are $(1,3,14)$, $(3,6,13)$, $(4,9,11)$ and $(5,7,12)$. In each case, add copies of 2 until the numerators sum to 106.

## Only five possible totals

**Theorem.** For all positive integer targets,
```math
 \boxed{\quad K_3=1\quad\Longrightarrow\quad
 N\in\{1,2,7,67,1125\}.\quad}
```
Each of the five values occurs infinitely often. Thus at most **1,124** exact optimizers can fail the restriction. This bound is already attained at $M=2713$.

**For $N>1$, we have $K_3=1$ if and only if $g(M)=n\sqrt2$ and the deficit $h=n(n-1)-M$ occurs in the table below.** Here $n(n-1)$ is the value of $\Phi$ for the vector consisting of $n$ copies of $\sqrt2$.

| Deficit $h$ | Least $M$ | Total $N$ | Unique optimizer meeting the restriction, with all omitted numerators equal to 2 | Minimum exceptions with at most three distinct positive values | Unrestricted minimum exceptions |
|---:|---:|---:|---|---:|---:|
| 3 | [107](../../reader.html#score/107) | 2 | 3 copies of 1 and 1 copy of 3 | 4 | 3 |
| 7 | [335](../../reader.html#score/335) | 7 | 5 copies of 1 and 1 copy of 3 | 6 | 3 |
| 19 | [1,037](../../reader.html#score/1037) | 67 | 1 copy of 1 and 7 copies of 3 | 8 | 3 |
| 43 | [2,713](../../reader.html#score/2713) | 1,125 | 13 copies of 1 and 1 copy of 3 | 14 | 3 |

The numerators sum to $2n$. Divide every entry by $\sqrt2$.

**Can we infer $K_3=1$ from $N$?** Knowing $N=7$ does not suffice. [Target 243](../../reader.html#score/243) and target 335 each have 7 exact optimizers, with $K_3$ equal to 6 and 1, respectively. **If $N=67$ or $1125$, then necessarily $K_3=1$.** Checking the lattice tables using the [finite bounds for inverting counts from 1 to 5,000](../02-counts-and-inverse-questions/why-54-never-occurs.md) shows that these two counts occur only in the last two rows above. Small targets, the later portions of integer plateaus and optimizers off the lattice give no further cases. These checks can be reproduced using `sequences()` and `_exceptions()`, respectively, in the [inverse search program](../../lab/math_ai/theory/inverse.py).

**Corollary.** When $K_3=1$, the unique optimizer meeting the restriction has at most 14 exceptions. The last row attains the bound. If $N=1$, the [upper bound of eight on the minimum number of exceptions](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) implies that the unique optimizer has at most eight exceptions.

## Why are all other totals impossible?

First suppose $g(M)=n\sqrt2$. On the $1/\sqrt2$ lattice the numerators sum to $2n$. Write the $2q$ odd numerators as $2a_i+1$ and the even ones as $2b_i$, omitting copies of 2. The [deficit formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) gives
```math
 h=q(q-1)+\sum_i a_i^2+\sum_i b_i(b_i-1).
```
If $h$ is odd, the first and last terms are even, so the middle sum of squares must be odd. There are an even number of odd numerators. If they all had the same value, the sum of squares would be even. Moreover, the numerators other than 2 sum to at most $2h+2<2n$, so 2 must occur. Thus under the restriction, the other two distinct numerators must both be odd, each with odd multiplicity.

The pair 1 and 3 always gives an optimizer. Take the unique positive integer $q$ satisfying $q(q-1)<h<q(q+1)$. Set $h-q(q-1)$ of the odd numerators equal to 3 and the rest to 1.

For example, $h=43$ gives $q=7$. The first term is $7\times6=42$, leaving a sum of squares of 1. Exactly one of the fourteen odd numerators is 3 and the rest are 1. This recovers the opening example.

A second optimizer requires a different pair of odd numerators. The [proof of existence of a second optimizer](../proofs/06-restricted-counts/root-2-unique-restricted-optimizer.md) uses the odd primes from 3 to 19 for all $`h\ge4\,222\,205\,463`$, then sieves smaller deficits in blocks and checks the remaining 209,795 candidates individually. The odd deficits admitting no second optimizer are precisely
```math
 1,\quad3,\quad7,\quad19,\quad43 .
```
For $h=1$ there is only one optimizer even without the restriction. Counting by the formula above gives the totals in the table for the other four deficits. When a row recurs, only the number of added copies of 2 changes. The two extra optimizers off the lattice can occur only for even $h$.

Three exceptions suffice in all four rows, with exceptional numerators $(1,3,4)$, $(1,3,6)$, $(3,4,9)$ and $(1,3,14)$, respectively. If two sufficed, including the mode would give at most three distinct positive values. This contradicts the fact that the unique optimizer meeting the restriction in each row has at least four exceptions. To recover all four optimizers from the opening example, observe that for $n=53,h=43$ there are at least $(106-2h-2)/2=9$ copies of 2. Hence any optimizer with 3 exceptions must have numerator 2 as its mode. It remains to enumerate the three numerators other than 2 using the formula above.

### The largest numerator needed for a second optimizer

Suppose $g(M)=p/\sqrt2$. Whenever $K_3\ge2$, two optimizers meeting the restriction can be found with **all numerators at most 33**. Replacing 33 by 32 is impossible. The first deficit requiring the numerator 33 is as large as **113,126,274,661**. The smallest corresponding target is
```math
 12\,797\,554\,492\,901\,358\,439\,145 .
```
A search confined to the first trillion targets would underestimate the bound. See [two explicit optimizers and the proof of the bound 33](../proofs/06-restricted-counts/root-2-unique-restricted-optimizer.md).

## A complete classification by the form of the minimum sum

First compute $g(M)$ using the [uniform formula for the minimum sum](../01-minimum-sum/minimum-sum-formula.md). If $g(M)=p/\sqrt d$, write $p=dn+j$ with $0\le j<d$ and define the standard deficit $h=d\binom n2+nj-M$. When $g(M)$ is an integer, take $d=1$.

| Minimum sum $g(M)$ | All cases with $K_3=1$ |
|---|---|
| Integer $k$ | $`h\in\{0,1,2\}`$ |
| $p/\sqrt2$ | $j=1,h=0$ or $`j=0,h\in\{1,3,7,19,43\}`$ |
| $p/\sqrt3$ or $p/\sqrt7$ | None |
| $p/\sqrt5$ | $j=0,h=-1$, excluding $M=31$ |
| $p/\sqrt6$ | Only $M=8$ |
| Other forms | There is a unique exact optimizer and it has at most three distinct positive values |

The last row includes the exceptional optimizer at $M=213$. If no exact optimizer exists, then $K_3=0$.

**A common criterion for integer minimum sums.** We treat $K_3=1,2,3$ together. Suppose $g(M)=k$ is an integer and put $h=\binom k2-M$.

| Deficit $h$ | $K_3$ | $N$ |
|---|---:|---:|
| $0,1,2$ | 1 | 1 |
| $3,4,5$, excluding $M=32$ | 2 | 2 |
| $h\ge6$ or $M=32$ | At least 4 | At least 4 |

First suppose $k\ge120$. The standard vector with sum $\lfloor\sqrt2 k\rfloor/\sqrt2<k$ gives
```math
 h\le \binom k2-\left\lfloor\frac{(\lfloor\sqrt2 k\rfloor-1)^2}4\right\rfloor-1
 <(\sqrt2-1/2)k-1 \lt k-11.
```
For $h\le5$ we have $2h-k<-1$. The [deficit formula for half-integer coordinates](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) rules out every nonintegral optimizer. Integer optimizers correspond to representations of $h$ as a sum of triangular numbers. The only available positive triangular numbers are 1 and 3, obtained by merging ones into a 2 or a 3, respectively. This gives $\lfloor h/3\rfloor+1$ optimizers, all meeting the restriction.

For $h=3q+r\ge6$ with $0\le r<3$, take $q-i$ copies of 3 and $r+3i$ copies of 2 and fill the remaining sum with ones. Taking $i=0,1,2$ already gives three optimizers. If $h\ge9$, take $i=3$ as well. The 2s and 3s then sum to at most $h+r+9\le h+11$. If $6\le h\le8$, use one 4 and $h-6$ copies of 2 to construct the fourth optimizer.

For smaller integers $k$ it suffices to check the first $`\binom{120}2=7\,140`$ targets. Section 4 of the [program for reproducing the three tables](../proofs/06-restricted-counts/fixed-restricted-counts.md) verifies them individually. [Target 32](two-optimizers-with-at-most-three-values.md) has two additional half-integer optimizers with nonintegral entries. Thus **an integer $g(M)$ precludes $K_3=3$**.

**The five nonintegral lattices.** We have treated $d=2,j=0$ with odd $h$. For even $h$ or an odd numerator sum, see [Section 1 of the same proof](../proofs/06-restricted-counts/root-2-unique-restricted-optimizer.md). The other four lattices always admit a second optimizer when the deficit is nonnegative. The [common sieve for all five lattices](../proofs/06-restricted-counts/small-restricted-counts-on-five-lattices.md) handles the negative deficits individually. At $M=31$ there is one additional optimizer off the lattice with at most three distinct positive values. At $M=8$ no copies of the main entry are needed. All qualifying targets in the two rows $d=5,6$ have $N=1$.

**Other forms.** For $M>381$ an exact optimizer in this class can occur only at the right endpoint of a plateau. The [classification of optimizers at right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) shows that in the positive-offset cases with two or four exact optimizers, each uses at most three distinct positive values. Indeed, an entry that can split always splits into equal halves, and the original entry occurs only once. When multiplicities can change, there is just one main value and two residual values both before and after the change. Thus $K_3=1$ in this class requires a unique exact optimizer with at most three distinct positive values.

The first 381 targets have also been checked individually and agree with the table. Each fixed deficit recurs on the corresponding zero-offset plateaus. The [plateau frequency formula](../../04-computations/plateau-and-mixed-radical-frequencies.md) therefore gives infinitely many examples of each of the five totals.

## How many of the first trillion targets satisfy $K_3=1$?

| Upper limit on targets | $N=1$ | $N=2$ | $N=7$ | $N=67$ | $N=1125$ | Total |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 190 | 14 | 8 | 0 | 0 | 212 |
| 10,000 | 627 | 65 | 56 | 35 | 8 | 791 |
| 1,000,000 | 6,455 | 773 | 757 | 717 | 644 | 9,346 |
| 1,000,000,000 | 204,368 | 25,045 | 25,019 | 24,952 | 24,818 | 304,202 |
| 1,000,000,000,000 | 6,462,644 | 792,855 | 792,819 | 792,725 | 792,530 | **9,633,573** |

Every column counts only targets with $K_3=1$. Up to $X$ the total is approximately $9.63416424\sqrt X$, and the four columns $N=2,7,67,1125$ each contribute approximately $0.79289322\sqrt X$. Thus **sampling uniformly from these targets** gives a limiting probability of about 8.23% of finding exactly 1,125 exact optimizers.

Use the [plateau frequency weights](../../04-computations/plateau-and-mixed-radical-frequencies.md) $w_d(x)$ and put $a=\sqrt{10}-3$. The total in the table is $C\sqrt X+O_\epsilon(X^\epsilon)$, where
```math
\begin{aligned}
 C={}&3w_1(0)+6w_2(0)+w_5(0)\\[0pt]
 &+w_1(2/3)+2w_3(1/2)+4w_5(1/4)\\[0pt]
 &+w_2((17a+1)/5)+w_2(6a)+w_2(5a)+w_2((22a+1)/5)\\[0pt]
 &+2w_5(3a)+2w_5(4a).
\end{aligned}
```
The four lines count, in order, zero offsets, positive offsets with a single radical or a rational value, and the two types of mixed radicals dominated by $\sqrt2$ and $\sqrt5$, respectively. Mixed radicals dominated by $\sqrt3$ require four distinct positive values and are excluded. Fixing the deficit changes only $O_h(\log X)$ comparisons in a narrow band around the boundary, so the [error estimate](../../01-bounds/frequencies-and-counting-errors.md) still applies. The four columns $N=2,7,67,1125$ all have coefficient exactly $w_2(0)$.

## What happens to $N$ when the restriction on $K_3$ is relaxed?

**For $K_3=2$, the maximum of $N$ is 10,077,097,301.** It first occurs at $`M=1\,703\,087`$. The two optimizers meeting the restriction have 2 and 48 exceptions, respectively. See [the nineteen possible totals in this case](two-optimizers-with-at-most-three-values.md).

For any bound $A\ge1$ we can also estimate how $K_3$ and $N$ are related. The [general bound](../proofs/06-restricted-counts/fixed-restricted-counts.md) gives
```math
 \log\max_{K_3\le A}N\asymp A^{2/3},
 \qquad \log\min_{K_3\ge A}N\asymp A^{1/3}
 \qquad(A\to\infty).
```
Both exponents arise from the same deficit $h$. For sufficiently large $h$, $\log N$ has order $h^{1/3}$, while $K_3$ lies between constant multiples of $\sqrt h$ and $h$. Both orders of growth occur. See [three growth rates at neighboring targets](ratios-at-adjacent-targets.md). With at most **two** distinct positive values, the total can be arbitrarily large even if exactly one optimizer meets the restriction.
