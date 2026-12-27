# Can the numbers of distinct positive values and exceptional entries be minimized simultaneously?

Count the distinct positive values occurring among the coordinates. Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, can one with the fewest distinct positive values also have the fewest exceptional entries?

Write $D$ for the least number of distinct positive values among all exact optimizers. From each optimizer delete zeros and then all occurrences of one most frequent positive value. Call the remaining entries exceptions. Let $E$ be the minimum number of exceptions and $D_E$ the least number of distinct positive values among optimizers attaining $E$. **The two minima are attained simultaneously when $D_E=D$. We call $D_E>D$ a conflict.** Count each target only once and list targets without exact optimizers separately.

The first conflict occurs at [M = 39](../reader.html#score/39). With at most two distinct positive values, at least three exceptions are needed. Reducing the number of exceptions to two requires at least three distinct positive values.

## When do targets with a conflict outnumber those without one?

Count targets in $1\le M\le X$. At $X=37{,}892$ the cumulative counts with and without a conflict agree. At [X = 37,893](../reader.html#score/37893) the conflict count first exceeds the count without conflicts. From [X = 38,519](../reader.html#score/38519) through $10^{12}$ this strict inequality holds throughout.

| Limit $X$ | No conflict | Conflict | Conflicts minus nonconflicts |
|---:|---:|---:|---:|
| 37,892 | 18,946 | 18,946 | 0 |
| 37,893 | 18,946 | 18,947 | 1 |
| 38,518 | 19,259 | 19,259 | 0 |
| 38,519 | 19,259 | 19,260 | 1 |
| 1,000,000,000,000 | 261,994,911,787 | 738,005,086,648 | 476,010,174,861 |

For $X\le10^{12}$ the following are all the integer intervals in which targets with a conflict strictly outnumber those without one. Both endpoints are included.

- $X=37{,}893$.
- $37{,}897\le X\le37{,}995$.
- $X=37{,}997$.
- $38{,}129\le X\le38{,}315$.
- $38{,}519\le X\le10^{12}$.

By the [asymptotic proportion of targets without conflicts](../03-unrestricted-dimension/04-structure/fewest-values-at-minimum-exceptions.md) the conflict count is larger for all sufficiently large $X$. This result does not establish that 38,519 is the last crossing over the entire range.

## How many additional distinct positive values are needed to minimize exceptions?

By the [uniform bound of four distinct positive values](../03-unrestricted-dimension/proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) we have $D_E\le4$. If $D=1$ there are already zero exceptions. If $D\ge2$, attaining the minimum number of exceptions requires at most two distinct positive values beyond $D$. Thus $D_E-D$ can only be 0, 1 or 2.

| Target | $D$ | $E$ | $D_E$ | Significance |
|---:|---:|---:|---:|---|
| [39](../reader.html#score/39) | 2 | 2 | 3 | First conflict |
| [107](../reader.html#score/107) | 3 | 3 | 4 | First target requiring three distinct positive values but four to minimize exceptions |
| [514](../reader.html#score/514) | 2 | 3 | 4 | First occurrence of $D_E-D=2$. Raising the cap on distinct positive values from 2 to 3 already reduces the number of exceptions. |
| [842](../reader.html#score/842) | 2 | 3 | 4 | Raising the cap on distinct positive values from 2 to 3 leaves the minimum number of exceptions at 4. |

Take $M=107$, with minimum sum $11\sqrt2$. Express the coordinates of two exact optimizers with common denominator $\sqrt2$. Both numerator sums are 22. The first list contains eight 2s, one 3 and three 1s, giving exactly three distinct positive values and four exceptions. The second contains seven 2s and one each of 4, 3 and 1, giving exactly four distinct positive values and three exceptions.

The table groups targets by $D_E-D$. The columns for differences 1 and 2 sum to the conflict count, and the four counts in each row sum to the target limit.

| Limit $X$ | $D_E-D=0$ | $D_E-D=1$ | $D_E-D=2$ | No exact optimizer |
|---:|---:|---:|---:|---:|
| 381 | 311 | 70 | 0 | 0 |
| 1,000 | 724 | 262 | 14 | 0 |
| 10,000 | 5,690 | 3,941 | 369 | 0 |
| 100,000 | 45,728 | 49,405 | 4,866 | 1 |
| 1,000,000 | 384,038 | 546,555 | 69,406 | 1 |
| 10,000,000 | 3,370,667 | 5,773,960 | 855,369 | 4 |
| 100,000,000 | 30,647,061 | 59,188,878 | 10,164,049 | 12 |
| 1,000,000,000 | 287,784,427 | 596,029,149 | 116,186,366 | 58 |
| 10,000,000,000 | 2,759,743,890 | 5,951,261,685 | 1,288,994,237 | 188 |
| 100,000,000,000 | 26,802,132,868 | 59,130,383,174 | 14,067,483,465 | 493 |
| 1,000,000,000,000 | 261,994,911,787 | 586,484,361,027 | 151,520,725,621 | 1,565 |

**Finite proportions and their limits.** At $X=10^{12}$ the proportion with $D_E-D=2$ is about **15.15%**, while the limit is about **57.19%**. The 307,115,549,082 targets with $D_E=4$ account for about 30.71%, with limit 100%. See [Distinct positive values needed to minimize exceptions](../03-unrestricted-dimension/04-structure/fewest-values-at-minimum-exceptions.md) for both derivations. The proportion without conflicts tends to zero, yet the [number of targets without conflicts](../03-unrestricted-dimension/proofs/05-values-and-exceptions/simultaneous-minima.md) has the same order as $X/\sqrt{\log X}$.

## Joint distribution of the three statistics for $M\le10^{12}$

Rows are ordered by the first target realizing each combination. Select a target to view the corresponding vectors. The combination $(D,E,D_E)=(2,4,2)$ first occurs at [M = 897,841,530](../reader.html#score/897841530), whose unique optimizer contains 18,949 copies of $\sqrt5$ and four of $\sqrt2$. Among cases requiring only two distinct positive values, the first targets with minimum exception counts of 5 and 6 both occur earlier.

| $D$ | $E$ | $D_E$ | First target | Number of targets |
|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | [1](../reader.html#score/1) | 2,996,873 |
| 2 | 1 | 2 | [4](../reader.html#score/4) | 2,222,729,592 |
| 3 | 2 | 3 | [8](../reader.html#score/8) | 167,909,924,640 |
| 2 | 2 | 2 | [13](../reader.html#score/13) | 1,639,237,028 |
| 3 | 3 | 3 | [37](../reader.html#score/37) | 89,759,182,013 |
| 4 | 4 | 4 | [38](../reader.html#score/38) | 13,056 |
| 2 | 2 | 3 | [39](../reader.html#score/39) | 271,343,740,622 |
| 3 | 4 | 3 | [67](../reader.html#score/67) | 184,986 |
| 2 | 3 | 2 | [73](../reader.html#score/73) | 460,442,140 |
| 2 | 3 | 3 | [86](../reader.html#score/86) | 159,545,822,257 |
| 3 | 3 | 4 | [107](../reader.html#score/107) | 155,594,798,148 |
| 3 | 5 | 3 | [157](../reader.html#score/157) | 130,374 |
| 2 | 3 | 4 | [514](../reader.html#score/514) | 151,520,725,621 |
| 3 | 6 | 3 | [3,488](../reader.html#score/3488) | 23,269 |
| 2 | 5 | 2 | [13,226](../reader.html#score/13226) | 33,819 |
| 4 | 3 | 4 | [33,709](../reader.html#score/33709) | 12,257 |
| 2 | 6 | 2 | [58,325](../reader.html#score/58325) | 1,565 |
| 3 | 7 | 3 | [211,470,054](../reader.html#score/211470054) | 83 |
| 2 | 4 | 2 | [897,841,530](../reader.html#score/897841530) | 17 |
| 3 | 8 | 3 | [1,984,658,083](../reader.html#score/1984658083) | 75 |

**Relation to the table of minimum exception counts.** Fix the second column $E$ and sum the target counts in the corresponding rows to reconstruct the [distribution of minimum exception counts](two-versus-three-exceptions.md). For instance, for $E=2$ the three rows give
```math
167{,}909{,}924{,}640+1{,}639{,}237{,}028+271{,}343{,}740{,}622
=440{,}892{,}902{,}290.
```
All 20 rows together account for 999,999,998,435 targets. Adding the 1,565 targets without an exact optimizer gives exactly one trillion.

## Counting method

Process one plateau at a time using the [unified minimum-sum formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md). For $M\le381$ check the [table of exact optimizers](exact-results-through-381.md) directly. For larger targets with a positive offset, consult [All optimizers at right endpoints](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) and the [table of minimum exception counts](../03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-eight-exceptions.md). Take the representative with the fewest exceptional entries. This vector also minimizes the number of distinct positive values. If only the right endpoint has an exact optimizer, list all other targets on the plateau separately.

Write the remaining minimum sums as $T=p/\sqrt d$. Put $p=dn+j$, $H_d(p)=d\binom n2+nj$ and $h=H_d(p)-M$. Different plateaus can share one table indexed by $(d,j,h)$.

### Determining the mode with at most three exceptions

For $M>381$ the [proof for two exceptions](../03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-two-exceptions.md) gives $T>28$ and
```math
\Delta=T^2-2M=\sum x_i^2+2\sum_{i \lt k}\{x_i x_k\}
\le\sqrt8\,T-7/2.
```
By the [classification of real optimizers](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md), optimizers lie on the half-integer lattice when the minimum sum is integral, and generally on the $1/\sqrt d$ lattice otherwise. The two additional solutions off the lattice for $d=2$ both have exactly two distinct positive values, each with multiplicity at least 5, so they have more than three exceptions.

Suppose a mode $x$ occurs $s$ times and the remaining at most three entries sum to $W$. If $x^2$ is nonintegral, multiply all copies of $x$ by $1-\epsilon$ and divide the other entries by the same factor. For sufficiently small $\epsilon>0$ this cannot decrease $\Phi$. Minimality of $T$ requires $W\ge T/2$.

- For $s\le2$ there are at most five entries and $\Delta\ge T^2/5$.
- For $3\le s\le9$ we have $\Delta\ge W^2/3+(T-W)^2/s\ge T^2/12+T^2/(4s)\ge T^2/9$.
- For $s\ge10$ each pair of modal entries has fractional part at least $1/7$ in its product, so $\Delta\ge T^2/12+s(s-1)/7$.

In all three cases the lower bound exceeds the upper bound. Thus $x^2$ must be integral. If $x\ge3$, each exception $y$ satisfies $y^2-3y\ge-9/4$, giving $\Delta\ge3T-27/4$, a contradiction. If $x=1$ and there are nonintegral half-integers, at least two occur. Together they contribute at least 2 more to $\Delta$ for each 1, giving the same contradiction. If $d=2,x=\sqrt8$ then $\Delta\ge2p-6$, whereas the estimate from the preceding plateau requires $M\ge H_2(p-1)+3$, that is, $\Delta\le2p-15/2$.

Thus for an integral minimum sum we need only consider integral solutions with mode 1 and solutions on the half-integer lattice with mode 2. In all other zero-offset cases only the mode $\sqrt d$ is needed. Conversely, once a representation with at most three remaining terms is found, the required multiplicity of the mode must be nonnegative. Otherwise the remaining terms would sum to $W>T$, and expanding the completion formula as an algebraic identity gives $\Delta\ge x(T-W)+W^2/3>T^2/3$, a contradiction.

### Counting a whole plateau at once

Use main numerator $d$. For an integral minimum sum $k$ the second choice of mode corresponds to $(d,p)=(4,2k)$, with deficit smaller by $\lfloor k/2\rfloor$. Enumerate the multiplicities of exceptional numerators in the order below and combine the two lattices in the same order of priority.

| Exception multiplicities | None | 1 | 2 | 1, 1 | 3 | 2, 1 | 1, 1, 1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Exceptions $E$ | 0 | 1 | 2 | 2 | 3 | 3 | 3 |
| Least number of distinct positive values $D_E$ | 1 | 2 | 2 | 3 | 2 | 3 | 4 |

This order first minimizes the number of exceptions, then the number of distinct positive values. If a numerator is zero, equals the main numerator or duplicates another numerator, a smaller statistic has already appeared in an earlier column. The same applies if completion leaves no copies of the main value or gives another value higher multiplicity. In each column record only deficits not previously seen. By the [proof of coverage by three entries](../03-unrestricted-dimension/proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md), for $M\le10^{12}$ every nonnegative deficit absent from the first six columns belongs in the last one. For the special negative deficits consult the right-endpoint table directly. For $d=6,7$, the cases $j=0,h=-2$ have four exceptions each, requiring four and three distinct positive values, respectively. The case $d=6,j=3,h=-1$ has three exceptions and four distinct positive values.

Use bits to mark attainable deficits. After fixing the residues $r_i$ of the exceptional numerators, take $b_i=r_i+dt_i$. The deficit is
```math
 H_d\!\left(\sum_i r_i\right)
 -\sum_{i \lt k}\left\lfloor r_i r_k/d\right\rfloor
 +\sum_i\left(r_i t_i+d\binom{t_i}{2}\right).
```
For a numerator repeated $v$ times, add $v$ times its increment directly. For two distinct numerators, shift one bit vector by each allowed increment of the other and take the union. Intersect with the [criterion for at most two distinct positive values](../03-unrestricted-dimension/04-structure/minimum-number-of-distinct-values.md) to determine $D$. Apart from the special cases above, if two distinct positive values do not suffice, three do. Finally count the marked positions in each plateau's index interval. Bisect only intervals in which the cumulative difference could change sign to locate all crossings.

### Reproducing the counts

Run each line in PowerShell in the [lab](../lab/README.md) directory. Only the Python 3.11 or later standard library is required. The historical archive is not used. The first line displays four examples, the second computes results for $X=10^5$, and the third reproduces all limits in the table and takes longer.

~~~powershell
python -B -X utf8 math_ai/theory/prices.py 39 107 514 842 --choices
python -B -X utf8 -m math_ai.theory.joint_counts 100000 --changes
python -B -X utf8 -m math_ai.theory.joint_counts 381 1000 10000 100000 1000000 10000000 100000000 1000000000 10000000000 100000000000 1000000000000 --changes --table
~~~

For $X=10^5$ the four counts should be 45,728, 49,405, 4,866 and 1. The option `--changes` reports how often the condition that conflicts strictly outnumber nonconflicts changes truth value, together with the first and last such positions. For $X\le10^5$ it changes 9 times, first at 37,893 and last at 38,519. There are no further changes through $10^{12}$. Run the following in the same directory to see every change for $X\le10^5$. Each pair gives the limit followed by the conflict count minus the count without conflicts.

~~~powershell
python -B -X utf8 -c "from math_ai.theory.joint_counts import census; print(next(census([100000], transitions=True))[3])"
~~~

[Counting program](../lab/math_ai/theory/joint_counts.py) · [Three constraints compared at M = 514](../03-unrestricted-dimension/04-structure/fewest-values-at-minimum-exceptions.md) · [Comparing cumulative counts for three and two exceptions](two-versus-three-exceptions.md)
