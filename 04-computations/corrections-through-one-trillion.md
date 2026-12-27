# Minimum sums up to one trillion and corrections to the candidate table

[Problem and notation](../00-problem-and-methods.md) · [Inspect M = 213](../reader.html#score/213) · [Unified minimum-sum formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) · [Verification instructions](../lab/README.md)

**For $1\le M\le10^{12}$ the old table gives upper bounds strictly above the minimum sum at 1,141 targets, beginning at $M=213$.** The representative vectors in all 5,257,290 rows of the original table are feasible. After including six missing families and one exceptional case, the minimum-sum function has **5,258,430 plateaus**.

For a nonnegative vector $x$ of arbitrary finite dimension, write $T(x)=\sum_i x_i$ for its sum and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$ for the sum of its floored pairwise products. Under $T(x)\le t$ denote the maximum of $\Phi(x)$ by $F(t)$. Conversely, given a positive integer $M$, write $g(M)$ for the minimum sum subject to $\Phi(x)\ge M$. A plateau is a maximal interval on which $g$ is constant. For each interval $[L,R]$ the old table gives a representative vector satisfying $\Phi(x)\ge R$, so $g(M)\le T(x)$ throughout that interval. Proving equality requires an independent lower bound.

**A direct comparison at the first discrepancy.** Both the vector in row 65 of the old table and the new construction have 12 coordinates. The notation $a^{[n]}$ denotes $n$ copies of $a$. A divisor outside parentheses applies to every entry.

| Vector | Contribution from equal pairs | Contribution from unequal pairs | $\Phi(x)$ |
|---|---:|---:|---:|
| Old table, six copies of $\sqrt2$ and six of $\sqrt5$ | $(2+5)\binom62=105$ | $3\cdot6\cdot6=108$ | 213 |
| New solution, $(15^{[7]},21^{[4]},35)/\sqrt{105}$ | $2\binom72+4\binom42=66$ | $3\cdot7\cdot4+5\cdot7+7\cdot4=147$ | 213 |

The product of unequal coordinates in the old vector is $\sqrt{10}$, which rounds down to 3. In the new vector the corresponding products are 3, 5 and 7, and the numerator sum is $7\cdot15+4\cdot21+35=224$. Since $113^2<10\cdot36^2$ we have $\sqrt{10}>113/36$, hence
```math
 \left(\frac{224}{\sqrt{105}}\right)^2
 =\frac{7168}{15}<478<252+72\sqrt{10}=(6\sqrt2+6\sqrt5)^2.
```
Both vectors have $\Phi$ equal to 213, yet the new sum is smaller by about $0.04153$. The [proof over all real vectors](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md) further establishes optimality and uniqueness of the new vector. Its coordinates all lie on the $1/\sqrt{105}$ lattice and hence belong to one square class. Specifically, the square root of a squarefree positive integer and all its positive rational multiples form a square class. The first target requiring coordinates in two distinct square classes in an optimizer is 381.

## What the tables establish

| Research question | Reference | Scope |
|---|---|---|
| What are $g(M)$, the exact optimizer count and the total optimizer count? | [Table for 1 ≤ M ≤ 381](exact-results-through-381.md) | Exhaustive proof for nonnegative real vectors, with 91 plateaus and 1,454 exact optimizers |
| Which families did the old table omit, and which upper bounds improve? | Correction table below | Interval-by-interval comparison of both versions for $1\le M\le10^{12}$ |
| Can the numbers of distinct positive values and exceptional entries be minimized simultaneously? | [Comparing targets with minimum exception counts 3 and 2](two-versus-three-exceptions.md) · [Conditions for attaining both minima](simultaneous-minima.md) | Counts through $10^{12}$ and separate analyses of limiting proportions |
| With at most three distinct positive values, how large can the minimum number of exceptions be? | [A drop from 128 to 2 at adjacent targets](from-128-exceptions-to-2.md) | Proof of the maximum over a finite range and recurrence of the same family beyond it |
| How fast do the numbers of plateaus and targets without exact optimizers grow? | [Plateau counts and the frequency of mixed square classes](plateau-and-mixed-radical-frequencies.md) | Asymptotic theorems from the unified formula |
| How are counts distributed under uniform sampling over targets, and what proportions do the two types of solution have on integral plateaus? | [Limiting distribution of exact optimizer counts](limiting-distribution-of-counts.md) · [Proportions of the two types on integral plateaus](proportions-on-integer-plateaus.md) | Sampling units, limits and finite examples for each question |

The source code alone suffices to query minimum sums, compute counts and generate the current plateau table. Only checking the historical records row by row requires the original table, as detailed at the end.

## Interval counts and corrections in the two versions

Each row covers all targets from 1 through the stated limit, including the last interval if it intersects this range. The final column counts only targets for which the old upper bound strictly exceeds $g(M)$. The old version used here already corrects the omission of numerator 10 with denominator $\sqrt{80}$.

| Limit $X$ | Intervals in old table | Plateaus of $g$ | Targets with strict improvement |
|---:|---:|---:|---:|
| 100 | 42 | 42 | 0 |
| 1,000 | 156 | 156 | 1 |
| 10,000 | 508 | 508 | 1 |
| 1,000,000 | 5,263 | 5,265 | 3 |
| 100,000,000 | 52,569 | 52,581 | 13 |
| 1,000,000,000 | 166,277 | 166,319 | 43 |
| 10,000,000,000 | 525,846 | 525,950 | 105 |
| 100,000,000,000 | 1,662,409 | 1,662,763 | 355 |
| 1,000,000,000,000 | 5,257,290 | **5,258,430** | **1,141** |

**Why do 1,141 upper bounds improve while the number of plateaus increases by only 1,140?** The target 213 already occupied its own interval in the old table, so its correction leaves the interval count unchanged. Each of the other 1,140 targets splits off from an earlier interval to form a singleton plateau.

For example, row 716 of the old table gives 140 copies of $\sqrt2$ with $\Phi=2\binom{140}{2}=19{,}460$, covering 19,325 through 19,460. If every coordinate must be an integral multiple of $1/\sqrt2$, the [lattice maximum](../03-unrestricted-dimension/01-minimum-sum/fixed-lattices.md) at the next smaller sum $279/\sqrt2$ is only $139^2=19{,}321$. Thus $280/\sqrt2=140\sqrt2$ is indeed the minimum sum on that lattice.

Remove the lattice restriction and take 111 copies of $\sqrt3$ together with $(2,3,3,6)/\sqrt6$. The four remaining entries contribute 11 internally, and each $\sqrt3$ contributes $1+2+2+4=9$ in pairs with them. Thus $\Phi=3\binom{111}{2}+9\cdot111+11=19{,}325$. From $\sqrt2<17/12$ we obtain
```math
 (111\sqrt3+14/\sqrt6)^2
 =110987/3+1554\sqrt2<39{,}200=(140\sqrt2)^2.
```
This strictly improves the upper bound for [M = 19,325](../reader.html#score/19325). From [19,326](../reader.html#score/19326) through 19,460 the minimum sum remains $140\sqrt2$.

## The six omitted families and one exceptional case

Among vectors with two square classes the old table used only rational multiples of $\sqrt2$ and $\sqrt5$, missing the family with $\sqrt3$ and $\sqrt6$ in the preceding example. Among vectors with a single square class it also missed the exceptional case $M=213$ and five families with denominator $\sqrt{150}$. The table below counts each target once.

| New representative vector | First target improved | Targets improved for $M\le10^{12}$ |
|---|---:|---:|
| $(15^{[7]},21^{[4]},35)/\sqrt{105}$ | [213](../reader.html#score/213) | 1 |
| $n$ copies of $\sqrt3$ together with $(2,3,3,6)/\sqrt6$ | [19,325](../reader.html#score/19325) | 766 |
| $(30^{[n]},25^{[3]},12)/\sqrt{150}$ | 1,852,915,418 | 83 |
| As above, with four 25s | 3,269,211,376 | 73 |
| As above, with five 25s | 2,344,110,629 | 60 |
| As above, with six 25s | [211,470,054](../reader.html#score/211470054) | 83 |
| As above, with seven 25s | [1,984,658,083](../reader.html#score/1984658083) | 75 |

**All 1,141 targets admit exact optimizers.** Each forms a singleton plateau in the new table. If $T(x)=g(M)$ allowed $\Phi(x)\ge M+1$, we would have $g(M+1)=g(M)$.

An exact optimizer satisfies both $T(x)=g(M)$ and $\Phi(x)=M$. Let $N(M)$ count these up to permutation and insertion or deletion of zeros. Even a singleton plateau can have multiple solutions. For example, $N(213)=N(19{,}325)=1$ but $N(1{,}984{,}658{,}083)=2$. See the [classification of equality cases at right endpoints](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) for all solutions.

The five families with denominator $\sqrt{150}$ also show how a cap on the number of exceptional entries can exclude optimizers. Delete zeros, choose any mode and delete every occurrence of it. The remaining entries are the exceptions. For $M=211{,}470{,}054$ the old table gives $45989/\sqrt5$, whereas the minimum sum is $41982\sqrt6/5$. The numerator 30 occurs 8,391 times alongside six 25s and one 12. This target requires at least seven exceptions. The two solutions for $M=1{,}984{,}658{,}083$ have eight and nine exceptions, respectively. See the [counterexamples to bounds on exceptions](../03-unrestricted-dimension/04-structure/positive-coordinate-values.md).

## Nine families with two square classes

By the [unified minimum-sum formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md), only the following nine constructions occur when an optimizer has two square classes, and [each such target has a unique optimizer](../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md). For $M\le10^{12}$ these constructions account for 111,389 plateaus covering 112,954 targets. Only the right endpoint of each plateau has an exact optimizer. In the table $a=\sqrt2,\ b=\sqrt5,\ c=2/\sqrt5$.

| Repeated entry | Other entries | Right endpoint of first plateau | Plateaus |
|---|---|---:|---:|
| $a$ | $b,b,b,c$ | 381 | 65,332 |
| $a$ | $b,b,b,b,c$ | 786 | 6,832 |
| $a$ | Five copies of $b$ | 13,226 | 33,819 |
| $a$ | Six copies of $b$ | 58,325 | 1,565 |
| $\sqrt3$ | $(2,3,3,6)/\sqrt6$ | 19,325 | 766 |
| $b$ | Three copies of $a$ | 145,566 | 1,524 |
| $b$ | Three copies of $a$ and one $c$ | 505,577 | 1,519 |
| $b$ | Four copies of $a$ and one $c$ | 732,162,595 | 15 |
| $b$ | Four copies of $a$ | 897,841,530 | 17 |

For $M\le10^{12}$ every plateau in the fourth row contains two targets. The unique optimizer at the smaller target $M$ has $\Phi=M+1$. For example, the only optimizer at [M = 58,324](../reader.html#score/58324) has $\Phi=58{,}325$. All plateaus in the other eight rows are singletons. Hence the number of targets with $N(M)=0$ is $112{,}954-111{,}389=1{,}565$.

**The statement that every fourth-row plateau has length 2 holds only within this table's range.** The [first counterexample of length 1](../03-unrestricted-dimension/01-minimum-sum/singleton-plateaus-with-six-root-5-entries.md) has been found beyond it. For limiting frequencies of the various types of plateau, see the [frequency theorem](plateau-and-mixed-radical-frequencies.md).

## Representatives and exact optimizers on the plateau $[214,216]$

**Both tables give the same minimum sum on this plateau.** Row 66 of the old table lists only one representative with $\Phi=216$. It satisfies $\Phi\ge M$ for all three targets, but it does not determine $N(214)$.

The numerators in each row sum to 49. Divide every entry by $\sqrt5$.

| $\Phi(x)$ | Numerators | Source of vector |
|---:|---|---|
| 214 | Two 6s, seven 5s and one 2 | Another construction at the same minimum sum |
| 215 | One 6, eight 5s and one 3 | Another construction at the same minimum sum |
| 216 | Nine 5s and one 4 | Representative in row 66 of the old table |

In the first row the seven 5s contribute $5\binom72=105$ among themselves and $7(6+6+2)=98$ in pairs with the other three entries. The remaining three pairs contribute $7+2+2=11$. This gives $\Phi=214$ and $T=49/\sqrt5$. Check the other two rows pair by pair on the [target query page](../reader.html#score/214).

On the $1/\sqrt5$ lattice the maximum of $\Phi$ at this sum is 216, attained by exactly six vectors. See the [lattice count](../03-unrestricted-dimension/01-minimum-sum/fixed-lattices.md). Over all nonnegative real coordinates the [exhaustive proof by target](exact-results-through-381.md) gives $N(214),N(215),N(216)$ as 11, 11 and 6, respectively. In total 28 optimizers satisfy $T=g(214)$ and $\Phi\ge214$.

## The closest two plateau values and the gap between their right endpoints

Among $M\le10^{12}$ the following adjacent plateaus have the smallest difference in $g$. Superscripts denote multiplicities.

| Representative vector | $\Phi(x)$ | $T(x)$ |
|---|---:|---:|
| $(20^{[588692]},16^{[5]},5)/\sqrt{80}$ | 866,406,567,997 | $11773925/\sqrt{80}$ |
| $(2^{[930810]},1)/\sqrt2$ | 866,407,256,100 | $1861621/\sqrt2$ |

Both minimum sums are about 1.31 million and differ by about $0.0000000712$. The identity $40\cdot1861621^2-11773925^2=15$ shows that their squares differ by only $15/80$. Yet the two representatives have 588,698 and 930,811 positive coordinates, respectively. The second plateau is $[866{,}406{,}567{,}998,866{,}407{,}256{,}100]$, of length 688,103.

[Inspect the first plateau](../reader.html#score/866406567997) · [Inspect the second plateau](../reader.html#score/866407256100)

## Reproducing the calculations

### Comparing candidate families using only the source code

The first 46 families in the [minimum-sum program](../lab/math_ai/theory/prices.py) correspond to the old table. Of these, 38 use a single square class and 8 use two. The following code first minimizes over these 46 families, then includes the other six families and one exceptional case. Run it in the project root with Python 3.11 or later. Only the standard library is needed. Each of the two columns gives the first target, last target and minimum sum for its interval. For 213, 19,325 and 211,470,054 the second sum is strictly smaller. The other two targets give unchanged results.

~~~python
import sys
sys.path.insert(0, "lab")
from math_ai.theory.prices import FAMILIES, compare, label, query

for m in (213, 214, 381, 19325, 211470054):
    a, b, old, _ = query(m, FAMILIES[:46])
    l, r, now, _ = query(m)
    print(m, (a, b, label(old)), (l, r, label(now)))
    assert compare(now, old) == (-1 if m in (213, 19325, 211470054) else 0)
~~~

This reproduces the effect of restricting the candidate families. Checking the actual record in a specific row of the historical table still requires the original.

### Generating the plateau table using only the source code

The function `records` in the [comparison program](../lab/math_ai/frontier/compare_unrestricted.py) can be used independently. Merge the families in increasing order of $T$, keeping the largest $\Phi$ for each common $T$. Whenever the running maximum of $\Phi$ increases from $r$ to $s$, we obtain the plateau $[r+1,s]$.

Run the following in the project root. With $X=10^6$ the output should be `5265 110 111`, giving the total number of plateaus, the number whose optimizers have two square classes and the number of targets they cover, respectively. Changing `X` to `10**12` should give `5258430 111389 112954` and takes longer.

~~~python
import sys
sys.path.insert(0, "lab")
from math_ai.frontier.compare_unrestricted import records
from math_ai.theory.prices import FAMILIES

X = 10**6
last = bands = mixed = targets = 0
for _, _, i, n, end in records(X):
    bands += 1
    if len(FAMILIES[i].cost(n)) == 2:
        mixed += 1
        targets += min(X, end) - last
    last = min(X, end)
assert last == X
print(bands, mixed, targets)
~~~

To compare values of $T$, scale each term by $10^{24}$ and use an integer square root to obtain a lower bound, with the upper bound one unit higher. If intervals overlap, check the radical coefficients exactly and stop if equality cannot be confirmed. Differences of adjacent minimum sums are also compared using intervals. The upper bound for the smallest gap lies strictly below the lower bounds for all other gaps.

### Checking historical records with the original table

The local archive is optional. The source package omits the compressed originals. With the originals available, run `compare_unrestricted` as described in the [computational guide](../lab/README.md). The program first verifies $\Phi$ and $T$ for each old representative, the interval endpoints and the whole-table checksum, then intersects the intervals from the two versions. Every intersection with a strictly improved upper bound contains a single target. Grouping by new representative gives $1+766+83+73+60+83+75=1{,}141$.

This comparison covers only $1\le M\le10^{12}$. The [global proof of the unified formula](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md) applies to every positive integer target. For each nonnegative real vector $x$ satisfying $\Phi(x)\ge M$, the 52 families and one exceptional case contain a representative satisfying the same constraint with sum at most $T(x)$.

[Computational resources and commands](../lab/README.md) · [Limit of the minimum-sum error](../01-bounds/error-distribution.md) · [Home](../README.md)
