# Can we bound the largest coordinate, the number of distinct positive values and the number of exceptions simultaneously?

[Target 1,003](../../reader.html#score/1003) has 105 exact optimizers. The smallest possible largest coordinate is $3/\sqrt2$, and the minimum number of exceptions is 2. Yet imposing an upper bound of $\sqrt{35/3}$ on the largest coordinate forces at least 9 exceptions.

We consider only exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, omitting [targets with no such optimizer](../01-minimum-sum/when-exact-optimizers-do-not-exist.md). After removing zeros, we examine the largest coordinate, the number of distinct positive values and the number of exceptions. The last quantity counts the entries left after deleting all occurrences of a most frequent positive value. Tied modes give the same count.

When [optimized separately](positive-coordinate-values.md), the three measures can be bounded at every target by $\sqrt{35/3}$ for the largest coordinate, four for the number of distinct positive values and eight for the number of exceptions. If one optimizer must satisfy all three bounds, **the first counterexample occurs at $`M=1\,003`$**.

| Constraints on the same optimizer | Conclusion |
|---|---|
| Largest coordinate at most $\sqrt{35/3}$, at most four distinct positive values | Holds for every target admitting an exact optimizer. Excluding $M=213$ lowers the sharp uniform bound on the largest coordinate to $6/\sqrt5$ |
| Largest coordinate at most $\sqrt{35/3}$, at most eight exceptions | Fails at $`M=1\,003`$. Even relaxing both bounds to arbitrary fixed constants leaves infinitely many counterexamples |
| At most four distinct positive values, minimum number of exceptions | [Holds for every target admitting an exact optimizer](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md). Neither uniform bound, 4 on distinct values or 8 on exceptions, can be reduced |
| At most four distinct positive values, at most three exceptions | At most $O(\sqrt X)$ counterexamples for $M\le X$. This order is sharp, since at least a positive constant times $\sqrt X$ targets require at least eight exceptions |

**If both the number of distinct positive values and the number of exceptions must attain their individual minima, they already conflict at [target 39](fewest-values-at-minimum-exceptions.md).** Of its three exact optimizers, the one with the fewest distinct values has three exceptions, and the one with two exceptions has exactly three distinct positive values. The issue at $`M=1\,003`$ is whether three fixed bounds can hold simultaneously.

The lower bound in the last row comes from a family of [special minimum sums](../proofs/05-values-and-exceptions/minimum-eight-exceptions.md) with main entry $\sqrt6$. Its [frequency coefficient](../../04-computations/plateau-and-mixed-radical-frequencies.md) is positive, and the minimum number of exceptions is eight regardless of how many distinct values are allowed. Tightening the limit from four to three distinct values covers only [a vanishing proportion of targets](../06-random-sampling/extremal-and-random-optimizers.md) even with an arbitrarily large fixed bound on the number of exceptions.

## 1. The 105 optimizers and four minimal points at target 1,003

We have $`g(1\,003)=65/\sqrt2`$, and the plateau ends at 1,024. All optimizers lie on the $1/\sqrt2$ lattice. The first column shows only numerators other than 2, with multiplicities in square brackets. Add the twos in the second column to bring the total numerator to 65.

| Remaining numerators | Number of twos | Largest coordinate | Distinct values | Exceptions |
|---|---:|---:|---:|---:|
| $1^{[4]},3^{[5]}$ | 23 | $3/\sqrt2$ | 3 | 9 |
| $3,5^{[4]}$ | 21 | $5/\sqrt2$ | 3 | 5 |
| $6,6,7$ | 23 | $7/\sqrt2$ | 3 | 3 |
| $7,8$ | 25 | $8/\sqrt2$ | 3 | 2 |

For each of the other 101 optimizers, the table contains one with all three measures no larger and at least one strictly smaller. None of the four rows dominates another. As we raise the bound on the largest numerator to 3, 5, 7 and 8, the minimum number of exceptions falls to 9, 5, 3 and 2, respectively.

**Why are eight exceptions insufficient?** The [counting formula for the square root of 2](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) rules out off-lattice optimizers here. With upper bound $\sqrt{35/3}$ the only possible numerators are $1,2,3,4$. Let $o$ count the odd numerators and let $v,w$ count the threes and fours, respectively. Then
```math
21=1024-1003=H_2(o)+v+2w,\qquad H_2(o)=\lfloor(o-1)^2/4\rfloor .
```
Here $o$ is odd and at most 9, and $w\le10$. Consider the modal numerator.

- If it is 2, at most eight exceptions require $o\le7,\ w\le8-o$, so the right side above is at most $H_2(o)+16-o\le18$.
- If it is 1 or 3, there are at most nine such odd numerators and at most eight others no greater than 4. Their sum is at most $9\times3+8\times4=59$.
- If it is 4, there are at most ten fours and at most eight others no greater than 3. Their sum is at most 64.

Hence at least nine exceptions are necessary even without a limit on distinct values. The first row attains this bound. For every $`1\le M\le1\,002`$ there is a construction satisfying all three requirements. A program checking each target appears at the end.

## 2. Minimizing the largest coordinate at target 1,379 requires at least five distinct positive values

[Target 1,379](../../reader.html#score/1379) has minimum sum $24\sqrt5$, and its plateau ends at 1,381. The standard vector consists of twenty-four copies of $\sqrt5$ and gives $`\Phi=1\,380`$. Keep twenty-two entries fixed. Replace the other two numerators 5 by numerators summing to 10 whose internal contribution drops from 5 to 4. There are exactly seven choices.

```math
(1,1,1,1,6),\ (1,1,2,6),\ (1,2,3,4),
\ (1,3,6),\ (2,2,6),\ (3,7),\ (4,6).
```
Each replacement preserves the cross contribution with every external entry. By the [counts on a single plateau](../02-counts-and-inverse-questions/recurring-counts.md), $A_{5,0}(1)=7$, so these seven vectors exhaust all exact optimizers. If the largest coordinate cannot exceed $\sqrt5$, only the third choice works. Including 5 gives five distinct values. To allow at most four distinct values, we must raise the bound on the largest coordinate to at least $6/\sqrt5$.

### Why no other target requires a further increase

Exclude $M=213$. For positive offsets and for zero offsets with negative deficit use the representative from the [unified formula](../01-minimum-sum/minimum-sum-formula.md). If $d=6,7$, the residue is zero and $\Phi$ need only increase by 1, split a single $d$ into $3,d-3$. The resulting vector has at most four distinct positive values and largest coordinate at most $\sqrt7<6/\sqrt5$.

In the remaining cases the minimum sum is $p/\sqrt d$, with $p=dn+j$ and $0\le j<d$. Let
```math
 H_d(p)=d\binom n2+nj,\qquad h=H_d(p)-M\ge0.
```
For an integer minimum sum use the [construction with largest coordinate at most 2](smallest-possible-largest-coordinate.md). If $d>1$, the standard vector of total numerator $p-1$ has smaller sum, so $M>H_d(p-1)$, giving $h\le n-1$. Repartition a block of total numerator $m\equiv p\pmod d$, leaving only copies of $d$ outside the block. This preserves the cross contribution. If the internal contribution of the block is $u$, the deficit is $H_d(m)-u$.

- **$d=2,3,5$.** Choose the largest $a\ge0$ satisfying $H_d(da+j)\le h$ and set $m=da+j,\ v=h-H_d(m)$. First split the total numerator $m$ into ones. Merge $v$ of these ones, each with an external $d$, to form $d+1$. There are enough numerators since $0\le v<m$ and $a+v\le h+1\le n$. Each merger decreases $\Phi$ by 1. The only resulting numerators are $1,d,d+1$ and the largest coordinate is at most $(d+1)/\sqrt d\le6/\sqrt5$.
- **$d=6,7$.** For $h=0$ use the standard vector. Otherwise choose the least $m\equiv p\pmod d$ in the range $0\le m\le p$ satisfying $H_d(m)\ge h$. The numerators summing to $m$ must contribute $u=H_d(m)-h$, where $0\le u<m-d$. Begin with the numerators in the table below, fill with ones to reach $m$ and use only $d$ outside the block. All numerators in the table are below $d$, so adding ones preserves the internal contribution. There are at most four distinct positive values in all.

| Denominator | $u$ | Initial numerators |
|---|---|---|
| Both | 0 | Empty |
| Both | Positive even | $4,4$ and $(u-2)/2$ twos |
| $\sqrt6$ | Odd | $3,3$ and $(u-1)/2$ twos |
| $\sqrt7$ | 1 | $3,3$ |
| $\sqrt7$ | Odd and at least 3 | $5,5$ and $(u-3)/2$ twos |

Each 2 contributes 1 when paired with either of the two large initial numerators. The total numerator is at most $u+d$, which does not exceed $m$.

## 3. The extremal number of exceptions under a fixed bound on the largest coordinate

Fix $B\ge6/\sqrt5$. Among exact optimizers with largest coordinate at most $B$ and at most four distinct positive values, denote the minimum number of exceptions by $E_B(M)$. If $B<\sqrt{35/3}$, omit $M=213$. In this section $T$ denotes the following triangular number.
```math
z=\lfloor B\rfloor,\qquad T=\binom z2 .
```
Maximizing over targets in the prescribed range admitting exact optimizers gives
```math
\boxed{\displaystyle
\max_{M\le X} E_B(M)=\frac{\sqrt{2X}}{1+2T}+O_B(1).} \tag{1}
```
Removing the restriction on the number of distinct values leaves the same leading term. Thus **a fixed bound on the largest coordinate precludes any constant bound on the number of exceptions, even with unrestricted distinct values.**

| Upper bound on largest coordinate | From $6/\sqrt5$ to below 3 | From 3 to below 4 | From 4 to below 5 | From 5 to below 6 |
|---|---:|---:|---:|---:|
| Limit of the maximum of the minimum number of exceptions divided by $\sqrt{2X}$ | $1/3$ | $1/7$ | $1/13$ | $1/21$ |

### The maximum comes from integer minimum sums with $2h\le k$

Let the minimum sum be an integer $k\ge29$ and put $h=\binom k2-M$. First consider $0\le 2h\le k$. When $2h<k-1$ the [half-integer deficit formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) rules out all nonintegral solutions. At the two boundaries $2h=k-1,k$, taking $h$ twos and $k-2h$ ones leaves exactly one or zero exceptions, respectively.

Why are equal entries impossible when $2h=k-1$? If all entries equal $a$ and $a^2$ is nonintegral, one entry can be decreased slightly while preserving $\Phi$, contradicting minimality of the sum. By [lattice reduction](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md), $2a$ is an integer. Since $a^2$ is integral, $a$ itself is integral. Then $k/a$ copies of $a$ give $2h=k(a-1)$, which cannot equal $k-1$.

For an integral optimizer, let $n_a$ be the multiplicity of the positive value $a$. Then
```math
h=\sum_{a=2}^z \binom a2 n_a,\qquad
n_1=k-2h+\sum_{a=3}^z a(a-2)n_a .
```
If 1 is a mode, there must be at least $h/T$ exceptions. With any other mode all ones are exceptions, numbering at least $k-2h$. Conversely, $h$ twos and $k-2h$ ones give at most $k-2h$ exceptions. To approach the first lower bound, write $h$ as $qT+r$, take $q$ copies of $z$ and $r$ twos, then fill with ones. The entries other than 1 sum to at most $2h$, and the entire optimizer has at most three distinct positive values. Thus uniformly
```math
E_B(M)=\min\{h/T,\ k-2h\}+O_B(1). \tag{2}
```
In particular, for $z=2$ the exact value is $\min(h,k-2h)$. For $z=3$ it is
```math
\min\{\lfloor h/3\rfloor+(h\bmod3),\ k-2h\},
```
because each entry other than 1 contributes only 3 or 1 to the deficit. For example, when $3\le B<4$, [target 1,462](../../reader.html#score/1462) has minimum sum 55 and $h=23$, with at least nine exceptions. [Target 1,686](../../reader.html#score/1686) has minimum sum 59 and $h=25$ and also needs exactly nine.

The two lines intersect at $h=kT/(1+2T)$. The height of the intersection is $k/(1+2T)$.

### Contribution of the remaining cases to the leading term

When the minimum sum is an integer and $L=2h-k>0$, take the largest positive integer $v\equiv k\pmod2$ satisfying $v(v-2)\le L$ and put $r=(L-v(v-2))/2$. Then $0\le r<2v$. Take $r$ copies of $5/2$ and $2v-r$ copies of $1/2$, filling the remainder with twos. The deficit parameter in [half-integer counting formula (2)](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) is exactly $L$, and the corresponding remainder bound ensures feasibility of the sum constraint for $k\ge12$. This takes only $2v=O(\sqrt k)$ exceptions, and the largest coordinate is at most $5/2$. If the largest coordinate is bounded by 2, the [corresponding minimum-exceptions theorem](../proofs/05-values-and-exceptions/largest-coordinate-2-on-integer-plateaus.md) gives the precise leading term $\sqrt{2L}$ as $L\to\infty$.

For a nonintegral minimum sum on a standard lattice, use the construction from the previous section. Since $h\le n-1$ and the remainder has total numerator $m=O(\sqrt{h+1})$, we need at most $O(\sqrt{g(M)})$ exceptions. Positive offsets or negative deficits require only a constant number. Combining this with $g(M)=\sqrt{2M}+O(1)$ gives the upper bound in (1).

Finally we must show that the intersection of the two lines in (2) actually lies in some plateaus. By the [distribution of integer plateau lengths](../../01-bounds/error-distribution.md), when the five fractional parts $`\{k\sqrt d\}`$ are each sufficiently close to 1, the interval with $g(M)=k$ extends more than $k/2$ below $\binom k2$. Fix an open box satisfying this condition. The irrational translation on the five-dimensional unit torus has a dense orbit from every starting point, so the backward translates of this box cover the torus. By compactness finitely many suffice. Thus the gaps between qualifying integers $k$ are uniformly bounded. One can find such a $k$ within a constant distance below $\sqrt{2X}$. Rounding the intersection to the nearest integer gives a target at most $X$ and yields the lower bound in (1).

## 4. Distribution of the number of exceptions under uniform sampling over targets

Use $R(x)$ from the [error distribution](../../01-bounds/error-distribution.md). Sample a target uniformly from $1,\ldots,X$, omitting targets without exact optimizers and the special case excluded above, then let $X\to\infty$. For fixed $y>0$,
```math
\lim_{X\to\infty}\Pr\left(\frac{E_B(M)}{\sqrt{2M}}>y\right)
=\int_{Ty}^{(1-y)/2}R(x)\,dx ,
```
Take the value to be zero when the lower limit exceeds the upper limit. Only integer minimum sums with $2h\le k$ contribute on this scale. By (2), $h/k$ must lie in the interval of integration. Since $h/k=g(M)-(1+\sqrt{1+8M})/2+O(1/k)$, the integral is exactly the probability that the error in the minimum sum lies in this interval.

Let $y\downarrow0$. About **42.9252%** of targets retain a positive value on this scale. For the other **57.0748%** or so, the normalized values concentrate at zero. Their numbers of exceptions need not be bounded by a constant.

## 5. Reproducing two finite results

The first block finds all optimizers for $`M=1\,003`$ and prints the undominated triples in the order largest numerator, number of distinct values, number of exceptions. Run the second block from the project root. It constructs a witness for each $`1\le M\le1\,002`$ and verifies the sum, the sum of the floored pairwise products, the number of distinct values, the largest coordinate and the number of exceptions. The last line reads `OK 1002` on success.

~~~python
from collections import Counter
from math import isqrt
def H(p):return (p-1)**2//4

def cases(p,h):
    def visit(low,odds,left,parts):
        if not left and not odds:
            n,r=divmod(p-sum(parts),2)
            if n>=0 and r==0:yield parts+[2]*n
            return
        for x in range(low,2+isqrt(4*left+3)):
            if x!=2 and x%2<=odds and H(x)<=left:
                yield from visit(x,odds-x%2,left-H(x),parts+[x])
    for o in range(p%2,2+isqrt(4*h+3),2):
        if H(o)<=h:yield from visit(1,o,h-H(o),[])

def metrics(t):
    c=Counter(t)
    return (max(t),len(c),len(t)-max(c.values()))

all_solutions=list(cases(65,21))
assert len(all_solutions)==105
for z in all_solutions:
    assert sum(z)==65 and sum(x*y//2 for i,x in enumerate(z) for y in z[:i])==1003
for z in all_solutions:
    x=metrics(z)
    if not any(metrics(t)!=x and all(a<=b for a,b in zip(metrics(t),x)) for t in all_solutions):
        print(x,sorted(a for a in z if a!=2))
~~~

~~~python
import sys
from fractions import Fraction
from itertools import combinations_with_replacement
from math import isqrt
sys.path.insert(0, "lab")
from math_ai.theory.prices import query, grid, score_of, representative, H, price

def small(m):
    info=query(m)
    unit=grid(info[2])
    if unit is None:
        return representative(info[3])
    d,p=unit
    if d==1 and 2*(H(1,p)-m)>p:
        d,p=4,2*p
    choices=[x for x in range(1,1+isqrt(35*d//3)) if x!=d]
    for b in range(9):
        for z in combinations_with_replacement(choices,b):
            n,r=divmod(p-sum(z),d)
            if r or n<0 or len(set(z))+(n>0)>4:continue
            s=d*n*(n-1)//2+n*sum(z)
            if s+sum(x*y//d for i,x in enumerate(z) for y in z[:i])==m:
                return [(x,d,z.count(x)) for x in set(z)]+([(d,d,n)] if n else [])
    if d==1:
        h=H(1,p)-m
        if p-2*h<=8:return [(2,1,h),(1,1,p-2*h)]
    raise ValueError(m)

for m in range(1,1003):
    z=[(x,d,n) for x,d,n in small(m) if n]
    assert price([((x,d),n) for x,d,n in z])==query(m)[2]
    assert score_of(z)==m and len(z)<=4
    assert sum(n for x,d,n in z)-max(n for x,d,n in z)<=8
    assert max(Fraction(x*x,d) for x,d,n in z)<=Fraction(35,3)
print('OK',m)
~~~

To minimize just the largest coordinate use the [targetwise criterion](smallest-possible-largest-coordinate.md). If the number of distinct values is unrestricted, one can also require [four nearly equal exceptional entries](../proofs/08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md).
