# If exactly three exact optimizers use at most three distinct positive values, how large can the minimum number of exceptions be?

When exactly three optimizers satisfy the restriction, the total count and the minimum number of exceptions attain their maxima at different targets. [Target 3,924,523](../../reader.html#score/3924523) is the first to attain the upper bound **4,682,363,350,856,850,773** on the total. [Target 345,845](../../reader.html#score/345845) is the first for which the smallest number of exceptions among the three optimizers reaches **30**.

Let $N$ count the exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, and let $K_3$ count those using at most three distinct positive values. Ignore permutations and insertion or deletion of zeros. Remove all occurrences of a most frequent positive value. The remaining positive entries are called exceptions.

## Why does the optimizer with the fewest exceptions use numerator 85?

We have $`g(3\,924\,523)=1982\sqrt2`$. The table gives the numerators of the three optimizers, each to be divided by $\sqrt2$. The numerator sum is 3,964 in each row.

| Multiplicity of numerator 2 | Other numerators | Exceptions | Largest numerator |
|---:|---|---:|---:|
| 1,920 | 13 copies of 3 and one 85 | **14** | 85 |
| 1,782 | 73 copies of 5 and 5 of 7 | 78 | 7 |
| 1,926 | 73 copies of 1 and 13 of 3 | 86 | **3** |

Of the three, the optimizer minimizing the largest coordinate has 86 exceptions, while the one with the fewest exceptions includes numerator 85. Moving from the first row to the second reduces the largest numerator from 85 to 7 and adds 64 exceptions.

**How can we check $\Phi$ quickly?** Start with 1,982 copies of numerator 2, giving $`\Phi=1982\times1981=3\,926\,342`$. Replace some of the 2s by $2q$ odd numerators $2a_i+1$, preserving the numerator sum. By the [deficit formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), $\Phi$ decreases by $q(q-1)+\sum_i a_i^2$. The three deficits are, respectively,
```math
\begin{aligned}
 7\times6+13\times1^2+42^2&=1819,\\[0pt]
 39\times38+73\times2^2+5\times3^2&=1819,\\[0pt]
 43\times42+13\times1^2&=1819.
\end{aligned}
```
Thus all three optimizers satisfy $`\Phi=3\,926\,342-1\,819=3\,924\,523`$.

Numerator 85 has a second significance. For any target with $g(M)=p/\sqrt2$, if $K_3\ge3$, we can choose three optimizers meeting the restriction with every numerator at most 85. **The uniform bound 85 is sharp.** If we need only two optimizers when $K_3\ge2$, the sharp constant is 33. See [why a third optimizer may require numerator 85](../proofs/06-restricted-counts/root-2-unique-restricted-optimizer.md).

## The minimum among three optimizers can reach 30 exceptions

Let $R_3$ be the minimum number of exceptions among optimizers satisfying the restriction. As $K_3$ increases from 1 to 3, the upper bounds on $N$ and $R_3$ change as follows.

| $K_3$ | Number of possible values of $N$ | Maximum $N$ | Maximum $R_3$ | First target attaining this number of exceptions |
|---:|---:|---:|---:|---:|
| [1](one-optimizer-with-at-most-three-values.md) | 5 | 1,125 | 14 | [2,713](../../reader.html#score/2713) |
| [2](two-optimizers-with-at-most-three-values.md) | 19 | 10,077,097,301 | 14 | [58,361](../../reader.html#score/58361) |
| 3 | 25 | 4,682,363,350,856,850,773 | **30** | [345,845](../../reader.html#score/345845) |

[Target 345,845](../../reader.html#score/345845) has minimum sum $589\sqrt2$ and 31,332,589,027 exact optimizers. Exactly three satisfy the restriction. Again divide each numerator below by $\sqrt2$.

| Multiplicity of numerator 2 | Other numerators | Exceptions |
|---:|---|---:|
| 483 | 29 copies of 7 and one 9 | 30 |
| 542 | 19 copies of 1 and 25 of 3 | 44 |
| 562 | 43 copies of 1 and one 11 | 44 |

All three satisfy $\Phi=589\times588-487$. The second minimizes the largest numerator, and the first has the fewest exceptions. The third has both a larger maximum numerator and more exceptions than the first.

**Consequently, if $R_3$ is defined and $R_3>14$, then $K_3\ge3$.** For $K_3=3$, only targets with $g(M)=n\sqrt2$ and deficit 487 satisfy $R_3>14$. This follows from the classification below.

## The 25 possible totals when $K_3=3$

Each row occurs infinitely often. The table counts only targets with $K_3=3$. Suppose $g(M)=p/\sqrt d$. Write $p=dn+j$ with $0\le j<d$ and put $h=d\binom n2+nj-M$ for the deficit. The last column bounds $R_3$ from above. Together with the constructions attaining equality, these bounds identify the class of targets for which the minimum number of exceptions is 30.

| Total $N$ | Least $M$ | Occurrences for $M\le10^{12}$ | Parameters $(d,j,h)$ | Upper bound on $R_3$ |
|---:|---:|---:|---|---:|
| 3 | [39](../../reader.html#score/39) | 1,595,446 | $(2,1,3)$, $(3,1,1)$ or $(3,2,1)$ | 4 |
| 6 | [307](../../reader.html#score/307) | 57,010 | $(5,3,1)$ | 3 |
| 11 | [333](../../reader.html#score/333) | 792,807 | $(2,0,9)$ | 2 |
| 27 | [15,767](../../reader.html#score/15767) | 12,284 | $(6,0,1)$ | 6 |
| 119 | [2,233](../../reader.html#score/2233) | 792,691 | $(2,0,23)$ | 4 |
| 155 | [2,231](../../reader.html#score/2231) | 792,679 | $(2,0,25)$ | 2 |
| 620 | [2,719](../../reader.html#score/2719) | 792,583 | $(2,0,37)$ | 2 |
| 1,639 | [3,493](../../reader.html#score/3493) | 792,503 | $(2,0,47)$ | 6 |
| 1,955 | [3,491](../../reader.html#score/3491) | 792,501 | $(2,0,49)$ | 2 |
| 5,297 | [6,911](../../reader.html#score/6911) | 792,412 | $(2,0,61)$ | 2 |
| 6,177 | [6,909](../../reader.html#score/6909) | 792,390 | $(2,0,63)$ | 4 |
| 8,361 | [6,905](../../reader.html#score/6905) | 792,361 | $(2,0,67)$ | 6 |
| 11,206 | [11,059](../../reader.html#score/11059) | 792,326 | $(2,0,71)$ | 14 |
| 19,482 | [12,577](../../reader.html#score/12577) | 792,275 | $(2,0,79)$ | 8 |
| 60,846 | [17,993](../../reader.html#score/17993) | 792,146 | $(2,0,97)$ | 2 |
| 86,486 | [17,987](../../reader.html#score/17987) | 792,120 | $(2,0,103)$ | 12 |
| 168,808 | [19,345](../../reader.html#score/19345) | 792,030 | $(2,0,115)$ | 6 |
| 573,663 | [28,931](../../reader.html#score/28931) | 791,855 | $(2,0,139)$ | 8 |
| 1,009,063 | [39,649](../../reader.html#score/39649) | 791,789 | $(2,0,151)$ | 6 |
| 1,324,988 | [39,643](../../reader.html#score/39643) | 791,720 | $(2,0,157)$ | 2 |
| 3,422,312 | [62,571](../../reader.html#score/62571) | 791,598 | $(2,0,179)$ | 8 |
| 207,751,421 | [135,497](../../reader.html#score/135497) | 790,879 | $(2,0,295)$ | 6 |
| 716,366,896 | [157,669](../../reader.html#score/157669) | 790,603 | $(2,0,337)$ | 2 |
| 31,332,589,027 | [345,845](../../reader.html#score/345845) | 789,713 | $(2,0,487)$ | **30** |
| 4,682,363,350,856,850,773 | [3,924,523](../../reader.html#score/3924523) | 782,744 | $`(2,0,1\,819)`$ | 14 |

Among $M\le10^{12}$ there are **19,079,465 occurrences** of $K_3=3$. Of these, 782,744 attain the maximum in the last row.

## Ruling out all other values

**The five nonintegral lattices.** The [sieve for the five lattices](../proofs/06-restricted-counts/small-restricted-counts-on-five-lattices.md) constructs a fourth optimizer meeting the restriction for all sufficiently large deficits, then counts the remaining cases individually. There are 27 qualifying triples $(d,j,h)$. Apply the [partition formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) to each to compute $N$. Three triples give $N=3$, and the remaining values are all distinct. See the [frequency proof](../proofs/06-restricted-counts/fixed-restricted-counts.md) for the recurrence of each fixed deficit and the program reproducing all three tables.

**An integer $g(M)$ precludes $K_3=3$.** By the [common criterion for integer minimum sums](one-optimizer-with-at-most-three-values.md), at most two optimizers and at least one meet the restriction for deficits up to 5, except at $M=32$, where four do. For deficits of at least 6 we can always construct at least four such optimizers.

**Other cases.** By the [classification at plateau right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md), $K_3$ can be only 0, 1, 2 or 4.

**Why is 30 the sharp bound?** For the 22 odd deficits with $d=2,j=0$, try each possible $q$ in the [equation for the square root of 2](../proofs/06-restricted-counts/root-2-unique-restricted-optimizer.md). Delete all copies of numerator 2 and take the smallest remaining number of entries among the three optimizers. This gives the tabulated bound on $R_3$. If another numerator occurs more often, deleting it instead only reduces the number of exceptions. In the first example with $h=487$, numerator 2 is a mode in all three optimizers. Since later examples add only more 2s, this upper bound is attained.

For the other five triples, use the [construction with numerators 1 and d+1](../04-structure/minimum-number-of-distinct-values.md). In the order $(d,j,h)=(2,1,3),(3,1,1),(3,2,1),(5,3,1),(6,0,1)$, deleting all copies of $d$ leaves $3,4,2,3,6$ entries, respectively. The first three triples share the row with total 3, so the bound in that row is 4.

The following calculation reproduces the bounds for the 22 odd deficits. Write the larger odd numerator as $2a+1$ and the smaller as $2b+1$, with respective multiplicities $u,2q-u$. Since $h$ is odd, $a,b$ have opposite parities. For fixed $q,a,b$, the value of $u$ is uniquely determined by $h-q(q-1)-2qb^2=(a^2-b^2)u$.

~~~python
from math import isqrt
def pairs(h):
    for q in range(1,isqrt(h)+2):
        z=h-q*(q-1)
        for b in range(isqrt(max(0,(z-1)//(2*q)))+1):
            t=z-2*q*b*b
            if t<1:continue
            for a in range(b+1,isqrt(t+b*b)+1,2):
                u,r=divmod(t,a*a-b*b)
                if not r and 0<u<2*q:
                    yield 2*q,2*a+1,u,2*b+1,2*q-u

hs=[9,23,25,37,47,49,61,63,67,71,79,97,103,115,139,151,157,179,295,337,487,1819]
for h in hs:
    rows=list(pairs(h))
    assert len(rows)==3
    print(h,min(t[0] for t in rows))
~~~
