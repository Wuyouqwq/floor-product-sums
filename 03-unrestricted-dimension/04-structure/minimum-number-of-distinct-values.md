# How many distinct positive values must an exact optimizer have?

Let $D(M)$ be the minimum number of distinct positive values among vectors satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Each positive value counts once regardless of its multiplicity. If [no exact optimizer exists](../01-minimum-sum/when-exact-optimizers-do-not-exist.md), that is, if $N(M)=0$, we leave $D(M)$ undefined.

**If $N(M)>0$ and $g(M+1)=g(M)$, then $D(M)\le3$.** Thus any target with $D(M)=4$ must be the right endpoint of a plateau. The assumption $N(M)>0$ is essential. For instance, $`58\,324`$ and $`58\,325`$ lie on the same plateau, but the former has no exact optimizer.

The table counts targets in each range by $D(M)$, listing targets with $N(M)=0$ separately.

| Target range | One | Two | Three | Four | No exact optimizer |
|---|---:|---:|---:|---:|---:|
| 1 to 100 | 22 | 55 | 22 | 1 | 0 |
| 1 to 1,000 | 84 | 643 | 272 | 1 | 0 |
| 1 to 10,000 | 281 | 6,549 | 3,169 | 1 | 0 |
| 1 to 100,000 | 930 | 64,510 | 34,552 | 7 | 1 |
| 1 to 1,000,000 | 2,974 | 632,540 | 364,461 | 24 | 1 |
| 1 to 1,000,000,000,000 | 2,996,873 | 586,732,732,661 | 413,264,243,588 | 25,313 | 1,565 |
| Limiting proportion | 0 | About 57.2% | About 42.8% | 0 | 0 |

Among the first million targets the proportion with $D(M)=2$ still exceeds 63%. We give a rough estimate below that is easy to reproduce. A [more precise calculation](../proofs/05-values-and-exceptions/two-values-limit-law.md) places the limiting proportion **between 57.190972% and 57.191185%**. These statistics concern the minimum number of distinct positive values. Even when three or fewer suffice, [a randomly sampled exact optimizer](../proofs/04-asymptotics-and-sampling/distinct-values-in-random-optimizers.md) may have many more than three.

## 1. Exactly three classes of targets require four distinct positive values

First find the [minimum sum](../01-minimum-sum/minimum-sum-formula.md) $g(M)$. When $g(M)=p/\sqrt d$, write $p=dn+j$, $0\le j<d$, $H_d(p)=d\binom n2+nj$ and $h=H_d(p)-M$. Before using the table, verify that its first column gives the actual minimum sum for the target.

| $g(M)$ | Condition | Structure of the optimizer, with each parenthesized numerator divided by $\sqrt6$ | Least $M$ |
|---|---|---|---:|
| $p/\sqrt6$ | $j=0,\ h=-2,\ p>12$ | $(2,3,3,4)$, remaining numerators 6 | [38](../../reader.html#score/38) |
| $p/\sqrt6$ | $j=3,\ h=-1,\ p>15$ | $(2,3,4)$ or $(2,3,3,3,4)$, remaining numerators 6 | [33,709](../../reader.html#score/33709) |
| $s\sqrt3+14/\sqrt6$ | $s>0$, mixed radicals | $(2,3,3,6)$ plus $s$ copies of $\sqrt3$ | [19,325](../../reader.html#score/19325) |

The three rows give 1, 2 and 1 exact optimizers, respectively. The two smallest targets with $D(M)=4$ are $38$ and $`15\,770`$.

**Why is there no fourth class?** For $M\le381$, check [all real solutions](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) directly. Beyond this range use the [table of equality cases at plateau right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) for positive offsets. No splitting or replacement of the remainder entries reduces the number of distinct positive values below that of the representative vector. Only the mixed radicals in the third row require four values. For zero offset with $h<0$, inspect the representative vectors satisfying $\Phi>H_d(p)$ in the [unified formula](../01-minimum-sum/minimum-sum-formula.md). Only in the first two rows do the remainders contain three distinct positive values. On the same plateau, if $h=-1,j=0$, we can split one numerator $d$ into $3,d-3$. The endpoint table and the [lattice counts](../02-counts-and-inverse-questions/recurring-counts.md) determine the counts and all vectors in the first two rows.

For $h\ge0$ the following construction gives an optimizer with at most three distinct positive values on each lattice.

- If $g(M)=k$ is an integer, write $h=3q+r,\ 0\le r\le2$. Take $q$ copies of 3, $r$ of 2 and $k-3q-2r$ of 1. Since $h\le k-2$, we have $3q+2r\le k$.
- Otherwise take the largest nonnegative integer $a$ satisfying $H_d(da+j)\le h$ and write $u=da+j,\ v=h-H_d(u)$. We need only the following three numerators.
  $`\displaystyle 1^{[u-v]},\qquad (d+1)^{[v]},\qquad d^{[n-a-v]}.`$
  Start with $u$ copies of numerator 1 and merge $v$ of them, each with a numerator $d$, to form $d+1$. Each merger removes just the pair formed by those two numerators, decreasing $\Phi$ by 1. Since $0\le v<u$ and $H_d(u)\ge a-1$, we have $a+v\le h+1\le n$, so all multiplicities are nonnegative.

Thus for $h\ge0$ we can determine $D(M)$ simply by deciding whether one or two distinct positive values suffice, without enumerating all optimizers.

## 2. Deciding whether two distinct positive values suffice

The **--kinds** option of the [minimum sum program](../../lab/math_ai/theory/prices.py) gives an optimizer with the fewest distinct positive values. Run the following from the project root.

~~~powershell
python -B -X utf8 lab/math_ai/theory/prices.py 38 1003 1379 19325 33709 --kinds --minmax
~~~

Minimizing the number of distinct positive values and minimizing the largest coordinate may yield different optimizers. For example, at $M=1379$ the minimum number of distinct positive values is three, but minimizing the largest coordinate requires at least five. [Compare the seven optimizers individually](simultaneous-constraints.md). The following rules apply to $M>381$. For smaller targets we also compare against the entire list of optimizers. For positive offsets we can use the representative vector from the [unified formula](../01-minimum-sum/minimum-sum-formula.md).

### Integer $g(M)=k$

For $h=0$ all positive entries can be 1, and for $2h=k$ they can all be 2. In every other case a single positive value is impossible. Each positive entry must have an integer product with another entry, and on the $1/2$ lattice only integers have integral squares. If all positive entries equal an integer $a$, then $2h=k(a-1)$. Since $h\le k-2$, we get $a\le2$.

If $2h\le k$, take $h$ copies of 2 and $k-2h$ of 1. If $L=2h-k>0$, an optimizer with at most two distinct positive values exists if and only if at least one condition in the following table holds.

| Two positive values | Integer criterion |
|---|---|
| $1,b$ | For some $b\ge3$, $\binom b2$ divides $h$ |
| $2,b$ | For some $b\ge3$, $b(b-2)$ divides $L$ |
| $2,a+1/2$ | There exist $v\ge1,\ a\ge0$ satisfying $L=v(v-2)+2va(a-1)$ |

In the first two rows use $h/\binom b2$ and $L/(b(b-2))$ copies of $b$, respectively. The remainder is nonnegative and in the second row it is even. If all positive entries were integers at least 3, we would have $h\ge k$. Thus these two rows exhaust the integral case. The last row has $2v$ nonintegral entries and the criterion follows from the [half-integer deficit formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md). The sum of the entries other than 2 is at most $L+6<k$, so 2 must occur. The strict inequality follows from $M>H_2(\lfloor\sqrt2 k\rfloor)>k^2/2-\sqrt2 k+3/4$ and $k>28$.

### Other zero-offset cases $g(M)=p/\sqrt d$

For $h=j=0$ one positive value suffices. If $j=0$ and $h>0$ is a multiple of $d$, merging $h/d$ pairs of numerators $d$ gives an optimizer with at most two distinct positive values. There are also [two off-lattice optimizers](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) for $d=2,\ 4\mid p,\ M=H_2(p-1)+3$, each with only two distinct positive values.

It remains to try $v$ copies of numerator $b$, with all other numerators equal to $d$. Put $a=b\bmod d$. Then $a\ne0$ and both of the following conditions are necessary.
```math
va\equiv j\pmod d,\qquad vb\le p,\qquad
v b(b-d)+v(v-1)(a^2\bmod d)=w,\quad w=2dh-j(d-j).
```
This is precisely the [deficit identity](../02-counts-and-inverse-questions/recurring-counts.md). With $v,a$ fixed we need only solve a quadratic equation. From $a^2\bmod d\ge1$ and $b(b-d)\ge-d^2/4$ we obtain
```math
v\le 1+d^2/4+\sqrt{\max(0,w)} .
```
If none of these criteria hold, then $D(M)=3$ except for the targets in Section 1 that require four distinct positive values.

**Why must a lattice optimizer with at most two distinct positive values usually include numerator $d$?** For $d=2$ the [remainder lemma](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) shows that the other numerators sum to strictly less than $p$. For $d=3,5,6,7$ they sum to at most $dh+d(d-1)$. On the $1/\sqrt2$ lattice take the largest total numerator giving a sum strictly below $p/\sqrt d$. Its standard vector gives $`M>p^2/(2d)-\sqrt{2/d}\,p`$, so
```math
dh+d(d-1)<(\sqrt{2d}-d/2)p+d^2/8+d(d-1) \lt p\qquad(p>150).
```
The program below checks smaller $p$. First find the theoretical maximum of $\Phi$ on the corresponding lattice at $T=p/\sqrt d$. If a smaller sum already attains this maximum, $p/\sqrt d$ cannot be the minimum sum for any target. In the remaining cases check every vector that omits numerator $d$ and has at most two distinct numerators.

~~~python
import sys
sys.path.insert(0,'lab')
from math_ai.theory.prices import grid, H, query, score_of
for d in (3,5,6,7):
    for p in range(1,151):
        top=H(d,p)+int(d>5 or (d==5 and p%5==0))+int(d>5 and p%d==0)
        if top<=381:continue
        info=query(top)
        if grid(info[2])!=(d,p):continue
        for a in range(1,p+1):
            if a==d:continue
            for n in range(1,p//a+1):
                r=p-n*a
                for b in (range(a+1,r+1) if r else (p+1,)):
                    if r%b or b==d:continue
                    score=score_of([(a,d,n),(b,d,r//b)])
                    assert score<info[0],(d,p,a,n,b,r//b)
    print(d,'ok')
~~~

## 3. Which numbers of distinct positive values have positive limiting proportions?

Let $w_d(x)$ denote the [plateau counting coefficient for a fixed residue and offset](../../04-computations/plateau-and-mixed-radical-frequencies.md), $J_d(x)$ the [lattice proportion by target](../../01-bounds/error-distribution.md) and $R(x)$ the tail distribution of lengths of plateaus with integer $g$ in the latter article. First consider the extremes $D(M)=1,4$.

```math
\begin{aligned}
\#\{M\le X:D(M)=1\}
&\sim\left(\sum_{d=1,2,3,5,6,7}w_d(0)+\frac{R(1/2)}{\sqrt2}\right)\sqrt X\\[0pt]
&\approx2.99685124\sqrt X,\\[0pt]
\#\{M\le X:D(M)=4\}
&\sim\left(2w_6(0)+w_3(7\sqrt2-9)\right)\sqrt X\\[0pt]
&\approx0.02533304\sqrt X .
\end{aligned}
```

The first formula counts targets with $j=h=0$ and even integers $k$ whose plateaus contain the target with $2h=k$. Joint equidistribution still holds along the even subsequence. When candidate values are close, a plateau with $j=0$ occasionally contains only targets with $h<0$. By the narrow-band estimate in the plateau frequency formula, this affects only the $O(\log X)$ term. The second formula counts the three classes in Section 1 directly.

### At most two distinct positive values on nonintegral lattices

Fix $d>1$. If $j=0,\ d\mid h$, at most two distinct positive values suffice. The total numerator residue $j$ divides the targets asymptotically equally among $d$ classes. Within each plateau the deficit $h$ further divides them asymptotically equally among $d$ classes modulo $d$. Thus this case contributes $J_d(0)/d^2$ to the total proportion. For the first division apply [joint equidistribution](../../04-computations/plateau-and-mixed-radical-frequencies.md) separately along each $p=dn+j$. The limiting distribution of the plateau length divided by $p$ is independent of $j$. Then sum with weights $p$. In the second division the error on each plateau is at most one term.

The proportion of remaining targets admitting an optimizer with two distinct positive values tends to zero. Indeed, for deficits at most $H$ the case $a\ne0$ in Section 2 gives $v=O_d(\sqrt H)$ and $b=O_d(1+\sqrt{H/v})$, leaving only $O_d(H^{3/4})$ choices after summation. Taking $H=O(\sqrt X)$ and allowing for $O(\sqrt X)$ plateaus gives only $O(X^{7/8})$ targets. The special off-lattice optimizers contribute at most a constant number of targets per plateau.

### At most two distinct positive values when $g(M)$ is an integer

For $2h\le k$ at most two distinct positive values suffice. In the remaining cases the half-integer criterion again allows only $O(H^{3/4})$ choices for $v,a$. Both divisibility tests for integral vectors must be retained. Define two densities.

- $U$ is the limiting proportion of positive integers divisible by none of the numbers $\binom b2,\ b\ge3$.
- $V$ is the limiting proportion of positive integers divisible by none of the numbers $b(b-2),\ b\ge3$.

The proportion failing both tests is $UV$. First truncate $b$ at a fixed $B$ so that only finitely many moduli occur. The integer matrix of $(k,h)\mapsto(h,2h-k)$ has determinant 1, hence the map is bijective modulo every integer. Joint equidistribution still holds in each residue class of $k$. Within each plateau $h$ runs through a consecutive interval of integers, so counts for different residues differ by at most 1. Thus even under $2h>k$, the residues of $h$ and $L$ remain independent and uniform. When we remove the truncation, the omitted reciprocal sums are $2/B$ and $(1/(B-1)+1/B)/2$, respectively. On each plateau the count of positive multiples is at most the upper limit divided by the modulus. Thus the truncation error tends to zero as $B\to\infty$.

Combining the contributions gives
```math
\boxed{\displaystyle
\lim_{X\to\infty}\frac{\#\{M\le X:D(M)=2\}}X
=J_1(0)-J_1(1/2)UV+\sum_{d=2,3,5,6,7}\frac{J_d(0)}{d^2}.}
```
There are also only $O(\sqrt X)$ targets with $N(M)=0$, so the limiting proportion with $D(M)=3$ is 1 minus the preceding expression.

## 4. Reproducing the proportions and the small table

Let $S$ be a set of forbidden divisors and choose any prime factor $p$ of a member. If the sampled integer is indivisible by $p$, retain only members of $S$ coprime to $p$. If it is divisible by $p$, divide out one factor $p$ and replace each $s$ by $s/\gcd(s,p)$. Recursion thus gives the exact proportion for any finite truncation. We display the numerical results in floating point and apply conservative corrections using the two tail sums above. At $B=400$ the resulting interval runs approximately from $0.57189127$ to $0.57213908$.

~~~python
from math import sqrt, prod, gcd,isqrt
from functools import lru_cache
def shrink(s):
    a=[]
    for t in sorted(set(s)):
        if all(t%b for b in a):a.append(t)
    return tuple(a)

@lru_cache(None)
def avoid(s):
    if not s:return 1.
    if s[0]==1:return 0.
    p=next((a for a in (2,3,5,7,11,13,17,19,23) if any(t%a==0 for t in s)),0)
    if not p:p=next((a for a in range(2,isqrt(s[0])+1) if s[0]%a==0),s[0])
    left=tuple(x for x in s if x%p)
    right=shrink(x//gcd(x,p) for x in s)
    return ((p-1)*avoid(left)+avoid(right))/p

S=(1,2,3,5,6,7)
def w(d,x=0):
    u=sqrt(d)/2+x/sqrt(d)
    return sqrt(2/d)*prod(min(1,max(0,1+e/2-u*sqrt(e))) for e in S if e!=d)
print("one",sum(w(d) for d in S)+sqrt(2)/2*prod(min(1,1+e/2-sqrt(e)) for e in S[1:]))
print("four",2*w(6)+w(3,7*sqrt(2)-9))
a={d:(sqrt(d)-1)/2 for d in S}
c=sqrt(2)-.5
def J(d,x=0):
    cuts=sorted(set([max(x,a[d]),c]+[v for v in a.values() if v>max(x,a[d])]))
    tot=0
    for l,r in zip(cuts,cuts[1:]):
        p=[1]
        for e in S:
            if e!=d and a[e]<=l:
                z=1+sqrt(e)*(a[e]-l)
                p=[x*z-y*sqrt(e) for x,y in zip(p+[0],[0]+p)]
        tot+=sum(v*(r-l)**(i+1)/(i+1) for i,v in enumerate(p))
    return tot*sqrt(d)
p0=J(1)+sum(J(d)/(d*d)for d in S[1:])
print("aim",p0,J(1,.5))
for B in (100,200,400):
    U=avoid(shrink(b*(b-1)//2 for b in range(3,B+1)))
    V=avoid(shrink(b*(b-2)for b in range(3,B+1)))
    print(B,U,V,p0-J(1,.5)*U*V,p0-J(1,.5)*(U-2/B)*(V-(1/(B-1)+1/B)/2))
    avoid.cache_clear()
~~~

See the [joint statistics for the three quantities](../../04-computations/simultaneous-minima.md) for $M\le10^{12}$. Run the following code from the project root to reproduce the first five rows of the opening table. Only one query per plateau is needed.

~~~python
import sys
from collections import Counter
sys.path.insert(0,'lab')
from math_ai.theory.prices import query, simple_witness
z=Counter()
for m in range(1,1000001):
    if m==1 or m>info[1]:
        info=query(m)
    s=simple_witness(m,info)
    z[len(s) if s else 0]+=1
    if m in (100,1000,10000,100000,1000000):print(m,z)
~~~

[Structure of optimizers](positive-coordinate-values.md) · [Joint optimization of the three quantities](simultaneous-constraints.md) · [Conjectures and progress](../../conjectures-and-results.md)
