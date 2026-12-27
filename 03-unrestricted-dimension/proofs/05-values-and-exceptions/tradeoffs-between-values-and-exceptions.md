# How many minimal points can the numbers of distinct positive values and exceptions form among exact optimizers?

For a given target $M$ consider only exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Remove the zeros and write $d$ for the number of distinct positive values. Then remove all occurrences of a mode and write $e$ for the number of remaining entries. If no other optimizer has both statistics at most the corresponding entries of $(d,e)$ with at least one strictly smaller, call $(d,e)$ a **minimal point**. Count each minimal point once and denote their number by $L(M)$.

**Each target has at most three minimal points, and in the limit a majority of targets have three.** The first target with two minimal points is [39](../../../reader.html#score/39), and the first with three is [514](../../../reader.html#score/514). Target [842](../../../reader.html#score/842) illustrates a different case. Increasing the cap on distinct positive values from 2 to 3 leaves the minimum number of exceptions unchanged. It drops only when the cap reaches 4, so there are just two minimal points.

| Target | Minimal points, with the number of distinct positive values first and the number of exceptions second |
|---:|---|
|39|$(2,3),(3,2)$|
|514|$(2,5),(3,4),(4,3)$|
|842|$(2,4),(4,3)$|

Write $`N_i(X)=\#\{M\le X:L(M)=i\}`$. Omit targets without an exact optimizer. We use three previously established constants.

- $P$ is the [limiting proportion of targets covered with at most two distinct positive values](two-values-limit-law.md), with $0.57190972<P<0.57191185$.
- $A$ is the [leading coefficient for at most three distinct positive values and at most three exceptions](three-values-coverage-increments.md), denoted there by $A_3\approx6.256552$.
- $C$ is the [leading coefficient for simultaneous attainment of both minima](simultaneous-minima.md), denoted there by $`C_2^*+C_3^*`$, with $2.96018<C<2.96084$.

**Theorem 1.** Put $Z=X/\sqrt{\log X}$. As $X\to\infty$,
```math
\boxed{\begin{aligned}
 N_1(X)&=C Z+o(Z),\\[0pt]
 N_2(X)&=(1-P)X+(A-2C)Z+o(Z),\\[0pt]
 N_3(X)&=P X-(A-C)Z+o(Z).
\end{aligned}}\tag{1}
```
Both correction coefficients are strictly positive,
```math
 0.33488 \lt A-2C<0.33619,\qquad
 3.29571 \lt A-C<3.29638.
```
Thus $N_2(X)/X$ eventually approaches approximately $`42.81\%`$ from above, and $N_3(X)/X$ eventually approaches approximately $`57.19\%`$ from below. We assert no monotonicity and give no threshold beyond which three points form a majority. To verify the bounds, use the [rational arithmetic program at the end of the article on simultaneous minima](simultaneous-minima.md) and bound $A-iC$ below by $`\mathrm{sum}(a)-i\,\mathrm{sum}(\mathrm{high})`$ and above by $`\mathrm{sum}(b)-i\,\mathrm{sum}(\mathrm{low})`$ for $i=1,2$.

**Theorem 2.** Consider targets like 842, for which the first coordinates of the minimal points are exactly 2 and 4. Let $G(X)$ count such targets up to $X$. Then
```math
 \boxed{\displaystyle
 X^{3/4}\frac{(\log X)^{1/8}}{(\log\log X)^{3/2}}
 \ll G(X)\ll X^{19/22}.}\tag{2}
```
For any fixed integer $v\ge4$ there are $\asymp_v X^{3/4}$ targets whose minimal points are exactly $(2,v),(4,3)$. Combining all $v$ gives a count of strictly higher order than for any single fixed $v$. Equation (2) leaves the precise order of $G(X)$ open.

The first three sections prove Theorem 1 and give small numerical tables. Sections 4 and 5 prove the lower and upper bounds in Theorem 2, respectively.

## 1. A pointwise criterion using the first coordinates

Write $D,E$ for the separately minimized numbers of distinct positive values and exceptions, respectively, and $D_E$ for the fewest distinct positive values needed to attain $E$. Let $R_i$ be the minimum number of exceptions with at most $i$ distinct positive values, taking $+\infty$ if no such optimizer exists. Reading $R_1,R_2,\ldots$ from left to right, the indices of the first finite value and each subsequent strict decrease are exactly the first coordinates of the minimal points.

By [Attaining the minimum number of exceptions with at most four distinct positive values](four-values-suffice-for-minimum-exceptions.md), $R_4=E$ and hence $D_E\le4$. If $D=1$ we already have $E=0$ simultaneously. In every other case the only possible first coordinates are $2,3,4$, so $L\le3$. The following comparisons suffice to decide each case.

| Condition | Minimal points |
|---|---|
| $D=D_E$ | $(D,E)$ |
| $D_E=D+1$ | $(D,R_D),(D_E,E)$ |
| $D=2,\ D_E=4,\ R_2=R_3$ | $(2,R_2),(4,E)$ |
| $D=2,\ D_E=4,\ R_2>R_3$ | $(2,R_2),(3,R_3),(4,E)$ |

The third row gives precisely the targets counted by $G$. Knowing $D_E-D$ alone does not determine the number of points. For example, when $D_E-D=2$ either of the last two rows is possible.

### Two examples on integer plateaus

The minimum sums for targets 514 and 842 are 33 and 42, with deficits $\binom{33}2-514=14$ and $\binom{42}2-842=19$, respectively. Both plateaus satisfy $2h-k<-1$, so the [classification of half-integer deficits](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) allows only integers. Merging $b$ ones into a single entry $b$ reduces the objective by $T_b=\binom b2$. Hence the sum of entries other than 1 is at most $2h$, leaving at least $k-2h=5,4$ ones, respectively. If there are at most 3 exceptions, the removed value must be 1.

|Target|Exactly two distinct positive values|Exactly three distinct positive values|Exactly four distinct positive values|
|---:|---|---|---|
|514|14 copies of 2|Two copies of 4 and two of 2|2, 3, 5|
|842|19 copies of 2|Cannot reduce the number of exceptions to 3|3, 4, 5|

In every entry of the table fill out the sum with ones. For exactly two distinct positive values it suffices to check $T_b\mid h$. In both cases only $b=2$ works, and the mode is 2. At the other extreme look for sums of at most three terms from $1,3,6,10,15$ giving $14,19$. The only possibility for 14 is $1+3+10$. For 19 the choices are $1+3+15$ and $3+6+10$. All require three different numbers. This proves both lists of minimal points.

### Recomputing the counts for targets up to one million

Impose successive caps on the number of distinct positive values and find the corresponding minimum numbers of exceptions. Ignore infinite values from infeasible cases. The number of distinct remaining values is the number of minimal points. The last column counts only targets like 842, for which the first coordinates of the minimal points are exactly 2 and 4. They are also included in the column for two points.

| Upper limit | No exact optimizer | One point | Two points | Three points | First coordinates 2 and 4 |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 0 | 724 | 263 | 13 | 1 |
| 10,000 | 0 | 5,690 | 3,945 | 365 | 4 |
| 100,000 | 1 | 45,728 | 49,531 | 4,740 | 126 |
| 1,000,000 | 1 | 384,038 | 549,764 | 66,197 | 3,209 |

~~~python
import sys
from collections import Counter
sys.path.insert(0,"lab")
from math_ai.frontier.compare_unrestricted import records
from math_ai.theory.prices import FAMILIES
from math_ai.theory.choices import choices, exceptions

stats=Counter()
skip=0
start=1
for _,_,i,n,end in records(10**6):
    f=FAMILIES[i]
    info=(start,end,f.cost(n),[(f,n)])
    for m in range(start,min(10**6,end)+1):
        pairs,picks=choices(m,info)
        r=[exceptions(g) if g else None for g in picks]
        k=len(set(r)-{None})
        stats[k]+=1
        if k==2 and r[1] is not None and r[1]==r[2]>r[3]:
            skip+=1
        if m in (10**3,10**4,10**5,10**6):
            print(m,*(stats[t] for t in (0,1,2,3)),skip)
    start=end+1
~~~

## 2. Why the corrections for two and three points have opposite signs

By Section 1 of the [square-root bound with at most three distinct positive values](maximum-exception-count.md), whenever $M\le X$ and $R_3<\infty$ we have $R_3\ll X^{1/4}$. Indeed, for a nonnegative deficit $h=O(\sqrt X)$ the construction requires only $O(\sqrt{1+h})$ exceptions, and in the remaining cases a constant number suffices. Thus when $R_2=R_3<\infty$ an optimizer with at most two distinct positive values achieves the same upper bound on exceptions. Substituting into the [uniform counting bound with at most two distinct positive values](two-values-coverage.md) gives
```math
 \#\{M\le X:R_2=R_3<\infty\}\ll X^{3/4}\sqrt{X^{1/4}}=X^{7/8}.
 \tag{3}
```

This crude bound is already $o(Z)$, enough for Theorem 1. Section 5 improves the exponent $7/8$ to $19/22$. For now use the estimate $`\#\{M\le X:D\le2\}=PX+O(X/\log X)`$ from Section 3. We also have
```math
\begin{aligned}
 \#\{D_E\le3\}&=AZ+o(Z),\\[0pt]
 \#\{D=D_E\}&=CZ+o(Z).
\end{aligned}
```
For the first equality, when $E\le3$ the condition $D_E\le3$ is equivalent to the existence of an optimizer satisfying both caps, and there are only $O(\sqrt X)$ targets with $E>3$. The second count is precisely $N_1(X)$.

Subtracting yields the number with $D<D_E\le3$ minus the number with $D=D_E=4$. The latter is only $O(\sqrt X)$, while the former requires $(D,D_E)=(2,3)$. Thus
```math
 \#\{D=2,\ D_E=3\}=(A-C)Z+o(Z).
```
From the targets with $D\le2$ remove this set, then the cases $D_E\le2$ and the row of the table with first coordinates exactly 2 and 4. The remaining count is precisely $N_3$. Apart from $E>3$, the cases in the first of these last two exclusions all satisfy $R_2\le3$ and number $O(X^{3/4})$ in total. The other exclusion is negligible by (3). This proves the formula for $N_3$. Since only $O(\sqrt X)$ targets lack an exact optimizer, subtraction gives $N_2$.

Two immediate consequences follow. Sample uniformly from the targets in $1\le M\le X$ that admit an exact optimizer. Weighting the counts in (1) by the number of points gives
```math
 \mathbb E L=\frac{N_1+2N_2+3N_3}{N_1+N_2+N_3}
 =2+P-\frac A{\sqrt{\log X}}+o(1/\sqrt{\log X}).
```
If instead we sample uniformly from targets with exactly two minimal points, the probability that their first coordinates are 2 and 3 is asymptotic to
```math
 \frac{A-C}{(1-P)\sqrt{\log X}} .
```
Among the remaining targets with two minimal points, the first coordinates are almost always 3 and 4.

## 3. An error estimate for the proportion covered with at most two distinct positive values

Let $`\mathcal D=\{2,3,5,6,7\}`$. Use $J_d(x)$ from [Section 3 of the classification by number of distinct positive values](../../04-structure/minimum-number-of-distinct-values.md), along with the density $U$ of integers avoiding all multiples of $T_b,\ b\ge3$ and the density $V$ of those avoiding all multiples of $b(b-2),\ b\ge3$. Then
```math
 P=J_1(0)-J_1(1/2)UV+\sum_{d\in\mathcal D} J_d(0)/d^2 .
```
That article reduces the existence criterion for an exact optimizer with at most two distinct positive values to $p\equiv0\bmod d,\ d\mid h$ on noninteger plateaus and to $T_b\mid h$ or $b(b-2)\mid 2h-k$ on the large-deficit part $2h>k$ of integer plateaus. These reductions affect only $O(X^{7/8})$ terms in all. Equation (11) in [Section 5 of the count for two exceptions](minimum-two-exceptions.md) already gives a power saving for the sum of plateau lengths in a fixed residue class. We need only handle the error for growing moduli on the large-deficit part of integer plateaus.

Take $B=\lfloor(\log X)/10000\rfloor$ and truncate both families of divisibility tests at $b\le B$. Count positive multiples on each plateau. The resulting loss and the tail of the density times $X$ are both $O(X/B)$. All truncated conditions can be expressed using the single modulus
```math
 q=\operatorname{lcm}(1,2,\ldots,B)^2\le 2^{8B}\le X^{1/1000}.
```
Here the ratio of the least common multiples up to $n$ and up to $2n$, larger divided by smaller, divides $\binom{2n}n$. Indeed, every newly occurring prime power lies in $(n,2n]$, and its prime base occurs at least once in the binomial coefficient. Round $B$ up to a power of 2 and multiply the successive bounds.

We verify that the total length of the large-deficit parts is still shared equally among $k\bmod q$ with a sufficiently small error. Denote the length of this part of the plateau by $Y_k$. Summing over $k\le\sqrt{2X}$, truncating the final plateau costs only $O(\sqrt X)$. Take $d=1,\ x=1/2$ in the proof of (11) of the count for two exceptions to get
```math
 Y_k=k\left(\min\left(1,\min_{e\in\mathcal D}
  \left(\frac{\sqrt e-1}{2}+\frac{\{k\sqrt e\}}{\sqrt e}\right)\right)
       -\frac12\right)_++O(1).
```
The positive part in parentheses is an integral of box indicators over the threshold. Along $k\equiv r\bmod q$, for any initial segment of $N\ll\sqrt X/q$ terms and integer frequencies $`0<\|a\|_\infty\le H=\lfloor X^{1/1000}\rfloor`$, we have
```math
 \left\|q\sum_{e\in\mathcal D} a_e\sqrt e\right\|_{\mathbb R/\mathbb Z}
 \gg(qH)^{-15}.
```
The reason is the same as in the original proof. Subtract the nearest integer from the algebraic integer and take the norm in the degree-16 field $\mathbb Q(\sqrt2,\sqrt3,\sqrt5,\sqrt7)$. Each of the other 15 conjugates has absolute value $O(qH)$, and the norm is a nonzero integer. Thus the corresponding geometric sum is $O((qH)^{15})$. The error between the box count and the volume times $N$ is uniformly
```math
 O\big(NH^{-1/2}+H^5(qH)^{15}\big).
```
For example, move each side outwards and inwards on the circle by $H^{-1/2}$ and convolve with the five-dimensional product Fejér kernel. The integral of a single kernel $\frac1H(\sin\pi Hx/\sin\pi x)^2$ at distances greater than $H^{-1/2}$ from zero is $O(H^{-1/2})$. This gives upper and lower bounds for the original indicator, with Fourier coefficients of absolute value at most 1. Treat empty and full-circle sides as constants.

Apply partial summation in $k$, integrate over the threshold and sum the absolute errors over the $q$ residue classes to obtain
```math
 \sum_{r\bmod q}\left|
 \sum_{\substack{k\le\sqrt{2X}\\k\equiv r\ (q)}}Y_k
       -\frac{J_1(1/2)X}{q}\right|
 \ll XH^{-1/2}+q\sqrt X\{1+H^5(qH)^{15}\}\ll X^{1-1/2000}.
```
Here the sum of $k$ in each class differs from $X/q$ by $O(\sqrt X)$. Within each plateau the counts in different residue classes of $h$ differ by at most one, so imposing any condition modulo $q$ costs only an additional $O(q\sqrt X)$. Since $(k,h)\mapsto(h,2h-k)$ is a bijection modulo $q$, the two avoidance probabilities multiply. Combining the errors gives
```math
 \#\{M\le X:D(M)\le2\}=PX+O(X/\log X).
```

### Checking targets up to 842

Enumerate the exact optimizers target by target and verify their number with an independent [counting program](../../../lab/math_ai/theory/counts.py). Check each sum and sum of floored pairwise products and test for duplicates. For the lattice corresponding to $p/\sqrt d$, add numerators in nondecreasing order, decreasing the remaining allowance according to
```math
 p^2-2dM=\sum_i b_i^2+2\sum_{i \lt j}(b_i b_j\bmod d)
```
If the next numerator is $b$ and the remaining numerator sum is $u$ including this one, the sum of squares alone is at least $bu$. We use this only for early pruning. For minimum sums off the lattices use the representative vector at the right endpoint of the plateau. Target 631 also requires [the other equality case](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md).

|Range|Total exact optimizers|One point|Two points|Three points|
|---:|---:|---:|---:|---:|
|1 to 381|1,454|311|70|0|
|1 to 514|2,523|408|105|1|
|1 to 842|6,800|627|208|7|

Run the following Python program from the project root. The final line displays, in order, the first seven targets with more than one minimal point, all targets with exactly three minimal points, and all targets whose minimal points have first coordinates exactly 2 and 4.

~~~python
import sys
from collections import Counter
from fractions import Fraction
sys.path[:0]=['lab','lab/docs']
from build_reader import small_table
from math_ai.theory.prices import query,grid,H,pair,price
from itertools import combinations
from math_ai.theory.counts import count
table=small_table()
def unpack(m):
    if m<382:
        for vec,d in table[m][2]:
            yield [(a,d) for a in vec] if d else vec
        return
    info=query(m)
    unit=grid(info[2])
    if not unit:
        if m==631:yield [(6,12)]*18+[(4,12)]*4+[(3,12)]
        for f,n in info[-1][:1]:
            yield [x for x,c in f.parts(n) for _ in range(c)]
        return
    d,p=unit
    if d==1 and 2*(H(d,p)-m)-p>=-1:d,p=4,2*p
    if d==2 and p%4==0 and m==H(2,p-1)+3:d,p=8,2*p
    def rec(v,u,r):
        if u==0:
            if not r:yield [(a,d) for a in v]
            return
        for b in range(v[-1] if v else 1,u+1):
            if b*u>r:break
            y=r-b*b-2*sum(a*b%d for a in v)
            if y>=0:yield from rec(v+(b,),u-b,y)
    yield from rec((),p,p*p-2*d*m)
def front(m):
    w={}
    n=0
    cost=query(m)[2]
    seen=set()
    for vec in unpack(m):
        assert sum(pair(a,b) for a,b in combinations(vec,2))==m
        assert price(Counter(vec).items())==cost
        c=Counter(Fraction(a*a,d) for a,d in vec)
        seen.add(tuple(sorted(c.items())))
        w[len(c),len(vec)-max(c.values())]=Counter(vec)
        n+=1
    assert n==len(seen)==count(m),(m,n,count(m),query(m))
    best=10**9
    h={}
    for d,e in sorted(w):
        if e<best:
            best=e
            h[d,e]=w[d,e]
    return h

both=[]
full=[]
jump=[]
dist=Counter()
tot=0
for m in range(1,843):
    w=front(m)
    dist[len(w)]+=1
    tot+=count(m)
    if len(w)==3:full.append(m)
    if len(w)>1:both.append(m)
    if len(w)==2 and [d for d,e in w]==[2,4]:jump.append(m)
    if m in (381,514,842): print(m,tot,dist,w)
print(both[:7],full,jump)
assert both[:7]==[39,62,68,74,86,87,101]
assert full==[514,581,616,652,689,766,806] and jump==[842]
assert tot==6800 and dist=={1:627,2:208,3:7}
~~~

## 4. Counting targets for which the minimum number of exceptions stays constant as the cap on distinct positive values rises from 2 to 3

### 1. Prescribing any integer $v\ge4$ as the number of exceptions with exactly two distinct positive values

Let $T=\sqrt X$. Take an integer $T/2\le k\le T$ and put
```math
 h=v T_b,\qquad M=T_k-h,\qquad 2\le b\le\frac1{5}\sqrt{T/v}.
```
Then $h<k/6$, so by [Section 3 of the coverage count with at most two distinct positive values](two-values-coverage.md) the minimum sum for large $T$ must be $k$. Since $2h-k<-1$, all optimizers are integral. Use $v$ copies of $b$ and fill the rest with ones, giving $(2,v)$. Every optimizer contains at least $k-2h$ ones, more than all other entries combined. By the theorem on three triangular numbers we can always use three entries and fill the sum with ones, since the three entries sum to $O(\sqrt h)$.

Thus to obtain exactly the minimal points $(2,v),(4,3)$, it suffices to rule out the following for all $m,n\ge1,\ m+n<v$,
```math
 h=mT_a+nT_c,\qquad
 v(2b-1)^2-(v-m-n)=m(2a-1)^2+n(2c-1)^2 . \tag{4}
```
The two equations are equivalent. They also cover a single exceptional value if we allow $a=c$ or pad with $T_1=0$.

Fix $v$. For each pair $m,n$ choose a distinct prime $p\equiv-1\bmod 8v(v-m-n)mn$, possible by the prime number theorem for a fixed modulus. By quadratic reciprocity both $v(v-m-n)$ and $mn$ are nonzero squares modulo $p$, while $-mn$ is a nonsquare. Thus the left-hand side of (4) has two simple roots in $b$ modulo $p$. Choose one and avoid its unique lift modulo $p^2$ to make the exponent of $p$ on the left exactly one. On the right divisibility by $p$ forces both coordinates to be divisible by $p$, hence the right-hand side is divisible by $p^2$. The Chinese remainder theorem selects a single fixed arithmetic progression of $b$ satisfying all these conditions, giving $\gg_v X^{3/4}$ distinct targets. The count for $R_2\le v$ gives the matching upper bound.

### 2. Allowing $v$ to grow as well

We now strengthen this to the lower bound in (2). Let
```math
 V=\left\lfloor\frac{(\log X)^{1/4}}{(\log\log X)^3}\right\rfloor,
 \qquad B=\left\lfloor\frac15\sqrt{T/V}\right\rfloor,
 \qquad V/2 \lt v\le V,\quad 2\le b\le B .
```
We will retain $\gg V$ values of $v$ such that for each $v$ only $o(B)$ values of $b$ fail to exclude (4) simultaneously for all multiplicity pairs. The remaining $h$ are distinct. Indeed, if $vT_b=v'T_{b'}$ with $v>v'$, splitting $v'$ as $1+(v'-1)$ would contradict the exclusion of (4). Different $k$ give different minimum sums. Hence the target count is at least a constant times $TVB\asymp X^{3/4}\sqrt V$.

For fixed $v,m,n$ put $s=m+n$ and let $\chi,\psi$ be the real quadratic characters associated to $v(v-s),-mn$, respectively. More precisely, take the Kronecker character of the fundamental discriminant for the squarefree part, using the identically 1 character for a positive square. These characters and their product all have period $O(V^4)$. Both $\psi,\chi\psi$ are nonprincipal since at $-1$ they take the value $-1$.

Take $\sigma=1+1/\log B$. For now assume
```math
 L(\sigma,\chi)\ge(\log V)^{-5}. \tag{5}
```
For $p\le B^{1/16}$ with $p\nmid 2v(v-s)mn$ and $\psi(p)=-1$, forbid the exponent of $p$ on the left of (4) from being 1. By lifting simple roots the forbidden proportion modulo $p^2$ is
```math
 \eta_p=\frac{p-1}{2p^2}(1+\chi(p))(1-\psi(p)).
```
This vanishes automatically when $\psi(p)=1$. As in the [short sieve in Section 3 of the count for two exceptions](minimum-two-exceptions.md), the number of surviving $b$ is
```math
 \ll B\prod_p(1-\eta_p)
```
More explicitly, the denominator in that sieve is $\sum_{d\le B^{1/4}}\prod_{p\mid d}\eta_p/(1-\eta_p)$, summed over squarefree products of the primes used. It is at least one third of the full product since after normalization the expectation of $\log d$ is at most $2\sum_{p\le B^{1/16}}(\log p)/p\le(\log B)/8+O(1)$.

For any real character $\xi$ the absolutely convergent Euler product and estimates for reciprocal primes give
```math
 \sum_{p\le B^{1/16}}\frac{\xi(p)}p=\log L(\sigma,\xi)+O(1).
```
The error is uniform. The higher prime powers are summable, the error up to the cutoff is at most $(\log B)^{-1}\sum_{p\le B^{1/16}}(\log p)/p$, and partial summation using $\pi(x)\ll x/\log x$ bounds the remaining error by a constant. For a nonprincipal character of period $q$, summing by complete periods gives $L(\sigma,\xi)\ll1+\log q$. Omitting the primes $p\mid Q=2v(v-s)mn$ costs at most
```math
 2\sum_{p\mid Q}1/p\le 2\log\log V+O(1),
```
since $\prod_{p\mid Q}(1-1/p)^{-1}\le\zeta(2)\sum_{d\mid Q}1/d\ll\log V$. Expanding $\eta_p$ gives
```math
\begin{aligned}
 \sum_p\eta_p
 &\ge \tfrac12\log
 \frac{\zeta(\sigma)L(\sigma,\chi)}
 {L(\sigma,\psi)L(\sigma,\chi\psi)}
       -2\log\log V-O(1)\\[0pt]
 &\ge\tfrac12\log\log B-\tfrac{11}2\log\log V-O(1).
\end{aligned}
```
Thus for each pair satisfying (5), at most $O(B(\log V)^{11/2}/\sqrt{\log B})$ values of $b$ can satisfy (4). Even after multiplication by $V^2$ this is $o(B)$.

### 3. One possibly small character L-value

We still need to ensure (5) simultaneously. We use only periodicity and Euler products. Write $l=\log V$ and $\sigma'=1+l^{-8}$. For a nonprincipal character of period $q\ll V^4$ and $1<z\le2$ we have $|L'(z,\xi)|\ll l^2$. Indeed, take absolute values for the first $q$ terms and use partial summation for the tail with partial sums at most $q$ in absolute value. Thus if (5) fails, at $\sigma'$ we still have $L(\sigma',\chi)\ll l^{-5}$.

There is at most one such primitive quadratic character. If there were two distinct ones $\chi_1,\chi_2$, their product would be nonprincipal with period at most the product of their periods. Termwise nonnegativity of the logarithm of the Euler product gives
```math
 1\le\zeta(\sigma')L(\sigma',\chi_1)L(\sigma',\chi_2)
                         L(\sigma',\chi_1\chi_2)
    \ll l^{8-5-5+1}=l^{-1}.
```
Nonnegativity follows from $(1+\chi_1(p)^a)(1+\chi_2(p)^a)\ge0$ at each prime power. This is a contradiction.

Finally restrict to squarefree $v$. If an exceptional character exists, let $D>1$ be its associated positive squarefree integer. If the squarefree part of $v(v-s)$ is $D$, then the squarefree part of $v-s$ must be $Dv/(v,D)^2$. Since $v-s<v$,
```math
 (v,D)>\sqrt D .
```
Among all integers $V/2<v\le V$ the proportion satisfying this inequality is at most $1/2+o(1)$, uniformly in $D$. Indeed, for large $D$ count multiples for all $g\mid D,\ g>\sqrt D$. Each $g$ has at most $V/g$ multiples, giving a proportion at most $2\tau(D)/\sqrt D=o(1)$. For each of the finitely many remaining $D$, over a complete period the primes $p\mid D$ divide $v$ independently with probabilities $1/p$. Increasing each probability to $1/2$ can only make the event more frequent. Then each divisor and its complementary divisor are equally likely, giving proportion exactly one half.

The proportion of nonsquarefree $v$ is at most $\sum_{p}p^{-2}+o(1)<1/2$. The final inequality follows from $1/4+1/9+1/25+1/49+\int_3^\infty(2x+1)^{-2}dx<1/2$. After removing both sets, a positive proportion of $v$ remains for which (5) holds for every $m+n<v$. This proves the lower bound.

## 5. Using two exceptional values to improve the upper bound for first coordinates exactly 2 and 4

To make the exponents easy to check, write
```math
 T=\sqrt X=J^{44}.
```
In this section $J$ serves only as a scale parameter. Remove the $O(T)$ boundary targets, including positive offsets, negative deficits, off-lattice exceptions and $D=1$. As in [Section 1 of the coverage count with at most two distinct positive values](two-values-coverage.md), take an optimizer attaining $R_2$. Write it as $u$ copies of numerator $d$ and $v$ copies of numerator $b$, all divided by $\sqrt d$, where $1\le d\le7$. Set
```math
 p=du+vb,\quad R=b^2\bmod d,\quad
 w=2d\left(\frac{p(p-d)}{2d}-M\right)
   =v b(b-d)+v(v-1)R=P_d(v,b).
```
We have $p=O(T)$ and $w=O(p)$. Count only $R_2=R_3<\infty$. By the pointwise bound preceding (3), $\min(u,v)\ll J^{22}$. If $u<v$, then $p<v(d+b)$, so substitution in $vb(b-d)\le w\ll p$ gives $b=O(1)$. Each choice of $u,b$ determines $v$, giving only $O(J^{22})$ choices per plateau. We may therefore assume $v\le u$ below.

We aim to prove that for each $d,p$ there are at most $O(J^{32})$ candidates. Since $b\ll1+\sqrt{T/v}$, summing this bound suffices when $v<J^{20}$. When $b<J^{10}$, simply multiplying by $O(J^{22})$ also suffices. Group the remaining cases in dyadic intervals $V\le v<2V$, starting at $V=J^{20}$ and ending at $V\ll J^{22}$, so that
```math
 J^{10}\le b\ll\sqrt{T/V}\ll J^{12},\qquad
 \rho=V/J^{22}\in[J^{-2},O(1)] .
```
Below we may enlarge the range of $v$ to the whole interval for each $b$, counting separately by residue class modulo $Q=2d^2$.

### 1. Reducing the number of exceptions with at most three distinct positive values

First fix $b$ and $v\bmod Q$. Take $U=J^4$. In $[U,2U]$ choose integers $m\equiv v\bmod Q$ so that the squarefree parts of the chosen $m$ are pairwise distinct. We can choose $\gg U$ such integers. Indeed, take $g=(v,Q)$ and write $m=g r$. It suffices that $r$ be squarefree in the prescribed reduced residue class modulo $Q/g$. Removing multiples of prime squares costs a proportion of at most $\sum_p p^{-2}+o(1)$. Denote the resulting set by $\mathcal M$.

Suppose we can find $m\in\mathcal M$ and $a\equiv b\bmod Q$ such that
```math
 0\le P_d(v,b)-P_d(m,a) \lt Q(v-m), \tag{6}
```
Then the difference must be $Qn$ with $0\le n<v-m$. Use $m$ copies of $a$ and $n$ copies of $2d$ and complete the numerator sum with $d$. The numerator sum has the same residue, each $2d$ increases $P_d$ by $2d^2$, and all cross remainders vanish. Thus the objective stays unchanged. The number of exceptions is at most $m+n<v$, a strict improvement.

Write the larger root of $P_d(m,a)=w$ as
```math
 a_*=\frac d2+\sqrt{\frac wm+\frac{d^2}4-(m-1)R}
     =\frac d2+\frac{f(v)}{\sqrt m}+O(J^{-14}),
 \qquad f(v)=\sqrt{P_d(v,b)} .
```
Here $w\gg V b^2\gg J^{40}$ and the error is $O(U^{3/2}/\sqrt w)$. Take a sufficiently small fixed constant $c>0$ and put
```math
 \Delta=c\rho/J^2,\qquad
 x_m(v)=\frac{d/2-b+f(v)/\sqrt m}{Q}.
```
Whenever $`\{x_m(v)\}\in[\Delta,2\Delta]`$, there is a positive integer $a$ in the required residue class below $`a_*`$ with $`0\le a_*-a\le3Q\Delta`$. Since $`m a_*\ll\sqrt{UT}`$, the change in the difference is at most $O(Q\Delta\sqrt{UT})=O(c QV)$, so choosing $c$ small gives (6). Moreover, $p\ge vb\ge J^{30}$ while $m a+2dn\ll J^{24}$, so we can complete the numerator sum with the main numerator.

### 2. Estimating simultaneous visits to a short interval for two distinct choices of $m$

Let $\mathbb E$ denote the average over the fixed residue class in $V\le v<2V$. Write $e(t)=\exp(2\pi i t)$. For $\lambda\ne0$,
```math
 \left|\mathbb E e(\lambda f(v)/Q)\right|
 \ll J^{-9}\big(|\lambda|^{1/2}+|\lambda|^{-1/2}\big). \tag{7}
```
To prove this, write $A=b(b-d)-R$. Then $f(v)=\sqrt{A v+R v^2}$ and
```math
 |f''(v)|=\frac{A^2}{4 f(v)^3}\asymp
 \Lambda=\frac{b^4}{(V b^2+R V^2)^{3/2}}.
```
We have $\sqrt\Lambda\ll\sqrt b/V^{3/4}\ll J^{-9}$ and
```math
 \frac1{V\sqrt\Lambda}\ll(Vb^2)^{-1/4}+\frac{\sqrt V}{b^2}
 \ll J^{-9}.
```
The second derivative estimate thus gives (7). Here is a direct derivation. If the absolute second derivative of the phase is comparable to $D$, the averaged exponential sum is $O(\sqrt D+1/(V\sqrt D))$. For large $D$ use the trivial bound. For small $D$ the first derivative is monotone and crosses $O(VD+1)$ unit intervals. Each interval on which its distance to an integer is at most $\sqrt D$ has length $O(1/\sqrt D)$. On each remaining piece the sum is also $O(1/\sqrt D)$. Indeed, consecutive phase differences $t_j$ are monotone and stay in the same unit interval at distance at least $\sqrt D$ from either endpoint. Apply partial summation with $1/(1-e(t_j))$. Both the supremum and total variation of this factor are $O(1/\sqrt D)$. Each endpoint costs an additional constant, and reparametrizing the phase with fixed step $Q$ changes only the constants.

Take a triangular function $W$ of period 1, supported on $[\Delta,2\Delta]$ modulo 1, vanishing at both endpoints and equal to 1 at the midpoint, linear on either side. Its Fourier coefficients satisfy
```math
 c_0=\Delta/2,\qquad |c_r|\ll\min(\Delta,1/(\Delta r^2))\quad(r\ne0).
```
Hence $\sum|c_r|\ll1$ and $\sum|c_r|\sqrt{|r|}\ll\Delta^{-1/2}$. Put $Z_m=W(x_m)-c_0$. For a single $m$ take $\lambda=r/\sqrt m$ in (7) and sum with weights $c_r$ to get
```math
 |\mathbb E Z_m|
 \ll J^{-9}(U^{-1/4}\Delta^{-1/2}+U^{1/4})\ll J^{-8}.
```
Since $0\le W\le1$ we have $\mathbb E Z_m^2\ll\Delta$.

For distinct $m,n$ we need
```math
 \lambda=r/\sqrt m+s/\sqrt n,\qquad rs\ne0.
```
Since the squarefree parts differ, $\lambda$ is nonzero. Set $H=|r|+|s|$. Use an overline to denote the sum over all distinct $m,n$ divided by $|\mathcal M|^2$. Then
```math
 \overline{|\lambda|^{1/2}}\ll U^{-1/4}\sqrt H,\qquad
 \overline{|\lambda|^{-1/2}}\ll U^{1/4}+U^{-1/4}\sqrt H.
```
The first bound is immediate. For the second fix $m$. As a function of $n$, $\lambda$ is monotone and consecutive values are separated by at least a constant times $U^{-3/2}$. Order the absolute values increasingly. Apart from the smallest, the inverse square roots sum to at most $O(U^{3/4}\sum_{i\le2U}i^{-1/2})=O(U^{5/4})$. For the smallest use
```math
 |\lambda|\cdot |r/\sqrt m-s/\sqrt n|
       =|r^2 n-s^2 m|/(mn)\ge 1/(mn)
```
to obtain $|\lambda|^{-1/2}\ll U^{3/4}\sqrt H$. Divide by $|\mathcal M|\gg U$.

Accordingly, multiplying (7) by $|c_r c_s|$ and summing gives
```math
 \overline{|\mathbb E Z_m Z_n|}
 \ll J^{-9}(U^{1/4}+U^{-1/4}\Delta^{-1/2})\ll J^{-8}.
```
Here $\Delta\ge cJ^{-4}$. Hence
```math
 \mathbb E\left|\sum_{m\in\mathcal M} Z_m\right|^2
 \ll U\Delta+U^2 J^{-8}.
```

### 3. Summing the bounds

If $R_2=R_3=v$, the short interval in step 1 is missed for every $m$, so the sum inside the absolute value on the left has magnitude $|\mathcal M|\Delta/2$. The proportion of such $v$ is at most
```math
 \ll\frac1{U\Delta}+\frac{J^{-8}}{\Delta^2}
 \ll J^{-2}\rho^{-1}+J^{-4}\rho^{-2}.
```
The block for $V$ has $O(\sqrt{TV})=O(J^{33}\sqrt\rho)$ candidate pairs $(v,b)$. Summing over $\rho=J^{-2},2J^{-2},4J^{-2},\ldots$, the total number remaining is
```math
 \ll J^{33}\sum_\rho (J^{-2}\rho^{-1/2}+J^{-4}\rho^{-3/2})
 \ll J^{32}.
```
Multiplying by $O(J^{44})$ plateaus gives $O(J^{76})=O(X^{19/22})$. This also proves a slightly stronger result than the upper bound in (2). The same bound holds for all targets with $R_2=R_3<\infty$.
