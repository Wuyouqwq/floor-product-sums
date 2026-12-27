# Why can the counts at neighboring targets differ by a factor of several thousand?

On a single plateau with $`g(M)=639\,385\sqrt2`$, increasing the target by 1 multiplies the number of exact optimizers with at most three distinct positive values by **more than 4,919**, while the minimum number of exceptions **falls from 128 to 2**.

Let $K_3(M)$ count the exact optimizers with at most three distinct positive values, ignoring zeros and permutations. For each optimizer, remove all occurrences of a most frequent positive value. The remaining positive entries are its exceptions. If $K_3(M)>0$, let $R_3(M)$ be the minimum number of exceptions among these optimizers.

| Target $M$ | Minimum sum $g(M)$ | Count $K_3(M)$ | Minimum exceptions $R_3(M)$ |
|---:|---:|---:|---:|
| [408,811,900,900](../../reader.html#score/408811900900) | $639385\sqrt2$ | 489,598 | 3 |
| [408,811,900,901](../../reader.html#score/408811900901) | $639385\sqrt2$ | **133** | **128** |
| [408,811,900,902](../../reader.html#score/408811900902) | $639385\sqrt2$ | 654,292 | 2 |

Of the 133 optimizers at the middle target, [only one has exactly 128 exceptions](../../04-computations/from-128-exceptions-to-2.md). A parity condition explains the differences among the three targets.

For a smaller example, [targets 334 through 336](../../reader.html#score/335) have counts **11, 1, 9** and minimum numbers of exceptions **2, 6, 1**. For [targets 2,712 through 2,714](../../reader.html#score/2713) the corresponding sequences are **56, 1, 68** and **2, 14, 1**. In each example only one optimizer meets the restriction at the middle target. [Targets satisfying K₃(M) = 1 have been classified completely](one-optimizer-with-at-most-three-values.md).

## 1. How does the parity of the deficit affect the count when $g(M)=n\sqrt2$?

Suppose $g(M)=n\sqrt2$. A vector consisting of $n$ copies of $\sqrt2$ has $\Phi=n(n-1)$. Define the deficit $h=n(n-1)-M$. On the $1/\sqrt2$ lattice, write each positive entry as a positive integer numerator divided by $\sqrt2$. By the [partition formula for the square root of 2](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), the numerators other than 2 sum to at most $2h+2<2n$. Hence 2 must occur, leaving room for at most two other distinct numerators.

- **Even $h$.** Merging two copies of numerator 2 into a 4 decreases $\Phi$ by 2. Merging three copies of 2 into a 6 decreases $\Phi$ by 6. Thus each nonnegative integer solution of $x+3y=h/2$ gives a vector with $x$ copies of 4, $y$ copies of 6 and all other numerators equal to 2. This construction alone gives $\lfloor h/6\rfloor+1$ optimizers.
- **Odd $h$.** Even numerators contribute an even amount to the deficit. The number of odd numerators is even, so if they were all equal the deficit would still be even. We therefore need two distinct odd numerators in addition to 2, each with odd multiplicity. If they are $2a+1,2b+1$ with multiplicities $u,v$, respectively, and $u+v=2q$, then
```math
 h=q(q-1)+ua^2+vb^2 .
```

The opening targets have deficits 637,940, 637,939 and 637,938. Numerators 2, 4 and 6 alone give 106,324 optimizers at each outer target and none at the middle one. In general, for even $h$ the count has order $h$, while for odd $h$ it typically has order only $\sqrt h$. Two extra optimizers off the lattice sometimes occur in the even case without affecting the growth rate. At the middle target, allowing a fourth distinct positive value reduces the minimum number of exceptions from 128 to 3.

**Ratios of counts at neighboring targets can be arbitrarily large.** Consider triples of consecutive targets in $1,\ldots,X$ on the same plateau, all with positive $K_3$. Divide the smaller of the two outer counts by the middle count. The maximum ratio has order $X^{1/4}$. Moreover, for a positive proportion of middle targets, both outer counts exceed $cX^{1/4}$ times the middle count, for a fixed $c>0$. Section 4 gives the proof.

## 2. Why are there only three orders for three consecutive targets in distinct classes?

The following five targets all satisfy $g(M)=576865\sqrt6$.

| Target $M$ | Residue of $h$ modulo 6 | Count $K_3(M)$ | Growth rate |
|---:|---:|---:|:---:|
| [998,317,710,442](../../reader.html#score/998317710442) | 2 | 4,070 | Medium |
| [998,317,710,443](../../reader.html#score/998317710443) | 1 | 125 | Low |
| [998,317,710,444](../../reader.html#score/998317710444) | 0 | 88,110 | High |
| [998,317,710,445](../../reader.html#score/998317710445) | 5 | 6,369 | Medium |
| [998,317,710,446](../../reader.html#score/998317710446) | 4 | 1,854 | Low |

Reading three consecutive rows from top to bottom gives **medium–low–high, low–high–medium and high–medium–low**. There are six permutations of the three rates. Why do we see only three?

Choose a target $M$ uniformly from $1,\ldots,X$. [Classifying by the form of the minimum sum and the residue of the deficit](../proofs/06-restricted-counts/counting-with-at-most-three-values.md) yields three typical growth rates. The table also gives their labels in the [sampling problem](../06-random-sampling/effect-of-a-count-cutoff.md).

| Rate | Class | Typical order of the count | Limiting proportion of all targets |
|---|:---:|---:|---:|
| High | A | $X^{1/2}$ | 59.033896% |
| Medium | B | $X^{3/8}$ | 28.767953% |
| Low | C | $X^{1/4}$ | 12.198151% |

By “typical” we mean that for any arbitrarily small positive $\delta$ and all sufficiently large $X$, the count lies between two positive constant multiples of the stated order for all but a proportion at most $\delta$ of each class. The constants may depend on $\delta$. The ordering of the observed counts at finitely many targets alone cannot determine their classes.

**Theorem.** Suppose three consecutive targets lie on the same zero-offset plateau and all three deficits are nonnegative. If the targets belong to three different classes, the only possible orders as the target increases are the three given above. Each has limiting proportion approximately **0.00691819%** among all starting positions. The other three orders are impossible.

### Determining the class from residues

A zero-offset plateau here means $g(M)=p/\sqrt d$, where $`d\in\{1,2,3,5,6,7\}`$, $p=dn+j$ and $0\le j<d$. Put
```math
 h=d\binom n2+nj-M,\qquad s=h\bmod d.
```
On a given plateau, each increase of 1 in $M$ decreases $s$ by 1 modulo $d$. Each row below starts at $s=0$ and lists one period **in increasing order of the target**.

| $d$ | $j$ | One period |
|---|---|---|
| 1 | 0 | High |
| 2, 3, 5, 7 | 0 | One high followed by $d-1$ lows |
| 2, 3, 5, 7 | Nonzero | All medium |
| 6 | 0 | High, medium, low, medium, medium, low |
| 6 | 1 or 5 | All medium |
| 6 | 2 or 4 | Medium, low, medium, low, medium, low |
| 6 | 3 | Medium, medium, low, medium, medium, low |

The rows follow by expanding the [congruence criteria for the three classes](../proofs/06-restricted-counts/counting-with-at-most-three-values.md). All three rates can occur together only for $d=6,j=0$. Reading high–medium–low–medium–medium–low cyclically, exactly three starting points yield triples containing all three rates, giving precisely the orders above. Reading in reverse changes the orders.

**Can we compare the counts pointwise?** For sufficiently large deficit $h$ the [pointwise estimates](../proofs/06-restricted-counts/three-values-estimates-and-limit-laws.md) give counts $\asymp h,\asymp h^{3/4}$ for the high and medium classes, respectively. For the low class and every sufficiently large deficit we have
```math
 \sqrt h\ll K_3\ll_\epsilon h^{7/11+\epsilon} .
```
See the [square-root lower bound](../proofs/06-restricted-counts/three-values-square-root-lower-bound.md) and the [pointwise upper bound](../proofs/06-restricted-counts/two-nonmultiple-numerators.md). Since $7/11<3/4$, counts at neighboring positions of different classes must be ordered according to the rates in the table once the deficit is sufficiently large. Within a class the counts can still fluctuate.

## 3. Why does a step of 210 preserve the growth class?

Compare the growth exponents at two targets as follows. Fix a step $t\ge1$ and choose $M$ uniformly from $1,\ldots,X-t$. To allow for $K_3=0$, add 1 to each count before taking its logarithm. Define
```math
 D_t=\frac{\log(1+K_3(M+t))-\log(1+K_3(M))}{\log X}.
```
The limiting distribution of $D_t$ is supported on the five values below. The percentages give the limiting masses, obtained for example by taking sufficiently small disjoint neighborhoods and then letting $X$ grow.

| Step | $-1/4$ | $-1/8$ | $0$ | $1/8$ | $1/4$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 10.15759% | 0.07610% | 79.53955% | 0.06226% | 10.16450% |
| 2 | 1.84757% | 0.02075% | 96.25644% | 0.03459% | 1.84065% |
| 3 | 8.38204% | 0.04843% | 83.13906% | 0.04843% | 8.38204% |
| 6 | 0.06510% | 0 | 99.86979% | 0 | 0.06510% |
| 30 | 0.000262% | 0 | 99.999476% | 0 | 0.000262% |
| 210 | 0 | 0 | 100% | 0 | 0 |

**For two targets on the same zero-offset plateau with nonnegative deficits, a step of 210 preserves the class. It is the smallest positive step with this property.** It is the least common multiple of $2,3,5,6,7$. Every smaller positive step fails to be divisible by some prime $`d\in\{2,3,5,7\}`$. In the row for that $d$ and $j=0$, some positions then switch between high and low. Equal classes need not give equal counts.

### Limiting probabilities of the changes

Write $P_d$ for the limiting proportion corresponding to each fixed triple $(d,j,s)$. By Section 2 of the [plateau integral formula](../proofs/06-restricted-counts/counting-with-at-most-three-values.md), all triples with fixed $d$ have equal frequency,
```math
 P_d=\frac1{d^2}\int_{a_d}^{c_*}
 \sqrt d\prod_{e\ne d}\left[1-\sqrt e\,(z-a_e)\right]_0^1\,dz,\quad
 a_d=\frac{\sqrt d-1}2,\quad c_*=\sqrt2-\frac12.
```
Here $e$ runs over the six lattice parameters, and the brackets truncate to $[0,1]$. The fixed-length portions near plateau endpoints and the cases with nonzero offsets together account for only $O_t(\sqrt X)$ targets, which do not affect the limit. Elsewhere use the period table in the previous section to compute the difference of the growth exponents at the two positions and sum the corresponding weights. Since the number of positions is fixed, the proportion for which at least one count falls outside its typical range can still be made arbitrarily small. This also gives the joint distribution for any fixed length.

For example, high–low–high occurs only for $d=2,j=0$ with $s=1$ at the middle target and has proportion $`P_2=8.31693619\ldots\%`$. Each possible order containing all three rates once has proportion $`P_6=0.00691819\ldots\%`$. In one step the proportion rising two levels exceeds the proportion falling two levels by $P_6$, while the proportion rising one level falls short of the proportion falling one level by $2P_6$.

## 4. The largest ratio of counts on a single plateau

Fix $t$ and consider only pairs with $1\le M<M+t\le X$, $g(M)=g(M+t)$ and positive $K_3$ at both targets. Divide the larger count by the smaller and let $J_t(X)$ denote the maximum of these ratios. Then
```math
 J_t(X)\asymp_t X^{1/4}\quad(210\nmid t),\qquad
 J_t(X)\ll_{t,\epsilon} X^{3/44+\epsilon}\quad(210\mid t).
```

For two targets on one plateau, bounded deficits give bounded counts. Otherwise the deficits differ by the fixed amount $t$, so the pointwise estimates bound the ratio by $O_t(h^{1/2})$. Since $h=O(\sqrt X)$, the first upper bound follows. Whenever some prime parameter $d$ does not divide $t$, the previous section gives a positive proportion of pairs at distance $t$ in the high and low classes, in both orders. Restricting to the typical ranges gives the lower bound. For $t=1$, the positive proportion of high–low–high triples also proves the simultaneous comparison with both neighbors in Section 1.

If $210\mid t$, the endpoints belong to the same class. Within the high and medium classes the ratios are bounded by constants. In the low class, using $h^{7/11+\epsilon}/\sqrt h=h^{3/22+\epsilon}$ gives the second estimate. **It remains open whether $J_{210}(X)$ is bounded by an absolute constant.** Improving the pointwise upper bound in the low class to $O(\sqrt h)$ would give an affirmative answer.

### The count can decrease while the minimum number of exceptions increases

For every $\epsilon>0$ and all sufficiently large $X$, among the first $X$ targets there are at least $X^{1-\epsilon}$ values of $M$ for which $M-1,M,M+1$ lie on the same plateau and
```math
 R_3(M-1)=R_3(M+1)=2,\qquad
 R_3(M)\gg_\epsilon\frac{\log X}{(\log\log X)^2},
```
```math
 \frac{\min(K_3(M-1),K_3(M+1))}{K_3(M)}
 \ge X^{1/4-\epsilon}.
```

It suffices to consider $0<\epsilon<1/4$. In [Section 4 of the proof on jumps in exception counts](spikes-in-minimum-exceptions.md), replace $\epsilon$ by $\epsilon/8$. The resulting set of at least $X^{1-\epsilon/8}$ positions has $d=2,j=0$ and odd $h$. Discard the at most $O(X^{1-\epsilon/3})$ positions with $h<X^{1/2-\epsilon/3}$. At every remaining position both neighboring deficits are even and both counts are $\gg X^{1/2-\epsilon/3}$. By the [average upper bound for two numerators not divisible by the lattice parameter](../proofs/06-restricted-counts/counting-with-at-most-three-values.md), on each plateau the counts at all odd deficits sum to $O(X^{3/4})$. Summing over all plateaus, only $O(X^{1-\epsilon/3})$ targets have odd $h$ and count exceeding $X^{1/4+\epsilon/3}$. Discard these targets as well.

### The target following a record for $K_3$

**The total number $N$ of exact optimizers and the restricted count $K_3$ behave differently.** Among the first million targets, [target 762,240](../../reader.html#score/762240) has $K_3$ equal to 2,018, exceeding every previous value. The next target still has minimum sum 1,236, but $K_3$ falls to 602.

The [record theorem](../proofs/06-restricted-counts/three-values-records-and-neighboring-counts.md) gives the asymptotic behavior. Along targets $M$ setting new records for $K_3$, we necessarily have $g(M+1)=g(M)$ for sufficiently large $M$. The ratio $N(M+1)/N(M)$ tends to 1, whereas $K_3(M+1)/K_3(M)$ tends to a constant below 0.215. Over any fixed number of steps after a record, the first drop is the largest.

## Reproducing the calculations

Run the following two lines from the project root to reproduce the opening example. The program enumerates numerators and multiplicities directly, without first counting all exact optimizers.

~~~powershell
python -B -X utf8 lab/math_ai/theory/prices.py 408811900900 408811900901 408811900902 --three --choices
python -B -X utf8 lab/math_ai/theory/prices.py 998317710442 998317710443 998317710444 998317710445 998317710446 --three
~~~

The following code reproduces the probabilities by four-point Gaussian quadrature. On each subinterval the integrand is a polynomial of degree at most five. High, medium and low are coded by 4, 3 and 2. Dividing by 8 gives the exponent. Each row first lists the percentages for the five changes. The last two entries are the percentages for which both outer positions grow faster than the middle one and the slower of the two outer positions is one or two levels higher, respectively. The second row expands all orders of three consecutive targets.

~~~python
from math import sqrt
from collections import Counter
from itertools import product
D=(1,2,3,5,6,7)
a=lambda d:(sqrt(d)-1)/2
C=sqrt(2)-.5
W={}
for d in D:
    W[d]=0
    pts=sorted({a(e) for e in D if e>=d}|{C})
    for x,y in zip(pts,pts[1:]):
        for i,j in product([-1,1],repeat=2):
            r=i*sqrt((15+2*j*sqrt(30))/35)
            w=(18-j*sqrt(30))/36
            t=(x+y+(y-x)*r)/2
            den=sqrt(d)
            for e in D:
                if e!=d:den*=max(0,min(1,1-sqrt(e)*(t-a(e))))
            W[d]+=w*(y-x)*den/(2*d*d)

def f(d,j,s):
    s%=d
    if j==s==0:return 4
    if d!=6:return 3 if j else 2
    if j in (1,5):return 3
    if j in (2,4):return 2 if s%2 else 3
    return 2 if s%3==1 else 3
def law(step):
    pairs=Counter()
    mid=Counter()
    trips=Counter()
    for d,w in W.items():
        for j,s in product(range(d),repeat=2):
            x,y,z=[f(d,j,s-i*step) for i in (-1,0,1)]
            pairs[z-y]+=w
            mid[min(x,z)-y]+=w
            trips[x,y,z]+=w
    print(step, [round(100*pairs[v],8) for v in range(-2,3)],
          [round(100*mid[v],8) for v in (1,2)])
    if step==1:
        print({''.join(map(str,k)):round(v*100,9) for k,v in trips.items()})
assert abs(sum(d*d*w for d,w in W.items())-1)<1.e-12
for step in (1,2,3,6,30,210):law(step)
~~~
