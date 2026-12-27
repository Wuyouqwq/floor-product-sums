# Upper bounds on the total count and the minimum number of exceptions when $K_3$ is bounded

We count only exact optimizers, whose coordinates sum to $g(M)$ and whose floored pairwise products sum to exactly $M$. Up to permutation and insertion or deletion of zeros, write $N$ for their total number and $K_3$ for the number with at most three distinct positive values.

At [M = 2713](../../../reader.html#score/2713) we have $N=1125$ and $K_3=1$. The [uniqueness theorem](../../05-few-distinct-values/one-optimizer-with-at-most-three-values.md) shows that among all targets with $K_3=1$, the maximum of $N$ is precisely 1,125. If we relax the condition by imposing only an upper bound on $K_3$, does $N$ remain bounded?

In the first four sections, the condition $K_3\le A$ allows the restricted count to be zero. For instance, at [M = 38](../../../reader.html#score/38) the unique exact optimizer has four distinct positive values. At [M = 58,324](../../../reader.html#score/58324) there are no exact optimizers. Section 5 minimizes the number of exceptions among optimizers satisfying the restriction, so we require $1\le K_3\le A$ to ensure that $R_3$ is finite.

## 1. Relating the unrestricted and restricted counts

**Theorem.** Fix an integer $A\ge1$. Whenever $K_3\le A$, the total number of exact optimizers is uniformly bounded. Let
```math
 B(A)=\max_{K_3(M)\le A}N(M),\qquad
 b(A)=\min_{K_3(M)\ge A}N(M).
```
As $A\to\infty$,
```math
 \boxed{\log B(A)\asymp A^{2/3},\qquad
        \log b(A)\asymp A^{1/3}.}
```
Here $B(A)$ is the largest total count when the restricted count is bounded above, and $b(A)$ is the smallest total count when the restricted count is bounded below. The exponents differ because the former allows deficits of order $A^2$, whereas the latter can already be realized with deficits of order $A$. The logarithm of the total count has the same order as the cube root of the deficit, giving the exponents $2/3$ and $1/3$. We use natural logarithms throughout, and $\asymp$ denotes equality of order up to constant factors.

This result does not extend to the restriction to at most two distinct positive values. Even with $K_2$ fixed at 1, $N$ can be arbitrarily large. Write $M=\binom k2-h$, take any prime $h$ greater than 3, and then choose a sufficiently large integer $k$. The minimum sum is $k$. By the [counting formula for at most two distinct positive values](counting-with-at-most-two-values.md), the only triangular number dividing $h$ is $\binom22=1$, so the restricted count is one. On the other hand, partitioning $h$ into 1s and 3s alone gives $\lfloor h/3\rfloor+1$ exact optimizers. These use entries 2 and 3, with 1s added to make up the sum. The existence of a sufficiently large $k$ follows from the frequency result for fixed deficits below, or directly from the linear gap between the other lattices and the integer lattice.

### Proof

The [general formula for the minimum sum](../../01-minimum-sum/minimum-sum-formula.md) gives two cases. In the positive-offset case, both $N$ and $K_3$ are bounded by absolute constants. There are also finitely many small exceptions. In the remaining cases, write the minimum sum as
```math
 p/\sqrt d,\qquad p=dn+j,\quad 0\le j \lt d,\qquad
 h=d\binom n2+nj-M,\qquad d=1,2,3,5,6,7 .
```
The deficit $h$ differs from the distance of the target to the right endpoint of the plateau by at most 2. By the [pointwise estimates for the total count](../../03-growth-and-records/pointwise-bounds.md), bounded $h$ implies bounded $N$, and as $h\to\infty$,
```math
 \log N\asymp h^{1/3}.
```
By the [pointwise estimates for the three classes](three-values-estimates-and-limit-laws.md) and the [pointwise square-root lower bound](three-values-square-root-lower-bound.md), every sufficiently large deficit that occurs satisfies
```math
 \sqrt h\ll K_3\ll h. \tag{1}
```
Thus $K_3\le A$ forces $h\ll A^2$, giving the upper bound for $B$. Conversely, $K_3\ge A$ forces $h\gg A$, giving the lower bound for $b$.

Both orders of magnitude can be attained on actual plateaus.

- For $b$, take $h=3A$ and a sufficiently large integer as the minimum sum. It suffices to partition $h$ into 1s and 3s.
- For $B$, take $d=2,j=0$ and consider only odd integers in $Y\le h<2Y$. By [Section 3 of the estimates for at most three distinct positive values](counting-with-at-most-three-values.md), when enough copies of the main numerator 2 are available, the sum of $K_3$ over these deficits is $O(Y^{3/2})$. This also follows by considering the two odd numerators with their respective multiplicities, with $O(Y^{3/4})$ choices for each pair. Thus at least half the odd deficits satisfy $K_3\le C\sqrt Y$ for an absolute constant $C$. Take $Y$ to be a sufficiently small fixed multiple of $A^2$, then choose a plateau covering deficits up to $2Y$ with minimum sum $n\sqrt2$. This gives $K_3\le A$ and $\log N\gg A^{2/3}$.

We now show that each fixed deficit recurs on plateaus with arbitrarily large minimum sum.

## 2. How many targets satisfy the bound on the count?

Write
```math
 S_A(X)=\#\{1\le M\le X:K_3(M)\le A\}.
```

**Fixed upper bound.** For each fixed integer $A\ge0$,
```math
 S_A(X)=C_A\sqrt X+O_{A,\epsilon}(X^\epsilon)
 \qquad(\epsilon>0).
 \tag{2}
```
Here $C_A>0$. The same formula holds when counting targets with $K_3=r$, with coefficient $C_r-C_{r-1}$ and the convention $C_{-1}=0$. If the coefficient vanishes, only finitely many targets qualify, possibly none. We may also prescribe $N$.

Thus every fixed value of $K_3$ occurs with natural density zero. By contrast, the [count for at most two distinct positive values](counting-with-at-most-two-values.md), denoted by $K_2$, takes each fixed nonnegative integer value with positive density.

**Growing upper bound.** Uniformly for integers $X\ge1,A\ge1$,
```math
 \boxed{S_A(X)\asymp\min\{X,A^2\sqrt X\}.} \tag{3}
```
In particular, $C_A\asymp A^2$. If $A=o(X^{1/4})$, the main term in (2) still gives an approximation with relative error tending to zero.

### Computing the coefficient

Use the [frequency weights for the minimum sum](../../../04-computations/plateau-and-mixed-radical-frequencies.md), denoted by $w_d(x)$. For each candidate, retain only the targets for which it is the minimum sum. At zero offset count each $(d,j,h)$ once. At positive offsets count each newly attained target separately for each residue and offset. At each such position determine the eventual value of $(K_3,N)$ as the minimum sum grows. The coefficient is the sum of the weights of all qualifying positions.

- At zero offset each position has weight $w_d(0)$. The starting value of $h$ is the [minimum in the corresponding column](../../02-counts-and-inverse-questions/recurring-counts.md), which is zero for $d=1,2$. By (1), imposing $K_3\le A$ leaves only finitely many possible values of $h$. This argument gives no practical cutoff constant.
- At positive offsets each new position has weight $w_d(x)$. See [all exact optimizers at right endpoints of plateaus](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md). The mixed-radical optimizer for $d=3$ has four distinct positive values. At all other positive offsets the right-endpoint optimizers have at most three. The only offset that adds two targets is $x=6(\sqrt{10}-3),d=2$. The smaller target has no exact optimizer and contributes the pair $(0,0)$. The larger one gives $(1,1)$.
- All these weights are strictly positive, as can be checked by substitution into the finite product for the frequency weights. A vanishing coefficient therefore means that no stable position qualifies. Since there are only finitely many positions, their initial, unstable ranges together account for only finitely many targets.

For example, $K_3=0$ includes targets with no exact optimizer and those for which every exact optimizer has at least four distinct positive values. The [classification of negative deficits](small-restricted-counts-on-five-lattices.md) and the preceding discussion give
```math
 C_0=w_2(6(\sqrt{10}-3))+w_3(7\sqrt2-9)+2w_6(0).
```
The two terms $w_6(0)$ come from $(j,h)=(0,-2),(3,-1)$, respectively. We have $C_1-C_0=9.63416424\ldots$ by the [five columns in the uniqueness theorem](../../05-few-distinct-values/one-optimizer-with-at-most-three-values.md).

### Stabilization and error estimates

Fix $(d,j,h)$. Once $p$ exceeds a sufficiently large absolute constant times $1+|h|$, every choice of the other numerators in the [partition formula](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) can be completed by adding at least one copy of the main numerator. For $d\ge3$, the sum of the numerators left after removing the main numerator is at most $dh+d(d-1)$. For $d=2$, it is at most $2h+2$, and the two off-lattice optimizers can occur only at $p=2h+8$. For $d=1$ we have $2h<p-1$, so there are no half-integer optimizers with nonintegral entries, and every partition into triangular numbers can be completed with 1s. Thus $K_3$ stabilizes at the count obtained by allowing at most two distinct numerators besides the main one, and $N$ stabilizes as well.

To decide whether a candidate is the minimum sum for the prescribed deficit, we need only compare against vectors with strictly smaller sum. By the [proof of the frequency formula for the minimum sum](../../../04-computations/plateau-and-mixed-radical-frequencies.md), the outcome can change only when a fractional part used in the comparison lies within $O((1+|h|)/p)$ of a boundary. A smaller candidate on the same lattice has a baseline lower by at least a quantity of order $p$ and needs no separate treatment in this range. For fixed $h$, only $O_h(\log(2X))$ terms fall in these narrow bands. When counting up to $M\le X$, moving the cutoff from the endpoint to the prescribed deficit also affects only a bounded number of candidates near the cutoff. The [error estimate for the frequency of the minimum sum](../../../01-bounds/frequencies-and-counting-errors.md) gives (2).

We now track the dependence on $A$. First suppose $1\le A\le X^{1/4}$ and write $Y=A^2$. We need only $O(Y)$ positions, each with $1+|h|=O(Y)$. At each position, discarding the range $p\ll Y$ costs at most $O(Y)$ occurrences. In $P\le p<2P$ the quadratic irrational step gives a spacing of at least $c/P$ between fractional parts. A band of width $O(Y/P)$ therefore contains at most $O(Y)$ terms. Doubling $P$ successively from $Y$ to $O(\sqrt X)$ and including the cutoff error and the error for each candidate family gives
```math
 S_A(X)=C_A\sqrt X+
 O_\epsilon\left(YX^\epsilon+
        Y^2\left(1+\log\frac{\sqrt X}{Y}\right)\right).
 \tag{4}
```
The example for $B$ in Section 1 already gives $\gg A^2$ distinct stable positions, each with the same positive weight $w_2(0)$. Together with (1) this gives $C_A\asymp A^2$. When $Y=o(\sqrt X)$, the error in (4) divided by the main term tends to zero. Even for $Y\le c\sqrt X$ the error is at most half the main term if the fixed constant $c>0$ is small enough. For larger $A$, monotonicity gives the lower bound and the total count $X$ gives the upper bound, proving (3). For bounded small $X$ use $K_3(1)=1$.

## 3. Frequencies of restricted counts two and three

The two maxima in the three lists need not occur at the same target. Here $B(A)$ is the largest $N$ among targets with $K_3\le A$, and $J(A)$ is the largest $R_3$ among targets with $1\le K_3\le A$.

| Upper bound $A$ and list | $B(A)$ | First target attaining $B(A)$ | $R_3$ at that target | $J(A)$ |
|:---|---:|---:|---:|---:|
| [1 optimizer](../../05-few-distinct-values/one-optimizer-with-at-most-three-values.md) | 1,125 | 2,713 | 14 | 14 |
| [2 optimizers](../../05-few-distinct-values/two-optimizers-with-at-most-three-values.md) | 10,077,097,301 | 1,703,087 | 2 | 14 |
| [3 optimizers](../../05-few-distinct-values/three-optimizers-with-at-most-three-values.md) | 4,682,363,350,856,850,773 | 3,924,523 | 14 | 30 |

Targets with $K_3=0$ have at most two exact optimizers, so they do not affect the tabulated values of $B(A)$. The first occurrence of $J(3)$ is at [M = 345,845](../../../reader.html#score/345845), much earlier than the first occurrence of $B(3)$.

The number of targets for which exactly two exact optimizers have at most three distinct positive values is
```math
 (C_2-C_1)\sqrt X+O_\epsilon(X^\epsilon),
```
where
```math
\begin{aligned}
 C_2-C_1={}&3w_1(0)+13w_2(0)+3w_3(0)+2w_5(0)+7w_6(0)+3w_7(0)\\[0pt]
 &+w_1(5/6)+w_3(1/2)+2w_5(1/2)+5w_6(2/5)\\[0pt]
 ={}&16.06652334\ldots .
\end{aligned}
```
The first line counts the cases in the [list for the five noninteger lattices](small-restricted-counts-on-five-lattices.md) and the three deficits on integer plateaus. The second line uses the [table of equality cases at right endpoints](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md). For denominator 36 the two parity cases together give one full column. For denominator 80 the numerator 10 together with either four or five copies of 16 gives two optimizers, accounting for two columns in all. With two copies of 16 there are four optimizers. The maximum total count occurs only for $d=6,j=0,h=199$. This position alone has coefficient $w_6(0)=0.01227735\ldots$, so its limiting share among targets with exactly two qualifying optimizers is about $`0.07642\%`$.

Similarly, when exactly three optimizers qualify, only 27 fixed positions at zero offset contribute to the frequency coefficient. Counting each $(d,j,h)$ separately gives
```math
 C_3-C_2=23w_2(0)+2w_3(0)+w_5(0)+w_6(0)=19.10844429\ldots .
```
Different positions can have the same $N$. After combining cases with equal total counts, the [list for three qualifying optimizers](../../05-few-distinct-values/three-optimizers-with-at-most-three-values.md) contains only 25 distinct values.

## 4. Reproducing the three tables

Run the following Python code from the project root. It filters all real optimizers individually for the first 381 targets, then checks through $M=7140$ to cover all integer plateaus with small minimum sums that need separate treatment. It then proceeds plateau by plateau. On each plateau only the candidate positions in the three lists need checking. For positive offsets, 36, 12, 80 and 150 are the denominators as stored in the program, before removing square factors. The exceptional case $M=213$ is handled separately.

~~~python
import sys
from collections import Counter
from fractions import Fraction
from math import sqrt, prod
sys.path[:0] = ["lab", "lab/docs"]
from build_reader import small_table
from math_ai.theory.prices import grid, H, FAMILIES, query
from math_ai.theory.counts import count, triangular, stable_series, sqrt2_count
from math_ai.theory.three_counts import three_count
from math_ai.frontier.compare_unrestricted import records

def gridone(d,j):
    if d==1: return [(0,1),(1,1),(2,1)]
    if d==2:
        return [(0,1)] if j else [(1,1),(3,2),(7,7),(19,67),(43,1125)]
    if d==5 and not j: return [(-1,1)]
    return []

def offone(f):
    if f.main[1]==105:return True
    # After merging, only the right endpoint of a positive-offset plateau has exact optimizers.
    if len(set(f.tail))>2: return False
    _,D=f.main
    if D==36:return (4,36) in f.tail
    if D==12:return f.tail.count((4,12))!=1
    if D==80:return (5,80) in f.tail
    return D!=150

def gridtwo():
    keys = {(1,0): [3,4,5], (2,0): [0,5,11,13,17,31,53,73,109,127,271],
            (2,1): [1,2], (3,0): [1], (3,1): [0], (3,2): [0],
            (5,1): [2], (5,2): [1], (6,0): [7,19,79,157,199],
            (6,2): [-1], (6,4): [-1], (7,0): [-2], (7,3): [-1], (7,4): [-1]}
    groups={}
    for (d,j),hs in keys.items():
        if d>2:
            a=stable_series(d,j,max(hs))
        groups[d,j]=[(h,triangular(30,h) if d==1 else sqrt2_count(j,h)
                      if d==2 else a[h+2]) for h in hs]
    return groups

def offtwo(f):
    D=f.main[1]
    return (D==36 and (8,36) in f.tail or
            D==12 and f.tail.count((4,12))==1 or
            D==80 and (10,80) in f.tail and f.tail.count((16,80)) in (4,5) or
            D==150)

def gridthree():
    hs=[9,23,25,37,47,49,61,63,67,71,79,97,103,115,139,151,157,179,295,337,487,1819]
    return {(2,0):[(h,sqrt2_count(0,h)) for h in hs],
            (2,1):[(3,sqrt2_count(1,3))],(3,1):[(1,3)],(3,2):[(1,3)],
            (5,3):[(1,6)],(6,0):[(1,27)]}

def check_small(data,three):
    rows=small_table()
    def kinds(vec,d):
        vals=[(a,d) for a in vec] if d else vec
        return len({Fraction(a*a,b) for a,b in vals})
    for m in range(1,7141):
        z=query(m)
        g=grid(z[2])
        if g:
            d,p=g
            h=H(d,p)-m
            both=[dict(gridone(d,p%d)).get(h),dict(data.get((d,p%d),())).get(h)]
        else:
            f=z[3][0][0]
            both=[1 if offone(f) else None,2 if offtwo(f) else None]
            if m!=z[1]:both=[None,None]
        if m in (17,32):both=[None,None]
        if m==31:both=[None,2]
        if m==8:both=[1,None]
        both.append(dict(three.get((d,p%d),())).get(h) if g else None)
        if m<=381:
            v=rows[m][2]
            k,n=sum(kinds(*x)<=3 for x in v),len(v)
        else:
            k=three_count(m,z)
            n=count(m,z) if k in (1,2,3) else None
        assert both==[n if k==i else None for i in (1,2,3)],(m,k,n,both)

def census(stop):
    data=gridtwo()
    three=gridthree()
    check_small(data,three)
    info=[grid(f.cost(2)) for f in FAMILIES]
    for i,f in enumerate(FAMILIES):
        if not info[i]:
            n=100 if f.a else 0
            m=f.score(n)
            z=(m,m,f.cost(n),[(f,n)])
            k=three_count(m,z)
            assert (k==1)==offone(f) and (k==2)==offtwo(f) and k!=3,i
    one,two=Counter(),Counter()
    first={}
    triple=Counter()
    first_three={}
    lo,step=1,1000
    for _,_,i,n,end in records(stop):
        f=FAMILIES[i]
        if info[i]:
            d,p=info[i]
            p+=(n-2)*f.main[0]
            top=H(d,p)
            vals=[(top-h,r,1) for h,r in gridone(d,p%d)]
            vals.extend((top-h,r,2) for h,r in data.get((d,p%d),()))
            vals.extend((top-h,r,3) for h,r in three.get((d,p%d),()))
        else:
            vals=[(end,1,1)] if offone(f) else [(end,2,2)] if offtwo(f) else []
        if lo<=32:
            vals=[t for t in vals if t[0] not in (8,17,31,32)]
            vals.extend([(8,1,1),(31,2,2)])
        while lo<=end:
            last=min(end,step)
            for m,r,k in vals:
                if lo<=m<=last:
                    if k==1:one[r]+=1
                    elif k==3:
                        triple[r]+=1
                        first_three[r]=min(first_three.get(r,m),m)
                    else:
                        two[r]+=1
                        first[r]=min(first.get(r,m),m)
            lo=last+1
            if last==step:
                print(step,*(one[r] for r in (1,2,7,67,1125)),
                      sum(one.values()),sum(two.values()),two[10077097301],
                      sum(triple.values()),triple[4682363350856850773])
                if step==stop:
                    print(sorted((r,first[r],v)for r,v in two.items()))
                    print(sorted((r,first_three[r],v)for r,v in triple.items()))
                    return
                step*=10

def w(d,x=0):
    return sqrt(2/d)*prod(max(0,min(1,1+s/2-sqrt(s)*(sqrt(d)/2+x/sqrt(d)))) for s in [1,2,3,5,6,7] if s!=d)
a=sqrt(10)-3
a0=3*w(1)+6*w(2)+w(5)
a1=w(1,2/3)+2*w(3,1/2)+4*w(5,1/4)
a2=w(2,(17*a+1)/5)+w(2,6*a)+w(2,5*a)+w(2,(22*a+1)/5)+2*w(5,3*a)+2*w(5,4*a)
print(a0+a1+a2,w(2),w(2)/(a0+a1+a2))
c0=sum(k*w(d) for d,k in [(1,3),(2,13),(3,3),(5,2),(6,7),(7,3)])
c1=w(1,5/6)+w(3,1/2)+2*w(5,1/2)+5*w(6,2/5)
print(c0,c1,c0+c1,w(6),w(6)/(c0+c1))
print(23*w(2)+2*w(3)+w(5)+w(6))
census(10**12)
~~~

The first three lines give the frequency coefficients. Each subsequent summary line gives the cutoff, the five column counts and their total for exactly one qualifying optimizer, the total and number of occurrences of the maximum for exactly two, and the corresponding two counts for exactly three. The output ends with two lists of nineteen and twenty-five triples, respectively. Each triple records the unrestricted total count, the first target at which it occurs, and its frequency. At a cutoff of one trillion the summary line should read

~~~text
1000000000000 6462644 792855 792819 792725 792530 9633573 16060556 12088 19079465 782744
~~~

## 5. The count bound and the minimum number of exceptions

Among the first $X$ targets retain those with $1\le K_3\le A$ and choose one uniformly. Assume $A\to\infty$ and $X\to\infty$, with no restriction on their relative rates of growth. Write
```math
 U=\min(A,X^{1/4}),\qquad H(U)=(\log U)^{1/4}\sqrt{\log\log U}.
```

**Typical counts and numbers of exceptions.** For any given $0<\delta<1$, there are positive constants depending on $\delta$ such that at least a proportion $1-\delta$ of the retained targets simultaneously satisfy
```math
 \log N\asymp_\delta U^{2/3},\qquad
 R_3\asymp_\delta H(U).
```
Here $R_3$ is the minimum number of exceptions under the restriction to at most three distinct positive values. In particular, in the range $A\le X^{1/4}$, even if we replace $X$ by a much larger number, $A$ still determines the orders of both medians. By the [comparison theorem for the two sampling schemes](comparing-two-sampling-laws.md), whenever $A=o(\sqrt X)$, almost every retained target has the property that all qualifying optimizers have exactly three distinct positive values.

**Proof.** The number of retained targets is of order $\sqrt X U^2$. By (1) and $h\ll\sqrt X$, we need only consider $h\le C U^2$. At most $O((1+\eta U^2)\sqrt X)$ targets have $h\le\eta U^2$, and exceptional cases such as positive offsets account for at most $O(\sqrt X)$ more. Taking $\eta$ small and using $\log N\asymp h^{1/3}$ gives the first estimate.

For the second estimate we use the [original quantile theorem](../05-values-and-exceptions/median-and-coverage-bounds.md). If $\sqrt X/U^2$ is bounded, a positive proportion of targets is retained and $H(X)\asymp H(U)$, so the original theorem suffices. We may therefore assume $\sqrt X/U^2\to\infty$. Any sequence along which the conclusion could fail has a subsequence in one of these two cases.

Discard targets with $p\le C_1U^2$, losing at most $O(U^4)$ of them. For a sufficiently large constant $C_1$ and each relevant $(d,j,h)$, the added copies of the main numerator outnumber all other entries combined. Indeed, the sum of the other numerators is $O(1+h)$ by the stabilization argument above. Hence $R_3$ depends only on $(d,j,h)$, regardless of how many additional copies of the main numerator are used. On integer plateaus, $2h<p-1$ rules out half-integer optimizers with nonintegral entries.

Transfer all these positions to a common interval of smaller minimum sums by taking $C_2 U^2\le p\le 2C_2 U^2$ with $C_2$ sufficiently large. Each position occurs at least $c U^2$ times in this interval. To see this, put $T=p/\sqrt d$. For all five other denominators $e$, simultaneously require the fractional part of $`\sqrt e\,T`$ to exceed $0.9$. By [joint equidistribution for the six lattices](../../../01-bounds/error-distribution.md), for every fixed residue $j$ a positive proportion of the values of $p$ qualify. For every $e$,
```math
 \sqrt e/2+0.9/\sqrt e\ge\sqrt{1.8}>\sqrt7/2.
```
By the [estimate under a strict upper bound on the sum](comparing-two-sampling-laws.md), all these plateaus contain every nonnegative deficit $h\le C U^2$. The bounded negative deficits may be ignored.

These smaller targets are all bounded by a fixed multiple of $U^4$. By the original quantile theorem we can choose the lower and upper constants in this range so that the proportion violating the second estimate is arbitrarily small. The number of corresponding exceptional positions can therefore be made at most an arbitrarily small constant times $U^2$. In the original range each position occurs at most $O(\sqrt X)$ times. Dividing by the number of retained targets proves the result. The constants can be chosen uniformly. Equivalently, if for some $\delta$ no pair of bounds worked, we could take a sequence of counterexamples with successively wider admissible intervals. Both types of subsequence above would lead to a contradiction.

**Worst case.** With no upper bound on the target, let $J(A)=\max_{1\le K_3\le A}R_3$. Section 3 gives the first three values. There exists an absolute constant $c>0$ such that for sufficiently large $A$,
```math
 \frac{\log A}{(\log\log A)^2}\ll J(A)\ll A\exp\!\left(-c\frac{\log A}{\log\log A}\right).
```
For the upper bound substitute $h\ll A^2$ into the [pointwise worst-case bound on the number of exceptions](../05-values-and-exceptions/maximum-exception-count.md). The function on the right is eventually increasing. Bounded deficits and positive offsets have an absolute bound on the number of exceptions. For the lower bound consider only the first $\eta A^2$ targets. By the [upper bound for the restricted count at every target](three-values-estimates-and-limit-laws.md), $K_3(M)\ll\sqrt M$, choosing $\eta$ small includes all these targets with $K_3>0$. Then apply the lower bound on the number of exceptions from the earlier estimate of the maximum.

**A fixed power saving remains open.** We have proved $J(A)=o(A)$, so along any sequence of targets with $K_3\to\infty$ we have $R_3/K_3\to0$. Can we obtain the uniform bound $J(A)=O(A^{1-\delta})$ for some fixed $\delta>0$? Since $h\ll A^2$, a bound $R_3\ll h^{1/2-c}$ for all large deficits would give $\delta=2c$. The existing [divisibility conditions](../05-values-and-exceptions/improving-the-exponent.md#part-one-divisibility-conditions-and-explicit-exponents) and [small-prime conditions](../05-values-and-exceptions/improving-the-exponent.md#part-two-simple-roots-at-small-primes-and-their-coverage) cover some deficits. The extension in Part II, Section 5 to all sufficiently large deficits on the five noninteger lattices still depends on the generalized Riemann hypothesis for Dedekind zeta functions of number fields.
