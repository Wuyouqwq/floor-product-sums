# How far can the exact count fall when the target decreases by 1 on a plateau?

**On any one plateau of $g$, decreasing the target by 1 can lower the number of exact optimizers by at most 908. Decreasing it by 2 or 3 never lowers the count. Decreasing it by 4 or more always raises the count.** Here $g(M)$ is the minimum sum subject to $\Phi(x)\ge M$, and $N(M)$ counts only solutions with $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros.

Let $M$ be the larger target and $u$ the difference between the targets. Throughout, we compare counts in the direction of **decreasing targets**,
$$
N(M-u)-N(M),\qquad M>u\ge1,\qquad g(M-u)=g(M).
$$
The assertions above hold for all positive integer targets satisfying these conditions. We first give examples attaining the bounds, then the complete criteria, followed by exact frequencies for $M\le10^{12}$ and asymptotic frequencies as the limit tends to infinity.

For example, throughout $19{,}326\le M\le19{,}460$ we have $g(M)=140\sqrt2$. Starting at the right endpoint and decreasing $M$ by 1 at a time, we see $N(M)$ fall 61 times on this plateau. The table shows three key steps.

| $M\to M-1$ | $N(M)\to N(M-1)$ | Change |
|---|---:|---|
| [19,356](../../reader.html#score/19356) → 19,355 | 97,817 → 96,909 | Down 908, the largest single-step drop on any plateau |
| [19,340](../../reader.html#score/19340) → 19,339 | 232,233 → 232,241 | Up 8 after a drop at every previous step starting at an even target |
| [19,338](../../reader.html#score/19338) → 19,337 | 257,899 → 257,594 | Down 305, the last drop on this plateau |

[Explore all 61 drops](../../reader.html#compare/drops). The ten rightmost targets on this plateau also show why a difference of 3 need not give a strict increase.

| $M$ | 19,460 | 19,459 | 19,458 | 19,457 | 19,456 | 19,455 | 19,454 | 19,453 | 19,452 | 19,451 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $N(M)$ | 2 | 1 | 4 | 2 | 6 | 4 | 11 | 7 | 16 | 11 |

For $M$ equal to 19,460, 19,458 and 19,454, we have $N(M)=N(M-3)$ with common values 2, 4 and 11, respectively. **Across all plateaus these are the only three relative positions where targets 3 apart can have equal counts.** The same positions recur on other plateaus.

## Why can a lower target have fewer exact optimizers?

The smallest example is $g(12)=g(11)=4\sqrt2$. We list only the numerators below. Divide each coordinate by $\sqrt2$.

- For $M=12$ the two exact optimizers are $(2,2,2,2)$ and $(2,2,2,1,1)$. Splitting a 2 into two 1s preserves the total contribution to $\Phi$ from pairs with the other three 2s.
- For $M=11$ the unique exact optimizer is $(3,2,2,1)$. Starting with four 2s, change two of them to a 3 and a 1. Their total contribution from pairs with the two remaining entries is unchanged, while their mutual contribution drops from $\lfloor4/2\rfloor=2$ to $\lfloor3/2\rfloor=1$.

Counting all optimizers subject to $\Phi(x)\ge11$ also includes the two solutions with $\Phi(x)=12$, for a total of three. Lowering the target on a plateau never reduces the total number of optimizers, yet the exact count can fall, even to zero. For example, lowering the target from [58,325](../../reader.html#score/58325) to 58,324 leaves a unique optimizer with $\Phi(x)=58{,}325$, and the exact count falls from 1 to 0.

## Complete criteria for comparing adjacent targets

Take $u=1$ and first use the [minimum-sum formula](../01-minimum-sum/minimum-sum-formula.md) to verify $g(M-1)=g(M)$. If the minimum sum is $p/\sqrt d$, put
$$
p=dk+j,\qquad 0\le j<d,\qquad H_d(p)=d\binom k2+kj,\qquad h=H_d(p)-M .
$$
Here $H_d(p)$ is the sum of the floored pairwise products of a vector with $k$ copies of $\sqrt d$ and one entry $j/\sqrt d$. It can lie slightly below the right endpoint of the plateau. The table defines $h$ using the larger target $M$. For an integral minimum sum it uses the index $w=h+1$ corresponding to $M-1$. For example, $140\sqrt2=280/\sqrt2$ gives $H_2(280)=19{,}460$, so the largest drop occurs at $h=19{,}460-19{,}356=104$.

| Minimum sum $g(M)$ | $N(M-1)<N(M)$ | $N(M-1)=N(M)$ |
|---|---|---|
| [Integer $p$](../proofs/02-counts-on-a-plateau/monotonicity-on-integer-plateaus.md) | Never | $w\in\{1,2,4,5,7,8,11,14,17\}$ with $w<\lfloor p/2\rfloor$, and also $(p,w)=(12,7)$ |
| [$p/\sqrt2$](../proofs/02-counts-on-a-plateau/root-2-last-drop.md) | $j=0$ and either $h=0,2,\ldots,118$ or $122$ | $j=1$ and $h=1,4$ |
| [$p/\sqrt3$](../proofs/02-counts-on-a-plateau/root-3-two-drops.md) | $j=0$ and $h=0,3$, except $M=18$ | $j=0$ and $h=6,12$, and also $M=18$ |
| [$p/\sqrt5$](../proofs/02-counts-on-a-plateau/root-5-only-drop.md) | $j=0$ and $h=0$ | $(j,h)=(0,5),(2,0),(4,1)$ |
| [$p/\sqrt6$](../proofs/02-counts-on-a-plateau/root-6-only-tie.md) | Never | $j=0$ and $h=0$ |
| [$p/\sqrt7$](../proofs/02-counts-on-a-plateau/root-7-strict-increase.md) | Never | Never |
| [Mixed radicals](../01-minimum-sum/when-exact-optimizers-do-not-exist.md) | From 1 to 0 whenever $g(M-1)=g(M)$ | Never |

The count increases strictly at every unlisted position. By the [complete classification of real optimizers](from-the-minimum-sum-to-the-count.md) all other plateaus are singletons. At $M=17$ there are two additional solutions off the lattice, giving $N(18)=N(17)=4$. The target $M=31$ forms a plateau of its own. The two solutions off the $1/\sqrt2$ lattice can enter the count only upon reaching the left endpoint, where $h$ is even, so they do not change any comparison in the table.

**When $N(M)$ and $N(M-1)$ are both positive, there are exactly $61+2+1=64$ positions at which the count drops.** Each position is specified by $(d,j,h)$ and occurs on infinitely many plateaus. The [existence argument for a fixed residue](recurring-counts.md) applies equally to $d=2$, and the positive frequencies proved below give another proof. In this case we also have $N(M-1)\ge N(M)/2$, with equality in the step from 12 to 11.

## When are counts equal for targets at least 2 apart?

Suppose $u\ge2$ and $g(M)=g(M-u)$. The table lists all cases of $N(M)=N(M-u)$. In every other case $N(M-u)>N(M)$.

| Difference $u$ | Condition for $N(M-u)=N(M)$ |
|---|---|
| 2 | The minimum sum is integral with two consecutive ties, or it is $p/\sqrt3$ with $j=0,h=0$ |
| 3 | The minimum sum is $p/\sqrt2$ with $j=0$ and $h=0,2,6$ |
| At least 4 | None |

**Proof.** For an integral minimum sum there are at most two consecutive ties. For instance, [$M=13,14,15$](../../reader.html#score/14) have $g(M)=6$ and $N(M)=1$. The cases $d=6,7$ follow directly from the adjacent comparisons. A plateau with mixed radicals contains at most two targets.

For $d=3$ we need only the initial terms $4,2,4,11,8,12,20$ of the column for residue 0. From $h=4$ onward all ties are isolated single steps. For $d=5$ the only column with a drop begins at $h=-1$ with $1,11,7,16,20,\ldots$, and all other ties are likewise separated. The single-step drops are 2 or 3 for $d=3$ and 4 for $d=5$.

For $d=2$ the sequence with $j=1$ has no consecutive ties. The sequence with $j=0$ [increases strictly over every two steps](../proofs/02-counts-on-a-plateau/injections-and-step-sizes.md), so we need only compare steps of lengths three and five. Once five steps give a strict increase, any even number of additional steps preserves it. Adjacent terms already increase strictly for $h\ge123$, so the earlier cases require comparisons only through index 127. The program below verifies that three steps give ties only in the three cases in the table, five steps never give a tie, and the largest single-step drop is 908. The two extra solutions off the lattice can enter only at the end, whereas the final indices of the three-step ties are all odd. Thus the conclusions are unchanged.

**On a single plateau any count occurs at most three times.** For an integral minimum sum this follows from the bound on consecutive ties, with equality for $M=13,14,15$. For $d=2$ the two subsequences defined by the parity of $h$ each increase strictly, so a count can occur at most twice. The remaining cases follow directly from the tables.

Across plateaus, the [inverse counting theorem](why-54-never-occurs.md) gives a necessary and sufficient condition for a count to occur infinitely often. It remains a [conjecture](../proofs/03-inverse-counts/upper-bounds-on-finite-multiplicities.md) that any count occurring only finitely often occurs at most three times in total across all plateaus.

## Exact statistics for targets up to one trillion

For every adjacent pair satisfying $1<M\le10^{12}$ and $g(M-1)=g(M)$, make one comparison from $M$ to $M-1$. Sum over the plateaus using the [comparison of minimum sums up to one trillion](../../04-computations/corrections-through-one-trillion.md) and the criteria above.

| Outcome | Frequency |
|---|---:|
| Strict increase | 999,930,244,321 |
| Tie | 15,299,154 |
| Drop for $d=2$ | 48,336,954 |
| Drop for $d=3$ | 802,561 |
| Drop for $d=5$ | 57,015 |
| Drop from 1 to 0 on a plateau with mixed radicals | 1,565 |
| Total | 999,994,741,570 |

The total equals $10^{12}$ minus the number of plateaus, 5,258,430. There are 49,198,095 drops, with a combined decrease of 14,708,786,855. **Only a small proportion of adjacent pairs exhibit a drop. Yet all 61 drops occur on every sufficiently long plateau with $d=2$ and even $p$.**

## How frequently do drops occur as the limit tends to infinity?

Following the [plateau frequency formula](../../04-computations/plateau-and-mixed-radical-frequencies.md), write $w_d=w_d(0)$. For a fixed numerator residue, the number of zero-offset plateaus with minimum sum $p/\sqrt d$ divided by $\sqrt X$ tends to $w_d$. Similarly, $G$ is the limiting number of targets with $N(M)=0$ divided by $\sqrt X$. For $M\le X$ each statistic below equals the indicated coefficient times $\sqrt X$ plus $O_\epsilon(X^\epsilon)$ for any fixed $\epsilon>0$.

| Statistic | Coefficient | Approximate value |
|---|---|---:|
| Number of drops | $61w_2+2w_3+w_5+G$ | 49.227649 |
| Number of ties | $9w_1+2w_2+2w_3+3w_5+w_6$ | 15.299648 |
| Sum of the drops | $18564w_2+5w_3+4w_5+G$ | 14721.505840 |

For example, at $X=10^{12}$ the leading term predicts about 49,227,649 drops, compared with the actual 49,198,095. The leading term gives the scale. The exact frequencies above come from adding the contributions of individual plateaus.

The key point is that for each fixed $(d,j)$, a zero-offset plateau outside the [narrow bands in the comparison of candidate sums](../../04-computations/plateau-and-mixed-radical-frequencies.md) contains the entire initial segment of fixed length needed in the table. Increasing the required length from 1 to 128 changes only the constant in the band width, affecting an additional $O(\log X)$ cases. Now apply the [error bound for frequencies](../../01-bounds/frequencies-and-counting-errors.md). For an integral minimum sum, all nine ties occur once $p$ is sufficiently large. The 61 drops for $d=2,j=0$ sum to 18,564 and the two for $d=3$ sum to 5. The isolated cases $M=17,31,59$ affect only the constant term.

## Reproducing the counts

The program below uses the existing [counting routine](../../lab/math_ai/theory/counts.py) and [merge over plateaus](../../lab/math_ai/frontier/compare_unrestricted.py). Run it in the `lab` directory with Python 3.11 or later. To check only the largest drop of 908 and the exceptions at distance 3, skip the final line computing statistics up to one trillion. The program accumulates totals in memory without writing out individual targets.

~~~python
from bisect import bisect_left
from collections import Counter
from itertools import accumulate
from math_ai.frontier.compare_unrestricted import records
from math_ai.theory.prices import FAMILIES,H,grid
from math_ai.theory.counts import sqrt2_count

B=[sqrt2_count(0,i) for i in range(129)]
D=list(range(0,120,2))+[122]
assert [h for h in range(123) if B[h]>B[h+1]]==D
assert [h for h in range(123) if B[h]>=B[h+3]]==[0,2,6]
assert all(B[h]==B[h+3] for h in (0,2,6))
assert all(B[h]<B[h+5] for h in range(123))
assert all(B[h]<=2*B[h+1] for h in D)
loss=[B[h]-B[h+1] for h in D]
assert max(loss)==908 and D[loss.index(908)]==104 and loss.count(908)==1
S=list(accumulate([0]+loss))
assert S[-1]==18564
flat={2:{1:[1,4]},3:{0:[6,12]},5:{0:[5],2:[0],4:[1]},6:{0:[0]}}
def scan(X):
    f=Counter();p=Counter();equal=Counter();first={};prev=0;bands=0
    for _,_,i,n,end in records(X):
        start=prev+1;prev=end;bands+=1
        stop=min(end,X)
        if start>=stop:continue
        price=FAMILIES[i].cost(n)
        u=grid(price)
        if not u:
            assert len(price)==2 and end==start+1
            f[0]+=1;p[0]+=1
            continue
        d,k=u;j=k%d;top=H(d,k);lo=top-stop;hi=top-start
        if d==2 and not j:
            left=bisect_left(D,lo);right=bisect_left(D,hi)
            f[d]+=right-left;p[d]+=S[right]-S[left]
            for h in (104,122):
                if lo<=h<hi:first.setdefault(h,top-h)
        if d==3 and not j:
            for h,c in [(0,2),(3,3)]:
                if lo<=h<hi and top-h!=18:f[d]+=1;p[d]+=c
            if start<=17<stop:equal[d]+=1
        if d==5 and not j and lo<=0<hi:f[d]+=1;p[d]+=4
        if d==1:
            ties=[w-1 for w in (1,2,4,5,7,8,11,14,17)
                  if w<k//2 or (k,w)==(12,7)]
        else:ties=flat.get(d,{}).get(j,())
        for h in ties:
            if lo<=h<hi:equal[d]+=1
    print(bands,dict(f),sum(f.values()),sum(equal.values()),sum(p.values()),first)
scan(10**12)
~~~
