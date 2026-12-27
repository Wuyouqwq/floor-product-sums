# Why can the number of exact optimizers be 53 but never 54?

Given a positive integer target $M$, minimize the sum over all finite-dimensional nonnegative real vectors satisfying $\Phi(x)\ge M$, and denote the minimum by $g(M)$. A solution with $T(x)=g(M)$ and $\Phi(x)=M$ is an exact optimizer. Let $N(M)$ count these up to permutation and insertion or deletion of zeros. Now fix a count $r$ and ask how many targets give this count.
```math
\mu(r)=\#\{M\in\mathbb Z_{\ge1}:N(M)=r\}.
```

**$N(M)$ takes every value from 1 through 53, and the smallest missing positive integer is 54.** For 55, exactly three targets satisfy $N(M)=55$. The proof has two steps. We first identify the counts that recur infinitely often, then bound the finite search required for all other sources. To test 54 we need only check integral minimum sums through 131.

The second column gives exact frequencies for $1\le M\le10^{12}$, and the third gives the conclusion for all positive integer targets. A zero in the second column alone cannot rule out a later occurrence.

| Count $r$ | Frequency for $M\le10^{12}$ | All positive integer targets | Least $M$ |
|---:|---:|---|---:|
| [12](../../reader.html#inverse/12) | 802,503 | Infinitely many | 310 |
| [13](../../reader.html#inverse/13) | 1 | Only 241 | 241 |
| [14](../../reader.html#inverse/14) | 462,635 | Infinitely many | 387 |
| [29](../../reader.html#inverse/29) | 3 | 158, 611, 684 | 158 |
| [47](../../reader.html#inverse/47) | 2 | 880, 1,057 | 880 |
| [53](../../reader.html#inverse/53) | 126,231 | Infinitely many | 906 |
| [54](../../reader.html#inverse/54) | 0 | None | — |
| [55](../../reader.html#inverse/55) | 3 | 445, 966, 1,199 | 445 |
| [1,024](../../reader.html#inverse/1024) | 1,004 | Infinitely many | 22,954,231 |

Here 54 is the **count**. For the [target M = 54](../../reader.html#score/54) one can compute $g(M)$ and $N(M)$ as usual. The other extreme, $N(M)=0$, also occurs infinitely often. The first example is [M = 58,324](../01-minimum-sum/when-exact-optimizers-do-not-exist.md), where the unique vector of minimum sum satisfying $\Phi\ge M$ has $`\Phi=58\,325`$.

**Restricting which optimizers we count changes the range.** Keep $g(M)$ fixed but count only exact optimizers with at most two distinct positive values. [The count first equals 54 at M = 1,360,159,208,100](54-with-at-most-two-values.md). This restricted count takes every nonnegative integer value. Allowing up to three distinct positive values gives 54 for the first time at [M = 2038](../../reader.html#score/2038). We return to counting all exact optimizers below.

## Why is $M=241$ the unique solution of $N(M)=13$?

The [calculation for M = 241](../../reader.html#score/241) gives $g(241)=23$. With 23 ones we have $\Phi=\binom{23}2=253$, so we need to decrease $\Phi$ by 12.

Merging $a$ ones into a single entry $a$ preserves the total contribution from pairs with the other integer entries and decreases $\Phi$ by $\binom a2$. For example, forming a 4 decreases it by 6. We therefore start by partitioning 12 into positive triangular numbers $1,3,6,10,\ldots$.

- With neither 6 nor 10, use zero through four 3s and make up the rest with ones, giving five possibilities.
- With one 6 there are three possibilities for the remainder. Two 6s give one possibility and one 10 gives another.

This gives ten partitions. Only the partition using exclusively parts of size 1 requires twelve 2s, whose sum 24 exceeds 23. Thus **nine integral solutions** remain.

There are also **four half-integral solutions with nonintegral entries**. Write $a^{[b]}$ for $b$ copies of $a$.

```math
\begin{array}{ll}
(5/2,2^{[10]},1/2), & (2^{[9]},(3/2)^{[2]},1^{[2]}),\\[0pt]
(2^{[10]},3/2,1,1/2), & (2^{[10]},1^{[2]},(1/2)^{[2]}).
\end{array}
```

The [exact counting formula](from-the-minimum-sum-to-the-count.md) excludes other real vectors, giving $9+4=13$ in total. For [M = 1879](../../reader.html#score/1879) the minimum sum is 62 and the deficit from the reference value is again 12. All ten integer partitions are now admissible, yet there are no solutions with nonintegral entries. Thus even at the same deficit the minimum sum matters. Uniqueness requires the global criterion below.

## Which counts recur infinitely often?

**Inverse counting theorem.** For every positive integer $r$, $\mu(r)=\infty$ if and only if an entry in one of the following 24 columns equals $r$. Otherwise only finitely many targets need checking, with a search range computable from $r$. Each column fixes a lattice and a numerator residue. Its index $h$ is the reference value minus the target.

Write the minimum sum as $p/\sqrt d$ with numerator $p=dn+j$, where $0\le j<d$. The reference vector of $n$ copies of $\sqrt d$ and one entry $j/\sqrt d$ gives $H_d(p)=d\binom n2+nj$. Put $h=H_d(p)-M$. When $h<0$ the target exceeds the reference value.

| $d$ | Columns | Starting index | Meaning of each term |
|---|---:|---|---|
| 1 | 1 | $h=0$ | Number $P(h)$ of unordered partitions of $h$ into positive triangular numbers, with $P(0)=1$ |
| 2 | 2 | $h=0$ | [Solutions on the square-root-of-two lattice](from-the-minimum-sum-to-the-count.md), separated by $j$ |
| 3 | 3 | $h=0$ | [Lattice solutions at a fixed numerator residue and index h](recurring-counts.md) |
| 5 | 5 | $j=0$ starts at $-1$, all others at 0 | As above |
| 6, 7 | 6, 7 | $j=0$ starts at $-2$, all others at $-1$ | As above |

For example, at [M = 310](../../reader.html#score/310) we have $g(M)=15\sqrt3=45/\sqrt3$ and reference value 315, so $(d,j,h)=(3,0,5)$ and there are 12 exact optimizers. For minimum sum $19\sqrt3$ the reference value is 513, and [M = 508](../../reader.html#score/508) corresponds to the same index, again with 12 solutions. Adding four copies of $\sqrt3$ gives the bijection between the two sets.

**Sufficiency for infinite recurrence.** Fix a column and an index $h$ and increase the numerator by $d$ at each step. Whenever the candidate sum is indeed minimal, in the nonintegral cases adding or deleting copies of the main coordinate value gives a bijection between lattice solutions. In the integral case, once $p\ge\max(12,2h+2)$, all integer partitions can be completed to the required sum and no half-integral vector with a nonintegral entry can attain the target. The [distribution theorem for minimum sums](../../04-computations/plateau-and-mixed-radical-frequencies.md) shows that for every fixed residue a positive proportion of candidate sums are minimal. Shifting the threshold for comparison with the maximum at smaller sums by a fixed $h$ moves the endpoints of the critical intervals by only $O(1/p)$ and does not change the limiting proportion. Thus every entry recurs infinitely often.

**Why do the other sources require only finitely many checks?** By the [classification of all real optimizers](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) we must also consider the following cases.

1. Positive offsets, mixed radicals and the special case $M=213$ yield only counts from 0 to 6, all the positive ones already in the table. The corrections for $M=17,31$ concern just two fixed targets.
2. Two additional solutions off the $1/\sqrt2$ lattice require $4\mid p,\ p\ge20,\ p=2h+8$. For each $h$ there is only one $p$ to check.
3. Integral minimum sums $k<12$ can be enumerated directly. All remaining cases that can change $P(h)$ satisfy $12\le k\le2h+1$. Check only targets with $g(M)=k$, adding the integral count to the count of half-integral solutions with nonintegral entries.

Only an initial segment of each column is needed. For $d=2$ the count increases strictly every two indices. For $d=3,5,6,7$ the count never decreases beyond the first few positions. See the [complete classification of adjacent changes](largest-one-step-drop.md). All these sequences tend to infinity, which also follows directly from the [pointwise estimates](../03-growth-and-records/pointwise-bounds.md).

For an integral minimum sum we also need a lower bound valid for all $k$. Let $q(h)$ count triangular partitions without the part 1, using only $3,6,10,15,\ldots$. Since $a\le\binom a2$ for $a\ge3$, the nonunit entries required by such a partition sum to at most $h$. When $g(M)=k$ we have $h\le k-2$, so ones can complete the sum. Appending a 3 gives $q(h+3)\ge q(h)$. Taking zero, one or two 10s to match the residue modulo 3 and using only 3s and 6s for the remainder already proves $q(h)\to\infty$. We may stop once three consecutive lower bounds exceed $r$. This proves finiteness in the inverse counting theorem.

## The search range for excluding 54

The lower bound above gives $q(66),q(67),q(68)=106,88,56$. Thus for integral $g(M)$ we need only consider $h<66$, and the largest $k$ that can alter the ordinary triangular partition count is $2\times65+1=131$. Both columns for $d=2$ exceed 54 at $h=18,19$. For the other four denominators all their columns exceed 54 at $h=12,7,4,4$, respectively, and never decrease thereafter.

Combining these short columns with the cases of two extra solutions off the lattice for $d=2$ leaves **13, 29, 47 and 54** missing among 1 through 54. The corrections at $M=17,31$ give only the already represented counts 4 and 2. Finally checking the finite set of integral minimum sums gives the following table.

| $r$ | Targets found in the additional check | $\mu(r)$ |
|---:|---|---:|
| 13 | 241 | 1 |
| 29 | 158, 611, 684 | 3 |
| 47 | 880, 1,057 | 2 |
| 54 | None | 0 |

Run the following program in the [lab](../../lab/README.md) directory. It uses the project's minimum-sum and counting formulas. To reduce branching, the program allows a zero at negative indices with no solutions. Only positive counts are tested here.

~~~python
from math_ai.theory.prices import query,grid,H
from math_ai.theory.counts import count, sqrt2_count, stable
# q uses only parts 3, 6, 10, 15, etc. Prefix sums allow any number of 1s.
q=[1]+[0]*68
for j in range(3,13):
    w=j*(j-1)//2
    for h in range(w,69): q[h]+=q[h-w]
assert q[66:]==[106,88,56]
possible=set(range(1,7))
for h in range(66):possible.add(sum(q[:h+1]))
for j in (0,1):
    assert min(sqrt2_count(j,18),sqrt2_count(j,19))>54
    for h in range(18):
        v=sqrt2_count(j,h)
        possible.add(v)
        if not j and h>=6 and h%2==0:
            p=2*h+8
            if grid(query(H(2,p)-h)[2])==(2,p):possible.add(v+2)
for d,K in [(3,12),(5,7),(6,4),(7,4)]:
    assert min(stable(d,j,K) for j in range(d))>54
    for j in range(d):
        for h in range(-2,K):possible.add(stable(d,j,h))
missing=sorted(set(range(1,55))-possible)
assert missing==[13,29,47,54]
hits={r:[] for r in missing}
for k in range(2,132):
    top=H(1,k); r=query(top)
    assert grid(r[2])==(1,k)
    for h in range(min(66,1+top-r[0])):
        v=count(top-h)
        possible.add(v)
        if v in hits: hits[v].append(top-h)
print(hits)
assert hits=={13:[241],29:[158,611,684],47:[880,1057],54:[]}
print('Still missing', sorted(set(range(1,55))-possible))
assert 54 not in possible
assert set(range(1,54))<=possible
~~~

## Complete inverse results for $1\le r\le5000$

The [inverse query page](../../reader.html#inverse/13) gives first occurrences and the classification over all targets. For infinitely recurring counts it also gives the actual frequency for $M\le10^{12}$. For counts occurring finitely often it lists every target.

| Range of positive integers $r$ | Infinitely often | Finitely often and at least once | Never |
|---|---:|---:|---:|
| 1 to 100 | 77 | 12 | 11 |
| 1 to 500 | 219 | 79 | 202 |
| 1 to 1,000 | 305 | 159 | 536 |
| 1 to 5,000 | 557 | 458 | 3,985 |

Of the 458 attainable counts occurring finitely often, 419 occur once, 34 twice and 5 three times. Raising the upper limit on the **count** to [27,791,955,539,139,291](../proofs/03-inverse-counts/upper-bounds-on-finite-multiplicities.md) still gives at most three occurrences for every finitely occurring count. Only 29, 55, 94, 337 and 874 occur exactly three times. For arbitrary $r$ the proved [general bound](../proofs/03-inverse-counts/a-double-logarithmic-bound.md) is
```math
\mu(r)<\infty\quad\Longrightarrow\quad
\mu(r)=O\bigl(B^2\log(2B)\bigr),\qquad B=1+\log\log(3r).
```
It remains conjectural that for every positive integer $r$, finiteness of $\mu(r)$ implies $\mu(r)\le3$. Within [one plateau of g](largest-one-step-drop.md) the bound of three has been proved.

For $r\le5000$ the three values $q(168),q(169),q(170)$ all exceed 5,000. Integral minimum sums need checking only through 335. For $d=2$ it suffices to check through indices $60,61$, and for the other four denominators through $60,32,25,21$, respectively. First determine which counts recur infinitely often, then search in increasing order of minimum sum for first occurrences. The program raises an error if it reaches its search limit without finding a known attainable count.

Run [inverse.py](../../lab/math_ai/theory/inverse.py) in the computation directory. The first line queries the conclusions for all positive integer targets. The second also counts occurrences for $M\le10^{12}$ by traversing the plateaus of $g$. The two lines can be pasted together. Classification and frequency calculations use integers. Only the approximate coefficients below are displayed in floating point.

~~~powershell
python -B -X utf8 -m math_ai.theory.inverse 13 29 54 55 1024
python -B -X utf8 -m math_ai.theory.inverse 12 13 14 1024 --through 1000000000000
~~~

## Frequency of a fixed count

For fixed $r$, the number of targets in $1\le M\le X$ satisfying $N(M)=r$ is
```math
\#\{1\le M\le X:N(M)=r\}=c_r\sqrt X+O_{r,\epsilon}(X^\epsilon),\qquad \epsilon>0.
```
Here $c_r>0$ holds precisely for infinite recurrence. For $r\ge7$ count each position equal to $r$ in the 24 columns once, with weight
```math
w_d(0)=\sqrt{2/d}\prod_{\substack{e=1,2,3,5,6,7\\e\ne d}}
[1+e/2-\sqrt{de}/2]_0^1 .
```
Brackets denote clipping to the interval from 0 to 1. The sum of these weights is $c_r$. Each position has fixed $h$, so the critical intervals involve only $O_r(\log X)$ candidates. Elsewhere apply the [frequency error bound for minimum sums](../../01-bounds/frequencies-and-counting-errors.md) directly. The other corrections affect only finitely many targets for fixed $r$. For $r\le6$ also add the corresponding positive-offset frequencies according to the [count table for right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md). For $r=0$ use the frequency of targets without exact optimizers directly.

For instance, the count 1,024 recurs infinitely often only at the fixed position $j=3,h=12$ on the lattice for radicand 7. The coefficient is approximately $0.0010508174$. For targets up to one trillion the leading term predicts about 1,051 occurrences, compared with the actual 1,004. The estimate supplies no usable error constant.

**Two sampling schemes.** Sample uniformly from counts satisfying $1\le r\le Y$ and $\mu(r)>0$. As $Y$ increases, the probability of $\mu(r)=1$ tends to 100%. Instead sample a target uniformly from $1\le M\le X$. As $X$ increases, the probability of $\mu(N(M))=\infty$ tends to approximately **94.06%**. The first scheme counts each attainable value once, while the second weights it by the number of corresponding targets.

[Proofs for both sampling schemes](../proofs/03-inverse-counts/sparsity-of-attainable-counts.md#part-one-basic-estimates-and-two-sampling-schemes) · [Sparsity and precise asymptotics of attainable counts](../proofs/03-inverse-counts/sparsity-of-attainable-counts.md#part-two-exact-cutoffs-and-asymptotics-for-distinct-counts) · [The two targets with count 97](two-targets-with-97-exact-optimizers.md)
