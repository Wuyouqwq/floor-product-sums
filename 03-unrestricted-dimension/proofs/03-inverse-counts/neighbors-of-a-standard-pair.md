# An attainable neighbor within 18, even after skipping the repeated correction

For a positive integer target $M$, let $g(M)$ be the least sum of a finite vector of nonnegative reals satisfying $\sum_{i\lt j}\lfloor x_i x_j\rfloor\ge M$. Let $N(M)$ count vectors of sum $g(M)$ attaining equality, up to permutation and insertion or deletion of zeros. Write $\mu(r)$ for the number of such targets with $N(M)=r$ and $\mathcal A$ for the set of attainable counts. Let $P(h)$ count partitions into $1,3,6,10,\ldots$, with $P(0)=1$.

Each $P(h)$ [occurs infinitely often](../../02-counts-and-inverse-questions/why-54-never-occurs.md). The [gap to the next larger attainable count](gaps-after-triangular-partition-counts.md) is at most 12. What happens if we skip $P(h)+5$? Among counts above $P(h)$, this is the only one that can come from two different integer minimum sums at the same deficit $h$ when both sums are at least 12.

**Theorem 1.** For every integer $h\ge0$,
```math
\boxed{\mathcal A\cap\{P(h)+j:j\in\{2,3,8,11,12,18\}\}\ne\varnothing.}
```
In particular, whenever $P(h)+5$ occurs, there are at least two distinct attainable counts in the next 18 integers after $P(h)$. The bound 18 is best possible even if we require $\mu(P(h)+5)=2$.

At $h=101$ we have $P(h)=9\,013$. Only two of the next 18 integers occur. The table lists every target for each.

| Offset | Count | All targets |
|---:|---:|---:|
| 5 | 9,018 | 19,799 and 20,200 |
| 18 | 9,031 | 18,814 |

We will also describe the counts that can occur alongside the two standard targets for $P(h)+5$. At the same deficit there are exactly ten patterns up to offset 12. Nine have positive density. The tenth, seen at $h=101$, requires a separate analysis of rounding.

## 1. Which comparisons decide the question?

For an integer $L\ge-1$ set
```math
k_L=2h-L,\qquad M_L=\binom{k_L}{2}-h.
```
We say that $L$ **works** if $k_L\ge12$, $M_L\ge1$ and $g(M_L)=k_L$. The standard pair uses $k_0=2h$ and $k_2=2h-2$. Whenever $L$ works, the [integer plateau formula](counts-that-occur-twice.md) gives $N(M_L)=P(h)+Q(L)$. The beginning of the [correction sequence](../02-counts-on-a-plateau/the-only-repeated-correction.md) is

| $L$ | $-1$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $Q(L)$ | 2 | 5 | 3 | 5 | 11 | 8 | 12 | 17 | 18 | 28 | 30 |

All subsequent steps are strictly increasing. Values $L\lt-1$ give correction zero.

For $m=2,3$ write $a_m=\sqrt m-m/2$. Put
```math
a=a_2=\sqrt2-1,\quad b=a_3=\sqrt3-\tfrac32,\quad w=\tfrac12+b,
\qquad x=\{2h\sqrt2\},\quad y=\{2h\sqrt3\}.
```
In these phase formulas braces denote fractional parts. At $k_L$ the two phases are $`\{x-La\}`$ and $`\{y-Lw\}`$. Write $C_m(L)$ for the comparison
```math
M_L>H_m(\lfloor k_L\sqrt m\rfloor),\qquad
H_m(mn+r)=m\binom n2+nr,\quad 0\le r\lt m .
```

Each comparison is necessary for $L$ to work. Indeed, the vector of $n$ copies of $\sqrt m$ and one entry $r/\sqrt m$ attains $H_m(mn+r)$ at a sum below $k_L$ when $mn+r=\lfloor k_L\sqrt m\rfloor$. Write $k=k_L$ and $`\theta=\{k\sqrt m\}`$. Then
```math
2M_L-2H_m(\lfloor k\sqrt m\rfloor)
=-L+\frac{2k(\theta-a_m)}{\sqrt m}
 -\left(\theta+\frac{\theta^2}{m}+\frac{r(m-r)}m\right). \tag{1}
```
If $\theta\le a_m$, the right side is at most 1. Being an even integer, it cannot be positive. This also handles $L=-1$.

For $h\ge200$ and $-1\le L\le7$, both comparisons together are sufficient by the [two square root theorem](two-square-roots-and-five-triples.md). Indeed $k\ge2h-7$ and $h+1\le(\sqrt5-1)(2h-7)/2$. In this range $\theta>a_m+0.02$ guarantees $C_m(L)$, since the parenthesis in (1) is at most 2 and $2\cdot393\cdot0.02/\sqrt3>9$.

## 2. A cover that avoids 5

Assume $h\ge200$. In the two tables the entries are **offsets** $Q(L)$, so for instance 11 denotes the test at $L=3$. Each row lists a selection of offsets for which the corresponding phase exceeds its threshold by more than $0.02$ throughout the indicated interval.

| Range of $x$ | Safe for $\sqrt2$ |
|---|---|
| $(0,0.05)$ or $(0.88,1)$ | 3, 11, 12 |
| $(0.05,0.20)$ | 2, 3, 11 |
| $(0.20,0.40)$ | 2, 3, 8 |
| $(0.40,0.55)$ | 2, 8, 18 |
| $(0.55,0.88)$ | 12, 18 |

| Range of $y$ | Safe for $\sqrt3$ |
|---|---|
| $(0,0.19)$ | 2, 3, 11, 12 |
| $(0.19,0.60)$ | 3, 8, 12 |
| $(0.60,0.92)$ | 2, 8, 11, 18 |
| $(0.92,1)$ | 2, 11, 12, 18 |

For example, on $0.55\lt x\lt0.88$ we have $`\{x-5a\}=x-5a+2`$ and $`\{x-7a\}=x-7a+3`$. Both exceed $a+0.02$ and stay below 1. The other rows follow by the same endpoint comparisons. Throughout the article one may use $1.41421356\lt\sqrt2\lt1.41421357$ and $1.73205080\lt\sqrt3\lt1.73205081$. Irrationality rules out the rational subdivision points.

Every row of the first table meets every row of the second. A common offset has passed both comparisons, so it occurs. Among $6\le h\lt200$ only $6,7,8,20$ fail to produce any of the six offsets by this construction, as verified in Section 5. For $h\le8$ and $h=20$ use $P(8)=4$, $P(20)=25$ and the fact that [every count from 1 through 53 occurs](../../02-counts-and-inverse-questions/why-54-never-occurs.md). This proves the upper bound in Theorem 1. Section 5 verifies sharpness.

## 3. The ten patterns around a standard pair

Call $h\ge7$ **paired** if both 0 and 2 work. For such an $h$ let $E(h)$ consist of the positive offsets through 12, other than 5, furnished by working indices at this same deficit. This definition is local. Another deficit or another lattice can supply an offset absent from $E(h)$. For example, $h=32$ is paired and $P(32)+5=97$ [occurs exactly twice](counts-that-occur-twice.md). Yet $P(32)+3=95$ occurs infinitely often.

**Theorem 2.** At every paired $h$ the set $E(h)$ is a subset of $`\{2,8,12\}`$ or is $`\{11\}`$ or $`\{11,12\}`$. All ten possibilities occur. In particular, 3 is forbidden, and 11 excludes both 2 and 8. If $E(h)$ is empty, the least positive offset other than 5 furnished at this deficit is 18, with the single exception of $h=20$, where it is 30.

The number of empty patterns through $H$ is $O(\log H)$. To give the other nine densities put
```math
u=5a-2,\quad v=3-7a,\quad d=u+v=1-2a,\qquad
s=\tfrac12-2b,\quad r=3b-\tfrac12 .
```
The table gives the density among **all** $h$ of the event that $h$ is paired and $E(h)$ has the specified value. Where several sets share a row the density applies to each separately.

| Value of $E(h)$ | Density |
|---|---:|
| $`\{2\}`$ | $2us$ |
| $`\{8\}`$ | $2ur$ |
| $`\{11\}`$ | $dr$ |
| $`\{12\}`$, $`\{2,8\}`$, $`\{8,12\}`$ | $dr+2us$ |
| $`\{2,12\}`$, $`\{2,8,12\}`$ | $2vs$ |
| $`\{11,12\}`$ | $4ds$ |

**The global distribution.** Replace the condition of being paired by $\mu(P(h)+5)=2$, and replace $E(h)$ by
```math
E_{\mathrm{all}}(h)=\{1\le j\le12:j\ne5,\ P(h)+j\in\mathcal A\}.
```
The same nine densities hold for the joint events with $\mu(P(h)+5)=2$. All other patterns with this multiplicity together have density zero. For any of these events of density $\lambda$, the count through $H$ is $\lambda H+O_\epsilon(H^{7/9+\epsilon})$. Divide each density by $\rho=a(1-2b)$ for the limiting distribution conditional on $\mu(P(h)+5)=2$. The absolute exclusions and the logarithmic bound in Theorem 2 concern only the local sets.

### Why the exclusions are absolute

By necessity in (1), being paired implies
```math
a\lt x\lt2a,\qquad
y\in(b,2b)\cup(3b,1). \tag{2}
```
Indeed the first phase must exceed $a$ both at $x$ and after subtracting $2a$ modulo 1. The second must exceed $b$ both at $y$ and after subtracting $2b$ modulo 1.

No phase here can be an endpoint, since equality would give an integer relation between 1 and one square root with a nonzero coefficient of the root. Now $0\lt x-a\lt a$, so $L=1$ fails. Put $A=4a-1$. On the interval in (2), the first phase at $L=3$ can pass only for $x>A$. At $L=4$ it can pass only for $x\lt A$, and at $L=-1$ only for $x\lt1-a\lt A$. This proves the exclusions.

### Computing the areas

For densities we may replace each exact comparison in (1) by $\theta>a_m$. For each of the finitely many indices used here the difference is confined to strips of width $O(1/h)$ just above the thresholds. Through $H$ there are only $O(\log H)$ indices in these strips. On a dyadic interval $T\le h\lt2T$, two phases in the same coordinate are separated on the circle by at least a constant times $1/T$. This follows by factoring the nonzero integer $m(2n)^2-p^2$ for $1\le n\le T$ and $p$ the nearest integer to $2n\sqrt m$.

For this calculation (2) is exactly the region for a pair. Intersect one set from each of the next two tables to obtain the additional offsets. The entries follow from $`\{x-La\}>a`$ and $`\{y-Lw\}>b`$ for $L=-1,3,4,5$.

| Range of $x$ | Width | Offsets |
|---|---:|---|
| $(a,6a-2)$ | $u$ | 2, 8 |
| $(6a-2,1-a)$ | $v$ | 2, 8, 12 |
| $(1-a,4a-1)$ | $u$ | 8, 12 |
| $(4a-1,2a)$ | $d$ | 11, 12 |

| Range of $y$ | Width | Offsets |
|---|---:|---|
| $(b,1/2-b)$ | $s$ | 2, 8, 12 |
| $(1/2-b,4b-1/2)$ | $r-s$ | 8, 12 |
| $(4b-1/2,2b)$ | $s$ | 8, 11, 12 |
| $(3b,6b-1/2)$ | $r$ | 2, 8, 11 |
| $(6b-1/2,4b)$ | $s$ | 2, 8, 11, 12 |
| $(4b,1)$ | $2s$ | 2, 11, 12 |

For instance, to leave only 12, the third $x$ row can meet the last $y$ row, contributing $2us$. The last $x$ row can meet either of the first two $y$ rows, contributing $dr$. Summing products of widths gives the stated densities, adding to $\rho$. Every intersection is nonempty.

The [rectangle estimate and simultaneous exclusion theorem](counts-that-occur-twice.md) give the error terms. Counting the fixed rectangles alone costs $O(H^{3/4}\log(2H))$. Outside $O_\epsilon(H^{7/9+\epsilon})$ exceptional indices, **every** occurrence at offsets 1 through 12 has to arise from a working $L$ at the given $h$. The only two indices for 5 are 0 and 2. This proves the global distribution and explains why the example at 32 is compatible with the local exclusions.

## 4. When all four neighbors disappear

Here is an exact test for the empty pattern. For $h\ge7$ put
```math
t=2h-4,\qquad U=\lfloor t\sqrt2\rfloor,\qquad D=2t^2-U^2.
```
Then $h$ is paired with $E(h)=\varnothing$ if and only if $h$ is 20 or 43, or satisfies
```math
\boxed{D\in\{4,8\},\qquad y>3b,\qquad C_3(2),\qquad
       M_5\le H_3(\lfloor k_5\sqrt3\rfloor).} \tag{3}
```
The last two tests retain the integer comparisons even near a boundary.

Suppose first that $h\ge200$ is paired. Consider the two sides of $A=4a-1$ in (2).

* **If $x\lt A$**, the offset 8 passes the first comparison with phase margin greater than $0.02$. It also passes the second for $y\lt4b$, since the fractional part there is $y+1-4b$. If $y>4b$ and $x\lt1-a$, both tests for 2 are safe. If $y>4b$ and $x>1-a$, both tests for 12 are safe. In the last case the margins are greater than $3-7a$ and $1/2-2b$, respectively.
* **If $x>A$**, the offset 12 passes the first comparison with room to spare. It passes the second throughout the lower interval $b\lt y\lt2b$. On the upper interval $3b\lt y\lt1$, the second phase for 11 is $y-(3b-1/2)>1/2$. To have an empty pattern we therefore need the first comparison for 11 to fail and the second comparison for 12 to fail.

In the remaining case $x>A$, we have $`\{t\sqrt2\}=x-A`$. For the offset 11, $k_3=t+1$ and $\lfloor k_3\sqrt2\rfloor=U+1$. The two quantities being compared satisfy
```math
2M_3=t^2-4,\qquad 2H_2(U+1)=\lfloor U^2/2\rfloor .
```
Thus failure is equivalent to $\lceil D/2\rceil\le4$. Since $t$ is even, reducing modulo 8 leaves only 4 and 8 for the positive integer $D$. This proves the necessity of (3).

Conversely, suppose (3) holds and $h\ge200$. We have
```math
0\lt\delta=t\sqrt2-U=\frac{D}{t\sqrt2+U}\lt0.01,\qquad x=A+\delta.
```
At $L=0,2$ the first phases are $x$ and $x+1-2a$, both safely above $a$. The second phase for $L=0$ is above $3b$ and (3) checks the other one, so the pair works. Offsets 2 and 8 are excluded by $x>A$. The other two offsets 11 and 12 fail by the two comparisons just identified.

At $L=6$ the first phase is $1-2a+\delta\lt a$, ruling out 17. At $L=7$ the phases are $2-3a+\delta$ and $y-(7b-3/2)$. Both exceed their thresholds by more than $0.02$, giving 18. Finally, $\delta=O(1/h)$, so the same separation argument as in Section 3 gives the logarithmic bound. For $7\le h\lt200$ the empty pattern occurs precisely at $19,20,43,101$. Section 5 verifies (3) in this range and checks $L=6,7,8,9$ at these four deficits. This completes Theorem 2.

## 5. Integer checks

Run both blocks in order from [lab](../../../lab/README.md). The first checks all small cases in Sections 2 and 4. To test $y>3b$ put $p=\lfloor2h\sqrt3\rfloor$ and square the equivalent inequality $2(2h-3)\sqrt3>2p-9$.

~~~python
from math import isqrt
from math_ai.theory.prices import H, grid, query

def good(h, L):
    k = 2*h-L
    return k >= 12 and grid(query(H(1, k)-h)[2]) == (1, k)

def passes3(h, L):
    k = 2*h-L
    return H(1, k)-h > H(3, isqrt(3*k*k))

def special(h):
    t = 2*h-4
    p = isqrt(12*h*h)
    return (2*t*t-isqrt(2*t*t)**2 in (4, 8)
            and 12*(2*h-3)**2 > (2*p-9)**2
            and passes3(h, 2) and not passes3(h, 5))

near = (-1, 1, 3, 4, 5)
missed = []
isolated = {}
for h in range(6, 200):
    if not any(good(h, L) for L in near+(7,)):
        missed.append(h)
    if h < 7:
        continue
    empty = (good(h, 0) and good(h, 2)
             and not any(good(h, L) for L in near))
    assert empty == (h in (20, 43) or special(h))
    if empty:
        isolated[h] = [L for L in range(6, 10) if good(h, L)]
assert missed == [6, 7, 8, 20]
assert isolated == {19: [7], 20: [9], 43: [7, 9], 101: [7, 9]}
~~~

The second block verifies the correction values, the example at 32 and the sharpness example at 101. We use the [inverse classification](../../02-counts-and-inverse-questions/why-54-never-occurs.md). The recurring columns are cut off once their tails exceed 9,031, checking both parities separately at denominator $\sqrt2$. We then test the integer plateaus and the separate corrected column with denominator $\sqrt2$. On an integer plateau $h\le k-2$ because $k-1$ ones already give $\binom{k-1}{2}$. Thus $L\le h-2$, and $P(115)>9\,031$ excludes every higher deficit since $Q\ge0$.

~~~python
from itertools import accumulate
from math_ai.theory.counts import count, half_series, sqrt2_count, stable_series

def ways(cost):
    a = [1]+[0]*115
    for j in range(2, 18):
        w = cost(j)
        if w:
            for i in range(w, 116):
                a[i] += a[i-w]
    return a

P = ways(lambda j: j*(j-1)//2)
bad = [0, 0]+list(accumulate(ways(lambda j: j*(j-2))))
Q = [u-v for u, v in zip(half_series(115), bad)]
assert Q[:11] == [2, 5, 3, 5, 11, 8, 12, 17, 18, 28, 30]
assert (P[8], P[20], P[32], P[101], P[115]) == (4, 25, 92, 9013, 17850)

hits = {r: set() for r in range(9014, 9032)}
assert max(count(m) for m in range(1, 786)) < min(hits)
recurring = set(P)
for d, n in [(2, 100), (3, 85), (5, 62), (6, 50), (7, 45)]:
    for j in range(d):
        a = ([sqrt2_count(j, i) for i in range(n+1)] if d == 2
             else stable_series(d, j, n))
        assert min(a[-2:] if d == 2 else a[-1:]) > max(hits)
        recurring.update(a)
assert good(32, 0) and good(32, 2) and 95 in recurring
assert recurring.isdisjoint(hits)

for h in range(6, 115):
    for L in range(-1, h-1):
        r = P[h]+Q[L+1]
        if r in hits and good(h, L):
            hits[r].add(H(1, 2*h-L)-h)
for h in range(6, 101, 2):
    p, r = 2*h+8, sqrt2_count(0, h)+2
    if r in hits:
        m = H(2, p)-h
        if grid(query(m)[2]) == (2, p):
            hits[r].add(m)
assert {r: v for r, v in hits.items() if v} == {
    9018: {19799, 20200}, 9031: {18814}}
~~~

## 6. Two distinct positive offsets without assuming a pair

Let $G_2(h)$ be the **second smallest distinct** positive integer $j$ for which $P(h)+j$ occurs. Let $G_2^{\mathrm{loc}}(h)$ use just the offsets $Q(L)$ with $L$ working at this deficit, with value $+\infty$ if there are fewer than two. A pair at offset 5 counts only once.

**Theorem 3.** For all integers $h\ge0$,
```math
\boxed{G_2(h)\le28.}
```
In fact $G_2(h)\le12$ except at $O(\log H)$ indices through $H$. The limiting frequency of 12 exists. Away from the finitely many phase boundaries and the exceptional indices in the simultaneous exclusion estimate of Section 3, each of the offsets through 12 is decided by a finite union of rectangles, whether or not 0 and 2 both work. It is positive already from the row $`\{12\}`$ in the global distribution of Section 3.

The same bound of 28 holds locally for $h\ge9$ except at $h=20$, where Section 4 gives 30. For the remaining $h$ with $G_2^{\mathrm{loc}}(h)>18$, the first two local offsets and the first index for each possibility are as follows.

| First two local offsets | First $h$ |
|---|---:|
| 3 and 28 | 2,584,123,765,444 |
| 12 and 28 | 15,646,814,150,613,670,132,332,870 |

Consequently the best global bound through $h=2\,584\,123\,765\,443$ is exactly 18, with equality at 101. Whether 28 is needed globally remains open. At either listed index a count from another source could lower the second offset.

### Why there are only two cases

Take $h\ge200$ and set $\eta=1/40$. For $-1\le L\le8$ both comparisons still suffice by Section 1, since $h+1\le(\sqrt5-1)(2h-8)/2$. Call a phase safe if it exceeds its threshold by more than $\eta$. By (1) it then passes its comparison, as $2\cdot392\eta/\sqrt3>10$.

First use the nine indices $-1\le L\le7$. If the second local offset exceeds 18, the cover in Section 2 gives an offset other than 5, so 5 must be absent. Since 5 is the only repeated correction, at most one of the nine indices works.

Before adding the margin, the number of first phases at or below $a$ telescopes to
```math
\sum_{L=-1}^7\big(\lfloor x-La\rfloor-\lfloor x-(L+1)a\rfloor\big)
=\lfloor x+a\rfloor-\lfloor x-8a\rfloor\le4.
```
Equality requires $x\lt8a-3$ or $x>1-a$. Adding the margin loses at most one more index $J$, since the nine points $`\{(J+1)a\}`$ have circular separation at least $5a-2>\eta$. A loss requires $x$ in the interval of length $\eta$ just **after** the corresponding point. No such interval wraps around 1.

The unsafe second phases have $`\{Lw\}`$ in an arc of length $b+\eta$ ending at $y$. These nine points in increasing order have indices
```math
0,\ 7,\ 3,\ -1,\ 6,\ 2,\ 5,\ 1,\ 4 .
```
Comparing consecutive spans, at most three fit. The possible triples in circular order are
```math
(0,7,3),\quad(7,3,-1),\quad(3,-1,6),\quad(-1,6,2),\quad(4,0,7).
```

Thus exactly four first phases must be safe, and their indices must contain one of the triples. The two ranges for equality in the floor sum leave the following six intervals. Their right endpoints are obtained by adding $\eta$ to the displayed left endpoints. For example, the interval starting at $8a-3$ is excluded because the floor sum has already dropped to three there. The actual $x$ cannot equal a left or right endpoint, since $2h-J-1>0$ and $\sqrt2$ is irrational. The same argument applies to $y$ and the second root.

| $J$ | Left endpoint for $x$ | Indices safe in the first phase | Contained triple |
|---:|---:|---|---|
| $-1$ | $0$ | 1, 3, 5, 6 | none |
| 4 | $5a-2$ | $-1$, 1, 3, 6 | $(3,-1,6)$ |
| 2 | $3a-1$ | $-1$, 1, 4, 6 | none |
| 3 | $4a-1$ | 0, 2, 5, 7 | none |
| 1 | $2a$ | 0, 3, 5, 7 | $(0,7,3)$ |
| 6 | $7a-2$ | 0, 1, 3, 5 | none |

For $J=4,1$ respectively, fitting the triple forces
```math
6b-1\lt y\lt4b-\tfrac12+\eta,\qquad
3b-\tfrac12\lt y\lt b+\eta .
```
In each interval the last two members of the triple have phases below $b$, while the first member $J-1$ still needs an exact comparison. The single index safe in both coordinates is 1 or 5 respectively. Index 8 also works in both rectangles. Its first phase is at least $3-6a$ and its second at least $3/2-5b$, both safely above threshold. This gives the two rows of the theorem whenever the second local offset exceeds 18.

### An exact test and the first examples

Still taking $h\ge200$, for either $J$ put $t=2h-J-1$, $U=\lfloor t\sqrt2\rfloor$ and $D=2t^2-U^2$. The offsets in the row for $J$ occur as the first two local offsets if and only if
```math
\begin{aligned}
&D\in\{1,2,9\}\quad(J=4),\qquad\text{or}\quad D=4\quad(J=1),\\[0pt]
&\text{and in either case}\qquad y>\{(J+2)w\},\qquad C_3(J-1)\text{ fails}.
\end{aligned} \tag{4}
```
Indeed, among the nine indices in these rectangles all first phases outside the four safe ones and $J$ are below $a$. The second phase at $J$ is safe. Thus the only remaining ways to obtain a second offset through 18 are for $C_2(J)$ or $C_3(J-1)$ to pass. Here $k_J=t+1$ and $`\{t\sqrt2\}`$ is the distance from $x$ to the left endpoint. As in Section 4, $2H_2(U+1)=\lfloor U^2/2\rfloor$ while $2M_J=t^2-1-J$. Failure of $C_2(J)$ is therefore equivalent to $\lceil D/2\rceil\le J+1$. For $J=1$, $t$ is even and only 4 survives modulo 8. For $J=4$, $t$ is odd and reduction modulo 8 leaves $1,2,6,9,10$. The values 6 and 10 are impossible. Divisibility of $D$ by 3 or 5 forces both $U,t$ divisible by that prime since 2 is a nonsquare in both fields.

Conversely the listed $D$ give $0\lt t\sqrt2-U=D/(t\sqrt2+U)\lt\eta$, placing $x$ in the correct interval. The lower bound on $y$ in (4) is the left endpoint above. It exceeds $`\{(J-1)w\}`$, so failure of $C_3(J-1)$ forces the stated upper bound. This proves (4).

The [Pell recurrences for the first gap](gaps-after-triangular-partition-counts.md) give all the solutions for $D=1,2,4$. For $D=9$ divide both variables by 3 to obtain $D=1$. The following continuation of Section 5 tests all four sequences through the later first example. It checks $`y>\{(J+2)w\}`$ by subtracting the two integer parts and detecting whether the subtraction of fractional parts needs a borrow. It also checks the small range. For $h\le8$ and $h=20$, the first 53 attainable counts again suffice for the global assertion.

~~~python
def offsets(h):
    return sorted({Q[L+1] for L in range(-1, 9) if good(h, L)})

def late(h):
    return sum(j <= 18 for j in offsets(h)) < 2

assert [h for h in range(6, 200) if late(h)] == [6, 7, 8, 20]
limit = 15646814150613670132332870
first = {}
for J, D, U, t in [(4, 1, 1, 1), (4, 2, 0, 1),
                   (4, 9, 3, 3), (1, 4, 2, 2)]:
    while True:
        assert 2*t*t-U*U == D and (t+J+1) % 2 == 0
        h = (t+J+1)//2
        if h > limit:
            break
        if h >= 200:
            above = (isqrt(3*(2*h-J-2)**2)
                     == isqrt(12*h*h)-isqrt(3*(J+2)**2))
            if above and not passes3(h, J-1):
                pair = tuple(offsets(h))
                assert pair == ((3, 28) if J == 4 else (12, 28))
                first[pair] = min(first.get(pair, h), h)
        U, t = 3*U+4*t, 2*U+3*t
assert first == {(3, 28): 2584123765444, (12, 28): limit}
~~~

Finally, for the bound of 12 use only $-1\le L\le5$. Outside the $O(\log H)$ indices near thresholds from Section 3, the ideal phase comparisons are exact. At most three first phases fail, by the same floor sum with $6a$ in place of $8a$. At most two second phases fail, since among the seven points in the order $0,3,-1,2,5,1,4$ the shortest arc containing three has length $1/2-b>b$. Thus at least two indices work. If these are 0 and 2, the tables in Section 3 give an additional offset through 12. In all cases we have two distinct offsets as required.
