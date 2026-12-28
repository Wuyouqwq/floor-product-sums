# Seventeen consecutive deficits always contain a repeated count

Let $P(h)$ count partitions of $h$ into $1,3,6,10,\ldots$, with $P(0)=1$. Let $N(M)$ count exact optimizers for target $M$, up to permutation and zeros, in unrestricted dimension. Write $\mu(r)$ for the number of positive targets with $N(M)=r$. In this article **repeated** means $\mu(r)\ge2$, allowing infinity.

The count $P(32)+5=97$ occurs only at 1,859 and 1,984. The count $P(60)+5=874$ occurs at three targets. If we keep increasing $h$, how long can we wait for another repeated count of the form $P(h)+5$?

**Theorem.** For every integer $a_0\ge0$ there is an $h$ with
```math
\boxed{a_0\le h\le a_0+16,\qquad \mu(P(h)+5)\ge2.}
```
For $a_0\ge3$ we can always take two targets of a specific form,
```math
M_z(h)=\binom{2h+z}{2}-h,\qquad z=0,-2,\qquad
g(M_z(h))=2h+z .
```
No shorter interval works. The first 16 successive failures start at $h=324$. The starting indices of such runs have natural density
```math
(29\sqrt2-41)(13\sqrt3-45/2)=0.0002031466\ldots .
```

The qualifier “at least” matters. For $0\le h\le18$ the different values of $P(h)+5$ are $6,7,9,11,12,15,16,20,22,27$, all of which occur infinitely often by [inverse lookup](../../02-counts-and-inverse-questions/why-54-never-occurs.md). At $h=19$ the count is 29, which occurs three times. This theorem gives no uniform bound on the wait for a count occurring **exactly** twice.

## 1. How to get two targets at a given deficit

For $h\ge7$ both proposed sums $k=2h+z$ are at least 12. If $g(M_z(h))=k$, the [partition formula](counts-that-occur-twice.md) gives $N(M_z(h))=P(h)+Q(-z)$, and $Q(0)=Q(2)=5$. Call $h$ a **success** if both sums are minimal. The targets are different because their proposed sums differ.

Write
```math
a=\sqrt2-1,\quad b=\sqrt3-\tfrac32,\qquad
d=1-2a,\quad e=2b,\quad q=6d-1.
```
For a starting index $a_0$ set $`x=\{2a_0\sqrt2\}`$ and $`y=\{2a_0\sqrt3\}`$. As $h=a_0+j$ advances, the corresponding phases are
```math
X_j=\{x-jd\},\qquad Y_j=\{y+je\}.
```
Braces denote fractional parts. Passing from the proposed sum $2h$ to $2h-2$ subtracts $2a,2b$ in these two coordinates, modulo 1.

**A sufficient condition valid at every $h\ge44$.** Take $\eta=1/25$. Then $h=a_0+j$ is a success if
```math
a+\eta\lt X_j\lt2a,\qquad 3b+\eta\lt Y_j\lt1 . \tag{1}
```
Indeed, for each of the two values of $k$, (1) gives $`v=\{k\sqrt m\}>a_m+\eta`$ for $m=2,3$, with $a_2=a$ and $a_3=b$. By the [two square root test](two-square-roots-and-five-triples.md), we only have to compare $M_z(h)$ with the two reference objectives. For $p=\lfloor k\sqrt m\rfloor$ and $r=p\bmod m$,
```math
2M_z(h)-2H_m(p)
=z+\frac{2k(v-a_m)}{\sqrt m}
 -\left(v+\frac{v^2}{m}+\frac{r(m-r)}m\right).
```
If $v\le1/2$ the parenthesis is at most $5/4$, whereas $2k\eta/\sqrt3>3.9$ since $k\ge86$. For $v>1/2$ the parenthesis is at most 2 and $2k(1/2-a_m)/\sqrt m>10$. Both differences are positive even for $z=-2$.

## 2. A covering by six intervals

We first make five choices of $j$ pass the condition on $X_j$ together. Those five choices will be sufficiently spread out in the other coordinate for one to satisfy the condition on $Y_j$.

Take $`U=\{0,1,6,7,12\}`$ and its reflection $`U^*=\{12-u:u\in U\}`$. The residues of $ud$ for $u\in U$ are $0,d,q,d+q,2q$. Consequently, all five indices in the right column satisfy the first condition of (1) when $x$ belongs to the interval on the left, understood modulo 1.

| Interval for $x$ | Five available indices |
|---|---|
| $`(a+\eta+2q,\,2a-d+q)`$ | $U^*$ |
| $`(a+\eta+d+q,\,2a)+td`$ for $t=0,1,2,3,4$ | $t+U$ |

Each interval has length $a-\eta-d-q>d$. On the real line their successive starting points differ by $d-q,d,d,d,d$. Together they span $a-\eta+4d-2q>1$, so their images cover the circle. The largest index used is $4+12=16$.

In increasing order the residues of $ue$ are
```math
0,\quad 7e-3,\quad e,\quad 12e-5,\quad 6e-2 .
```
Their largest circular gap is $7e-3\lt1-3b-\eta$. Translations and reflection preserve the gaps. For any $y$ at least one of the five $Y_j$ therefore belongs to $(3b+\eta,1)$. This proves the assertion for every $a_0\ge44$. All the strict comparisons here and in the next section follow, for example, from $1.41421356\lt\sqrt2\lt1.41421357$ and $1.73205080\lt\sqrt3\lt1.73205081$ by rational arithmetic.

For the remaining starting indices, the following calculations suffice. The final column contains the larger of the two competing objectives at the proposed sums, in the same order as the targets.

| Starting index | Use $h$ | Targets at $`2h,\ 2h-2`$ | Competing objectives |
|---|---:|---|---|
| 3 through 19 | 19 | 684, 611 | 676, 610 |
| 20 through 31 | 31 | 1,860, 1,739 | 1,855, 1,722 |
| 32 through 43 | 43 | 3,612, 3,443 | 3,600, 3,432 |

For $a_0=0,1,2$, take $h=a_0$. Then $P(h)+5=6=P(9)$ occurs infinitely often.

## 3. Why sixteen can fail

We now calculate the density of failures. We may ignore a set of starting indices of density zero **only in this section**. By [simultaneous exclusion of other sources](counts-that-occur-twice.md), outside such a set a repeated count at any of the sixteen positions must come from the two displayed targets at that same deficit. A finite union of translates of a density-zero set still has density zero.

The exact comparisons in Section 1 reduce, outside strips of width $O(1/h)$ around the endpoints, to $v>a_m$ for both proposed sums. Applying the shifts by $-2a,-2b$, a success is then equivalent to
```math
X_j\in(a,2a),\qquad
Y_j\in(b,2b)\ \cup\ (3b,1). \tag{2}
```
The [box estimate for algebraic rotations](../../../01-bounds/frequencies-and-counting-errors.md) applies to $(2\sqrt2,2\sqrt3)$, since these two numbers and 1 are rationally independent. Thus the boundary strips have density zero. We may discard endpoints when computing areas.

For $0\le j\le15$ use the six intervals of Section 2 with $\eta=0$, omitting $t=4$. Their union covers everything except the arc $2d\lt x\lt a+2q$. In that arc the four indices $4,5,10,11$ all pass the first condition of (2). Index 0 also passes for $x>a$, and 15 passes for $x\lt14d-2$. On the remaining interval $(14d-2,a)$ precisely the four listed indices pass. These statements follow by intersecting the arc with $(a+jd,2a+jd)$ modulo 1.

For each of those four indices, translate the two allowed intervals for $y$ back by $je$. The endpoints in the following table are rounded for reading. An interval whose right endpoint is smaller than its left endpoint wraps through 0.

| $j$ | $(b,2b)-je$ | $(3b,1)-je$ |
|---:|---|---|
| 4 | $(0.37564,0.60770)$ | $(0.83975,0.14359)$ |
| 5 | $(0.91154,0.14359)$ | $(0.37564,0.67949)$ |
| 10 | $(0.59103,0.82309)$ | $(0.05514,0.35898)$ |
| 11 | $(0.12693,0.35898)$ | $(0.59103,0.89488)$ |

The right column covers the circle except $(5-10e,2-7b)$. The left column misses this entire interval. For $y$ there, both $Y_0$ and $Y_{15}$ lie in $(b,2b)$. So the only region missed by all sixteen tests is the rectangle
```math
\boxed{(14d-2,a)\ \times\ (5-10e,2-7b).}
```
Its area is $(a-14d+2)(13b-3)>0$. Equidistribution now proves the asserted density and shows that 16 consecutive failures occur infinitely often.

## 4. The first run, checked without searching through targets

For $h=324,\ldots,339$ the multiplicities in order are
```math
1,\ 0,\ 0,\ 1,\ 1,\ 1,\ 1,\ 0,\ 0,\ 1,\ 1,\ 1,\ 1,\ 0,\ 0,\ 1 .
```
The counts range from 16,978,789 to 24,563,531. To verify this, first rule out the [24 stable columns](../../02-counts-and-inverse-questions/why-54-never-occurs.md). The last values used below all exceed the largest count. For the two columns with denominator $\sqrt2$ use the last two values separately because the available monotonicity is in steps of two.

Next apply the [finite merge through P(2000)](upper-bounds-on-finite-multiplicities.md). Above 99,723 in this range every finite repetition must be a pair at the same deficit with correction 5. To distinguish 0 from 1 we also check every individual formal representation of the sixteen counts. This last step matters because an isolated occurrence could come from another deficit. The following calculation runs from [lab](../../../lab/README.md).

~~~python
from itertools import accumulate
from math import isqrt
from math_ai.theory.counts import half_series, sqrt2_count, stable_series
from math_ai.theory.prices import H, grid, query

def ways(cost):
    a = [1]+[0]*340
    for j in range(2, 28):
        w = cost(j)
        if w:
            for i in range(w, 341):
                a[i] += a[i-w]
    return a

P = ways(lambda j: j*(j-1)//2)
wanted = [p+5 for p in P[324:340]]
assert P[340] > max(wanted) and not set(P).intersection(wanted)
for d,n in [(2,240), (3,190), (5,136), (6,105), (7,100)]:
    for j in range(d):
        a = ([sqrt2_count(j,h) for h in range(n+1)] if d == 2
             else stable_series(d,j,n))
        assert min(a[-2:] if d == 2 else a[-1:]) > max(wanted)
        assert not set(a).intersection(wanted)

bad = [0,0]+list(accumulate(ways(lambda j: j*(j-2))))
Q = [u-v for u,v in zip(half_series(340),bad)]
hits = {r: set() for r in wanted}
for h in range(6, 340):
    for L in range(-1, h-1):
        k, r = 2*h-L, P[h]+Q[L+1]
        if k >= 12 and r in hits:
            m = H(1,k)-h
            if grid(query(m)[2]) == (1,k):
                hits[r].add(m)
for h in range(6,241,2):
    p, r = 2*h+8, sqrt2_count(0,h)+2
    if r in hits:
        m = H(2,p)-h
        if grid(query(m)[2]) == (2,p):
            hits[r].add(m)
print([len(hits[r]) for r in wanted])

def paired(h):
    return all(H(1,k)-h > max(H(d,isqrt(d*k*k)) for d in (2,3))
               for k in (2*h-2,2*h))

assert all(any(map(paired,range(a,a+16))) for a in range(4,324))
assert not any(map(paired,range(324,340)))
~~~

Starts 0 through 3 contain one of the small counts listed at the beginning. Every later start before 324 contains a success. The finite check locates the first missed interval independently of the density argument.
