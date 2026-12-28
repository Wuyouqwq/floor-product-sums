# A gap of eight first appears near two billion

Consider the two targets
```math
M_z(h)=\binom{2h+z}{2}-h,\qquad z=0,-2,\qquad h\ge7 .
```
Mark $h$ if both minimum sums are $g(M_z(h))=2h+z$. Both targets then have $P(h)+5$ exact optimizers, where $P$ counts partitions into positive triangular numbers. We call the difference of **consecutive marked indices** a gap. The [bound of seventeen](seventeen-consecutive-deficits.md) makes it possible to ask for all the gaps.

**Theorem 1.** Exactly ten gap lengths occur. Nine have positive limiting frequency,
```math
1,\ 4,\ 5,\ 7,\ 10,\ 11,\ 12,\ 16,\ 17.
```
The tenth is **8**. It first occurs at
```math
\boxed{h=1\,982\,163\,962.}
```
There are at most $O(\log H)$ such gaps with starting index at most $H$. The next starts at $`201\,560\,413\,789\,904\,402`$. We do not know whether there are infinitely many.

At the first example the sum $k=2h$ is 3,964,327,924. The best simple competitor with denominator $\sqrt3$ and sum below $k$ gives
```math
H_3(6\,866\,417\,382)
=7\,857\,947\,940\,538\,746\,963
=M_0(h)-1=M_{-2}(h+1).
```
One unit changes the outcome. The competitor falls short for $h$ and succeeds for $h+1$. A continuous approximation that loses this unit predicts the wrong next mark.

**Which repetitions are we counting?** Here we prescribe the two targets at the same deficit. If instead we mark every $h$ with $\mu(P(h)+5)\ge2$, additional occurrences can split gaps. For example, the multiplicities at $h=44,45,46,47$ are $2,1,0,3$. This gives a gap of 3 in that second sequence. The triple at 47 uses three different deficits. Both sequences have the same nine positive limiting frequencies, since [all other sources](counts-that-occur-twice.md) affect a set of indices of density zero. The statements about the first gap of 8 and the example in Section 5 concern only the two prescribed targets.

## 1. A rotation and its nine ordinary gaps

Write
```math
a=\sqrt2-1,\quad b=\sqrt3-\tfrac32,\quad d=1-2a,\quad e=2b,\quad q=6d-1.
```
Put $`x=\{2h\sqrt2\},\ y=\{2h\sqrt3\}`$, and $`X_j=\{x-jd\},\ Y_j=\{y+je\}`$. The [exact two-comparison theorem](two-square-roots-and-five-triples.md) and the expansion in [the covering proof](seventeen-consecutive-deficits.md) give a necessary condition for a mark at $h+j$,
```math
(X_j,Y_j)\in D=(a,2a)\times\big((b,2b)\cup(3b,1)\big).
```
Indeed each required phase $`v=\{k\sqrt m\}`$ must exceed $a_m=\sqrt m-m/2$, for $m=2,3$. The difference of twice the objectives is
```math
z+\frac{2k(v-a_m)}{\sqrt m}
 -v-\frac{v^2}{m}-\frac{r(m-r)}m,\qquad
 r=\lfloor k\sqrt m\rfloor\bmod m . \tag{1}
```
It must be positive. A point in $D$ can fail only within $O(1/h)$ of a **left** endpoint. For $h\ge200$ a margin of $0.01$ at all left endpoints suffices since $2\cdot398\cdot0.01/\sqrt3>4$. At $h\ge500$ a margin of $0.004$ suffices. The phase for the smaller sum in the first coordinate is $X_j+d$ on $(a,2a)$, always safely above $a$.

The difference between the marks and the visits to $D$ occurs only $O(\log H)$ times up to $H$. On each dyadic interval $H_0\le h\lt2H_0$ the phases in each coordinate have separation $\gg1/H_0$, by taking the difference of two squares in the estimate for $`\|2n\sqrt m\|`$. Only boundedly many points can fall in strips of width $O(1/H_0)$.

The table gives the area $w_t$ of points in $D$ whose first return to $D$ takes $t$ steps. The last column divides by $\rho=a(1-2b)$, the area of $D$. By [equidistribution for boxes](../../../01-bounds/frequencies-and-counting-errors.md) this is the proportion among gaps.

| $t$ | $w_t$ | Proportion |
|---:|---|---:|
| 1 | $2b(3a-1)$ | 0.507306 |
| 4 | $(3-7a)(14b-3)$ | 0.112610 |
| 5 | $2(5a-2)(9b-2)$ | 0.056641 |
| 7 | $3(5a-2)(4-17b)$ | 0.052957 |
| 10 | $2(8-19a)(5-21b)$ | 0.148610 |
| 11 | $\rho-\sum_{t\ne11}w_t$ | 0.095206 |
| 12 | $2(22a-9)(13b-3)$ | 0.016917 |
| 16 | $2(10-24a)(13b-3)$ | 0.008838 |
| 17 | $(29a-12)(13b-3)$ | 0.000915 |

Here is a short way to verify the areas. In the part $a\lt x\lt1-a$, split each coordinate at the following endpoints, listed in increasing order.
```math
\begin{aligned}
x &: a,\ 10-23a,\ 3-6a,\ 8-18a,\ 13-30a,\ 1-a,\\[0pt]
y\text{ lower} &: b,\ 5-20b,\ 2-7b,\ 2b,\\[0pt]
y\text{ upper} &: 3b,\ 5-18b,\ 2-5b,\ 6-22b,\ 3-9b,\ 1 .
\end{aligned}
```
Rows denote successive $x$ intervals. Columns on either side of the divider denote successive lower and upper $y$ intervals. The entries give return times.

~~~text
10  16   4   |   10  11   4   4   4
10  12   4   |   10  11   4   4   4
10  12   5   |   10  11  11  16   5
11  12   5   |   11  11  11  16   5
11  12   5   |   11  11  11  17   5
~~~

For the rest use $x$ endpoints $1-a,6-13a,9-20a,2a$, the entire lower $y$ interval, and upper endpoints $3b,4-14b,1-b,1$.

~~~text
1   |   11  11   1
1   |    7  11   1
1   |    7  12   1
~~~

Translate each rectangle by $(-td,te)$ modulo 1. Substitution of its endpoints puts it in $D$. For instance, the bottom row and fourth upper column of the first array give the rectangle $(13-30a,1-a)\times(6-22b,3-9b)$. Its width is $29a-12$ and height $13b-3$. All endpoint comparisons can use $1.41421356\lt\sqrt2\lt1.41421357$ and $1.73205080\lt\sqrt3\lt1.73205081$ after identical expressions have been combined.

It suffices to check these returns and the two area identities $\sum w_t=\rho$ and $\sum t w_t=1$, obtained by adding the rectangles. Indeed, the true first return time $\tau$ is no larger than the listed time. The integral of $\tau$ over $D$ equals 1. To see this, translate each set of first return time $j$ forward by $0,\ldots,j-1$ steps. These sets partition the torus up to boundaries, since every point has a most recent visit by the covering proof. Equality of integrals forces equality of times almost everywhere. Any strict first return away from the boundaries persists on an open rectangle. Thus it must be among the nine times listed.

## 2. How rounding can produce one more gap

Suppose two consecutive marks are $h$ and $h+t$ with $h\ge200$. Then $t\le17$. Each of the first 18 tests has endpoints in the original coordinates at
```math
a+jd,\ 2a+jd\pmod1,\qquad
b-je,\ 2b-je,\ 3b-je,\ -je\pmod1 .
```
Within each coordinate distinct endpoints have circular separation greater than $0.01$. For the first coordinate their differences are multiples $na$ with $1\le n\le35$. If $n\ne29$, use $`1/29-35|a-12/29|>0.01`$. Check $29a-12$ directly. In the second coordinate use $`1/13-37|b-3/13|>0.01`$ for $1\le n\le37$ not divisible by 13, and check $n=13,26$ directly. The phases of a positive starting index cannot be endpoints, by irrationality.

When the exact test deletes an ideal success, we can normally reproduce the deletion by moving the relevant phase just to the left of the offending left endpoint. No other distinct endpoint is crossed. In the first coordinate all left endpoints are distinct. In the second, the only shared left endpoint is
```math
b-je=3b-(j+1)e .
```
Here two tests use the same sum $k=2(h+j)$ and the same competitor. The second target is lower by 1. Thus the two $\sqrt3$ comparisons can both fail or only the second can fail. If both positions are interior to the gap, moving left to delete both preserves the two endpoints of the gap. A marked right endpoint cannot need the stricter comparison to pass while the preceding one fails.

More explicitly, first make the small move in the first coordinate if required. Then delete any remaining interior returns by the move in the second coordinate. The only obstruction is deletion of the marked **left** endpoint when position 1 still needs to be removed. In this case
```math
1-a\lt x\lt2a,\qquad y=b+\delta,\quad 0\lt\delta\lt0.01,
\qquad H_3(\lfloor 2h\sqrt3\rfloor)=M_0(h)-1 . \tag{2}
```
The first interval expresses that both positions 0 and 1 pass the first-coordinate test. If there is no obstruction the gap is a first return of the rotation, hence one of the nine lengths.

In (2), $Y_j$ is outside the allowed intervals for $2\le j\le7$. The next five values, for $j=8,\ldots,12$, lie safely inside. Positions 9 and 10 fail in the first coordinate throughout $1-a\lt x\lt2a$, while 12 passes with room to spare. Therefore only $8,11,12$ are possible. Of these only 8 is new. For it we need $X_8>a$, equivalently $x>7-15a$ in this interval.

## 3. A necessary and sufficient Pell condition

**Theorem 2.** A gap of 8 starts at $h\ge7$ if and only if
```math
h=\frac{3v+1}{2},\qquad 2v+w\sqrt3=(2+\sqrt3)^{2n+1},\quad n\ge0,
\qquad 7-15a\lt\{2h\sqrt2\}\lt2a . \tag{3}
```

First take $h\ge200$. Put $k=2h$, $p=\lfloor k\sqrt3\rfloor$ and $r=p\bmod3$. Completing the square in (2) gives
```math
12(k-1)^2-(2p-3)^2=27+4r(3-r)\in\{27,35\}.
```
The case 35 would force both $k-1$ and $2p-3$ to be divisible by 5, since 2 is a nonsquare modulo 5. Then 25 would divide 35. In the case 27, reduction modulo 3 gives $3\mid2p-3$, then $3\mid k-1$ and finally $9\mid2p-3$. Thus $k-1=3v$, $2p-3=9w$ and $(2v)^2-3w^2=1$. All positive solutions of $u^2-3w^2=1$ are powers of $2+\sqrt3$. Multiplication by $2-\sqrt3$ sends $(u,w)$ to $(2u-3w,2w-u)$ with smaller nonnegative second coordinate until $(1,0)$ is reached. The first coordinate is even precisely for odd powers. This proves necessity.

Conversely, (3) gives $p=(9w+3)/2$ and
```math
k\sqrt3-p=b+\frac{3\sqrt3}{2(2v+\sqrt3 w)} .
```
For $h\ge200$ the last term is between 0 and $0.01$, so this is the required fractional part. Reversing the square completion gives (2). The zeroth position passes the $\sqrt3$ test by exactly one unit, the first fails, and positions 2 through 7 fail as above. The indicated $x$ interval gives both first-coordinate conditions at position 0 and the one for the smaller sum at position 8 with ample margin. Only the larger sum at position 8 could still be too close to the boundary.

Set $t=2(h+8)-1=3v+16$ and $u=\lfloor(t+1)\sqrt2\rfloor-1$. Since $X_8>a$ we have $u\lt t\sqrt2$. Twice the competing objective is $\lfloor u^2/2\rfloor$ and twice the target is $t^2-1$. Failure therefore requires
```math
2t^2-u^2=1\quad\text{or}\quad2 .
```
Both alternatives are impossible. The integers $v$ satisfy $`v_0=1,v_1=13,\ v_{n+2}=14v_{n+1}-v_n`$.

| Modulus | Repeating values of $v$ | Required residues of $u^2$ |
|---:|---|---|
| 11 | 1, 2, 5, 2, 1 | $2t^2-1$ gives 6, 10, 7 |
| 65 | 1, 13, 51, 51, 13, 1 | $2t^2-2$ gives 5, 3, 50 |

The first row consists of nonsquares modulo 11. In the second row 5 and 50 are nonsquares modulo 13, and 3 is a nonsquare modulo 5. This proves sufficiency.

## 4. Locating the first occurrence

The recurrence gives the first nine possible starting indices
```math
2,\ 20,\ 272,\ 3782,\ 52\,670,\ 733\,592,\ 10\,217\,612,\ 142\,312\,970,\ 1\,982\,163\,962 .
```
Only the last satisfies the fractional-part test. The first index below 7 is outside our convention. For $7\le h\lt200$ direct comparison gives no gap of 8. These finite checks and the second example in the introduction are included below. The recurrence grows geometrically, which proves the logarithmic upper bound. Infinitely many solutions of the Pell equation alone would not settle whether the interval condition holds infinitely often.

## 5. A second exception, beyond $10^{25}$

If $h$ and $h+36$ are marked, the closed interval between them contains at least six marks, including the endpoints. **Exactly six** occurs for the first time at
```math
h=20\,496\,084\,681\,316\,351\,548\,004\,220.
```
The marked positions relative to $h$ are $0,11,12,23,24,36$. Again only $O(\log H)$ starts up to $H$ can have this property.

For $h\ge500$, intersect $D$ with its translate back by 36 steps. This forces $a+6q\lt x\lt2a$, and $y$ must lie in one of the intervals
```math
I=(b,17-72b),\qquad II=(3b,17-70b),\qquad III=(17-69b,1).
```
The following inclusions use $`X_j=\{x-jd\}`$ and $`Y_j=\{y+je\}`$ directly. For every interior test called safe, the phase is at least $0.004$ beyond the left endpoint of an allowed interval.

- The first coordinate is safe at $1,6,12,18,24,30,35$. For instance the smallest left margin at position 1 is $35d-6>0.004$. At least one of $11,13$ and at least one of $23,25$ are also safe. For the first pair the upper cutoff for 11 is $2a+11d-2$, larger than the lower cutoff $a+13d-2+0.004$ for 13. The second pair has the same overlap after shifting by $12d-2$.
- In $I$ and $II$ the second coordinate is safe at $11,12,13,23,24,25$. These give at least four interior marks. In $II$, 35 adds one more. In $I$, position 1 adds one unless the shared comparison in (2) fails by one unit. Thus exactly six requires the Pell equation of Section 3, though the interval test for a gap of 8 is no longer required.
- In $III$ the second coordinate is safe at $1,6,18,30$. At 35 the comparison near $b$ is implied by the stricter one at 36. Thus there are at least five interior marks.

This leaves only the small range and an exponentially growing list of candidates. Among the first 23 Pell indices, starting with $n=0$, both endpoints are marked for $n=8,10,11,15,16,19,22$. The respective numbers of marks are $7,7,7,8,7,7,6$. This proves the assertion with the finite checks below.

## 6. Reproducing the examples with integer arithmetic

Run from [lab](../../../lab/README.md). No evaluation of a partition number at a large index is necessary.

~~~python
from math import isqrt
from math_ai.theory.prices import H

def mark(h):
    return h >= 7 and all(H(1,k)-h > max(H(m,isqrt(m*k*k)) for m in (2,3))
                          for k in (2*h-2,2*h))

def positions(h, length):
    return [j for j in range(length+1) if mark(h+j)]

def in_interval(h):
    p = isqrt(8*h*h)
    return (isqrt(2*(2*h+15)**2) >= p+22 and
            isqrt(2*(2*h-2)**2) <= p-3)

small = [h for h in range(7,218) if mark(h)]
assert {b-a for a,b in zip(small,small[1:])} == {1,4,5,7,10,11,12,16}
assert min((len(positions(h,36)),h) for h in range(7,501)
           if mark(h) and mark(h+36)) == (8,77)

v,next_v = 1,13
starts = []
for n in range(23):
    h = (3*v+1)//2
    if h >= 7:
        assert in_interval(h) == (positions(h,8) == [0,8])
        if in_interval(h):
            starts.append(h)
        if mark(h) and mark(h+36):
            print(n, h, positions(h,36))
    v,next_v = next_v,14*next_v-v
assert starts[:2] == [1982163962,201560413789904402]
~~~
