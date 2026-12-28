# XVII C. Turning an ordinary label deficit into a price

Let $a=\sqrt2$, $H=\sqrt3$, $t=\sqrt{a_2(c)/2}$,
$z=\sqrt{a_3(c)/3}$, $C(k)=\binom k2$ as in
[Part XIV](14-front.md), and use normalized sums.
This test concerns an arbitrary real list, even when the best
ordinary list and the best shifted list use different main values.

Fix $`k\ge12,\ 0<c\le1/8,\ ck<6-2a,\ T=k+u<k+1`$.
Suppose the maximum at $T$ strictly exceeds the stable score
and the two-value score $D_2$, and is at least a trial integer
$`B>C(k)`$. Take the positive pair demands of a least-mass
maximizer. Write $M\le T$ for its mass and $Y=k+v$ for the
minimum mass of this graph at shift zero. In the notation of
[Part XIV A](14-line.md), assume $`Y<U(0)`$, using the stable
cap for the **actual** maximum. This is automatic for
$k\ge32$ by the no-crossing proof of [Part XIII](13-growth.md),
or for $B\ge C(k)+3$. The exceptional-price tests following (16)
of Part XIV A are another sufficient check.

Let $x_i$ be the ordinary realizing entries and
```math
E_i^*=\sum_j\{\sqrt i\,x_j\},\quad
d=a(H-a),\quad \ell=H-a+3/8 .
```
Suppose $`E_2^*\ge e\ge a-1`$, and put
```math
p=e/(a-1),\quad \alpha=H+(p-3)/4,\quad
w_{\max}=4(2e-d)/a .
```

**Theorem.** For every $`0<w\le w_{\max}`$ the following is necessary.
```math
\boxed{\displaystyle
w\left(Y-\frac{T-Y}{z-1}\right)
\le Y^2-HY-2B+(\alpha+w)^2+(2\ell+w/2)^2 .} \tag{1}
```
To exclude a target, take a single $w$ and violate (1) strictly
at both ends of an interval containing $Y$. The difference of
the left side and the right side is concave. In particular, losing
an additional integer at the second-root label can substantially
increase the multiplier available in this test.

## 1. Charging the ordinary error

Write $n$ for the number of ones, $b$ for the number of
entries $a$, $S$ for the mass below one, $m$ for twice
the tight weight on unequal high pairs of product two.
Let $X=n+2S$, $r=m/4$, $L=X+r+ab/4$. By (6), (8) and
the first inequality of (9) of [Part XIV](14-front.md),
```math
\begin{aligned}
M&\ge Y+(z-1)(Y-L),\\
Y^2-2B-HY&\ge S^2-(2H-1)S+r^2-4\ell r
  +n(1-H)+2nE_1^*+2bE'-db,\qquad E'=E_2^*-n(a-1).
\end{aligned}
```
Only the multipliers, the diagonal costs, the ordinary fractional
losses and the lower estimate for the actual score are used here.
For the term in $r$, disjoint unequal edges of product two
have normalized loss at least $1/4$ on the two same-side products.
The weight meeting either endpoint of one such edge totals at most
three. This gives the quadratic $m(m-6)/16$ before the diagonal
deduction $(H-a)m$.

The key inequality allowing real $p\ge1$ is
```math
2nE_1^*+2bE'\ge 2be+n^2/4-(p+1)n/4+nS . \tag{2}
```
Indeed $`E_1^*\ge S+b(a-1)`$ and $`8E_1^*\ge n+7S-1`$ by
[the integer estimate](13-growth.md). For $n\le p$ use
the first bound and $E'\ge(p-n)(a-1)$. For $`n>p`$
use the first bound on $`2pE_1^*`$ and the second on
$`2(n-p)E_1^*`$. The remaining contribution to the coefficient
of $S$ is nonnegative.
Since $\alpha\ge H-1/2$, (2) gives
```math
Y^2-2B-HY\ge X^2/4-\alpha X+r^2-4\ell r+(2e-d)b .
```
Subtract $wL$ and complete two squares. The coefficient of
$b$ is nonnegative by the choice of $w$, proving (1).

## 2. How to obtain the inputs

Use $Y\ge g(B)$ from the
[ordinary minimum theorem](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).
In each family one needs the first nonnegative integer $N$
with $`d_0 C(N)+AN+B_0\ge B`$. Here $d_0$ is the square of
the main entry, $A$ the score between one such entry and the
fixed tail, $B_0$ the tail score. Include also the exceptional
list at 213 if it qualifies.

Start with $y_+=T$ and repeatedly replace this upper bound by
the smaller of itself and
```math
\frac{T+(t-1)\big(2a-1+
 2\sqrt{y_+^2-2B-a(y_++1)+9/4}\big)}t . \tag{3}
```
A negative radicand excludes the graph. This follows directly
from the pointwise support bound (3) in Part XIII and
$M\ge tY-(t-1)X$. The radicand is increasing throughout
the interval used.

Write the resulting enclosure as $`y_-\le Y\le y_+`$.
Put $P=\sum\lfloor ax_i\rfloor$, $I(P)=\lfloor(P-1)^2/4\rfloor$.
There are two possibilities.

* If $`E_2^*\ge1`$, use $`E_2^*\ge1+\max(0,ay_--\lfloor ay_+\rfloor)`$.
* Otherwise $P=\lfloor aY\rfloor$. For every possible $P$, put $g=B-I(P)$.
  Start with the larger of $1/2$ and $ay_--P$, by Part XIV A,
  Section 1. For $`g>0`$, increase this bound to at least the
  corresponding entry below. Discard that $P$ if its new bound
  plus $P$ exceeds $ay_+$, or if the table gives no possibility.

| $P$ | $g=1$ | $g=2$ | $g=3$ | $g\ge4$ |
|---|---:|---:|---:|---:|
| even | $17\sqrt{10}/5-10$ | $6\sqrt{10}-18$ | $6\sqrt{10}-18$ | none |
| odd | $5\sqrt{10}-15$ | $22\sqrt{10}/5-13$ | none | none |

The first column has [a hand proof](17-second.md).
For the full table see the
[ordinary second-root bounds](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md).
The ordinary score is at least $B$, which is the direction
required for these lower bounds. Take the **minimum** lower
bound over the surviving cases. The [evaluator](shifted.py)
uses eight iterations in (3), directed rational enclosures and
a common $w$ chosen to maximize the certified margin at the
lower endpoint, clipped to the available range.

For $k\ge200$ three sharpenings are used in the code. A strict
win over the evaluator also beats $D_3$. By
[Part XVIII](18-fourth.md), Sections 1 and 4, we may take
$`Y>k+1/2`$ and $`E_2^*\ge17\sqrt{10}/5-10`$ even when
$g\le0$. By [the forbidden unit](17-gap.md) the first case of
the two alternatives starts at 2, so replace the leading 1 by 2
in its lower bound. For clarity the examples below use the weaker
bounds.

## 3. Three complete rows

For the following shifts the maximum on **the whole row** is
the larger of $C(k)+P_c(u)$ and the indicated extra steps.
An entry $(n,l)$ in row $d$ takes effect at
$`u=nz_d+l/z_d-k`$, including equality.

| $k$ | $c$ | $d$ | $(n,l)$ in order of increasing price | Gains in the same order |
|---:|---:|---:|---|---|
|224|$143/22600$| — | none | — |
|233|$16/5875$|2|$(159+i,12-2i)$, $0\le i\le5$|$2,12,20,26,30,32$|
|306|$27/7700$|3|$(171+i,18-3i)$, $0\le i\le5$|$18,33,45,54,60,63$|

For $d=2,3$ the table of two-value improvements can be
checked with integers. For $n=1,\ldots,k$, $l\ge0$, require
$`(n a_d+l)^2<(k+1)^2 a_d`$, evaluate $dC(n)+nl-C(k)$,
and keep only increases as the price rises. This is also checked
by the evaluator. The [next interval theorem](18-fourth.md)
already proves the entire row 224. In row 306 it applies up
to $u=.935$, beyond the last listed step, which costs less
than $.929$. At the full-row cap the bound in Part XIII,
(6) and the forward comparison, gives at most 46728. More
explicitly, $`h=2a-1+2\sqrt{306a+4}<43.64`$,
$`h+(307-h)/t<306.769`$, and $F_0(306.769)=46728$.

In row 233 the same interval theorem covers $u\le.73$, beyond
the last step, which costs less than $.503$. Now use (1) for
$B=27061$, even taking $T=234$ as an upper bound on the available budget. The hypothetical price remains strictly below 234.
The ordinary minimum is $135\sqrt3$ by the 52 families.
Four iterations of (3) give
```math
233.82685\lt Y\lt 233.86279,\qquad 330.6811\lt aY\lt 330.732 .
```
If $`E_2^*<1`$, then $P=330$, $I(P)=27060$, contrary to
the even first column above. Thus $`E_2^*>1.6811`$. With
$`e=1.6811,\ w=8`$, (1) requires
```math
T\ge Y+(z-1)
\left(Y-\frac{Y^2-HY-2B+(\alpha+8)^2+(2\ell+4)^2}{8}\right).
```
At the two displayed endpoints this is greater than $234.008$
and $234.042$ respectively. This excludes the next score on
the rest of the row as well. All decimal comparisons here
can be made by bounding each square root between consecutive
multiples of $10^{-10}$ and checking by squaring.
