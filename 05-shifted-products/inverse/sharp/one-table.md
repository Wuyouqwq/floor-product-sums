# A common table of 36 families for every shift

For $`0<c<1`$ consider the [minimum sum problem](../closure.md) in
normalized units. Put $a_i=(i-c)/(1-c)$, $`Q_i=\sqrt{a_i}`$,
$f(v)=\lfloor(1-c)v+c\rfloor$ and $C(k)=\binom k2$.
Write $`C(k)<M\le C(k+1)`$ for an inverse query and
$k=\lfloor S\rfloor$ for a forward query at sum bound $S$.

**Proved here.** The following candidate rule always has a witness
in a specified collection of at most 36 families with two independently
varying multiplicities, fixed once $c$ is given. All integer partitions
in the indicated rows are covered by the two-index calculation, even
in the middle range. This last assertion concerns the value and one
witness. A tie may require a partition outside the shortened list.

**Completeness.** The [all-target theorem](../all-targets.md)
shows that every minimizing list belongs to the full collection
in Section 1, including at a switch and when the requested score
is exceeded. Its proof uses only the reductions within the table
from this note. The reduction to 36 families subsequently selects
one minimizer per target.

The [cutoff argument](thirty-cutoff.md) sharpens the family count.
Exactly 36 families are needed when
$`0<c<c_{30}=3.4639896\ldots\cdot10^{-6}`$ and at most 35 thereafter.
See [the exact count](../closure.md) for all subsequent switches.

## 1. Candidate rule

For $c\ge1/8$ use the [moderate-shift formula](../nearcritical/moderate-shifts.md).
For $k\le11$ use the [initial](../nearcritical/small-budgets.md),
[early](../plusone/early-jumps.md) and [next](../plusone/ninth-row.md)
tables. For the rest assume $`0<c<1/8`$ and $k\ge12$.

Allow each of the following normalized lists. Evaluate actual pair
scores, including within each fixed tail. Take the least sum reaching
at least $M$, or the highest score within the given sum bound.

* Use the baseline ones and the four [stable choices](../stable-formula.md).
  The inverse baseline is $k+1$ ones, the forward baseline $k$ ones.
  The stable alternatives are lists with $k-A$ ones and a tail of
  weight $A$ against one additional unit, as in the
  [stable table](../tailopt/exact-targets.md).
* Use any of the [28 tails](../stability/uniform-catalogue.md) with
  any nonnegative number of copies of the indicated $Q_d$.
* For $`d\in\{2,3,5,6,7\}`$ use **any** list of the values $`a_i/Q_d`$,
  $1\le i\le d$. Call $i$ its label.
* At $k=21$ also allow the
  [three-group list for 213](../tailopt/small-shift-continuation.md).

For a forward query at an integer the baseline suffices by sampling.
For other forward queries it suffices to test lists scoring more
than $C(k)$. For inverse queries one need only improve on $k+1$.
These conventions agree by the sampling bound. They include all
prescribed small and large witnesses in [the main theorem](../closure.md).

## 2. Two index choices really suffice

Fix an integer row $d$. If its labels have sum $p$ and length $n$,
their normalized cost and score are
```math
Y=\frac{p-cn}{\sqrt{(1-c)(d-c)}}
  =\frac{Q_d}d\left(p-\frac{cW}{d-c}\right),\qquad
W=dn-p,\qquad B=\sum_{i\lt j}\left\lfloor b_i b_j/d\right\rfloor.
```
Indeed the increment to $ij/d$ in the argument of a pair floor is
$`c(d-i)(d-j)/(d(d-c))<1/d`$ throughout this range.

At fixed $p$, take a longest partition reaching the target in the
inverse problem. In the forward problem take a longest one among
the highest scores affordable at that index. Both choices are longest
for their actual score. Write
```math
p-n=(d-1)R+H,\qquad 0\le H\le d-2,\qquad U=p-dR .
```
The [longest-partition bound](longest-ties.md), or the
[integer menu](../cert/integer-menu.md), gives
```math
W=(d-1)U-dH,\qquad
2B\le\frac{p(p-d)-U(U-d)}d+6.                             \tag{1}
```

**Lemma.** If $k\ge12$, $`B>C(k)`$ and $Y\le k+1$, then
$`cW/(d-c)<1`$.

Put $r=k+1\ge13$. Suppose the conclusion fails. Then
$W\ge8d-1$ and $U\ge\lceil(8d-1)/(d-1)\rceil$.
We have $2B\ge r^2-3r+4$ and $p\le Q_dr$, since $n\le p$.
Also $p^2\ge2dB$. If $`U>p/2`$, (1) yields
```math
2B\le3p^2/(4d)-p/2+6
\le\frac{3(8d-1)}{28d}r^2-\frac{\sqrt d}2r+6\lt  r^2-3r+4 .
```
For the last inequality the difference increases from $r=13$,
where it exceeds $0.43$ for each of the five $d$.

Otherwise $U\le p/2$ and $Y$ is nondecreasing in $c$. Indeed the
sign of its derivative is that of the affine function with endpoint
values $(d-1)p-2W$ and $(d-1)(p-n)$ at zero and one.
At $c'=d/(W+1)\le c$ the displacement $c'W/(d-c')$ is exactly one.
Consequently
```math
r^2\ge Y(c')^2=\frac{(p-1)^2 W}{d(W-d+1)}
            \ge\frac{(p-1)^2 U}{d(U-1)} .
```
Substitute $p\le1+r\sqrt{d(1-1/U)}$ into (1).
For $b=3-(d-2)\sqrt{(U-1)/(dU)}$ this requires
```math
r^2/U-br+U^2/d-U-1-1/d\le0 .
```
Completing the square gives the lower bound
$U^2/d-U-1-1/d-Ub^2/4$. Divided by $U$ this is increasing.
At $U=15,12,10,10,11$ for $d=2,3,5,6,7$ respectively the undivided
bound exceeds $62,16,1.3,0.23,1.19$ respectively.
Only $d=7,U=10$ remains. The quadratic is increasing for $r\ge13$
and exceeds 4 at 13. This proves the lemma.

Define $H_d(da+h)=dC(a)+ah$ for $`0\le h<d`$.
The $a$ main entries and $h$ unit labels give score $H_d(p)$
at cost at most $pQ_d/d$. By (1) and $U\equiv p\bmod d$ we have
$B\le H_d(p)+3$. The increments of $H_d$ are $\lfloor p/d\rfloor$.

* For target $M$ use $`p_d=\min\{p:H_d(p)\ge M\}`$. No index
  $p\le p_d-2$ works since $\lfloor(p_d-2)/d\rfloor\ge3$.
  Every $p\ge p_d+1$ costs more than the baseline at $p_d$ by the
  lemma. Hence test just $`p_d-1,p_d`$ with the
  [inverse rule](../cert/inverse-menu.md).
* Put $X=dS/Q_d$. The lemma gives $`p<X+1`$. Indices below
  $\lfloor X\rfloor$ cannot beat the baseline there since
  $\lfloor(\lfloor X\rfloor-1)/d\rfloor\ge3$.
  Test $\lfloor X\rfloor,\lfloor X\rfloor+1$ by the
  [forward rule](../cert/integer-menu.md).

The displayed step inequalities follow from $k\ge12$,
$p_d^2\ge2dM$ and $Q_d^2\le(8d-1)/7$.
The [fixed-index pruning](../stability/uniform-catalogue.md#6-the-integer-profiles-and-their-pruning)
uses only the integer pair scores established above.
For ties at a qualifying index take [all longest words](longest.py).

## 3. Reusing one of the 36 families

Start from the [thirty families](two-multiplicities.md) together with
the five early exceptions and 213. A witness for the first twelve
intervals is included, except possibly the stable first jump with
$Q_2$, as shown by the [initial count](intermediate-families.md).
The fixed tails use nine families other than the two stable families.
The finite-index part of the thirty-family proof applies in the
integer rows since $p^2\ge2dB$ gives $p\ge18$ for $d=6,7$.

Let $c_B=0.0027503031\ldots$ be the second-jump switch, where
$`2Q_2+a_3/Q_2-4=4Q_5-8`$. For $c\le c_B$ the two stable
families already give the cheaper choices for both jumps and the
baseline. For $`c_B<c<1/8`$ use three families in their place.
The free pair and fixed part are
```math
(1,Q_2;\ \varnothing),\qquad
(1,Q_2;\ a_3/Q_2),\qquad
(1,Q_5;\ a_3/Q_5).
```
The [two stable comparisons](../stable-formula.md) show that these
suffice. The extra family can be paid for by dropping the integer
family `3:5` in row 7, as follows.

In the representative table of [Section 1](two-multiplicities.md)
this family is used only for the words `33335` and `3333335` without
unit labels. This includes the replacements from rows $N=0,1,2$
there, which use the **last** word at $N+7$ and never need `3:5`.
With $n$ main entries and $s=4$ or $6$ threes their data are
```math
p=7n+3s+5,\quad N=n+s+1,\quad
B=7C(n)+(3s+5)n+J_s,\quad (J_4,J_6)=(14,27),\qquad
Y(c)=\frac{p-cN}{\sqrt{(7-c)(1-c)}} .
```
We can assume $`B>66`$. At $`c_0=27/10000<c_B`$, almost all these lists
are already dominated by ones. The exceptions have the following
strictly cheaper row-2 witnesses. For an index $v=2a+h$, $h=0,1$,
use $a$ copies of $Q_2$ and $h$ reciprocals.

| $s$ | $n$ with $`Y(c_0)<\min\{r:C(r)\ge B\}`$ | Corresponding $v$ |
|---:|---|---|
| 4 | 7, 10, 13, 27, 44 | 35, 46, 57, 110, 173 |
| 6 | 2, 5, 8, 22, 25 | 19, 31, 42, 94, 105 |

To check the table for $`0\le n<60`$ use the following rational comparisons.
For $n\ge60$ the polynomial
$`(Y(c_0)-1)(Y(c_0)-2)-2B`$ is positive. Indeed in powers of $n-60$
its quadratic coefficient exceeds $0.016$, its linear coefficient
exceeds $1.06$, and its constant exceeds $1.64$ for both $s$.
Thus $\lfloor Y(c_0)\rfloor$ ones suffice there.

~~~python
from fractions import Fraction as F
from math import isqrt
c = F(27, 10000)
for s, J, rows in [(4, 14, [(7,35),(10,46),(13,57),(27,110),(44,173)]),
                   (6, 27, [(2,19),(5,31),(8,42),(22,94),(25,105)])]:
    got = []
    for n in range(60):
        B = 7*n*(n-1)//2 + (3*s+5)*n + J
        r = (3+isqrt(8*B-7))//2
        Y2 = (7*n+3*s+5-c*(n+s+1))**2/((7-c)*(1-c))
        if B <= 66 or Y2 >= r*r:
            continue
        v = next(v for v in range(2, 200) if (v//2)*((v+1)//2-1) >= B)
        assert v*v*(2-c)/(4*(1-c)) < Y2
        got.append((n,v))
    assert got == rows
~~~

Finally $N/p\le9/37$ when $`B>66`$. The normalized price $Y(c)$
increases, and so does its ratio to $Q_2$, since
```math
\frac{1}{2(7-c)}+\frac{1}{2(2-c)}-\frac{N}{p-cN}\gt 0
                 \quad(c_0\le c\lt 1/8).
```
Every comparison therefore persists. This frees one family whenever
the stable choices need it. The count is at most 36 for all shifts,
including the moderate range where five suffice. No exclusion of an
arbitrary real list outside Section 1 was used.
