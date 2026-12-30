# Six digit prices and the corrections one index below

Given $M\ge1$ and $0\le c\lt1$, find the least sum $S=S_c(M)$
of a finite nonnegative list with
$\sum_{i\lt j}\lfloor x_ix_j+c\rfloor\ge M$. At that sum let $J$ be
the **highest** score. Thus every target from $M$ through $J$ has
the same minimum, and the next one costs more.

**Formula.** For rational shifts at most [ten integer square roots](roots.md)
determine the minimum and the highest score at that sum. At zero,
**five suffice**. Six
ordinary prices give the answer for all shifts outside an explicit
set of $O(\sqrt X)$ targets up to $X$. On that set also apply the
short corrections below. Minimize the resulting prices and break
ties by the largest attached score. This gives $S,J$ for every
target, including $c=0$. At positive shifts the decoder gives
every minimizing list. At zero it supplies a representative at $J$.

[Exact Python query](compact.py) · [Both endpoints](../forward/plateau.md) · [Direct maximum](../forward/six-roots.md) · [Six pairs](six-pairs.md) · [Underlying classification](all-targets.md)

For a fixed target and many shifts use [`prepare(M)`](prepare.md).
For the entire function see [the tangent calculation](sharp/tangent.md).

### An example before the rule

At $M=381$ the indices for 2 and 5 are 41 and 65. Dropping one
index in row 2 gives $p=40$, $H_2(p)=380$. Use 14 copies of $s_2$
and four of $s_5$, where $s_i=\sqrt{i-c}$. These score 380.
The exchange
```math
\boxed{s_5\longmapsto s_2,\quad (2-c)/s_5}
```
adds one point and keeps both integer indices unchanged. We now
have 15 copies of $s_2$, three of $s_5$ and one $(2-c)/s_5$.
At $c=1/65$ the minimum is $15s_2+(17-4c)/s_5$ and $J=381$.
The old names $A$ and $E$ for the two mixed families describe
the same exchange viewed from the two different indices.

## 1. Six ordinary prices

Use $C(k)=k(k-1)/2$, $u_{d,i}=(i-c)/s_d$ and
```math
k=\left\lfloor\frac{1+\sqrt{8M-7}}2\right\rfloor,\quad
j=M-C(k),\qquad 1\le j\le k.
```
Always offer $k+1$ copies of $s_1$, scoring $C(k+1)$.
For $`d\in\{2,3,5,6,7\}`$ with $d\le k$ set
```math
p=I_d=\left\lceil\frac{d+\sqrt{8dM-\kappa_d}}2\right\rceil,
\quad(\kappa_2,\kappa_3,\kappa_5,\kappa_6,\kappa_7)=(0,0,15,60,63).
```
A digit $i$ denotes one $u_{d,i}$. The sum at digit sum $p$ and
length $L$ is $(p-cL)/s_d$. Compute
```math
\begin{aligned}
r&=p\bmod d,\qquad X=(2p-d)^2-8dM,\\
U&=r+d\max\left(0,\left\lfloor\frac{d-2r+\sqrt{\max(0,X)}}{2d}\right\rfloor\right),
& R&=(p-U)/d,\\
g&=((2U+d)^2-X)/(8d), & L&=R+U+\Delta,\\
\Delta&=\begin{cases}
0&d=2,3,\\
[g=1]&d=5,\\
(3-g)_++[g=\min(U,3),\ U\le10-d]&d\ge6,\ g\le U,\\
\max(4-g,5-d)&d\ge6,\ g\gt U .
\end{cases}
\end{aligned}
```
As usual $x_+=\max(x,0)$ and brackets denote truth values.
Attach the following score to this price.
```math
\boxed{\displaystyle
J_d=M+\begin{cases}
\lfloor (X+\kappa_d)/(8d)\rfloor &c=0,\\
[d\ge6,\ g+1=\min(U,3),\ U\le10-d]&c\gt0,\ \Delta\gt0,\\
(U-g)_+ &c\gt0,\ \Delta\le0 .
\end{cases}}
\tag{1}
```
For a winning digit price take the [longest partitions](sharp/longest.py)
at $(d,p,M)$ when $c\gt0$ and at $(d,p,J_d)$ when $c=0$.
This last distinction matters. At $M=79$ one gets $p=19$ in
row 2. The positive-shift length 11 gives score 80. At zero the same
sum permits a length of 10 and score 81.

## 2. One index below

For $d=2,3,4,5,6$ with $d\le k$ take
```math
p=\begin{cases}2k+1&d=4,\\I_d-1&d\ne4,\end{cases}
\quad p=da+r,\quad 0\le r\lt d,\quad
g=M-H_d(p),\qquad H_d(p)=dC(a)+ar .
```
These variables are local to Section 2. **Skip the row unless
$1\le g\le3$.** Use this section only at $c\le1/8$.
Always discard negative counts.

**Reciprocal correction.** At $d\ge3,\ g\le2$ set $h=d+g-r$,
$m=a+1-h$. Use counts $m,h,g$ of
```math
s_d,\qquad v=u_{d,d-1},\qquad (1-c)/v .
```
The price is
```math
\frac{p-c(a+1)+g((1-c)/(d-1-c)-c)}{s_d}.
```
Its score is $M$. Indeed the within-group scores are $d,d-2,0$,
and the cross scores are $d-1,1,1$. Thus the gain over $H_d(p)$
is exactly $g$.

**Mixed correction.** At $d=2,5$ determine the base counts $A,B$
of $s_2,s_5$, and the gain $b$ before the exchange.

| $d$ | First count to compute | Other count | $b$ |
|---:|---|---|---|
| 2 | $B=4+r+2[g\gt r+1]$ | $A=(p-3B)/2$ | $(B^2-4B-r)/4$ |
| 5 | $A=2r\bmod5$ | $B=(p-3A)/5$ | $(A-1)_+$ |

Put $e=(g-b)_+$. Require $e\le1$ and $A,B-e\ge0$.
Use counts $A+e,B-e,e$ of $s_2,s_5,u_{5,2}$.
The score is $M+b+e-g$ and the price is
```math
A s_2+B s_5+e(s_2+u_{5,2}-s_5).
```
To see the arithmetic, the base score is $2C(A)+5C(B)+3AB$.
Subtract $H_2(2A+3B)$ or $H_5(3A+5B)$ respectively. This gives
the first gain in the table or $(A(A+5)-r(5-r))/10$,
equal to $(A-1)_+$ at $0\le A\le4$. In row 2 the smallest
$B\ge4$ of the prescribed parity with $b+1\ge g$ is the displayed
one. In row 5 the congruence already fixes $A$ in $[0,4]$.
The exchange contributes one point because $u_{5,2}$ scores 1
against $s_2$ and 2 against $s_5$. The two unchanged indices for
counts $m,h,e$ are $2m+3h+e$ and $3m+5h+2e$.

**One triangular correction.** At $d=3,r=0,g=2,c\le1/20$ also
take $a-3$ copies of $s_3$ and counts $1,2,1$ of
```math
s_1s_2/s_3,\qquad s_1s_3/s_2,\qquad s_2s_3/s_1.
```
This scores $M$ by the [product check](sharp/selection-middle.md#1-the-fixed-tests).

## 3. The bottom of an interval and the short lists

For $j\le2$ and $c\le1/5$ add the two [stable choices](stable-formula.md)
of score $M$, again dropping negative counts. Superscripts denote copies.
```math
s_1^{[k-2j]},\ s_2^{[2]},\ u_{2,3}^{[j-1]}
\qquad\text{and}\qquad
s_1^{[k-3j-2]},\ s_5^{[2j]},\ u_{5,3}^{[2-j]} .
```

The remaining small offers have $k\le8$ or $k=21$.
In the next table require $h+2u+l=k+1$ and $B\ge M$.
Take counts $h,u,l$ of
```math
y,\quad (2-c)/y,\quad (1-c)/y,\qquad
y^2=\frac{u(2-c)+l(1-c)}h.
```
The price is $2hy$. Its square is affine in $c$.
Pair multiplication gives the score $B$ below, except at
$c=0$ where the fourth row gives 12.

| $h$ | $u$ | $l$ | $B$ |
|---:|---:|---:|---:|
| 1 | 0 | 2 | 2 |
| 2 | 0 | 3 | 7 |
| 2 | 1 | 1 | 8 |
| 2 | 1 | 2 | 11 |
| 3 | 1 | 2 | 17 |
| 4 | 2 | 1 | 31 |

For $k=21,j\le3,c\le1/80$ include the [213-point list](sharp/extend-prices.md)
with counts $7,4,1$ of $s_3s_5/s_7,s_3s_7/s_5,s_5s_7/s_3$.
Finally, at a winning constant price and $c\gt0$ add the other
list of score 4 at $M=4$ or of score 11 at $(M,c)=(11,1/3)$.
These use one or two copies respectively of $2s_1$, and four of $s_1/2$.

## 4. Proof that no winner is lost

For positive shifts start from [the all-target rule](all-targets.md)
with the [switch additions](queries.md#all-minimizers-at-a-switch).
The present formula keeps some extra feasible choices. They cost
at least the true minimum.

The length calculation for $M\gt66$ is proved in
[the one-parameter formula](by-length.md#5-a-shortcut-for-the-19-integer-families).
For clarity, $B_U=dC(R)+RU$, $g=M-B_{U+d}$ and $B_U-B_{U+d}=U$.
The first index is $I_d$, since the highest digit score there equals
$\lfloor((2p-d)^2+\kappa_d)/(8d)\rfloor$.
These facts extend through 66 for the indicated $d\le k$.
The small check below uses the proved [partition query](sharp/longest-ties.md).

At positive shift, while $U$ stays fixed, increasing $M$ increases
$g$ by the same amount. To compute the last score at this length
look for the last $g$ giving the same $\Delta$. For $g\le U$,
a zero correction lasts through $U$. The only repetitions of a
positive correction are the step into $g=\min(U,3)$ for
$d\ge6,U\le10-d$, and they last one extra step. When $U$ drops by
$d$, the baseline length drops by $d-1$, more than any possible
upward correction in that row. At the transition above $H_d(p)$
the short words give a strict length decrease whenever available,
as seen by putting $U=r$ and comparing the two branches for $\Delta$
(or $U=d$ before and $U=0$ after at residue zero).
Above $H_d(p)$ there are at most two steps and the second is
strictly shorter. This proves (1). For zero shift take the full
digit maximum at the same index.

~~~python
from compact import C, ROWS, index, _digits, longest
for d in ROWS:
    for M in range(C(d)+1,67):
        p=index(d,M)
        n,J=_digits(d,p,M,True)
        assert not longest(d,p-1,M)
        assert sum(longest(d,p,M)[0])==sum(longest(d,p,J)[0])==n
        nxt=longest(d,p,J+1)
        assert not nxt or sum(nxt[0])<n
        _,J0=_digits(d,p,M,False)
        assert longest(d,p,J0) and not longest(d,p,J0+1)
~~~

For the remaining prices in the [selection table](all-targets.md#1-the-formula-for-m66),
the $B,D$ tests have exactly $h=d+g-r$ highs and $g$ lows.
The $A$ tests in row 2 at $r=0$ give $(B,e)=(4,1),(6,0),(6,0)$,
and at $r=1$ give $(5,0),(5,1)$. Row 5 uses the $E$ choices at
$(r,g)=(1,2),(2,3),(4,2),(4,3)$, giving respectively
$(A,e)=(2,1),(4,0),(3,0),(3,1)$. Thus both series follow
from the exchange. The extra triangle covers $G$.
If a shorter-index construction fails, the integer price is
already present, also at $67,93,213,1894,1895$.
Row 4 uses $p=2k+1$. The initial table uses the same rules for
37, 38 and 58. The short list at 213 wins only below $1/80$,
as checked by [the price path](queries.md).

The product calculations hold throughout the required ranges.
For digit prices up to $c=1/8$ use
[the floor check](queries.md#scores-on-open-pieces), also valid
for all $c\lt1$ in rows 2 and 3 by direct substitution.
The other digit prices and Section 2 are unnecessary above $1/8$,
by [the two-label reduction](nearcritical/line-ties.md) and
[the small rows](plusone/ninth-row.md). For $k\ge12$ the same
reduction permits skipping every test outside row 2 and Section 3
when $ck\ge1.91$, and skipping row 2 as well when $ck\ge6-2\sqrt2$.
The mixed and triangular tests in Section 2 are needed only up to
$1/20$ by [the comparison through all shifts](queries.md#scores-on-open-pieces).
The extra mixed tests retained up to $1/8$ have the indicated
products by direct multiplication. Counts in Section 3 reproduce
the other short lists and the constant-price additions. This proves
coverage of every positive-shift minimizer. Taking the largest
score gives $J$.

## 5. Why the zero-shift endpoint is also correct

For fixed target, take winners along a sequence $c\downarrow0$.
There are finitely many choices of counts, so a subsequence has
constant counts. Upper semicontinuity of floors gives feasibility
at zero and the limit cost is at most $S_0(M)$. This proves the
minimum formula. The endpoint requires one further observation.

Apply the limit argument at $J$, which lies in the same triangular
interval as $M$ by [sampling](finite-method.md#1-locating-the-right-interval).
Take a selected list there, of sum $S_0(J)=S_0(M)$.
The always-available digit price at $I_d(M)$ excludes any winning
digit price at a larger index. Thus a digit winner at $J$ has the
same index at $M$, and (1) includes its score.
Every selected correction from Section 2 costs strictly more than
$p/\sqrt d$ at zero. Since $I_d(M)\le I_d(J)=p+1$ for $d\ne4$,
it follows that the earlier index is still $p$ at $M$. Row 4 has
the same $p$ throughout the triangular interval.

At that fixed $p$ a smaller required gain in a reciprocal test would
strictly reduce the price, since the numerator at zero is
$p+g/(d-1)$. The $G$ choice costs more than the one-point reciprocal
choice with the same main count. In row 5 a smaller gain keeps
$A,B$ fixed and may remove the exchange. In row 2 it may also
reduce $B$ by two, saving $2\sqrt5-3\sqrt2$, greater than the cost
$\sqrt2+2/\sqrt5-\sqrt5$ of a single exchange.
Thus if the price stays the same, a mixed list giving the score at
$J$ is retained. In Section 3 both stable alternatives at $j=2$
are dearer at zero than an available $j=1$ choice. The short
lists are included for every earlier qualifying target in the interval.
This proves the endpoint assertion.

## 6. How often must the corrections be tried?

Through $X$, Section 2 can be active only within three points above
$H_d(p)$, with $p=O(\sqrt X)$ for each of the five labels.
The nonconstant choices in Section 3 likewise require one of two
positions in a triangular interval, apart from bounded exceptions.
Thus the six prices suffice simultaneously for every shift outside
a union of explicitly given quadratic sequences of size $O(\sqrt X)$.
One root gives $k$. Four more give all five indices, since
[row 6 follows from rows 1, 2 and 3](roots.md). Only at positive
shifts do we need the lengths, at most one further root per
surviving digit price. All correction tests use only integer
operations on the resulting indices.

For rational $c=a/b$ the program stores a price times $\sqrt b$ as
$(\sqrt L+\sqrt R)/\sqrt D$ with integer radicands. After squaring
and clearing denominators, comparison reduces to the sign of
$x+2\sqrt u-2\sqrt v$. Interchange the prices if $x\lt0$.
For $x\ge0$, if $w=4(v-u)-x^2$ is negative the sign is positive.
Otherwise take the sign of $16x^2u-w^2$. Thus minimization uses
no numerical approximations. The vectors themselves are decoded
only when requested.
