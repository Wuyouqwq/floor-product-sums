# One length parameter for all 36 families

Let $0\le c\lt1$, $M\ge1$ integral, and put
```math
B_c(x)=\sum_{i\lt j}\lfloor x_i x_j+c\rfloor,\qquad
S_c(M)=\min_{B_c(x)\ge M}\sum_i x_i .
```
Lists are finite and nonnegative. Omit zeros and ignore order.
Write $C(t)=t(t-1)/2$. A superscript in brackets means repetition.

**Theorem.** Given $M$ and $c$, all [36 families](sharp/coordinates.md#4-one-exact-example-from-each-of-the-36-families)
can use the same integer parameter $L$, the number of positive entries.
In a fixed family both multiplicities are explicit piecewise affine
functions of $L$. There are 34 straight lines and two graphs made of two
straight pieces each. On a piece, one quadratic inequality and one
congruence suffice. At most 38 such calculations give $S_c(M)$ and
one minimizing list. With the tie rule of Section 7 we also recover
the largest score at this minimum. No search over lengths or special
list of target numbers is needed.

This is a reduction of the [all-target classification](all-targets.md)
and the [36-family cover](sharp/one-table.md), including their
computer-assisted steps. The number 38 bounds the work of this
parametrization. We do not claim it is minimal. The earlier seven
tests remain useful for computing the lower envelope and **all** ties.

[Exact implementation](by_length.py) · [Limits of a length-only rule](length-limits.md) · [Reproduction](../reproduce.md)

## 1. Start with a pair of values

Take $u=\sqrt{2-c}$ and $v=(1-c)/u$. With $n$ copies of $u$ and $m$ of
$v$, put $L=n+m$ and $p=2n+m$. Then
```math
n=p-L,\quad m=2L-p,\qquad
B_c=(p-L)(L-1),\qquad T=\frac{p-cL}{\sqrt{2-c}}.
```
The first feasible $p$ is $1+\lceil 2\sqrt M\rceil$. At that index
the cheapest choice has
```math
\boxed{\displaystyle L=\left\lfloor
\frac{p+1+\sqrt{(p-1)^2-4M}}2\right\rfloor .}
```
Indeed the maximum score at $p$ is $\lfloor(p-1)^2/4\rfloor$, and at
fixed $p$ the sum decreases with length for $`c>0`$. This gives a
candidate. Global optimality still requires the other families.

For $M=79$ we get $p=19$, $L=11$, hence $(n,m)=(8,3)$ and score 80.
The shorter choice $(9,1)$ scores 81. Its sum is greater by
$c/\sqrt{2-c}$, exactly zero at the unshifted endpoint.

## 2. One formula

Define seven integers, all independent of $c$,
```math
\boxed{\displaystyle I_d=\left\lceil
\frac{d+\sqrt{\max(0,8dM-\kappa_d)}}{2}\right\rceil},\qquad
(\kappa_1,\ldots,\kappa_7)=(0,0,0,0,15,60,63).
```
In particular $K=I_1$ is the least integer with $C(K)\ge M$.

Each row specifies $u,v$, a fixed multiset $Y$, and one or two linear
bounds $an+bm\le P$. At least one bound must be tight. Put $`t=L-|Y|`$.
For **every** row use
```math
\boxed{\displaystyle
m(L)=\min_{(a,b,P)}\frac{P-at}{b-a},\qquad n(L)=t-m(L).}
\tag{1}
```
All denominators are nonzero. Rows with two bounds have $`b>a`$ in
both. Retain only nonnegative integer counts satisfying the bounds.
The candidate is $`Y\cup u^{[n]}\cup v^{[m]}`$.

Write $f(z)=\lfloor z+c\rfloor$, $`w_u=\sum_{y\in Y} f(uy)`$, and
similarly for $w_v$. On a straight piece the only score test is
```math
f(u^2) C(n)+f(uv)nm+f(v^2) C(m)+w_u n+w_v m+B_c(Y)\ge M . \tag{2}
```
Take the least $\sum Y+nu+mv$ among all retained candidates.
Use the **actual** pair scores in (2), even if the coefficients of
the linear bound came from a different shift.

**How to evaluate (1) without scanning.** On $an+bm=P$ put $g=\gcd(a,b)$.
If $g\nmid P$ skip the piece. Otherwise take the least nonnegative $m_0$
with $bm_0\equiv P\bmod a$ and set $`n_0=(P-bm_0)/a`$. Then
```math
(n,m)=(n_0,m_0)+j(-b/g,a/g),\qquad
L=|Y|+n_0+m_0+j(a-b)/g.
```
Here $j$ just indexes a progression of lengths. Nonnegativity and the
other bound cut it to an integer interval. Start from its cheaper end.
The score condition is quadratic in the distance from that end. If
the start fails, take the ceiling of the first nonnegative root and
check membership and score. A narrow interval can contain no integer.
A constant or linear polynomial is immediate. In [the program](by_length.py)
we interpolate **twice** the score gap to keep the coefficients integral.

## 3. The 36 rows

Use original coordinates throughout,
```math
s_i=\sqrt{i-c},\quad u_{d,i}=(i-c)/s_d,\quad
h_d=u_{d,d-1},\quad l_d=(1-c)/h_d .
```

### Integer labels, rows 1–19

Use $u=s_d$, $v=u_{d,b}$. Each digit $i$ of the word $W$ adds one
$u_{d,i}$ to $Y$. The empty word is denoted by a dash. The bound is
```math
d n+b m\le I_d-\sum_{i\in W}i .
```

| Rows | $d$ | Pairs $(b,W)$ in order |
|---|---:|---|
| 1 | 2 | $(1,-)$ |
| 2 | 3 | $(1,-)$ |
| 3–4 | 5 | $(1,-),(1,23)$ |
| 5–7 | 6 | $(1,-),(1,23),(1,223)$ |
| 8–12 | 6 | $(2,33334),(2,3334),(4,233),(2,333),(4,2233)$ |
| 13–15 | 7 | $(1,-),(1,24),(1,224)$ |
| 16–19 | 7 | $(4,22),(3,5),(4,222),(4,2)$ |

Row 17 changes with $c$ as specified below. In the other integer rows
the sum is exactly $`(I_d-cL)/s_d`$. For $`M>66`$ one can obtain all the
needed lengths from just five square roots after computing the indices.
See Section 5.

### Stable and mixed values, rows 20–30

| Row | $(u,v)$ | $Y$ | Bounds |
|---|---|---|---|
| 20 | $`(s_1,s_5)`$ | empty | $4n+9m\le4K$ |
| 21 | $`(s_1,s_5)`$ | $u_{5,3}$ | $n+2m\le K-2$ |
| $22+e$, $e=0,1$ | $`(s_2,s_5)`$ | $`u_{5,2}^{[e]}`$ | $2n+3m\le I_2-1-e$, $3n+5m\le I_5-1-2e$ |
| 24, 26–30 | $`(s_d,h_d)`$ | $`l_d^{[j]}`$ | $dn+(d-1)m\le I_d-1-j$ |
| 25 | $`(s_3,s_1s_3/s_2)`$ | $`s_1s_2/s_3,\ s_2s_3/s_1`$ | $3n+2m\le I_3-6$ |

For rows $24,26,27,28,29,30$ respectively use
$(d,j)=(3,1),(4,1),(4,2),(5,1),(5,2),(6,2)$.
For the two mixed rows the entire rule for the number of $s_5$'s is
```math
m=\min\left(I_2-1-e-2t,\ \frac{I_5-1-2e-3t}{2}\right).
```
At $M=381$ the two indices are 41 and 65. With $e=1$, $L=19$, $t=18$,
this gives $\min(3,4)=3$ and $n=15$. At $c=1/65$ the minimum is
$`15s_2+3s_5+u_{5,2}`$. The same formula allows the roles of the
two large groups to reverse.

### Six fixed lists, rows 31–36, and the one replacement

We enlarge the six fixed lists to allow the same calculation at
every target. Any additional list must still pass (2).

For a triple $(p,r,\ell)$ put
```math
y^2=\frac{p(2-c)+\ell(1-c)}r,\quad
(u,v)=(y,(2-c)/y),\quad Y=((1-c)/y)^{[\ell]},
\qquad n+2m\le K-\ell .
```
Use $(0,1,2),(1,2,1),(1,2,2),(1,3,2),(2,4,1)$ for rows 31–35.
For row 36 take
```math
(u,v)=(s_3s_5/s_7,s_3s_7/s_5),\qquad
Y=(s_5s_7/s_3),\qquad 2n+3m\le I_2-5 .
```

The following rule keeps one set of 36 families for each shift.

| Shift | Row 17 |
|---|---|
| $0\le c\lt27/10000$ | Integer row as above |
| $27/10000\le c\lt1/5$ | $`(u,v)=(s_1,u_{2,3})`$, $`Y=s_2^{[2]}`$, $n+2m\le K-3$ |
| $1/5\le c\lt1$ | Triple $(0,2,3)$ in the preceding construction |

The two rational endpoints are convenient choices for this cover.
They need not be the shifts at which individual minimizers change.

## 4. Proof of coverage

Every candidate is an actual list evaluated by (2). It is enough to
show that one minimizer always survives. We first assume $`c>0`$.
Use the [selection table](all-targets.md#1-the-formula-for-m66)
and the [reduction to 36 families](sharp/one-table.md). In this proof
$k=K-1$ and $M=C(k)+j$ with $1\le j\le k$.

### Why there is only one integer index per row

For $p=da+r$, $0\le r\lt d$, define $H_d(p)=dC(a)+ar$. For $1\le d\le7$,
```math
H_d(p)=\left\lfloor\frac{(2p-d)^2}{8d}\right\rfloor
      =\left\lceil\frac{p(p-d)}{2d}\right\rceil .
```
Indeed the errors before rounding are $(2r-d)^2/(8d)$ and
$r(d-r)/(2d)$, each at most $d/8\lt1$. Thus the first index with
$H_d(p)\ge M$ is $q_d=\lceil(d+\sqrt{8dM})/2\rceil$.

For $`M>66`$ the [reduction to two indices](sharp/one-table.md#2-two-index-choices-really-suffice)
and the [integer partition rule](cert/inverse-menu.md)
gives the following maximum score at relevant indices, using the
ordinary digit score $`\sum_{i\lt j}\lfloor b_i b_j/d\rfloor`$.

| $d$ | Maximum at $p$ |
|---|---|
| 2, 3 | $H_d(p)$ |
| 5 | $`H_d(p)+[r=0]`$ |
| 6, 7 | $`H_d(p)+1+[r=0]`$ |

Here and below $`[E]`$ is 1 when $E$ holds and 0 otherwise. In the last
two lines this maximum is $`\lfloor p(p-d)/(2d)\rfloor+1+[d\ge6]`$.
Equivalently all three lines are
$\lfloor((2p-d)^2+\kappa_d)/(8d)\rfloor$. The first possible index
is precisely $I_d$. No small-index correction is needed here. Any
feasible partition has $p^2\ge2dM$, and the short words attaining
the extra points are available already at $p=q_d-1$ for $d\ge5$.

The increments $`H_d(p+1)-H_d(p)=\lfloor p/d\rfloor`$ put $I_d$ in
$`\{q_d-1,q_d\}`$. In the selection table the integer test uses
$q_d-1$ exactly when its extra points suffice, and otherwise uses
$q_d$ if an integer test is selected. The four replacements in row 2
all use $`I_2=q_2`$. The fallback at 67 in row 6 has $I_6=32$.
All other selected tests in rows 2, 3, 5 and 6 use index $I_d-1$.

The [nineteen integer families](sharp/two-multiplicities.md#1-a-cover)
supply a longest qualifying partition at every needed integer index.
For rows 6 and 7 the required index is at least 18. At the relevant
shifts their representatives have the stated price. More generally
the actual pair score of two digits never drops below the digit score,
since
```math
u_{d,i}u_{d,j}+c=\frac{ij}{d}
      +\frac{c(d-i)(d-j)}{d(d-c)}.
```
The smaller catalogue needs only one representative. Other partitions
of the same length and price may carry different scores.

### The other lines

* **Stable choices.** Row 20 contains both $(K,0)$ and $(k-8,4)$.
  Row 21 contains $(k-5,2)$. Only nonnegative counts are used.
  The middle version of row 17 contains $(k-2,0)$ and $(k-4,1)$.
  These are the baseline and all four [stable constructions](stable-formula.md).
  Up to $27/10000$ the first two rows already suffice, by the
  stable comparisons. The [exchange proof](sharp/one-table.md#3-reusing-one-of-the-36-families)
  excludes the displaced integer words from $27/10000$ onwards up to
  $1/8$. From $1/8$ the [moderate-shift theorem](nearcritical/moderate-shifts.md)
  has no need for them. At and above $1/5$ neither stable alternative
  improves the baseline.
* **Rows 24–30.** An $h_d$ has index weight $d-1$, and $l_d$ has
  weight 1. For the $G$ choice of row 25, the two variable small
  terms have weight 2 each and the two fixed terms together have
  weight 5. These are exactly the stated lines at index $I_d-1$.
  In row 4 of the selection table $j=1,2$ gives
  $H_4(2k+1)=C(k)$ and $I_4=2k+2$.
* **The two directions in rows 22–23.** An $A$ choice has
  $2n+3m+e=I_2-1$. An $E$ choice has $3n+5m+2e=I_5-1$.
  We must also check the other inequality in each case.
  Only $c\lt1/8$ matters for these choices. Both counts are positive
  for a required mixed winner. In particular the possible six copies
  of $s_5$ alone at 74 or 75 lose to $13s_1$.
  Put $`R=s_2/s_5`$, so $\sqrt{5/13}\lt R\le\sqrt{2/5}$.
  The sum $`T=ns_2+ms_5+e u_{5,2}`$ satisfies
  $`\displaystyle T/s_2=n+m/R+eR>(2n+3m+e)/2,\qquad T/s_5=nR+m+eR^2>(3n+5m+2e)/5 .`$
  The second strict inequality uses $`R+R^2>1`$ when $e=1$.
  For $d=2,5$ a feasible integer partition at $I_d$ has sum at
  most $`I_d s_d/d`$, since its length is at least $I_d/d$.
  A winner must satisfy both integer bounds. One is tight, proving
  the minimum in (1) for these rows.
* **The list at 213.** At $M=213$ we have $I_2=31$. The required
  counts satisfy $2\cdot7+3\cdot4=31-5$. There is no need for an
  instruction to detect this target.

### Small targets and zero shift

For $M\le66$ the following checks against the
[initial tables](all-targets.md#3-the-first-66-targets) suffice.
Start with $K$ equal entries. For the reciprocal constructions with
$d=2,3$, only the following targets require a test. The first column
gives the index $p=I_d$ to use. For instance, at $M=38$ test $d=3$
with $p=17$. At $M=39$ test both $d=2$ with $p=14$ and $d=3$ with $p=17$.

| Index $p$ | Targets $M$ to test for $d=2$ | Targets $M$ to test for $d=3$ |
|---:|:---|:---|
| 5 | 4 | — |
| 7 | 8, 9 | — |
| 8 | 12 | 7 |
| 9 | 16 | — |
| 11 | 22–25 | — |
| 12 | 29, 30 | 18 |
| 13 | — | 22 |
| 14 | 39–42 | — |
| 15 | 46–49 | — |
| 16 | 56 | — |
| 17 | — | 38–40 |
| 19 | — | 50, 51 |
| 20 | — | 57 |

The remaining tests use the other families.

* For the triples at targets $2,8,11,17,31$, take $(n,m)=(r,p)$.
  In each case $r+2p+\ell=K$. The same identity holds at 7 for
  the extra triple. It is needed only above $`2-\sqrt3>1/5`$.
* At 37 use row 26 with $(3,2)$ or the stable choice when it wins.
  The [switch to that choice](sharp/intermediate-families.md) occurs
  above $27/10000$. At 38 use row 10 with $(2,1)$, giving
  $6\cdot2+4+2+3+3=24=I_6$. At 58 use row 24 with $(5,2)$.
  The stable and equal choices already include every required endpoint.

Thus the construction covers every positive shift. For fixed $M$
the indices bound the counts independently of $c$. Along some sequence
$c\downarrow0$ we can therefore use the same row and counts for the
winning lists. Their limits satisfy (2) at zero by upper semicontinuity
of the floor. Their sums are at most $S_0(M)$, since any unshifted
feasible list remains feasible at positive shift. The limit proves
the assertion also at zero.

## 5. A shortcut for the 19 integer families

Here $`M>66`$ and $`d\in\{2,3,5,6,7\}`$. The following formula computes
the length of a longest qualifying digit partition. It does not need
the shift. It is enough to use this one length in every retained
integer family of the same $d$. If the replacement for family 17 is
active, handle it by (1)–(2) instead.

Put $p=I_d$, $r=p\bmod d$, $X=(2p-d)^2-8dM$ and
```math
U=r+d\max\left(0,\left\lfloor
  \frac{d-2r+\sqrt{\max(0,X)}}{2d}
\right\rfloor\right),\qquad
R=\frac{p-U}d,\qquad g=\frac{(2U+d)^2-X}{8d}.
```
Then the length is
```math
\boxed{L_d=R+U+\Delta},\qquad
\Delta=\begin{cases}
0 & d=2,3,\\
{}[g=1] & d=5,\\
\max(0,3-g)+[g=\min(U,3)\text{ and }U\le10-d]
    & d=6,7,\ g\le U,\\
\max(4-g,5-d)&d=6,7,\ g\gt U.
\end{cases}
```
In particular **the entire correction is between $-2$ and $3$**.
For a word $W$ one recovers the counts directly from
```math
m=\frac{d(L_d-|W|)+\sum_{i\in W}i-p}{d-b},\qquad
n=L_d-|W|-m.
```
Discard nonintegral or negative counts and test (2).

**Proof.** Set $B_v=(p(p-d)-v(v-d))/(2d)$. When $H_d(p)\ge M$,
$U$ is the largest $v\equiv p\bmod d$ with $B_v\ge M$.
When $H_d(p)\lt M$ the formula sets $U=r$, including $r=0$.
In both cases $`g=M-B_{U+d}=M-B_U+U`$.

We have $R\ge4$. In the second case use $p^2\ge 2dM$.
In the first case $U\ge1$ and
$`H_d(p-1)=B_U-R+H_d(U-1)\lt M\le B_U`$.
Hence $H_d(U-1)\lt R$ and $U\le d+R$.
If $R\le3$, then $M\le dC(3)+3(d+3)\le51$, impossible.

Read lengths in the [proved inverse partition rule](cert/inverse-menu.md).
For $g\le U$ the empty word has length $R+U$. Row 5 gains one
at $g=1$. Rows 6 and 7 gain two at $g=1$ and one at $g=2$.
The overrides gain one further unit at $(U,g)=(1,1),(2,2),(3,3)$
and, in row 6 only, at $(4,3)$. For $`g>U`$ the possible cases have
$g=U+1$ or $(U,g)=(0,2)$. In row 5 only $(0,1)$ occurs and gives
$R+1$. In rows 6 and 7 the short words give $R+3$ at $g=U+1$,
except for $U=d-1$ where they give $R+4$. At $(0,2)$ they give
$R+2$. These are exactly the displayed corrections.

For instance at $M=76$ in row 5 one gets $p=30$, $H_5(p)=75$,
$U=0$, $R=6$, $g=1$ and $L_5=7$. The partition has five 5's,
one 2 and one 3. Treating the negative discriminant as an ordinary
exact square at $U=5$ would give the wrong length.

## 6. What the parameter determines

Given $M$ and the family, (1) determines the counts from $L$. The
family is still essential. At $M=125$, $c=10^{-6}$ the digit lists
with respective counts $(2,0,9),(1,2,8),(0,4,7)$ at labels $1,2,3$
all have length 11 and sum $(29-11c)/s_3$. They score 126, 125 and 125.
For all ties use [the full query](queries.md).

The target also matters. Even at one fixed shift there can be hundreds
of different uniquely optimal lists with the same length. See
[the examples and lower bounds](length-limits.md).

## 7. An intrinsic parameter for the whole sequence of answers

There is a second, target-independent way to name the lists.
Order them by the **largest score attainable at their sum**. Define
```math
J_c(M)=\max\{B_c(x):\textstyle\sum x_i=S_c(M)\}.
```

**Endpoint theorem.** Among the candidates from (1)–(2), first minimize
the sum and then maximize the score. The resulting score is exactly
$J_c(M)$, even at a tie and also at $c=0$. This takes the same 38
quadratic calculations. On a piece of constant sum, maximize its
quadratic score at the two endpoints and, if concave, the lattice
points on either side of the vertex. At zero shift use the general
rule on the integer rows as well. Choosing a longest word at zero
can miss the highest score.

For example at target 79 we obtain

| $c$ | $J_c(79)$ | A list at the right endpoint |
|---:|---:|---|
| $0$ | 81 | $`s_2^{[9]},u_{2,1}`$ |
| $1/100$ | 80 | $`s_2^{[8]},u_{2,1}^{[3]}`$ |
| $1/5$ | 91 | $`s_1^{[14]}`$ |

In particular, for fixed $c$ use the natural set of indices
```math
\mathcal J_c=\{J\ge1:S_c(J)\lt S_c(J+1)\}.
```
The sums at these indices are strictly increasing. At each of them
every minimizer scores exactly $J$. Every distinct minimum sum occurs
once. For a target $M$, its index is $`J_c(M)=\min\{J\in\mathcal J_c:J\ge M\}`$.
Reapplying the deterministic rule at this index gives the same
representative throughout the plateau, using only $J$ and $c$.
There can be gaps in this indexing. It does not give a consecutive
rank to the different sums.

**Proof.** Write $J=J_c(M)$ and $K=I_1(M)$. By
[sampling](finite-method.md#1-locating-the-right-interval),
```math
C(K-1)\lt M\le J\le C(K),\qquad S_c(J)=S_c(M).
```
The endpoint exists because the scores are integers in a bounded
range. A list reaching at least $J$ at this minimum must score $J$.
Choose such a list from the proof of coverage at $J$. It suffices
to show that its line constraints also hold at $M$. The indices
$I_d$ are nondecreasing. Any row using only $K$ is automatic.

For $d=2,3,4$ at every target and $d=5,6,7$ at $`M>66`$ the digit
construction gives
```math
S_c(M)\le I_d(M)s_d/d . \tag{3}
```
Indeed the index can be attained with digit score at least $M$,
and each digit $i$ costs at most $i s_d/d$. This works also with
the baseline digit construction for $d=4$.

* For an integer winner at $J$ with $p=I_d(J)$, length $L$, put
  $W=dL-p$. Its sum satisfies
  $`\displaystyle \frac{d S_c(J)}{s_d}=p-\frac{cW}{d-c}>p-1.`$
  The strict inequality is the [displacement lemma](sharp/one-table.md#2-two-index-choices-really-suffice)
  for $`J>66`$, $0\lt c\lt1/8$. For $c=0$ it is immediate.
  Together with (3) it forces $I_d(M)=p$.
* For the remaining reciprocal choices the same strict inequality is
  $c((d-1)m+1)\lt d$, where $m$ is the reciprocal count.
  Through 66 and in the [moderate range](nearcritical/moderate-shifts.md)
  the chosen lists have $d=2,3$ and $m\le5$ when $c\lt1/5$.
  For $c\ge1/5$ use the [short list](nearcritical/finite-window.md).
  In row 3 only $m=2$ at 7 is needed, through $2-\sqrt3$.
  In row 2 we need only $m=1,2$. The latter cannot be necessary at
  $c\ge2/3$, since $`Q_2=s_2/s_1\ge2`$ and $`nQ_2+2/Q_2\ge 2n+1>K`$
  at the corresponding targets $12,29,30,56$.
  The remaining integer choice at 38 has $`I_6(37)=I_6(38)=24`$.
* For a selected row with $p=I_d(J)-1$ it suffices to show
  $`d S_c(J)/s_d>p`$. Both strict bounds for the mixed cases were
  proved in Section 4. Applying (3) at $M$ preserves the tight bound
  and the other inequality. For the $h_d$ rows the difference from
  $p$ is
  $`\displaystyle j\frac{1-(d-1)c}{d-1-c}-\frac{cm}{d-c}>0 ,`$
  where $j$ counts the fixed $l_d$'s. This expression decreases
  with $c$. At $1/8$ it is still positive for the largest needed $m$,
  respectively $4,4,5,5,7,7$ in rows $24,26,27,28,29,30$,
  by the [tail table](stability/uniform-catalogue.md).
  No such winner is needed above $1/8$. At 37 or 58 use the
  baseline construction in (3), which works at all targets for
  $d=3,4$.
  In row 25 the fixed part together with the two copies of $v$ has
  sum divided by $s_3$ equal to
  $`2s_1/s_2+s_2/s_1+s_1s_2/s_3^2>2\sqrt2+1/3>3`$ for $c\le1/8$.
  This proves the required inequality for index $3n+9$.
* At 213 the whole interval $211\le M\le213$ has $I_2=31$.

For $c=0$ take the limiting witness at $J$ from Section 4. The
strict bounds just used hold directly at zero, so the argument
also applies to it. For $`c>0`$ the five-length shortcut still suffices.
A longer qualifying partition at the same index for $M$ would have
strictly smaller sum, contradicting $`S_c(M)=S_c(J)`$.

Consequently at least one list scoring $J$ survives at $M$.
The stated tie rule picks that score. Maximality of $J$ gives
$`S_c(J+1)>S_c(J)`$ and monotonicity gives every assertion about
$\mathcal J_c$ above.
