# Two skipped scores and a necessary third value

Continue the [first seven intervals](../nearcritical/small-budgets.md).
For $`0<c<1`$ put $d=1/(1-c)$, $a_j=1+(j-1)d$, $a=a_2$, $b=a_3$,
$s=\sqrt a$, $q=\sqrt b$. A normalized pair earns at least $j$
points exactly when its product reaches $a_j$. Write $C(k)=\binom k2$.
All sums and coordinates below are normalized. Multiply them by
$\sqrt{1-c}$ to recover the original units.

## Two more intervals, for every shift

For $`k\le T<k+1`$ the maximum is $C(k)$ plus the number of entries
in row $k$ at most $T$, counting repetitions.

| $k$ | First | Second | Third | Fourth |
|---:|:---|:---|:---|:---|
| 7 | $\min(P,X)$ | $X$ | $X$ | $Y$ |
| 8 | $W$ | $W$ | $Z$ | |

Here are the prices and **all** minimizing lists at the active
thresholds, up to permutation and zeros. Brackets denote repetitions.
At $P=X$ use all three lists for that price.

| Price | Score | Lists |
|:---|---:|:---|
| $P=4q+1/q=3q+2a/q$ | 22 | $`(q^{[4]},1/q)`$ and $`(q^{[3]},(a/q)^{[2]})`$ |
| $X=4s+3/s$ | 24 | $`(s^{[4]},(1/s)^{[3]})`$ |
| $Y=5s+1/s$ | 25 | $`(s^{[5]},1/s)`$ |
| $W=5s+2/s$ | 30 | $`(s^{[5]},(1/s)^{[2]})`$ |
| $Z=4\sqrt{2a+1}$ | 31 | $`((a/h)^{[2]},h^{[4]},1/h)`$ with $h=\sqrt{2a+1}/2$ |

For clarity, at $P=X$ all three minimize the cost of reaching at
least 22. Only the $X$ list attains the maximum 24 at that cost.
The sign of $P^2-X^2=16(a-2)+1/b-9/a$ changes once from negative to
positive for $`2<a<9/4`$, at $c=0.18948934\ldots$. There is a direct
jump from 21 to 24 on the latter side while $`X<8`$. The other
prices satisfy $`Y-X=(a-2)/s>0`$ and $`Z^2-W^2=7a-4-4/a>0`$.
Each claimed score follows by multiplying the entries. For $`Z<9`$
we have $`2<a<65/32`$, $`b<(a/h)^2<a_4`$, and $`1<h^2,a/h^2<a`$.
Thus the two largest entries earn three together, their eight
pairs with the middle entries earn two each, and the other twelve
pairs earn one each.

**The third value is necessary.** Row 8 gains three precisely for
$`0<c<1/33`$ and $`Z\le T<9`$. Throughout this entire range, restricting
the list to two distinct positive values gives exactly 30 instead
of 31. This assertion concerns the entries of the list, independently
of how many points an edge earns.

### The example $c=1/65$

Now $a=129/64$, $b=194/64$. The first gain above the
[eventual formula](../stable-formula.md) occurs in row 2 at
$`2\sqrt2<2s`$, with $(\sqrt2,1/\sqrt2,1/\sqrt2)$. The first gain
of three occurs in row 4 at $3s+1/s=451/(8\sqrt{129})$, with
$`(s^{[3]},1/s)`$. These follow from the earlier intervals. Row 6
also gains three using $`(q^{[3]},(1/q)^{[3]})`$. Row 7 is the
first to gain four. Row 8 is the first in which gaining three
requires three distinct positive values.

| Target score at least | Least normalized sum | Decimal |
|---:|:---|---:|
| 22 | $105/\sqrt{194}$ | 7.538561 |
| 23 or 24 | $708/(8\sqrt{129})$ | 7.791991 |
| 25 | $709/(8\sqrt{129})$ | 7.802996 |
| 29 or 30 | $773/(8\sqrt{129})$ | 8.507357 |
| 31 | $\sqrt{322}/2$ | 8.972179 |

| First occurrence | Row | Minimum in original units |
|:---|---:|:---|
| Above the eventual formula | 2 | $\sqrt{512/65}$ |
| Gain of three | 4 | $451/\sqrt{8385}$ |
| Gain of four | 7 | $709/\sqrt{8385}$ |
| Gain of three requiring three distinct positive values | 8 | $\sqrt{5152/65}$ |

For 31 the normalized middle entry is $h=\sqrt{322}/16$.
Although four copies of $\sqrt{a_5}$ now cost precisely nine,
the three-value list still gains three below nine.

## Finite reduction

The short checker [verify_early.py](verify_early.py) uses the
[two-endpoint argument](../nearcritical/small-budgets.md) with
additional pruning. Run `python -B verify_early.py` in this directory.
Its only local import is the function that suggests weights.

Sort entries in decreasing order. The upper triangle of demanded
scores decreases weakly along rows and columns. Starting from actual
scores of total at least $M$, subtract a unit from the final occupied
cell of the last occupied row repeatedly until the total is $M$.
Discard isolated vertices. All remaining demands are lower bounds.
The reverse recursion either increases that last cell, appends one
to its row, or starts a new row with one, subject to the left and
upper neighbors. Every triangle has a unique predecessor.

At size 21 and above the checker prunes three kinds of subtrees.
If the first cell is one, all descendants are binary under this
recursion. The [binary bound](../nearcritical/all-budgets.md)
excludes more than $C(k)$ required unit products for $`T<k+1`$ in
these rows. That bound counts all products at least one once,
even if the original list had higher scores on some edges.
If the first row sums to at least 21, its leading
coordinate $x$ forces $`T\ge x+21/x>9`$. Finally any certificate
giving $`T>9`$ at $d=1$ holds for every extension and larger $d$.

The tests below compare $T^2$ to the square of the indicated
price from $d=1$ up to the indicated endpoint. At that endpoint
the price has reached the end of the row or higher, so monotonicity
settles larger $d$ once the residual cases are included. Dots
separate rows with trailing zeros omitted.

| $M$ | Price | Last $d$ | Residual triangles |
|---:|:---:|:---:|:---|
| 22 | $P$ | $5/4$ | 3331.331.31.1, 3322.322.22.1, 222111.22111.2111.1, 222111.22111.211.11, 222111.22111.1111.11, 222111.21111.1111.111, 211111.11111.1111.111.11.1 |
| 23 | $X$ | $5/4$ | 222111.22111.2111.11, 222111.22111.1111.111 |
| 25 | $Y$ | $8/7$ | 22221.2221.221.21.1 |
| 26 | 8 | 1 | none |
| 29 | $W$ | $11/8$ | 222211.22211.2211.211.1, 222211.22211.2211.111.11 |
| 31 | $Z$ | $33/32$ | 322221.22221.1111.111.11.1 |
| 32 | 9 | 1 | none |

For verification, fractions $r,t$ allocated from the endpoints of a
demand $j$ yield $2\sqrt{rt a_j}$ by AM–GM. The fractions at any
vertex sum to at most one. The square of the sum of these bounds
is concave in $d$ by the geometric mean inequality for cross terms.
Every squared price in the table is convex. Thus a single allocation
proving the endpoint inequalities, strictly at the right when
$`d_{\rm end}>1`$, proves strictness throughout $`1<d\le d_{\rm end}`$.
The program clips the proposed fractions to an integer budget
$10^8$ per vertex, rounds each square root down, and compares
using exact rational arithmetic.

For a tie at the left endpoint of squared price $L$, the alternative
test uses positive integer multiplicities $v_i$ with sum $K$. A perfect
matching of two copies of this multiset uses only edges of demand
$j$ with $`L v_i v_{i'}=K^2 j`$. Allocating $1/(2v_i)$ per incidence
gives
```math
T\ge\frac{\sqrt L}{K}\sum_{\rm matched}\sqrt{a_j/j}.
```
The program checks both multiplicities and every edge, so its left
bound is exact. The right check rounds down as above. Floating-point
suggestions cannot exclude any triangle without an integer certificate.

## Hand checks for the residual triangles

At 22 the first two triangles have $r=4,3$ leaders with mutual
demand three. Their mean $u$ is at least $q$ by pairwise AM–GM.
The total is at least $4u+1/u$ or $3u+2a/u$ respectively. Both
are increasing for $u\ge q$ and give the two stated equality cases.

For 23, 25, 29, let $(r,\ell)$ be $(4,3),(5,1),(5,2)$ respectively.
The first $r$ entries have all mutual demands two and meet $\ell$
lower entries with demand one, subject to at most one missing unit.
If a mutual demand drops to one, average the edge sums over a
cycle through all leaders avoiding that edge. Their mean $u$ is
still at least $s$, with equality only for equal leaders. With
all cross demands present, $T\ge ru+\ell/u\ge rs+\ell/s$.
If a cross demand is lost, let $u$ be the mean of just the first
$r-1$ entries. Then
```math
T\ge(r-1)u+(a+\ell)/u\ge rs+\ell/s
```
since $u\ge s$ and $`(r-2)a>\ell`$. This last argument also covers
the third triangle at 22, where the last leader loses two contacts.
The equality lists for 23 and 29 earn 24 and 30, proving both skipped
scores without further enumeration.

For the last four triangles at 22 it suffices to prove $T\ge X$
for $s\le3/2$. Number entries in descending order.

* In the fourth let $u,v$ be the means of entries 1–2 and 3–4.
  Both are at least $s$. Thus $T\ge2u+1/u+2v+2/v\ge X$.
* In the fifth take $u$ as before and let $v,w$ be entries 3 and 4.
  Both are at least $a/u$. The tangent bound
  $y+j/y\ge(1-j/a)y+2j/s$ for $j=1,2$ gives
  $T\ge2u+v+1/v+w+2/w\ge2u+(2a-3)/u+6/s\ge X$.
* In the sixth, the first three entries sum to at least $3s$.
  If the fourth $w\le s$, use $w+3/w\ge s+3/s$. Otherwise use
  $`T\ge4w+3/w>X`$.
* In the last, the leading pair and the remaining five-clique
  force $T\ge2s+5\ge X$, strictly if $`s<3/2`$.

In every active equality case for $X$ the first four entries equal
$s$ and the last three equal $1/s$. The same pairwise equality
conditions give the listed minimizers at $Y,W$.

At 31 let $y$ be the least of entries 3 through 6. Each of the two
leaders costs at least $a/y$ and the last entry costs at least $1/y$.
Hence
```math
T\ge4y+(2a+1)/y\ge4\sqrt{2a+1}.
```
Equality forces exactly the displayed list. Any discarded positive
entry would make the cost larger.

## Why two distinct positive values cannot reach 31

Since 32 is impossible below nine, a vector scoring at least 31
has exactly 31 points. Its complete triangle of positive edge
scores survives the additional test against the fixed price nine
at $d=1$. That test leaves seven possibilities. The following four
also survive at $c=1/65$, and each occurs there. Put $A=a_5$ and
$u=\sqrt{ab/A}$.

| Triangle | A realizing list at $c=1/65$ |
|:---|:---|
| 5532.532.32.1 | $`((\sqrt A)^{[3]},b/\sqrt A,a/\sqrt A)`$ |
| 53333.2222.111.11.1 | $`(b/u,a/u,u^{[4]})`$ |
| 33321.3321.321.21.1 | $`(q^{[4]},a/q,q/a)`$ |
| 322221.22221.1111.111.11.1 | $`((a/h)^{[2]},h^{[4]},1/h)`$ |

The first three sums have squares $(3A+a+b)^2/A$,
$(4u^2+a+b)^2/u^2$, $(4b+a+b/a)^2/b$, respectively, all strictly
between $161/2$ and 81 by substitution. The fourth reaches $161/2$
after squaring.

The other three possibilities at the unshifted test are
6433.433.22.1, 63322.3322.111.11 and 44332.2221.221.11.1.
These and the first two in the table require at least four distinct
positive edge scores. Two positive coordinate values can give only
three. For either remaining triangle all three scores 1, 2, 3 would
have to come from small–small, mixed and large–large pairs in that
order. The edges of score three identify all large entries, yet their
edges to the other entries have both scores one and two. This rules
out two positive coordinate values for every shift. The $W$ list
attains 30 throughout the claimed range.
