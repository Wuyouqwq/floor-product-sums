# Family counts from the first twelve rows and the stable range

Use the [two-multiplicity convention](two-multiplicities.md). A family
has a fixed finite multiset and two positive entries with independently
variable nonnegative integer multiplicities. For a set of normalized
budgets $\mathcal D$, write $R_2(c;\mathcal D)$ for the minimum number
of families supplying a maximizer at every budget in $\mathcal D$.
Write $A_{30}(c;\mathcal D)$ for the minimum number of additions if
the thirty families in Section 1 of that proof are already available.
Families may depend on $c$. Omit the domain for all budgets.

Let $k=\lfloor T\rfloor$ at normalized budget $T$, and define
```math
\begin{aligned}
\mathcal I&=\{T\ge0:k\le11\},\\
\mathcal D&=\mathcal I\cup\{T:ck\ge6-2\sqrt2\}.
\end{aligned}
```
For $c\le1/65$ one may also include every $T$ with $ck\ge3.07$ in
$\mathcal D$ without changing either count.

## Result

Let $a_i=(i-c)/(1-c)$, $`Q_i=\sqrt{a_i}`$, $a=a_2$, $b=a_3=2a-1$,
$g=a_4$, $f=a_6$, $s=Q_2$, $q=Q_3$ and $p=Q_5$.
Use $`[P]`$ for the indicator of $P$. The two counts for $k\le8$
from the [small-family theorem](small-families.md) are
```math
\begin{aligned}
A(c)&=[c\lt (7-2\sqrt{10})/9]+[c\lt 1/3]+[c\lt 1/13]+[c\lt 1/33],\\
R_8&=3+[c\lt (2\sqrt2-1)/(2\sqrt2+1)]+A(c),\\
D_8&=1+[c\gt 2-\sqrt3]+A(c).
\end{aligned}
```

Use $U,J_9,V,H$ from [rows 9–11](../plusone/ninth-row.md).
Let $`c_U,c_V,c_H`$ be the respective roots of
```math
U=J_9,\qquad V=4q+5/q,\qquad H=12 .
```
They are approximately $0.0685781,0.0088039,0.0502840$.
The first two are the switches in that proof. The third is unique
since $H$ increases and crosses 12 between $c=0.050$ and $0.051$.
For the [stable thresholds](../stable-formula.md), let
$`c_A,c_B`$ be the switches of the first and second jumps respectively,
and $c_2=(33-5\sqrt{41})/32$ the cutoff for the second jump.
In particular $`0.001<c_B<c_V<c_A<c_2<c_H<c_U<0.07`$.

**Theorem.** At every $`0<c<1`$,
```math
\begin{aligned}
R_2(c;\mathcal I)&=R_8+[c\lt c_U]+[c\lt c_V]+[c\lt c_H],\\
R_2(c;\mathcal D)&=R_2(c;\mathcal I)+[c\lt c_A]+[c_B\lt c\lt c_2],\\
A_{30}(c;\mathcal I)&=D_8+[c_U\lt c\lt 1/5],\\
A_{30}(c;\mathcal D)&=D_8+[c_B\lt c\lt 1/5].
\end{aligned}
```
For $`1/16\le c<1`$ the counts on $\mathcal D$ also hold on all budgets,
by the [moderate-shift theorem](../nearcritical/moderate-shifts.md)
and [the comparison at 93](../nearcritical/nine.md). Down to $1/20$
the count of additions stays valid. The total count gains one
family when $`c_H\le c<c_{93}`$, forced by 93 after 58 stops requiring it.

For $`0<c\le1/1000`$ enlarge $\mathcal D$ by the two budgets where the
score first reaches at least 213 and 381. On this enlarged domain the
counts are exactly **14** from scratch and **6** additions to the thirty.

In particular the following are all-budget lower bounds, obtained
without a further search over demand graphs.

| Shift $c$ | $R_2(c)$ at least |
|:---|---:|
| $`0<c\le1/1000`$ | 14 |
| $`1/1000<c\le c_B`$ | 12 |
| $`c_B<c<c_V`$ | 13 |
| $`c_V\le c<c_A`$ | 12 |
| $`c_A\le c<1/33`$ | 11 |
| $`1/33\le c<c_2`$ | 10 |
| $`c_2\le c<c_H`$ | 9 |
| $`c_H\le c<c_U`$ | 8 |

The [explicit 36-family bound](effective-lower.md) is stronger for
$`0<c\le10^{-140}`$. The table makes no assertion about monotonicity
of the all-budget count.

## 1. Three additional tests

Two lists in the same family can differ in multiplicity at at most
two distinct values. In particular, three values in the symmetric
difference of their supports suffice to separate them. This test also
works when their supports intersect.

Start with the forced lists from Section 2 of the small-family theorem.
Use two ones for target 1. For $`c<1/8`$ the other tests are the
reciprocal pairs with larger entry $\sqrt2,s,q$ and the active
asymmetric lists. Each asymmetric list has three values, including
a reciprocal pair. By the preceding theorem for rows 9–11,
three further lists are uniquely forced at their own budgets
precisely in the following open ranges.

| Target | List | Range |
|---:|:---|:---|
| 37 | $`(Q_4^{[3]},(b/Q_4)^{[2]},Q_4/b)`$ | $`c<c_U`$ |
| 38 | $`(Q_6^{[2]},g/Q_6,(b/Q_6)^{[2]},a/Q_6)`$ | $`c<c_V`$ |
| 58 | $`(q^{[5]},(a/q)^{[2]},q/a)`$ | $`c<c_H`$ |

We call them the $U,V,H$ lists. The first two prices are still strictly
below 10 at the respective switches. At $c_U$ and $c_V$ the alternative
lists using $J_9$ and $4q+5/q$ suffice. At $c_H$ the budget has reached 12.
All other prices in rows 9–11 can use the reciprocal families for $s,q$
or the family with free values $1,s$ and empty fixed part. The last
family also supplies pure ones. Thus the table gives an upper bound
of one additional family per active test.

For separation we can assume $`c<0.07`$, so $`2<a<2.1`$. Work with
squared entries. All the earlier asymmetric lists have their middle
squares below $a$, low squares above $1/a$, and high squares strictly
between $a$ and $g$, distinct from $b$ by the small-family theorem.

* The $U$ list has squares $g,b^2/g,g/b^2$ with $`a<b^2/g<b`$.
  Only its middle square could occur in an earlier asymmetric list.
  It is disjoint from the three earlier reciprocal pairs.
* The $H$ list has squares $b,a^2/b,b/a^2$. Its middle square satisfies
  $`\displaystyle \frac{2a+1}{4}<\frac{a+2}{3}<\frac{a^2}{b} <\frac{a+1}{2}<2<\frac{a+2}{2}.`$
  This separates its reciprocal pair from every asymmetric list.
  It shares only $q$ with the earlier $q$ pair and is disjoint from
  the other two pairs and from $U$.
* The four values of $V$ are distinct. Its smallest two have product
  $`ab/f>1`$. Thus it contains no reciprocal pair. It can share at most
  one value with a reciprocal pair and at most two with any of the
  three-value lists above. Both bounds leave at least three values
  in the symmetric difference.

All three tests are separate from pure ones. This proves the lower
bound on $\mathcal I$ for $`c<1/8`$. For $c\ge1/8$ the all-budget
cover in the moderate-shift theorem already has size $R_8$.

## 2. What the stable range costs

Use the [stable equality cases](../tailopt/exact-targets.md).
In a sufficiently large row the relevant tails, padded with ones, are
```math
P=(s,s),\qquad T'=(p,p,b/p),\qquad
L=(s,s,b/s),\qquad F=(p,p,p,p).
```
Below $c_A$ the first jump forces $T'$. At and above $c_A$ use $P$
whenever the jump exists. For the second jump use $F$ up to and
including $c_B$. The second jump forces $L$ on $`c_B<c<c_2`$ and
disappears at $c_2$.

If $c\le c_B$, give the pure-ones family free values $1,p$ so it
supplies $F$. This is possible because $J_9$ is unnecessary there.
Otherwise give it free values $1,s$. For each required $T'$ or $L$
add one family fixing the tail and allowing arbitrary ones.
This covers the stable part of $\mathcal D$. For $c\le1/65$ the
[additional strip](../last-strip.md) needs only the same stable choices
and the existing reciprocal family for $s$.

For the lower bound, take each forced tail $T'$ or $L$ at its own
jump in a row large enough to require more than two ones.
Both tail values exceed one. One of their squares, $p^2$ or $b^2/a$,
exceeds $g$ since
```math
a\lt g\lt b^2/a\lt p^2\lt f.
```
The two full lists differ at four nonunit values when both tests apply,
since $`1<b^2/p^2<a`$. Each differs from the two-ones test at three
values, including the count of ones. Each shares at most one value
with any of the earlier reciprocal pairs or three-value lists, which
contain no ones and have largest square at most $g$. The four-value
$V$ list contains no ones either, so even two shared values leave
three distinct differences. These comparisons force one additional
family for each indicated tail.

## 3. Additions to the fixed thirty

All three new tests are already covered. The $U$ and $H$ lists
use the families with free values $`Q_d,a_{d-1}/Q_d`$ and one fixed
reciprocal for $d=4,3$ respectively. The $V$ list uses the row 6
family with fixed digits 233 and free digit 4.

The new obligation on $\mathcal I$ is therefore $J_9$ strictly
between $c_U$ and $1/5$. It needs seven ones and two $s$.
For $`0<c<1/5`$ the only original families with 1 free have free
values $1,p$ and at most one fixed entry. Indeed a free digit
$`a_i/Q_d=1`$ would require $d=i^2+(i-1)^2c/(1-c)$, impossible for
$`1\le i<d\le7`$. Every fixed part has fewer than seven entries.
Hence the thirty cannot supply $J_9$. The required additions for
$k\le8$ in this range serve the binary test at 2 and the active
asymmetric tests. Their lists are disjoint from $`\{1,s\}`$.
An extra family with free values $1,s$ suffices and is necessary.

On $\mathcal D$ the thirty already supply the stable tails $T',F$.
A single further family with fixed part $(s,s)$ and free values
$1,b/s$ supplies $P,L$ and $J_9$ together. For $`c_B<c<c_2`$
the $L$ test forces such an addition. For $`c_2\le c<1/5`$ the
$P$ test does so. In either case take a row with at least seven
padding ones. The original thirty fail for the same reason as for
$J_9$. The binary and asymmetric tests contain neither $s$ nor
$b/s$, the latter having square above $g$. Their families cannot
share this new obligation. At $c_B$ choose $F$ for the second
jump, so no addition is needed there. For $c\ge1/5$ the original
small-family result applies on all budgets.

## 4. Two more forced budgets

For $`0<c\le1/1000`$ the above formulas give 12 families and five
additions on $\mathcal D$. By the [continuation theorem](../tailopt/small-shift-continuation.md),
the two new budgets force the following lists uniquely, each scoring
exactly the indicated target.
```math
\begin{aligned}
213&:\ (x^{[7]},y^{[4]},z),&
 x^2&=ba_5/a_7,\quad y^2=ba_7/a_5,\quad z^2=a_5a_7/b,\\
381&:\ (s^{[15]},p^{[3]},a/p).
\end{aligned}
```

For 213 one has
$`1<x^2<y^2<p^2<8<z^2`$ and $`y^2>g`$ by substitution, using
$`2<a<2.002`$. Thus the list shares at most one value with any earlier
pair or three-value test of maximum square at most $g$.
It cannot share $p$ with the stable $T'$ test or the 381 test.
All its entries exceed one, while both $T'$ with padding and the
381 list have a value at most one. Hence it shares at most one
value with either test.

For 381 neither $s$ nor $p$ occurs in any of the earlier three-value
tests with maximum square at most $g$. No earlier reciprocal pair
can be contained in the list since its smallest two distinct values
have product $`as/p>1`$. It shares only $p$ with the stable $T'$ test.
The $V$ list shares at most two values with either new list since
its leading square is $f$ and its remaining squares are below $b$,
whereas $`g<y^2<p^2<f<8<z^2`$. Both new lists are separate from
pure ones. Thus both force new families in a cover from scratch.

The fixed thirty supply 381 with free values $s,p$ and fixed entry
$a/p$. Every coordinate available in the thirty has square below 8
here, including $ab$ and all digit squares. Hence 213 needs an
addition, and the preceding separation argument prevents any of the
five earlier additions from supplying it. One fixed list suffices.
This proves both counts on the enlarged domain.
