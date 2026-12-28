# I B. All one-point tails below one unit of error

Use [Part I](01-stable.md), allowing $\delta=0$. A graph
records the labels $b_i$ and the positive gains $g_{ij}$. Its actual
pair scores are $`b_i b_j+g_{ij}`$. Erase vertices of labels 0 and 1
with no incident gain. This convention retains all relevant data
up to isolated vertices and unit anchors.

**Theorem.** For $`E<1`$, the tails with $K=1$ have exactly fourteen
fixed graph types and five families indexed by $r\ge1$. Every type
has the price given below. With error budget $`u<1`$ it occurs exactly
when the price is at most $u$, except for the two open rows where
the comparison is strict. At every attained minimum the entries
are unique up to permutation and erased vertices of zero error.

In particular the classification includes graphs that cannot win
on the one-point plateau because their first appearance is at or
above the second jump. For the plateau alone compare [the existing component classification](../inverse/tailopt/stable-components.md). We use the core classification in Part I to prove the full list by hand.

## 1. Catalogue

Write
```math
(a,b,d,p,q,g)=(a_2,a_3,a_4,a_5,a_6,a_7),\qquad
U=2\sqrt a+b/\sqrt a-4,\quad V=4\sqrt p-8,\quad
W=2\sqrt q+2p/\sqrt q-8.
```
The first seven fixed types are the gain-one cores of Part I,
Section 4, in order. The following key specifies the edge gains.
Each unqualified pair gains one. Within classes use increasing
order. Set $h=\sqrt{bg/p}$.

| Core | Labels | Exceptions | Price |
|---|---|---|---|
| A | 11 | | $2\sqrt a-2$ |
| B | 112 | zero on 11 | $2\sqrt{2b}-4$ |
| C | 222 | two on the largest pair | $2\sqrt q+p/\sqrt q-6$ |
| D | 2222 | zero on the smallest pair | $V$ open |
| E | 022 | | $2\sqrt p+1/\sqrt p-4$ |
| F | 122 | | $2\sqrt p+b/\sqrt p-5$ |
| G | 1223 | zero on 22, two on 13 | $2h+2p/h-8$ |
| H | 112 | | $U$ |
| I | 2222 | | $V$ |
| J | 2222 | zero on the smallest pair, two on the largest | $W$ |

The last three are the gain-two cores, used only as bases for
extensions. For each of the next seven fixed types, append one
vertex of the indicated label, with gain one at each indicated
neighbor and zero elsewhere. Put
```math
s=\sqrt{bd/g},\qquad t=\sqrt{bg/d},\qquad v=\sqrt{dg/b}.
```

| Base | Label | Neighbors | Price | Minimizer |
|---|---:|---|---|---|
| B | 3 | all | $2s+t+v-7$ | $s,s,t,v$ |
| F | 3 | all | $V$ | $b/\sqrt p,\sqrt p,\sqrt p,g/\sqrt p$ |
| H | 2 | none | $U+\delta$ | H minimum plus $a$ |
| H | 3 | both ones | $U+2\delta$ | H minimum plus $b$ |
| I | 2 | none | $V+\delta$ | I minimum plus $a$ |
| J | 2 | none | $W+\delta$ | J minimum plus $a$ |
| J | 3 | largest pair | $W+2\delta$ | J minimum plus $b$ |

In each family append $r\ge1$ twos gaining just one each, all
against the same indicated vertex, with no gains between them.
At an attained minimum every added two equals $a$. The price is
$F_0+r\delta$, except for C at $r=1$, where the price is **$W$,
open**.

| Base | Common neighbor | $F_0$ | Minimizing base |
|---|---|---|---|
| A | larger one | $b/a+a^2/b-2$ | $a^2/b,b/a$ |
| B | two | $p/a+2ab/p-4$ | $ab/p,ab/p,p/a$ |
| C | largest two | $p/a+qa/p+p^2/(qa)-6$ | $p^2/(qa),qa/p,p/a$ |
| E | zero | $2\sqrt p+1/a-4$ | $1/a,\sqrt p,\sqrt p$ |
| F | one | $2\sqrt p+b/a-5$ | $b/a,\sqrt p,\sqrt p$ |

There is no duplication between family C at $r=2$ and type J with an additional two. Both have five twos, but only the latter has a vertex of gain degree zero.

Thus for $`\delta>0`$ changes in each family occur at an explicit
arithmetic progression in $u$, with the separate first price for C.
At $\delta=0$ arbitrary multiplicities in a row have the same
price, again with the C exception.

For fixed $u$ each individual graph changes feasibility at most
once as $c$ increases. Its critical shift is
$c=\delta/(1+\delta)$ with $\delta$ the nonnegative solution
of the price equation $E_{\min}(\delta)=u$, if one exists.
The open rows use the infimum in that equation. In fact all
prices increase strictly to infinity. To check this, the logarithmic
derivatives $`h_i=(i-1)/a_i`$ increase concavely in $i$, with
$`0<h_2\le h_i<2h_2`$ for $i\ge2$. Thus all product quotients
in the prices increase, including $p^2/(qa)$ by
$`2h_5>h_6+h_2`$. For the two expressions involving inverse powers
alone use the increase of $2\sqrt p+1/\sqrt p$ and $r\delta+1/a$.

## 2. Why all extensions are independent

Apply the deletions of Part I, Section 3, and reverse their order.
Every restoration has nonpositive marginal. From a gain-one base
all marginals are zero. From a gain-two base exactly one is $-1$
and the others are zero.

Let $e$ be the base error, $A_0$ its label sum and $w=1-e$.
The ten core prices at zero shift give
```math
w\lt .19,\qquad A_0 w\lt 1 .
```
Before the first restored label $j\ge4$, all other restored
labels are at most three. Write $x$ for the new error.
Its total gain against the base and previously restored entries
is bounded by
```math
(j+x)\left(e+\frac{w-x}{1-3x}\right)+A_0x
\le(j+x)(1-(1-3w)x)+A_0x\lt j+1 .
```
Indeed, a positive gain $h$ against an earlier restoration of
error $y$ requires $(j+x)y\ge h-3x\ge h(1-3x)$.
The displayed bound is too small for $C(j)-1$. Thus every
restored label is at most three. Two restorations cannot gain
together since $`3w+w^2/4<1`$. Consequently all restored lows
are inert. From a gain-one base each restored two must gain one
and each three must gain three, exclusively against the base.
From a gain-two base no neutral high is possible by Part I,
Theorem 2, applied to the base and that high alone. Hence there
is only one restored high, a two gaining zero or a three gaining two.

Conversely arbitrary low decorations subject to $`E<1`$ are inert.
They cannot gain against other decorations or restored vertices.
Nor can they gain against a gain-two base. If they raised a
gain-one base to two, the resulting high labels and incidences
would have to be those of H, I or J by Part I. None of A–G
becomes such a graph by adding lows.

## 3. Exhausting the possible neighbors

We use ordinary product lower bounds to exclude patterns.
A two and a one gaining together have combined error at least
$1/2$. Two gaining twos have combined error at least $2\sqrt5-4$.

**A and B.** The A family and the exclusion of a three there are
proved in Part I, Section 5. In B an added two cannot gain with a
one, since this would give disjoint one-two gains. Write $X$ for
the base two. For an added three $Y=3+x$ each base one is below
$5-x-X-3/X\le1.5-x$, and $`X<3-x`$. Hence a one gives at most one
gain and $X$ at most two. If $X$ gave two, the total of the four
entries would be at least
```math
Y+12/Y+3Y/8\ge 8+1/8,
```
using $X\ge8/Y$, the other two entries at least $4/Y$ and $3/X$,
and monotonicity of $X+3/X$. Thus all three gains are single.
Two added threes, the smaller $Y$, would force total
$2Y+15/Y\ge11$. A three and a two would force at least
$`Y+8/Y+2\sqrt5>10`$. Both are impossible.

**C.** For the base $X\le Y\le Z$, one has $`Z<7-2\sqrt5`$ and
$`w<.06`$. An added three $T$ could gain at most one per neighbor,
so the four entries would total at least
$`T+7/T+2\sqrt6>10`$, impossible. Added twos gain only with $Z$.

**D, I and J.** Write the largest two entries as $Y\le Z$.
Each smaller entry is at least $5/Y$. Thus
$`\sqrt5\le Y<5/2`$ by $`2Y+10/Y<9`$, and $`Z<9-Y-10/Y<5/2`$.
An added two gaining one would force total at least
```math
Y+10/Y+Z+5/Z\ge 2Y+15/Y\ge11.
```
An added three $`T<3.06`$ gains at most one per neighbor.
In D it must gain with the largest three. In I it must gain with
the largest two. In both cases two of these neighbors leave
a disjoint gaining pair, forcing total
$`T+14/T+2\sqrt5>12`$. Only J allows a three, with both gains
against the largest pair.

**E and F.** Write the base low as $L$ of label $j=0,1$, and
the twos as $X\le Y$. Put $B_0=1+2j$. An added two $T$ must be
smaller than $X$, or it would gain at least twice. If gaining
against $Y$, the total exceeds
```math
2T+(5+B_0)/T\ge7+j ,
```
since $`X+B_0/X>T+B_0/T`$. Thus it gains only against $L$.

For an added three $T=3+x$, we have
$`Y<5+j-x-X-B_0/X\le2.5-x`$ and
$`L<5+j-x-2\sqrt5`$. Therefore each neighbor gives at most one.
In E, with $`T<3.09`$, the total would be at least
$`T+14/T+T/7>8`$ by $X\ge7/T$ and $L\ge1/X$.
In F two added threes, the smaller $T$, would force total at
least $2T+18/T\ge12$. A three and a two would force at least
$`T+14/T+3.5>11`$ since $`T<3.19`$.

**G.** Write its entries as $L,X,Y,Z$ in label order.
An added two $T$ is smaller than $X$, as otherwise it gains
twice. It cannot gain with $Y$ because $`XY<p`$. If gaining with
$L$, then $T+L\ge3.5$ and
$X+Y+Z\ge Z+2\max(2,7/Z)\ge7.5$. If gaining with $Z$, the
total exceeds $3T+10/T\ge11$ by $`Y\ge X>T`$, $L\ge3/X$.
Both are impossible. For an added three $T=3+x$,
```math
Y\lt 9-x-X-2p/X\le9-x-3\sqrt p,
```
since $`X<\sqrt p`$. Thus $`TY<7`$. Also $`L<1.5-x`$ and
$`Z<9-x-2X-3/X\le3.5-x`$, giving at most one gain each.

**H.** The two has error below $1/5$ and each one has error
below $1/2$ by Part I. Thus an added three below $3.06$ can only
meet the two ones, gaining one each.

## 4. Prices and sharpness

All the following lower bounds impose only the required product
thresholds and class lower bounds. When the displayed witnesses
meet these bounds at price below one, their labels are automatic,
since no individual error can reach one. An accidental extra gain
is ruled out by Part I, Theorem 2, whenever the list has a three,
more than four highs, or at least two highs and a gaining low.
These tests cover all new attained rows except the A family,
already settled in Part I.

**New fixed types.** For the B extension let $l$ be the smaller
one and $X,Y$ the two and three. We have $lX\ge b$, $lY\ge d$,
$XY\ge g$. Thus the ratios $l/s,X/t,Y/v$ have pairwise products
at least one. The weights $2s,t,v$ satisfy strict triangle
inequalities since, divided by $t$, they are $2d/g,1,d/b$.
Apply the pairwise arithmetic-geometric mean inequality with
positive edge weights whose incident sums are these three weights.
This gives $2l+X+Y\ge2s+t+v$, uniquely at the listed values.
The price below one forces $`\delta<1/16`$ by
$t+2s\ge2\sqrt{2b}$ and $v\ge3$. There $gd\ge b^3$ and
$bg\ge a^2d$, giving the classes.

For the F extension the sum $X$ of the twos is at least
$2\sqrt p$. The other two entries have sum at least
$2(b+g)/X=4p/X$, giving the displayed price $V$. At its minimum
the outstanding demand between the one and three holds because
$`bg>pd`$; also $g/\sqrt p\ge b$ when $`V<1`$.
For H, I and J the base cost plus the class minimum is necessary
and sufficient. The only new positive demands use
$b\sqrt a\ge d$ and $b\sqrt q\ge g$, both valid for
$`\delta<1/30`$, as follows already from base feasibility.

**B, E and F families.** In B the base two $X$ gives the lower
bound on total mass
```math
X+2b/X+r\max(a,p/X).
```
It decreases up to $p/a$ and increases thereafter because
$`2b<(p/a)^2<2b+p`$ for $`\delta<1/16`$. Both feasibility and the
price below one imply this range by the B bound. In E and F,
if $T$ is the smallest added two, the total mass is at least
```math
2\sqrt p+rT+a_{2j+1}/T,\qquad j=0,1
```
respectively. The last expression increases with $T\ge a$.
At the listed minima $\sqrt p\ge a$ as needed, since the price
below one implies $`\delta<1`$.

**C family.** Use $X\le Y\le Z$ as before. Then
$XY\ge p$, $YZ\ge q$, $Z\ge\sqrt q$, and the total is at least
```math
Z+T+p/T+r\max(a,p/Z),\qquad T=\max(\sqrt p,q/Z).
```
Indeed $Y\ge T$ and $Y+p/Y$ increases there.
Base feasibility implies $`\delta<1/40`$ by Part I.
In this range $`\sqrt q<p/a<q/\sqrt p`$, equivalently
$`q a^2<p^2`$ and $`p^3<q^2 a^2`$.
The bound increases strictly above $p/a$. On
$`[\sqrt q,p/a]`$ it is
```math
(1+p/q)Z+(q+rp)/Z .
```
For $r=1$ this increases from $\sqrt q$. Equality at the lower
endpoint would force $Z=Y$ and give the leaf a second gain.
Instead take $Z$ slightly larger than $\sqrt q$, $Y=q/Z$,
$X=p/Y$ and the leaf $p/Z$. This realizes exactly the required
gains and approaches the asserted price $W$.

For $r\ge2$ the last display decreases throughout, since
$`(q+2p)a^2/p^2>2`$. Equality in the total bound is therefore
exactly the stated construction. Its price below one also implies
$`\delta<1/40`$, because the first three terms
$p/a,qa/p,p^2/(qa)$ all increase, and substitution at $1/40$
already gives price above one. The two inequalities on $p/a$
verify the required label lower bounds and ordering.
This completes the catalogue.

## 5. The one-point plateau

The catalogue gives a direct proof of the gain-one rows in the
stable component count. If $`u<\min(U,V)`$, the only possibilities
are A, B, C, E, F alone or an A or B family. Indeed D and G cost
at least $V$ by Part I. The C family costs at least $`W>V`$ by the
$r=1$ bound. The E and F families cost at least
```math
2\sqrt p-4+1/a+\delta\gt U
```
by comparison at zero and differentiation on $0\le\delta\le1/4$,
the only relevant range. The B extension by a three costs more
than $U$ as well. At zero $`2s+t+v-7>.96>U`$.
For $\delta\le1/16$ each logarithmic derivative of $s,t,v$
exceeds $.24$, so the price derivative exceeds $1.9$, while
$`U'<1.6`$. Every remaining exclusion is immediate from the tables.

For a fixed label and gain graph, extra labels 0 and 1 can be
realized at zero cost by zeros and ones. If one insists on positive,
nonunit entries at those positions, the same cost becomes an
infimum by taking their errors arbitrarily small. To use a graph
in a prescribed row one must still have $\sum b_i\le k$ before
appending the unit anchors.
