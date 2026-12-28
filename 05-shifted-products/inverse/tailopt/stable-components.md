# The exact stable number of components at every positive shift

The leading terms in [Three cores, Section 5](three-cores.md) have an
explicit bounded remainder. This supplement classifies every optimal
score matrix, gives the least cost of each and describes all its
realizations. It uses a short integer interval calculation for the two
lower plateaus. The asymptotic theorem in the companion paper has an
independent proof by inequalities.

The [zero-point](../../forward/01-zero.md) and
[one-point](../../forward/01-one.md) classifications also give inequality
proofs for those tails. The latter includes one-point patterns already
overtaken by a two-point list. The tables here count **maximizing** graphs
only. For the first row at which every maximizing graph admits a stable
realization, see the [graph onset theorem](../../forward/03-graph-onset.md).

## 1. Formula and all realizations

Use normalized coordinates and write
```math
0\lt c\lt 1,\quad \delta=\frac c{1-c},\quad
a_j=j+(j-1)\delta\quad(j\ge1),\quad
(a,b,p,q)=(a_2,a_3,a_5,a_6).
```
The score of a pair is $f(v)=\lfloor(1-c)v+c\rfloor$ at product $v$.
For $C(k)=k(k-1)/2$ and budget $`k+u,\ 0\le u<1`$, let $P$ be
the maximum score minus $C(k)$. Let $N$ count the connected components
of all maximizers sorted in decreasing order and padded by zeros, in the
supremum metric. Use the sum constraint $\sum y_i\le k+u$.

**Theorem.** Suppose $k\ge10$ and $ck\ge4$. In this whole range,
define
```math
\begin{aligned}
B_1&=\min(2\sqrt a-2,\ 2\sqrt p+b/\sqrt p-5),\\
U&=2\sqrt a+b/\sqrt a-4,\qquad V=4\sqrt p-8,\qquad
W=2(p+q)/\sqrt q-8,\qquad B_2=\min(U,V).
\end{aligned}
```
Then $`P=\mathbf1_{u\ge B_1}+\mathbf1_{u\ge B_2}`$.
For that value of $P$ use the corresponding rows in both tables.
In the first table count one component for each cost at most $u$.
Here $x^r$ inside a list means $r$ copies of $x$.

| $P$ | Least-cost tail | Cost $E$ |
|---|---|---|
| 0 | empty | $0$ |
| 0 | $(\sqrt p)^3$ | $3\sqrt p-6$ |
| 1 | $(\sqrt a)^2$ | $2\sqrt a-2$ |
| 1 | $b/\sqrt p,(\sqrt p)^2$ | $2\sqrt p+b/\sqrt p-5$ |
| 1 | $(\sqrt{b/2})^2,\sqrt{2b}$ | $2\sqrt{2b}-4$ |
| 1 | $1/\sqrt p,(\sqrt p)^2$ | $2\sqrt p+1/\sqrt p-4$ |
| 1 | $p/\sqrt q,(\sqrt q)^2$ | $2\sqrt q+p/\sqrt q-6$ |
| 2 | $(\sqrt a)^2,b/\sqrt a$ | $U$ |
| 2 | $(\sqrt p)^4$ | $V$ |
| 2 | $(p/\sqrt q)^2,(\sqrt q)^2$ | $W$ |

Each row of the second table gives one component per integer $r\ge1$
with $F+r\delta\le u$. Thus its contribution is
$\max(0,\lfloor(u-F)/\delta\rfloor)$.

| $P$ | Least-cost tail | $F$ |
|---|---|---|
| 0 | $1/a,a^r$ | $1/a$ |
| 0 | $b/a,a^r$ | $b/a-1$ |
| 0 | $p/a,ab/p,a^r$ | $p/a+ab/p-3$ |
| 1 | $b/a,a^2/b,a^r$ | $b/a+a^2/b-2$ |
| 1 | $p/a,(ab/p)^2,a^r$ | $p/a+2ab/p-4$ |

The sum of the two counts is **exactly $N=N_c(u)$**, with no dependence
on $k$ in the indicated range. In the second table $a^2/b$ is the
ordinary quotient of the square by $b$.

**Reading a row.** For a listed tail put $A=\sum f(y_i)$, append
$k-A$ ones and sort. This gives the unique minimum-sum vector in
the component. To obtain the entire component, take its positive pair
scores $m_{ij}$ and impose $`y_i y_j\ge a_{m_{ij}}`$ on those pairs.
Allow any additional coordinates and impose just the budget and the
ordering. All these realizations are optimal. Each component is
contractible. The same rows also give the components under the
exact-sum constraint, by the argument at the end of Section 2.

## 2. An effective reduction for ties

The value assertion follows from the [first](../plusone/first-jump.md)
and [second](../sharp/two-points.md) jumps and the
[effective stability bound](../maxgain/explicit-stability.md).
We need the reduction for **every** optimizer graph, even when $P=0$.
Fix such a graph, discard isolated vertices and minimize the sum subject
to its positive edge requirements. As in [Three cores, Sections 4–5](three-cores.md),
the minimum exists, is unique by strict convexity in logarithms and
preserves both the scores and their order. A sorted score matrix describes
one component. There are finitely many matrices at fixed budget, each
defines a relatively closed set of optimizers, and each set contracts by
first shrinking isolated entries and then interpolating in logarithms.

Here are the changes needed in [the effective stability proof, Sections 1–3](../maxgain/explicit-stability.md)
to treat ties with $C(k)$. That proof uses only the tight-edge
multiplier equations for a minimum of the given graph. Use the same
notation locally, taking $t=4/k\le\min(c,2/5)$ and $d=4-2t$.
The bounds (1) there use only $t\le c$. With $n$ exact ones,
$m=k-n$ and $`W_*=m+1`$, if the remaining integer sum is at most
$m-1$, their internal score $B$ must satisfy
$2B\ge m(m-1)+2n$. This removes two units from the right side of
(2) there. Accordingly the required polygon bound is $G-2\ge0$
instead of $G\ge0$, using the same strict increase up to $`W_*`$.

The two axis estimates for $G-2$ are
```math
4+2k-\frac{25}{4t}-\frac1{4(1-t)},\qquad
4+2k-\frac{25}{4t}-\frac{(3+2t)^2}{4}.
```
They are positive since $25/(4t)=25k/16$ and $t\le2/5$.
The endpoint estimate $4+2k-81/4$ is positive as well.
For the other two vertices write $`S_i=R_i-2M_i`$, using the two
quadratics and positive denominators in that proof. Substitution gives
```math
\begin{array}{c|cc}
i&S_i(k+1)&S_i'(k+1)\\ \hline
0&16/t-97/4+(4+t)/d&t(-3+1/d)\\
1&16/t-24-27t-t^2&4t(1-4t).
\end{array}
```
The first is positive and decreasing up to $k+1$. The second is
bounded below on the entire line by its value there minus
$`4t(1-4t)^2/(7-8t)<1`$, leaving a positive bound.
This excludes the alleged loss of integer sum.

Erase all exact ones from the graph minimum. Its remaining tail then has
```math
b_i=f(y_i)=\lfloor y_i\rfloor,\quad e_i=y_i-b_i,\quad
A=\sum b_i=k-n,\qquad E=\sum e_i\le u\lt 1,
```
```math
g_{ij}=f(y_i y_j)-b_i b_j,\quad
K=\sum_{i\lt j}g_{ij}-\sum_i C(b_i)=P .
```
These tail quantities make sense even if initially no ones were erased.
All $g_{ij}$ are nonnegative because
$`a_s a_t\ge a_{st}`$ for positive integers $s,t$.

For the exact-sum assertion, shrink the isolated entries to zero while
transferring their mass to the largest coordinate. This is continuous
in the supremum metric because the total isolated mass is the fixed
budget minus the sum of the finitely many active entries. No positive
requirement decreases. Now interpolate the active entries geometrically
to the graph minimum, scaling radially at each step to use the full sum.
The interpolation alone stays within the budget, so scaling can only
increase products. Optimality keeps every score unchanged. This
contracts each exact-sum matrix set to a single point, and the closed
matrix sets still separate distinct matrices.

## 3. Compressing a possibly unbounded family

For $P=2$, [Three cores, Theorem 1](three-cores.md) already proves the
three rows. Assume $P=0$ or $1$. Let $`d_i=\sum_{j\ne i}g_{ij}`$.
Replacing entry $i$ by $b_i$ ones would improve the score if
$`d_i<C(b_i)`$. Classes zero and one have $d_i\ge1$, since a zero
degree would mean an isolated vertex or an entry reducible to one
in the graph minimum.

Call a class-two vertex of degree one a leaf. Two leaves cannot gain
against each other, since replacing both by four ones would improve
the score. All leaves gain against the same single vertex. Indeed
the larger of any two leaves gains against every third vertex where
the smaller gains. The same monotonicity implies the leaves are an
initial segment of class two in increasing order. Replace all but
one by ones and retain only the compressed tail. This preserves $P$,
and the common neighbor still gains against the retained leaf.
If the common neighbor is itself of class two, its remaining degree
is at least two, since two adjacent leaves are impossible.
All other remaining degrees are unchanged. Consequently a compressed
list has at most one leaf, at the beginning of class two. Expansion
just replicates this vertex with the same scores against all others
and zero gains between copies.

Here are uniform bounds on the integer classes $`w_i=b_i`$ after
compression. The empty list contributes only the all-ones graph.
Otherwise write $M=\max w_i$ and let $n_j$ count class $j$.
There are at least two vertices. In any group of $N$ vertices
each with degree at least its class $j\ge1$, choose the minimum
error $v$, with $j$ now the class of that vertex. Choose $j$
incident gain units from a set $I$ of at most $j$ neighbors.
If $s$ of the neighbors belong to the group, then
```math
j\le(j+v)(E-(N-s)v)+v\sum_{i\in I}b_i
\lt j+v\left(1-j(N-s)+\sum_{i\in I}b_i\right).
```
Apply this to class one, then to classes one and two together apart
from the possible leaf, then to class three. We obtain
```math
n_1\le\max(M,2),\quad n_1+n_2\le1+\max(M,4),\quad
n_3\le\max(M,6).
```
The unrounded product bound gives, whenever $`E<R\le1`$,
```math
2P\lt R^2+\sum_i w_i(1+2R-w_i). \tag{1}
```
At $R=1$, for $M\ge6$ this right side is at most
$`1+2(M+1)+M(3-M)<0`$. Thus $M\le5$, and (1) gives
$`n_4\le3,\ n_5\le1`$. Each class-zero vertex exceeds $1/(M+1)$
since it has a positive edge, so $n_0\le M$.

## 4. A finite cover for real coordinates

Encode the ordered integer parts in a word, and the gains in the order
$12,13,23,14,24,34,\ldots$. The following table lists **upper bounds**
on the gain vectors. Every nonempty compressed record is dominated
coordinatewise by one row for its $P$ and integer word.

| $P$ | Word | Gain bounds |
|---|---|---|
| 0 | 02, 12 | 1 |
| 0 | 122, 222 | 111 |
| 0 | 2223 | 111111 |
| 1 | 11 | 1 |
| 1 | 022, 112, 122 | 111 |
| 1 | 222 | 112 |
| 1 | 0222, 1222 | 110101 |
| 1 | 1122 | 000111 |
| 1 | 1123 | 011111 |
| 1 | 1223 | 110211 or 111111 |
| 1 | 2222 | 011112 or 111111 |

The [verification program](component_patterns.py) uses only integer
arithmetic. Run `python -B component_patterns.py --catalogue`.
It checks the following windows, where the endpoint $\delta_0$
is included and the next left endpoint is excluded. The last window
for each $P$ extends to infinity.

| $P$ | $1000\delta_0$ | $1000R$ | Integer lists checked |
|---|---|---|---|
| 0 | 0 | 864 | 613 |
| 0 | 50 | 933 | 1065 |
| 0 | 150 | 1000 | 1918 |
| 1 | 0 | 958 | 793 |
| 1 | 5 | 982 | 1188 |
| 1 | 20 | 1000 | 1363 |

To verify $`E<R`$, use $`u<2\sqrt a-2`$ on the first plateau and
$`u<U`$ on the second, along with $`u<1`$. Both comparison functions
increase. Substitution at the four finite right endpoints followed
by squaring gives the stated rational upper bounds.

Filter the integer lists by Section 3 and (1).
Set $`D=128,\ h_i=\lfloor D e_i\rfloor`$. Then
$\sum h_i\le\lceil DR\rceil-1$ and we have the initial lower bounds
```math
h_i\ge
\begin{cases}
\lfloor D/(M+1)\rfloor,& w_i=0,\\
\lfloor D(w_i-1)\delta_0\rfloor,&w_i\gt 0 .
\end{cases}
```
Maintain intervals for the $h_i$, propagating their order within
each class. The suffix of the class starting at $i$ costs at least
its length times $h_i$. Subtracting the lower bounds outside this
suffix from the budget thus gives an upper bound on $h_i$.
For upper endpoints $u_i$, put $`t_i=Dw_i+u_i+1`$ and
$d=1000\delta_0$. The gain is bounded above by
```math
\left\lfloor\frac{1000t_it_j+dD^2-1}{(1000+d)D^2}\right\rfloor-w_iw_j .
```
Indeed $`Dy_i<t_i`$, and a positive score at $\delta\ge\delta_0$
meets its threshold at $\delta_0$. The integer subtraction uses the
strict bound on the product. For a pair of classes $x\ge y$, cap
the gain at $x$ if equal and $x-1$ otherwise. For unequal classes
the product increase is below $`x+(y-x+1)e_x-e_x^2\le x`$,
and for equal classes it is below $x+1/4$. When $P=0$, cap the
gain on a class-one pair at zero, since that pair alone with ones
would otherwise beat the optimum.

Reject an interval box if the gain bounds cannot meet the total
$P+\sum C(w_i)$ or the individual degree lower bounds. These are
$`\max(1,w_i,C(w_i))`$ except that the first class-two entry need
only have degree one. Also stop on any box dominated by a row of
the table. Otherwise bisect the widest remaining integer interval.
The program verifies that no uncovered singleton box remains, printing
one line ending in `covered` per window. The finite cover gives necessary
conditions only. The rest of the proof works with the actual demands.

## 5. Eliminating the extra bounds

In the following comparisons all coordinates are in increasing order.
The total number of gains must be exactly $P+\sum C(w_i)$.

* For $P=0$, word 2223 needs all six gains. Let $t$ be the smallest
  class-two entry. The sum is at least
  $t+2\max(t,p/t)+a_7/t$, minimized at $t=\sqrt p$.
  The resulting error $3\sqrt p+a_7/\sqrt p-9$ exceeds
  $2\sqrt p+b/\sqrt p-5$ by $`2\sqrt p-1/\sqrt p-4>0`$.
  This contradicts $`u<B_1`$.
* For $P=1$, word 2222 needs five gains. Under either upper bound
  there are two disjoint gaining edges. Under 011112 at most one
  of the four cross edges can be missing, and under 111111 at most
  one of all six can be missing. The error is at least $V$.
* Both bounds for 1223 require all their indicated units. If $t$
  is the smaller class-two entry, the sum is at least
  $2t+(b+a_7)/t\ge4\sqrt p$, since $b+a_7=2p$.
  The error is again at least $V$.
* Word 1123 requires all five gains. Let $S$ be the sum of the
  class-two and class-three entries. The latter is at least
  $`b>\sqrt{a_7}`$, so $`S\ge b+a_7/b\ge16/3+2\delta=:S_0`$.
  The other two entries have sum at least $2(b+a_4)/S$.
  Hence the total is at least
  $`S_0+(14+10\delta)/S_0>7+U`$. The first inequality uses
  $`S_0^2>14+10\delta`$. The strict comparison holds at zero, and
  the lower bound has derivative greater than two while
  $`dU/d\delta=(9+4\delta)/(2a^{3/2})<2`$.
* For 0222 and 1222 all four indicated gains are necessary.
  The last pair costs at least $2\sqrt p$. The first pair has
  integer parts $j,2$ with $j=0,1$, and costs at least
  $a+a_{2j+1}/a$, since its larger entry is at least $a$
  and $`a^2>a_{2j+1}`$. Thus the error is at least
  $`2\sqrt p-4+\delta+1/a>U`$. This holds at zero and the lower
  bound has derivative $`4/\sqrt p+1-1/a^2>2`$ for
  $`0\le\delta<1/4`$, the only range possible for $P=1$.

All four exclusions on the second plateau contradict $`u<B_2`$.

## 6. From the surviving words to the tables

For $P=0$, words 02 and 12 give a leaf attached to a class-zero
or class-one center. Word 122 requires two gains. The larger class-two
entry gains against the class-one entry by monotonicity. If both do,
they are two leaves, contrary to compression. Thus the other gain
joins the two class-two entries, giving a star with a class-two
center, one class-one neighbor and one leaf. Word 222 requires all
three gains and has no leaf.

For $P=1$, the words 11, 022, 122 and 222 attain all the indicated
gains and have no leaf. Word 112 requires two gains. Either both
class-one entries gain against the class-two entry or the larger
class-one entry gains against both the others. Only the latter has
a leaf. Finally 1122 has exactly the indicated three gains, with a
class-two center adjacent to two class-one neighbors and a leaf.
This accounts for every possible expansion.

### Fixed-size graphs

For 11 and 222 on the respective plateaus, equal entries minimize
the cost by pairwise arithmetic-geometric mean inequalities. For
022 and 122 on the second plateau, the class-two sum $S\ge2\sqrt p$
and the remaining coordinate costs at least $2a_{2j+1}/S$, where
$j=0,1$. The resulting bound increases in $S$. When both mixed
edges gain in 112 the sum is at least $z+2b/z$ with equality at
$z=\sqrt{2b}$. For 222 on the second plateau, the middle coordinate
$y$ gives the sum bound $y+p/y+\max(y,q/y)$, uniquely minimized
at $y=\sqrt q$. These are exactly the first table's fixed rows.

The displayed entries meet the indicated class thresholds whenever
the stated costs are at most $u$. For the 222 row on the first
plateau this follows from $`3\sqrt p<7`$, giving $`\delta<1/9`$.
For the second plateau $`\delta<1/4`$, so $\sqrt p\ge a$,
$`1<b/\sqrt p<a`$ and $`a\le\sqrt{2b}<3`$.
In the 222 row on this plateau, $`2\sqrt q+p/\sqrt q<7`$ forces
$`196\delta^2+231\delta<5`$. Hence $`p^2-a^2q=1-4\delta-10\delta^2-5\delta^3>0`$.
The remaining product demands follow by substitution. No extra
unit can occur at a feasible row, by the optimal value bound.

### The five stars

Let $J$ be the class of the center and $l$ its count of class-one
neighbors. The five rows of the second table correspond to
$(J,l)=(0,0),(1,0),(2,1),(1,1),(2,2)$. With center $z$, the
sum of the tail is at least
```math
z+\frac{l a_{J+1}}z+
   r\max\left(a,\frac{a_{2J+1}}z\right).
```
Any feasible row has $`\delta<1`$, since $r\ge1$ and the class-two
leaves cost at least $\delta$ apiece. Conversely $F+r\delta\le u$
also implies this, since every $F$ in the table is positive.
Put $`z_J=a_{2J+1}/a`$. For the five rows
```math
l a_{J+1}\lt z_J^2\lt l a_{J+1}+a_{2J+1}.
```
For $J=0$ this is immediate. For $J=1$, use $`b<a^2`$ and,
when $l=1$, $`b^2-a^3=1-2\delta^2-\delta^3>0`$ since
$`\delta<1/4`$. For $J=2$, use $`z_J>a,\ a^2>b`$,
$`(p+b)a^2-p^2=7+16\delta+16\delta^2+6\delta^3>0`$ and, when
$l=2$, $`p^2-2ba^2=1-6\delta^2-4\delta^3>0`$.
Thus the convex branches have opposite derivative signs at $z_J$
already for $r=1$. The unique minimum has center $z_J$, neighbors
$`a_{J+1}/z_J`$ and leaves $a$. It has the required classes and
product lower bounds by substitution and $`a_s a_t\ge a_{st}`$.
The cost is exactly $F+r\delta$.

### Distinctness and available anchors

Every feasible listed row has $`2A<k`$. For a fixed row with $`P>0`$
use $`k>20`$ and $A\le8$, and for the first plateau's 222 use
$`\delta<1/9`$. For the stars use $k\ge4+4/\delta$. When $J\le1$,
$`r<1/\delta`$ and $A=2r+J+l\le2r+2$. When $J=2$,
$F\ge1/2$, so $`k>4+8r\ge2A`$. Thus all rows can be padded.
There are more anchors than tail entries, and their block contains
the middle of the active list. Reading scores against an anchor
recovers the classes. The class-one entries with zero gain degree
are precisely the anchors. Erasing them identifies the fixed gain
graph or the star and its leaf count uniquely. Finally, the $k-A$
anchors exceed the minimum tail sum in number, since
$`k-A\ge A+1>A+E`$. By the fixed-anchor argument in
[Three cores, Section 5](three-cores.md), even allowing those anchors
to vary does not reduce the minimum. This proves the theorem.
