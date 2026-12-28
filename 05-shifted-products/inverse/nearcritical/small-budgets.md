# The first seven unit intervals, uniformly in the shift

Let $`0<c<1`$, $d=1/(1-c)$, $a_j=1+(j-1)d$, $a=a_2$, $b=a_3$,
$s=\sqrt a$, $q=\sqrt b$. A pair earns at least $j$ points exactly
when its normalized product reaches $a_j$. Write $C(k)=k(k-1)/2$.

**Theorem.** For a normalized budget $`t<7`$, set $k=\lfloor t\rfloor$.
Add to $C(k)$ one for each threshold in row $k$ at most $t$. Rows
zero and one are empty. This gives the exact maximum $\widehat F_c(t)$.

| $k$ | First point | Second point | Third point |
|---:|:---|:---|:---|
| 2 | $2\sqrt2$ | | |
| 3 | $2s+1/s$ | | |
| 4 | $\min(2\sqrt6,2q+2/q)$ | $\min(2\sqrt{2a+2},2s+3/s)$ | $3s+1/s$ |
| 5 | $2\sqrt{2a+4}$ | $3s+2/s$ | |
| 6 | $4s+1/s$ | $2\sqrt{3a+6}$ | $3q+3/q$ |

Use $k$ ones for the baseline. For $hp+\ell/p$ take $h$ copies of
$p$ and $\ell$ reciprocals. The binary prices $2\sqrt2,2\sqrt6$
use $(h,\ell,p)=(1,2,\sqrt2),(2,3,\sqrt{3/2})$. Three further
prices come from the same asymmetric construction

```math
\boxed{\quad (a/y,\ y^{[r]},\ (1/y)^{[\ell]}),\qquad
y=\sqrt{(a+\ell)/r},\qquad T=2\sqrt{r(a+\ell)} .\quad}
```

Here superscripts in brackets indicate repetitions. The first vertex
earns two against each middle vertex, the middle clique earns one per
pair, and each small vertex earns one against all $r+1$ larger vertices.
Throughout the active ranges these scores are exact.

| Target | $(r,\ell)$ | Range where uniquely cheapest |
|---:|:---|:---|
| 8 | $(2,1)$ | $`0<c<(7-2\sqrt{10})/9`$ |
| 11 | $(2,2)$ | $`0<c<1/3`$ |
| 17 | $(3,2)$ | $`0<c<1/13`$ |

At target 8 the asymmetric price ties $2s+3/s$ at
$a=(1+\sqrt{10})/2$, then loses to it. The tied configurations
have different numbers of vertices. At targets 11 and 17 the right
endpoints put the price at the next integer. Uniqueness here and below
is up to permutation and zeros.

### What the eventual catalogue misses

These three strict winners are absent from the
[105-value list](../stability/uniform-catalogue.md) even when all
feasible choices of the multiplicities are allowed. In each row
$`1<y^2<a`$. The squared largest entry lies strictly between $a,b$
in the first two rows and between $b,a_4$ in the third. Thus no
entry equals any $\sqrt{a_j}$. This rules out positive main
multiplicities and the stable witnesses. Of the remaining fixed
tails, those without a principal square root use only two distinct
values or include $`\sqrt{ab}>\sqrt{a_4}`$. An integer profile with
zero main multiplicity cannot give the required unit product either.
It would require $`a_i a_j=a_m`$ with $`i,j<m\le7`$, or

```math
m=ij+(i-1)(j-1)(d-1).
```

Neither label can be one. Since $`0<d-1<1/2`$, the only possibilities
for $(i,j)$ up to order are $(2,2)$ and $(2,3)$, and neither yields
an integer. The binary formula misses all three as well.

Target 8 is the first omission of the combined constructions. The
earlier nonbinary jumps at 4 and 7 are the empty-string profiles
with main index 2 or 3, two principal entries, and one or two
reciprocals respectively. At their prices the profile integer is
$5$ or $8$, the ceiling of the catalogue's $X_2$ or $X_3$.

For example, at $c=1/65$ the three exact prices are $\sqrt{386}/4$,
$\sqrt{514}/4$ and $\sqrt{771}/4$. At the rational budgets $4.912$,
$5.6678921$, $6.9417217$, evaluating just the earlier feasible
catalogue gives $7,10,16$ whereas the optima are $8,11,17$.
The catalogue theorem only claims exactness for sufficiently large $k$.

## Hand proof through $k=4$

Omit isolated vertices and sort the rest as $x\ge y\ge z\ge w\ge\cdots$.
All vertices other than $x$ meet $x$. Let $E$ be the sum of weights
incident to $x$ and $T$ the total. Then $T\ge x+E/x$, so $E\le T^2/4$.
For two leading entries of sum $V$ with product at least $p^2$, any
$\ell$ common neighbors cost at least $2\ell/V$. Thus
$T\ge2p+\ell/p$ when $2p\ge\sqrt{2\ell}$, by monotonicity in $V$.

For $`T<3`$, $E\le2$. A triangle costs at least three, so two points
first occur at $2\sqrt2$. For $`T<4`$, $E\le3$. Four points require an
edge not incident to $x$. A fourth vertex would cost at least
$x+1/x+2\ge4$ in total. On three vertices only the weights $2,1,1$
can work, with minimum $2s+1/s$. These bounds also settle $`T<2`$.

Now $`T<5`$ and $E\le6$. To reach seven points $yz\ge1$ is necessary.
Six or more vertices would cost at least $`2+x+3/x>5`$. We consider
the three remaining support sizes.

**Five vertices.** The bound $T\ge x+2+2/x$ gives $`1<x<2`$, so
$E\le5$ by $`x+6/x>5`$. Among the four lower vertices no pair earns
two, since $`2s+x+2/x>5`$. Two disjoint edges cost at least four
before counting $x$, and a triangle forces $T\ge3+x+1/x$. Thus the
lower edges form a star with center $y$ and at least two leaves.
Their total cost together with $x$ and the last vertex gives

```math
T\ge x+y+2/y+1/x\ge x+y+6/(x+y)\ge2\sqrt6 .
```

Eight points need three leaves and $E=5$, hence $xy\ge a$. The
price is at least $2s+3/s$. Nine points are impossible.

**Four vertices.** List the three scores at $x$ in descending order.

* For $E\le4$, only $211$ with a lower triangle can reach seven.
  It costs at least $2s+2$ from $xy\ge a,zw\ge1$. This is at least
  the first price in row 4. Indeed for $a\le9/4$ we have
  $`2q+2/q\le2\sqrt{7/2}+2/\sqrt{7/2}<2\sqrt2+2`$,
  and otherwise $2s+2\ge5$.
* For $E=5$, the string $311$ needs two common neighbors of $x,y$,
  so costs at least $2q+2/q$. Eight would require $zw\ge1$, making
  $`T\ge2q+2>5`$. For $221$, if $yz\ge a$ then $y+z\ge2s$ and
  $x+w\ge s+1/s$, sufficient even for nine. Otherwise seven points
  need $yw\ge1$, so $xz\ge a$ gives the previous $2s+2$ bound.
  Eight require $zw\ge1$ too. Then
  $T\ge2z+(a+1)/z\ge2\sqrt{2a+2}$, with equality exactly at the
  displayed asymmetric vector. Nine are impossible in this last case.
* For $E=6$, $T\ge2\sqrt6$ and $`x>2`$. Eight would require either
  $yz\ge a$, giving $`T\ge2s+x+1/x>5`$, or $yw\ge1$. In the latter
  case $xz\ge a$ would give $`T\ge x+2/x+2>5`$. If $`xz<a`$, the
  string is $411$ and $V=x+y\ge4$, giving $T\ge V+4/V\ge5$.

**Three vertices.** Seven points need $E\ge5$. For $E=5$ the only
possible scores are $3,2,2$. Then $V=x+y\ge2q$, $z\ge2a/V$ and
$`T\ge2q+a/q>2q+2/q`$. For $E=6$ we already have $T\ge2\sqrt6$.
Eight need $4,2,2$ or $3,3,2$ as lower bounds. The former gives
$V\ge4$, $T\ge V+4/V\ge5$. The latter gives
$`T\ge2s+b/s>3s+1/s`$ by using $z+(a+b)/z$ for $z\le s$ and
$2z+b/z$ otherwise. Nine would need three edges of weight three,
costing at least $`3q>5`$.

This proves row 4 since $`3s+1/s>2s+3/s`$. Equality in the five-vertex
eight-point bound forces $x=y=s$ and three reciprocals, giving the
claimed change of optimizer.

## A short finite proof for $k=5,6$

The case $d\ge5/4$ is in [finite-window.md](finite-window.md).
For the remaining interval, let $M$ be one of the target scores
$11,12,13,16,17,18,19$. The respective prices to prove as lower
bounds are

```math
2\sqrt{2a+4},\quad 3s+2/s,\quad 6,\quad
4s+1/s,\quad 2\sqrt{3a+6},\quad 3q+3/q,\quad 7 .
```

For $M=17,18$ stop at $d=13/12,17/16$ respectively. The indicated
prices have already reached or exceeded seven there, so monotonicity
settles the rest. All other tests stop at $5/4$. Each squared price
is convex in $d$, by expansion into affine terms and nonnegative
multiples of reciprocals of positive affine terms.

**Finite reduction.** For a sorted vector the upper triangle of edge
scores is nonincreasing in rows and columns. If the total exceeds
$M$, decrease a positive corner, preserving order, until exactly $M$
units remain. Equivalently delete any last positive cell in the last
nonempty row one unit at a time. Reversing this process, the function
`grow` in [verify_small.py](verify_small.py) adds a unit wherever its
left and upper neighbors allow. It generates all such triangles,
including ones with arbitrarily many initial coordinates after
isolates are discarded. An all-binary triangle is excluded by the
[binary bound](all-budgets.md).

**Two-endpoint certificates.** In a given triangle allocate at most one
unit of each coordinate among its incident edges. An edge of demand
$j$ receiving fractions $r,s'$ of its endpoints yields a lower bound
$2\sqrt{rs'a_j}$ on their allocated contribution. The square of a
sum of such terms is concave in $d$, because every cross term is a
positive multiple of the geometric mean of two positive affine
functions. Thus a single allocation proving the required bound at
both endpoints proves it throughout. Strictness at the right endpoint
gives strictness everywhere with $`d>1`$.

The first test proposes fractions numerically and clips them to an
integer budget $P=10^8$ per vertex. At each endpoint it sums the
individual square roots rounded down in units of $1/P$ and compares
squares exactly. For equality at $d=1$ there is an alternative test.
Give vertex $i$ a positive integer multiplicity $v_i$ and form a
bipartite graph with these copies on both sides. Match copies of
$i,j$ only for demands satisfying $`R v_i v_j=144j'`$ where $j'$ is
the edge score and $`R\in\{1,2,3\}`$. A perfect matching gives

```math
T\ \ge\ \frac{\sqrt R}{12}\sum_{\text{matched pairs}}
           \sqrt{a_{j'}/j'}
```

by allocating $1/(2v_i)$ per incident copy. The left endpoint is
exact after squaring. The right endpoint again uses integer square
roots. All exclusions use integer or rational checks. A failed
proposal merely leaves a triangle for hand analysis.

Running `python -B verify_small.py` gives the following counts and
remaining triangles. Dots separate rows, with trailing zeros omitted.

| $M$ | Triangles | Remaining |
|---:|---:|:---|
| 11 | 223 | 2211.111.11, 2211.211.1 |
| 12 | 348 | 2211.211.11 |
| 13 | 532 | none |
| 16 | 1834 | 2221.221.21.1 |
| 17 | 2725 | 22211.1111.111.11 |
| 18 | 4031 | 33111.3111.111 |
| 19 | 5914 | none |

For the first triangle at 11 and the one at 17, let $y$ be the least
of the $r$ middle entries. Then $T\ge r y+(a+\ell)/y$, with equality
at the claimed minimum only for the asymmetric construction.
For the other triangle at 11 and that at 12 the first three entries
have sum $V\ge3s$. The last two cost at least $6/V$, since they meet
at least three and two of the first entries. Thus $T\ge3s+2/s$,
strictly above the first price at 11 since the difference of squares
is $(a-2)^2/a$. At 16 and 18 the first $h=4,3$ entries form a
clique of demands two or three respectively and have $\ell=1,3$
common neighbors. Their sum $V$ is at least $4s,3q$ respectively,
and $T\ge V+h\ell/V$ gives the stated prices. Finally the squared
price at 18 exceeds that at 17 by $`3(b-1)(b-3)/b>0`$. This proves the
last two rows and all three uniqueness statements.
