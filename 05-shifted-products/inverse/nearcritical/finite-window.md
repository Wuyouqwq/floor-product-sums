# Every normalized budget for shifts at least one fifth

Use the normalized thresholds $a_j=1+(j-1)d$, where $d=1/(1-c)$.
Let $f_c(v)=\lfloor(1-c)v+c\rfloor$, and let $\widehat F_c(t)$ denote
the greatest sum of pair scores $`f_c(x_i x_j)`$ over nonnegative finite
vectors of sum at most $t$. Write

```math
C(k)=k(k-1)/2,\qquad a=1+d,\qquad s=\sqrt a,\qquad q=\sqrt{1+2d}.
```

## Result

**Theorem.** For $`1/5\le c<1`$, set $k=\lfloor t\rfloor$. Add to $C(k)$
one point for each entry in row $k$ of the following table that is at
most $t$. Unlisted rows are empty. In particular, a threshold at or
above $k+1$ contributes nothing in that row.

| $k$ | First point | Second point |
|---:|:---|:---|
| 2 | $2\sqrt2$ | |
| 3 | $2s+1/s$ | |
| 4 | $\min(2\sqrt6,2q+2/q)$ | |
| 5 | $2\sqrt{2a+4}$ | $3s+2/s$ |
| 6 | $4s+1/s$ | |
| 8 | $5s+2/s$ | $5s+2/s$ |
| 11 | $7s+2/s$ | |

Thus at $k=8$ the first two points always arrive together when
available. At $k=5$ their thresholds are distinct, since

```math
(3s+2/s)^2-4(2a+4)=(a-2)^2/a\gt 0 .
```

The least integer $k_0(c)$ from which the correction vanishes
identically is

```math
\begin{array}{c|c}
\text{range of }s&k_0(c)\\ \hline
[3/2,(6+\sqrt{22})/7)&12\\
{}[(6+\sqrt{22})/7,(9+\sqrt{41})/10)&9\\
{}[(9+\sqrt{41})/10,(7+\sqrt{33})/8)&7\\
{}[(7+\sqrt{33})/8,\infty)&5 .
\end{array}
```

Indeed, the listed boundaries solve the threshold equations in rows
11, 8 and 6. The first point in row 5 already disappears at
$`s=\sqrt{5/2}<(7+\sqrt{33})/8`$, while row 4 is always nonempty.
The sharper question of equality with the binary formula at **all**
budgets has a separate computer-free proof in [all-budgets.md](all-budgets.md).

### Constructions

Use $k$ ones for the baseline. For $2\sqrt2$ and $2\sqrt6$ use the
binary constructions in [all-budgets.md](all-budgets.md). For a
threshold $hp+\ell/p$, $p=s$ or $q$, use $h$ copies of $p$ and $\ell$
copies of $1/p$. Each high pair earns two or three points respectively,
each cross pair one, and each low pair zero.

For the first point at $k=5$, take

```math
y=\sqrt{(a+2)/2},\qquad x=a/y,\qquad (x,y,y,1/y,1/y).
```

The two pairs $xy$ earn two each, the pair $y^2$ one, and all six cross
pairs one, giving eleven points. The total $2y+(a+2)/y$ equals
$2\sqrt{2a+4}$. This construction is active exactly when $`c<1/3`$
within the stated range.

## Reduction to a bounded region

Choose a maximizing vector of minimum sum and omit zeros. The score is
a bounded integer. For each score $B$ the positive integer edge demands
use at most $2B$ vertices after isolated vertices are removed. There are
only finitely many such demand graphs and their constraints are closed,
so the choice exists. In logarithmic coordinates the objective is a sum
of exponentials with constraints $`z_i+z_j\ge\log a_{b_{ij}}`$ for
positive demands. Strict feasibility holds. The multiplier equations
give nonnegative edge weights summing at each vertex to its coordinate,
with positive weights only on tight edges.

Remove the $m$ entries equal to one. For the remaining vector $Y$ write
$p=k-m$, $`A=\sum_{y\in Y} f_c(y)`$ and $B_Y$ for its score. Since
$f_c(y)\le y$ and $`\sum Y<p+1`$, $A\le p$. The exact identity

```math
B-C(k)=B_Y-C(p)-m(p-A) \tag{1}
```

shows that a strict gain requires $g=B_Y-C(p)\ge1$. Call the $h$
entries $`x_i>1`$ of $Y$ high and its entries below one low. Both groups
are ordered nonincreasingly. Write $`Q=h+r=\sum_i x_i`$ and let $S$
be the low sum. Every low entry has a positive edge even after the
ones have been removed.

If $h=0$ no gain is possible. For $h=1$ and $p\ge3$ the bound
$`B_Y<(p+1)^2/4\le C(p)+1`$ suffices. For $p\le2$ a two-point pair
would require sum at least $2s\ge3$. The binary bound of Appendix B1,
proved in [all-budgets.md](all-budgets.md), leaves only $p=2$, $g=1$.
Here $A=2$ would require $x_1\ge a$ and at least two low neighbors,
giving sum at least $`x_1+2/x_1\ge9/4+8/9>3`$. Hence (1) requires $m=0$
and the binary bound applies to the original vector. If $h\ge2$ and
all pairs of $Y$ earn at most one, each $`x_i<a`$, so the original vector
is itself binary. This handles all binary cases.

We may now assume $h\ge2$ and at least one pair of $Y$ earns two or
more. Even if this is a cross pair, some high pair earns at least two.
Put $n=p+1-h$ and let $w$ count extra points above one on high pairs.
Then $w\ge1$, $r\ge2s-2\ge1$, and $`r+S<n`$. The total cross score is
bounded by $`QS<(h+r)(n-r)`$. As $d\ge5/4$, we obtain

```math
\begin{aligned}
w&\le\tfrac45(h-1)(r+r^2/(2h)),\\
1\le g&\lt h(1-r)+nr-r^2-C(n-1)+w. \tag{2}
\end{aligned}
```

The first inequality follows by summing
$`f_c(x_i x_j)-1\le(4/5)(x_i x_j-1)`$ and using
$`\sum_i(x_i-1)^2\ge r^2/h`$.

The tight-edge weights give one more bound, valid even when $`m>0`$.
For a high vertex multiply each incident weight by $1-1/x_i$ and sum
over high vertices. The result is $r$. A tight high pair has product
at least $a$, so its two factors add to at least $1-1/a$ by
$`(1-1/x_i)(1-1/x_j)\ge0`$. A tight edge from a high vertex to a removed
one has factor at least $1-1/a$. High-low weights total at most $S$.
It follows that

```math
2r\ge(1-1/a)(Q-S),\qquad h\lt n+2r/d\le n+8r/5. \tag{3}
```

Completing the square in $n$ in (2) gives
$`1<h(1-r/5)+7r/10-r^2/10+1/8-2r^2/(5h)`$, impossible for $r\ge6$.
By (2) and (3), $`1<h+6n-C(n-1)<7n+48/5-C(n-1)`$, so $n\le17$
and $h\le26$. For each $2\le h\le26$ and $2\le n\le17$ the script uses

```math
1\le r\lt n,\quad r\gt 5(h-n)/8,\quad
(3h+2)r^2-[5h(n-h)+4h(h-1)]r-5h[h-1-C(n-1)]\lt 0 . \tag{4}
```

The last inequality is (2) after eliminating $w$.

## Finite verification

The standalone file [verify_window.py](verify_window.py) implements
the following exhaustive argument with standard Python. Running
it with `python -B verify_window.py` gives 45 nonempty parameter cases,
192,415 boxes, 7,220 distinct demand patterns counted over those cases,
and 13 survivors. The finite test uses $d=5/4$ as a lower bound on
all prices. It allows every reduction of edge demands that a larger
shift might cause.

**Boxes.** Put $D=2^{16}$. The script encloses $Dr$ in an integer
interval $`[l,u)`$ by (4), rounding the quadratic roots outwards with
integer square roots. Each box has
$`L_i\le D(x_i-1)<R_i`$, initially $`L_i=0,\ R_i=u`$.
Prune if $\sum L_i\ge u$ or $\sum R_i\le l$. For indices starting at
one, ordering permits reducing $R_i$ to
$`\lceil(u-\sum_{j>i}L_j)/i\rceil`$ if smaller. Indeed the first $i$
excesses are at least $x_i-1$ each. A split at a midpoint uses the
ordering to propagate the lower bound to earlier coordinates and the
upper bound to later coordinates. This covers the real box, including
all faces. When subdivision stops, the whole remaining box is checked
by integer demands.

**Upper demands and low prices.** Put $`U_i=D+R_i`$ and
$`r_0=\max(l,\sum L_i)/D`$. The maximum allowed extra on a high edge
is bounded by

```math
H_{ij}=\left\lfloor\frac{4U_iU_j-4D^2-1}{5D^2}\right\rfloor .
```

The subtraction of one implements the strict upper endpoint.
Let $`W=\sum_{i<j}H_{ij}`$. For $b=\max(h+r_0,(h+n)/2)$, the cross
score is strictly below $b(h+n-b)$ by maximization of
$Q(h+n-Q)$ on $Q\ge h+r_0$.

For one low coordinate, list all prices $`D a_j/U_i<1`$ for all high
indices and all $j\ge1$, using $a_j=(5j-1)/4$. Round each down to
a multiple of $1/D$ and sort. A low earning $v$ points must cost at
least the $v$-th smallest price $P_v$. For several lows use
$L(0)=0$ and $`L(t)=\min_v(L(t-v)+P_v)`$ over available $1\le v\le t$.
This lower bound is nondecreasing, since one can delete one point from
any allocation at no increase in price. Stop before $L(t)\ge n-r_0$
or the strict cross-score bound fails. Denote the largest retained
cross count by $M$.

**All integer demands.** Let $G_0=C(h)+W+M-C(p)$. Prune if $W=0$
or $G_0\le0$. At a leaf any possible high extras form a triangular
array below $H$, nonincreasing along each row and column. At most
$G_0-1$ units can be missing. Deleting one unit at a time at a corner
preserving the order reaches every such array. Indeed a cell still
above its target can be followed right or down through equal cells
until deletion is possible, and all these cells are above target.
After $j$ deletions, a gain $g$ between $1$ and $G_0-j$ requires
$M-G_0+j+g$ cross points.

Each low row $(b_i)$ of cross demands is nonincreasing and is at most
the preceding row componentwise. For a positive entry one needs
$`a_{b_i}<U_i/D`$. Generate every such row and charge the maximum of
the rounded prices $`D a_{b_i}/U_i`$ over its positive entries. Enumerate
rows until the required total is reached, pruning by the strict low
budget and $L$ for the remainder. There are no all-zero low rows.
This exhausts possible actual scores, including those with spare budget.

**Certificates.** For each resulting pattern with required products
$`x_i x_j\ge z_{ij}/4`$, allocate at most $P=10^9$ nonnegative integer
units at each endpoint among its incident edges. If an edge receives
$b$ and $b'$ units, its contribution to the lower bound on
$P\sum x_i$ is $\lfloor\sqrt{z_{ij}bb'}\rfloor$ by AM-GM. Each unused
unit at a high vertex contributes one. A total at least $P(p+1)$
excludes the pattern.

To certify equality cases, take positive integer guesses $q_i$.
In a bipartite graph make $q_i$ copies of vertex $i$ on each side.
Allow $i$ to meet $j$ if $`q_i q_j\le9z_{ij}`$ on a demand edge, and
allow $i$ to meet itself if it is high and $q_i\le6$. The script checks
Hall's condition on all unions of groups of copies. This suffices
because copies in a group have identical neighbors. For a perfect
matching, each matched pair has
$`(6x_i/q_i)(6x_j/q_j)\ge1`$. Summing AM-GM over the matching yields
$`6\sum x_i\ge\sum q_i`$. If the latter is at least $6(p+1)$, the
pattern is excluded. Floating-point iteration is confined to proposing
weights and guesses. Both exclusion tests use integer arithmetic alone.

## The 13 remaining patterns

In the following table $K_h$ means one extra on every high pair,
$K_h^-$ omits the last pair, and $+$ adds a further unit on the first
pair. The cross column gives the number of ones in each row starting
from the first high vertex. A dash denotes no low entries.

| $p$ | $h$ | $g$ | High extras | Cross |
|---:|---:|---:|:---|:---|
| 3 | 2 | 1 | $K_2$ | 2 |
| 4 | 2 | 1 | $K_2^+$ | 2, 2 |
| 4 | 3 | 1 | $K_3^+$ | — |
| 5 | 2 | 1 | $K_2^+$ | 2, 2, 2, 2 |
| 5 | 3 | 1 | $K_3^-$ | 3, 3 |
| 5 | 3 | 1 | $K_3$ | 3, 2 |
| 5 | 3 | 2 | $K_3$ | 3, 3 |
| 6 | 4 | 1 | $K_4$ | 4 |
| 6 | 4 | 1 | $(K_4^-)^+$ | 4 |
| 8 | 5 | 1 | $K_5^-$ | 5, 5 |
| 8 | 5 | 1 | $K_5$ | 5, 4 |
| 8 | 5 | 2 | $K_5$ | 5, 5 |
| 11 | 7 | 1 | $K_7$ | 7, 7 |

**No removed ones can contribute to a gain.** In every row $`x_1<a`$.
To see this, suppose $x_1\ge a$.

* For $h=2$ the sum is at least $a+2\sqrt{\ell}$, where the low
  count $\ell$ is $1,2$ or $4$. This exceeds $p+1$ in each case.
* For $h=3,p=4$ the sum is at least $`a+2s>5`$. For $h=3,p=5$ the
  two lows can be paired with distinct vertices $`x_2,x_3`$, giving
  sum at least $`a+4>6`$.
* For $h=4$ use $`x_2 x_3\ge a`$ and pair $x_4$ with the low. This
  costs at least $`a+2s+2>7`$.
* For $h=5$ or $7$ the remaining highs admit a perfect matching of
  extra edges and sum to at least $(h-1)s$. The two lows cost at
  least $`1/x_h+1/x_{h-1}\ge 2h/Q>2h/(p+1)`$. Together with $a$ this
  exceeds $p+1$.

Therefore $A=h$ and $p-A\ge g$ in every row. By (1) a gain requires
$m=0$, so $p=k$.

**Sharp prices.** On a complete set of extra edges, summing
$`x_i+x_j\ge2s`$ gives $Q\ge hs$. This bound also holds for the
incomplete sets with $h=4$ or $5$ by using two disjoint edges or an
edge and a disjoint triangle, respectively. In the two-vertex rows
with $K_2^+$ use $Q\ge2q$. One full low costs at least $h/Q$.
Two lows touching $h$ and at least $h-1$ highs cost at least
$`1/x_h+1/x_{h-1}\ge 2h/Q`$. Four full lows at $h=2$ cost at least
$8/Q$. In all these cases $Q+\ell h/Q$ is increasing above the
indicated lower bound on $Q$, giving the prices in the theorem,
subject to three comparisons.

1. At $p=4,h=3$ write $`V=x_1+x_2\ge2q`$. Then
   $`Q\ge V+2a/V\ge2q+a/q>2\sqrt6`$. The last inequality holds already
   at $d=5/4$ and the expression is increasing since $2a=q^2+1$.
2. At $p=5,h=3$ with $K_3^-$, the total is at least
   $`2x_3+(a+2)/x_3\ge2\sqrt{2a+4}`$. The star construction attains it.
3. At $p=5,h=2$ the bound $2q+4/q$ is at least $2\sqrt{2a+4}$
   for $q\le2$, by squaring. For $q\ge2$ it is at least $6$.

These comparisons prove the table.

## Optimizers when the gain is positive

**Corollary.** At each active jump in the theorem, the displayed
construction attaining the new value is unique up to zeros and
permutation, except that at $`k=4,\ c=2-\sqrt3`$ both the binary
construction and the one with two copies of $q$ and two reciprocals
are optimal. For $k=8$ the jump is a single jump of size two.

There is also a demand-graph description throughout the intervals of
positive gain. Given $t$ there, write $g=\widehat F_c(t)-C(k)$.
A vector of sum at most $t$ is optimal exactly when it realizes one
of the following patterns on a subset of its coordinates.

* Any row of the 13-pattern table with $p=k$ and the given $g$.
  Require every high pair to earn at least one plus the indicated
  extra, and every indicated cross edge to earn at least one.
* For $k=2$ use two one-point edges sharing a vertex. For $k=4$ use
  two vertices joined to each other and to three further vertices,
  with one point required on each of the seven edges.

The labels high and low here just specify the vertices of a demand
graph. The product constraints alone suffice. The converse direction
follows by counting the required points.

For necessity, start with any optimizer and minimize the sum while
preserving **its own** positive edge demands, dropping isolated
vertices. A new edge or any increased score would contradict maximality,
so the demands are unchanged. The argument above uses only the
tight-edge equations for this minimizer and its strict gain. Thus every
nonbinary optimizer has a pattern from the table. For a binary optimizer
the proof of the binary bound gives no ones, equal totals $A$ above
and below one, and exactly one or two high vertices for $k=2$ or $4$,
respectively. In the latter case one high vertex could give at most
six points. The largest high vertex is less than $3/2$ in either case
since $`A<3/2`$ or $`A<5/2`$, respectively. Every positive low is therefore
greater than $2/3$, so at most two or three lows occur. All possible
cross edges are required, giving the two binary patterns.

At a jump the optimizer already has minimum sum, since no smaller
budget yields its score. In the binary case every cross product equals
one by equality in the bound $A^2$, fixing the coordinates. For the
nonbinary rows the sharp price inequalities force equality throughout.
The pair, complete graph, or disjoint edge and triangle bounds force
all relevant high entries to equal $s$ or $q$. At $k=6$ the mixed
pattern cannot attain equality since the edge requiring three points
would then earn just two. For the first point at $k=5$ equality forces
$`x_2=x_3=\sqrt{(a+2)/2}`$ and $`x_1=a/x_3`$. The competing two-vertex
price is strictly greater whenever the first point is active, since
then $`q<2`$. All low entries must be the prescribed reciprocals.
Finally $2q+2/q=2\sqrt6$ holds exactly when $q^2=2+\sqrt3$, giving
the stated tie. No isolated positive vertex fits at a jump.
