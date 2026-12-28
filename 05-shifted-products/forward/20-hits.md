# XX A. Counting jumps and exact hits at the least budget

Let $`0<c<1`$, $C(k)=\binom k2$, and write $F(t)$ for the optimal
score at normalized budget $t$. Put
```math
J_c(k)=\#\{k\lt t\lt k+1:F(t)\gt F(t^-)\}.
```
Let $A_c(k)$ count the integers $`C(k)<M<C(k+1)`$ for which some
minimum-sum list scoring at least $M$ scores exactly $M$. This
includes minimum budgets equal to $k+1$. Count scores only once.
Write $B_c(k)$ for the number of those open jumps whose size is
at least two. Throughout this part the subscripted $B_c(k)$ counts
jumps, while $B_n$ below denotes a score.

**Result.** The three statistics use the same visible portions of the
integer staircases. Their weights, in root order $2,3,5,6,7$, are
```math
L=(1,1,2,3,3),\qquad A=(1,2,3,4,4),\qquad B=(1,1,1,1,1).
```
In particular $`0\le A_c(k)-J_c(k)=O(\sqrt k)`$ uniformly. The order
is sharp. Even with $c=k^{-2}$ a set of rows of positive density
has $`A_c(k)-J_c(k)>.60\sqrt k`$. The discrepancy already occurs
within a single root and a single numerator.

## 1. Counting at an individual price

Use [the all-target theorem](../inverse/all-targets.md) and
[the longest-partition table](../inverse/sharp/longest-ties.md),
especially Section 4. At each $`t\in(k,k+1]`$ take the set of
distinct scores of lists of sum $t$ that exceed $F(t^-)$.
Their union, omitting $C(k+1)$, counts exactly $A_c(k)$. Indeed
any such list minimizes for its score and conversely. For $`t<k+1`$
every nonempty set contributes one to $J_c(k)$, by attainment and
the strict triangular threshold. Here is a direct proof of that
threshold, valid also at $c=0$. A list of mass $T\ge1$ and score
$S$ satisfies $T^2-2S\ge T$. In fact if $v$ is its mass in entries
below 1, the left side is at least
```math
v^2+\sum_{y\ge1} y^2
= T+v^2-v+\sum_{y\ge1}y(y-1).
```
This suffices unless $`0<v<1`$. If any entry is at least $1/v$,
its last summand exceeds $v(1-v)$. Otherwise all cross pairs
between the two groups also score zero and we can add
$`2v(T-v)>v(1-v)`$ to the bound. For $`T<1`$ the score is zero.
Thus $F(k)=C(k)$ for integers and $`F(t)<C(k+1)`$ for $`k\le t<k+1`$
when $k\ge1$. The degenerate row $k=0$ has no positive score. At a simultaneous price take the union across
all constructions before counting.

Fix $`d\in\{2,3,5,6,7\}`$ and index $P$. In the integer test take
labels $1,\ldots,d$ summing to $P$, with length $N$, and write
```math
P-N=(d-1)R+H,\qquad 0\le H\le d-2,\qquad n=P-dR .
```
This $n$ is $U$ of the longest-partition table. With
$\delta=c/(1-c)$, $z_d^2=d+(d-1)\delta$, define
```math
x=Pz_d/d-k,\quad \omega_d=\frac{\delta(d-1)}{dz_d},\qquad
B_n=dC(R)+Rn=\frac{P^2-dP+dn-n^2}{2d}.
```
The normalized price minus $k$ is $`x-\omega_d n+\delta H/z_d`$.
As price increases, $H$ runs upwards and $n$ decreases in steps
of $d$. Call the prices at one $n$ a block. First compare only
within this index. For $n\ge13$ and $R\ge1$, put $`\ell_d=L_d-1`$.
The preceding block has peak $`B_{n+d}+\ell_d=B_n-n+\ell_d`$.
Here are **all distinct new exact scores** above the preceding
prices. The notation in the last column gives slack and score.

| $d$ | At $H=0$ | Words for the lower score | At positive $H$ |
|---:|:---|:---|:---|
| 2 | $B_n$ | | |
| 3 | $`B_n-n+1,\ B_n`$ | $22$ | |
| 5 | $`B_n-n+2,\ B_n`$ | $223$ | $(3,B_n+1)$ |
| 6 | $`B_n-n+3,\ B_n`$ | $`233,\ 2223`$ | $`(3,B_n+1),(4,B_n+2)`$ |
| 7 | $`B_n-n+3,\ B_n`$ | $`333,\ 2224`$ | $`(4,B_n+1),(5,B_n+2)`$ |

Indeed at slack zero the empty word has $R$ main labels and $n$
ones. Each displayed word replaces one main label and enough ones
to preserve both length and label sum. Its internal score is
$\ell_d+1$. The replacements therefore hit the **first** target
above the preceding peak, at the price of the new peak $B_n$.
For example at $d=3$ the move is $(3,1)\mapsto(2,2)$,
using $`a_3+1=2a_2`$. The longest-partition table excludes any
other new scores, including at intermediate slacks. A list with a
cheaper witness for its score inside the index cannot be globally
minimal. Thus a full unopposed block contributes exactly
$`(L_d,A_d,B_d)`$, irrespective of ties between different words.
Its first jump has size $n-\ell_d$ and the other $\ell_d$ jumps
have size one. In particular an exact hit on the lower score of a
block need not be a value ever taken by the maximum.

## 2. A uniform formula, including collisions

Write $\lambda=ck$, $m_d=(\sqrt d-1)/2+\lambda(d-1)/(2d)$.
For $`0<\lambda\le6-2\sqrt2`$ use the following bounded collection
of indices $i=(d,P)$:
```math
\sqrt d\,k\lt P\lt \sqrt d\,(k+1)+1.
```
Write $`x_i=Pz_d/d-k`$, $`h_i=x_i-m_d`$ and
```math
G_i(u)=h_i-\frac{(x_i-u)_+^2}{2dk\omega_d^2},\qquad
u_i(v)=x_i-\omega_d\sqrt k\,v .
```
Let $V_i$ be the set of $`v>0`$ with $`0<u_i(v)<1`$ and
```math
h_i-\frac{v^2}{2d}\gt \max\bigl(0,\max_{j\ne i}G_j(u_i(v))\bigr).
```
Its length is denoted by $`|V_i|`$. Then, uniformly even for exact
ties, vanishing $\lambda$ and centers just outside the row,
```math
\boxed{\quad (J_c(k),A_c(k),B_c(k))
    =\sqrt k\sum_{i=(d,P)}\frac{(L_d,A_d,B_d)}d\,|V_i|+O(1).\quad}       \tag{1}
```
For $`\lambda>6-2\sqrt2`$ use the empty sum. In that region the
[stable equality theorem](../inverse/tailopt/exact-targets.md)
gives, for $k\ge5$,
```math
J_c(k)=[c\lt c_1]+[c\lt c_2],\quad
A_c(k)=[c\le c_1]+[c\le c_2],\quad B_c(k)=0
```
with the two thresholds $c_1=1/5$ and $c_2=(33-5\sqrt{41})/32$
of [Part I](01-stable.md). The weak inequalities here come from
lists with price equal to the excluded right endpoint. Bounded rows are
absorbed by the constant throughout.

**Reduction.** Take $k$ sufficiently large. In the stated bounded
$\lambda$ range, $`c<1/8`$. For a winning integer list the
[two-index lemma](../inverse/sharp/one-table.md) gives
$`P<d(k+1)/z_d+1`$ and the score is at most $H_d(P)+3$.
An index $`P\le\sqrt d\,k`$ hence cannot beat $C(k)$.
There are boundedly many remaining indices. Uniformly on these,
```math
\frac{P^2-dP}{2d}=C(k)+kh_i+O(1),\qquad
B_n=C(k)+kh_i-\frac{n^2}{2d}+\frac n2+O(1).                  \tag{2}
```
This follows by substituting $`P=d(k+x_i)/z_d`$ and $c=O(1/k)$.
The winning score at a prescribed length is at most $B_n+3$
by the longest-partition bound. Thus $n=O(\sqrt k)$ whenever the
score exceeds $C(k)$, and $R$ is large. There are only $O(1)$
scores at the boundedly many $`n<13`$, since $B_{n+d}$ is cheaper.
Any one price, including the row endpoint, has $O(1)$ distinct
new scores by the table above and the bounded number of indices.

The other lists in the all-target theorem contribute $O(1)$
prices and scores in the row. For each fixed tail the padding step
is $`z_d>1`$. In comparing their influence on integer blocks, stable
and label-4 lists below $k+1$ score at most $C(k)+2$. Each other
fixed tail has score $H_d(P)+O(1)$ and strictly exceeds its
neutral price $Pz_d/d$ for sufficiently small $c$, by the positive
offsets at $c=0$ in Part II, Section 1.1. Thus the integer list
at that index already supplies its score up to $O(1)$ before the
tail is available. If it beats $C(k)$, its index is in our range
by the same expansion. This justifies using only the integer
curves and the zero baseline in (1).

**Precision of each curve.** Put
$`r_j(u)=(x_j-u)_+/\omega_e`$ for $j=(e,Q)$. The best score in this
index at budget $k+u$, with either strict or weak affordability,
is
```math
C(k)+kG_j(u)+O(1+r_j(u))                         \tag{3}
```
whenever $r_j(u)=O(\sqrt k)$. For the lower bound round $r_j$
strictly upwards to the required residue modulo $e$ and use the
empty word. For the upper bound take a longest maximizer. Its
parameter $n$ is at least $r_j$, so (2) and the bound $B_n+3$
give (3), including bounded $r_j$. If $r_j$ is above a sufficiently
large constant times $\sqrt k$, both the curve and the true
score are below the baseline. In particular the error in (3)
on the flat part is $O(1)$.

**Comparison throughout a block.** Discard the $O(1)$ blocks
meeting a row endpoint. At the block start $u=u_i(n/\sqrt k)$
let $g=G_i(u)$. Any competing index $j$ relevant there or during
the block has $r_j=O(\sqrt k)$. Over this whole block, prices
change by $O(c)$ and $r_j$ changes by $O(1)$, so its score estimate
in (3) changes by at most $O(1+r_j)$. Every candidate score in
our table is $C(k)+kg+O(1+n)$, as is the preceding peak.
Consequently, except where
```math
k|g-G_j(u)|\le C(1+n+r_j(u))                     \tag{4}
```
for a sufficiently large absolute constant $C$, the comparison
holds throughout the block, strictly even with the one-sided
prices. Include $`G_j=0,\ r_j=0`$ for the baseline. If the block
dominates all competitors, it contributes precisely its full
table. If some competitor dominates it, that competitor has
already attained the block's top score at a strictly lower price.

Only $O(1)$ blocks per pair satisfy (4).

* If the competitor is flat, (4) requires
  $`|n^2-a|\le C'(1+n)`$ for a constant $a$ independent of $n$.
  This confines $n$ to a bounded interval around
  $\sqrt{\max(a,0)}$, even at a tangent contact.
* Otherwise both curves are rising. Their centers are within
  $O(c\sqrt k)$, so their roots are different. Name the roots
  $`d<e`$ for this comparison, with associated indices $i,j$.
  Then $`h_i-h_j=m_e-m_d+O(c\sqrt k)`$ is bounded below by a
  positive constant. In the coordinate $w=u/(c\sqrt k)$ write
  $`G_i=h_i-y_i^2/2`$ with
  $`y_i=b_d(x_i-u)/(c\sqrt k)`$ and
  $`b_d=c/(\sqrt d\,\omega_d)=\sqrt{d(1-c)(d-c)}/(d-1)`$.
  Define $y_j$ in the same way. We have $`b_d>b_e`$ with a uniform
  gap for large $k$. On $`|G_i-G_j|\le C''/\sqrt k`$,
  $`y_i^2-y_j^2`$ is bounded below by a positive constant. Hence
  $`d(G_i-G_j)/dw=b_d y_i-b_e y_j`$ is also bounded below by a
  positive constant. This quadratic difference spends only
  $O(1/\sqrt k)$ in that band in the $w$ coordinate. Each
  staircase has mesh comparable to $1/\sqrt k$ there.

Thus only $O(1)$ blocks in total can suffer partial truncation,
interleaving or simultaneous record prices. Each costs $O(1)$
in each count. Each $V_i$ is a bounded union of bounded
intervals, since its tests are piecewise quadratic. Counting
the mesh $v=n/\sqrt k$ of spacing $d/\sqrt k$ now proves (1).

## 3. Separated centers and sharp order

Suppose the centers of positive height are separated from one
another and the row endpoints by more than a sufficiently large
constant times $c\sqrt k$. Include centers just outside the row
in this separation test. Read the interior ones in increasing order. Start the record at
zero. A new record of height $h_i$ exceeding the old record by
$\Delta_i$ contributes
```math
(L_d,A_d,B_d)\sqrt{2k\Delta_i/d}
```
to (1), since $`|V_i|=\sqrt{2d\Delta_i}`$.
Thus the usual separated-phase limit for the triple follows by
using the same record increments in all three components. The deviations
from the record formula near a collision are covered by (1).

For a concrete counterexample let $t=P/\sqrt3$, $k=\lfloor t\rfloor$,
$c=k^{-2}$, and impose
```math
.907\lt \{t\}\lt .908,\qquad
.997\lt \{\sqrt e\,t\}\lt .998\quad(e=2,5,6,7).
```
This gives a positive density of integers $P$, by the rational
independence of $1$ and the five rotation steps, whose nontrivial
square classes are $3,6,15,2,21$. It also gives positive density
in $k$ since the map on these $P$ is injective.
All centers move from their zero-shift positions by $O(1/k)$.
The last earlier center of each other root has height at most
$`.908-(\sqrt e-1)/2-.997/\sqrt e+O(1/k)<0`$.
The preceding root-three center also has negative height, and
the next centers are a fixed positive distance away.
Consequently this root-three block sequence has the entire
record increment $`h_i>.907-(\sqrt3-1)/2+O(1/k)`$.
Its contribution to $`A_c(k)-J_c(k)`$ is
$`\sqrt{2kh_i/3}+O(1)>.60\sqrt k`$ for large $k$.
All other main contributions to the difference are nonnegative.
