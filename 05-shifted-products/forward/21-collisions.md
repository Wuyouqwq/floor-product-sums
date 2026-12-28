# XXI A. Sharp maximum counts, including colliding staircases

**Theorem.** For the three row statistics defined in
[Part XX A](20-hits.md) one has
```math
\boxed{\displaystyle
\lim_{c\downarrow0}\sqrt c\,\max_{k\ge0}N_{w,c}(k)
  =\sup_{\lambda\gt 0} S_w(\lambda).}
```
Here $S_w$ is the separated-grid supremum defined below.
[Part XXI B](21-max.md) determines each supremum and the unique
maximizing scale. In order $J,A,B$ the constants are
$`1.256510638876\ldots,\ 1.834288300622\ldots,\ 1.018837639054\ldots`$.
In particular even the seventh root affects the first answer.
The first two counts have different optima despite using the very
same intervals of visible scores.

Use the normalized budget $k+u$ and the integer candidates of Parts II and XIX.
Let $J_c(k)$ count strict increases of the optimal score at $`0<u<1`$.
Let $`\mathcal D=\{2,3,5,6,7\}`$ and, in that order, let $L_d=1,1,2,3,3$.
At a fixed $`\lambda>0`$ put
```math
m_d=\frac{\sqrt d-1}{2}+\lambda\frac{d-1}{2d},
\qquad C_d=L_d\sqrt{2\lambda/d}.
```
For each $d$ take an independently translated lattice of spacing $1/\sqrt d$
in the variable $x$. At its points in $(0,1)$ the height is $h=x-m_d$.
Order the points by increasing $x$, starting with record 0. An increase
of the record by $\Delta$ contributes $C_d\sqrt\Delta$. Denote the
supremum of the sum over separated translations by $S(\lambda)=S_L(\lambda)$.
Define $S_w$ by replacing $L_d$ with $w_d$ in $C_d$ for the other two weights.
One can exclude points at either endpoint, coincident positions,
zero heights and ties between heights when taking this supremum.

**Claim.** Along any sequence $c\downarrow0$, $k\to\infty$,
$ck\to\lambda\in(0,\infty)$,
```math
\limsup \sqrt c\,J_c(k)\le S(\lambda).
```
This includes arbitrarily many different rates of approach of the
centers, exact ties and truncation at the open right endpoint.
If $ck\to0$, the left side is zero.

## 1. Counts and prices for one numerator

Write $\lambda_k=ck$, $\delta=c/(1-c)$, $z_d^2=d+(d-1)\delta$.
For numerator $P$ use center $`x_{d,P}=Pz_d/d-k`$ and
$`h_{d,P}=x_{d,P}-m_d(\lambda_k)`$. The number of relevant numerators
per row is bounded, since $P=\lfloor d(k+u)/z_d\rfloor$ or one higher.
The stable list, the fixed tails with maximal padding, and the steps
at ordinary numerators give only $O(1)$ jumps per row. Consider the
extra numerator before its center.

In Part II, §4, $n\equiv P\bmod d$ is the least nonnegative integer
with $(d-1)n\ge W$, where $`W=dz_d(x_{d,P}-u)/\delta`$.
Its base score and first price are
```math
B_n=\frac{P^2-dP+dn-n^2}{2d},\qquad
u_n=x_{d,P}-\frac{\delta(d-1)n}{dz_d}.
```
The correction is between 0 and 3. For all sufficiently large $n$
it is $`[s\ge e]+[s\ge e+1]`$, where
$e=\max(3,d-3)$, $`s=\lfloor((d-1)n-W)/d\rfloor\in[0,d-2]`$.
Thus each $n$ supplies at most $L_d$ jumps, including its start,
apart from $O(1)$ jumps at bounded $n$. Every such price is
$u_n+O(c)$. For the other weights, [Part XX A](20-hits.md)
gives exactly the same upper counts with $L_d$ replaced by $w_d$,
up to $O(1)$ exceptional blocks and fixed offers. For $A$,
use the highest new score at a price as the height for all its
exact hits. The difference in height within a block is
$O(1+n)$ points. For $B$, count the first jump in each large
block. The estimates below apply to all three weights.

A jump above $\binom k2$ requires $n=O(\sqrt k)$ by the formula for
$B_n$, since $`P=\sqrt d\,k+O(1)`$. In particular all its prices are within $O(c\sqrt k)$ of the
center, and the claim for $\lambda=0$ follows at once.
Take a subsequence attaining the limsup and then one on which the
translated lattices converge. Include
every limiting center in $`[0,1]`$, even one approached from outside
the interval. If $x_{d,P}\to x$, put $h=x-m_d(\lambda)$.
For the height $y=(B-\binom k2)/k$ of any jump supplied by this
numerator, uniformly for $n=O(\sqrt k)$,
```math
y=h_{d,P}-\frac{n^2}{2dk}+O(k^{-1/2}),\qquad
\sqrt k(u-x_{d,P})
=-\frac{\lambda_k(d-1)n}{(1-c)dz_d\sqrt k}+O(k^{-1/2}).
\tag{1}
```
The first identity follows from $`P=d(k+x_{d,P})/z_d`$.
Consequently the limsup of the count in any fixed closed height
interval $`[a,b]`$, multiplied by $\sqrt c$, is at most
```math
C_d\left(\sqrt{(h-a)_+}-\sqrt{(h-b)_+}\right).
\tag{2}
```
Indeed the admissible $n$ lie in one residue class of step $d$.
In particular finitely many height bands of width $\epsilon$ cost
$O(\sqrt\epsilon)$ in this scale, including at the tops.

For any target sequence of heights tending to $`y<h`$, the base score
alone reaches the target at a price
```math
x_{d,P}-k^{-1/2} A_d\sqrt{h-y}+o(k^{-1/2}),
\qquad A_d=\sqrt2\,\lambda(d-1)/d .                  \tag{3}
```
Choose the largest admissible $n$ with $B_n$ at least the target.
It has $n/\sqrt k\to\sqrt{2d(h-y)}$, since the mesh is $d/\sqrt k$
and $P$ is of order $k$. Formula (1) gives the very same expansion
for any actual jump of this numerator at heights tending to $y$.

## 2. The first price as a function of height

Fix one cluster of equal limiting position $x$. Let $b$ be the largest
of 0 and the heights at all strictly earlier limiting positions, and
$H$ the largest height in the cluster. All earlier positive tops are
available before any jump of this cluster, up to $o(1)$ in height.
This follows by taking bounded $n$ at the earlier centers. Thus we
need only consider $`b<y<H`$, by (2). Clusters with $H\le b$ have
zero scaled contribution. In particular $x=0$ contributes
nothing. If $x=1$, we allow the whole height interval for an upper
bound, without requiring a putative price to fall below the endpoint.

Index the columns of the cluster by $d$. Their heights $`h_d=x-m_d`$
decrease strictly with $d$, whereas $A_d$ increases strictly. Pass
to a further subsequence on which all pairwise differences
$`\sqrt k(x_{d,P}-x_{e,Q})`$ tend to limits in $`[-\infty,\infty]`$.
At a height $y$ compare, among $`h_d>y`$, the first prices
```math
\sqrt k\,x_{d,P}-A_d\sqrt{h_d-y}          \tag{4}
```
by the limits of their differences. Infinite differences have fixed
sign. For $`d>e`$ the finite limiting difference of (4) has derivative
```math
\frac{A_d}{2\sqrt{h_d-y}}-\frac{A_e}{2\sqrt{h_e-y}}\gt 0
```
on the common range. There are only finitely many exceptional heights,
namely the tops and the pairwise ties. Elsewhere the comparisons give
a unique first column, since they stabilize at every such height.

Only this first column can supply jumps whose heights tend to a
nonexceptional $y$. Otherwise (3) for the competing column gives
the same score or higher strictly earlier than the purported jump,
even when the latter lies very close to $u=1$. On compact height
intervals avoiding the exceptions this assertion holds eventually,
by subsequence compactness. Apply (2) there and shrink neighborhoods
of the exceptional heights to zero. This also deals with exact
discrete ties and with heights approaching $b$ or $H$.

As $y$ increases, the first column can only change to one with a
higher top. Indeed, if a lower top won later, both columns would be
available at the earlier height and their difference would have
increased in favor of the higher top. The resulting sequence of
distinct tops is therefore $`h_1<\cdots<h_r=H`$, where indices now
refer to this order. For some cuts
$`b=y_0\le y_1\le\cdots\le y_r=H`$, $`y_i\le h_i`$, the limsup of the
cluster count multiplied by $\sqrt c$ is bounded by
```math
\sum_{i=1}^r C_i
\left(\sqrt{h_i-y_{i-1}}-\sqrt{h_i-y_i}\right).        \tag{5}
```

## 3. Sliding a switch to an endpoint

Maximize (5) over the cuts, also allowing deletion of columns.
A maximum exists by compactness and the finite number of subsequences.
Delete zero-length segments. With its two neighbors fixed, an
interior cut $y_i$ lies between $y_{i-1}$ and
$`\min(h_i,y_{i+1})`$. The derivative of (5) with respect to this cut
has the sign of
```math
\frac{C_i}{C_{i+1}}\sqrt{\frac{h_{i+1}-y_i}{h_i-y_i}}-1.
```
This expression increases strictly. Hence the maximum is at an
endpoint, and no interior cut is optimal. Since no remaining segment
has zero length, each cut equals $h_i$. We obtain an upper bound
given by the best complete record subsequence
```math
\sum_i C_i\sqrt{h_i-h_{i-1}},\qquad h_0=b .
```
The argument uses only positivity of the count coefficients.
In particular it does not require the densities in (2) to be
pointwise ordered.

## 4. Simultaneous separation of the clusters

At each cluster with $`H>b`$ order the chosen columns first in ascending
height and the other positive columns after the highest one. This
gives the desired complete records and leaves the outgoing record $H$
unchanged. No ordering is required at clusters with $H\le b$.

The orders can be realized by arbitrarily small translations, one
per root. Indeed for $d=5,6,7$ the interval of positive centers
$`(m_d,1]`$ has length less than $1/\sqrt d$ whenever nonempty.
Roots 2 and 3 have at most two positive centers each. Impose all
pairwise order constraints as directed edges between the roots.
A minimal directed cycle cannot use a root present in just one
cluster, since the two adjacent inequalities there are transitive.
Thus a cycle would require roots 2 and 3 to meet at two distinct
positions, impossible because their lattice spacings have irrational
ratio. The constraints are acyclic.

Choose distinct, strictly negative translation velocities in a
topological order, and translate all lattices by these velocities times
$\epsilon\downarrow0$. Every center at 1 moves into the row.
No positive center can be lost at 0. Distinct limiting positions stay
ordered; zero heights and ties with earlier records contribute only
$o(1)$ under the perturbation. The perturbed separated-phase sums
therefore tend to the sum of the cluster upper bounds. This proves
the claim.

## 5. Passage to the discrete maximum

For each $`c>0`$ all three row counts have a maximum by the stable
equality cases. Along $c\downarrow0$ the bounded rows and all
$ck\ge\Lambda$ contribute $o(1)$ in the scaled count. The bound
$O(1+\sqrt k)$ drops all sequences with $ck\to0$. Taking subsequences
of $ck$ on the remaining compact range and using the claim gives
the required upper bound. Conversely, for any fixed generic
separated pattern at $`\lambda>0`$, choose a small open phase box
preserving its order. It is visited within bounded distance of
$\lambda/c$ in the unperturbed rotation, as shown in
[Part XXI B, Section 5](21-max.md). The row formula in Part XX A
therefore gives its weighted count to arbitrary limiting precision,
first fixing the box and then shrinking it. This proves the theorem.
[Part XXI C](21-local.md) studies the equality conditions.
