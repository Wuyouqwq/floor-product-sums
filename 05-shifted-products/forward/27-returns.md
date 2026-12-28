# XXVII B. Seven rows suffice at the graph-count peak

Use [Part A](27-peak.md), Section 4. Put
```math
t_1=13/\sqrt5-5,\qquad \lambda_0=8(t_1-1/2)/3,\qquad
\beta_d=(\sqrt d-1)/2,\qquad r_d=(d-1)/(2d),
```
```math
\theta_d=\sqrt d\,(t_1-\beta_d-r_d\lambda_0),\qquad
a=1-\theta_2=0.4378706631\ldots,\qquad
b=1-\theta_3=0.7075628303\ldots .
```
Subtract $\theta_d$ from each phase modulo one. The two strict
tests then amount to membership in $B=(0,a)\times(0,b)$.
The limiting row step is $(p,-q)$ modulo one, where
```math
p=\sqrt2-1,\qquad q=2-\sqrt3 .
```
Call a row good if its translated phase is in $B$.

## 1. Robust coverage and the sharp gap

**Every seven consecutive rows contain a good row at distance
greater than $0.02$ from all four sides of $B$.** This holds for
every initial phase. Indeed, among indices $0,\ldots,6$ the circular
order in the first coordinate is
```math
0,\ 5,\ 3,\ 1,\ 6,\ 4,\ 2 .
```
The largest circular gap is $D=1-2p=0.1715728752\ldots$.
An open arc of length $`a-0.04>2D`$ contains two neighboring points.
Their indices differ by 2 or 5. Their second coordinates have
circular distance at least
```math
\min(1-2q,5q-1)=5q-1=0.3397459621\ldots\gt 1-b+0.04 .
```
They cannot both lie in the closed complement of the shortened
second arc. This proves the claim, including arbitrary starting
phases on cut boundaries. In particular perturbations of less
than $0.02$ in either coordinate, even chosen separately in each
row, preserve at least one strict hit.

The maximum gap is **seven**. Starting at $(0.27,0.29)$, only
rows $0,2,5,7$ through index 7 pass the first test. Rows $2,5$
fail the second, while $0,7$ pass. All decisions needed for this
example persist in an open neighborhood.

## 2. Frequencies

Write $E=a-p$, $S=1-3q$, $w=1-b$. Let $F_n$ be the frequency
per row of a good row whose next good row is $n$ steps later.
The conditional frequency among good rows is $F_n/(ab)$.

| Gap $n$ | Exact $F_n$ | $F_n$ approximately | Conditional frequency |
|---:|---|---:|---:|
| 1 | $E(b-q)$ | .0103999841 | .03356772 |
| 2 | $(a-D)(2b-1)$ | .1105470452 | .35680939 |
| 3 | $(D-E)(b-S)+2Eq$ | .0883234686 | .28507902 |
| 4 | $(a-2D)w$ | .0277010854 | .08940997 |
| 5 | $2(D-E)S+E(w-q)$ | .0586073896 | .18916532 |
| 7 | $(D-E)(w-S)$ | .0142420329 | .04596858 |

All other frequencies vanish. To reproduce the table, start at
$(x,y)\in B$. The entries below are lengths in $y$ for the first
return, omitting cut points of measure zero.

| Range of $x$ | 1 | 2 | 3 | 4 | 5 | 7 |
|---|---:|---:|---:|---:|---:|---:|
| $(0,E)$ | $b-q$ | | $q$ | | | |
| $(E,D)$ | | | $b-S$ | | $S$ | |
| $(D,D+E)$ | | $2b-1$ | $q$ | | $w-q$ | |
| $(D+E,2D)$ | | $2b-1$ | | | $S$ | $w-S$ |
| $(2D,a)$ | | $2b-1$ | | $w$ | | |

Indeed, the first-coordinate tests for lags $1,2,3,4,5$ are
respectively $`x<E`$, $`x>D`$, $`x<D+E`$, $`x>2D`$, $`x<a-(5p-2)`$.
The second-coordinate failure intervals in $(0,b)$ for the same
lags have endpoints
```math
(0,q),\quad (b+2q-1,2q),\quad (b-S,b),\quad
(0,4q-1),\quad (b+5q-2,5q-1).
```
On the only remaining strip $`D+E<x<2D`$ the first coordinate
fails at lag 6, so any survivor returns at 7 by Section 1.
Multiplying each length by its strip width gives $F_n$.
The frequencies equal these areas for every initial phase by
equidistribution, since $1,\sqrt2,\sqrt3$ are rationally independent.
In particular
```math
\sum_n F_n=ab=0.3098210057\ldots,\qquad
\sum_n nF_n=1,\qquad \sum_n n^2F_n=3.8537611000\ldots .
```

## 3. Sampling near the peak

For $z_d^2=(d-c)/(1-c)$, $k=\lambda_0/c+O(1)$, $u=t_1+O(c)$
and any bounded integer $j$,
```math
\frac{d(k+j+u)}{z_d}-\theta_d
      =\sqrt d\,(k+j)+\sqrt d\,\beta_d+O(c).
```
Thus the seven-row certificate applies for all sufficiently small
$c$, with a positive margin. Under averaging over consecutive large
$k$ the limiting table is unchanged, since altered decisions require
proximity to finitely many rectangle boundaries.

For a real center $T=\lambda_0/c$ the joint limiting law of
$`\{T\}`$ and the two translated phases at $k=\lfloor T\rfloor$
is uniform on the unit cube when $c$ is sampled uniformly on
$`[\epsilon,2\epsilon]`$ as $\epsilon\downarrow0$. Indeed split the
$T$ range into unit intervals. The density is proportional to
$T^{-2}$, so replacing it by a constant within each interval costs
$o(1)$ in total. Partial summation gives the same equidistribution
for the integer parts. In particular, for the distances $L,R$
to the neighboring good rows, any bounded continuous test has limit
```math
\mathbb E f(L,R)=\sum_n F_n\int_0^n f(t,n-t)\,dt .
```
This describes the two phase tests alone. Any additional selection
rules for the graph peak must be imposed separately.
