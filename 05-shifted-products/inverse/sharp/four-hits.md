# Four exact scores at one minimum sum

For $0\lt c\lt1$ and a finite list of nonnegative coordinates write
```math
 T(x)=\sum_i x_i,\qquad B_c(x)=\sum_{i\lt j}\lfloor x_ix_j+c\rfloor,
 \qquad S_c(M)=\min_{B_c(x)\ge M} T(x).
```
A **plateau** is a maximal interval $[L,J]$ of positive integer
targets with the same minimum sum $t$. Which of these targets can
we hit *exactly* at this sum? Write
```math
 \mathcal H=\{B_c(x): T(x)=t,\ B_c(x)\ge L\}.
```
It suffices to take all minimizers at $L$. Their highest score is
$J$. Different scores count once, regardless of multiplicity.

**Theorem.** There are at most **four** scores. Four requires
a single isolated shift for the given left endpoint, and
```math
 \boxed{\quad\mathcal H-L=\{0,1,j,\ell\},\qquad
 j\in\{2,3\},\quad \ell\ge2,\quad\ell\ne j .\quad}
```
Every such set occurs infinitely often. The first four-score
plateau starts at 15,263. The first with four consecutive scores
starts at **3,831,673,120**. For a positive **rational** shift
the sharp maximum is three.

| Left endpoint $L$ | Offsets from $L$ | Multiplicities in this order |
|---:|:---|:---|
| 22 at $c=1/5$ | 0, 2, 6 | 1, 1, 1 |
| 15,263 | 0, 1, 2, 137 | 5, 3, 1, 1 |
| 15,765 | 0, 1, 3, 11 | 6, 1, 1, 1 |
| 3,831,673,120 | 0, 1, 2, 3 | 5, 2, 1, 1 |

Thus a plateau can contain 138 targets yet only four exact hits.
For the arithmetic obstruction and repeated shifts see
[quadratic and cubic shifts](four-hits-shifts.md).
The [gap law](four-hits-density.md) counts all four-score plateaus.
The [fixed-gap theorem](four-hits-gaps.md) proves infinite recurrence
for each permitted set. Compare the
[eight scores at one target](score-range.md) obtained by **varying** $c$.

## 1. Three ways to get the first three scores

Put $M=L$, $C(R)=R(R-1)/2$ and $C(k)\lt M\le C(k+1)$.
A digit $i$ of label $d$ means $(i-c)/\sqrt{d-c}$.
A list of $n$ digits with digit sum $p$ has price
$(p-cn)/\sqrt{d-c}$. We count lists up to order and zeros.

By the [positive excess table](score-range.md#1-counting-positive-excesses),
the first 66 targets have at most three scores even allowing
all shifts together. Later, an open piece has at most two different
positive excesses over $M$. Two positive excesses must include 1.
At a switch take the [union of the adjacent sets](../queries.md#all-minimizers-at-a-switch).
The only isolated addition above 66 occurs at 79 and adds just the
target. Thus at most three positive excesses can occur.

Four scores require one of the three exceptional rows of that
table. For these write
```math
 M=dC(R)+UR-j,\qquad p=dR+U,\qquad n=R+U,\qquad W=dn-p.
```
The exact multiplicities follow from the
[longest words](longest-ties.md) or by running `longest(d,p,M)`.
Here the notation $a^{[m]}$ repeats an offset $a$ exactly $m$ times.

| $d$ | $U$ | $j$ | $W$ | Offsets with multiplicity | First possible $M$ |
|---:|---:|---:|---:|:---|---:|
| 6 | 5 | 2 | 25 | $0^{[5]},1^{[3]},2$ | 15,263 |
| 6 | 6 | 3 | 30 | $0^{[6]},1,3$ | 15,765 |
| 7 | 5 | 2 | 30 | $0^{[5]},1^{[2]},2$ | 326,043 |

Each is a [large persistent tie](persistent-ties.md), hence
can occur only on the **first** piece and at its exit. In the
middle row that table uses $R+1$ main digits before removing
any. This also proves uniqueness of the possible shift at $M$.
The first piece occurs precisely when the ordinary minimum at
$M$ is $p/\sqrt d$.

Each occurrence really starts a plateau. At the same index $p$
use $R-1$ main digits and $U+d$ ones, replacing seven ones by
`223` at $d=6$, or eight by `224` at $d=7$. The length is $n+1$
and the score is $M+j-U+2=M-1$. Thus the cost for $M-1$ is
strictly lower for every positive shift where the row wins.
The digit scores here follow from $c\le1/8$ in a winning row
of label 6 or 7, by the [selection rule](../all-targets.md).

## 2. Where can the fourth score come from?

The second piece must contribute $\ell\ge2$ distinct from $j$.
No other label can use the exceptional table after the first
piece. All noninteger tails overshoot by at most one. Thus the
only possibilities are as follows.

* The pure price $(k+1)\sqrt{1-c}$ gives $\ell=C(k+1)-M$.
  It always exceeds three here. Indeed $k+1\gt p/\sqrt d\gt
  \sqrt{2M}+\sqrt d/2$ by the ordinary test and the displayed
  formula for $M$. Substitute in $C(k+1)$.
* An integer price of a lower label $e\in\{2,3,5,6\}$, $e\lt d$,
  at index $q=I_e(M)$ gives its greatest excess by the
  [compact integer rule](../compact.md). When $k\ge1000$ the
  [lower-label bound](../ties.md) gives $u\ge13$. Thus
  [the large-tail table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
  forces
  $q=eS+u$, $m=S+u$, $M=eC(S)+uS-\ell$, $0\lt\ell\lt u$.
  Here $m$ is the length. One list has excess $\ell$ and any
  others hit $M$ exactly.

Conversely a switch to either of these pieces with the stated
excess suffices. The rational example at 22 is checked directly
by the [small table](../all-targets.md#3-the-first-66-targets).
The first row of the exceptional table at $M=15263$ gives the
second example where the smaller root of
$19-30264c+5040c^2=0$ meets the pure price.

## 3. Four consecutive scores

Here $j+\ell=5$. The first shift is the root in
$(3/10^6,4/10^6)$ of
```math
 94915-31363101067c+14935586385c^2-1493592177c^3=0 .
```
The first two pieces have prices
```math
 \frac{231614-33092c}{\sqrt{7-c}}
  =\frac{151627-50879c}{\sqrt{3-c}} .
```
One list at each score follows. An exponent counts copies of a
digit, so the actual coordinate of a 1 depends on the row.

| Offset | Label | Digits |
|---:|---:|:---|
| 0 | 7 | $7^{[33086]}3^{[3]}1^{[3]}$ |
| 1 | 7 | $7^{[33084]}4^{[5]}2^{[3]}$ |
| 2 | 7 | $7^{[33087]}1^{[5]}$ |
| 3 | 3 | $3^{[50374]}1^{[505]}$ |

**Verification of first occurrence.** Run `python -B four_hits.py`
from [inverse](..). The routine [first_events](../four_hits.py)
runs through the three quadratic sequences up to the displayed
bound. For $k\lt1000$ it checks all the relevant switches. For
larger $k$ it first requires greatest excess $5-j$ in some lower
integer row. Section 2 proves this filter is necessary. Among
2,591 remaining targets the [exact envelope](../curves.py) gives
12 four-score cases with $k\lt1000$ and just one consecutive
case overall. All comparisons use integer or rational arithmetic.
