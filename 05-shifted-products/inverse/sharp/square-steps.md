# How one ordinary minimum splits into odd or even lengths

At zero shift **196 consecutive targets** have minimum
$1393/\sqrt2$. They run from 484,221 to $484\,416=696^2$.
Now require equality of the **whole function** $c\mapsto S_c(M)$.
The 196 targets split into exactly 14 intervals. Read downwards
from the largest target. The lengths are
```math
 \boxed{1,\ 3,\ 5,\ 7,\ \ldots,\ 25,\ 27.}
```
The first four right endpoints are $696^2-0^2,\ 696^2-1^2,\
696^2-2^2,\ 696^2-3^2$. Each interval has just one target that
can be hit exactly by a minimum-sum list at a positive shift,
its right endpoint.

There is an even version too. The 31,862 targets from
1,015,314,499 to 1,015,346,360 split into intervals of lengths
$2,4,6,\ldots,356$. Both patterns occur in arbitrarily long
complete runs. With possible truncation of the last interval,
the two rules together cover **33.27% of all targets** in the limit.

## 1. A formula with just two terms

Use $C(k)=k(k-1)/2$. Fix an integer $p$ and put
```math
 \begin{gathered}
 g=p/\sqrt2,\qquad k=\lfloor g\rfloor\ge160,\qquad n=k+1,\qquad
 p=2m+e,\quad e\in\{0,1\},\\
 H=m(m-1+e),\qquad A=1+\max(F_0(g^-),C(k)+2).
 \end{gathered}
```
The interval $A\le M\le H$ may be empty. Otherwise these are
exactly the targets with ordinary minimum $g$ after excluding
the first two targets in the triangular row. Put $h=H-M$.

| $p$ | $r$ | $f(r)$ | Length before truncation |
|:---|:---|:---|:---|
| $2m+1$ | $\lfloor\sqrt h\rfloor$ | $r^2$ | $2r+1$ |
| $2m$ | $\lfloor(1+\sqrt{1+4h})/2\rfloor$ | $r(r-1)$ | $2r$ |

**Theorem.** For all $0\le c\lt1$ the answer is
```math
 \boxed{\displaystyle
 S_c(M)=\min\left\{
 \frac{p-(m+e+r)c}{\sqrt{2-c}},\quad n\sqrt{1-c}\right\}.}       \tag{1}
```
The [common plateau](../common.md) containing $M$ is exactly
```math
 \boxed{[\max(A,H-f(r+1)+1),\ H-f(r)] .}                         \tag{2}
```
Write $s_d=\sqrt{d-c}$. The first price uses $m-r$ copies of
$s_2$ and $2r+e$ copies of $(1-c)/s_2$, scoring $H-f(r)$.
The second uses $n$ copies of $s_1$, scoring $C(n)$. For positive
shifts these are the unique minimizers on their respective open
pieces. Both occur at their single crossing.

**Proof.** In the [ordinary table](../../forward/six-rows.md)
the label-2 index at $g$ is $p$, scoring $H$. No other label can
jump exactly at $g$ for $k\ge160$. Its possible costs are rational,
a rational multiple of a different square root, or have two nonzero
components in distinct square classes, as is seen in the three
columns. In particular the terms containing $\sqrt{10}$ in label
5 still have a nonzero $\sqrt5$ component at these indices.
Hence, when $F_0(g^-)\lt H$, we have $F_0(g)=H$. The bound
$H\lt C(n)$ follows by sampling.

By [ordinary continuation](../stability/infinitesimal-integers.md)
the first positive-shift piece uses a longest partition of $p$
into ones and twos. With $m-r$ twos the score is
```math
 2C(m-r)+(m-r)(2r+e)=H-r(r-1+e).
```
Its length is $m+e+r$. The greatest feasible $r$ is exactly the
one in the table. The [descent theorem](all-paths.md) leaves only
label 1 after label 2. Since $M\ge C(k)+3$, label 1 uses $n$ equal
entries. Both offers are feasible for every shift. The second is
strictly cheaper near one. This proves (1) and the assertion about
ties, using the [all-target rule](../all-targets.md).

Different $r$ give different first prices at every small positive
shift. Thus the intervals in (2) cannot join each other. At an
ordinary endpoint they cannot extend past the change in $S_0$.
If the lower cutoff came from $C(k)+2$, use $c=1/50$.
The [stable formula](../stable-formula.md) applies since
$k/50\ge3.2$ and gives a strictly smaller minimum for that target.
This proves maximality, including truncation.

## 2. How often do the patterns occur?

Use the six labels $\mathcal D=\{1,2,3,5,6,7\}$ and let
```math
 Z_i=\sqrt i/2+U_i/\sqrt i,\qquad
 U_i\ \text{independent uniform on }[0,1].
```
The initial label frequencies, proved below, are
```math
 \pi_d=\Pr(Z_d=\min_i Z_i)=
 \sqrt d\int_{\sqrt d/2}^{\sqrt d/2+1/\sqrt d}
 \prod_{i\ne d}\min(1,[1+i/2-\sqrt i\,x]_+)\,dx .             \tag{3}
```
Here and below $[a]_+=\max(a,0)$. The integrals are piecewise
polynomial. The cumulative column gives the proportion for which
**no higher label is ever needed**, by descent. The extra label 4
and all fixed tails are confined to $O(\sqrt X)$ targets through $X$.

| Initial label | Proportion | Cumulative |
|---:|---:|---:|
| 1 | .4886939241 | .4886939241 |
| 2 | .3326774475 | .8213713717 |
| 3 | .1597990417 | .9811704134 |
| 5 | .0162106900 | .9973811034 |
| 6 | .0024905484 | .9998716518 |
| 7 | .0001283482 | 1 |

In particular **82.14%** of targets are handled by (1) or by
the [pure formula](common-widths.md#1-the-last-interval-of-each-row)
$n\sqrt{1-c}$ for the entire range of shifts. Each parity in (1)
accounts for half of $\pi_2$.

Here is a counting proof with error $O_\epsilon(X^{1/2+\epsilon})$.
Fix an ordinary lattice cost $g=p/\sqrt d$. At its index $p$
the baseline is $g^2/2-g\sqrt d/2+O(1)$. Just below $g$ the
best score from that same row is
$g^2/2-g(\sqrt d/2+1/\sqrt d)+O(1)$.
At any other label $i$, either one-sided value is
```math
 \frac{g^2}2-g\left(\frac{\sqrt i}2+
                  \frac{\{g\sqrt i\}}{\sqrt i}\right)+O(1).
```
Indeed all corrections are bounded by three. Thus the number of
targets at this ordinary cost is
```math
 g\left[\min\left(\frac{\sqrt d}2+\frac1{\sqrt d},
 \min_{i\ne d}\left(\frac{\sqrt i}2+
                  \frac{\{g\sqrt i\}}{\sqrt i}\right)\right)
              -\frac{\sqrt d}2\right]_++O(1).                 \tag{4}
```
For large indices the [continuation rule](../stability/explicit-continuation.md)
identifies the initial label. All exceptional offsets and the
two bottom targets per triangular row cost $O(\sqrt X)$ in total.

The five step sizes $\sqrt{i/d}$ are independent together with
1 over the rationals. Use the [algebraic box estimate](../../forward/24-count.md#2-an-algebraic-polytope-estimate)
on $p\le\sqrt{2dX}$, also on either parity. To average the
positive part integrate the count for which the minimum exceeds
$x$ over $\sqrt d/2\le x\le\sqrt d/2+1/\sqrt d$. These are boxes
of precisely the volumes in (3). Partial summation supplies the
factor $g$, giving $\pi_d X$ with the stated error. The upper
cutoff changes only $O(1)$ indices by sampling.

## 3. Arbitrarily long runs with every interval complete

For label 2, even in the absence of competition from other rows,
the length of the ordinary interval in Section 1 is at most $m-3$.
Indeed at $p-1$ the last affordable bonus strictly below $g$ is
three for even $p-1$ and two for odd $p-1$. Subtracting from $H$
gives $m-3$ in both cases.

Choose a desired number of intervals $l$ and take
```math
 \begin{array}{lll}
 \text{odd lengths:}&m=l^2+3,&p=2m+1,\\
 \text{even lengths:}&m=l(l+1)+3,&p=2m.
 \end{array}
```
Whenever the full $m-3$ targets survive we get exactly
$1,3,\ldots,2l-1$ or $2,4,\ldots,2l$. For **each** choice the
set of successful $l$ has natural density
```math
 \boxed{\displaystyle
 \prod_{i=1,3,5,6,7}(1+i/2-\sqrt{2i})=0.00059471091888\ldots .}
```
Indeed the previous label-2 score has coefficient $\sqrt2$ in
(4). With any fixed positive margin the full length occurs when
all five other coefficients exceed $\sqrt2$, and fails when
one is below it. The extra cutoff at $C(k)+2$ is included in
the comparison with label 1. The five fractional parts
$\{p\sqrt{i/2}\}$ are jointly uniform along each quadratic
progression in $l$. For a nonzero integer frequency the quadratic
coefficient is irrational by independence of the square classes.
One differencing step bounds the squared normalized exponential
sum by $O(1/H_0)$ plus $O(1)$ times the average of the absolute
normalized sums of the first $H_0$ differences. Each difference
is linear with irrational slope, so its average tends to zero.
Let $H_0$ grow, then let the margin tend to zero. This proves
the displayed density.

For example $l=1994$ in the odd construction gives **3,976,036**
targets and $l=178$ in the even construction gives the run in
the introduction. The smaller 14-interval example has competition
from label 3 at its lower end, yet its final interval also happens
to be complete.

## 4. A check using the full crossing algorithm

Run from [inverse](../README.md). The check visits one target per
interval using [exact root isolation](../curves.py). It never has
to step through all four million targets.

~~~python
from curves import shared_blocks
from compact import solve

for p, e, l in [(1393,1,14), (7952079,1,1994), (63730,0,178)]:
    m = p//2
    H = m*(m-1+e)
    A = H-l*(l+1-e)+1
    s = solve(H)
    assert (s.first,s.points) == (A,H)
    assert 2*sum(s.cost) == p*p and min(s.cost) == 0
    widths = [b-a+1 for a,b,_,_ in shared_blocks(A,H)]
    assert widths == list(range(2*l-e,0,-2))
~~~

The number 1393 in the first example is special in a second way.
Its [Pell equation](early-switches.md) makes the last target
switch at a shift just below $1/(2M)$.
