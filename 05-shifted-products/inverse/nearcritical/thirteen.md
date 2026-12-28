# A short list of all minimizers down to shift one twentieth

Let $1/20\le c\le1/8$, $\lambda=1/(1-c)$,
$a_j=1+(j-1)\lambda$, $`Q_j=\sqrt{a_j}`$ and $C(k)=\binom k2$.
Use $`y_i=x_i/\sqrt{1-c}`$, so each pair contributes
$`f(y_i y_j)=\lfloor(1-c)y_i y_j+c\rfloor`$. Write $s=Q_2$, $q=Q_3$,
$a=a_2$, $w=a/q$ and $M=C(k)+j$ with $1\le j\le k$.

**Coverage theorem.** For every $k\ge12$ the following list contains
all minimizers of $\sum y_i$ subject to a score of at least $M$,
up to permutation and zeros. Keep **every** entry with sufficient
score and least cost. Superscripts in brackets denote multiplicities.

| Coordinates | Score |
|---|---:|
| $`1^{[k+1]}`$ | $C(k+1)$ |
| $`1^{[k-2]},s^{[2]}`$ | $C(k)+1$ |
| $`Q_d^{[H]},(1/Q_d)^{[t]}`$ for $d=2,3$, $H\ge1$, $t\ge0$ | $dC(H)+Ht$ |
| $`q^{[7]},w^{[2]}`$ in row 14 | 92 |
| $`q^{[6]},w^{[3]},1/w`$ in row 14 | 93 |
| $`q^{[8]},w^{[2]},1/q`$ or $`q^{[7]},w^{[4]}`$ in row 16 | 125 |

For each $H\le k$ only the least admissible $t$ is needed. Larger $H$
cost more than $k+1$. The fourth and last lines repeat the prices of
reciprocal lists scoring 92 and 126 respectively, since $2a=q^2+1$.
The line for 93 sometimes gives a strictly better price. See
[the switches at 93 and 125](nine.md) and the
[expanded table from $1/16$](thirteen-offers.md). For $k\ge64$ only
the first two lines are needed by [stability](../stable-formula.md)
and the [equality cases](../tailopt/exact-targets.md), since
$`ck\ge3.2>6-2\sqrt2`$. The actual cutoff is smaller, see the
[last exceptional rows](twenty-cutoff.md).

The proof for $12\le k\le63$ uses a finite calculation. Its search
variables are intervals for the entries and integer pair scores.
The shift varies over a closed real interval throughout.

## 1. Remove exact ones

Fix any minimizer and use its actual pair scores as demands. The
[finite method](../finite-method.md) gives weights on tight edges
with incident sum equal to the coordinate at each vertex. It also
gives $`k<\sum y_i\le k+1`$. If all entries are ones the assertion
follows. Otherwise remove the $m$ ones, leaving a nonempty list $Y$,
and put
```math
p=k-m,\quad A=\sum_{y\in Y}f(y),\quad
g=\sum_{i\lt j} f(Y_iY_j)-C(p).
```
Since $`f(y)<y`$ for every positive nonunit at a positive shift,
$A\le p$. Counting pairs gives
```math
g-m(p-A)\ge j.                                      \tag{1}
```

If $A=p$, append 100 ones to $Y$. Its new score is $C(p+100)+g$.
For $`\sum Y<p+1`$ the stable formula gives $g\le1$. At $\sum Y=p+1$
apply the [integer endpoint lemma](../plusone/integer-endpoints.md)
to the enlarged list. A slightly smaller shift preserves every score
with sum strictly below $p+101$. Stability still applies with just one
jump, so $g\le1$ here too. But $j=1$ costs at most $`k-2+2s<k+1`$.
The [first-jump equality case](../plusone/first-jump.md) now forces
two copies of $s$ in addition to the ones.

Thus take $`A<p`$. We must have
```math
g\ge m+1\ge G=\max(1,13-p),\qquad \sum Y\le p+1 .
```
Sampling gives $g\le p$, excluding $p\le6$. The
[early rows](../plusone/early-jumps.md) give $g\le4,3$ for $p=7,8$,
respectively, with the endpoint lemma again covering equality of the
sum with $p+1$. Hence $9\le p\le63$.

Let $`x_1\ge\cdots\ge x_h>1`$ be the highs in $Y$, and list its lows
in nonincreasing order. Every low has a positive demand against at
least one high. One high alone gives at most $`(p+1)^2/4<C(p)+1`$.
If all high pairs score one, every high is below $a_2$ and all the
weight on the highs goes to lows. Thus $h\le\lfloor p/2\rfloor$ and
the score is at most $`C(\lfloor p/2\rfloor)+(p+1)^2/4<C(p)`$ for
$p\ge9$. We need $2\le h\le p$ and a high pair scoring at least two.

## 2. A bounded search over the highs

Write $b=19$, $\lambda_0=(b+1)/b$, $\lambda_1=8/7$,
$\alpha=1/\lambda_0$, $n=p+1-h$, $\sum x_i=h+r$ and $S$ for the low
sum. Thus $r+S\le n$. Put $`w_{ij}=f(x_i x_j)-1`$ and
$`L_{ij}=\alpha(x_ix_j-1)-w_{ij}\ge0`$. The high pair and the
[tight-edge inequality (3)](finite-window.md) give
```math
r\ge 2\sqrt{1+\lambda_0}-2,\qquad
r\ge \lambda_0(h-n)/2.
```
The cross score is at most $(h+r)(n-r)$, so
```math
G\le g\le h(1-r)+nr-r^2-C(n-1)+\sum_{i\lt j}w_{ij}.
```
Use
```math
\sum_{i\lt j}(x_i x_j-1)
=(h-1)(r+r^2/(2h))-\frac1{2h}\sum_{i\lt j}(x_i-x_j)^2.
```
After clearing denominators and adding one on the right we get
```math
2(b+1)h\sum L_{ij}+b\sum(x_i-x_j)^2 \lt  F+Br-Ar^2,                 \tag{2}
```
where the local coefficients are
```math
A=2(b+1)h-b(h-1),\quad B=2h((b+1)(n-h)+b(h-1)),\quad
F=2(b+1)h(h-G-C(n-1))+1.
```
The strict inequality keeps the original endpoint $\sum Y=p+1$.

In [the checker](Thirteen.cs), `Locate` encloses $r$ between the
roots of the positive quadratic region, using outward rounding on
a grid of denominator $D=32768$. The upper bound is exclusive,
including when the original bound was $n$. In `Visit` we keep
$`L_i\le D(x_i-1)<R_i`$, writing $`\ell_i=1+L_i/D`$,
$`u_i=1+R_i/D`$. The sum bound and the first $i$ entries being at
least $x_i$ tighten $R_i$. A split covers both sorted subboxes,
including the dividing point on the upper side.

Define $H_{ij}$ to be the largest integer strictly less than
$`\alpha(u_i u_j-1)`$, and $W=\sum H_{ij}$. The tests have the
following justifications.

* A suffix with $`u_i^2\le1+\lambda_0`$ has no internal tight edge and
  cannot be tight with a removed one. Its mass is at most the low
  mass plus the mass of highs $j$ with $`u_i u_j>1+\lambda_0`$.
  Also, a tight high partner requires $H_{ij}\ge1$ and
  $`\ell_i\ell_j\le1+\lambda_1 H_{ij}`$. Highs lacking such partners
  with $`u_i\le1+\lambda_0`$ must be supported entirely by lows.
* In (2) bound $L_{ij}$ below by
  $`[\alpha(\ell_i\ell_j-1)-H_{ij}]_+`$ and each difference by
  $`[\ell_i-u_j]_+`$ for $`i<j`$. Maximize the right side on the
  current interval for $r$. Rounding the clipped vertex down on
  the grid loses at most $A/D^2$, which is added back.
* With $r_0$ the current lower bound on $r$, the cross score $t$
  is at most $v(p+1-v)$ for $v=\max(h+r_0,(p+1)/2)$. For a single
  low, sort all thresholds $`(1+\lambda_0 z)/u_i<1`$, $z\ge0$
  integral, taking their floors on the grid. Scoring $t'$ requires
  at least the $t'$-th price. Minimize over splits of $t$ into
  positive parts to obtain a lower bound $D_t$ for the total low
  mass. This bound is nondecreasing. Stop when it exceeds $n-r_0$.
* For $J(z)=2\sqrt{1+\lambda_0 z}-2$ each high pair requires
  $`x_i+x_j-2\ge J(w_{ij})`$. Decreasing an upper demand by one
  reduces this bound by at most $J(1)$ by concavity. Write
  $\underline J$ for rounding down on the grid. Some $t$ must
  satisfy $W+t\ge C(p)+G-C(h)=N$ and
  $`\displaystyle \sum_{i<j}\max(\underline J(H_{ij}),\ell_i+\ell_j-2) +(h-1)D_t-(\underline J(1)+1/D)(W+t-N)\le(h-1)n.`$
  Indeed the high extras can have fallen by at most $W+t-N$.

## 3. From intervals to integer demands

Write $t_{\max}$ for the last affordable cross score. Once a box is
sufficiently narrow or $W+t_{\max}-N$ is small, `Leaves` enumerates
all nonincreasing high demand arrays obtained by at most that many
unit decrements. Visit cells in descending row-major order with
repetition. The right and lower neighbours are already final, so
a decrement violating either inequality can be skipped. This order
generates every possible final array. The maximal extra must stay
positive.

For each array enumerate all affordable totals $t$ still reaching
$N$. A low scoring $v_i$ against high $i$ needs mass at least
$`(1+\lambda_0(v_i-1))/u_i`$ for every positive $v_i$. Round each
down, take their maximum, and generate all nonzero nonincreasing
rows consistent with the bound on $t$. Stack these in componentwise
nonincreasing order, testing the remaining allowance using $D_t$.
The empty stack is allowed. This includes all possible low lists.

`Graph` recomputes the score, retaining one copy of each ordered
record per $(p,h)$. Runs of equal entries encode the entire upper
triangle followed by the cross rows. Their lengths determine the
number of lows. Later tests never use the original box.

## 4. Proving or excluding the prices

An edge with label $z$ means $`y_i y_j\ge1+\lambda z`$. High pairs
of score one may be omitted since both endpoints are at least one.

**Lower bounds.** In `Lower` allocate at most $P=10^6$ integer units
per vertex among the incident edges. If an edge gets $u,v$ units,
it certifies
```math
u y_i+v y_j\ge2\sqrt{uv(1+\lambda z)} .
```
Use an integer lower bound for this expression. Unused high units
earn one each. A loop for $y_i\ge1+\lambda z$ consumes both allocations
at $i$ and uses $(1+\lambda z)^2$ under the radical. All allocations
and the final one-sided square tests use checked integers, with
arbitrary precision for the larger products. Floating point only
proposes weights or a square root. A low proposal can weaken a bound.
There is no numerical tolerance in any rejection.

First reject if the lower bound at $\lambda_0$ exceeds $P(p+1)$.
This works on the entire interval since all demands are nondecreasing.
For the remaining records there are two alternatives.

**Price with all equality cases.** When $m=0$ try `Prices`.
Assign ranks $r_i=d-1$ to highs and $r_i=0$ to lows, for $d=2,3$.
Set $`V_i=1+\lambda r_i`$. For the special tests below use modified
ranks. In each case $`\sum V_i=H a_d+t`$ and we check
$dC(H)+Ht\ge C(p)+g$.

| $p$ | $h$ | Number of coordinates | $d$ | Ranks in decreasing order | $(H,t)$ |
|---:|---:|---:|---:|---|:---:|
|14|9|9|3|seven 2, two 1|$(8,1)$|
|16|10|11|3|eight 2, two 1, one 0|$(9,2)$|
|16|11|11|3|seven 2, four 1|$(9,2)$|
|26|16|16|3|fourteen 2, two 1|$(15,1)$|

Use an edge only when $`V_i V_j\le a_d(1+\lambda z)`$ at both
endpoints. After canceling the constants and dividing by $\lambda$
this inequality is affine, so it holds throughout. On two copies of
the vertices, find a nonnegative matrix on the allowed directed edges
with row and column sums $V_i$. The routine `Match` solves the
integer flow problem at each endpoint after clearing denominators.
Divide back and interpolate the matrices. For $`u_i=Q_d y_i/V_i`$,
we have $`u_i u_j\ge1`$ on each used edge. Sum $`u_i+u_j\ge2`$ against
the matrix to obtain
```math
Q_d\sum y_i\ge\sum V_i=H a_d+t.
```
All row sums are positive, so equality requires every $u_i=1$.
This is the reciprocal list or one of the indicated replacements.
For $p=26$ even this price is too large. At $\lambda_0$,
$(15q+1/q)^2=27^2+7/1121$ and the price increases.

There is a separate test for $p=14$, $g=2$. Among six largest
entries every product is at least $q^2$, each of the next three
has product at least $a$ with each of the six, and the last entry
has product at least one with each of the nine. The code checks these
42 distinct edges. If the first two group means are $u,v$, then
$u\ge q$, $uv\ge a$ and the last entry is at least $1/v$. Hence
```math
\sum y_i-(6q+3w+1/w)
\ge 6(u-q)+(3-1/w^2)(v-w)
\ge \big(6-(3-1/w^2)w/q\big)(u-q)\ge0.
```
The second step uses the tangent to $a/u$ at $q$. The coefficient
is positive. Equality forces $u=q$, $v=w$, all six entries equal by
the pair products, and then all three middle entries equal by the
cross products. The resulting list scores exactly 93.

**Strict elimination.** If the above tests fail, `Strict` must
find a strictly cheaper construction. With $m=0$ it suffices to beat
the price for the **actual** score $C(p)+g$. In a subinterval of
$\lambda$, use the lower bound at the left endpoint plus $m$,
and a feasible price at the right endpoint. Test the $k+1$ ones,
the two-$s$ list for gain one, and the reciprocal offers
$`H Q_d+t/Q_d`$ with least sufficient $t$ and $`t\le H a_d(\lambda_0)`$.
This last restriction makes the comparison price nondecreasing.
A single successful strict comparison suffices for the whole closed
subinterval. Otherwise bisect on the grid of denominator
$133\cdot2^{16}$. Failure at the smallest step terminates the
verification with an exception.

## 5. Restoring one or more units

For $`m>0`$ we have $g\ge2$. On all surviving records the checker
verifies $g\le2(p-h)$. If every high is below $a_2$ then $A=h$ and
no high can be tight against a one. Thus $m\ge2$ by the incident
weight condition, contradicting (1). Otherwise the extra score
against **one** unit, beyond $h$, must be at least
```math
z=\max\{1,p-h-\lfloor(g-j)/m\rfloor\}.
```
For each integer $\max(12,p+1)\le k\le\min(63,p+g-1)$ and
$1\le j\le g-m$, trim the nonincreasing extra scores to sum exactly
$z$. Every such possibility is included by enumerating partitions
of $z$ into at most $h$ parts. The extra requirement $v$ at a high
is imposed by a loop for $y_i\ge1+\lambda v$. Dropping any surplus
only weakens the lower bound. Each augmented record must now fail
the first cost test or be beaten strictly for $C(k)+j$. This
eliminates every remaining nonempty choice of removed ones.

## 6. Reproduction

For the shorter verification, use the [hand reduction](upper20.md)
from row 35 and run just `[Thirteen]::Check(9,34)` below. The full
run is independent of that reduction. In PowerShell 7, use this
directory as the working directory. No compiled artifact or
saved list of demands is required.

```powershell
Add-Type -CompilerOptions @('/checked','/optimize+') -Path ./Thirteen.cs
[Thirteen]::Check()
```

The optional arguments are the first and last reduced row, inclusive,
and the maximum degree of parallelism. The columns after $p$ count
visited boxes, distinct records summed over $h$, survivors of the
initial lower bound, successful direct price tests, and subintervals
visited in strict comparisons, including those with loops.

| Reduced rows | Boxes | Records | Survivors | Direct | Intervals |
|---|---:|---:|---:|---:|---:|
| 9–11 | 163639 | 4429 | 25 | 0 | 0 |
| 12–18 | 13815931 | 278013 | 2141 | 667 | 4580 |
| 19–25 | 62690015 | 1196181 | 3975 | 1029 | 10733 |
| 26–31 | 99503525 | 2495603 | 4212 | 675 | 13513 |
| 32–36 | 107693156 | 2566892 | 4066 | 517 | 13587 |
| 37–45 | 230101730 | 6101903 | 3661 | 679 | 13456 |
| 46–52 | 173221645 | 6027055 | 389 | 218 | 819 |
| 53–63 | 185912189 | 2892324 | 7 | 7 | 0 |
| Total | 873101830 | 21562400 | 18476 | 3792 | 56688 |

There were no undecided records. The [alternative upper-row proof](upper20.md)
allows a shorter rerun with `[Thirteen]::Check(9,34)`. This suffices
because $p\le k$, and that proof covers all $k\ge35$ independently.
The longer run gives a cross-check without invoking the additional
upper-row estimates.
