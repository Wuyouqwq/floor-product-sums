# Two ways to read the same staircase

[Overview](README.md) · [Proofs by question](proofs.md) · [Reproduce the examples](reproduce.md)

Let $`x_1,\ldots,x_n`$ be nonnegative reals with a prescribed sum $t$.
There is no upper bound on the finite integer $n$. For a fixed shift
$0\le c\lt1$ put
```math
B_c(x)=\sum_{1\le i\lt j\le n}\lfloor x_i x_j+c\rfloor,\qquad
F_c(t)=\max_{\sum x_i=t} B_c(x),\qquad
S_c(M)=\min_{B_c(x)\ge M}\sum_i x_i.
```
Here $M$ is a nonnegative integer. Lists that differ by permutation or
by zeros are identified. The case $c=0$ is the
[unshifted problem](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).
The formulas below concern $0\lt c\lt1$ unless indicated otherwise.

## Three answers at the same sum

Take $c=1/5$ and write $`x_i=\sqrt{1-c}\,y_i`$. Then a pair scores
$`\lfloor(4y_i y_j+1)/5\rfloor`$. Write $C(k)=\binom{k}{2}$ and let
a bracketed exponent indicate repetition. Try to get 79 points.

| $y$ | $\sum y_i$ | Pair count | Score |
|:---|---:|:---|---:|
| $`1^{[11]},(3/2)^{[2]}`$ | 14 | $C(11)+22+2$ | 79 |
| $`(3/2)^{[8]},(2/3)^{[3]}`$ | 14 | $2C(8)+24$ | 80 |
| $`1^{[14]}`$ | 14 | $C(14)$ | 91 |

Could a smaller sum work? In the [table for shifts from one fifth](inverse/nearcritical/finite-window.md)
the last possible exception is row 11.
The maximum stays at 78 from normalized sum 13 up to, but excluding,
14. At 14 it jumps to 91. All three lists therefore minimize the sum
for at least 79. The [tie classification](inverse/queries.md#all-minimizers-at-a-switch)
shows these are all of them. Only the last maximizes the score at that sum.

Keep 79 fixed and move $c$ even slightly. On the left the minimum is
$(19-11c)/\sqrt{2-c}$ and its list scores 80. On the right the minimum is
$14\sqrt{1-c}$ and its list scores 91. Only at the crossing does the
79-point list appear. A graph of the minimum alone would hide it.

**Try to get a fourth score.** This is impossible at every positive
rational shift. Now take the smaller root of $19-30264c+5040c^2=0$.
The targets from 15,263 through 15,400 all require the same sum.
At that sum exactly four of those 138 targets can be attained.

| Score | 15,263 | 15,264 | 15,265 | 15,400 |
|:---|---:|---:|---:|---:|
| Number of lists | 5 | 3 | 1 | 1 |

[Four is the limit](inverse/sharp/four-hits.md). The first three
scores must include the first two targets and one of the next two.
[Every allowed pattern](inverse/sharp/four-hits-gaps.md) occurs
infinitely often. Four consecutive scores first occur at 3,831,673,120.

## What inversion preserves

Allowing $\sum x_i\le t$ gives the same maximum. Add any unused sum to
one coordinate. The score cannot decrease. For an integer target one
can prescribe nonnegative integer requirements on pairs with total
$M$, discard isolated vertices and solve the resulting closed product
inequalities. There are only finitely many such records up to relabeling.
A feasible two-entry list bounds the search. This proves attainment of
the minimum. The [finite method](inverse/finite-method.md) makes the
argument constructive.

Consequently
```math
F_c(t)\ge M\quad\Longleftrightarrow\quad S_c(M)\le t .
```
At a jump from $A=F_c(t^-)$ to $B=F_c(t)$, the targets with minimum
$t$ are exactly $A+1,\ldots,B$. To recover the forward maximizers at
the jump, ask for the inverse minimizers at **$B$**. For a lower target
in that interval, retain only the lists scoring $B$. In the interior
of a plateau more lists can attain $B$ at a larger sum.

What if we insist on **exactly** $M$? The infimum still equals $S_c(M)$.
For a minimizing list, a small uniform decrease loses one point on
each pair whose product plus $c$ is a positive integer. It must take
the score below $M$. Perturb the coordinates instead by the factors
$\exp(\epsilon(2^{-i}-s))$, with $s$ increasing from 0 to 1. For small
$\epsilon$ the losses occur one at a time, since the sums
$2^{-i}+2^{-j}$ are distinct. Thus exact scores approach the same sum.
An actual minimum exists precisely when one of the original minimizers
scores $M$. See the [perturbation proof](inverse/tailopt/exact-targets.md).

## One function for 16,500 targets

Now ask for a much stronger coincidence. Can distinct targets
have the same minimum sum **at every shift**?
They can. The functions for 79 and 80 agree everywhere, even
though their sets of lists differ at $1/5$.
For a larger example take every target from
$2\,940\,013\,377\,868\,492\,853$ through
$2\,940\,013\,377\,868\,509\,352$. One [six-piece function](inverse/common.md)
works for the entire interval. Only the endpoints can be hit
exactly at a positive shift, even if it may depend on the target.

To find the last target sharing a function, take the highest
score on each open piece and then the **smallest** of those scores.
To find the first, [at most three shifts](inverse/sharp/three-shifts.md)
suffice. For the six-piece example these are the first, third
and fifth switches. Both endpoints use the same curve calculation.
Through $X$ the number of
[distinct functions](inverse/sharp/common-count.md) is
```math
  1.091412028870\ldots X^{3/4}
  -0.00725900571564\ldots\sqrt X\log X+O(\sqrt X).
```
Keeping all minimum-sum lists at every positive shift can split a
common interval into at most three parts. An interval containing
at least five targets has no interior exact hit at any positive shift.

The [last interval in each triangular row](inverse/sharp/common-widths.md)
has length of order $\sqrt M$. Together these cover about 48.87%
of targets. Among all **other** completed intervals through $X$
the [record length](inverse/sharp/common-records.md) is
```math
 R(X)=\sqrt{6\sqrt2-3\sqrt3}\,(2X)^{1/4}+O_\epsilon(X^{1/12+\epsilon}).
```
On a set of density one the record falls short of its leading
term by $X^{1/12+o(1)}$. The proof reduces close records to
simultaneous approximation of $1/\sqrt3$ and $\sqrt{2/3}$.

**How does one ordinary interval split?** The minimum at zero is
$1393/\sqrt2$ throughout $484\,221\le M\le484\,416$. Requiring
equality at every shift divides those 196 targets into **14**
intervals. Going down from the top their lengths are
$1,3,5,\ldots,27$. The endpoints are $696^2-r^2$ for $0\le r\le13$.
[Odd and even lengths](inverse/sharp/square-steps.md) occur in
arbitrarily long runs. Allowing the final interval to be cut short,
the two formulas account for about **33.27%** of all targets.

## How many values does the maximum need?

In all three lists for 79 we used at most two distinct values.
Suppose we impose that restriction at every sum, with no limit on
multiplicities. How much can we lose?

At $c=1/1000$ and $t=(154-30c)/\sqrt{6-c}$ the answers are

| Distinct positive values allowed | 2 | 3 | 4 | Unrestricted |
|:---|---:|---:|---:|---:|
| Maximum | 1,896 | 1,897 | 1,899 | 1,899 |

The fourth value buys **two** points. These are the largest possible
losses for two and three values at any shift, and 1,899 is the
[first maximum](forward/first-four-values.md) where either occurs.
For $c=0$ the sharp losses are smaller by one. With one value the
loss is unbounded even at zero shift. [Proof and constructions](forward/few-values.md).

There is an arithmetic restriction on the middle column. For three
values to lose two points, the unrestricted maximum must be
$3R^2+R-1$ for some positive integer $R$. Here $R=25$. A
[positive fraction](forward/few-values-density.md) of all $R$ work
for a suitable choice of shift and sum.

Now fix a target and ask how many distinct values are necessary to
minimize the sum. This count can go **down, then up** as the shift
increases. Put $M=2\,940\,013\,377\,875\,652\,441$.

| $10^{12}c$ | 30 | 34 | 40 | 70 | 110 | 120 |
|:---|---:|---:|---:|---:|---:|---:|
| Least number of values at $M$ | 3 | 2 | 4 | 2 | 2 | 1 |
| At $M-1$ | 2 | 2 | 2 | 2 | 2 | 1 |

The same six main labels win in the same order. At two of them the
one extra point forces a change of small entries. Among targets up
to $X$ where two values fail for some positive shift, the proportion
where even three fail for some positive shift tends to **99.14%**
to two decimal places. See [the two factorizations and counting law](inverse/required-values.md).

## A row of the staircase

Use the normalization
```math
T=\frac{t}{\sqrt{1-c}}=k+u,\quad k=\lfloor T\rfloor,\quad
0\le u\lt1,\qquad
\widehat F_c(T)=F_c(\sqrt{1-c}\,T).
```
A pair earns at least $j\ge1$ when $`y_i y_j\ge a_j`$, where
$a_j=(j-c)/(1-c)$. Write $`Q_j=\sqrt{a_j}`$, also denoted by $z_j$
in the forward proofs. In particular $a_1=1$, so $k$ ones score $C(k)$.

Here is a useful upper bound. When the score is positive, draw two
distinct indices successively with probabilities proportional to the
remaining coordinates. For a scoring pair the sum of the coordinates
is at least 2. Its probability in either order combined is
```math
\frac{y_i y_j}{T}\left(\frac1{T-y_i}+\frac1{T-y_j}\right)
\ge\frac{2y_i y_j}{T(T-1)}
\ge\frac{2\lfloor(1-c)y_i y_j+c\rfloor}{T(T-1)}.
```
Summing bounds the score by $T(T-1)/2$. At integer $T=k\ge2$ equality
forces every positive pair to be scoring and both entries on each such
pair to be one. Thus the row begins with a unique maximizing list.

For the inverse formula choose $k$ by $C(k)\lt M\le C(k+1)$.
The normalized minimum lies in $`(k,k+1]`$. At its **right** endpoint
the forward formula uses the next row. This is exactly what happens at 79.

## Why the second extra point survives

In row $k$, four copies of $Q_5$ can replace eight ones. They give
$6\cdot5=30$ points in place of $C(8)=28$ and have the same total score
against each remaining one. The construction works within the row
when $4Q_5-8\lt1$, or $c\lt1/65$.

At $c=1/65$ replace **four** ones by $`(Q_2,Q_2,a_3/Q_2)`$.
The internal scores are $2,3,3$, again a gain of two. The scores
against another one are $1,1,2$. The normalized sum of the triple is
$113/(2\sqrt{129})=4.9745476\ldots\lt5$. This answers the first
question that motivated the extension.

**Stable value theorem.** For $k\ge5$ and $ck\ge6-2\sqrt2$,
simultaneously for all $0\le u\lt1$,
```math
\begin{aligned}
 \widehat F_c(k+u)&=C(k)+\mathbf1_{\{u\ge\tau_1\}}+\mathbf1_{\{u\ge\tau_2\}},\\
 \tau_1&=\min(2Q_2-2,\ 2Q_5+a_3/Q_5-5),\\
 \tau_2&=\min(4Q_5-8,\ 2Q_2+a_3/Q_2-4).
\end{aligned}
```
The four terms come from replacing respectively 2, 5, 8 or 4 ones.
The [tail proof](forward/01-stable.md) excludes any further improvement.
The [second threshold](forward/00-second.md) and the
[sharp uniform bound](inverse/nearcritical/sharp-uniform-bound.md)
also have separate proofs.

Put $c_1=1/5$ and $c_2=(33-5\sqrt{41})/32=0.0307618379\ldots$.
The two readings of a late row now give different endpoint conventions.

| Question in a sufficiently late row | Answer |
|:---|:---|
| Does the $`j`$th extra point appear **before** $k+1$, for $j=1,2$? | Exactly when $c\lt c_j$. |
| Can a minimizer for $C(k)+j$ score that target **exactly**? | Exactly when $c\le c_j$. |
| Which other target in $`(C(k),C(k+1)]`$ can be hit exactly? | Only $C(k+1)$. |

At equality the new list costs exactly $k+1$. It still minimizes for
its target, while $k+1$ ones already score $C(k+1)$. The
[stable equality cases](inverse/tailopt/exact-targets.md) prove
exhaustiveness. At each fixed $c$ the number of targets up to $X$
with an exact minimum is therefore
```math
(1+\mathbf1_{\{c\le c_1\}}+\mathbf1_{\{c\le c_2\}})\sqrt{2X}+O_c(1).
```

## Computing either direction at any size

**Start with the original problem.** At zero shift the same
[six-row table](forward/six-rows.md) gives both $F_0(t)$ and $S_0(M)$.
In row $d$ the baseline and its three possible increments are
```math
 H_d(p)=\left\lfloor\frac{(2p-d)^2}{8d}\right\rfloor,
 \qquad H_d(p)+1,\ H_d(p)+2,\ H_d(p)+3 .
```
For the maximum, use $p=\lfloor t\sqrt d\rfloor$ and check how many
thresholds the fractional part reaches. For the minimum, use
$p=\lfloor(d+\sqrt{8dM-1})/2\rfloor$ and read the threshold for
the required increment. The earlier count of 53 families concerns
the descriptions of the lists.

**With a shift.** The [direct rule](forward/six-roots.md) uses
the same six rows. For rational $c$ and $t^2$, at most **six integer
square roots** give the maximum. For intuition, choose a
number $`d\in\{1,2,3,5,6,7\}`$ and use any counts of
```math
\sqrt{d-c},\qquad\frac{1-c}{\sqrt{d-c}}.
```
Let $b$ be the best score with these choices within sum $t$.
For $d\ge2$ we just maximize $dC(n)+nm$ in the two counts.
The [six-pair bound](inverse/six-pairs.md) leaves only four answers
$b,b+1,b+2,b+3$. Compare $S_c(b+2)$ with $t$, then try $b+1$ or
$b+3$ according to the outcome. At $t=28.72,c=1/65$ the pairs give
380. The two comparisons rule out 382 and allow 381.

In reverse, using only these pairs raises the minimum by strictly
less than $(\sqrt2-\sqrt5/2)\sqrt{1-c}$. The coefficient cannot be
improved. [The sharp bound](inverse/pair-error.md) and
[the distribution of errors](inverse/pair-frequencies.md) explain
why a uniform error bound and a typical error look so different.

For the **exact** inverse value, compute one cost per label and
apply [a short correction rule](inverse/compact.md). For rational $c$
[at most ten integer square roots](inverse/roots.md) determine
the minimum and the last target at this sum. The calculator uses
at most sixteen for [both endpoints](forward/plateau.md), or just
five at zero shift. [Four higher-precision roots](forward/four-roots.md)
suffice for the maximum at rational $t$. With the same idea the two
endpoints together take at most ten roots. At fixed $M$ the roots
can be reused for **every** rational shift.
Only $O(\sqrt X)$ of the first $X$ targets can require
the additional tests, even when the shift is chosen separately
for each target. This counts arithmetic operations. The number of
families needed to describe the lists is a different quantity.

When the shift varies, [`prepare(M)`](inverse/prepare.md) computes
indices and lengths once. The limiting mean is **2.91905** integer
square roots per target. Each further rational shift takes no new
roots for the minimum and the last score. To get the entire function,
compare the [tangents to the squared costs](inverse/sharp/tangent.md).
For all but $O(\sqrt X)$ targets through $X$, this gives rational
isolating intervals for the exact switches without general polynomial
subdivision. For the remaining large targets the [order of winners](inverse/queries.md#follow-the-winners-in-order)
reduces the calculation to at most eleven pair intersections
and a known ending.

### Underlying formulas

**Given $t$.** The [direct forward proof](forward/19-main.md) works
for $k\ge45$ at every positive shift. Take the greatest feasible score
among the stable construction, five integer-label tests with
$d=2,3,5,6,7$, and 28 fixed lists with as many copies of their main
entry as fit. At each $d$ only two adjacent total labels need testing,
starting at $\lfloor dT/Q_d\rfloor$. The proof uses local estimates
from the original problem, independently of the full inverse
classification. The [all-row calculation](forward/08-effective.md)
uses the inverse result for the remaining cases.

**Given $M$.** The [inverse theorem](inverse/all-targets.md) covers
every $M\ge1$ and all real $0\lt c\lt1$. The first 66 targets have
short tables. After that there are at most seven tests. One can take
the minimum of up to three expressions within label 1. Retain all
tied tests and all qualifying longest partitions in each winning integer
test. This gives every minimizing list, including those exceeding $M$.

For example, in original units
```math
S_c(381)=\min\left(15\sqrt{2-c}+\frac{17-4c}{\sqrt{5-c}},\
                      29\sqrt{1-c}\right).
```
One list has 15 entries $\sqrt{2-c}$, three $\sqrt{5-c}$ and one
$(2-c)/\sqrt{5-c}$. The other consists of 29 equal entries. At their
crossing, $c=0.0223671588171\ldots$, the lists tie and score 381 and
406. [See the comparison](inverse/all-targets.md#2-an-example-with-two-different-scores-at-the-crossing).

These formulas answer a single query with no large table of previous
targets. A separate [compressed jump table](forward/20-query.md) represents
an entire row. For $k=10^{50}+3$ and $c=10^{-50}$ it uses just 15 runs
for 8,377,146,292,161,310,153,071,730 jumps. The bound on the number
of arithmetic operations counts exact comparisons, roots and floors
as single operations. Bit lengths still matter.

## How many solutions?

There are three different finite counts even at a single target and
shift. The [sharp tie theorem](inverse/ties.md) gives all three bounds.

| Objects counted up to permutation and zeros | Sharp maximum |
|:---|---:|
| Minimum-sum lists scoring at least $M$ | 11 |
| Among these, lists scoring exactly $M$ | 8 |
| Minimum-sum lists when $`S_c(M)\lt S_c(M+1)`$ | 6 |

The sharp bounds fall to **9, 6, 5** for [rational shifts](inverse/sharp/rational-records.md).
In fact eleven lists can meet only at a cubic irrational. The first
such target is $2\,254\,595\,376\,659$. After subtracting the target
the eleven scores read
```math
0,0,0,0,0,0,\quad 1,1,1,\quad 2,\quad 2251 .
```
See the [first occurrences](inverse/sharp/first-records.md) for the
two crossing formulas and the proof of minimality.

The [frequency table](inverse/sharp/tie-frequencies.md) reveals a
second distinction. The number of targets up to $X$ at which some
positive shift gives at least ten minimizers grows like a constant
times $\sqrt X$. For eleven, [the count](inverse/sharp/record-density.md)
has order $X^{1/4}\log X$. A tie of four or more lasting over an
open interval comes from [one of 19 quadratic progressions](inverse/sharp/persistent-ties.md).

At $M=15263$ and $c=10^{-6}$ the nine minimizers split into five
scoring 15263, three scoring 15264 and one scoring 15265. Only the last
is a forward maximizer. Some of the nine use five distinct positive
values. Every such five-value minimizer admits a score improvement at
the same sum. In its label-6 representation replace digits $(1,4)$ by
$(2,3)$. Against each remaining digit the total is unchanged, while
the pair itself gains one. See the [exchange and its sharp consequences](inverse/sharp/coordinates.md#which-of-these-lists-also-maximize-the-score).

**How many coordinates?** If $K$ is least with $C(K)\ge M$, one can
always choose a minimizer with at most $K$ positive coordinates.
Every minimizer obeys this bound except a five-entry tie at $M=4$ for
$c\ge(2\sqrt2-1)/(2\sqrt2+1)$. Four distinct values always suffice for
one minimizer. Counting all ties raises this to five. Both bounds
are attained. [Coordinate theorem and examples](inverse/sharp/coordinates.md).

**How many families?** Fix $c$. A family supplies lists consisting
of a fixed finite multiset and copies of one or two fixed values,
with the indicated multiplicities allowed to vary independently.
A cover need only supply **one** minimizer per target. Equivalently,
it supplies a maximizer for each sum bound of positive maximum.

| Free multiplicities | $c=0$ | $c\downarrow0$ through positive shifts |
|:---|---:|:---|
| One | 53 | $\sim 8.26767654\ldots/\sqrt c$ |
| Two | 19 | Exactly 36 for all sufficiently small $c$ |

The [zero-shift proof](inverse/zero-shift.md) gives both minima in
the middle column. The [one-multiplicity asymptotic](inverse/plusone/family-count.md)
and [complete two-multiplicity count](inverse/closure.md) explain the
last column. For two free multiplicities all counts from 3 through 36
occur as the shift varies. The count even rises from 23 to 24 twice.
At $c=10^{-6}$, 35 families suffice for all targets through
76,952,194,971. The [next target](inverse/sharp/first-thirty-six.md)
forces 36, with a unique minimizer of 392,305 entries of three sizes.

### The price of the last three points

Allow a loss of at most $a$ points at every sum bound. We must
choose the families once for the given shift. Here are the
[sharp counts](inverse/additive.md) for any fixed allowance.

| Free multiplicities and shift | Exact | Loss 1 | Loss 2 | Loss at most $a\ge3$ |
|:---|---:|---:|---:|---:|
| One, $c=0$ | 53 | 33 | 27 | 24 |
| Two, $c=0$ | 19 | 11 | 7 | 6 |
| Two, sufficiently small $c\gt0$ | 36 | 15 | 9 | 6 |

For positive shifts the last line gives the sharp **uniform**
bounds as well. In particular, going from five to six families
reduces the worst loss from asymptotically $0.01167966\ldots/c$
to just three points. All 36 families are needed to recover the
last three points for every sufficiently small positive shift.

With one free multiplicity, the leading coefficient of $1/\sqrt c$
in the number of families drops from $8.267677$ to $6.170363$
to $5.027964$ at losses zero, one and two. It stays there for
every fixed higher allowance. For [growing losses](inverse/scaling/additive-families.md)
the answer has another change of scale near $1/\sqrt c$.

**Fix the number of families instead.** With one free multiplicity
and $K$ families the smallest worst loss is asymptotic to $D_K/c$
as $c\downarrow0$. The [eleven-point rule](inverse/scaling/family-staircase.md)
gives $D_K$ for every $K$. The first coefficient requiring a nested
square root occurs at $K=149,150$. For $K=2277$ through $2283$ all
seven coefficients are equal. Adding another family strictly improves
the coefficient for [37.42% of the integers](inverse/scaling/family-statistics.md).

[Fixed-size theorem](inverse/scaling/fixed-size.md) · [Why arbitrary real families cannot do better](inverse/scaling/fixed-size-lower.md) · [Numerical examples](reproduce.md#leading-error-at-a-fixed-number-of-families)

### A single integer for both counts

Given the target, use the length $L$ in every family. For instance
at label 2 put $p=1+\lceil2\sqrt M\rceil$. The two counts are
$p-L$ and $2L-p$. The score is $(p-L)(L-1)$ and the sum is
$(p-cL)/\sqrt{2-c}$. The same idea works in [all 36 families](inverse/by-length.md).
There are just two families in which the affine formula changes
direction. Choosing the highest score in a tie gives the last target
at this minimum sum in the same calculation.

What if a rule knows only the length? At $c=10^{-6}$ at least 264
different targets force different lists of length 1,500,002.
Even allowing arbitrary functions of length, the minimum number
of rules is asymptotic to $A_{\rm len}/\sqrt c$ with
$A_{\rm len}\approx0.70000777709$.
See [the limits of length parametrization](inverse/length-limits.md).

## When a single point changes every graph

At a fixed sum there may be infinitely many maximizing lists.
Record just the pair scores as a weighted graph, deleting isolated
vertices and identifying relabelings. For a maximum of $B$ there are
at most $2B$ nonisolated vertices. A fixed graph imposes only its
positive lower bounds $`x_ix_j\ge m_{ij}-c`$. An increase in any
pair score would contradict maximality.

For a fixed labeling the feasible set of each positive constraint is
convex, since $`x_j\ge(m_{ij}-c)/x_i`$ for $`x_i>0`$. Sorting fixes a
canonical matrix of pair scores. Indeed a larger entry has at least
the same weight against every other vertex. Hence sorting the coordinates
sorts their weighted degrees, and equal degrees force identical weights
to the other vertices.
Intersect the constraints with the order and sum conditions, padding
with zeros. Each matrix therefore gives a convex set. The sets are
disjoint, relatively closed among maximizers and finite in number,
so they are precisely the [connected components](forward/26-graphs.md).

At a jump a graph has only one realizing list up to order and zeros.
Otherwise the coordinatewise geometric mean of two aligned realizations
would meet every positive demand at a smaller sum. The six-list bound
at a right endpoint therefore gives **at most six optimal graphs at
any jump**. Within a plateau, additional graphs can enter.

| Normalized sum at $c=10^{-6}$ | Maximum score | Optimal graphs |
|---:|---:|---:|
| $`4\,000\,000`$ | $`7\,999\,998\,000\,000`$ | 1 |
| $`4\,000\,000.81377888`$ | $`7\,999\,998\,000\,000`$ | 741,335 |
| $`4\,000\,000.81377889`$ | $`7\,999\,998\,000\,001`$ | 1 |

The last increase is just $10^{-8}$ in normalized units. Every
previous graph falls one point short. The [calculation](inverse/sharp/coordinates.md#one-extra-point-eliminates-741335-graphs)
uses the [stable component tables](inverse/tailopt/stable-components.md).
Those tables apply to $k\ge10$, $ck\ge4$. Their peak over $u$ is
$(39/\sqrt5-167/10)/c+O(1)=0.74133022\ldots/c+O(1)$ as $c\downarrow0$.
This follows by adding the three variable counts just before the
first jump. See the [stable peak theorem](inverse/tailopt/component-peaks.md).

### Five values between two jumps

The five-value exchange above concerns lists that minimize the sum for
a **score**. Minimize the sum for a **particular graph** instead.
At $c=10^{-6}$ write $z=Q_2$. The three sums below are normalized.

| Sum, approximately | Maximum | What enters |
|---:|---:|:---|
| 342.7713319708 | 58,323 | The unique first list, with three distinct positive values |
| 342.8879493221 | 58,323 | A graph whose least-sum realization uses five values |
| 342.9282556425 | 58,325 | The next jump, skipping 58,324 |

The [exact endpoints](forward/28-two.md#5-a-five-coordinate-example-adjacent-to-the-first-missing-score)
are $`237z+3Q_5+a_2/Q_5`$ and $233z+6Q_5$. Between them take 238
copies of $z$ and the four coordinates
```math
(r,v,w,h)=\left(1/z,\ a_3^2/(a_4z),\ a_4z/a_3,\ a_3/z\right).
```
Each $z$ scores $1,2,2,3$ against the four. Their six mutual scores
are $1,1,1,3,3,4$ in lexicographic order. Thus the total is
$2C(238)+238\cdot8+13=58323$.

Here is a direct proof that this graph needs all five values at its
own minimum. Give the tight edges $vw,wh$ weights $v,w-v$ respectively.
Join each $z$ to $r,h$ with weights $r/238,(h-w+v)/238$. Give each
edge of the 238-clique weight $(z-(r+h-w+v)/238)/237$. These weights
are positive and their sum at each vertex is its displayed coordinate.
For any other realization divide each new entry by the displayed one.
On every weighted edge the two ratios have product at least one, hence
sum at least two. Multiply by the edge weights and add. This bounds
the new total below by the displayed total, with equality only if every
ratio is one. The [finite check](forward/graph_templates.py) verifies
all pair scores and both neighboring jumps.

The [graphwise five-value theorem](forward/28-lists.md) is uniform in
$c,u$ for all sufficiently large $k$. Every graph then has a unique
least-sum list with at most five distinct positive values. Five occur
only in the ordinary columns for labels 2, 3 and 7. There is no stated
numerical starting row for this sharper conclusion. The finite example
above has its own proof.

### Stable rows and the global peak

The value and all its maximizing graphs can stabilize at different
times. Let $k_0$ be the first row from which the value formula holds
for every $u$, and $k_{\rm gr}$ the first from which every maximizing
graph has a realization from the stable classification. At $c=0.04987$
they are 58 and 63. Both are asymptotic to $(6-2\sqrt2)/c$ as
$c\downarrow0$. The set of limit points of $`\sqrt c\,(k_{\rm gr}-k_0)`$
is exactly $`\{0\}\cup[\sqrt2-1,2+\sqrt2]`$. See the [value criterion](forward/05-inversion.md),
[graph criterion](forward/03-graph-onset.md) and [gap theorem](forward/03-graphs.md).

Maximizing over **every** row gives a different leading constant.
Set $s=13/\sqrt5-5$ and $\lambda_0=8(s-1/2)/3$. The
[global peak theorem](forward/27-peak.md) gives
```math
G(c)=\max_{k,u}\mathcal N_c(k,u)
    =\frac{\lambda_0+s-7/10}{c}+O(1)
    =\frac{0.9505147188\ldots}{c}+O(1),
```
where $\mathcal N_c(k,u)$ counts optimal graphs. For sufficiently small
$c$ the peak occurs at $k=\lambda_0/c+O(1)$, $u=s+O(c)$, with no gain
above $C(k)$. This is well before the last exceptional row. The
argument gives no numerical cutoff for this asymptotic statement.

**A finite lower bound.** Keep $c=10^{-6}$ and $u=0.81377888$, but
change $k$ from 4,000,000 to 836,742. There are now **at least 950,521**
optimal graphs. For a direct count put $d=c/(1-c)$ and $z=Q_4$.
For $i=0,1$, take $m$ copies of $z$, $k-2m-i$ copies of $a_2/z$,
and one copy of $a_{2i+1}/z$. The sum is
```math
\frac{k a_2+1+(m+i)d}{z}.
```
This increases with $m$ and is at most $k+u$ even at
$m=\lfloor(k-i)/2\rfloor$. The graph has a clique of $m$ large
vertices, ordinary pair scores $4,2,1$ within and between the first
two groups, and scores $2i+1,i$ from the extra vertex to the two groups.
Summing gives $C(k)$, the actual maximum. The positive ranges of $m$
give 418,371 and 418,370 graphs. A third family contributes 113,777
graphs, and three fixed graphs make up the remainder. See the
[disjointness and feasibility proof](forward/27-peak.md#7-exact-price-tests-and-a-finite-example).
At $u=0.81377889$ none of these graphs maximizes. The count 950,521
is a verified lower bound at this shift. The exact count of 741,335
above concerns a different row.

The [graph classification](forward/26-graphs.md) gives a finite procedure
in every row and an explicit reduction for $k\ge10^{12}$. Only
[five families](forward/26-mixed.md) can contribute unbounded counts at
a single sum. In the ordinary columns for labels $2,3,5,6,7$, the
eventual tables give respectively 32, 39, 63, 41 and 47 tail graphs.
These 222 possibilities are counted across columns and sums under
their limiting hypotheses. They do not bound the total number of
graphs at one sum. See [the scope of the tables](proofs.md).

## The transition to zero

Three experiments give markedly different answers.

**Hold the total fixed.** For fixed original $t$, $`F_c(t)=F_0(t)`$
for all sufficiently small positive shifts. For a fixed noninteger
normalized $T$, the right limit instead equals
$`F_0(T^-)+\mathbf1_{\{T=2\sqrt2\}}`$. The [comparison](forward/07-discrepancy.md)
also explains why a growing sum can behave differently.

**Let the total grow.** At $c=1/65$, row 202 gains three points and
row 203 begins the stable regime. At $c=10^{-36}$ the last exceptional
row has [more than a billion jumps](inverse/last-staircase.md) before
the two-jump regime begins. For fixed $(\sqrt2-1)/2\lt u\lt1$ the
largest excess over $C(k)$, as $k$ varies, is asymptotic to
$(u-(\sqrt2-1)/2)^2/c$. Its [location](forward/12-peak.md) is about
halfway to the last exception for that $u$.

**Hold a positive target fixed.** The [minimum in original units](inverse/sharp/curvature.md)
is strictly decreasing and strictly concave for $0\lt c\lt1$. Dividing by
$\sqrt{1-c}$ gives a nondecreasing function, since all normalized
positive thresholds are nondecreasing. The original minimum has at most
[nine analytic pieces](inverse/sharp/pieces.md), with switches of
[degree at most 16](inverse/sharp/degrees.md). Both bounds are sharp.
For $`M>66`$ the winning labels descend through a subsequence of
$7,6,5,4,3,2,1$ ending in 1. [All 64 paths occur infinitely often](inverse/sharp/all-paths.md).
Target 213 has one additional path starting at its exceptional list.
The [32 typical paths](inverse/plusone/inverse-switches.md) omit
label 4. They suffice on a set of targets of natural density one.

**Where should we look for each path?** Write $M=C(k)+j$.
Among rows $k\ge12$, position 1 has 15 possible paths, position 2
has 61, and [positions 2, 3 and 5 together](inverse/sharp/positions.md)
give every path, including the exception at 213. Position 5 supplies
the pure path just once, at $M=158$. The [path probability formula](inverse/sharp/path-law.md)
gives every limiting frequency. Under uniform sampling of all targets,
**96.90%** have at most one change of label in the limit.

**How early can the changes happen?** The earliest $m$-th change
among targets through $X$ is [of order $X^{-(m+1)/(2m)+o(1)}$](inverse/sharp/early-switches.md)
for $1\le m\le5$. In particular all five changes can happen
arbitrarily close to zero on the scale $kc$. With a sixth change,
the [least limiting span](inverse/sharp/seven-window.md) on this scale
is $0.1006262188\ldots$. The proof includes exact examples of both
behaviors.

**Can three consecutive targets change by $c=1/(8M)$?**
Let $\tau_1(M)$ be the first change of label. Among $M\gt66$
the first 242 targets with $M\tau_1(M)\le1/8$ appear as 238
singletons and two pairs. The next qualifying target starts
[a run of length about $5.37\times10^{702}$](inverse/sharp/critical.md).
Every one changes from 7 to 3. The interval comes from
$7q^2-3p^2=1$. The other digit equation at this threshold,
$5q^2-p^2=1$, can contribute at most the last target of a
sufficiently large interval.

For fixed rational $h\gt0$ the [interval formula](inverse/sharp/critical-count.md)
finds **all** runs satisfying $M\tau_1(M)\le h$ through $X$ in
$O_h(\log(2X))$ integer arithmetic operations, including square
roots. For $h\lt1/3$ the [gaps between runs](inverse/sharp/critical-gaps.md)
eventually exceed $M^{1-\epsilon}$ for every fixed $\epsilon\gt0$.

## When the labels go down, what happens to the scores?

At $M=2\,940\,013\,377\,868\,499\,602$ increase the shift through
the following six values. Each minimum-sum list is unique.
The label $d$ gives its largest entry $\sqrt{d-c}$.

| $10^{12}c$ | 30 | 34 | 40 | 70 | 110 | 120 |
|:---|---:|---:|---:|---:|---:|---:|
| Label | 7 | 6 | 5 | 3 | 2 | 1 |
| Points above $M$ | 33,650 | 23,438 | 13,979 | 11,408 | 9,750 | 2,351,796,674 |

The score falls four times in succession. At the very same shifts,
changing the target can give [all 120 orders](inverse/sharp/score-windows.md)
of the first five scores. [Two successive roundings](inverse/sharp/score-law.md)
explain why every order occurs with positive density. The first picks
the index in each row, the second fixes the two multiplicities.
The second rounding also leaves a measurable trace in the
[location of each switch](inverse/sharp/switch-fluctuations.md).

For example condition on a typical path and a strict order of the
scores before the final piece. In each of these pieces the limiting
chance that the two multiplicities are coprime is $6/\pi^2$,
independently across pieces. The actual score is divisible by 3
with limiting probability $5/9$. Its excess over the target is
divisible by 3 with probability $1/3$. [Arithmetic of the scores](inverse/sharp/score-arithmetic.md).

Increase the target by one. When the function changes, typically
one or two switches move. Sometimes **all five move** in alternating
directions. Even the motion of a single switch has structure.
On short intervals the [limiting sequence of moves](inverse/sharp/switch-motion.md)
between two nonpure labels, grouped by baseline, has exactly
$n+1$ different strings of length $n$.

## Exact scores become rare

Let $E_M$ be the set of positive shifts below one where at least one
minimizer scores exactly $M$. It has at most [three connected components](inverse/sharp/exact-components.md),
including singletons. Only 22, 46 and 79 have an isolated component,
always at $1/5$. At 46 and 79 this is the entire set.

The contrast with zero shift is sharp. With $c=0$, all but $O(\sqrt X)$
targets through $X$ admit an exact minimum. Every missed target remains
missed at **every** positive shift below one. The first is 58,324. In fact
```math
S_c(58324)=S_c(58325)
=\min\{233\sqrt{2-c}+6\sqrt{5-c},\ 343\sqrt{1-c}\}.
```
Equality of the minima by itself would allow an exact tie. The
[exclusion proof](forward/23-zero.md) also rules out such a tie at 58,324.

Even allowing a separate positive shift for each target, the count is
```math
\#\{M\le X:E_M\ne\varnothing\}
=K_* X^{3/4}-C_*\sqrt X\log X+O(\sqrt X),
```
where $`K_*=1.450567136886\ldots`$ and $`C_*=0.00762451383437\ldots`$.
The [leading term](inverse/sharp/exact-density.md) counts contributions
of winning labels. The [logarithmic correction](forward/24-count.md)
removes double counting. Two labels hitting a target need not give two
components of $E_M$. An inexact interval has to separate the two hits.

For a different count, in row 58,614 with $c=58614^{-2}$ the maximum
rises 245 times in the open row. Of these jumps, 242 skip at least one
integer. Yet 389 targets strictly between the adjacent triangular numbers
have an exact minimum. Several scores can share the same minimum sum,
and the upper endpoint can also contribute. [Counting rule](forward/20-hits.md).

Counting **four-score plateaus** instead gives a different scale.
The number of possible first targets through $X$ is asymptotic to
$0.02560552649\ldots\sqrt X$. Nevertheless [the intervals they cover](inverse/sharp/four-hits-overlap.md)
have density $0.00938447017\ldots$. The [degree of the shift](inverse/sharp/four-hits-density.md)
explains this difference. Typically the last score is a distance
of order $\sqrt M$ away at a quadratic shift and $M^{1/4}$ away at
a cubic shift. A shift producing two such intervals forces the
[ratio of the two minima](inverse/sharp/four-hits-shifts.md) to be $6:5$.

## Open questions

The following questions concern distributions or the fine structure of
ties. The exact formulas for individual sums and targets do not require
answers to them.

1. **How many targets have three separated intervals of exact attainment?**
   For $N_3(X)$ the [construction](forward/25-products.md) and
   [upper bound](forward/25-grouped.md) give
   $`X^{1/4}(\log X)^4\ll N_3(X)\ll_\epsilon X^{15/32+\epsilon}`$.
   The [first two positions in a row](forward/25-two.md) behave differently.
   $C(k)+1$ never gives three components. The count from $C(k)+2$ alone
   is asymptotic to $0.00000176246919966\ldots X^{1/4}\log X$.
2. **Which correction occurs when the third main value first becomes
   necessary?** The [second-order boundary](forward/16-boundary.md)
   leaves a choice between two limiting constants on specified Pell
   sequences. A distribution law for arbitrary rows does not decide it.
3. **Does the largest jump inside a row have bounded additive error?**
   Its leading term over all rows is $(3-\sqrt2)/\sqrt c$. The
   [jump-height theorem](forward/22-height.md) reduces bounded error to
   positivity of $`\liminf_{q\to\infty}q\min_{\pm}\{q\sqrt2\pm\sqrt3\}`$,
   with braces denoting fractional parts.
4. **How high can the bounded correction to the graph peak rise?**
   [Pell rows](forward/27-pell.md) raise the upper limit above the
   generic range. The [limit-point analysis](forward/27-cluster.md)
   and [sparsity bound](forward/27-determinant.md) leave open the
   exact upper limit and whether the extra ties occur infinitely often.
5. **How close do the longest common plateaus come to their leading term?**
   The [exceptional count](inverse/sharp/common-records.md) gives a
   power law for every tolerance $X^\gamma$ with $0\lt\gamma\lt1/12$.
   Is the difference bounded along an infinite subsequence?
   Does it have a limiting distribution on the scale $X^{1/12}$?
6. **Do the long runs at $1/8$ recur infinitely often?** For
   $M\tau_1(M)\le h$ the [count through $X$](inverse/sharp/early-switches.md#3-exactly-at-the-first-critical-scale)
   is $O_h(\log(2X))$ below $1/8$ and $\Theta_h(\sqrt X)$ above
   $1/2$. At $1/8$ the question reduces to
   [four explicit fractional-part inequalities](inverse/sharp/critical.md#4-one-recurrence-and-four-fractional-parts)
   along a single recurrence. Infinitely many visits would give
   runs of length $M^{1/2-o(1)}$. With only finitely many visits
   the logarithmic upper bound persists. More generally the
   [threshold for growth beyond this bound](inverse/sharp/critical-thresholds.md)
   can only be $1/8$, $1/5$, $1/4$, $1/3$ or $1/2$. Which is it?

[Proof guide and dependencies](proofs.md) · [Reproduction guide](reproduce.md) · [Home](README.md)
