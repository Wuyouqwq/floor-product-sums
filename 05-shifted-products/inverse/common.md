# When do two targets have the same answer at every shift?

For a positive integer $M$ let $G_M$ be the **entire function**
```math
 G_M(c)=S_c(M)=\min\left\{\sum_i x_i:
     \sum_{i\lt j}\lfloor x_i x_j+c\rfloor\ge M\right\},
 \quad 0\le c\lt1 .
```
All lists are finite and nonnegative, with arbitrary length.
Ignore zeros and permutation. Call a maximal interval of targets
$[L,J]$ with identical functions a **common plateau**.
It is the intersection of the [individual plateaus](../forward/plateau.md)
at all shifts. It fits in a single triangular row.

**Example.** For every shift, **16,500 consecutive targets**
have exactly the same minimum, with the same six formulas and
the same five switches. The endpoints are
```math
 L=2\,940\,013\,377\,868\,492\,853,\qquad
 J=2\,940\,013\,377\,868\,509\,352 .
```
Even allowing each target to choose its own positive shift, only
$L$ and $J$ can be hit exactly at the minimum. Here is how to check
the example, using the target with [four successive score drops](sharp/score-law.md).
Run from [this directory](README.md).

~~~powershell
python -B -X utf8 curves.py 2940013377868499602 --shared
python -B -X utf8 curves.py 15264 --shared --ties
~~~

**Theorem.** Over all positive shifts together, the possible exact
scores within a common plateau are among
```math
 \boxed{\{L,\ L+1,\ J\}.}
```
The last score always occurs. If $L+1$ is a genuine interior hit
then **all three** occur, and $J=L+2$ or $J=L+3$. In particular
a common plateau with five or more targets has **no interior hits**.
The first three-score examples start at 15,263 and 15,765,
respectively. This differs from the [four possible scores](sharp/four-hits.md)
on a plateau for just one shift.

| Common plateau | Exact for some positive shift | What happens at a particular shift |
|:---|:---|:---|
| 46–48 | 46, 48 | Only $c=1/5$ hits 46 |
| 79–80 | 79, 80 | At $1/5$ the individual plateau extends to 91 |
| 15,263–15,265 | 15,263, 15,264, 15,265 | At a quadratic shift the individual plateau extends to 15,400 |
| 15,765–15,768 | 15,765, 15,766, 15,768 | The third target is missed at every positive shift |
| 58,324–58,325 | 58,325 | The first target is [missed even at zero](../forward/23-zero.md) |

[How many different functions?](sharp/common-count.md) · [How wide are these intervals?](sharp/common-widths.md)
See also [196 targets splitting into 14 odd lengths](sharp/square-steps.md).

## 1. One pass gives the last target

Take any $M$. On each open piece $I$ of the
[minimum-sum formula](queries.md) take the **largest** actual score $B_I$
of its minimizers. Put
```math
 \boxed{\quad J(M)=\min_I B_I .\quad}                         \tag{1}
```
This is the greatest $N$ such that $G_N=G_M$. All the lists
for each $M\le N\le J(M)$ at each positive shift are recovered
from the lists for $M$ by retaining scores at least $N$.

Indeed the scores are constant on each piece. An equal minimum
for $N\ge M$ at a given shift is equivalent to the existence of
an $M$-minimizer scoring at least $N$. At a switch the neighboring
lists persist. At zero use continuity from the right. For example
in normalized units with $x_i=\sqrt{1-c}\,y_i$ the pair scores
are $\lfloor(1-c)y_i y_j+c\rfloor\le\lfloor y_i y_j\rfloor$.
An ordinary minimizer in original units is still feasible after
adding $c$. These two observations squeeze $S_c(M)$ between
$\sqrt{1-c}\,S_0(M)$ and $S_0(M)$.
Conversely a piece realizing (1) excludes every larger $N$.
This also proves attainment of the last score.

The [implementation](curves.py) uses `shared_end(M)` for (1).
To list all formulas on an interval use

~~~python
from curves import shared_blocks, lists_at
for a, b, prices, switches in shared_blocks(15263, 15268):
    print(a, b, [max(s for s, _ in lists_at(a, p)) for p in prices])
~~~

The intervals are clipped to the requested range. For lists at a
switch pass both neighboring prices to `lists_at`. Thus one curve
calculation per interval gives the complete answer, even when the
sets of lists change. For a single target `shared_block(M)` returns
$L,J$ and the sorted exact hits for positive shifts.

**The first target needs at most three shifts.** Calculate the
curve once. [The three-shift rule](sharp/three-shifts.md) selects
up to three positions from zero and its switches for all targets
past the first two positions in each row. Take the largest of
the individual left endpoints there and the known lower bound
from the row. This gives $L$ exactly. For the six pieces in the
example above, take switches 1, 3 and 5.
Run `shared_start(M)` in [curves.py](curves.py) for $L$ alone.

**A check using only rational shifts.** An alternative with a
simple independent test is to propose $m\le M$ and use (1).
It belongs to the common plateau exactly when $J(m)\ge M$.
Start at the maximum of the individual left endpoints at zero
and at one rational interior point per open piece of $G_M$.
It is a lower bound for $L$. If it passes the test it is exact.
Otherwise skip to $J(m)+1$ and use binary search, by pointwise
monotonicity. This alternative takes $O(\log(2M))$ curve
calculations in the worst case. Section 3 gives another
bounded-size algebraic method.

The check matters. At $M=107$ one can sample $0,1/10,1/2$ and
obtain 106 as the lower bound. Target 106 has an extra piece
between shifts $0.133876\ldots$ and $1/5$, so it cannot be
included. The true interval is $[107,108]$.

In fact **at most two curve calculations** suffice outside
$O(X^{3/4})$ targets through $X$, in addition to the bounded
number of individual plateau queries. Here is a proof with
a uniform exceptional set.

* In a triangular row $k$, remove targets within $C\sqrt k$
  of either end or of any $H_i(p)$ for $i=2,3,5,6,7$. Take
  a sufficiently large absolute constant $C$. There are
  $O(\sqrt k)$ such targets, since each index is $\sqrt i\,k+O(1)$.
  On the remaining windows of radius $C\sqrt k/2$ around a target,
  every first digit index stays fixed, no short corrections apply,
  and the digit remainders exceed 13 for large $k$.
* On $K\le k\lt2K$ remove also the rows where, for any of these
  boundedly many index choices, the line comparison is within
  $C'/\sqrt K$ of a crossing degeneracy. Use the lines with
  intercepts $p_i/\sqrt i-k$ and slopes $(1-1/i)/2$, including
  the constant line at 1. Test pair crossings against each
  other and against 0 and 4. In the five fractional parts
  $\{k\sqrt i\}$ these are strips with fixed nonzero algebraic
  normals. By the [algebraic box and polytope estimate](../forward/24-count.md#2-an-algebraic-polytope-estimate)
  only $O(\sqrt K)$ rows are lost, costing $O(K^{3/2})$ targets.
* Elsewhere the same labels win throughout the window by the
  uniform value and derivative approximation on $0\le kc\le4$
  in the [single-mark count](../forward/24-count.md), Section 3.
  Choose $C'$ large enough for those errors. If only the pure row
  wins, the ordinary left endpoint is already correct.
  Otherwise the left endpoint $L$ is in the window, by the
  [uniform width bound](sharp/common-widths.md#2-a-uniform-bound-for-every-other-interval).
  Just below $L$ at least one winning label has strictly cheaper
  price than at $M$, since the same labels suffice for both
  functions. Its index is fixed and its length is larger, so
  it is cheaper at **every** positive shift on its piece for
  $M$. The sampled point there therefore gives left endpoint
  at least $L$. As all samples give lower bounds, this one is exact.

Summing the two exclusions up to $k=O(\sqrt X)$ proves the claim.
This argument also explains why the sampling rule works even
when a target is close to a change of multiplicity.

## 2. Why there is at most one interior score

Apply (1) at $L$. A positive-shift hit $N$ inside the interval must
come from an $L$-minimizer, since the minima agree. By the
[switch theorem](queries.md#all-minimizers-at-a-switch)
every isolated additional list scores exactly $L$.
On an open piece the top score is at least $J$.
An interior hit therefore needs **two distinct positive excesses**
over $L$ on one piece.

For $L\gt66$ the [excess table](sharp/score-range.md#1-counting-positive-excesses)
allows only $1,2$ or $1,3$. The
[three rows giving these exceptions](sharp/four-hits.md#1-three-ways-to-get-the-first-three-scores)
show that the first piece also scores $L$, and starts a new
plateau there. They give the first possible starts for each
shape. For 15,263 the open-piece maxima are 15,265 and 15,400.
For 15,765 they are 15,768, 15,776 and 15,931.
The small tables and the example above can be checked directly.

~~~python
from curves import shared_block, shared_blocks, lists_at
for a, b, prices, _ in shared_blocks(1, 66):
    assert all(len({s for s, _ in lists_at(a, p) if s > a}) <= 1
               for p in prices)
assert shared_block(15263) == (15263, 15265, (15263, 15264, 15265))
assert shared_block(15765) == (15765, 15768, (15765, 15766, 15768))
assert shared_block(2940013377868499602) == (
    2940013377868492853, 2940013377868509352,
    (2940013377868492853, 2940013377868509352))
~~~

Consequently, on any common plateau the full positive-shift
optimizer sets are constant from $L+2$ through $J$ whenever
that interval exists, and from $L+1$ through $J$ if there is
no interior hit. The two exceptional forms of three hits occur
[infinitely often](sharp/common-count.md#3-when-three-scores-survive).

## 3. The first target by bounded-degree comparisons

Here is a formula using only boundedly many algebraic extrema
and integer floors, if those operations are available. It also
gives a different way to see why an arbitrarily long interval
requires very little information. Put $T(c)=G_M(c)$ and
$C(k)\lt M\le C(k+1)$. Then
```math
 L=1+\max_{0\lt c\lt1} F_c(T(c)^-) .
```
The maximum exists since all values are integers in $[C(k),M-1]$.
It suffices to use positive shifts by continuity at zero.

Use the [six-root rule](../forward/six-roots.md) with strict comparisons
against $T(c)$ and initial score $C(k)$. The strict normalized
index is always $k$. The few bottom offers can be tested directly
for strict feasibility somewhere on each piece. For the other
rows we need only $kc\le4$. Indeed for $kc\gt4$ and $k\ge12$
the [uniform cutoff](nearcritical/line-ties.md) leaves just the
bottom and pure offers for every higher target in this row.
For $k\lt12$ allow the entire shift range.

For each $d=2,3,5,6,7$ let $s_d=\sqrt{d-c}$ and fix a possible
strict index $p=\lceil dT(c)/s_d\rceil-1$. Only boundedly many
integers occur. In fact
```math
 \sqrt d\,k(1-c)\lt dT(c)/s_d\le\sqrt d\,(k+1)
```
by the triangular thresholds. Split also at the constant shift
cutoffs in the forward formula. On a nonempty resulting set
the first digit score is fixed. For each short correction it
suffices to ask whether its sum is ever strictly below $T(c)$.
For $P=p+1$ take
```math
 W=\left\lceil\sup_c\frac{T(c)s_d-(1-c)P}{c}\right\rceil-1 .
```
This is exactly the largest permitted integer parameter, since
its comparison is strict. The quotient is bounded above by
$(d-1)P/d$ because $dT(c)\le P s_d$. The feasible partitions
at this index are nested as the parameter increases. Their pair
scores, or digit scores in the range allowing bonuses, are
independent of $c$. Thus the rule at this single $W$ suffices.
The possible small overestimate in that rule is below $C(k)$.

All tests here use univariate algebraic functions of bounded
degree on boundedly many intervals or points. To compute a
supremum take one-sided limits, included values and stationary
values, allowing a constant branch. Sign tests before squaring
discard extraneous roots. The operation count concerns the
number of algebraic tests and floors, with no unit-time claim
for growing integer inputs.
