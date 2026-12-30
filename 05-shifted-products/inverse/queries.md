# Computing the whole function of the shift

Use the [all-target formula](all-targets.md) for the least original sum
$S_c(M)$ needed for **at least** $M$ points. All commands below run
from this directory with Python 3.10 or later and the standard library.
No tables of previously solved targets are required.

The [joint reproduction guide](../reproduce.md) uses the parent directory
and includes direct forward queries, stabilization indices and the
compressed table of jumps in an entire row.

| Question | Command |
|:---|:---|
| Which formulas and lists win for *all* $`0<c<1`$? | `python -B -X utf8 curves.py 381 --ties --exact` |
| Can a list win at a single shift only? | `python -B -X utf8 curves.py 79 --ties` |
| Can one target require nine analytic pieces? | `python -B -X utf8 curves.py 1245856900930186831148` |
| Which targets have this same minimum for every shift? | `python -B -X utf8 curves.py 15264 --shared` |
| Which lists minimize at a given positive rational shift? | `python -B -X utf8 compact.py 125 1/20 --ties` |
| What is the maximum at original sum $28.72$? | `python -B -X utf8 compact.py 28.72 1/65 --forward` |
| What is the last target at the unshifted minimum for 79? | `python -B -X utf8 compact.py 79 0` |
| How many two-multiplicity families cover every target? | `python -B -X utf8 family_count.py 1/65` |
| What is the maximum for original sum $t=4.912\sqrt{64/65}$? | `python -B -X utf8 stability/query_catalogue.py 1/65 4.912` |

The [shared interval](common.md) for 15,264 runs from 15,263 to
15,265. Use `curves.shared_blocks(first,last)` to evaluate one
formula per interval over a consecutive range of targets.
For the first target alone use `curves.shared_start(M)`.
The [three-shift theorem](sharp/three-shifts.md) avoids a
backwards search through targets, even at irrational switches.

The last command takes **normalized** sum $t/\sqrt{1-c}$. It returns
the maximum, here 8, and a witness within the bound. At an exact sum,
add any unused amount to one entry. A higher score would contradict
maximality within the bound.

For the `--forward` example the [six pairs](six-pairs.md) give 380.
The [direct scan](../forward/six-roots.md) gives the exact maximum 381. The
[compact rule](compact.md) also works at zero shift, where it gives
one list at the last target sharing the minimum. Use `--normalized`
with `--forward` for input in units of $\sqrt{1-c}$.

For comparison, `python -B -X utf8 inverse.py 28.72 1/65 --forward`
uses a search. For rational original sum $t$ the normalized sum
need not be rational. Compute
$k=\lfloor\sqrt{t^2/(1-c)}\rfloor$ exactly, then search the integer
interval $`[C(k),C(k+1))`$. Compare the inverse prices with $t$ by
exact squaring, advancing to the actual score if a witness exceeds
the current target. In the stable range only $C(k),C(k)+1,C(k)+2$
are needed. This gives a witness of minimum sum for the maximum
score, even when there are other maximizing lists inside a plateau.

Use fractions or decimal strings, including scientific notation like
`1e-140`. The point queries treat these as exact rationals. Never
substitute a rounded decimal for an irrational switch if the ties
matter. In [curves.py](curves.py) each switch is defined **exactly** by
equality of the two adjacent displayed formulas in an isolating interval.
The option `--exact` prints this interval, or the value when recognized
as rational. Use `--digits 25` to request 25 significant digits in the
approximation. All coordinates printed by these inverse commands
are in the **original** units, with $u_i=i-c$ and $`s_i=\sqrt{u_i}`$.

The proof of completeness uses [finite computations](all-targets.md#4-proof-of-completeness-for-m66).
A query does not repeat these proofs. Its work depends on the bit
lengths of its inputs. There is no mathematical cutoff on $M$.

For many point queries at the same target, use
[`query = prepare(M)`](prepare.md) from `compact` and call
`query(c)` for each shift. The stored indices and lengths suffice
for the minimum and right endpoint at any rational shift.

## How the switches are found

The [tangent rule](sharp/tangent.md) first tries to isolate each
crossing directly from two squared prices. It certifies the whole
path for all but $O(\sqrt X)$ targets through $X$. For the remaining
ones above 66 it follows the prices in order. The first 66 use
direct subdivision, also available for any target as `_subdivide(M)`
for comparisons.

### Follow the winners in order

A second calculation works for every $M\gt66$, including fixed
tails. Suppose there are $s$ winning pieces on the interval being
processed. With the two endpoint winners known, the method asks
for **one intersection at a time**. It needs none for $s=1$
and exactly $2s-3$ requests otherwise. An intersection request
can require several polynomial tests and bisections.

Arrange the selected prices in [possible winning order](sharp/all-paths.md).
Use decreasing labels, placing $X$ first at 213. Within label 1
use $T,P,\text{pure}$ at the first position in a row and
$V,U,\text{pure}$ at the second, as in the
[nine-piece proof](sharp/pieces.md#2-upper-bound-and-strict-corners).
Each analytic price can win on at most one open interval.
The winning prices on any subinterval form a subsequence.

Work first on $[0,1/4]$. The right endpoint is strictly pure,
and stays so by [stability](tailopt/exact-targets.md) and the
[endpoint check](nearcritical/moderate-ties.md). At zero, take
the cheapest selected price. It is unique by the
[finite comparisons](sharp/all-paths.md#2-a-finite-proof-up-to-row-999)
through row 999. For larger rows use the
[ordinary coefficients](sharp/three-shifts.md#2-why-equality-at-a-switch-is-rigid).
The extra price of label 4 has offset $2/3$ or $5/6$ from $k$.
The four stable alternatives each have a nonzero rational part
and one radical, with distinct coefficients. Thus these prices
introduce no equality at zero.

On an interval with strict endpoint winners $x,y$, do the
following.

1. If they agree, return one piece. Otherwise find one genuine
   intersection $r$ of $x,y$ between the endpoints. Bisect by
   their **price** comparison, retaining opposite signs. Stop at
   an exact equality or once the polynomial test below proves
   uniqueness of the root in the bracket. Repeated factors can
   be removed before continuing. Continuity and isolation prove
   termination. If the left bound is zero and $P(0)\ne0$,
   replace it by $|P(0)|/(2\sum_{i\ge1}|P_i|)$, since a root
   of $P$ in $(0,1)$ must exceed this number.
2. Test only the intervening prices at $r$. If none is cheaper,
   $x$ and $y$ meet at the minimum. Both win on open intervals,
   so by the [switch rule](#all-minimizers-at-a-switch) they are
   its two adjacent prices. The isolated addition at 79 never
   wins on an open interval. The order of winners rules out
   any other piece between the endpoints.
3. Otherwise some intervening price wins strictly at a rational
   point near $r$. Refine towards $r$ until such a point is
   found, approaching from one side at a rational tie. This
   works because strict improvement over both endpoints persists
   and there are only finitely many winning ties. Split there
   and apply the same rule on both sides, recording the common
   piece only once.

Comparisons at an algebraic root use the sign rule below. To
test whether a polynomial vanishes there use a gcd. For nonzero
values narrow the bracket until the transformed coefficients
have one sign. The recursion has one leaf per true switch, and
each split has two children. This proves the intersection count.
It does not assume that every pair of losing prices crosses in
the order of the winners.

For $k\ge1200$ the program stops the recursion at $16/(5k)$.
This exceeds $(6-2\sqrt2)/k$ and is below both
[internal stable changes](stable-formula.md). The right endpoint
winner is therefore the first stable price, or pure at $j\ge3$.
There are at most seven early pieces and hence at most eleven
intersection requests. At $j=1,2$ append two switches, independent
of $k$. Their defining polynomials, in order, are

```math
\begin{array}{c|l|l}
 j&\text{First}&\text{Second}\\ \hline
 1&-9+897c-554c^2+115c^3-8c^4 &5c-1\\
 2&-31+11308c-13290c^2+4812c^3-495c^4&-1+33c-16c^2.
\end{array}
```

Subtract the common multiples of $\sqrt{1-c}$ and square the
stable equalities to obtain these polynomials. The first roots
lie in $(.010,.011)$ and $(.0027,.0028)$ respectively, by
substitution and the derivative signs there. The second roots
are $1/5$ and $(33-5\sqrt{41})/32$.

~~~python
from curves import _ordered_pieces, _subdivide
for M in (79,213,381,1245856900930186831148):
    p,r = _ordered_pieces(M)
    q,s = _subdivide(M)
    assert p == q and len(r) == len(s)
    assert all(x.order(y) == 0 for x,y in zip(r,s))
~~~

### Comparing all pairs directly

The first 66 targets use the short tables in the
[main theorem](all-targets.md#3-the-first-66-targets). For the rest,
[the lookup](sharp/all_paths.py) gives at most nine expressions when
we expand label 1. We keep just the analytic **values** at this stage.
Every price can be written
```math
(\sqrt L+\sqrt R)/\sqrt D
```
with integer polynomials, $`D>0`$ and each radicand either positive or
identically zero in the open interval. The original expressions and
their squares are implemented by [the comparison library](sharp/count_below.py).
For two tests the sign of their difference is that of
$a+\sqrt b-\sqrt e$ after squaring both positive prices and clearing
positive denominators. The [sign test](sharp/all-paths.md#2-a-finite-proof-up-to-row-999)
retains the signs when squaring again.

Every actual crossing is a root of the necessary polynomial obtained
by multiplying by the conjugates, dropping redundant factors for zero
or identical radicals. If that polynomial vanishes identically, one
analytic factor vanishes identically. Unless the prices agree everywhere,
a meeting then requires $a=0$ since the nonzero radicals are positive.
If also $a$ vanishes identically there is no isolated crossing.

Remove repeated factors by the polynomial gcd with the derivative.
On an open interval $(l/q,(l+1)/q)$, Descartes' rule applied to
```math
[q(1+t)]^{\deg P}P\left(\frac{l+(l+1)t}{q(1+t)}\right)
```
certifies zero or one root when the coefficient list has zero or one
sign change. Bisect otherwise, recording exact midpoint roots separately.
Only simple roots remain, so sufficiently small intervals decide the
count. Take isolating intervals strictly inside $(0,1)$ with nonzero
endpoint values, or exact rational singletons. If two intervals overlap,
a sign change or zero of the polynomial gcd on the intersection gives
a common root. Otherwise bisect to separate them. A common divisor of a
square-free polynomial has only simple roots, at most one in either
interval.

Compare the original prices at one rational point in each gap between
successive roots, including the first and last gaps. Order is constant
between roots. The value at a root follows by continuity. Drop any
candidate boundary without a change of formula. This step discards
extraneous roots from squaring and intersections above the minimum.
It works even if several changes fall between two neighboring machine
numbers. The [degree bound](sharp/degrees.md) concerns genuine switches,
not the degrees of all intermediate polynomials.

## Scores on open pieces

**Proposition.** For each open piece returned by the algorithm, the
list formulas in [curves.py](curves.py) are complete and have constant
actual pair scores throughout that piece and at its endpoints in
$(0,1)$. For the first 66 targets this follows directly from the
[small lists](nearcritical/small-ties.md), [next two rows](plusone/early-jumps.md),
[rows 9–11](plusone/ninth-row.md) and [integer endpoints](plusone/integer-endpoints.md).
In particular at $M=4$ the all-equal piece also has the list
$`(2s_1,(s_1/2)^{[4]})`$ of score 4 throughout. The general longest
partition rule gives the very same lists for every small table entry
with an integer price. In particular the second list at 22 and 51 and
the second and third lists at 39 are all retained.

For $`M>66`$ a price other than the $k+1$ equal entries can win only
at $c\le1/5$ by [the endpoint theorem](nearcritical/moderate-ties.md)
and [stability](tailopt/exact-targets.md). The [all-target theorem](all-targets.md)
specifies all indices and tails independently of $c$.

* In an integer test, the argument before taking a floor is
  $ih/d+c(d-i)(d-h)/(d(d-c))$. For $2\le d\le7$, $1\le i,h\le d$
  and $c\le1/5$ the correction is less than $1/d$ unless
  $d=7,i=h=1$, when the whole argument is still below 1.
  Hence the score is always $\lfloor ih/d\rfloor$.
* The four stable lists retain their scores $C(k)+j$ on the
  active intervals by [their product calculation](stable-formula.md).
  The equal list scores $C(k+1)$. The three-group list scores 213
  by [direct substitution](sharp/extend-prices.md).
* In $`B_s,D_s`$, with $m$ main entries and $v=1,2$ lows, the score is
  $`\displaystyle d C(m)+((d-1)s+v)m+(d-2)C(s)+sv.`$
  Indeed two highs have floor argument $d-2+1/(d-c)$ and the
  main-low product has floor argument $1+(1-c)/(d-1-c)$. A high and
  a low earn one and two lows earn zero.
* For the remaining mixed tests use the [fixed products](sharp/selection-middle.md#1-the-fixed-tests)
  through $1/20$. Beyond that point they are excluded by the
  [coverage theorem](nearcritical/thirteen.md) and the two-label
  continuation in [the path theorem](sharp/all-paths.md#3-continuing-through-all-larger-shifts).
  In $A,E$ with $m$ copies of $s_2$, $h$ of $s_5$ and $v$ of $`u_2/s_5`$
  the score is $2C(m)+5C(h)+3mh+v(m+2h)$. Test $G$ scores $M$.

## All minimizers at a switch

**Theorem.** At each switch take the union of the two adjacent
collections of lists, evaluated at the switch. Add the following
isolated lists and no others. Ignore zeros and order.

| Target | Shift | Additional list in original units | Score |
|---:|---:|:---|---:|
| 11 | $1/3$ | $`( (2s_1)^{[2]},(s_1/2)^{[4]} )`$ | 11 |
| 22 | $1/5$ | $`(s_1^{[5]},s_2^{[2]})`$ | 22 |
| 46 | $1/5$ | $`(s_1^{[8]},s_2^{[2]})`$ | 46 |
| 79 | $1/5$ | $`(s_1^{[11]},s_2^{[2]})`$ | 79 |

For example $M=79$ has the complete formula
```math
S_c(79)=\min\left\{\frac{19-11c}{\sqrt{2-c}},\ 14\sqrt{1-c}\right\}.
```
The first piece scores 80, the second 91. At $1/5$ an extra vector
scores 79. These three lists all have sum $28/\sqrt5$.

**Proof.** Adjacent lists persist to the switch by the preceding
proposition and continuity. The first 66 targets are covered by the
cited short tables. For $k\ge12$, all lists at one analytic test
are specified by the test itself. Any tie of distinct winning tests
is a crossing, by [transversality](sharp/pieces.md#2-upper-bound-and-strict-corners)
and the pairwise comparisons at the minimum in [the path proof](sharp/all-paths.md).
An extra list would therefore require at least three analytic tests to
tie. It cannot occur where a single analytic test wins on both sides.

For $`0<c<\min(1/20,1.91/k)`$ at most two tests win by the
[middle-row comparison](sharp/ties-middle.md) through row 999.
The label-2 change at 93 there replaces one strict loser by another.
From row 1000 use the [rational](sharp/rational-thousand.md) and
[irrational](sharp/irrational-thousand.md) exclusions. Here label 1
has no internal switch since $`c<.00191`$.
For $ck\ge1.91$ or $c\ge1/8$ the [moving boundary](nearcritical/line-ties.md)
leaves at most two lists, except precisely $M=79$ at $1/5$.

It remains to consider $12\le k\le38$ and $1/20\le c\le1/8$.
The [intervening interval](sharp/all-paths.md#3-continuing-through-all-larger-shifts)
reduces the tests to labels 1, 2 and 3. Within label 1 the first
jump is strictly below the equal list when present. Within each
reciprocal label at most one index and multiplicity can win by
[reciprocal selection](sharp/selection-rest.md). The extra test
at 93 has no other affordable label-3 competitor by [the table](nearcritical/nine.md).
The additional lists at 92 and 125 already belong to the same
integer test. Here is the entire check excluding a triple with
three distinct labels. Common roots must be roots of the gcd.
The transformed polynomials have coefficients of one strict sign.

~~~python
from curves import common, equation, shift
from sharp.all_paths import late, C, rank
from itertools import combinations
n=0
for k in range(12,39):
    for M in range(C(k)+1,C(k+1)+1):
        for x,y,z in combinations(late(k,M),3):
            if len({rank(x),rank(y),rank(z)})<3:
                continue
            P=common(equation(x,y),equation(x,z))
            v=shift(P,2,5,40)
            assert min(v)>0 or max(v)<0,(M,x,y,z,P,v)
            n+=1
assert n == 157
~~~

Finally, different adjacent tests cannot give identical vectors
at the switch. For the small cases this follows from the displayed
lists. For the others suppose the two vectors agree after a permutation.
In a neighborhood of the switch the two analytic families preserve the
demands of this common vector. Indeed the product calculations above
give the same lower bounds locally, including at $1/20$ and $1/5$
where those bounds still hold on a neighborhood. For each tight
positive pair the derivative of the log product in either family
must equal that of its log demand $\log(m-c)$, since their difference
has a local minimum of zero. Let $v$ be the difference of the two
log-coordinate derivatives. Then $`v_i+v_j=0`$ on every tight pair.
Perturb the common log vector by $\epsilon v$ in either direction.
This preserves tight products and keeps all slack constraints feasible
for small $`|\epsilon|`$. Minimality forces $`\sum x_i v_i=0`$, meaning
the two sums have equal derivatives, contrary to the strict corner.
The four isolated additions are visibly different from the adjacent
lists.

It follows that the shifts admitting a minimizer of score **exactly**
$M$ are obtained by taking all pieces with an exact hit, including
their endpoints inside $(0,1)$, and adding the points in the table.
At 11 the left piece already hits 11. At 22 an earlier interval also
hits 22. Thus **46 and 79 are the only targets for which exact
attainment occurs at a single shift and nowhere else**.
See [the component count](sharp/exact-components.md) for the sharp
bound on the number of intervals.
