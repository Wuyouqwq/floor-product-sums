# When 36 families are necessary and sufficient

Let $`0<c<1`$. For every finite list of nonnegative reals put

```math
B_c(x)=\sum_{i\lt j}\lfloor x_i x_j+c\rfloor,\qquad
S_c(M)=\min_{B_c(x)\ge M}\sum_i x_i,\qquad
F_c(t)=\max_{\sum_i x_i\le t} B_c(x).
```

The maximum is unchanged if the sum is required to equal $t$. A spare
amount can be added to one entry. For the classification of minimizers
ignore permutations and zeros. A family in this note is

```math
Y\cup u^{[m]}\cup v^{[n]},\qquad m,n\ge0,
```

where $Y$ is a finite multiset and both multiplicities vary independently
over integers. The values $`u,v>0`$ and $Y$ may depend on $c$ alone.
Write $R_2(c)$ for the fewest such families giving **one minimizer for
every positive integer target**. This is equivalent to supplying a
maximizer at every sum bound with positive maximum. In one direction
use the target $F_c(t)$, in the other use the bound $S_c(M)$.
An empty list takes care of score zero.

At [zero shift](zero-shift.md) the same definition gives $R_2(0)=19$.
The original 53 candidates are optimal when just one multiplicity
may vary. With two, the minimum jumps from 19 to 36 immediately to
the right of zero.

Two related questions have separate answers. The [coordinate count](sharp/coordinates.md)
distinguishes the length of a list from the number of different values
in it. The [first prefix needing 36 families](sharp/first-thirty-six.md)
identifies the target at which 35 first cease to suffice, and the
shortest length bound needed to witness this.

## The complete count

The [all-target formula](all-targets.md) gives every minimizing list
for every real $`0<c<1`$ and every positive integer $M$. We can therefore
count the fewest families even when the choice between tied lists
matters. The full result is computer-assisted.

**Theorem.** The sharp uniform bound is 36. More precisely,
```math
R_2(c)=36\quad\Longleftrightarrow\quad 0\lt c\lt c_{30},
\qquad c_{30}=0.0000034639896\ldots .
```
There are 37 changes as the shift runs from zero to one. At each
change the value equals the smaller of the neighboring counts.
There are 35 drops and **two rises**, each by one. Both rises are
from 23 to 24. Every integer from 3 through 36 occurs.

For a rational input use [family_count.py](family_count.py). For example,
`python -B family_count.py 1/12500 1/65 1/33` gives 34, 13 and 10.
It compares actual prices inside the isolating intervals, including at
the three rational changes.

* For $`0<c\le1/80`$, start at 36 and use the
  [table of 25 changes](sharp/count-below.md#1-all-changes).
  The first drop is the [algebraic crossing](sharp/thirtieth.md)
  for $M=211470054$. A list scoring **210 more points** than the
  target takes over. At $c=1/12500$ the exact count is 34, although
  retaining a subset of the original 36 families still requires 35.
* For $`1/80\le c<1`$, the following table gives the remaining 12
  changes. Read a line starting at its left endpoint and continuing
  up to, but excluding, the next one. The first line agrees with
  the preceding table.

| Left endpoint | Approximate value | $R_2(c)$ |
|:---|---:|---:|
| $1/80$ | .01250000 | 15 |
| $r_{632}$ | .01280083 | 14 |
| $r_{157}$ | .01532293 | 13 |
| $r_{212}$ | .02144050 | 12 |
| $r_{381}$ | .02236716 | 11 |
| $1/33$ | .03030303 | 10 |
| $c_2=(33-5\sqrt{41})/32$ | .03076184 | 9 |
| $c_{93}$ | .06200470 | 8 |
| $c_U$ | .0685781 | 7 |
| $(7-2\sqrt{10})/9$ | .07504941 | 6 |
| $1/13$ | .07692308 | 5 |
| $1/3$ | .33333333 | 4 |
| $(2\sqrt2-1)/(2\sqrt2+1)$ | .47759225 | 3 |

The four $r_M$ are the unique price equalities in
[the thirteen-family interval](sharp/thirteen-range.md).
The endpoints $`c_{93},c_U`$ are the switches at
[93](nearcritical/nine.md) and [37](plusone/ninth-row.md).
In particular $R_2(1/65)=13$, with an
[independent lower bound](sharp/sixty-five.md).

**Why can the count increase?** At the first rise,
$c_B=0.0027503031\ldots$, the cheaper second jump changes
shape. On the left, its four identical entries can share a family
with the baseline. On the right, both active jumps need their own
families for a while. The second rise occurs just above
$0.004257446657\ldots$. A list with 86 copies of $Q_2$ and five of
$Q_5$ becomes necessary at 8650. Later it loses to 133 ones. The
extra family can be parametrized in more than one way.

## Proof and where the counts come from

Write $C(k)=k(k-1)/2$ and $`C(k)<M\le C(k+1)`$. For the universal
upper bound take [the thirty families](sharp/two-multiplicities.md)
and add the five small exceptions and 213. The
[exchange of one family](sharp/one-table.md#3-reusing-one-of-the-36-families)
allows for the change of stable prices. The
[34-test lower bound](sharp/thirtieth.md) and
[deletion of the last row-6 tail](sharp/thirty-cutoff.md) identify
the endpoint of the 36-family interval.

For $`0<c\le1/80`$ the [integer and fixed-tail proof](sharp/count-below.md)
compares all relevant prices on intervals and permits **any** two
values as the free entries. In particular it accounts for different
choices of longest partitions, even those omitted from a particular
cover. On $`[1/80,1/20]`$ use the [four remaining extra tests](sharp/thirteen-range.md)
together with the [initial and stable count](sharp/intermediate-families.md).
Both arguments operate inside the full candidate lists. Completeness
of the [minimum and all ties](all-targets.md#4-proof-of-completeness-for-m66)
gives equality of these counts with $R_2(c)$.

For $1/20\le c\le1/8$ the [remaining tests](nearcritical/nine.md)
give the stated counts. In particular 93 can still force the same
family after the list at 58 ceases to win. The
[moderate-shift theorem](nearcritical/moderate-shifts.md) and
[initial family counts](sharp/small-families.md) settle the rest.

The number of families and the [number of ties](ties.md) are
different invariants. At a single target at most eleven lists
minimize. A cover has to work at all targets, but needs just one
representative at each.

## Relation to the ordinary 53 constructions

For the [ordinary problem](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
one uses 52 families and an exceptional list at 213. Those families
have a single varying multiplicity. Under that convention there
is **no uniform finite bound** for positive shifts. In fact the
[one-multiplicity theorem](plusone/family-count.md) gives
```math
\lim_{c\downarrow0}\sqrt c\,R_1(c)=8.26767653998\ldots .
```
The second free multiplicity makes it possible to absorb the varying
number of reciprocal entries in the integer tests.

## An independent local continuation criterion

In normalized coordinates $y=x/\sqrt{1-c}$ put $a_i=(i-c)/(1-c)$,
$`Q_i=\sqrt{a_i}`$ and $`T_c=S_c/\sqrt{1-c}`$. Sampling gives
$`k<T_c(M)\le k+1`$. Write $g=S_0(M)$ and use the following sufficient
condition for preserving the ordinary minimum demand records.


```math
10^{42} c(k+2)^8\le1.                  \tag{1}
```

Represent a list reaching $M$ by assigning nonnegative integer demands
to its pairs with sum $M$, each no larger than the actual pair score.
The minimum at shift zero for such a record is at least $g$. If it is
strictly larger, the [ordinary gap theorem](stability/ordinary-gap.md)
places it above $g+10^{-42}(g+1)^{-7}$. Normalized demands can only
increase with $c$. Scaling an ordinary optimizer gives normalized cost
at most $g/\sqrt{1-c}\le g(1+c)$. Since $g\le k+1$, (1) excludes every
record with larger ordinary minimum. This step is essential even when
the ordinary price supports several scores.

The [uniform continuation theorem](stability/explicit-continuation.md)
now applies to all remaining records. Its hypothesis $c\le1/1000$ is
automatic under (1). The following are the resulting rules.

1. At an integral ordinary minimum use $k+1$ ones in normalized units.
   They are [unique for every positive shift](stability/infinitesimal-one.md).
2. At an ordinary price $p/\sqrt d$ with integer $p$ and
   $`d\in\{2,3,5,6,7\}`$, except for the five early targets below, maximize
   the length $n$ of a partition $b$ of $p$ into parts $1,\ldots,d$
   subject to $`\sum_{i<j}\lfloor b_i b_j/d\rfloor\ge M`$. Then, in
   **original** coordinates,
   $`\displaystyle S_c(M)=\frac{p-cn}{\sqrt{d-c}},\qquad x_i=\frac{b_i-c}{\sqrt{d-c}} .`$
   The [lattice proof](stability/infinitesimal-integers.md) includes
   strict overshoots. The nineteen integer families give one witness.
   [All longest partitions](sharp/longest-ties.md) recover every tie.
3. For the remaining ordinary prices above target 380 use the
   [row 4 choices](stability/infinitesimal-one.md) or the
   [24 positive offsets](stability/infinitesimal-tails.md). These
   use the same eleven families as for large targets.
4. The [small-target table](nearcritical/infinitesimal-small.md)
   places every other target through 380 in the same families except
   $2,8,11,17,31$ and $213$. Their six additional lists are in
   [Sections 5 and 6 of the table](sharp/two-multiplicities.md).
   In particular 213 requires the three distinct normalized values
   with squares $`a_3a_5/a_7,a_3a_7/a_5,a_5a_7/a_3`$ and multiplicities
   $7,4,1$. This exceptional list cannot be inferred just by inspecting
   the large-target formula.

This criterion is optional. The all-target formula uses no lower
bound on $c$ and covers every intermediate shift directly.
