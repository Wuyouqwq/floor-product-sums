# Three shifts determine the first target

For a positive integer $M$ write $G_M(c)=S_c(M)$ for the minimum
sum yielding at least $M$ points at shift $c$, $0\le c\lt1$.
The [common plateau](../common.md) of $M$ is the largest integer
interval $[L,J]$ containing $M$ on which this **entire function**
is the same. Its right endpoint $J$ is the smallest of the top
scores on the open pieces. To find its left endpoint, put
```math
 l_M(c)=\min\{N\ge1:G_N(c)=G_M(c)\}
       =1+F_c(G_M(c)^-).
```
Thus $L=\max_c l_M(c)$. How many shifts need to be checked?

**Theorem.** One calculation of the curve for $M$ suffices.
For every target we give a set $P$ of **at most three** shifts
and a row bound $A$ for which
```math
 \boxed{\qquad L=\max\left(A,\ \max_{c\in P} l_M(c)\right).\qquad}       \tag{1}
```
Except for the first two positions in a large row, our rule
uses only zero and switches of $G_M$.
For example, for the six pieces with labels $7,6,5,3,2,1$
take switches **1, 3 and 5**. This works even for the
[16,500 consecutive targets](../common.md) with that path.

The distinction between a switch and an interior point matters.
At $M=107$, sampling $0,1/10,1/2$ suggests a start at 106.
But at the single switch of 107 the start is 107. Indeed 106
has an extra formula near that switch.

## 1. The rule and its sharpness

Write $M=C(k)+j$, $C(k)=\binom k2$, $1\le j\le k$.
Use the following cases.

* If $k\lt104$, take $A=C(k)+1$ and use zero and the first two
  switches, or all switches if fewer. Section 4 checks these
  5,356 targets.
* If $k\ge104$ and $j=1,2$, take $A=C(k)+1$ and the single
  shift $319/(100k)$. Each of these targets is a singleton.
  Indeed $6-2\sqrt2\lt3.19$ and
  $319/10400\lt(33-5\sqrt{41})/32$. The
  [stable formula](../stable-formula.md) gives two distinct jumps
  strictly below the pure price. At this same shift every $j\ge3$
  needs the pure price.
* For $k\ge104$, $j\ge3$, set $A=C(k)+3$ by the previous case.
  Read the labels of $G_M$ as a subsequence of $7,6,5,3,2,1$.
  They descend and end in 1 by the [path theorem](all-paths.md).
  If the only label is 1, take zero. Otherwise use the next rule.

Choose positions in the list **zero, switch 1, switch 2, …**
subject to two conditions.

1. Whenever the path skips one or more labels, include the switch
   that skips them. For labels skipped initially, include zero.
2. Every nonpure label on the path must have at least one
   adjacent **positive** switch chosen.

Here is a direct choice. Number $7,6,5,3,2,1$ from 0 to 5.
If the first winning rank is $h\lt5$, take the switch at which
the winning rank first exceeds $i$, for $i=h,h+2,\ldots\le4$.
Include zero if $h\gt0$. There are at most three choices.
Every nonpure winner has an adjacent switch selected, using
its outgoing switch at even distance from $h$ and its incoming
switch at odd distance. Any jump across a missing label passes
at least two consecutive ranks and is therefore selected as well.

For instance $7,5,3,1$ needs just its first and third switches.
The second is between consecutive labels and both are already
covered. The minimum sizes among the 32 paths are as follows.

| Number of positions needed by the rule | 1 | 2 | 3 |
|---:|---:|---:|---:|
| Number of paths | 3 | 17 | 12 |

An exhaustive check of the 32 subsets is included below.

By the [path probabilities](path-law.md) the proportions of
targets with these minimum sizes tend to $48.88048\%$,
$50.95430\%$ and $0.16522\%$, respectively. These are rounded
percentages for uniform targets through $X$. The mean number of
selected positions tends to $1.5128473637\ldots$.
The implementation can stop sooner once the lower bound reaches
$M$.

**Three cannot be reduced to two** for rules choosing from zero
and the switches by the label sequence alone, with the same row
bound. Here are three examples with the *same* path $5,3,1$.
Write $r_1,r_2$ for its switches.

| $M$ | $l_M(0)$ | $l_M(r_1)$ | $l_M(r_2)$ |
|---:|---:|---:|---:|
| 13,227,902 | **13,227,902** | 13,227,867 | 13,227,831 |
| 35,537 | 35,536 | **35,537** | 35,536 |
| 669,944 | 669,943 | 669,943 | **669,944** |

In each row only the bold entry distinguishes $M$ from $M-1$
among these three tests. In the first row $M-1$ starts at 6.
In the second it has a longer partition in label 5. In the
third it inserts 2 between 3 and 1. The lower bound concerns
a choice based on the path alone. If the maximizing shift were
already known, one value of $l_M$ would of course suffice.

## 2. Why equality at a switch is rigid

Assume $k\ge104$ and $A=C(k)+3\le N\lt M$.
Every positive switch has $c\le(6-2\sqrt2)/k\lt1/20$. In this range the [selection table](../all-targets.md)
has just the five nonpure labels $7,6,5,3,2$ and the pure price.
Each nonpure label supplies a single analytic price at a given
target. Its lists have constant scores in a neighborhood of any
winning switch by the [product checks](../queries.md#scores-on-open-pieces).

**Claim.** If $G_N(r)=G_M(r)$ at a switch $r$ of $G_M$, the
functions agree on a neighborhood of $r$, with the same two
price formulas.

Here is the reason for the two sides. Any minimizing list for $M$
at $r$ also minimizes for $N$. By the
[switch theorem](../queries.md#all-minimizers-at-a-switch), every such
list for $N$ belongs to one of its incident open pieces. There are
no isolated additions in this range of targets. Match each of the
two incident families for $M$ to a family for $N$ passing through
the same list, aligning permutations.

The two matched sums have the same derivative at $r$. Indeed
let $v$ be the difference of the two derivatives of the log
coordinates after zeros are omitted. At each tight positive
product $x_i x_h=m-r$ both families maintain that demand on
a neighborhood. Hence the two log products have the same
derivative, so $v_i+v_h=0$. Changing $x_i$ to
$x_i\exp(\epsilon v_i)$ at the fixed shift preserves every tight
product, and preserves all slack inequalities for sufficiently
small $|\epsilon|$. Minimality implies $\sum x_i v_i=0$,
which is the asserted equality of derivatives.

The two derivatives for $M$ are distinct by the
[strict corner theorem](pieces.md#2-upper-bound-and-strict-corners).
Thus both sides of a switch for $N$ must be represented. Each
of those sides contains a list scoring at least $M$ at $r$,
and the same score on that side. This proves the claim since
$G_N\le G_M$.

We need one further fact about the labels. The ordinary values
at zero of formulas for these targets distinguish the labels. In fact
they determine the test and index, with only the length of an
integer test left undetermined. Here is a direct check.

* Pure gives $k+1$, and integer label $d$ gives $p/\sqrt d$.
  A reciprocal tail gives $(p+g/(d-1))/\sqrt d$ with
  $g=1,2$, only 1 for $d=3$. The fractional parts distinguish
  these options. The exceptional test $G$ has coefficients
  $(p-9)/3$ and $7/3$ on $\sqrt3$ and $\sqrt6$.
* Mixed prices use $\sqrt2$ and $\sqrt5$. In label 2 their
  coefficients are $(p-3s-v)/2$ and $s+2v/5$, with
  $v=[s\le4]$ and $3\le s\le6$. In label 5 the coefficients
  are $s$ and $(p-3s)/5$, with $s=3,4$. The optional digit
  in that test is determined by $p-3s$ modulo 5. All main
  counts are positive, and in label 2 the first coefficient
  exceeds 4 since $k\ge104$.

Rational independence of the square classes proves the fact.
Equality on an open interval gives equality at zero by analytic
continuation of the two expressions, and determines the length
as well, from $(p-cn)/\sqrt{d-c}$.

Now suppose all the tests in (1) give $l_M(c)\le N$.
Each nonpure piece of $M$ occurs with the same formula in $N$
by condition 2 and the claim. Both paths also end with the
same pure price. No extra label can occur between consecutive
pieces of $M$. It would have to be a skipped label, and condition 1
has forced the two pieces to meet directly. An extra initial
label would force the zero test, which gives the same initial
label by the ordinary values above. Thus both paths use exactly
the same prices. Taking the minimum gives identical functions.
For the pure path alone, equality at zero suffices by
[normalization](common-widths.md#1-the-last-interval-of-each-row).
This proves (1) and also shows that all price tuples can be
reused to decode the lists at $L$.

## 3. Exact evaluation at an irrational switch

The [implementation](../curves.py) uses `shared_start(M)`.
The following details avoid searching backwards through the
targets, even when the plateau is long.

For the case $k\ge104$, $j\ge3$, keep a lower bound $a$ on $L$,
initially $A$. At a selected switch $r$ take a rational upper
bound $b$ from its isolating interval so close that
```math
 b\le1/20,\qquad 64k(b-r)\le r .
```
Increase $a$ to at least $l_M(b)$ using the
[point calculation](../../forward/plateau.md). This remains a
lower bound on $L$, even if it exceeds $l_M(r)$. For $b=r$ the
test is complete. Otherwise all targets $a\le N\le M$ have
the same minimum at $b$.

Fix a label $d$ and an index $p$ used in the selection table
for one of these targets. Among the integer tests at this
index only the **longest** partition for $a$ can improve
strictly on $G_M(r)$. Indeed its normalized sum is
```math
 U(c)=\frac{p-nc}{\sqrt{(1-c)(d-c)}} .
```
Here $p\le4k$ and $n\le p$. For $0\le c\le1/20$,
$U'(c)\le U(c)((1-c)^{-1}+(d-c)^{-1})/2\le8k$.
The normalized minimum is nondecreasing, since every positive
demand in normalized units is nondecreasing. At $b$ the
partition costs at least that minimum for $M$, so at $r$ its
possible saving is at most $8k(b-r)\le r/8$. Shortening by
even one adds at least $r/\sqrt7$. All these digit counts
retain their scores at both shifts.

Consequently try this one length and, if strictly cheaper,
increase $a$ past its largest score. For each fixed tail with
target $N$ in range, also increase $a$ to $N+1$ if that offer
is strictly cheaper. All updates are valid since $G_N(r)$
is then strictly below $G_M(r)$. No earlier test needs
revisiting as the lower bound increases. A target still in
range with a cheaper selected price would have been removed
by one of these steps.

The first baseline index is
$q_d(N)=\lceil\sqrt{2dN}+d/2\rceil$. Only
$q_d(a)-1\le p\le q_d(M)$ need be tried. Since
$\sqrt{2M}-\sqrt{2a}\lt1$ for this row range, there are
at most five indices per label. The tests use the sign of
each price difference at $r$ by the
[polynomial rule](../queries.md#how-the-switches-are-found).
For a polynomial vanishing at $r$ its gcd with the defining
polynomial detects the common root. Otherwise refine the
interval until the transformed coefficients have one sign.
The number of prices is bounded independently of $M$. The
number of bits and the cost of isolating roots can grow.

## 4. Finite checks and examples

Run from [inverse](../README.md). The computation of `shared_blocks`
uses the right endpoints alone and is independent of (1).
It suffices to test each true left endpoint against the previous
target. The price and switch lists are identical throughout each
interval, as checked below. For these small rows the program
evaluates the individual left endpoints by exact price comparisons
with at most seven bisections of the row of targets per switch.

~~~python
from collections import Counter
from itertools import combinations
from curves import C, pieces, shared_blocks, shared_start, _probes

counts = Counter()
for n in range(6):
    for s in combinations((7,6,5,3,2), n):
        path = [(i,) for i in (*s,1)]
        counts[len(_probes(path))] += 1
assert counts == {1:3, 2:17, 3:12}

from sharp.path_law import distribution, ZERO
probabilities = distribution()
for size in (1,2,3):
    mass = sum((p for row,p in probabilities.items()
                if len(_probes([(d,) for d in row])) == size), ZERO)
    print(size, mass.decimal())

for a,b,x,y in shared_blocks(1,C(104)):
    assert shared_start(a,(x,y)) == a
    for M in range(a+1,b+1):
        v,r = pieces(M)
        assert v == x and len(r) == len(y)
        assert all(t.order(u) == 0 for t,u in zip(r,y))
~~~

The three examples use exact strict and non-strict comparisons at
the switches. They do not depend on the printed decimal places.

~~~python
from curves import pieces, tests, _cheaper
from compact import solve

examples = [
    (13227902, (13227902,13227867,13227831)),
    (35537, (35536,35537,35536)),
    (669944, (669943,669943,669944)),
]
for M,L in examples:
    prices, cuts = pieces(M)
    assert [t[0] for t in prices] == [5,3,1]
    assert solve(M).first == L[0]
    for x,r,a in zip(prices,cuts,L[1:]):
        assert any(_cheaper(r,t,x) for t in tests(a-1))
        assert not any(_cheaper(r,t,x) for t in tests(a))
    print(M, L)
~~~
