# All winning paths descend, even where individual crossings reverse

Fix a target $`M>66`$. Write $C(k)=k(k-1)/2$, $M=C(k)+j$,
$1\le j\le k$. Use the labels and normalized prices of the
[all-target theorem](../all-targets.md). The extra list at 213
has label $X$. A path records the winning label on successive
open intervals of $`0<c<1`$, suppressing repetitions. Different
choices at label 1 still count as the same label.

**Theorem.** For every such $M$ the path is a strictly decreasing
subsequence of
```math
7,\ 6,\ 5,\ 4,\ 3,\ 2,\ 1
```
ending in 1, with the single additional path $X,2,1$ at 213.
At a tie of different labels the largest tied label wins just
before the tie and the smallest wins just after. In particular,
all 64 decreasing paths ending in 1 occur infinitely often by
[the large-target construction](../seven-rows.md), and these
together with $X,2,1$ exhaust the possibilities.

There is a sharp distinction between the best price and comparisons
of two prices. Set
```math
b_k=\min(1/20,1.91/k).
```
In the seven-row comparison on $`0<c<b_k`$ call a crossing
**reversed** if the higher label changes from dearer to cheaper.
There are exactly **140** such crossings at 138 targets. Just
five have common price at most $k+1$. Every reversed crossing has
a strictly cheaper third offer.

| Property on $`0<c<b_k`$ | First target from which it always holds | First whole row |
|:---|---:|---:|
| All winning transitions descend | 67 | 12 |
| All crossings at price at most $k+1$ descend | 4756 | 99 |
| All crossings descend, without a price restriction | 340222 | 826 |

The last two statements concern crossings between distinct labels
in the displayed range of shifts. Identical prices do not count
as crossings. We use precisely the lookup of the all-target theorem,
including the reciprocal choice at 93. Changing the continuation
of a losing price could change such pairwise statistics.

## 1. Where reversals occur

Here are all reversed crossings below the ceiling. Arrows give
the cheaper label within the pair, before and after. The listed
integer satisfies $`L<10^{12}c<L+1`$ at equality.

| $M$ | Pair | $L$ | A strictly cheaper label |
|---:|:---:|---:|---:|
| 172 | $4\to5$ | 43905446376 | 2 |
| 212 | $2\to5$ | 6042794009 | 4 |
| 212 | $2\to3$ | 11475484344 | 4 |
| 3242 | $4\to5$ | 5033309282 | 2 |
| 4755 | $4\to5$ | 500813291 | 2 |

At the first reversal for **212**, even the second-cheapest label
moves upwards. The winning price on both sides is
$`8Q_4+3h_4+2/h_4`$. The two prices crossing immediately above it are
```math
6Q_2+6Q_5,\qquad
\frac{49-17c}{\sqrt{(5-c)(1-c)}} .
```
All remaining labels are strictly more expensive there.

Counting also those above the ceiling gives the following totals.

| Pair | $2\to3$ | $2\to5$ | $2\to6$ | $2\to7$ | $3\to5$ | $4\to5$ | $5\to6$ | $5\to7$ | $6\to7$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Count | 21 | 3 | 2 | 1 | 2 | 13 | 75 | 1 | 22 |

The last reversal by target occurs at $M=340221=C(825)+321$.
Here
```math
T_5=367Q_5+4Q_2,\qquad
T_6=\frac{2024-374c}{\sqrt{(6-c)(1-c)}} .
```
They cross with $`2115996722<10^{12}c<2115996723`$ and both
prices exceed 826. The last reversal below the ceiling, at
$M=4755=C(98)+2$, has
```math
T_4=45Q_4+5h_4+2/h_4,\qquad
T_5=\frac{221-57c}{\sqrt{(5-c)(1-c)}} .
```

## 2. A finite proof up to row 999

Run `python -B all_paths.py` in this directory. The
[checker](all_paths.py) imports the price formulas and integer
polynomial operations from [count_below.py](count_below.py)
and uses [longest.py](longest.py) through that file. It needs
Python 3.10 or later with assertions on.

For each of the $C(1000)-66$ targets use every selected price,
expanding label 1 into its separate expressions. An integer price
needs only its index and its length. Order $X$ before 7. The
checker compares different labels and reuses an identical tuple
of prices for consecutive targets in the same row. The counts
include both members of such a repetition, for example the
reversal at 283 and 284. At 93 it also checks that the two
versions of the label-2 test are both strictly dearer than
label 3 throughout $0\le c\le1/20$.

For a higher label $d$ and a lower label $e$, multiply prices by
$\sqrt{1-c}$, square and clear positive denominators. For two
integer tests, including pure ones, the sign of $`T_d-T_e`$ is
that of
```math
(p-nc)^2(e-c)-(q-mc)^2(d-c),
```
using $(e,q,m)=(1,k+1,k+1)$ for pure ones. In general the sign
is that of $F=a+\sqrt u-\sqrt v$ with polynomials $a,u,v$ as in
[the price comparison](count-below.md#5-verification-with-integers).
Each radical is either identically zero or analytic and positive.
Use the following necessary polynomial for equality.

* If $u=v$, use $a$.
* If exactly one radical vanishes, use $a^2-u-v$.
* Otherwise use $(a^2+u-v)^2-4a^2u$.

In each case the polynomial has $F$ as an analytic factor.
A simple root of the polynomial at an actual equality therefore
gives a simple crossing. To determine signs at rational points,
`point` uses exact squarings, comparing $a+\sqrt u$ with
$\sqrt v$ if $`a>0`$, interchanging the sides if $`a<0`$, and
comparing $u,v$ if $a=0$.

Write $b_k=A/B$. For each nonzero necessary polynomial $P$ of
degree $n$, the coefficient list of
```math
[B(1+t)]^nP\left(\frac{At}{B(1+t)}\right)
```
has at most one sign change. The fast cubic test uses $n=3$
even when the degree drops. Descartes' rule gives at most one
root on $`0<c<b_k`$, counted with multiplicity. Thus opposite signs
of the price difference at the endpoints specify the unique
crossing and its direction. Equal nonzero signs exclude equality.
The two left-end equalities at 74 and 75 have no interior root
and are more expensive than pure ones at zero.

There are seven identically equal pairs at
$73,83,101,102,122,135,159$. In each case labels 2 and 5
represent the same mixed list, and a third offer is strictly
cheaper over the entire interval. For every reversed crossing
the checker brackets it between consecutive multiples of $10^{-12}$
and proves strict domination on the **whole bracket** by a
coefficient sign test. For 135 of them pure ones suffice. For
the five remaining cases it proves that both the pure-ones
ceiling and another competing price are strictly on opposite
sides of the common price.

Consequently, at any tie at the minimum, every higher tied label
is cheaper than each lower one immediately on the left and
dearer immediately on the right. This argument allows several
expressions for label 1. There are finitely many crossings.
It follows that the winning labels descend throughout the interval.

For $k\ge1000$ the [one-way crossing theorem](switch-thousand.md)
already proves the stronger pairwise assertion for $`0<c\le b_k`$.

## 3. Continuing through all larger shifts

**The short intervening interval.** For $12\le k\le38$ and
$1/20\le c\le1/8$, use [coverage](../nearcritical/thirteen.md)
and [the special prices](../nearcritical/nine.md). The tests
needed are pure ones, $k-2+2Q_2$ when $j=1$, reciprocal prices
$`hQ_d+\ell/Q_d`$ for $d=2,3$, and the label-3 list for 93.
The extra lists at 92 and 125 have the price of a reciprocal
test in the same label.

For each $1\le h\le k$ use the least nonnegative $\ell$ with
$dC(h)+h\ell\ge M$. It suffices to retain prices at most $k+1$
at $c=1/20$. Indeed put $D=a_d(1/20)$. If $\ell\ge hD$, then
affordability anywhere gives $h^2D\le h\ell\le(k+1)^2/4$
by AM-GM. Thus $`dC(h)+h\ell<3(k+1)^2/8<C(k)`$, a contradiction.
Otherwise the price increases throughout the interval. Higher
$h$ already exceed the ceiling.

The same polynomial check now uses
$c=(1/20+t/8)/(1+t)$. Every comparison between different
labels has at most one root and all actual crossings descend.
No pair ties at either endpoint. At $1/20$ the winning label
matches the one computed from the preceding interval. At $1/8$
the winner has label 1 or 2.

**The two-label continuation.** For $k\ge39$ start at $b_k$.
For $12\le k\le38$ start at $1/8$. The
[moving boundary](../nearcritical/line-ties.md) gives only
the stable tests of label 1 and a possible reciprocal test of
label 2. Write
```math
p=1+\lceil2\sqrt M\rceil,\qquad
T_2=NQ_2+\ell/Q_2,\qquad 2N+\ell=p .
```
Here $N$ is the least admissible main count. The score
$N(p-1-N)$ implies
```math
\ell\le1+\sqrt{(p-1)^2-4M}\lt 1+\sqrt{2p-3}.
```
Set $a=a_2$, $q=\sqrt a$. Differentiation in $a$ gives
```math
2q\,\frac{dT_2}{da}=N-\ell/a
      \ \ge\ p/2-\ell\ \gt \ p/2-1-\sqrt{2p-3}.
```
The last expression increases for $p\ge18$ and is then greater
than 2. Hence $T_2$ rises faster than pure ones and the stable
first jump $k-2+2q$, the only label-1 tests needed from $1/8$.

For $k\ge39$, $p\ge56$ and this lower bound exceeds 16.
All four [stable branches](../stable-formula.md) have derivative
less than $8/q$ in $a$. Indeed $`Q_5=\sqrt{4a-3}>q`$ and the
four derivatives are $1/q$, $`6/Q_5-2(2a-1)/Q_5^3`$,
$(2+1/(2a))/q$ and $8/Q_5$. Thus here too the only possible
label change in the continuation is $2\to1$. Eventually only
label 1 remains by stability.

For clarity about the joins, for $`39\le k<1000`$ the program checks
that the left comparison at $b_k$ gives just one winning label,
1 or 2. For $k\ge1000$ the one-way theorem already includes
the join. The all-target prices are continuous through each
boundary. A strictly winning label 2 at the boundary stays ahead
of the stable tests locally. If 1 is already winning on the left,
the reciprocal cannot enter from above on the right. In fact
an equality at that point would make the reciprocal strictly
cheaper immediately to the left by the derivative bound. This
reciprocal list is feasible there as well.

The smaller lists used in the continuation give the same labels
as the [full lookup](../all-targets.md#4-proof-of-completeness-for-m66).
One can also check the labels directly. Until $c=1/5$ only stable
tests here have ones. Labels 4 and higher, the mixed label-2
tails, $G$ and $X$ all have a representative with an entry
larger than $Q_3$, or in the integer case with $`d>3`$ cannot
supply a main entry $`Q_2,Q_3`$. Indeed
$(i-c)^2=(d-c)(j-c)$ fails for $d=3,5,6,7$, $j=2,3$,
$d\ne j$, $1\le i\le d$ throughout $0\le c\le1/5$, by
checking this affine difference at the endpoints. The reciprocal
tails in row 3 contain $Q_3$. Above $1/5$ only pure ones win.
Thus no additional winning label arises from different descriptions
of the same list.

## 4. Target 213

Write $u_i=i-c$. The first switch $t$ is the crossing of $X$
with the label-2 price of twelve $Q_2$ and seven reciprocals.
By the [fixed-tail test](count-below.md#4-fixed-tails) it has
$`12479450317<10^{12}t<12479450318`$ and satisfies
```math
u_2(7u_3u_5+4u_3u_7+u_5u_7)^2
       =(31-19c)^2u_3u_5u_7 .
```
Only $X$ wins before $t$, and the two prices are strictly
below the others at $t$. The descent just proved leaves only
the switch from 2 to 1. Label 1 costs 22 here. Hence the final
switch is the smaller root of
```math
(31-19c)^2=484(2-c)(1-c),\qquad
c=\frac{137-2\sqrt{4477}}{123}.
```
The three successive lists score $213,216,231$ respectively.
