# The minimum family count from zero to 1/80

Use the [two-multiplicity convention](two-multiplicities.md) and the
[candidate lists](one-table.md), including all integer partitions in
each allowed row. Write $R_{\rm cand}(c)$ for the minimum number of
families supplying at least one optimal list at **every** budget. A
family may use any two positive values with free multiplicities and
any fixed multiset. The choices may depend on $c$.

**Theorem.** On $`0<c\le 1/80`$ the count starts at 36, changes 25
times and ends at 15. It rises twice, both times from 23 to 24.
The second rise occurs when covering the list at 8650 requires an
additional family again. At $c=1/12500$ the minimum is 34, yet
deleting entries from the original table can only get down to 35.

The [all-target theorem](../all-targets.md) proves both that the
candidates supply one optimum at every budget and that they include
every minimizer at the lower-bound tests. Consequently
$`R_{\rm cand}(c)=R_2(c)`$ throughout this interval. The
[first 36-family lower bound](thirtieth.md) is independent of the
middle-range classification.

More specifically, between the initial rows $k\le11$ and
the large rows $k\ge300$, the entire lower-bound proof needs only
the following 22 targets, where $`\binom k2<M\le\binom{k+1}2`$.

```math
\begin{gathered}
157,212,213,381,534,632,785,1896,1897,1899,4100,4101,\\
4295,7397,7400,8650,15763,15764,15769,19325,33708,35534.
\end{gathered}
```

## 1. All changes

For each line let $t$ be its switch and $L$ the listed integer, so
$`L<10^{12}t<L+1`$. Read the last column **immediately after** the
switch. Exactly at a switch take the smaller of the two neighboring
counts. Start at 36 on the first open interval.

Except for the three previously named switches, $t$ is specified exactly
as the unique equality of the two listed prices in $`0<c\le1/80`$
at the given target $M$. The prices are the
[seven rows](../seven-rows.md) with the
[finite corrections](selection-middle.md). Label 1 in these comparisons
is pure ones, label 0 is the extra list for 213, and an unmarked
label above 1 uses its longest integer test. The names $`A_5,G,D_5`$
are fixed tails in the seven-row table. A switch of a label refers
only to this target.

| $L$ | Target or switch | Left to right | Count after |
|---:|---:|:---|---:|
| 3463989 | [$c_{30}$](thirtieth.md) | $6D\to2$ | 35 |
| 75338468 | 335885 | $7\to2$ | 34 |
| 91959111 | 1483630 | $7\to2$ | 33 |
| 99187561 | 3446640 | $7\to2$ | 32 |
| 141821939 | 2088035 | $5D_5\to1$ | 31 |
| 160582719 | 1009023 | $7\to1$ | 30 |
| 409364062 | 19325 | $3G\to1$ | 29 |
| 430521558 | 193171 | $7\to1$ | 28 |
| 431133949 | 193170 | $7\to1$ | 27 |
| 434222219 | 193167 | $7\to1$ | 26 |
| 1016377889 | 33708 | $6\to2$ | 25 |
| 2358034038 | 7400 | $6\to1$ | 24 |
| 2449085218 | 15764 | $6\to2$ | 23 |
| 2750303122 | [$c_B$](../stable-formula.md) | $V\to U$ | **24** |
| 2979346586 | 7397 | $2A_5\to1$ | 23 |
| 4257446657 | 8650 | $3\to2A_5$ | **24** |
| 4669804511 | 1899 | $6\to2$ | 23 |
| 4817206613 | 1897 | $6\to2$ | 22 |
| 5321039681 | 1896 | $6\to2$ | 21 |
| 5629166420 | 8650 | $2A_5\to1$ | 20 |
| 7839481219 | 534 | $6\to2$ | 19 |
| 8804653703 | 4101 | $5\to1$ | 18 |
| 10096269261 | [$c_A$](../stable-formula.md) | $T\to P$ | 17 |
| 10813902528 | 785 | $6\to1$ | 16 |
| 12479450317 | 213 | $0\to2$ | 15 |

For example, let $q=Q_2$, $p=Q_5$ with $Q_i=\sqrt{(i-c)/(1-c)}$.
One convenient family has free values $q,p$ and empty fixed part.
Its last witness in the first run is $79q+5p$ at 7397. It reaches
123 at the end of that run. At 8650 the list of price $86q+5p$
forces a separate family again, from the crossing with
$(230-88c)/\sqrt{(3-c)(1-c)}$ until the price reaches 133.
Neither endpoint of this second run requires the extra family.
Only the need for one additional family is forced. For example
the single list at 8650 can equally be supplied by fixing five
copies of $p$ and letting the counts of $q,1$ vary. Throughout,
381 needs a separate family, conveniently chosen with free values
$q,p$ and fixed entry $`a_2/Q_5`$, where $`a_i=Q_i^2`$.

## 2. How the count splits

We work at minimum prices for reaching at least a target. This
is equivalent to the budget formulation. For an inverse query
take the highest score at its minimum price. A list chosen for
that higher score also solves the query. Conversely a list attaining
the optimal score at any budget can be replaced by one of minimum
price for that score.

Here is the accounting from the [original cover](two-multiplicities.md),
with the [early additions](intermediate-families.md).

* Twelve families persist. Use the five early exceptional lists
  at $2,8,11,17,31$, the two reciprocal families for $`Q_2,Q_3`$
  at $4,7$, the reciprocal-tail families $4B,3B,4D,5B$ at
  $37,58,212,157$, and the mixed family with fixed $`a_2/Q_5`$
  at 381. Each indicated test forces its list. The four tests
  $212,157,381,632$ used here and below are checked by `witness`
  in [the certificate](count_below.py).
* The stable range costs $`2+[c_B<c<c_A]`$ by the
  [stable equality cases](intermediate-families.md#2-what-the-stable-range-costs).
  Use pure ones and the active forced tails $T,U$ with sufficiently
  many ones. Pure ones can share a family with $V$ or $P$ as
  appropriate. At $`c_B,c_A`$ choose $V,P$ respectively.
* Five more contributions, each initially one, come from $6D,5D,3G$,
  the mixed family with empty fixed part, and 213. The first is
  removed by [the cutoff proof](thirty-cutoff.md). For the others
  use Section 4 below.
* The integer rows $5,6,7$ start with $2,8,7$ families. Each loses
  one at each unmarked switch out of that row. Include the early
  test at 38 in row 6. Its own disappearance causes no count
  change. The proof is in Section 3.

To justify addition of these separate lower bounds, two lists in
one family must differ in multiplicity at at most two values. The
function `supports` checks the 50 distinct squared coordinate
functions needed after deleting $6D$. It includes all integer
digits in the five nonsquare rows, so the test covers every
alternative longest word. All coordinates remain distinct throughout
the interval after identifying equal functions. For $`c<c_{30}`$
one may simply use the previous lower bound of 36.

The early exceptional tests and 213 have disjoint supports from
the other tests. Each has at least two values. All lower tests
in rows 6 and 7 have at least two entries of distinct values and
use disjoint alphabets. Pure ones are separate from every test
without ones. Among the remaining overlaps the following checks
suffice.

* For $d=3,4,5$, put $`h_d=a_{d-1}/Q_d`$, $`l_d=1/h_d`$.
  The $B,D$ tests have multiplicities of $`Q_d,h_d,l_d`$ given
  respectively by $(5,2,1)$ in row 3, $(3,2,1),(8,3,2)$ in
  row 4, and $(5,4,1),(910,5,2)$ in row 5. Each pair within a
  row differs at all three places. In row 3 the reciprocal test
  at 7 and the $G$ test at 19325 (111 main entries) are also
  separate. In row 5 the integer lower tests have at least 15
  main entries and at least one other digit. They use no $l_5$,
  and the tested words use no $h_5$.
* The mixed tests have multiplicities $(15,3,1)$ and
  $(m,5,0)$ at $`Q_2,Q_5,a_2/Q_5`$, where $m=226,79,86$.
  The test at 4 has two $Q_2$ and a reciprocal. In comparison
  with a row-5 integer test the count of $Q_2$ changes, as does
  the main count. The other digit can match only if the integer
  tail is a single $`a_2/Q_5`$, absent from these tests. The row-5
  $B,D$ tests change both $`h_5,l_5`$ and at least $Q_2$.
* For the stable $T,U$ tests take more than two padding ones.
  Their two nonunit entries in the support are respectively
  $`Q_5,a_3/Q_5`$ and $`Q_2,a_3/Q_2`$, with multiplicities $2,1$.
  They differ at three places from two ones, and at four nonunit
  places from each other. Every other test changes at least two
  nonunit counts, as seen from the preceding lists. In particular
  the reciprocal test at 4 changes the reciprocal and $`a_3/Q_2`$
  against $U$.

The checks of integer counts use the actual words, even when
they are outside the original cover.

## 3. Integer rows and arbitrary free values

The proof needs only a few hundred small groups per row. All the
arithmetic is in [count_below.py](count_below.py). It uses the
[full longest words](longest-ties.md). Put $C(k)=k(k-1)/2$ and
$`C(k)<M\le C(k+1)`$. When $kc\ge1.91$ the
[moving boundary](../nearcritical/line-ties.md) already gives
only stable and reciprocal choices. Below this line use
[selection up to 999](selection-middle.md) and
[selection thereafter](switch-thousand.md). In particular
`offers(M)` lists all price tests needed for the optimum, with
one common price for all longest words at a winning integer index.
This uses the correction at 67 and the three replacements at
$213,1894,1895$. Stable choices are tested separately.

### Finite reduction

For upper bounds fix a label $d=5,6,7$ and take $c\ge h$, where
$h$ is the lower rational bracket of the **first** loss of an
integer family in this label. It suffices to consider
```math
66\lt M\le B=C(\lfloor1.91/h\rfloor+1).
```
At an integer optimum take $M$ to be the highest score at its
price, by Section 2. If the winning index is $p$, then
```math
H_d(p-1)\lt M\le H_d(p)+2,\qquad
H_d(p)=dC(\lfloor p/d\rfloor)+\lfloor p/d\rfloor(p\bmod d)
```
by selection and the [integer menu](../cert/inverse-menu.md).
Thus the range of $p$ in `indices` suffices.

Let $n$ be the length, $R=\lfloor(p-n)/(d-1)\rfloor$ and $U=p-dR$.
There is a word with $R$ main entries and $U$ unit digits of length
$R+U\ge n$. Its score $D=dC(R)+RU$ cannot exceed $M$ by maximality.
The [longest-partition bound](one-table.md#2-two-index-choices-really-suffice)
now gives
```math
0\le M-D\le3,\qquad U(U-d)\le p(p-d)-2dM+6d\lt 2p+6d.
```
In particular $U\le d+\lfloor\sqrt{2p+6d}\rfloor$ and
$n\le N=\lfloor(p+(d-1)(d+\lfloor\sqrt{2p+6d}\rfloor))/d\rfloor$.

One inexpensive filter discards whole indices. Set $`M_*=H_d(p)+2`$.
Use $j=1$ or an integer label $`j<d`$. Let $q$ be the first index
with $`H_j(q)\ge M_*`$, so $q$ is the least qualifying number of
ones for $j=1$. The main and reciprocal word has price at most
$qQ_j/j$. Divide the row-$d$ price by $Q_j$ to get a lower bound
```math
Z(c)=\frac{p-Nc}{\sqrt{(d-c)(j-c)}}.
```
The sign of $Z'$ is the sign of
$p(d+j)-2djN+c(N(d+j)-2p)$. If this is nonnegative at both
0 and $1/80$ and $`Z(h)>q/j`$, discard $p$.

For each remaining $p$, `tests` loops over the indicated $U\equiv p \bmod d$ and $M=D+g$, $0\le g\le3$. Keep the selected integer
index only. Its longest words all have the same length. Deduplicate
using the $U$ of this length, and discard groups whose best score
exceeds $M$. This leaves **770, 528, 194** groups for $d=7,6,5$.
The reduction is needed only for the upper bounds. Any finite
subset of tests suffices for a certified lower bound.

### Two tests at each switch

Suppose a line of the table claims a drop from $n$ to $n-1$
in this row at $t$, bracketed by $`l<t<r`$. Its distinguished
labels are $`x_*,y_*`$, including indices, words or lengths.
For a group with integer price $x$, let $Y$ be the other offers.

1. For the **lower** bound restrict to the 28 targets in
   `LOWER` in the certificate. Keep a group if $`x<y`$ on $`[0,r]`$
   for every $y\in Y$, with the exception of the exact pair
   $`(x_*,y_*)`$. This pair has $`x_*<y_*`$ before $t$. The tests
   therefore force a choice from every retained group for every
   $`0<c<t`$. The code verifies $`kr<1.91`$ here.
2. For the **upper** bound discard a group if some $y\in Y$ has
   $`y<x`$ throughout $`[l,1/80]`$ or if the pair is $`(x_*,y_*)`$.
   At $t$ itself the other offer suffices. Every group that
   could still be needed on $`[t,1/80]`$ is retained.

In row 6 include [the early test at 38](../plusone/ninth-row.md)
as a single group when applicable. This is word `2334` with two
main entries. The comparison with the reciprocal price of row 3
puts its switch in $(0.0088,0.008805)$, between two integer losses.
For row 5 the test at 632 forces at least one family even after
the loss at 4101. Its two words use 15 main entries with digits
`223` or 16 main entries with digits `11`.

The finite decision in `cover` is exact. Erasing any two positions
from a multiplicity vector gives a key consisting of those positions
and the remaining counts. This describes one family, covering
every group with at least one vector of the same key. A free value
outside the alphabet can be replaced by any unused position without
losing coverage. Delete keys whose covered groups are contained in
another key's groups. Pick a still uncovered group, branch over all
keys covering it and decrement the number allowed. Each stage
fails with $n-1$ for the lower groups and succeeds with $n-1$ for
the upper groups. Before the first loss, the original cover gives
the upper bound. After each loss the cover just found works
simultaneously for all later shifts in the range.

### Why simple deletion first fails

Write $i:W$ for free digits $i,7$ with fixed word $W$ in row 7.
At $1/12500$ the following tests force every one of the original
seven if restricted to that table. The check `old_table` uses
all alternatives. Each has a copy of $Q_7$. No other family in
the original table can supply this coordinate by the support
comparisons in Section 2, with the additional observation that
the omitted $1/h_6$ is smaller than one.

| Family | $1:-$ | $1:24$ | $1:224$ | $4:22$ | $3:5$ | $4:222$ | $4:2$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Target | 193167 | 3446639 | 3446640 | 193170 | 193171 | 9721944 | 1483630 |

Yet starting exactly at the first row-7 loss one can keep the
first four and replace the last three by
```math
5:3333,\qquad 2:4444 .
```
The latter family takes both `2224444` and `24444`. At 9721945
the former can use `333355` in place of `244444`. The check in
`counted` verifies all remaining groups. Outside row 7 the tests
at this shift still require 28 families. The previous deletion of
$6D$ does work within the original table. Thus the first difference
between the two counts begins at the loss at 335885. Indeed the
seven tests just displayed still force the original entries at
that loss, as checked on the entire interval through $1/12500$.

## 4. Fixed tails

The remaining deletions and the return are verified by
`fixed_tests`. For $5D,3G,213$ the identified witness wins from
zero up to the stated crossing. For the first run with free
$`Q_2,Q_5`$ and empty fixed part, the witnesses are 54290 through
$1/500$ and then 7397 up to its crossing. For the second run
the witness is 8650 between its two crossings. The check requires
strict comparisons to all other offers throughout each interval,
except at the prescribed crossing with the identified competitor.

For upper bounds, 213 needs just its own comparison. For the other
families, `fixed` examines all relevant cells on the intervals of
claimed absence, enlarged to the outer rational brackets except
for the identified boundary tests. The fixed cells to exclude are

* $`D_4,D_5,D_7`$ in row 5,
* $G$ in row 3,
* $`A_5,A_6`$ in row 2 and $`E_{3,0},E_{4,0}`$ in row 5.

Use $M=H_d(p)+g$ at the **actual** score, so for $A_6$ take
$g=3$. The exceptions at 213 and 1895 in row 2 were settled by
the selection theorem. The bound $B$ and the range of indices
follow as in Section 3. All these prices are increasing and
at zero exceed $(p+1/4)/\sqrt d$ by the
[fixed offsets](switch-small.md). Indeed $Q_i$ increases for
$`i>1`$. In a $D$ tail $h_d$ increases and $`s h_d>2/h_d`$ for
$s\ge4$. In $G$ use that $`x=\sqrt{a_3/a_2}>1`$ increases and so
does $2x+1/x$. Thus the pure-ones test used before any polynomial
comparison is valid. At 4097 in the final interval the check splits
at $7/1000$, using row 5 first and the stable second jump afterwards.

These tests exclude every discarded price strictly except at
its stated endpoint. For all the equalities used for deletion,
choose the surviving price there. The table brackets are disjoint,
so at a single shift all exceptional substitutions are in the
same direction. A survivor tied at a given highest score is again
an optimum at that score. This proves the endpoint convention,
including the two rises.

## 5. Verification with integers

Run `python -B count_below.py` in this directory with Python 3.10
or later. The only local dependency is [longest.py](longest.py).
The certificate ends with `Verified.`

The function `terms` gives the original price as
$(\sqrt L+\sqrt R)/\sqrt D$ by direct substitution, with $`D>0`$.
Multiplication by the common $\sqrt{1-c}$ preserves comparisons.
After squaring and clearing denominators the difference has
sign equal to the sign of $a+\sqrt b-\sqrt e$ for polynomials
$a,b,e$. Put
```math
v=a^2+b-e,\quad z=a^2+e-b,\quad
w=v^2-4a^2b=z^2-4a^2e.
```
For $b=e$ compare $a$. Otherwise either of the following is
sufficient for strict negativity by squaring nonnegative sides.

* $`v<0`$ and $`w>0`$, giving $`\sqrt e>|a|+\sqrt b`$.
* $`a<0`$ and either $`z>0`$ or $`w<0`$, giving $`|a|+\sqrt e>\sqrt b`$.

All switches checked in `root` have at most one nonzero radical
after squaring. The necessary equality polynomial is $a$ when
$b=e=0$, $z$ when $`e=0<b`$, and $v$ when $`b=0<e`$. Opposite strict
signs of the price difference at the bracket endpoints prove
existence. Uniqueness follows by one sign variation for the
necessary polynomial after the following substitution.

With $S=10^{12}$, `shift` returns the coefficients in $t$ of
```math
[S(1+t)]^{\deg P}\,
P\left(\frac{l+rt}{S(1+t)}\right).
```
Use $0\le t\le\infty$ for $`[l/S,r/S]`$ and Descartes' rule for
the open interval. Strict common coefficient signs give strict
inequalities throughout the closed interval. The coordinate test
allows a zero at the left end 0 and checks the leading coefficient
at the right end separately. No numerical root approximations
enter the tests.
