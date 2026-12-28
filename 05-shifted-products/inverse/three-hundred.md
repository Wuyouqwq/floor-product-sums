# The formula for every target above 44,850

The [full proof](all-targets.md) uses this result as its large-row
step and covers the smaller targets separately.

Let $`0<c<1`$ and $M=C(k)+j$ with $C(k)=k(k-1)/2$, $1\le j\le k$.
Use the normalized coordinates and minimum sum $T$ of the
[problem statement](closure.md).

**Theorem.** For each $k\ge300$, the following rule gives the
minimum total and **all** minimizing lists for a score at least
$M$. Keep every least-price list and ignore permutations and zeros.

* If $ck\ge1.91$, use the [moving-boundary formula](nearcritical/line-ties.md).
  It compares the baseline, the stable price and one reciprocal
  price. At $ck\ge6-2\sqrt2$ the stable solution suffices.
* Otherwise use the first successful test at the first qualifying
  index in each of the [seven rows](seven-rows.md#1-constructing-the-curves).
  Use the full stable minimum at label 1, with both equal cases at
  a switch. In particular take the cheaper of $4Q_5-8$ and
  $`2Q_2+a_3/Q_2-4`$ for the second stable jump. At a winning
  integer test take every [longest partition](sharp/longest-ties.md).

There are at most seven prices to compare after the within-label
choices. A forward query with normalized sum $`S\in[k,k+1)`$
takes at most 39 evaluations by the [integer menu](cert/integer-menu.md).
The [theorem from row 1000](thousand.md) also gives the one-way
order of label changes on that smaller domain.

## Why there is no missing minimizer

Fix $`ck<1.91`$ and take any minimizing list, with its actual score
$B\ge M$. By [sampling](finite-method.md), $`k<T\le k+1`$.
The three reductions below include both equality at the upper
endpoint and scores exceeding the target. Since $`c<1.91/300<0.0064`$,
use [the exact-block theorem](maxgain/anchor-further.md). It gives
at least one of the following alternatives.

1. Exact copies of $Q_d$ account for at least the fraction of $k$
   in the first row of this table. The second row gives the
   corresponding hypothesis of [the rescaling theorem](maxgain/rescale-further.md).

   | $d$ | 2 | 3 | 5 | 6 | 7 |
   |---|---:|---:|---:|---:|---:|
   | Available mass divided by $k$ | .21 | .17 | .16 | .27 | .37 |
   | Required mass divided by $k$ | .12 | .11 | .15 | .18 | .24 |

   The inequalities hold column by column. Thus the list is an
   integer partition in that label or one of the fixed tails with
   a variable number of main entries.
2. The mass outside $`[1,1.08]\cup[Q_4,2.08]`$ is below $0.24k$.
   The [integer theorem](maxgain/integer-further.md) only needs the
   same bound outside $`[1,4/3]\cup[Q_4,Q_5)`$, a larger set. Hence
   the list is a stable one or has label 4.

This proves completeness of the [candidate table](sharp/one-table.md).
The [selection proof below 1000](sharp/selection-middle.md) has
three target exceptions, all at $k\le62$. The [comparison for
larger rows](sharp/switch-thousand.md) has none. Thus the displayed
price rule preserves every global minimum. This is a computer-assisted
proof. The three reductions include the finite checks on which
they rely.

For the forward assertion use the inverse rule at the largest
attainable score if that score exceeds $C(k)$. The integer menu
compares two indices for each of five labels, together with 28
padded tails and one stable value. This gives one maximizing list.
It need not describe every maximizing list in the interior of a
plateau.

## Family count

For any fixed integer $300\le K\le10000$ the least number
$R_2(c;K)$ of [two-multiplicity families](closure.md) supplying
one minimizer per $`M>C(K)`$ satisfies
```math
R_2(c;K)\le30,\qquad
R_2(c;K)=30\quad\Longleftrightarrow\quad 0\lt c\lt c_{30}.
```
It is exactly 29 for $c_{30}\le c\le3.47\cdot10^{-6}$.

Use the [same lower tests](sharp/thirtieth.md) throughout.
If $cK\ge1.91$, at most four families are needed. Otherwise
use the [thirty families](sharp/two-multiplicities.md). The
[deletion of the row-6 tail](sharp/thirty-cutoff.md) frees a
family whenever $c\ge c_{30}$. Beyond the second stable switch
$c_B=0.0027503031\ldots$ use the [replacement in Section 3](sharp/one-table.md#3-reusing-one-of-the-36-families).
It exchanges the family for words with free digit 3 and fixed
digit 5 in row 7 for the extra stable alternative. This is
independent of the deletion at row 6. Both lower bounds follow,
including at the exact crossing.
