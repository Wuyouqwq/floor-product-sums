# Seven prices suffice above 499,500 points

For the formula without a size restriction use [the all-target theorem](all-targets.md).
The estimates here also feed into [the sharp tie counts](ties.md).

Write $C(k)=k(k-1)/2$. For a positive integer $M=C(k)+j$ with
$1\le j\le k$, minimize
```math
\sum_i x_i\quad\text{over finite nonnegative lists with}\quad
\sum_{i\lt l}\lfloor x_i x_l+c\rfloor\ge M.
```
Normalize by $`x_i=\sqrt{1-c}\,y_i`$. Let $T$ denote the minimum
normalized sum, $a_i=(i-c)/(1-c)$, $`Q_i=\sqrt{a_i}`$ and
$\lambda=kc$. By [sampling](finite-method.md), $`k<T\le k+1`$.
Omit zeros and ignore order.

**Theorem.** At every $`0<c<1`$ and $k\ge1000$ (equivalently
$`M>499500`$) the following rule gives the minimum and all minimizers.
The labels winning on successive open intervals of $c$ strictly
decrease and end at 1. Each of the 64 possible paths occurs
[infinitely often](seven-rows.md).

1. For $`0<\lambda<1.91`$ take the least of the [seven prices,
   Section 1](seven-rows.md). At each label use its first qualifying
   index and first successful test. Keep **every** winning label.
   For an integer test keep [all longest qualifying partitions](sharp/longest-ties.md).
2. For $`1.91\le\lambda<6-2\sqrt2`$ only label 1 (the stable price)
   and the [reciprocal pair of label 2](nearcritical/line-ties.md)
   are needed. Retain both when equal.
3. For $\lambda\ge6-2\sqrt2$ use the [stable price](stable-formula.md)
   alone, with its [equality cases](tailopt/exact-targets.md).

In steps 2 and 3 the stable price is $k+1$ for $`j>2`$ and
$k+\min(1,\tau_j)$ otherwise, with
```math
\tau_1=\min(2Q_2-2,\ 2Q_5+a_3/Q_5-5),\qquad
\tau_2=\min(4Q_5-8,\ 2Q_2+a_3/Q_2-4).
```
Retain tied alternatives even at excess one. For example
$k=1000$ and $`\lambda<6-2\sqrt2`$ still allow the second minimum
to switch its cheaper tail. Step 1 lies below both switches.
Multiply the winning sum and every entry by $\sqrt{1-c}$ to
return to original coordinates.

## Proof

The [moving boundary](nearcritical/line-ties.md) includes the
entire row as soon as $\lambda\ge1.91$. Together with the
stable classification it proves the last two steps. Assume
$`0<\lambda<1.91`$. Take any minimizer, without assuming it scores
exactly $M$ or that $`T<k+1`$.

The [block theorem](maxgain/anchor-refined.md) gives either a
group of exact copies of $Q_d$, or a bound on the mass far from
the integers 1 and 2. The required hypotheses of the subsequent
classification can be read directly from the two rows of the table.
The entries are fractions of $k$ in **mass**, not counts.

| Contribution of exact copies | $d=2$ | $3$ | $5$ | $6$ | $7$ |
|---|---:|---:|---:|---:|---:|
| Lower bound when this block is selected | .30 | .30 | .25 | .45 | .60 |
| Needed for [rescaling](maxgain/rescale-refined.md) | .15 | .16 | .22 | .28 | .34 |

In the first case rescaling and its reverse operations give exactly
the integer partitions and fixed tails prescribed at that label.
In the second case the mass outside $`[1,1.097]\cup[Q_4,2.097]`$ is
below $0.24k$. These intervals lie in $`[1,4/3]\cup[Q_4,Q_5)`$.
The [integer concentration theorem](maxgain/integer-refined.md)
therefore forces a stable list or the row-4 list. This proves
exhaustiveness for **every** minimizer. The finite checks used
in obtaining the tables make this a computer-assisted theorem.

The [ordered comparison](sharp/switch-thousand.md) selects just
one price at each label and preserves every global minimum.
If $`d>h`$ and $`T_d\le T_h`$ then
$`d(T_d-T_h)/d\lambda>0.00006`$. Thus every crossing is one-way.
The continuation with labels 2 and 1 preserves the order, including
at $\lambda=1.91$. The condition on the prices matters. At
$k=1066$, $M=567676$ the slopes of two affordable prices have
the reverse order when $c$ is close to zero.

## Families and forward maxima

Let $R_2(c;K)$ be the fewest families of [the stated form](closure.md)
needed for one minimizer at each $`M>C(K)`$. For any fixed integer
$1000\le K\le10000$,
```math
R_2(c;K)\le30,\qquad
R_2(c;K)=30\quad\Longleftrightarrow\quad 0\lt c\lt c_{30},
```
where $c_{30}=3.4639896\ldots\cdot10^{-6}$ is the
[explicit crossing at 211470054](sharp/thirtieth.md).
At and immediately above it, through $3.47\cdot10^{-6}$, the count
is exactly 29.

Indeed if $cK\ge1.91$, at most four families suffice, one for
the baseline, two for the cheaper stable choices and one for
the reciprocal pair. Otherwise $`c<0.00191`$, and the same
[thirty families](sharp/two-multiplicities.md) work throughout.
The [deletion proof](sharp/thirty-cutoff.md) removes one of them
from $c_{30}$ onward, including on rows below 10000. The lower
bounds use [the same 34 tests](sharp/thirtieth.md), all on rows
at least 10000.

For normalized sums $`S\in[k,k+1)`$, start with $C(k)$. If the
maximum is larger, use the inverse theorem at the maximum itself.
One minimizing list fits $S$, so the [two-index reduction](sharp/one-table.md)
and [integer menu](cert/integer-menu.md) give the maximum in
at most 39 evaluations. The conclusion supplies one maximizing
list and all inverse minimizers. At an interior point of a
forward plateau other maximizing lists may exist.

The [earlier proof above 49,995,000 points](ten-thousand.md)
includes a stronger unconditional slope estimate at that cutoff.
