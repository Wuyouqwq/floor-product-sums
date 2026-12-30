# Eleven minimizers, eight exact hits, six at a right endpoint

Here the shift is fixed when we count lists. If the shift can vary at
fixed $M$, see [the eight possible scores](sharp/score-range.md) and
[the shifts with an exact hit](sharp/exact-components.md).

Use $`B_c,S_c`$ from [the minimum sum problem](closure.md). Write
$C(k)=\binom k2$ and $`C(k)<M\le C(k+1)`$. Ignore zeros and permutations.
At the single sum $S_c(M)$ define

* $A$ as the number of lists with score at least $M$,
* $E$ as the number of these lists with score exactly $M$.

A **right endpoint** means $`S_c(M+1)>S_c(M)`$. Equivalently $A=E$.
An overshooting minimizer is a witness for the next target at no
extra cost. The [exact-score lemma](tailopt/exact-targets.md) proves
that $S_c(M)$ is always the infimum for exact score $M$, attained
precisely when $`E>0`$.

For the [first occurrence of each bound](sharp/first-records.md) and
the [number of targets attaining it](sharp/record-density.md), one
can describe both sides of a switch by quadratic forms. Restricting
to [rational shifts](sharp/rational-records.md) lowers all three
maxima. See also the [19 quadratic sequences](sharp/persistent-ties.md)
for large ties lasting over an interval and the
[table of frequencies](sharp/tie-frequencies.md) for every threshold.

## Sharp bounds

**Theorem.** For every $`0<c<1`$ and every positive integer $M$,
```math
A\le11,\qquad E\le8,\qquad A=E\ \Longrightarrow\ A\le6.
```

All three constants are sharp. At most four lists minimize on
$k\le11$ or for $c\ge1/20$. On $12\le k\le999$ the sharper
bounds are $(10,6,5)$. The [moving boundary](nearcritical/line-ties.md)
gives at most three throughout its own range.
The examples attaining the global bounds can have $k$ arbitrarily
large and $c$ arbitrarily small, with the shift varying by target.

| Row contributions $(A,E)$ | Total | Meaning |
|---|---|---|
| $(8,5)+(3,2)$ | $(11,7)$ | Most minimizers |
| $(7,6)+(3,2)$ | $(10,8)$ | Most exact hits |
| $(5,5)+(1,1)$ | $(6,6)$ | Most lists at a right endpoint |

All three [row 7 and row 6 crossings](sharp/seven-six.md) occur for
infinitely many different targets, even at shifts of algebraic degree
three. In fact each has $\gg X^{1/8}$ distinct targets up to $X$.
The shifts satisfy $`0.05<ck<0.1`$. A different [row 6 and row 3 crossing](sharp/eleven-three.md)
gives $(11,6)$ with a **unique** highest-scoring list at this same sum.
There is also a [row 7 and row 2 construction](sharp/endpoint-ties.md)
of six at a right endpoint.

## Proof

For $k\ge1000$ and $ck\ge1.91$ there are at most two minimizers
by the [moving boundary](nearcritical/line-ties.md). For smaller $ck$
the [concentration and rescaling theorems](thousand.md) place **every**
minimizer at one of the [seven row prices](seven-rows.md). These
classifications apply to the inequality constraint even if a cheaper
target is being overshot. The [rational](sharp/rational-thousand.md)
and [irrational](sharp/irrational-thousand.md) exclusions show that
at most two distinct row prices can agree at the minimum.

The stable row 1, row 4 and each selected positive offset supply only
one list each in this range. An integer-label row $i$ uses one index
$p$. Its lists are all longest qualifying partitions of $p$ into
parts $1,\ldots,i$. The cost in original units is $(p-cn)/\sqrt{i-c}$
for length $n$. Put
```math
p-n=(i-1)R+H,\qquad 0\le H\le i-2,\qquad U=p-iR .
```
Here are the [single-row bounds](sharp/longest-ties.md). In each
triple the entries bound $A$, $E$, and $A$ when $A=E$, respectively.

| Row | All $U$ | $U\ge13$ |
|---:|---:|---:|
| 2 | $(1,1,1)$ | $(1,1,1)$ |
| 3 | $(3,2,2)$ | $(2,1,1)$ |
| 5 | $(2,2,2)$ | $(2,1,1)$ |
| 6 | $(9,6,4)$ | $(3,2,1)$ |
| 7 | $(8,6,5)$ | $(3,2,2)$ |

**The lower label in a tie.** Suppose labels $`e<d`$ tie and $e$
uses an integer test. Then $`e\in\{2,3,5,6\}`$. Let $L=\sqrt{2M}$
and $`x_i=(p_i-i/2)/\sqrt i-L`$ for the selected index $p_i$ in
each of these two rows. By [the crossing theorem](sharp/switch-thousand.md),
the intercept of label $e$ must be at least that of label $d$.
Indeed the higher label has a strictly positive relative derivative
at every crossing. The intercept is $p_e/\sqrt e$ at the integer
test and at least $p_d/\sqrt d$ in the higher row, including a
positive-offset tail. The index bounds of the same proof give
```math
x_e\ge x_d+(\sqrt d-\sqrt e)/2\gt -.0031+.098\gt .094 .
```
If $U\le12$, put $p=p_e$. The partition with $R-1$ main labels
and $U+e$ unit labels has the same index and strictly greater
length. Here $R\ge1$ since $p\ge\sqrt{2eM}$ and $k\ge1000$.
That partition cannot qualify, so
```math
M\gt e C(R-1)+(R-1)(U+e)
  =\frac{p(p-e)-U(U-e)}{2e}-U.
```
Hence $`2Lx_e+x_e^2<(U+e/2)^2/e\le84.5`$. This contradicts
$`L>999.5`$. Thus $U\ge13$, as claimed.

Add the general bound at the higher label to the restricted bound at
the lower one, allowing a singleton for any noninteger type. At a
global right endpoint every tied row must itself have all its
minimizers scoring exactly $M$. For higher label 6 the resulting
bounds are $(9+2,6+1,4+1)$. For label 7 they are $(8+3,6+2,5+1)$.
All lower labels give smaller bounds. This proves the claim for $k\ge1000$.

For $12\le k\le999$, $`c<1/20`$ and $`ck<1.91`$, the
[all-target theorem](all-targets.md) places every minimizer in
the full candidate class. The [middle-row count](sharp/ties-middle.md)
therefore gives $(10,6,5)$, including examples attaining all three
individual bounds. At $ck\ge1.91$ use the moving boundary.
Under the [local continuation criterion](closure.md)
$10^{42}c(k+2)^8\le1$ even $(9,6,5)$ suffices, since there is a
single lattice index or a fixed list. For the first targets see the
[small equality cases](nearcritical/small-ties.md), the
[early jumps](plusone/early-jumps.md), [rows 9–11](plusone/ninth-row.md)
and [integer endpoints](plusone/integer-endpoints.md). These give at
most four lists in $k\le11$ at **any** shift. For $c\ge1/8$ the
[moderate-shift equality cases](nearcritical/moderate-ties.md)
and the stable theorem give at most three for $k\ge12$.

For $`1/20\le c<1/8`$ and $k\ge12$ apply the
[coverage theorem](nearcritical/thirteen.md). The baseline and the
first jump cannot both minimize. Each reciprocal row contributes
at most one list. Indeed $dC(H)+Ht\le H_d(dH+t)$, so only index
$p_d$ can win by [the two-index bound](sharp/one-table.md).
At this index the cost strictly increases with $H$. The only
additional lists occur in rows 14 and 16. At 92 the two row-3
lists can tie the first jump. At 93 the special list can tie the
row-2 offer. At 125 the two replacements can tie the reciprocal
list scoring 126 and, at $c_{125}$, the seventeen ones. The
[price comparisons](nearcritical/nine.md) therefore give at most
four lists, attained at $c_{125}$.

## Examples that use only rational shifts

For $`0<c\le10^{-67}`$ the following choices already attain the three
single-index bounds. The ordinary indices are checked by the
[ordinary minimum formula](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).
The counts and partitions are in the [longest-word table](sharp/longest-ties.md).

| Target | $(d,p)$ | $(A,E)$ | Right endpoint |
|---:|---:|---:|---|
| 15,263 | $(6,431)$ | $(9,5)$ | No |
| 15,765 | $(6,438)$ | $(8,6)$ | No |
| 193,168 | $(7,1648)$ | $(5,5)$ | Yes |

Run `python -B inverse.py 15263 1e-140 --ties` to see the first example.
The nine lists have three distinct scores. Returning just one witness
per principal value would hide eight of the nine minimizers.
