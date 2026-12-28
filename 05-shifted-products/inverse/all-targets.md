# A formula for every target and every positive shift

For $`0<c<1`$ and a positive integer $M$, minimize the sum of any
finite list of nonnegative real numbers subject to
```math
B_c(x)=\sum_{i \lt j}\lfloor x_i x_j+c\rfloor\ \ge M .
```
Call the minimum $S_c(M)$. Throughout, ignore permutations and zeros.

**Theorem.** For $`M>66`$, at most seven prices give $S_c(M)$.
The choice of entries and their multiplicities in each test is
determined by $M$ alone. Label 1 takes a minimum of up to three
expressions. At every minimum keep all tied tests and all longest
partitions in a winning integer test. This returns **all** minimizers.
For $M\le66$ use the short tables in Section 3.

All formulas apply to real shifts, including the crossing points.
The proof uses finite computations. The [inverse query](inverse.py)
works with exact fractions. The [family count](closure.md) concerns
the different question of how many families must be kept to supply
**one** minimizer at every target for the same $c$.

To evaluate a case, see [the exact query guide](queries.md). For fixed
$M$ the graph of the minimum has [at most nine analytic pieces](sharp/pieces.md).
The [switch rule](queries.md#all-minimizers-at-a-switch) describes all
lists at their endpoints. An [explicit asymptotic formula](sharp/exact-density.md)
counts the targets for which some positive shift admits an exact hit.

## 1. The formula for $`M>66`$

Put $C(k)=k(k-1)/2$ and write $M=C(k)+j$ with $1\le j\le k$.
Thus $k=\lfloor(1+\sqrt{8M-7})/2\rfloor$. Use normalized coordinates
$y=x/\sqrt{1-c}$ and set
```math
a_i=\frac{i-c}{1-c},\qquad Q_i=\sqrt{a_i},\qquad
h_i=\frac{a_{i-1}}{Q_i}.
```
A bracketed exponent means repetition. The price of a test is the
sum of its normalized entries. The answer in the original units is
```math
\boxed{S_c(M)=\sqrt{1-c}\ \min T_d(c)} .
```
The following rules specify which prices $T_d$ to include.

**Label 1.** Always offer $k+1$ ones. At $j=1,2$ take the least
price among these ones and the corresponding two alternatives
below. Add $k-A$ ones to each displayed list.

| $j$ | $A$ | Entries before adding ones |
|---:|---:|:---|
| 1 | 2 | $`Q_2,Q_2`$ |
| 1 | 5 | $`Q_5,Q_5,a_3/Q_5`$ |
| 2 | 4 | $`Q_2,Q_2,a_3/Q_2`$ |
| 2 | 8 | $`Q_5^{[4]}`$ |

**Label 4.** Use only for $j=1,2$. Take
```math
a=j+1+2[k\text{ even}],\qquad n=(2k+1-3a-j)/4,\qquad
T_4=nQ_4+a h_4+j/h_4.
```
The three multiplicities are $n,a,j$.

**Labels $d=2,3,5,6,7$.** Write $H_d(dn+r)=dC(n)+nr$ for
$`0\le r<d`$. The first index $q$ with $H_d(q)\ge M$ is
```math
n=\left\lfloor\frac{1+\sqrt{1+8\lfloor M/d\rfloor}}2\right\rfloor,
\qquad q=dn+\left\lceil\frac{M-dC(n)}{n}\right\rceil .
```
Start at $p=q-1$. Set $r=p\bmod d$ and $g=M-H_d(p)\ge1$.
Look up the $g$-th entry of the appropriate cell, counting from 1.
If the cell is too short, use $I$ at $q$ instead.
The table contains no shift-dependent choices.

| $d$ | $r=0$ | $r=1$ | $r=2$ | $r=3$ | $r=4$ | $r=5$ | $r=6$ |
|---:|:---|:---|:---|:---|:---|:---|:---|
| 2 | $`A_3,A_6,A_6`$ | $`A_5,A_4`$ | | | | | |
| 3 | $B_4,G$ | $B_3$ | $B_2$ | | | | |
| 5 | $I,D_7$ | $`B_5,E_{3,1}`$ | $`B_4,D_5,E_{4,0}`$ | $`B_3,D_4`$ | $`B_2,E_{3,0},E_{4,1}`$ | | |
| 6 | $I,I$ | $I,D_7$ | $I,D_6$ | $I,D_5$ | $I,D_4$ | $I,D_3$ | |
| 7 | $I,I$ | $I$ | $I$ | $I$ | $I$ | $I$ | $I$ |

Two instructions complete the lookup.

* If the chosen tail would require a negative number of $Q_d$'s,
  use $I$ at $q$. This occurs at $M=67,d=6$.
* At $d=2$, for $M=93,213,1894,1895$ use $I$ at $q$ in place of
  $A_6$. The resulting counts of $`Q_2,1/Q_2`$ are respectively
  $(8,5),(12,7),(38,13),(38,13)$.

**The meaning of $I$.** At the chosen index $p$ (possibly replaced
by $q$), take a longest partition of $p$ into $`b_i\in\{1,\ldots,d\}`$
with $`\sum_{i<l}\lfloor b_i b_l/d\rfloor\ge M`$.
If its length is $N$, use
```math
y_i=a_{b_i}/Q_d,\qquad
T_d=\frac{p-Nc}{\sqrt{(1-c)(d-c)}} .
```
Thus a typical answer in the original units is $(p-Nc)/\sqrt{d-c}$.
The [integer rule](cert/inverse-menu.md) finds $N$ by one integer
square root and a bounded table. The [longest-word rule](sharp/longest-ties.md)
returns every qualifying partition of this length. Neither requires
enumerating the partitions of $p$.

**All other cells.** Take the listed tail $Y$ and $(p-b)/d$ more
copies of $Q_d$. Here $b$ is its total label against one main entry
at zero shift. In particular it is held fixed as $c$ varies.

| Name | $Y$ | $b$ |
|:---|:---|---:|
| $A_s$ | $`Q_5^{[s]},(a_2/Q_5)^{[s\le4]}`$ | $`3s+[s\le4]`$ |
| $B_s$ | $`h_d^{[s]},1/h_d`$ | $(d-1)s+1$ |
| $D_s$ | $`h_d^{[s]},(1/h_d)^{[2]}`$ | $(d-1)s+2$ |
| $E_{s,v}$ | $`Q_2^{[s]},(a_2/Q_5)^{[v]}`$ | $3s+2v$ |
| $G$ | $`\sqrt{a_2/a_3},(\sqrt{a_3/a_2})^{[2]},\sqrt{a_2a_3}`$ | 9 |

**One extra test, only at 213.** Include
```math
\left(\left(\sqrt{a_3a_5/a_7}\right)^{[7]},
      \left(\sqrt{a_3a_7/a_5}\right)^{[4]},\sqrt{a_5a_7/a_3}\right).
```
Here $j=3$, so label 4 is absent. This leaves at most seven prices.

## 2. An example with two different scores at the crossing

At $M=381$ the entire answer is
```math
\boxed{S_c(381)=\min\left\{
15\sqrt{2-c}+\frac{17-4c}{\sqrt{5-c}},\quad29\sqrt{1-c}\right\}.}
```
The first list consists of 15 copies of $\sqrt{2-c}$, three of
$\sqrt{5-c}$ and one $(2-c)/\sqrt{5-c}$. It scores 381 on the
winning interval. The second consists of 29 copies of $\sqrt{1-c}$
and scores 406. They tie only at
$c=0.02236715881712292831\ldots$. Below that shift only the first
minimizes, above it only the second does.

Indeed the first list is forced up to $1/80$ by the
[small-shift comparisons](sharp/count-below.md#2-how-the-count-splits).
The [comparison at 381](sharp/thirteen-range.md) continues it up
to equality with the ones and rules out further ties there. Its
normalized price is strictly increasing. The normalized minimum is
nondecreasing since every positive demand threshold is nondecreasing.
After it reaches 29 only ones can minimize, by the
[integer endpoint lemma](plusone/integer-endpoints.md).
The stated digits follow by squaring with signs checked, at
$10^{22}c=223671588171229283123$ and the next integer.

## 3. The first 66 targets

In normalized units always include $k+1$ ones. Use the following
tables for the stated targets, taking every listed minimizer at a tie.

| Target range | Additional tests |
|---:|:---|
| 1–21 | [Ten entries of the small table, including two extra endpoint lists](nearcritical/small-ties.md) |
| 22–36 | [Five prices and their lists](plusone/early-jumps.md) |
| 37–66 | [Rows 9–11, including extra lists at 39 and 51](plusone/ninth-row.md) |
| 22–66 at price $k+1$ | [All nonconstant endpoint lists](plusone/integer-endpoints.md) |

In particular, returning a single list at a given price can hide
other solutions, including ones of a different score.

## 4. Proof of completeness for $`M>66`$

First consider $`0<c<1/20`$ and $`ck<1.91`$.
For $k\ge300$ the [large-row proof](three-hundred.md) already
classifies every minimizer. Here is the proof for $`12\le k<300`$.
It also works up to 999 independently of that theorem.

Take **any** minimizer $y$. By [sampling](finite-method.md) its sum
$T$ lies in $`(k,k+1]`$ and its actual score lies in
$`[M,C(k+1)]`$. It minimizes also at that actual score. Write
$f(v)=\lfloor(1-c)v+c\rfloor$ and $`A=\sum_i f(y_i)`$.
If $A\ge k$, the stable classification at the start of
[the boundary proof, Section 2](nearcritical/line-ties.md#2-the-endpoint-at-the-stable-price)
gives label 1. This step only needs the upper bound $k+1$, the
competing stable list and the endpoint lemma.

For $A\le k-1$, prescribe all pair scores $`m_{ih}=f(y_i y_h)`$.
Minimize $`\sum_i x_i`$ subject to $`x_i x_h\ge m_{ih}`$ on positive
demands. This is an auxiliary **ordinary** realization $x$. It
is unique. Its ordinary score can exceed $\sum m_{ih}$, and we
make no assumption that it minimizes for an ordinary score target.
Write $`B_d=\sum_i\lfloor\sqrt d\,x_i\rfloor`$ and
$`E_d=\sum_i\{\sqrt d\,x_i\}`$. The [unit reduction](stability/unit-small.md)
gives $B_1\le k-1$.

For $k\ge35$ the [ordinary error bound](stability/finite-tight.md),
its Section 6, [rows 40 and 62](stability/edge-large.md) and
[row 43](stability/edge-small.md) give a small $E_d$ in the next
table. For $12\le k\le34$ apply Section 6, the
[endpoint-weight improvement](stability/edge-weight.md), the
[reduction from 46 pairs to ten](stability/edge-filter.md) and
[the last ten scores](stability/edge-graphs.md). They give the
same alternative or the three-group list of actual score 213.

| $d$ | Sufficient condition | Consequence for the original minimizer $y$ |
|---:|:---|:---|
| 2 | $`E_2<1`$ | [Integer test or $A$](stability/transfer-two.md), [small rows](stability/transfer-two-small.md) |
| 3 | $`E_3<.95`$ | [Integer test, $B$ or $G$](stability/transfer-three.md) |
| 4 | $`E_4<.829,\ B_4=2k+1`$ | [Label 4](stability/transfer-four.md) |
| 5 | $`E_5<2/3`$ | [Integer test, $B,D$ or $E$](stability/transfer-five.md) |
| 6 | $`E_6<7/15`$ | [Integer test or $D$](stability/transfer-six-seven.md) |
| 7 | $`E_7<1/4`$ | [Integer test](stability/transfer-six-seven.md) |

Each transfer is for the prescribed pair scores and includes
equality at $T=k+1$. Together the alternatives place every
minimizer in [the full table](sharp/one-table.md#1-candidate-rule).
Use [selection up to 999](sharp/selection-middle.md) and
[selection from 1000](sharp/switch-thousand.md) to reduce that
table at the **requested** score $M$. In particular the exceptionally
shaped list of actual score 213 cannot minimize at 211 or 212.
The [correction at 93](sharp/selection-rest.md#4-the-extra-correction-at-93)
preserves all winners.

For the remaining parameters apply the following existing classifications.

* If $ck\ge1.91$, [the moving boundary](nearcritical/line-ties.md)
  leaves just label 1 and a possible reciprocal list at label 2.
* If $c\ge1/8$, the same conclusion follows from the
  [moderate-shift ties](nearcritical/moderate-ties.md) and
  [stable ties](tailopt/exact-targets.md).
* For $1/20\le c\le1/8$, the [coverage theorem](nearcritical/thirteen.md)
  also permits reciprocal lists at label 3 and additional lists at
  92, 93 and 125. The list at 93 is $B_3$ in label 3. At 92 and
  125 the additional lists are the other longest words at the
  label-3 integer test by [the price comparisons](nearcritical/nine.md).
  Concretely the label sums are 25 and 29, with lengths 9 and 11.

The [reciprocal selection proof](sharp/selection-rest.md) places all
these reciprocal winners in the same lookup of Section 1. Conversely
[extension of the prices](sharp/extend-prices.md) proves that every
retained test of price at most $k+1$ still attains at least $M$.
Thus no extrapolated expression creates a spurious minimum or tie.
This proves the formula throughout $`0<c<1`$.

## 5. Exact scores and the forward problem

For an **exact** score $M$, the infimum is the same $S_c(M)$.
It is attained precisely when one of the tied lists scores $M$,
by [the perturbation lemma](tailopt/exact-targets.md). At fixed
$`c>0`$ nonattainment has natural density one. See the
[sharp multiplicity bounds](ties.md) for the number of ties.

For an original sum bound $t$, the maximum is the largest $M$
with $S_c(M)\le t$, allowing $M=0$ with $S_c(0)=0$. A direct
[forward rule](stability/uniform-catalogue.md#8-exact-arithmetic-and-the-finite-budget-distinction)
avoids searching targets. From row 45 there is also a
[forward proof independent of the inverse classification](../forward/19-main.md).
At a fixed sum rather than an upper bound,
add any unused amount to a coordinate. This cannot decrease the
score, so the two maxima agree. Inside a plateau there can be
further maximizers that do not minimize the sum for their score.
See [the comparison at jumps and on plateaus](sharp/coordinates.md#which-of-these-lists-also-maximize-the-score).
