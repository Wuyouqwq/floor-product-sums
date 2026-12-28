# Nine analytic pieces, and the first target that needs them

Fix a positive integer $M$ and let $S_c(M)$ be the minimum
**original** sum for a score of at least $M$. Count maximal open
intervals of analyticity on $`0<c<1`$. A change of list at an
identical price adds no piece.

**Theorem.** There are at most **nine** pieces. Every number from
one through nine occurs for infinitely many $M$. At each boundary
between pieces the one-sided derivatives satisfy
$`S'_-(c)>S'_+(c)`$. The first nine-piece target is
```math
\boxed{M=1\,245\,856\,900\,930\,186\,831\,148
      =\binom{49\,917\,069\,244}{2}+2.}
```

## 1. What the first example looks like

Put $`k=49\,917\,069\,244`$ and $u_d=d-c$. The following are the
successive formulas for $S_c(M)$. In a row marked $(p,n)$ use
$(p-nc)/\sqrt{u_d}$. The third column gives a point strictly
inside each piece, expressed as $1000kc$ for the first seven.

| Label | Original price, or $(p,n)$ | Test point |
|---|---|---:|
| 7 | $(132068151399,18866917983)$ | 20 |
| 6 | $(122271349105,20378763860)$ | 70 |
| 5 | $(111617960069,22323851145)$ | 150 |
| 4 | $`(k-8)\sqrt{u_4}/2+5u_3/\sqrt{u_4}+2u_1\sqrt{u_4}/u_3`$ | 205 |
| 3 | $(86458900097,28819885053)$ | 220 |
| 2 | $(70593396320,35296878891)$ | 275 |
| $1,V$ | $`(k-8)\sqrt{u_1}+4\sqrt{u_5}`$ | 400 |
| $1,U$ | $`(k-4)\sqrt{u_1}+2\sqrt{u_2}+u_3/\sqrt{u_2}`$ | $c=1/100$ |
| 1, pure | $(k+1)\sqrt{u_1}$ | $c=1/10$ |

Each boundary is the unique equality of the adjacent prices
between their test points. For the first six use the
[one-way comparison](switch-thousand.md). The last two are the
[stable switches](../stable-formula.md)
$c_B=0.002750303122\ldots$ and $c_2=(33-5\sqrt{41})/32$.
The [integer check](first_nine.py) certifies the first seven
strict minima. The last two follow from stability.

## 2. Upper bound and strict corners

Write $C(k)=\binom k2$, $M=C(k)+j$, $1\le j\le k$. For $`M>66`$
the [winning path theorem](all-paths.md) gives at most seven
successive labels, including label 1 at the end. The extra path
at 213 has just three. Each label other than 1 gives a single
analytic expression by the [all-target formula](../all-targets.md).
In label 1 use the following suffix of the stable prices. A label
entered late may skip one or both earlier expressions.

| $j$ | Full sequence in label 1 | Internal switches |
|---|---|---|
| 1 | $T,P$, pure | $c_A,1/5$ |
| 2 | $V,U$, pure | $`c_B,c_2`$ |
| $\ge3$ | pure | none |

This gives $7+2=9$. Attainment requires all seven labels and
$j=1$ or 2. At $j=1$, label 4 starts at normalized price $k+2/3$.
The index $p$ in label 7 has score at most $H_7(p)+2$ by the
[integer rule](../cert/inverse-menu.md), so its normalized price
at zero satisfies
```math
p/\sqrt7-k\ge \sqrt7/2+\sqrt{k^2-k-2}-k\gt 2/3\qquad(k\ge12).
```
Thus 7 cannot win first. Only $j=2$ can give nine pieces.

Every change of winning label is transverse. In the
[finite crossing proof](all-paths.md#2-a-finite-proof-up-to-row-999)
the necessary polynomial has a simple zero and the analytic
price difference is a factor up to a nonzero multiplier. The
same argument applies on the intervening interval from $1/20$
to $1/8$. For the remaining comparisons use the strict derivative
gaps in [the continuation](all-paths.md#3-continuing-through-all-larger-shifts)
and [the theorem from row 1000](switch-thousand.md). For changes
within label 1 differentiate the normalized offsets in $a=a_2$.
Up to the relevant switches $2\le a\le9/4$, and
```math
T'=\frac{20a-16}{(4a-3)^{3/2}}\gt P'=\frac1{\sqrt a}\gt 0,\qquad
V'=\frac8{\sqrt{4a-3}}\gt U'=\frac{2+1/(2a)}{\sqrt a}\gt 0.
```
The outgoing slope is therefore strictly smaller. At a tie,
multiplication by $\sqrt{1-c}$ preserves the sign of the slope
difference.

For $M\le66$ the [small tables](../all-targets.md#3-the-first-66-targets)
give the complete counts.

| Pieces | Targets |
|---:|---|
| 3 | 8, 22, 37–40 |
| 2 | 4, 7, 9, 11, 12, 16–18, 23–25, 29–31, 41–42, 46–51, 56–58 |
| 1 | All other targets through 66 |

Indeed, at the six targets with three pieces both variable prices
win before pure ones. For 8 and 22 the respective normalized squared
price differences, earlier minus later, are
$4a-4-9/a$ and $16(a-2)+1/(2a-1)-9/a$. Both have positive derivative.
For 37–40 use the strict derivative comparisons in
[rows 9–11](../plusone/ninth-row.md). Every switch to a constant
normalized price has incoming positive derivative by the displayed
small prices, including the switch to $2\sqrt6$ at 7. This proves
the strict corner assertion for all targets. For the curvature
between switches see [the concavity theorem](curvature.md).

## 3. Why the example is the first

Run `python -B first_nine.py` in this directory. For $`12\le k<1000`$
the exact comparison at zero always finds a cheaper price than 7
at $M=C(k)+2$. It remains to sieve $`1000\le k\le K=49\,917\,069\,244`$.

On $`0<c\le1.91/k`$ every pair crosses only downwards by the
[one-way theorem](switch-thousand.md), and label 1 uses $V$.
Only 2 and 1 can win from $kc=1.91$ onwards, and even on an
open interval just before it by the
[moving boundary](../nearcritical/line-ties.md). Thus a full path
requires each of 7 through 2 to win before that boundary. With
$`A_d=T_d(0)-k`$ we need
```math
A_7\lt A_6\lt A_5\lt A_4=5/6\lt A_3\lt A_2\lt A_1=4\sqrt5-8 .
```
Strictness follows also at zero from the strict derivative gap
whenever the higher label is no dearer. In particular
```math
A_7\ge\sqrt7/2+\sqrt{k^2-k}-k\gt 0.8227.
```

Write $r=p\bmod d$, $b_d=(\sqrt d-1)/2$. At an integer test
$A_d=p/\sqrt d-k$. At a fixed tail $M=H_d(p)+g$, $1\le g\le3$,
so
```math
\frac{(p-d/2)^2}{d}=(k-1/2)^2+15/4-2g+(r-d/2)^2/d .
```
Hence $`|p/\sqrt d-k-b_d|<0.002`$. The
[fixed offsets](../seven-rows.md#fixed-tails-ordered-by-increasing-cost-at-each-residue)
add $0.4/\sqrt6$ in row 6, and either $0.25/\sqrt5$ or at least
$(3\sqrt{10}-9)/\sqrt5$ in row 5. The first forces $`A_6>5/6`$.
For row 5 the smaller value gives $`A_5<0.8227`$, and
$`b_5-0.002+(3\sqrt{10}-9)/\sqrt5>5/6`$. Thus 5, 6 and 7 must
all use integer tests.

**Integer sieve.** Put $P=10^{16}$ and $R_d=\lfloor P\sqrt d\rfloor$.
For each row the following closed interval must contain some
multiple of $P$ after adding $kR_d$. A choice of intervals means
either one suffices.

| $d$ | Interval before translation |
|---|---|
| 5, 6, 7 | $`[.822,.834]R_d`$ |
| 2, 3 | $`[.833,.945]R_d`$ or $`(dP-R_d)/2+[-.005,.005]P`$ |

These are outward bounds for $pP-kR_d$ from the preceding
inequalities, using $`(K+1)/P<0.000005`$. To test the first line
write $k=h+i$ with $h$ a multiple of 200000 and $`0\le i<200000`$.
Store each $i$ by the three bins of $iR_d$ modulo $P$, each circle
divided into 40 equal bins. For each $h$ visit the Cartesian product
of all bins intersecting $`[-(h+.834)R_d,-(h+.822)R_d]`$ modulo
$P$. The final interval tests are exact, including both endpoints.

There are **38,930** survivors and **1,105** with the required
strict ordering at zero. For each consecutive triple $x,y,z$ of
labels in descending order, seek a single rational
$c=m/(100k\cdot2^{18})$ in $`[0,1.91/k]`$ such that
```math
T_x(c)\le T_y(c),\qquad T_z(c)\le T_y(c).
```
This excludes an open winning interval of $y$ since $x$ beats
it earlier and $z$ beats it later. For $y=2$, label 1 then beats
2 up to the boundary and prevents a later return. The grid only
finds witnesses. Failure to find one never excludes a target.
The successive middle labels $6,5,4,3,2$ exclude
$636,371,20,64,13$ rows respectively. Only $K$ remains, and
the seven exact tests in Section 1 verify attainment.

## 4. Frequency

Counts 1 through 6 each have positive natural density among all
targets by the [32 paths theorem](../plusone/inverse-switches.md).
Indeed $j=1,2$ have density zero, and outside those two positions
there is one formula per winning label.

For $M=C(k)+2$ and $k\ge1200$, label 1 already wins at $c=0.0027$
by [stability](../stable-formula.md), before $c_B$. Thus the
number of pieces equals the path length plus two. The
[paths containing 4](../seven-rows.md#3-the-32-paths-through-the-missing-row)
include every length from 2 through 7, each with positive relative
density in this sequence. In particular 7, 8 and 9 pieces all
occur infinitely often. The nine-piece relative density is
[the full-path probability](../seven-rows.md#4-how-rare-is-the-full-sequence),
approximately $1.24978061\cdot10^{-11}$. Among all targets its
natural density is zero.
