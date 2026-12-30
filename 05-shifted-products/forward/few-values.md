# How much is a third or fourth coordinate value worth?

Fix $0\le c\lt1$ and $t\ge0$. Maximize
$\sum_{i\lt j}\lfloor x_ix_j+c\rfloor$ over nonnegative finite lists
of sum $t$. Write $F=F_c(t)$ for the answer and $F_a$ for the maximum
when at most $a$ **distinct positive values** occur. Their multiplicities
are unlimited. Scaling up preserves this constraint and cannot decrease
the score, so one may also work with sum at most $t$.

**Theorem.** The following are the sharp worst losses $F-F_a$.

| Allowed values $a$ | 1 | 2 | 3 | 4 or more |
|---|---:|---:|---:|---:|
| $c=0$ | unbounded | 2 | 1 | 0 |
| $0\lt c\lt1$, varying | unbounded | 3 | 2 | 0 |

The extra point in the second row really does require changing the
shift for arbitrarily large examples. At any fixed positive shift,
eventually $F-F_2\le2$ and $F=F_3$ by the [stable formula](../inverse/stable-formula.md).

**The first simultaneous example.** Set $c=1/1000$ and
$t=(154-30c)/\sqrt{6-c}$. Then
```math
\boxed{F_2=1896,\qquad F_3=1897,\qquad F_4=1899.}
```
No smaller maximum anywhere in the parameter plane gives even one of
the two worst losses. Write a digit $i$ for $(i-c)/\sqrt{6-c}$.
All three lists have digit sum 154. Brackets denote repetition.

| Allowed values | Digits before scaling to $t$ | Length | Score |
|---:|---|---:|---:|
| 2 | $6^{[24]},1^{[10]}$ | 34 | 1896 |
| 3 | $6^{[24]},3^{[2]},1^{[4]}$ | 30 | 1897 |
| 4 | $6^{[22]},4,3^{[4]},2^{[3]}$ | 30 | 1899 |

This persists along the curve $t=(154-30c)/\sqrt{6-c}$ up to the
first switch at $c=0.0046698045\ldots$, with both endpoints excluded.
At the switch two values suffice. See the [exact verification](first-four-values.md).

**Arithmetic restriction.** At positive shift a loss of three for two
values requires one of the following four quadratic progressions.
A loss of two for three values requires the third line, where a loss of
three for two values is also possible. Each line occurs infinitely often.

| $d$ | $r$ | $M=F$ | A winning word, with $d$'s added to digit sum $dR+r$ |
|---:|---:|---|---|
| 6 | 2 | $3R^2-R+1$ | `22334` |
| 6 | 3 | $3R^2$ | `222333` |
| 6 | 4 | $3R^2+R-1$ | `22233334` |
| 7 | 2 | $7C(R)+2R+1$ | `22444` |

Put $C(R)=R(R-1)/2$ and
```math
\omega_d=\prod_{\substack{j\in\{1,2,3,5,6,7\}\\j\lt d}}
\left(1-\frac{\sqrt{jd}-j}{2}\right).
```
We have $\omega_6=0.02126500\ldots$ and $\omega_7=0.00196589\ldots$.
Among scores $M\le X$, count each score once if **some** $c,t$ give
the indicated loss. As $X\to\infty$ the counts are
```math
\begin{aligned}
F-F_2=3 &: \quad 3\omega_6\sqrt{X/3}+\omega_7\sqrt{2X/7}+o(\sqrt X),\\
F-F_3=2 &: \quad \omega_6\sqrt{X/3}+o(\sqrt X).
\end{aligned}
```
The latter asymptotic also counts simultaneous worst losses.
The [proof of sharpness and frequencies](few-values-density.md) allows
arbitrary real competitors, including lists off the displayed lattices.

## 1. The upper bounds and the four necessary progressions

Use original coordinates $s_i=\sqrt{i-c}$, $u_{d,i}=(i-c)/s_d$.
Take $M=F\gt0$, $C(k)\lt M\le C(k+1)$.
At $c\gt0$ take a minimizing list for $M$ from the
[all-target table](../inverse/all-targets.md). Every such list scores
exactly $M$, since it costs at most $t$. Up to four distinct positive
values suffice by [the 36 families](../inverse/by-length.md#3-the-36-rows).
The [six pairs](../inverse/six-pairs.md) give $F_2\ge M-3$.
We now keep track of when that bound can be sharp.

### Lists of digits

A digit $i$ denotes $u_{d,i}$, so a list with digit sum $p$ and
length $L$ costs $(p-cL)/s_d$. Its score is at least the digit
score using $\lfloor ij/d\rfloor$ since
```math
u_{d,i}u_{d,j}+c=ij/d+c(d-i)(d-j)/(d(d-c)).
```
At the same $p$ a replacement of **greater or equal length** is
affordable. We apply the [inverse partition rule](../inverse/cert/inverse-menu.md).
For the small targets its only necessary digit rows are the pairs
in rows 2 and 3 and the case $M=38,d=6,p=24$.

First suppose $H_d(p)\ge M$, where $H_d(dR+r)=dC(R)+Rr$
for $0\le r\lt d$. Take the greatest $U\equiv p\bmod d$ such that
$B_U=dC(R)+RU\ge M$, with $R=(p-U)/d\ge0$. Put
$g=M-B_{U+d}=M-B_U+U$. The baseline pair at $R,U$ suffices whenever
the selected length is $R+U$. For every longer choice the pair
$R-1,U+d$ fits and loses $g\le3$ points.

* At $g=1$ this proves both required estimates.
* At $g=2$ only $d=6,7$ require attention. In the regular case
  replace six ones of the preceding pair by `33`. The score rises by
  at least one, and length $R+U+d-5$ suffices. For the longer exception
  $U=2$ use $R-2$ mains and `222233` in row 6 to reach $M-1$.
  In row 7 the winner `3333335` with its mains already uses three values.
* At $g=3$ the only strict length improvements are
  $(d,U)=(6,3),(6,4),(7,3)$. In row 7 use `2244444` for $M$,
  and `33333333` with $R-3$ mains for $M-2$ using two values.
  In row 6 these are the middle two lines of the table. At $U=3$
  the winner uses three values. At $U=4$ the pair $R-1,U+d$
  with six ones replaced by `33` reaches $M-2$ at length $R+5$.

Now suppose $M\gt H_d(p)$ and write $p=dR+r$ with $0\le r\lt d$.
In row 5 the only case has $r=0,M=H_d(p)+1$ and the pair
$R-1,d$ suffices within one. In rows 6 and 7 the possibilities are as follows.

* At $M=H_d(p)+2$ we have $r=0$. The pair $R-1,d$ loses two.
  With $R-2$ mains use `22233` for $M-1$ in row 6 and `2444`
  for $M$ in row 7.
* At $M=H_d(p)+1$ and $r\ge3$ the pair $R,r$ has sufficient length.
  At $r=0,1,2$ use $R-1,r+d$ for a loss of $r+1$.
  For $r=1$ take $R-2$ mains and `22333` or `33333` in rows 6 or 7
  respectively to reach $M$. At $r=2$ we get the two remaining
  progressions. In row 6 take $R-2$ mains and `23333` for $M-1$.
  In row 7 the winner `22444` with its mains already uses three values.

In all four exceptional progressions the chosen length is $R+r+1$.
For $M\gt66$ the hypotheses on the counts follow from
[the length calculation](../inverse/by-length.md#5-a-shortcut-for-the-19-integer-families).

### Other lists

All stable and row 4 choices have $M\le C(k)+2$ and at most three
values. For the short lists at $2,7,8,11,17$ the same statements hold.
At $31$ and $213$ there are three values and $M=C(k)+3$. In both
cases $k-2$ copies of $s_1$ and two of $s_2$ reach $C(k)+1$.
Indeed for the first list $c\le1/33$, and for the second $c\lt1/80$
by [the switch computation](../inverse/queries.md). Their normalized
prices are at least $\sqrt{80}$ and $224/\sqrt{105}$ respectively
by monotonicity. These exceed $6+2\sqrt{2+1/32}$ and
$19+2\sqrt{2+1/79}$.

For every remaining choice in the table the pair at the same index
$p$ attains $H_d(p)$ for less, as in [Section 5](../inverse/six-pairs.md#5-from-the-six-pairs-to-the-full-maximum).
Its loss is at most two except for the mixed choices $A_6,E_{4,0},E_{4,1}$.
The first two use only two values. In $E_{4,1}$ replace $s_2,u_{5,2}$
by $s_5$. This costs less since $(2-c)(5-c)\gt9$ for $c\lt1/8$,
and loses at most one point by the mixed score formula.

All these choices have at most three values except $G$ in row 3,
where $M=H_3(p)+2$. Take the $B_4$ choice at the same index to
reach $M-1$. It is cheaper. Multiply both tail sums by $s_3$ and
put $v=s_1/s_2$. The first becomes
$s_1s_2+(3-c)(2v+1/v)\ge\sqrt2(7-3c)$ and the second is
$4(2-c)+(3-c)v^2\le(19-9c)/2$. This proves the assertion.

### Zero shift

For fixed $t$ and sufficiently small positive $c$ we have $F_c(t)=F_0(t)$.
Indeed, after discarding entries on no scoring pair, every entry is at
least $(1-c)/t$ if $t\gt0$. A sequence with a larger score would have
a bounded length subsequence and a limit contradicting upper
semicontinuity of the floors. Pass to such limits also for the lists
above. The number of distinct positive values cannot increase.
If an exceptional line occurs arbitrarily close to zero, its limiting
cost is $p/\sqrt d$. The pair at that index attains
$H_d(p)=M+r-3\ge M-1$. This removes both exceptional losses.

## 2. How far can equal coordinates fall behind?

Put $T=t/s_1$. The sharp rates differ even if positive shifts may
be taken arbitrarily small.
```math
\limsup_{T\to\infty}\frac{F_0(T)-F_1}{T}=\frac1{\sqrt2},
\qquad
\limsup_{T\to\infty}\sup_{0\lt c\lt1}
\frac{F_c(Ts_1)-F_1}{T}=\frac{3-\sqrt2}{2}.
```
Here $F_1$ in each numerator is the one-value maximum at the same sum
and shift as the preceding term.

At normalized sum $T$ we have $F_c(Ts_1)\le F_0(T)$ since
$\lfloor(1-c)v+c\rfloor\le\lfloor v\rfloor$ for $v\ge0$.
By [the six pairs](../inverse/six-pairs.md), at zero one may use
the largest $H_d(\lfloor\sqrt d\,T\rfloor)$ with additive error at
most three. Row 1 is already constant and the other rows give at
most $T^2/2-\sqrt d\,T/2+O(1)$. Thus, against
$C(\lfloor T\rfloor)$, their linear gain is at most
$(3-\sqrt2)/2$ per unit of $T$. For $c=0$ and $d\ge3$ this improves
to $(3-\sqrt3)/2\lt1/\sqrt2$. In row 2 the equal list at zero gives
$2C(\lfloor T/\sqrt2\rfloor)$, at most $T/\sqrt2$ short of $H_2$.

For sharpness take even integers $a\to\infty$ and let
$T_0=\sqrt2(a+w)$ with $w=1/2$ at zero and $w=1$ for positive shifts.
Require $\{T_0\}\to1$ from below and
$0.6\lt\{T_0/\sqrt j\}\lt0.7$ for $j=3,5,6,7$.
This is possible by equidistribution, since the steps
$2\sqrt{2/j}$ for $j=1,3,5,6,7$ have distinct nontrivial square classes.
Use $v=s_2/s_1$, $T=av+2w/v$, taking positive shifts sufficiently
small to keep all these floors unchanged and $T-T_0=o(1)$.
Row 2 with counts $a,2w$ gives
$T^2/2-T/\sqrt2+o(T)$.

For a constant list scoring $d$ per pair the number of entries
is at most $\lfloor T/\sqrt d\rfloor$ and exactly
$\lfloor Ts_1/s_d\rfloor$ at capacity. For $d=2$ the latter is $a$
in both constructions. In the positive case this uses the strict
inequality $2/v\lt v$. Row 1 gives $T^2/2-(3/2+o(1))T$.
For each remaining fixed $d$ the upper bound has linear loss
$\sqrt d(1/2+\{T/\sqrt d\})T+O(1)$. The imposed phases give
coefficient above $3/2$ at $3,5,6,7$. At 4 the fractional part
is at least $1/2-o(1)$ and at 8 it tends to $w/2$.
For all $d\ge9$ the loss is at least $3T/2$ whenever
$\sqrt d\le T$, and a larger $d$ gives no points.
Thus the winning one-value coefficient is $\sqrt2$ at zero and
$3/2$ for the positive sequence, as claimed.
