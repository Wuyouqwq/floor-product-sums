# Seven-row selection and slope separation from row 10000

Use the notation and fixed-tail table of [seven rows](../seven-rows.md).
Let $M=C(k)+j$, $1\le j\le k$, $k\ge10000$,
$0\le\lambda=kc\le4$, $a_i=(i-c)/(1-c)$ and $`Q_d=\sqrt{a_d}`$.
All prices below are normalized.

**Proposition.** Within the stable lists, the 28 fixed tails with
arbitrary main multiplicities, and all integer partitions in rows
$2,3,5,6,7$, the selection rule of seven rows gives the minimum and
retains every tie as follows.

* Select one price per label as in §1 there, always using the first
  qualifying index. At a winning integer test and $`c>0`$, keep **all**
  longest qualifying partitions at that index. At $c=0$ keep all
  qualifying partitions there. Keep every row attaining the global
  minimum, including ties with the $k+1$ ones.
* The selected prices are analytic functions of $\lambda$. Their
  derivatives lie strictly between $\alpha_d-0.0079$ and
  $\alpha_d+0.0033$, where $\alpha_d=(d-1)/(2d)$.
  Every higher label has slope larger by more than $0.0007$.
  The winning labels on successive open intervals strictly decrease,
  ending in row 1. All ties between different selected prices are
  isolated. Row 4 is needed only for $j=1,2$.
* These assertions concern the candidate comparison. Given coverage
  of all minimizers by these lists, they classify all minimizers of
  the original problem. Coverage of just one minimizer suffices for
  the price and its switching rule. No concentration estimate is
  assumed in the proof of the comparisons.

For $k\ge18000$ the first qualifying index is cheapest even in each
isolated integer row throughout $0\le\lambda\le4$. For $k=10001$
that stronger assertion fails above the global price, as shown in §5.
The comparisons for $k\ge10000$ below discard no global ties.

## 1. Integer tests and explicit displacement bounds

Write $`H_d(p)=[p(p-d)+r(d-r)]/(2d)`$, $r=p\bmod d$, and let $p_d$
be the first nonnegative integer with $`H_d(p_d)\ge M`$. Then
```math
\sqrt d(k-1)\lt p_d\le P:=\sqrt d(k+1)+d+1
```
by $p(p-d)\le2dH_d(p)\le p^2$. In units of $Q_d/d$ an integer
partition of $p$ of length $n$ costs $p-D$, with
```math
D=\frac{cW}{d-c},\qquad W=dn-p .
```
Its score is the sum of $\lfloor i i'/d\rfloor$ over pairs of labels,
independent of $c$ by [the two-index proof](one-table.md), §2.
The longest qualifying length maximizes $W$.
For its score $B$ use (1) there with
$R=\lfloor(p-n)/(d-1)\rfloor$ and $U=p-dR$ to obtain
```math
W\le(d-1)U,\qquad U(U-d)\le p(p-d)-2dB+6d,\qquad
B\le H_d(p)+3 .                                             \tag{1}
```
The same upper bound for the score holds for an arbitrary partition
by applying the result at its own target. The short words in seven
rows suffice to compute the qualifying length. To obtain ties one
may use [the full partition test](longest-ties.md).

For $p\le p_d$, $B\ge M$ and $`H_d(p_d)-M<\lfloor(p_d-1)/d\rfloor`$
give
```math
W\le W_*=(d-1)(d+\sqrt{2P+6d}).
```
A shorter qualifying word satisfies the same bound by comparison.
The following are strict upper bounds for $0\le c\le4/k$.

| $d$ | $D$ | $`Q_d W/[k(d-c)^2]`$ |
|---:|---:|---:|
| 2 | 0.035 | 0.0061 |
| 3 | 0.051 | 0.0073 |
| 5 | 0.070 | 0.0078 |
| 6 | 0.076 | 0.0078 |
| 7 | 0.082 | 0.0077 |

Substitute $k=10000$, $c=4/k$, $`W=W_*`$, since $`W_*/k`$ decreases.
There is no qualifying index $p\le p_d-2$, by the score bound (1)
and $`H_d(v+1)-H_d(v)=\lfloor v/d\rfloor`$.

The two-index proof already excludes $`p>p_d`$ for global winners.
For the isolated-row comparison too, a partition competing with the
baseline at $p_d$ has $p(1-c)\le p_d$ since $W\le(d-1)p$.
Thus $`p<p_d+11`$. For such $`p>p_d`$ the same calculation gives
$`U(U-d)<24P+121+6d`$ for the longest qualifying partition,
so $`D<0.28`$ on replacing $2P+6d$ by $24P+121+6d$ in $`W_*`$.
This excludes the whole index against $p_d$.

## 2. Fixed tails, stable lists and row 4

For a tail $Y$ in row $d$ write $`b_Y=\sum_{y\in Y}f_c(Q_d y)`$ and
```math
e_Y(c)=\sum_{y\in Y}dy/Q_d-b_Y .
```
With $n$ main entries the price in row units is $p+e_Y(c)$ at
$p=dn+b_Y$. All labels and bonuses in the seven-row table are
constant on this interval. Indeed the integral products at zero
listed in [mixed rescaling](../maxgain/mixed-rescaling.md), §7,
remain exactly at their thresholds. Including row 4 this uses
$`Q_d h=a_{d-1}`$ and $h(1/h)=1$ for the rational tails.
All other products are more than $0.1$ from an integer at zero by
substitution. Their relative change is at most $`(1-c)^{-4}-1<0.0017`$
by the monomial representations there. Products at zero are at most
seven, and thresholds up to eight move by less than $0.003$.
This also verifies that the bonuses computed at zero apply unchanged.

For the tails $`A_s,B_s,D_s,E_{s,t},G`$ respectively, the offsets at
zero are
```math
s(\sqrt{10}-3)+\mathbf1_{s\le4}(2\sqrt{10}/5-1),\quad
\frac1{d-1},\quad\frac2{d-1},\quad
s(\sqrt{10}-3),\quad 7\sqrt2-9 .
```
They increase in each cell of the table with gaps greater than $0.1$.
Each summand $dy/Q_d$ has absolute logarithmic derivative at most
one in $c$. Indeed $`v_i=(\log a_i)'=(i-1)/[(1-c)(i-c)]\in[0,1]`$
for the indices used here. The logarithmic derivatives are signed
differences or half-differences of $v_i$, or $-v_{d-1}$ for the
reciprocal of $h$. For $G$ they are $`v_2/2-v_3,-v_2/2,-v_2/2,v_2/2`$.
The largest sum of the summands at zero is $37.4$ for $D_7$ in
row 6. Hence $`|e_Y'|<38`$ and the offsets move by less than $0.0152$.
In particular all lie strictly between zero and one, in unchanged
order. Every integer test beats a fixed tail at the same index,
and among qualifying fixed tails the first in the cell is cheapest.
No fixed tail can qualify below $p_d-1$ by its bonus of at most three,
or win at or above $p_d$ against the baseline there.

For row 4 the four tails are $`B_2,B_4,D_3,D_5`$ with bonuses
$1,1,2,2$ at residues $3,1,3,1$. Only $p=2k+1$ is relevant since
$H_4(2k+1)=C(k)$, smaller indices miss by more than two and
$p\ge2k+2$ with positive offset costs more than $k+1$.
Thus the row 4 rule in seven rows is exact. In row 1 the
[stable table](../stable-formula.md) uses $T$ for $j=1$, $V$
for $j=2$ and the baseline for higher targets, since $c\le0.0004$.

If one also allows integer partitions at $d=4$, their score is
at most $C(\lfloor p/2\rfloor)$ by [the fourth alphabet](longest-ties.md),
§6, so $p\ge2k+2$. At $`c>0`$ a price at most $k+1\le p/2$ would
require $n/p\ge5/8$ from
$(p-cn)/\sqrt{(1-c)(4-c)}\le p/2$. There would be at least $p/4$
unit labels. Hence $`B\le p^2/8-\binom{\lceil p/4\rceil}{2}/4<C(k)`$
using $`p\le Q_4(k+1)<2.001(k+1)`$. At $c=0$ such additional
partitions can tie only at $p=2k+2$ if the minimum is $k+1$.
Include all those meeting the target if this alphabet is allowed.
Their inclusion changes no price or open winning interval.

## 3. Derivative separation

For the moment consider both possibly qualifying integer indices,
as well as the fixed tails at $p_d-1$. In each row $`d>1`$ the
corresponding analytic prices are $Q_d(p+e)/d$ with $e=-D$ or
$e=e_Y(c)$. Their derivatives with respect to $\lambda$ are
```math
\alpha_d\frac{p+e}{\sqrt d\,k}
      (1-c/d)^{-1/2}(1-c)^{-3/2}
      +\frac{Q_d}{dk}e'(c).
```
The first term lies strictly between $\alpha_d-0.0001$ and
$\alpha_d+0.0006$. In fact the ratio $`(p+e)/(\sqrt d\,k)`$ lies
between $1-1.8/k$ and $1+4.5/k$ by §1, and the remaining factor
is between one and $(1-c)^{-2}$. These bounds also hold in row 4.
The second term for an integer partition is $`-Q_d W/[k(d-c)^2]`$,
bounded in §1. For a fixed tail its absolute value is below
$`38/[k\sqrt{2(1-c)}]<0.0027`$. Row 1 has absolute slope below
$0.001$ directly from the formulas for $T,V$. This proves the
stated bounds. In particular
```math
\frac1{84}-0.0079-0.0033\gt 0.0007 .
```

For every eligible index $p$ with $`d>1`$, (1) or the fixed bonus
bound gives
```math
(p-d/2)^2\ge 2d(M-3)\ge d(k^2-k-4),\qquad
p/\sqrt d\ge k+(\sqrt d-1)/2-0.001 .
```
The intercept of its price is at least $p/\sqrt d$.
The lower slope bound thus puts every such branch strictly above
$k+1$ at $\lambda=4$, including row 2. Beyond that point the
[uniform stability theorem](../nearcritical/sharp-uniform-bound.md)
already gives row 1 for the value.

## 4. Which index qualifies for the global minimum?

An integer partition at $p_d-1$ always beats every qualifying
partition at $p_d$ by §1. Otherwise suppose the earlier index works
by a fixed tail. At $d\ge3$ its offset at zero is below $0.9$, and
$`0.9+0.0152+0.082<1`$, so it also beats the next index throughout
the interval.

For $d=2$, only $A_6$ needs care. The other offsets at zero
are below $0.915$. If $\lambda\le1$, use
$`D<0.035/4`$ at the next index by §1. Even for $A_6$,
```math
0.97367+0.0152+0.035/4\lt 1.
```
If $\lambda\ge1$, the later index is already strictly too expensive
for the global minimum. Indeed the qualifying earlier index gives
by §3
```math
p_d/\sqrt2\ge k+(\sqrt2-1)/2+1/\sqrt2-0.001\gt k+0.913 .
```
The slope of the later price exceeds $0.25-0.0079$.
This is sufficient even when the global minimum equals $k+1$.

Thus it suffices to keep the first qualifying index everywhere,
with the ties described in the proposition. These choices of indices,
tails and lengths do not depend on $c$. Use the longest partitions
also to continue the prices analytically from $c=0$, where shorter
partitions at the same index have the same price. For any two labels $`i>j`$,
the difference $`T_i-T_j`$ has strictly positive derivative by §3. Once a lower label wins,
a higher label can never win again at a later parameter. This proves
the switching assertion, including simultaneous crossings.

## 5. A distinction for an isolated row

For $k\ge18000$ the sole comparison left open within a row can be
settled without using the global ceiling. For $A_6$ the offset is
```math
e(c)=12\sqrt{\frac{5-c}{2-c}}-18,\qquad
e'(c)=\frac{18}{\sqrt{5-c}(2-c)^{3/2}}\lt 3 .
```
At $d=2$ the bound $`D\le cW_* /(2-c)`$ from §1 is below $0.02531$
already at $k=18000$. Since $`0.97367+12/18000+0.02531<1`$,
the earlier index always wins.

For an example below that cutoff take
$k=10001$, $M=50006115=C(k)+1115$. In row 2,
$p_d-1=14144$ and $H_2(14144)=M-3$, so the earlier test selects
$A_6$. At $p_d=14145$ the longest qualifying partition uses
$\ell=169$ unit labels and $6988$ twos, by the quadratic test.
In row units the earlier price minus this price is
```math
e(c)-1+\frac{169c}{2-c}.
```
It is negative at zero and positive at $c=4/10001$,
where $`e(c)>0.974`$ and $`169c/(2-c)>0.033`$.
Already at zero the earlier normalized price is
$`(14144+6\sqrt{10}-18)/\sqrt2>10002`$.
Both prices increase, so this within-row crossing has no effect
on the global solution.
