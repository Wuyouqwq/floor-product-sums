# Two reciprocal values suffice above row 31

Let $1/13\le c\le1/8$, $a_j=1+(j-1)/(1-c)$,
$a=a_2$, $q=\sqrt a$, $f(v)=\lfloor(1-c)v+c\rfloor$,
and $C(k)=\binom k2$. As usual $\widehat F_c$ is the maximum
sum of pair scores $`f(y_i y_j)`$ at a normalized budget.

**Theorem.** For every integer $k\ge32$ and $`0\le u<1`$,
```math
\widehat F_c(k+u)=
\max\left(
 C(k)+\mathbf1_{u\ge2q-2},
 \ \max_{\substack{r,l\ge0\ {\rm integers}\\rq+l/q\le k+u}}
 r(r+l-1)\right).
```
The stable term alone suffices for $k\ge39$. The two kinds of
witnesses use the free values $(1,q)$ and $(q,1/q)$ respectively.
This is a hand estimate. At the upper endpoint the
[one-eighth theorem](moderate-shifts.md) reaches earlier rows.

We use the block decomposition of the
[sharp stability proof](sharp-uniform-bound.md) and the loss identity
of the [last strip](../last-strip.md). The added estimates distinguish
unequal tight pairs of product $a$ from equal ones. The only pairs
needing separate treatment have endpoints close to 1 and 2.

## 1. Loss available in a strict improvement

The [stable gain](../stable-formula.md) in this range is just the
displayed single jump. By the sharp stability proof assume
$`ck<6-2\sqrt2`$, hence
```math
32\le k\le41,\qquad c\lt 1/10,\qquad
25/12\le a\lt 19/9,\qquad s=\sqrt{25/12}\le q\lt 1.454 .
```
Choose a maximizer of least mass. Suppose its gain $g$ over $C(k)$
exceeds the stable gain. Remove $n$ exact ones. Write $m=k-n$,
$Z$ for the mass left, $B$ for its score, $A$ for its score against
one, and $S$ for the mass below one. By [sampling](../finite-method.md), $`m<Z\le m+u`$.
We have $A\le m-1$ since $A=m$ gives just a stable tail, and
$g=B-C(m)-n(m-A)$. The case $m\le3$ is impossible by
$`2B<16`$ and $B\ge C(m)+n+1$.

Use the fixed constants
```math
\tau=1/13,\quad \beta=1/25,\quad p=2/s,\quad K=k+1,
\qquad w_Z=p/2+\beta Z .
```
Set $D=Z^2-2B$ and
```math
U=D-\beta Z^2-pZ+w_Z^2,\qquad
H_0(Z)=(5-p)Z-4-2k-\beta Z^2+w_Z^2 .
```
Direct expansion gives
```math
U+2n(m-A-1)+2g+(m+1-Z)(m+Z-4)=H_0(Z).                 \tag{1}
```

## 2. A lower bound from the tight pairs

As in Sections 1–2 of the sharp stability proof, use nonnegative
weights on tight positive edges with incident sums the coordinates.
For distinct vertices put $r(v)=1-f(v)/v$ at their product $v$.
Use relative loss 1 on a low diagonal and $\tau(1-1/y^2)$ on a
high diagonal of coordinate $`y>1`$. Then
```math
D=\sum_{i,j}y_i y_j r_{ij}+\sum_{y_i\gt 1}y_i\phi(y_i),
\qquad \phi(y)=(1-\tau)y+\tau/y .
```
The first sum is ordered. A tight high-high edge of weight
$\lambda$ gives a strong block of mass $2\lambda$, shared equally
between its endpoints. A tight high-one edge gives a strong block
of mass $\lambda$ at the high endpoint, regarded as two identical
values. A mixed edge has mass $\lambda$ at each of a high and a
low endpoint. The mixed weights sum to $S$. The strong mass is
$G=Z-2S$. Divide it into four amounts.

* $H$ is from pairs other than genuine high-high pairs of product
  $a$. Their endpoint product is at least $a_3$, including the
  doubled endpoints.
* $X$ is from pairs $(q,q)$.
* $V$ is from pairs $`x<q<y`$, $xy=a$, with $y^2\ge a_4$.
* $I$ is from the other unequal pairs of product $a$.

Put $P=X+I$, $T=P+V$ and $`\sigma=0.386\,\mathbf1_{P<s}`$.
We claim
```math
\begin{aligned}
U\ge{}&(S-w_Z)^2-\sigma S+0.41VS+C_H H+0.044V\\
 &+0.11 VP+0.055 I\big(2X+(I-6.23)_+\big),                 \tag{2}\\
C_H={}&\min(0.30+0.0126H+0.0098T,\
             0.587+0.00360H-0.00106T).
\end{aligned}
```
Here $z_+=\max(z,0)$. The baseline charges are $\beta G^2+pG$
for strong blocks, $2\beta GS$ for strong-mixed interactions,
$pS$ for mixed high diagonals and $S^2$ for low-low interactions.
The sum of these charges minus $\beta Z^2+pZ-w_Z^2$ is
$(S-w_Z)^2$. Other mixed-mixed losses can be omitted.

**Pairs involving $H$.** Use only the linear lower bound
$r(v)\ge\tau(1-1/v)$, valid also on the modified high diagonal.
For a strong block with product $b$ and mean reciprocal $z$ the
mean of $\phi$ is $((1-\tau)b+\tau)z$. On $H$ this is at least
$3z$ and also at least $3z_0$, where $z_0=\sqrt{6/19}$, by AM-GM.
Replace each such $z$ by $\max(z,z_0)$ and denote the mass-weighted
average after replacement by $z'$. We have $z'\le25/38$ since
$z\le(1+1/b)/2$. On $T$ the reciprocal mean is at most $0.74$.
Thus the surplus per unit of $H$ including both interaction orders is
at least
```math
3z'-p+\tau\big[(0.48-z'^2)H+2(0.48-0.74z')T\big].
```
The expression is concave. Evaluating the two endpoints gives $C_H$.
Any excess of actual losses above the linear estimate on these pairs
is still available.

**Pairs within $T$.** Two blocks of different unordered shapes
cannot overlap. Write their smaller endpoints as $`x<x'\le q`$.
The cross product $ax/x'$ lies in $`[q,a)`$, with loss at least
$1-1/q$. Two more products are at least $a$, with losses at least
$\beta$. Thus the average of the four losses exceeds $\beta+0.055$.

For two disjoint blocks of the same shape in $I$, the cross products
are $x^2,a,a,y^2$. Put $v=y^2$ and $`j=f(v)\in\{2,3\}`$. The sum
of the first and last losses is $`2-v/a^2-j/v>0.31`$.
Indeed minimize the concave expression at the endpoints of
$`[a,a_3]`$ or $`[a_3,a_4]`$ as appropriate, using
$`a_3/a^2\le0.73,\ a_4/a^2\le0.9792`$.
Again the average exceeds $\beta+0.055$.
For a given first block the mass of overlapping blocks is at most
$`2(x+y)\le2(1+a)<6.23`$. The linear bound on overlapping pairs
gives an average of at least
```math
\beta-\frac{\tau(x+y+2q)}{4a^2}(x+y-2q).
```
The second term times $2(x+y)$ is below
$0.2(x+y-2q)$, absorbed by the mean diagonal surplus
$\phi(q)-p+(1-\tau+\tau/a)(x+y-2q)/2$.
The equal shape in $X$ already pays the baseline on all pairs.
These estimates give the last two terms of (2), counting distinct
shapes in both orders.

On pairs of the same shape in $V$, temporarily use actual losses
even on the diagonal. We have $`f(x^2)=1,\ f(y^2)=4`$.
On $a_4\le v=y^2\le a^2$ the same endpoint test gives
$2-v/a^2-4/v\ge0.0784$. Thus the average is at least
$\beta-0.0004$. Let $b_i$ be the mass at vertex $i$
supplied by $V$. To restore the diagonal, subtract
$`b_i^2[r(y_i^2)-\tau(1-1/y_i^2)]`$. The bracket is nonnegative, so replacing $b_i^2$ by $`b_i y_i`$ only increases
the charge. The remaining diagonal term per unit of $b_i$ is then
$`f(y_i^2)/y_i`$. On a block its mean is
```math
\tfrac12(1/x+4x/a)\ge\tfrac12+2/a
\gt p+0.044+0.0004\cdot42 .
```
This pays the full shortfall and leaves $0.044V$ in (2).

**Mixed blocks.** The strong-mixed bound $2\beta GS$ is the one
in Section 2 of the sharp stability proof with $\tau=1/13$.
If $P\ge s$, the same calculation using just these $P$ blocks
pays every mixed high diagonal shortfall from $p$. Indeed for
a mixed high $`u<s`$ the low is $1/u$, and the extra relative loss
against the larger endpoint of a type-two pair is at least
$(1-\tau)(1-u/s)$. If $`P<s`$ use $`\phi(u)\ge1>p-0.386`$.

For a block in $V$ we have $`x\le a/\sqrt{a_4}<1.015`$ and
$`y\ge\sqrt{a_4}>2.06`$. Against any low $v$, either $`xv<1`$
or $`yv\ge y/x>2`$ and $`yv<a`$. Hence the sum of the two losses
exceeds $0.5$. Counting both orders, beyond the baseline
$2\beta VS$ this gives more than $0.41VS$ when $`VS>0`$.
This proves (2).

## 3. Removing the ones and the extreme case

All terminating decimals here are rational bounds. On $0\le Z\le K$
we have $`w_Z<2.373`$ and $`H_0'(Z)>0.44`$.
By (2), $`U\ge(S-w_Z)^2-0.386S>-0.96`$.
Since $`H_0(25)<0.23`$ even at $k=32$, (1) and $g\ge1$ force
$`Z>25`$. Thus $m\ge25$. If $g=1$, strict improvement requires
$`u<2q-2<0.908`$, so the last product in (1) exceeds 2. Hence
```math
U+2n(m-A-1)\le H_0(Z)-4\le H_0(K)-4\lt 7.766 .              \tag{3}
```
The right endpoint decreases with $k$ from $k=32$, as follows
by substituting $K=k+1$. At $Z=26.5$ the middle expression
$H_0(Z)-4$ is below $-1.23$ already at $k=32$, so $`Z>26.5`$.
Also $`S<5.53`$ by (2)–(3), giving $`G>15.44`$ and $`C_H>0.45`$.

On every block in $T$ both endpoints score one against a unit,
with mean reciprocal at most $0.74$. Thus
$`m-A>Z-A-1\ge0.26 T+S-1`$.
If $n\ge1$, then
```math
U+2n(m-A-1)\ge0.45H-0.386S+0.52T+2S-4
\ge0.45Z-4\gt 7.766 ,
```
a contradiction. So $n=0$, $`Z>k\ge32`$ and $`G>20.94`$, giving
$`C_H>0.50`$.

Suppose first that $V\ge15$. Expand (2) with $V=Z-2S-H-P$ in
its linear term. This gives
```math
U\ge w_Z^2+0.044Z+0.456H+(0.11V-0.044)P
      +(0.41V-0.474-2w_Z)S+S^2 .
```
All coefficients after the first two terms are positive.
The function $`H_0(Z)-4-w_Z^2-0.044Z`$ is increasing to $K$.
Its value there is $(3-p-0.044)K-0.04K^2-6$,
below $2.262$ at $k=32$ and negative from $k=34$ onwards.
Thus only $k=32,33$ remain, and $`w_Z<2.053`$. Hence
```math
0.456H+1.606P+1.57S+S^2\lt 2.262 .
```
It follows that $`H+P+2S<5`$, so $`V>27`$. Substitution back into
the coefficient of $S$ gives $`S<0.35`$.

No high $z\ge3$ is possible. All its strong mass would belong to
$H$, so $`H\ge2(z-S)>5`$ since the other endpoints are distinct
from this vertex and there are no removed ones. We next exclude
$z\in(1.23,2)$ and $z\in(2.30,3)$. Against the small endpoint
$x$ of any block in $V$, the score is respectively 1 or 2 because
$`1<x<1.015`$. The excess relative loss over the linear bound is
at least
```math
(1-\tau)(1-1/1.23)\gt 0.17,\qquad
(1-\tau)(1-(25/12)/2.30)\gt 0.086 ,
```
respectively. These are distinct vertices. Per unit of the mass
at $z$ in $H$, counting both orders against $V$, the unused
loss is therefore at least $0.17V$ or $0.086V$. Any strong
mass at $z$ in $P$ already pays $0.11V-0.044$ per unit.
The strong mass there is at least $z-S$. In the first interval
even $`\min(0.17V,0.11V-0.044)(1.23-0.35)>2.262`$.
In the second interval $`0.086V(2.30-0.35)>2.262`$.
Both violate the available remainder.

Thus all highs lie in $`(1,1.23]`$ or $`[2,2.30]`$. Assign them
integer labels 1 and 2 respectively. Each high pair scores at
most the product of its labels since $`1.23^2<a`$, $`1.23\cdot2.30<a_3`$
and $`2.30^2<a_5`$. Lows earn nothing since $`0.35\cdot2.30<1`$.
The integer labels sum to at most $k$, so even splitting each
into that many ones gives at most $C(k)$. This rules out $V\ge15$.

## 4. Finding ten exact copies

Suppose $`5\le V<15`$. In (2) the terms $C_H H+0.11VP$ pay
$0.50(H+P)$, and $0.41V-\sigma\ge1$. Hence
$`U\ge0.50 Z-0.456 V>7.766`$. For $`3\le V<5`$ use $0.33$ in
place of $0.50$ to get $`U\ge0.33 Z-0.286 V>7.766`$.
We have proved $`V<3`$. Since $H=Z-2S-P-V$,
```math
U\ge 0.50(Z-P-V)-1.386w_Z-1.386^2/4
```
by minimizing in $S$. This excludes $`P<s`$. Now $\sigma=0$,
so $U\ge0$ and $k\le38$ by (3), proving the stable assertion
for $k\ge39$. Using the last bound with $1$ instead of $1.386$
gives $`P>8`$. We also have $`S\le w_Z+\sqrt{7.766}<5.17`$ and
$`G>21.66`$, hence $`C_H>0.51`$.

The term $0.11VP$ alone now covers $0.51V$. Substitute
$H+V=Z-2S-X-I$ in (2), then minimize over $S$ and over $I\ge0$
using $I(I-6.23)_+\ge I(I-6.23)$. We obtain
```math
U\ge 0.51(Z-2w_Z-0.51-X)
      -\frac{(0.51+0.055\cdot6.23-0.11X)_+^2}{0.22} .
```
Since $K\le39$, $`H_0'(Z)>0.67`$ exceeds the slope in $Z$ of
this lower bound. Combining with (3) we may therefore substitute
$K$ for $Z$ on both sides. It suffices to compare at $K=33$,
as the lower bound increases with $K$ and $H_0(K)-4$ decreases.
The lower bound is concave in $X$ and exceeds $7.766$ both at
zero and at $13.09$. Consequently $`X>13.09>9q`$.
There are at least ten exact copies of $q$.

## 5. Splitting all remaining values

Separate the $N\ge10$ copies of $q$. For every remaining entry $y_i$
define
```math
b_i=f(qy_i),\qquad
z_i=\begin{cases}2y_i/q&y_i\gt 1,\\qy_i&y_i\lt 1,\end{cases}
\qquad e_i=z_i-b_i,\qquad E=\sum_i e_i .
```
The errors are nonnegative. For a low this is immediate. On
$`1<y_i<q`$ we have $b_i=1$ and $`e_i>2/\sqrt{19/9}-1>0.376`$.
Let $r$ count these intermediate values. For $`y_i>q`$,
```math
e_i\ge 2a_{b_i}/a-b_i=c(b_i-2)/(2-c)\ge0.04(b_i-2).
```

We can now charge the losses without blocks. Every ordered high
pair, including the modified diagonal, pays relative loss $\beta$
unless both entries are intermediate. Indeed for distinct entries
the product $v$ is at least $q$, and we have $1-1/v\ge\beta$ below
$a$ and $\tau(1-1/v)\ge\beta$ at or above $a$. The total possible
shortfall is at most $`\beta q^2r^2<0.085r^2`$ for $`r>0`$. On the
diagonal the additional charge $p$ per unit of high mass has
shortfall at most $0.386r$ since $y(p-\phi(y))$ decreases for $y\ge1$.
On each interaction of a separated copy with a remaining high,
the excess over the baseline is
$`(1-\beta)qy_i-b_i\ge e_i`$ since $(1-\beta)a\ge2$.
For a remaining low the full loss $`qy_i-b_i=e_i`$ is available.
Thus by charging $\beta(Z-S)^2+p(Z-S)+S^2$ and the excess just found,
```math
7.766\gt  U\ge (S-w_Z)^2+2NE-0.386r-0.085r^2 .
```
Here $`r<42-10s<28`$. If $r\ge2$, even
$`r(20\cdot0.376-0.386-0.085\cdot28)>7.766`$.
If $r=1$, then $`E<0.412`$, which excludes any $b_i\ge3$.
If $r=0$, we have $`E<0.39`$.

For each $`b_i=2h_i+\epsilon_i`$ with $`\epsilon_i\in\{0,1\}`$ replace
$y_i$ by $h_i$ copies of $q$ and $\epsilon_i$ copies of $1/q$.
The cost never increases since $`h_i a+\epsilon_i\le a_{b_i}`$ for
positive labels. A zero label costs nothing after replacement.
The score against each separated copy stays $b_i$.
The score between two replaced groups is $`\lfloor b_i b_j/2\rfloor`$.
For the original pair we have $`2f(y_i y_j)\le z_i z_j`$.
Indeed a low-low pair scores zero, and a high-low pair uses $f(v)\le v$.
Distinct highs have product at least $q\ge a/2$ since $r\le1$.
For $v\ge a/2$ use $f(v)\le 2v/a$, by the threshold at $a$ and
the bound $f(v)/v\le1-c+c/v$ for $v\ge a$.

Write $`L_{ij}=(f(y_i y_j)-\lfloor b_i b_j/2\rfloor)_+`$.
Whenever $`L_{ij}>0`$,
```math
2L_{ij}-\mathbf1_{b_i b_j\ {\rm odd}}
\le b_i e_j+b_j e_i+e_i e_j .                              \tag{4}
```
Call labels at most two small. Two small labels never lose a point,
since the right side is at most $`2E+E^2/4<1`$. This finishes $r=1$.
In what follows $`E<0.39`$.

First suppose a label three loses against a small label. The small
label must be one and the loss is one, since the right side of (4)
is at most $`3E+E^2/4<2`$. With error $x\ge0.04$ on the three, their
combined error is at least
```math
x+(1-x)/(3+x)\ge 0.04+0.96/3.04\gt 0.35
```
by monotonicity. There is no room for another large label or a
second losing partner, the latter requiring error at least
$`0.61/3.39>0.17`$. The new group for the three earns one internal
point and covers this loss.

Otherwise denote by $`E_s,E_l`$ the error sums on small and large
labels, by $R$ the sum of labels at least four and by $t$ the number
of threes. For a label $b=b_i\ge4$ against a small one, (4) gives
$`L_{ij}\le(b+e_i)e_j/(1-e_i)`$. Indeed in the odd case $b_j=1$,
and in the even case divide by two and use $b_j\le2$.
In either case one may absorb the remaining $e_i$ into $`L_{ij}e_i`$
for positive loss. The sum against small labels is at most
```math
b E_s+(b+1)\frac{e_i E_s}{1-e_i}
\le b E_s+(b+1)(1-\sqrt{1-E})^2
\le b(E_s+1/16)
```
by maximizing $x(E-x)/(1-x)$, since $`(1-\sqrt{0.61})^2<0.05`$.

On pairs of large labels sum the right side of (4), an upper bound
for $L_{ij}$ even when it vanishes. This gives at most
```math
R E_l+(3t-3)E_l+E_l^2/2 .
```
For $0\le t\le6$ the last two terms sum to at most $t$ by
checking $E_l=0,0.39$. For $t\ge7$ every pair of threes has error
sum at most $0.39-0.04(t-2)\le0.19$, so (4) excludes any loss.
Omitting these pairs saves at least $0.12t(t-1)$ in the bound,
more than the possible excess over $R E_l+t$.

The total loss is therefore at most $R(E+1/16)+t\le R/2+t$.
This is paid by the new internal scores
$`h_i(h_i-1)+h_i\epsilon_i`$, equal to one for each three and at
least $b_i/2$ for each label at least four. The resulting list
uses only $q$ and $1/q$, with no greater mass and no smaller
score. This proves the theorem.
