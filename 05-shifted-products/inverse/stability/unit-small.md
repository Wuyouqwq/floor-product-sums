# Transferring the ordinary unit case to a shifted minimum

Let $C(k)=\binom k2$, $a_m=(m-c)/(1-c)$, $`Q_m=\sqrt{a_m}`$ and
$f_c(v)=\lfloor(1-c)v+c\rfloor$. All costs are normalized.

**Proposition.** Let $k\ge10$, $`0<c\le1/20`$ and
$`C(k)<M\le C(k+1)`$. Let $y$ be any minimum-sum list scoring at
least $M$, with zeros omitted. Prescribe its actual pair scores
$`m_{ih}=f_c(y_i y_h)`$ as demands, and let $x$ minimize the ordinary
sum subject to $`x_i x_h\ge m_{ih}`$. If
```math
B_1=\sum_i\lfloor x_i\rfloor=k,
```
then $y$ is one of the four [stable lists](../tailopt/exact-targets.md)
and $`\sum_i f_c(y_i)=k`$. In particular this case is impossible
under the integer deficit in [the small-error argument](finite-tight.md).
There is no extra hypothesis on $ck$.

## 1. The ordinary score has no surplus over the demands

Write $`B=\sum_{i<h}m_{ih}=C(k)+j`$, allowing $`B>M`$. The same $y$
minimizes at $B$. Let $t=\sum x_i$, $Y=\sum y_i$, so $t\le Y\le k+1$.
In fact $`t<k+1`$. Otherwise $x=y$ by uniqueness of the ordinary
minimum in logarithmic coordinates. There are no isolated vertices,
since a positive isolated entry could be dropped. The mass below one
is at most $`\sum_i\{x_i\}=1`$, while there is an entry above one
since $`B>C(k)`$ and $B_1=k$. Slightly shrink all entries above one,
enlarge those below one by the reciprocal factor, and fix the ones.
This decreases the sum, preserves every tight ordinary unit demand
and respects all larger demands by $`a_m>m`$ for $m\ge2$.

Put $`b_i=\lfloor x_i\rfloor`$, $`e_i=x_i-b_i`$, $`E=t-k<1`$ and
```math
K=\sum_{i\lt h}\lfloor x_i x_h\rfloor-C(k)\ge j .
```
The [second-jump theorem](../sharp/two-points.md) at zero gives
$K\le2$, with $E\ge4\sqrt5-8$ if $K=2$. If $j=1$, two copies of
$Q_2$ and $k-2$ ones give
```math
E\le Y-k\le2Q_2-2\le 2\sqrt{39/19}-2\lt .866 .
```
Thus in either case $K=j$, so **every** ordinary pair score equals
its demand $m_{ih}$.

## 2. A one-point core up to error $.866$

We need a slightly wider ordinary range than the
[first-jump lemma](../plusone/first-jump.md). Suppose $K=1$ and
$`E<R=.866`$. There is a core with integer parts $11$ or $122$,
with a gain of one on every internal edge. All other integer parts
are at most two.

To prove this, use
```math
g_{ih}=\lfloor x_i x_h\rfloor-b_i b_h,\qquad
K=\sum_{i\lt h}g_{ih}-\sum_i C(b_i).
```
Delete entries while $K$ does not decrease, using the current
integer sum in the definition of $K$. Each deletion preserves $K$
by the two-point error bound. In the reduced list
$`\sum_{h\ne i}g_{ih}\ge1+C(b_i)`$. Raise each class-zero entry by
one. This can only increase individual gains, since the added
integer part contributes at least the corresponding baseline
product increment. The error and diagonal costs are unchanged.
The same two-point bound forces all gains to stay unchanged.

Use $E$ locally for the remaining error, $m=\max b_i$, and $s$
for the number in classes one and two. Put $`n_i=\#\{h:b_h=i\}`$.
The unfloored product bound gives
```math
2K\le D+E^2-2\sum_i b_i e_i-\sum_i e_i^2,\qquad
D=\sum_i b_i(1+2E-b_i).
```
Thus $`s>0`$. Choose the smallest error $v$ in these two classes,
at a vertex of class $p$. Select $p$ incident gain units from
a set $J$ of at most $p$ distinct neighbors, of which $a$ are
in these two classes. Summing their individual gain bounds gives
```math
p\le(p+v)(E-(s-a)v)+v\sum_{i\in J}b_i .
```
Hence $`v>0`$ and $`ps<1+\sum_{i\in J}b_i+pa\le1+p\max(m,4)`$.
If $m\ge4$, then $s\le m$ and
```math
2K\le D+E^2-2E
\le m(1+4R-m)+R^2-2R\lt 2 .
```
Here the middle expression increases with $E$ before substitution
of $R$, and each class one or two contributes at most $2R$ to $D$.

Now $m\le3$. If $s=4$, the integer inequality forces $p=2$ and
two distinct neighbors of class two. Each has error at least
$5/(2+v)-2$, so $E\ge2v+10/(2+v)-4\ge4\sqrt5-8$, impossible.
Thus $s\le3$.

Suppose $m=3$. At a class-three entry of error
$w$, select four incident gain units. Their neighbors have integer
sum at most twelve, so $`4\le(3+w)(E-w)+12w<3+10w`$.
Thus $`w>1/10`$, leaving too little error for a gain on a pair
of class ones, which would require at least $2\sqrt2-2$.
Write $L$ for the class-one error sum and $H=E-L$. Subtract the
unused product excesses inside class one to obtain
```math
2K\le D+E^2-2E-2H-2w-L^2-2(n_1-1)L .
```
If $n_1\le1$, use $E^2-L^2\le2H$ and the upper bound on $D-2E$
at $E=R$ from at most one class one, at most three entries in
classes one and two combined, and at least one class three. This gives
$`2K\le14R-10-2w<2`$. If $n_1\ge2$ then
$`2K\le D+E^2-4E\le8R-6+R^2<2`$.

For $m\le2$ there are at most three entries and every gain is at
most one since $`2R+R^2/4<2`$. A gain between two class ones gives
the desired $11$ core. With no gain between class ones,
only $112$ and $122$ could suffice. For $112$ both mixed pairs
must gain. If the class-two error is $z$, then
$`E\ge z+6/(2+z)-2\ge2\sqrt6-4>R`$. This leaves $122$ with all
three gains. Undoing the raises cannot give a zero in the $11$
pair, since a class zero cannot gain against class zero or one.
A core $022$ would need both highs to multiply the low to at least
one and their own product to be at least five. For their sum
$S\ge2\sqrt5$ this gives $`E\ge S+2/S-4>R`$.

Finally reverse the deletions. Either core uses error at least
$`13/\sqrt5-5>.813`$ by the ordinary first-jump bound, leaving
less than $.053$. At the first restored class $b\ge3$ with error
$w$, select $h=C(b)\ge b$ incident gain units needed to preserve
$K$. The other classes are still at most two, so
```math
h\le(b+w)(R-w)+2hw\le bR+2hw\lt h .
```
This proves the core assertion.

## 3. Paying for the core and the other coordinates separately

When $j=2$ use [Three cores, Theorem 1](../tailopt/three-cores.md)
at zero. The remaining integer parts are at most one. Together
with Section 2 this gives the following demands inside the core.
The right column is a lower bound for its mass in $y$, **without**
imposing any conditions on the individual integer parts of $y$.

| $j$ | Ordinary parts | Demands | Shifted mass bound |
|---:|:---|:---|:---|
| 1 | $11$ | $2$ | $2Q_2$ |
| 1 | $122$ | $5$ between the twos, $3$ on both other edges | $`2Q_5+a_3/Q_5`$ |
| 2 | $112$ | $2$ between the ones, $3$ on both other edges | $`2Q_2+a_3/Q_2`$ |
| 2 | $2222$ | all six edges $5$ | $4Q_5$ |
| 2 | $2222$ | opposite edges $4,6$ and all four others $5$ | $`2Q_6+2a_5/Q_6`$ |

For either triple, the pair with demand $d=5$ or $2$ has sum
$S\ge2Q_d$. Its third entry is at least $2a_3/S$, and
$S+2a_3/S$ is strictly increasing here since $`4a_d>2a_3`$.
For the last row the pair with demand six has sum $S\ge2Q_6$.
The two remaining entries sum to at least $4a_5/S$. The resulting
bound strictly exceeds $4Q_5$ since $`Q_6>Q_5`$. For the two uniform
graphs sum the pairwise AM–GM estimates. In each of the first four
rows equality requires the corresponding stable core.

Write $A$ for the sum of the ordinary core labels. The remaining
positive labels $b_i$ have sum $D=k-A$ and satisfy $2b_i\le D$.
Indeed for $j=1$ we have $D\ge k-5\ge5$ and $b_i\le2$, and for
$j=2$ we have $D\ge k-8\ge2$ and $b_i=1$. The matching coordinates
of $y$ satisfy $`y_i y_h\ge a_{b_i b_h}\ge b_i b_h`$.
Their sum is at least $D$. To see this, if the smallest ratio
$`r=y_i/b_i`$ is below one, all others are at least $1/r$, so
```math
\sum_{h}y_h\ge b_i r+(D-b_i)/r\gt D
```
over this set. Equality therefore forces all these coordinates to
equal their labels, and a label of two is impossible because the
shift strictly raises every demand of at least two. Any remaining
coordinate with zero ordinary label would add positive cost.

Adding the two bounds gives at least the cheapest stable price
for $j$, which is an available competitor. Thus equality is
necessary throughout and the last core in the table is excluded.
All coordinates outside the core are ones. The four possible
cores have shifted labels equal to the ordinary parts in the table.
Indeed $`a_2<Q_5`$, $`a_3>Q_2^3`$ and $`Q_5<a_3`$ throughout the stated
range, and the upper thresholds follow directly. Consequently
$`\sum_i f_c(y_i)=k`$, as claimed.
