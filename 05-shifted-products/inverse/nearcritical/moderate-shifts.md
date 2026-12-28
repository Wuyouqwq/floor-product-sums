# Twelve extra constructions suffice from shift one eighth

For $`1/8\le c<1`$ let $\lambda=1/(1-c)$, $`a_i=a_i(c)=1+(i-1)\lambda`$,
$`Q_i=\sqrt{a_i}`$ and $C(k)=\binom k2$. Thus $f_c(v)=\lfloor(1-c)v+c\rfloor$
earns at least $i\ge1$ exactly at $v\ge a_i$. Write $\widehat F_c(T)$
for the maximum sum of pair scores at normalized budget $T$.

**Theorem.** Set $k=\lfloor T\rfloor$. For $k\le8$ use the
[initial rows](small-budgets.md) and [rows 7 and 8](../plusone/early-jumps.md).
For $k\ge9$ start at $C(k)$ and take the **largest** affordable gain,
including zero. In every row allow gain one at $k-2+2Q_2$.
The only other offers needed are the following tuples $(d,h,t,g)$,
with gain $g$ at cost $`hQ_d+t/Q_d`$.

| $k$ | First offer | Second offer |
|---:|:---|:---|
| 10 | $(2,6,3,3)$ | $(2,7,1,4)$ |
| 11 | $(2,7,2,1)$ | $(3,6,2,2)$ |
| 12 | $(2,7,4,4)$ | |
| 13 | $(2,8,3,2)$ | $(2,9,1,3)$ |
| 15 | $(2,9,4,3)$ | |
| 16 | $(2,11,1,1)$ | |
| 18 | $(2,11,4,1)$ | $(2,12,2,3)$ |
| 20 | $(2,12,5,2)$ | |

In particular the [stable formula](../stable-formula.md) holds for
every $k\ge21$ in this range. The cutoff 21 is sharp at $c=1/8$.
In row 20 the last offer costs $`12\sqrt{15/7}+5/\sqrt{15/7}<21`$.

Each offer uses $h$ copies of $Q_d$ and $t$ reciprocals. Its score is
$dC(h)+ht=C(k)+g$. The common offer uses two $Q_2$ and $k-2$ ones.
To invert the table at $M=C(k)+j$, $1\le j\le k$, take the least
of $k+1$ and all prices with gain at least $j$. The
[sampling bound](../finite-method.md) excludes earlier rows.

## Reducing the upper bound

For $c\ge1/5$ the [previous interval theorem](finite-window.md)
suffices. For the rest take $8/7\le\lambda\le5/4$. The
[sharp stability bound](sharp-uniform-bound.md) covers $k\ge26$.
In this shift range the stable gain is just the common offer above.

Assume a strict improvement in $9\le k\le25$. Take a maximum-score
list of minimum sum and remove zeros. As in the previous interval
theorem, nonnegative weights on tight edges sum to the coordinate at
each vertex. Remove $m$ ones and put $p=k-m$. On the remaining list
$Y$ let $`A=\sum_{y\in Y}f_c(y)`$ and write the internal score as
$C(p)+g$. The gain in the original row is
```math
g-m(p-A).
```
Since $A\le p$, the case $A=p$ is covered by the stable tail bound
$`\sum Y-A<1`$. Thus $`A<p`$ and $g\ge m+1$. The initial rows exclude
$p\le6$ since then $m\ge3$ and $g\le3$.

Call entries of $Y$ above one high, the rest low. There must be a
high pair scoring at least two. Indeed one high alone allows less
than $(p+1)^2/4$ points, the [binary bound](all-budgets.md) excludes
an entirely binary $Y$, and two points against a low force at least
two against any other high. Order highs and lows separately, largest
first. Let $h$ be the high count, $h+r$ their sum, $S$ the low sum,
and $n=p+1-h$. Then $`r+S<n`$.

## Finite verification

Run `python -B verify_moderate.py` in this directory. The check visits
1,397,789 boxes and 9,041 distinct records counted over the cases.
Of these, 107 survive the first cost test. The counts at reduced rows
7 through 25 are
```math
12,17,0,22,8,15,14,0,7,1,0,8,0,3,0,0,0,0,0 .
```

The [integer checker](verify_moderate.py) imports three
routines and the scale $D=2^{16}$ from [verify_window.py](verify_window.py).
In the checker the reduced row $p$ is called $k$. It covers all
$7\le p\le25$ and $2\le h\le p$. The subdivision is over real
intervals. Integer rounding always enlarges the feasible region.

Write $`w_{ij}=f_c(x_ix_j)-1`$ for high-pair extras. The previous
interval theorem's inequalities (2) and (3), using $7/8$ in place
of $4/5$, give
```math
r\ge 2\sqrt{15/7}-2,\qquad r\gt 4(h-n)/7,\qquad
P(r)=F+Br-Ur^2\gt 0 ,
```
where $U=16h-7(h-1)$, $`B=2h[8(n-h)+7(h-1)]`$ and
$`F=16h[h-1-C(n-1)]`$. Indeed
```math
g\lt h(1-r)+nr-r^2-C(n-1)+\sum w_{ij},\qquad
\sum w_{ij}\le\tfrac78(h-1)(r+r^2/(2h)).
```
The tight-edge estimate $2r\ge(1-1/a_2)(h+r-S)$ gives the second
bound on $r$.

Use boxes $`L_i\le D(x_i-1)<R_i`$ as in the previous proof. Let
$`l_i=1+L_i/D`$, $`u_i=1+R_i/D`$, $r_0$ the current lower bound on $r$,
and $H_{ij}$ the largest integer strictly below
$`7(u_i u_j-1)/8`$. Put $W=\sum H_{ij}$. The cross score is strictly
below $b(p+1-b)$ for $b=\max(h+r_0,(p+1)/2)$. Four additional tests
reduce the work.

1. A suffix starting at $i$ with $u_i^2\le15/7$ has no internal
   tight edge and cannot touch a removed one tightly. Its mass is
   bounded by the low mass plus the mass of highs $j$ with
   $`u_i u_j>15/7`$. Thus its lower mass plus the lower mass of all
   highs outside that possible neighbor set must be below $p+1$.
2. A tight high pair needs $H_{ij}\ge1$ and
   $`l_i l_j\le1+5H_{ij}/4`$. All highs without such a partner and
   with $u_i\le15/7$ together have mass at most $`S<n-r_0`$.
3. Each high edge loses at least
   $`\delta_{ij}=[7(l_i l_j-1)/8-H_{ij}]_+`$ from its linear upper
   bound. Hence $`P(r)>16h\sum\delta_{ij}`$. The checker maximizes
   the quadratic on an enclosing interval by clipping its vertex
   to that interval and rounding down in units $1/D$. Adding $U/D^2$
   covers the rounding loss.
4. As in the previous proof, let $L(t)$ bound below the cost of $t$
   cross points. For one low take the sorted prices $`a_j(1/8)/u_i<1`$
   rounded down in units $1/D$, and for several lows minimize over
   partitions of $t$ by dynamic programming. Put $N=C(p)+1-C(h)$.
   At most $W+t-N$ high units may be missing. Each costs at most
   $J(1)$ in the pairwise excess bound $J(w)=2\sqrt{1+8w/7}-2$
   by concavity. Consequently some admissible $t$ must satisfy
   $`\displaystyle \sum_{i<j}\max\{J(H_{ij}),l_i+l_j-2\} -J(1)(W+t-N)+(h-1)L(t)<(h-1)n .`$
   The script rounds the positive $J$ terms down and the penalty up.

At a leaf the checker generates all ordered high subarrays below $H$
and all ordered cross rows as in the previous proof. A cross row of
demands $m_i$ costs at least $`\max_{m_i>0} a_{m_i}(1/8)/u_i`$.
Each low has a positive demand. The stopping widths and splitting
points only change how early the checker switches to this discrete
enumeration.

## Certifying the records

First exclude any record whose demands force cost at least $p+1$
at $c=1/8$. As before, use AM–GM allocations with $10^8$ units
per vertex. An edge with product at least $z/49$ receiving $a,b$
units from its endpoints contributes $\lfloor 2\sqrt{zab}/7\rfloor$
units of cost. Unused high units contribute one each. Numerical
suggestions are clipped to integer allocations before any test.

**Removed ones.** If $`m>0`$ then $g\ge2$. If the largest high is below
$a_2$, then $A=h$ in the gain formula, and $m\ge2$ since a single
one has no tight neighbor. The checker verifies $g\le2(p-h)$ on
every surviving record with $g\ge2$. Otherwise the extras against
one sum to $A-h\ge z=\max(1,p-h-g+1)$. Enumerate all partitions
of $z$ into at most $h$ parts. Trimming the actual extras at the
end gives such a partition $I$. Each requirement $`x_i\ge1+8I_i/7`$
is entered as a loop on $i$, charging both allocations to the same
vertex. Every such augmented record is excluded. This leaves $m=0$
and $p=k\ge9$.

**Price on the entire interval.** For each remaining record, the
checker finds a table offer $(d,H,t,g')$ with $g'\ge g$. Put
$b=d-1$. Label the highs by $b$, except that the first can be raised
by up to two. Label the lows by zero. For labels $r_i$ set
$`V_i=1+\lambda r_i`$. The checker verifies
```math
\sum_i V_i\ge H a_d+t.
```
Use only edges of demand $1+w$ for which $`V_iV_j\le a_d(1+\lambda w)`$.
Both tests need just the endpoints in $\lambda$, since the quadratic
difference in the second test is divisible by $\lambda$.

At each endpoint $\lambda=P/Q$ form a bipartite matching between two
copies of the vertices with $QV_i$ replicas each, using only those
edges. The checker finds a perfect matching. Divide its counts by
$Q$ and interpolate the two matrices linearly. This gives nonnegative
weights on the same allowed pairs with row and column sums $V_i$
throughout the interval. On every allowed pair,
$`(Q_d y_i/V_i)(Q_d y_j/V_j)\ge1`$. Weighted AM–GM now gives
```math
Q_d\sum_i y_i\ge\sum_i V_i\ge H a_d+t,
```
so the offer is affordable. This contradicts strict improvement.

## Coverage by the two queries

For $`1/8\le c<1/5`$ the [forward query](../stability/query_catalogue.py)
and [inverse query](../inverse.py) already include sufficient candidates.
For each tuple put $P=dh+t$. Direct substitution gives
```math
H_d(P-1)\le C(k)\lt C(k)+g\le H_d(P),\qquad
d^2(k+1)^2\lt (P+1)^2a_d(1/8),
```
where $H_d(dn+r)=dC(n)+nr$ for $`0\le r<d`$. Thus the inverse index
is $P$ for every target covered by the offer. Its empty-word rule
chooses the largest feasible reciprocal count congruent to $P$
modulo $d$, which only lowers cost. In the forward direction an
affordable offer gives
```math
P-1\lt P-t(a_d-d)/a_d\le dT/Q_d\lt P+1,
```
since $t\le5$ and $a_d\le1+5(d-1)/4$. Thus $P$ is one of the two
indices tested. Choosing the smallest affordable reciprocal count
at that index can only increase the score. Indeed replacing $d$
reciprocals by a main entry increases score by the number of
reciprocals left. These arguments use only the empty words for
$d=2,3$ and the stable candidates.

## Minimum family counts on all budgets

Use the [two-multiplicity convention and fixed thirty families](../sharp/two-multiplicities.md).
For $`1/8\le c<1`$ the minimum number of families from scratch and
the minimum number of additions to those thirty are respectively
```math
\begin{aligned}
N(c)&=3+[c\lt c_*]+[c\lt 1/3],\\
A_{30}(c)&=1+[c\gt 2-\sqrt3]+[c\lt 1/3]+[c\lt 1/5],
\qquad c_*=\frac{2\sqrt2-1}{2\sqrt2+1}.
\end{aligned}
```
Here $`[P]`$ is the indicator of $P$. For $c\ge1/5$ this is the
[small-family theorem](../sharp/small-families.md).

For $`1/8\le c<1/5`$ the first nine intervals already force five
families. In their cover give the pure-ones family the two free
values $1,Q_2$ with empty fixed part. It now supplies the common
offer too. The two reciprocal families for $`Q_2,Q_3`$ supply the
entire table, proving $N(c)=5$.

Both reciprocal families are among the thirty. Targets 2 and 11
already force two additions by the small-family theorem. Their
unique lists have supports disjoint from $`\{1,Q_2\}`$, so neither
addition can also supply the unique [first jump](../stable-formula.md)
$`(1^{[k-2]},Q_2,Q_2)`$ for all sufficiently large $k$. Indeed a
shared family would need empty fixed part and more than two free
values. To serve arbitrarily large such jumps, an original family
would need 1 free. Only the two families with free values $1,Q_5$
have this option, and their fixed parts contain at most one entry.
In particular a free digit $`a_i/Q_d=1`$ would require
$d=i^2+(i-1)^2c/(1-c)$, impossible for $2\le d\le7$ here.
Thus the additional family with free values $1,Q_2$ is necessary
and sufficient alongside the other two, giving $A_{30}(c)=3$.
