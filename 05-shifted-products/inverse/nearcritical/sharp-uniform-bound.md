# A uniform stability bound with the sharp leading constant

Write $f_c(v)=\lfloor(1-c)v+c\rfloor$, $a_j(c)=1+(j-1)/(1-c)$,
$C(k)=k(k-1)/2$, and $L=6-2\sqrt2$. Use the normalized budget and
tail function $P_c$ of [the stable formula](../stable-formula.md).

**Theorem.** For every $`0<c<1`$ and every integer $k\ge5$,

```math
ck\ge L\quad\Longrightarrow\quad
\widehat F_c(k+u)=C(k)+P_c(u)\qquad(0\le u\lt 1).
```

Thus $k_0(c)\le\max(5,\lceil L/c\rceil)$. The constant multiplying
$1/c$ is sharp by [the last-competitor theorem](../stability/stability-window.md).
The restriction $k\ge5$ is also necessary because the binary exception
at $k=4$ survives shifts arbitrarily close to one.

For $5\le k\le15$ we have $`c\ge L/15>1/5`$, so $P_c=0$. The
[small-row inequalities](../sharp/small-stability.md) supply a hand proof.
Alternatively the [all-budget table](finite-window.md) suffices. The potentially relevant
rows are $5,6,8,11$, and in each case the first threshold at $c=L/k$
is at least $k+1$, hence remains so for all larger shifts. For $k\ge16$
the lower bound follows by padding the stable witnesses, all of which
use integer mass at most eight. For the upper bound we may assume

```math
\tau=L/k\le c\le1/5,
```

since for larger shifts the normalized score is nonincreasing and
$P_c=0$. The rest of the upper bound is a hand proof independent of
the jump classification.

## 1. Tight edges and a corrected diagonal

Choose a maximizer of least sum. As in [the moment argument](../maxgain/explicit-stability.md),
it exists by finiteness of the integer demand graphs with isolates
discarded. In logarithmic coordinates the constraints on positive
demands are linear and strictly feasible. The multiplier equations
give nonnegative weights on tight edges, with incident weight at each
vertex equal to its value.

Remove $n$ ones and write $m=k-n$. In the remaining list let $A$ be
the sum of the scores against a unit anchor, $B$ the internal score,
$`Z<m+1`$ the total mass, and $S$ the mass below one. Call the remaining
vertices high or low according as their values exceed or fall below one.
We have $A\le m$. If $A=m$, the tail definition gives the desired
upper bound. If $`A<m`$, a gain of at least one over $C(k)$ would require

```math
2B\ge m(m-1)+2n+2. \tag{1}
```

We shall exclude (1). Use the constants

```math
a=a_2(c),\quad s=\sqrt{a_2(\tau)},\quad
\beta=\frac{\tau}{2-\tau},\quad
\gamma=\beta-\frac{\beta^2}2,\quad
p=\frac2s=\sqrt{2(1-\beta)},\quad
\phi(x)=(1-\tau)x+\tau/x.
```

For distinct vertices use the relative loss
$`r_{ij}=1-f_c(x_i x_j)/(x_i x_j)`$. On the diagonal set $r_{ii}=1$
for lows and $`r_{ii}=\tau(1-1/x_i^2)`$ for highs. Thus

```math
D=Z^2-2B=\sum_{i,j} x_i x_j r_{ij}+\sum_{x_i\gt 1}x_i\phi(x_i).
\tag{2}
```

All losses are nonnegative. For a product $v\ge1$ the loss is at
least $\tau(1-1/v)$, including the modified high diagonal.

Distribute each vertex mass among its incident tight edges. This
decomposes the measure on vertices into the following blocks, counting
only positive weights $\lambda$.

* A high-high edge supplies a block of mass $2\lambda$, half at each
  endpoint. A high-one edge supplies mass $\lambda$ at its high endpoint,
  regarded as a pair of identical endpoints. Call these the strong
  blocks. Their total mass is $G=Z-2S$. Among them, call the true
  high-high pairs of product $a$ type two and write $G_2$ for their mass.
* A high-low edge $(u,v)$, $`u>1>v`$, supplies a mixed block with mass
  $\lambda$ at each endpoint. Their weights $\lambda$ sum to $S$.

The second sum in (2) is evaluated by averaging $\phi$ over the high
endpoints. A high pair $x,y$ with product $P$ has average
$(1-\tau+\tau/P)(x+y)/2\ge\phi(\sqrt P)$. For a strong block this is
at least $\phi(s)=p$. For a strong block outside type two it is at
least $p+1/5$. Indeed $\sqrt P\ge\sqrt{a_3(\tau)}$, including for a
doubled endpoint, and

```math
\phi(\sqrt{a_3(\tau)})-\phi(s)
\ge(1-\tau-\tau/\sqrt6)(\sqrt3-\sqrt2)\gt 1/5 .
```

## 2. Pairing the four cross products

The key estimate is

```math
\boxed{\displaystyle
D\ge S^2+\gamma G^2+2\beta GS+
\min\{p(G+S),\ (p+1/5)G+S-s/5\}.} \tag{3}
```

To prove it, expand the ordered double sum in (2) over pairs of blocks.
The low-low part contributes $S^2$. The remaining interactions between
mixed blocks can be discarded.

**Two strong blocks.** We seek average loss $\gamma$ over their four
cross products. If either block is outside type two, their respective
mean reciprocals are bounded, in suitable order, by
$(1+1/a_2(\tau))/2$ and $(1+1/a_3(\tau))/2$. This uses
$1/x+1/y\le1+1/(xy)$ for $x,y\ge1$. The linear loss bound therefore
gives average at least

```math
\frac{3\tau}{2(3-\tau)}\ge\gamma .
```

For two disjoint blocks of type two, pair the four products into
opposite pairs. Each pair $v,w$ has $vw=a^2$. For ordinary losses
$r(v)=1-f_c(v)/v$ we have

```math
r(v)+r(w)\ge r(vw)
```

because $`f_c(v)f_c(w)\le f_c(vw)`$ by $`a_i(c)a_j(c)\ge a_{ij}(c)`$.
Since $f_c(a^2)=4$ for $c\le1/5$, each opposite pair has total loss
at least $1-4/a^2\ge2\gamma$. This is where using the integer prices
together improves the separate linear bounds.

For two type-two blocks sharing a vertex, their endpoint values are
identical as unordered pairs, say $x,y$. The linear estimate including
the modified diagonal gives average at least

```math
\tau\left(1-\frac{(x+y)^2}{4a^2}\right)
\ge \gamma-\frac{\tau(x+y+2\sqrt a)}{4a^2}(x+y-2\sqrt a).
```

For a fixed first block the masses of all overlapping second blocks
sum to at most $2(x+y)$ by incident weights. The entire shortfall per
unit of first-block mass is absorbed by its unused diagonal surplus
$(1-\tau+\tau/a)(x+y-2\sqrt a)/2$. In fact $x+y\le a+1$ and

```math
\frac{\tau(x+y)(x+y+2\sqrt a)}{a^2}
\le\frac15\frac32\left(\frac32+\sqrt2\right)
\lt \frac89\le1-\tau+\tau/a .
```

This counts the ordered pairs, leaving the extra $1/5$ on the other
strong blocks untouched.

**A strong and a mixed block.** Each opposite pair of cross products
has product at least $a$. If both products are at least one, their
linear loss bounds sum to at least $\tau(1-1/a)\ge\beta$.
If one product is below one its loss is already one. This yields
$2\beta GS$ after averaging and counting both orders.

There is extra loss if the strong block is type two, say $x\le y$,
and the mixed high endpoint $u$ is below $s$. Then $uv=1$ and
$`1<yv=y/u<a`$. Its actual loss is $1-u/y$, so, beyond the linear
bound just used, this one cross product contributes at least
$(1-\tau)(1-u/s)$. Counting both orders, this gives at least
$G_2\lambda(1-\tau)(1-u/s)$ for that mixed block. If $G_2\ge s$,
it covers the mixed high endpoint's diagonal shortfall
$`\lambda[p-\phi(u)]\le\lambda(1-\tau)(s-u)`$. Hence the first
diagonal bound in (3) applies. If $`G_2<s`$, use $\phi(u)\ge1$ and
the reserve $(G-G_2)/5\ge(G-s)/5$ from the other strong blocks.
This proves the second bound and completes (3).

## 3. Closing the inequality

We prove $`D>5Z-6-2k`$ throughout $0\le Z\le K=k+1$. Substitute
$G=Z-2S$ in (3) and minimize each quadratic over real $S$.
With $A_0=1-2\beta^2$, the two lower bounds for $D-5Z+6+2k$,
of which the lesser applies, are

```math
F_{P,Q,e}(Z)=
\gamma Z^2+(P-5)Z+6+2k-e
-\frac{[2P-Q+2\beta(1-\beta)Z]^2}{4A_0},
```

for $(P,Q,e)=(p,p,0),(p+1/5,1,s/5)$. Call them $`F_1,F_2`$.
Set $\ell=3-\sqrt2$ and $Y=\beta K=\ell+(\ell+1)\beta$.
We have $`0<\beta\le1/9`$. Both quadratics are convex since
$`\gamma>\beta^2(1-\beta)^2/A_0`$. Their derivatives at $K$ are negative.
Indeed $2\gamma K\le2\ell+(\ell+2)\beta$, and the subtracted
derivative of the square is at least

```math
\beta(8/9)(4/3+2\ell)\gt 4\beta
```

by $(1-\beta)Y\ge\ell$ and $2P-Q\ge4/3$. Thus it suffices to check
the right endpoint. There

```math
F_2(K)-F_1(K)=
\frac{K-s}{5}-
\frac{(p-3/5)[3p-3/5+4(1-\beta)Y]}{4A_0}\gt 0 ,
```

using $K\ge17$, $s\le3/2$, $p\le\sqrt2$, $`(1-\beta)Y<17/10`$
and $A_0\ge79/81$.

Finally

```math
F_1(K)=4+\gamma K^2+(p-3)K-
\frac{[p+2(1-\beta)Y]^2}{4A_0}.
```

This expression increases with $p$ on $`[4/3,\sqrt2]`$ and down to
$p_0=\sqrt2-3\beta/4\le p$ by direct differentiation.
At $p_0$ the middle terms satisfy

```math
\gamma K^2+(p_0-3)K
=Y\left(\ell/2+1/4-(\ell+1)\beta/2\right)
\ge\ell(\ell/2+1/4)\gt 8/5 .
```

The numerator before squaring satisfies

```math
p_0+2(1-\beta)Y
=6-\sqrt2+5\beta/4-2(\ell+1)\beta^2
\le6-\sqrt2+\frac{25}{128(\ell+1)}\lt 14/3 .
```

Consequently $`F_1(K)>4+8/5-441/79>0`$.

For $m\ge4$ the maximum of $Z^2-5Z$ on $`[0,m+1]`$ occurs at $m+1$.
Hence $`2B<Z^2-5Z+6+2k\le m(m-1)+2n+2`$, contradicting (1).
For $m\le3$, $`2B\le Z^2<16`$ already suffices. This completes the
uniform proof.
