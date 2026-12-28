# XVII D. A forbidden unit of error at the second root

Use the normalization of [Part I](01-stable.md). Let
$k\ge200$, $`0<c`$, $ck\le6-2\sqrt2$, $a=\sqrt2$,
$r=\sqrt{a_2(c)}$ and $t=r/a$. Fix any finite graph without
isolated vertices, with positive integral edge demands summing
to $`B>C(k)`$. Suppose it has a realization of mass $`M<k+1`$
at shift $c$. Let $x_i$ be a minimum-mass realization at zero,
and put
```math
T_i=ax_i=b_i+e_i,\qquad P=\sum b_i,\qquad E=\sum e_i
```
with integer and fractional parts.

**Theorem.** If $`1\le E<2`$, a list made of $r,1/r$ alone has
mass at most $M$ and score at least $B$. In particular, if separate information excludes $`E<1`$ and the pure
list fails, then $E\ge2$.
There is no assumption on the number of copies of $a$.

## 1. The count of nonintegral entries with even labels

Let $Y=\sum x_i\le M$, $m$ count odd labels and $h=\max b_i$.
Let $N$ count the positive even labels with $`e_i>0`$. Then
```math
\boxed{\,N\le E(h+1).\,} \tag{1}
```
In fact, scale the ordinary tight-edge weights by $a$, so that
their incident sums are $T_i$. From any vertex counted by $N$,
a tight edge to $j$ has $`T_iT_j`$ an even integer strictly above
$`b_i b_j`$. Hence $`2\le T_i e_j+b_j e_i`$.
Multiply by $`\lambda_{ij}/(T_iT_j)`$ and sum over all oriented
incidences from the indicated vertices. The left side is at least
$2N/(h+1)$. The first term on the right contributes at most $E$
by summing at $j$, and the second at most $E$ by summing at $i$.
This proves (1), including the case when both directions of an
edge occur.

Write $I(P)=\lfloor(P-1)^2/4\rfloor$ and
```math
B_x=\sum_{i\lt j}\lfloor T_i T_j/2\rfloor,\qquad
\Delta=B_x-I(P),\qquad
g_{ij}=\lfloor T_i T_j/2\rfloor-\lfloor b_i b_j/2\rfloor .
```
The ordinary expansion gives
```math
\Delta=\sum_{i\lt j}g_{ij}-I(m)-\sum_i I(b_i). \tag{2}
```
Remove from this estimate the entries with $T_i=2,4$.
An exact 2 has no gains and an exact 4 has total gain at most
$\lfloor2E\rfloor$, since its gain with $j$ is $\lfloor2e_j\rfloor$.
This costs at most $I(4)=2$ when $`E<3/2`$, and at most $I(4)+1$
otherwise. Let $n_4$ count exact fours.

For the remaining pairs let $`D_{ij}=b_i e_j+b_j e_i+e_i e_j`$.
If $`b_i b_j`$ is even, $`2g_{ij}\le D_{ij}`$. For an odd product
a positive gain requires $`D_{ij}\ge2g_{ij}-1\ge g_{ij}`$.
Thus the remaining $2\sum g_{ij}$ is at most the sum of $D_{ij}$
on all remaining pairs plus the same sum on odd pairs. We get
```math
2\Delta\le 2n_4\mathbf1_{E\ge3/2}+E^2-2I(m)
+\sum_{\rm remaining}\big((1+\mathbf1_{b_i\ {\rm odd}})E b_i
                             -2I(b_i)\big). \tag{3}
```

## 2. The price to advance the numerator

The diagonal bound gives $`Y>k`$, so $`P>ak-2>280`$.
Let $S$ be the mass below one and $n$ the count of exact ones.
Then $n\le4$ and $`S^2\le Y^2-2B_x<3(k+1)`$.
AM–GM on the coordinate ratios as in [Part XIII B](13-transfer.md)
gives
```math
\frac{aM}t\ge P+E-a(1-1/t)(2S+n)\gt P+E-.32, \tag{4}
```
using $`t-1<.81/k`$. Indeed positive tight demands away from lows
and ones are at least two.

For numerator $Q$ and reciprocal count $\ell$ of the same parity,
$0\le\ell\le Q$, the list with $(Q-\ell)/2$ main terms costs
and scores respectively
```math
\frac{tQ-(t-1/t)\ell}{a},\qquad I(Q)-I(\ell).
```
Taking $Q=P$ and $\ell=P\bmod2$ shows that we may assume
$`B>I(P)`$, hence $\Delta\ge1$.

**First half, $`1\le E<3/2`$.** In (3) an odd label $b$ contributes
at most $3b-(b-1)^2/2\le7$ on the odd integers. An even label
contributes at most $(5b-b^2)/2$, nonpositive for $b\ge6$
and at most three for $b=2,4$. The latter labels still present
are all counted by $N$. If $h\ge5$, its term permits a further
deduction of $(h-3)(h-5)/2$ from these bounds, by substitution.
Thus, using (1),
```math
\begin{aligned}
2\Delta
&\le 2.25+4.5(h+1)-(h-3)_+(h-5)_+/2+7m-2I(m)\\
&\lt 36+7m-2I(m)\le36+8m-m^2/2 .
\end{aligned}
```
Here the first quadratic in $h$ is maximized at $8.5$ over real $h\ge5$.
Consequently $m\le19$ and
```math
2(\Delta+I(m+3))\lt 36+10m+2\le228 ,
```
since $2I(m+3)-2I(m)\le3m+2$.

Choose $Q=P+1$ and $\ell=m+3$. Its parity is correct and
$I(P+1)-I(P)=\lfloor P/2\rfloor\ge140$, so this score exceeds
$B_x$. Its cost fits even when $E=1$. Indeed
$a(2S+n)\le2(m+E)$ since every coordinate below one has
label at most one, and each exact one has label one. Hence by (4)
before its numerical relaxation,
```math
\begin{aligned}
aM-t(P+1)+(t-1/t)(m+3)
&\ge (2-t)(E-1)+(t-1)\big(1+3/t-(1-1/t)m\big)\gt 0 .
\end{aligned}
```

**Second half, $`3/2\le E<2`$.** Subtract $P/2$ from (3).
The exact fours' contribution is canceled. The remaining odd
labels now contribute at most
$3.5b-(b-1)^2/2\le9.5$ on odd integers. The even labels
contribute at most $(5b-b^2)/2$ as before. When $h\ge5$,
one can further deduct $(h-4)(h-5)/2$ from these bounds.
Consequently
```math
\begin{aligned}
2\Delta-P/2
&\le4+6(h+1)-(h-4)_+(h-5)_+/2+9.5m-2I(m)\\
&\le 111 .
\end{aligned}
```
For the last step maximize the two quadratics separately, using
$9.5m-2I(m)\le10.5m-m^2/2$.
Thus $`\Delta<\lfloor P/2\rfloor`$. In this range (4) already
allows $Q=P+1$ with $\ell=Q\bmod2$. Its score again exceeds
$B_x$, completing the proof.
