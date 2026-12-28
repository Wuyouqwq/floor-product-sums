# All minimum prices from row 35 at shifts at least one twentieth

Write $C(k)=\binom k2$, $a_d(c)=(d-c)/(1-c)$,
$r=\sqrt{a_2(c)}$, $f_c(v)=\lfloor(1-c)v+c\rfloor$.
All costs are normalized.

**Theorem.** Let $`1/20\le c<1`$, $k\ge35$ and
$`C(k)<M\le C(k+1)`$. Use the following offers.

| List | Cost | Score |
|---|---:|---:|
| $k+1$ ones | $k+1$ | $C(k+1)$ |
| $J_k$, two copies of $r$ and $k-2$ ones | $k-2+2r$ | $C(k)+1$ |
| $N$ copies of $r$ and $l$ of $1/r$ | $Nr+l/r$ | $N(N+l-1)$ |

Here $N,l$ run over nonnegative integers subject to cost at most
$k+1$. Discard offers scoring below $M$. Keep every list at the
least remaining cost, up to permutation and zeros. These are
**all minimizers**, including ties at $k+1$ and lists scoring more
than the target. For the forward problem on $`[k,k+1)`$ take the
largest affordable score together with the baseline $C(k)$.

The proof uses the ordinary-graph inequalities of
[Part XIV A](../../forward/14-line.md). We need their estimates for
one fixed demand graph. The forward formula alone need not identify
all ties. Sections 1–3 prove the result from row 37, and §4 adds
rows 35 and 36. All finite decimal constants are rational.

## 1. From a possible tie to strict bounds at earlier shifts

Choose any minimizer, write $B=C(k)+j$ for its actual score and
$T_c$ for its cost. By [sampling](../finite-method.md),
$`k<T_c\le k+1`$ and $1\le j\le k$. The same list minimizes the cost
at target $B$, since $B\ge M$. Let $U(s)$ be the stable inverse
price for $B$ at shift $s$, capped at $k+1$ as in
[the growth proof](../../forward/13-growth.md). Thus
$T_c\le U(c)$ and $T_c$ is at most the price of any reciprocal
list earning $B$ or more.

By [the reduction for row 68](upper33.md), §1, we may assume
```math
\sum_i f_c(y_i)\le k-1,\qquad ck\lt 6-2\sqrt2 .                 \tag{1}
```
Indeed its stable case and its reduction by the sharp uniform
bound use only the stable jump and endpoint results and the
inequality $k\ge12$ in the endpoint argument. Here $`c>c_2=(33-5\sqrt{41})/32`$,
so among the stable alternatives only the ones and $J_k$ remain.
In the uniform argument with at most three units of integer mass
remaining, $`2B_{\rm rest}\le16<2(k-3)`$ suffices. In particular
(1) leaves $35\le k\le63$, $`c<0.091`$ and $`r<1.45`$.

Prescribe all positive pair scores of this minimizer as demands,
omitting zeros. Write $Y_s$ for the minimum cost of realizing this
graph at shift $s$, $0\le s\le c$. The minimizing coordinates are
unique by strict convexity in logarithmic coordinates. They are
continuous in $s$ by uniform rescaling and compactness, and
$`Y_c=T_c`$. At every $`s<c`$ we have $`Y_s<k+1`$. For $T_c=k+1$
this follows first just to the left of $c$ from the
[integer endpoint lemma](../plusone/integer-endpoints.md), then
everywhere earlier by monotonicity.

We claim
```math
Y_s\lt U(s)\qquad(0\le s\lt c).            \tag{2}
```
Put $a=\sqrt2$, $`q_s=\sqrt{a_2(s)}`$ and
$h=2a-1+2\sqrt{(3-a)k+13/4-2a-2}$.
The support and growth bounds (3)–(4) in
[Part XIII](../../forward/13-growth.md) give
```math
Y_c\ge Y_s+(Y_s-h)(r/q_s-1)                                 \tag{3}
```
whenever $`s<c`$ and $`Y_s<U(s)`$. They also apply if the scores of
the coordinates against one sum to at most $k-1$ and $`Y_s<k+1`$.
In fact only that integer deficit and the open unit budget are used
to obtain the support bound. We used the larger support allowance
with gain one and excess one. The second condition holds near $c$
on the left, by (1) and upper semicontinuity of the scores.

For $k\ge35$, $`k-h>18`$ by substitution at 35 and differentiation.
Thus (3) gives $`Y_c-Y_s>12(r-q_s)`$. In the variable $q_s$
the stable cap is Lipschitz with constant 11. This follows from
the four formulas in Part XIII with $v=\sqrt{4q_s^2-3}$, namely
```math
2q_s-2,\qquad (5v+1/v)/2-5,\qquad 4q_s-1/q_s-4,\qquad 4v-8 .
```
Consequently $`Y_s<U(s)`$ just to the left of $c$, even if
$Y_c=U(c)$. Apply (3) throughout this interval of strict inequality
and pass to its left endpoint. There is still a positive gap there,
at least $r-q_s$, so the interval continues all the way to zero
with strict inequality at zero as well. This proves (2).

## 2. The ordinary graph and an adjustable bound

Let $x_i$ be the minimizing coordinates at zero and set
$Y=Y_0$, $H=\sqrt3$, $\beta=(H-1)/2$, $t=r/a$,
$`z_c=\sqrt{a_3(c)/3}`$. Let $B_x$ be the actual ordinary score
of this graph realization, possibly larger than $B$. Unless the
original list is reciprocal, we have
```math
E_1=\sum_i\{x_i\}\ge1+Y-k,\qquad
E_2=\sum_i\{a x_i\}\ge1/2,\qquad Y\gt k+\beta .                 \tag{4}
```
Here is how to apply [Part XIV A](../../forward/14-line.md), §1,
without strict optimality against the reciprocal lists.

* The first bound follows from (2) at zero and the ordinary stable
  tail prices. The ordinary list has cost below $k+1$.
* For $`1/4\le E_2<1/2`$ the comparison in
  [Part XIV](../../forward/14-front.md), §2, gives a **strictly**
  cheaper reciprocal list reaching $B$. Its numerical inputs hold
  since $`t-1<1/28`$, $`(t-1)Y<c(k+1)/(4(1-c))<0.95`$,
  and the count of odd labels is at most $aY$.
* For $`E_2<1/4`$, the replacement in
  [Part XIII B](../../forward/13-transfer.md), §1, is strict for an
  oversized label since $`t>1`$ and $`(t-1)Y<0.95`$.
  Otherwise the ordinary list itself consists of $N$ copies of $a$
  and $l$ reciprocals. If the surplus over the prescribed demand
  sum is at least $l$, the comparison with $(N-1,l+2)$ is strict
  by the same inequalities. For smaller surplus the matching
  argument there proves that the reciprocal list at shift $c$
  minimizes cost for this very graph. Indeed the low mass $S$
  satisfies $`S^2\le Y^2-2B_x<3Y`$, so $`S<Y/3`$ and $`l<N`$, $N\ge6$.
  Strict convexity forces the original list to be that list.
* The last bound in (4) now follows from the diagonal argument in
  Part XIII B as in Part XIV A, §1. A cost at most $k+\beta$
  would already force $`E_2<0.225`$.

Use the tight-edge weights at zero. As in Part XIV A, let $n$
count ones, $S$ be the mass below one, $S_2$ the weight on
low-high edges of demand at least two, and $X_2$ twice the weight
on high-high edges of demand two. Set
```math
L=n+2S-\tfrac32 S_2+X_2/4,\qquad
F(w)=HY+wL-(Y^2-2B_x).
```
We have $0\le L\le Y$. Part XIV A gives the bounds
```math
T_c\ge Y+(z_c-1)(Y-L),\qquad F(1.36)\lt 5.27 .                \tag{5}
```
The first is (2) there, by AM–GM on the tight edges. The second
is the endpoint estimate in the proof of §6 there, using (4).
It uses the unrefined ordinary estimates (6)–(15) there and
does not require any line condition on $T_c$ or maximality of
the score at that cost.

Choose any $T\ge T_c$ and $1\le z\le z_c$, and put
$R=T/z$, $w=(1-1/z)(T+R-H)$. Then (5) gives
$Y\le R+(1-1/z)L$, so
$(Y-R)(Y+R-H)\le wL$ since $Y\le T$. Consequently
```math
2B-T^2+(H+w)T=2B+HR-R^2\le F(w).                           \tag{6}
```
In particular we may use **any** $w$ between zero and
```math
w_{\max}(T,c)= (1-1/z_c)(T+T/z_c-H).
```
This upper endpoint increases with both $T$ and $c$ in the range
under consideration. For $w\le1.36$, $F(w)\le F(1.36)$.

## 3. The whole range from row 37

If $j=1$, $`T_c\le k-2+2r<k+0.9`$. Use $T=k+0.9$ and $w=1.18$,
available since $`w_{\max}(35.9,1/20)>1.187`$. The left side of
(6) is
```math
k(H+1.18-2.8)+2+0.9(H+1.18)-0.81\gt 7.7 ,
```
contrary to (5). This also covers gain one in rows 35 and 36.

For $j\ge2$, $37\le k\le63$, take $T=k+1$ and $w=1.258$.
Indeed $`w_{\max}(38,1/20)>1.2585`$ since $z_{1/20}=\sqrt{59/57}$.
Now (6) gives
```math
5.36\lt 6-(3-H-1.258)\,64
\le2j+2-(3-H-1.258)(k+1)\le F(1.258)\lt 5.27 ,
```
again impossible. This proves the theorem for $k\ge37$.

## 4. Two further rows

In row 35, if $j\le3$ and $c\le0.053$, the offer $(N,l)=(23,4)$
earns $C(35)+3$ and costs at most $35.77$ by substitution at
$0.053$. The gain-one bound in §3 with $T=35.9$ still applies.
If $c\ge0.053$ and $j\ge2$, use $`w_{\max}(36,0.053)>1.26`$
and the second bound there. Finally $j\ge4$ is excluded even at
$T=36$, $w=1.18$, since $`10-36(3-H-1.18)>6.8`$.

For row 36 use $T=37$ and $`w=1.2245<w_{\max}(37,1/20)`$.
For $j\ge2$, (6) implies
```math
F(w)\ge6-37(3-H-w)\gt 4.392 .
```
We give details of the slightly stronger graph bound needed
here, keeping $w=1.2245$ fixed. In the remainder all references
to numbered estimates and letters are those of
[Part XIV A](../../forward/14-line.md), §§3–5, in particular
$V=H+w$, $R=2H+w/2$ and $g=2-H$.

**Claim.** With the ordinary hypotheses (4), $`F(1.2245)<4.38`$.

In §3 without an unequal high pair of demand two of positive weight,
use $(V-H/2)^2$ in the last case without any further saving.
In §4 take $x=x_0$, $y=y_0$, with $p,q$ counting the two sets of
endpoints as there. Direct substitution gives the following upper
bounds, rounded upwards.

| Estimates in Part XIV A | Upper bound |
|---|---:|
| §3, including (6)–(8) | 4.371 |
| (11) | 4.481 |
| (12) | 4.641 |
| (14) | 4.360 |
| (15) | 4.272 |

For (12) the intermediate expression
$V^2+Vx-7x^2/4-2-3w/x$ increases up to $2/H$ at this $w$.
The bounds can be checked using
$`1.4142135<a<1.4142136`$ and $`1.7320508<H<1.7320509`$.
Thus only (11) and (12) need attention, and an additional saving
of $0.27$ suffices.

The unused-loss reductions of §5 work with this saving.
In detail, a one saves $2-w$, an exact $a$ saves at least
$2-0.94$, and two different larger endpoint values give a saving
exceeding $2(a-1)$. A high below $x$ leaves at least
$`6a-R-4>0.408`$ after the low-price correction. A positive-weight
high pair of demand three avoiding the two endpoint sets leaves
at least $0.8$ from its four cross pairs in both orders, as in §5.
We may therefore assume there are no ones or copies of $a$, the
two sets consist of copies of $x,y$, all highs are at least $x$,
and each positive-weight high pair of demand three meets these sets.

* In (11), $x\ge2/H$. If a positive-weight high pair of demand
  three meets a copy of $y$, bound (A) is below $3.655$.
  Indeed its other endpoint $3x/2$ supplies the extra low-price
  term in that argument, and $`V-2<0.32+0.75w`$.
  Otherwise charge $g$ per endpoint mass on high pairs of demand
  at least three as in (B). The demand-three allowance is
  $`1/x+w/2>2g`$. The coefficient $R+2g=4+w/2$ satisfies
  $`R+2g<4/H`$ and
  $`(R+2g)l-3+7(1-l^2)<0`$ at $l=2/H,1.3$.
  These checks justify the same maximization over $p$ as in (B).
  With $`Y>36.36`$ the resulting five bounds, using $36.36g$
  in place of $12.36g$, are all negative.
* In (12), $`x<2/H`$ and $q=1$. A demand-three high pair at $y$
  supplies another endpoint $3x/2$ with product strictly between
  $1.5$ and $2$ against $x$, saving more than one. Otherwise
  each demand-three pair meets $x$ and gives
  $`x+3/x-2H\ge1/(2H)>0.2`$ per unit of edge weight.
  The total unequal-pair weight is at most $y$. Subtracting
  $0.1(Y-2S-2y)$ and completing the square as in §5 improves
  the bound by at least $`0.1(Y-2V-2/y-0.1)>0.27`$.

This proves the claim, excludes row 36 exceptions, and finishes the
classification. In particular neither a tie with a stable offer nor
a surplus above the target was discarded by a strict comparison.
