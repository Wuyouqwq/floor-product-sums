# Closing the nine higher targets in rows 40 and 62

Use the hypotheses and notation of [the finite tight-edge
estimate](finite-tight.md). Its conclusion also holds at
```math
(k,j)=(40,5\ldots9),\qquad (62,3\ldots6).
```
Here $j$ is the **actual** gain of any least-cost list, including
ties at the integer budget. No additional interval enumeration
is required.

Assume the contrary, with no qualifying $d$ of positive type I
weight, counting $d=4$ only for odd $B_4$. Write $R_0=\sqrt8$
and $X=p/\sqrt2$. Sections 1 and 2 of the linked proof give
```math
k+.5\le t\lt X,\qquad G_{R_0}+W\le15.1,\qquad
T/z\ge t-\beta W,\qquad
T/z\le (k+1)(1-\beta).
```
The conditions $2E_1\ge R$, $2E_d\ge R\sqrt d-d$ for $`r_d>0`$
are available at $R_0$, and up to $R=3$ for $d=1,2,8$. In
particular $`E_2>1.75`$ when $`r_2>0`$.

## 1. Counting the mass on demand two

Put $`I=2\sum_{m_e=2}\lambda_e`$, $D=W+I/5$. Under the same
error conditions at the specified $R$ we have
```math
G_{R_0}+D\le15.6,\qquad
G_R+D\le(4R-7.5)^2\qquad(2.902\le R\le2.948).                 \tag{1}
```

Here are the changes to the [ordinary proof, §2](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md),
including the charge for demand one from the finite estimate.

* On a type I edge of demand two the endpoints are $(1,2)$
  or $(\sqrt2,\sqrt2)$. On the first kind the charge $2\lambda_e/5$
  fits within the existing allowance $r_1$, since this edge
  uses weight at a one disjoint from the weight for demand one.
  On the second kind increase $U_2$ by $\sqrt2/5$, covered by
  $`2E_2>3.5`$ when needed. Thus in the group calculation use
  $`A_d=R\sqrt d-d+\mathbf1_{d=1}+(\sqrt2/5)\mathbf1_{d=2}`$
  for $1\le d\le8$. We still have $A_d\sqrt d/2\le2$.
  Over different squarefree groups
  $`A_d A_h/(2\{\sqrt{dh}\})`$ is below 12 at $R_0$ and below
  12.1 at $2.948$, checked by substituting the 28 pairs and
  skipping square products. The maximum in each check occurs
  at $(2,5)$. Thus the type I bound is $Q(1-Z/4)_+^2$ with
  $Q=12,12.1$ respectively.
* On type II edges the coefficient $\beta_e$ gains 1 for
  demand one, $.4$ for demand two. For these demands
  retain edges down to $\beta_e(3,0)\ge-1$ before the charge.
  Discarded edges still have nonpositive charged linear terms.
  In the compatibility check the
  coefficient including $.4$ on demand two is below 3.63 at
  $R_0$ and below 4.32 at 3. For reproducibility, in the first
  Python block of the ordinary proof replace the compatibility
  filter on the minimum of two bounds and the two assertions
  on the coefficients by the following respective lines

~~~python
                if all(bound(g,3)>=(-1 if g[0]<=2 else 0) for g in (e,f)):
    assert bound(e,hi(8),D)+F(2,5)*(m==2)<F(363,100)
    assert bound(e,3,D)+F(2,5)*(m==2)<F(432,100)
~~~

  The graph still has 23 types and 17 edges.
  Demand one has no compatible type II partner. For edges with
  no compatible partner the bounds for $m=1,2,3,4$ are
  $R+1,2R-3\sqrt2/2+.4,3R-8\sqrt3/3,4R-7.5$.
  For $5\le m\le9$ use $mR-(m-1/m)\sqrt m$. Hence by
  interpolation on compatible types the coefficient cap is
  $b=3.936$ at $R_0$ and $b=4R-7.5$ on the stated interval.

Combining gives $2bZ-Z^2+Q(1-Z/4)_+^2$. Its maximum is at most
$`12+(2b-6)^2<15.6`$ in the first case and $b^2$ in the second,
since then $`b>4`$. This proves (1).

For $\beta\le.003$ put $\delta=c/(2-c)=2\beta-\beta^2$.
Every edge of demand at least three satisfies
$\sqrt{a_m/m}/z\ge\sqrt{1+\delta/3}\ge1+.33\beta$.
Consequently
```math
T/z\ \ge\ t+\beta(.33t-1.33W-.33I)
      \ \ge\ t+\beta(.33t-1.65D).                             \tag{2}
```
For $n$ copies of $Q_d$ and $l$ of $1/Q_d$ let
$Y=(dn+l)/\sqrt d$. The price divided by $z$ is
```math
\sqrt{1+(1-2/d)\delta}
\left(Y-\frac{c(d-1)l}{(d-c)\sqrt d}\right)
\le Y+\beta\left((1-2/d)Y-.992\,\frac{4(d-1)l}{d^{3/2}}\right).
\tag{3}
```
Indeed $c/(d-c)=2\delta/(d+(d-2)\delta)\ge.992(4\beta/d)$
for $\beta\le.003$.

## 2. Row 40 at score 785

The [integer list](../sharp/one-table.md) in row $d=6$ with
labels $`6^{[15]},3^{[2]},2^{[2]}`$ scores 785. Its price divided
by $z$ is
```math
(100-19c)\sqrt{2/((6-c)(2-c))}.
```
This increases up to $c=.0108$ and is below $40.89$ there.
For $c\ge.0108$ we have $`41/z<40.89`$. Hence
```math
t\le\min(40.89+\beta W,41-\beta(41-W))
\le40.89+(.11/41)W .
```
Write $F_R(v)=Rv-v^2+2B$. Then $`G_R\ge F_R(t)`$ and
$`F_R(t)\ge F_R(40.89)-.215W`$ for $R_0\le R\le3$, by the
derivative bound 80 up to 41. Since $`F_{R_0}(40.89)>13.66`$
we get $`W<1.84`$ and $`t<40.9`$. Also $`t>40.87`$ by
$`F_{R_0}(40.87)>15.1`$. Throughout this range the fractional
parts of $`\sqrt d\,t`$ at $d=3,4,5,6,7$ are below
$.841,.801,.456,.185,.212$ respectively, each below its
cutoff. Thus $`E_d\ge1+\{\sqrt d\,t\}`$ when $`r_d>0`$, which
allows $R=3$ for all five indices. The original charged
estimate then gives $G_3+W\le20.25$ by its endpoint calculation,
contradicting $`F_3(40.89)>20.67`$.

## 3. Row 40 at scores 786 to 789

By the [ordinary critical values](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/five-critical-values.md)
we have $t\ge Y$, with
```math
Y=22\sqrt2+22/\sqrt5\quad(B=786),\qquad
Y=71/\sqrt3\quad(787\le B\le789).
```
Since $`G_{R_0}\ge F_{R_0}(41)>6.96`$, we have $`W<8.2`$
and $`\beta\le(41-Y)/(41-W)<.0015`$.

At 786 take 22 copies of $Q_2$, four of $Q_5$ and one
$`a_2/Q_5`$. Its price divided by $z$ is at most $Y+4.85\beta$.
Indeed, putting $v=\sqrt{1+.6\delta}$, the increase is
$(v-1)(4\sqrt5-2/(\sqrt5 v))$ and $v-1\le.6\beta$.
At 787 to 789 take 20 copies of $Q_3$ and 11 reciprocals,
scoring 790. Its price divided by $z$ is at most $Y$ by (3).

Put $P=4.85,0$ respectively. By (2),
```math
D\ge \frac15\left(t-\frac P{.33}+\frac{t-Y}{.33\beta}\right).
```
Adding $`F_{R_0}(t)`$ gives an increasing function of $t$ since
$`1/(1.65\beta)>80`$. At $t=Y$ the sum already exceeds 16.06
in the first case and 17.80 in the second. This contradicts (1).

## 4. Row 62

Here $X=89/\sqrt2$, $1894\le B\le1897$ and
$Y=154/\sqrt6\le t$. For the last inequality use the
[ordinary table](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).
Below $Y$ the largest allowed integer numerators in its rows
$1,2,3,5,6,7$ are $62,88,108,140,153,166$.
Each row gives at most 1893. In row 2 this uses
$`\sqrt2Y-88<6\sqrt{10}-18`$, so the increment at 88 is at
most one. Smaller numerators give less even allowing three
units of increment.

Since $`F_{R_0}(X)\ge5.5`$, we have $W\le9.6$, $D\le10.1$
and $`\beta\le(63-Y)/(63-W)<.003`$. The offer with 38 copies
of $Q_2$ and 13 reciprocals gives $T/z\le X-18.2\beta$.
Also use (3) with $d=6$ and $(n,l)=(24,10)$ up to 1896,
or $(25,4)$ at 1897. These offers score 1896 and 1900.
They give $T/z\le Y+P\beta$ with $P=28.5,36.6$ respectively.

Set $b=(X-Y)/(P+18.2)$. Combining both offers with (2) gives
```math
t\le Y+b(P-.33t+1.65D).
```
Indeed the two affine bounds in $\beta$ have opposite slopes
and agree at $b$. Substitute $t\ge Y$ on the right to obtain
```math
t\le\begin{cases}
62.8806+.00221D,&1894\le B\le1896,\\
62.8883+.00188D,&B=1897.
\end{cases}                                                   \tag{4}
```
For 1897 the first part of (1) gives $D\le4.1$, hence
$`t<62.897`$. But $`F_{R_0}(62.897)>15.6`$ at this score.

In the other three cases (4) gives $`t<62.893`$. Otherwise
(1) and the derivative bound 124 up to $X$ give
```math
D\le 5.25+124(t-62.893),
```
which contradicts (4). Throughout $`Y\le t<62.893`$ take
```math
R=2t+\sqrt7-332/\sqrt7,\qquad 2.902\lt R\lt 2.948.
```
Indeed the fractional parts of $`\sqrt d\,t`$ for $d=3,4,5,6$
lie respectively in $(.894,.934),(.74,.787),(.582,.634)$
and $`[0,.056)`$. All are below their cutoffs. When $`r_d>0`$
this gives $`E_d\ge1+\{\sqrt d\,t\}`$. Also
$`E_7\ge\sqrt7\,t-166`$, as required for this $R$.

Finally $F_R(t)$ with this variable $R$ increases in $t$.
At $t=Y$, $B=1894$ it exceeds 17.78. By (1),
$`D<(4\cdot2.948-7.5)^2-17.78<.65`$, so (4) gives
$`t<62.8821`$. Now $`R<2.926`$ and (1) implies
$`G_R\le(4\cdot2.926-7.5)^2<17.78`$. This is the last
contradiction.
