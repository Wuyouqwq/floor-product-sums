# XIV A. The exact two-value interval from row twelve

Use [Part I](01-stable.md), writing
```math
a=\sqrt2,\qquad H=\sqrt3,\qquad \beta=(H-1)/2,\qquad
r=\sqrt{a_2(c)},\quad t=r/a,\quad z=\sqrt{a_3(c)/3},\qquad \xi=20/9-5\beta,\quad \delta_k=\xi/k.
```
Here $`.39209<\xi<.39210`$. All finite decimals below are rational numbers.

**Theorem.** For every $k\ge12$, $0\le c\le1/8$ and
$`0\le u<1`$ satisfying $u\le\beta+ck/3+\delta_k$,
```math
\widehat F_c(k+u)=
\max\Big(\{C(k)+P_c(u)\}\cup
\{N(N+l-1): N,l\in\mathbb Z_{\ge0},\ Nr+l/r\le k+u\}\Big).
```
At a strict gain over the stable score, every maximizing list of
least mass uses only $r,1/r$, up to permutation and zeros. For the remaining shifts and smaller rows see [the short complement](14-small.md). The value formula with this same $\delta_k$ holds from row five onwards for all $`0\le c<1`$, and the coefficient $\xi$ is best possible over those rows. The slope is sharp by [Part XV](15-line.md), Section 7.

We use the [graph transfer lemma](13-transfer.md)
and [growth argument](13-growth.md). The key estimate
below prices the low block in the zero-shift realization by retaining
its mixed losses against a tight pair of product two.

## 1. Reduction to an ordinary graph

We may assume $`ck<6-2a`$ by [the stabilization bound](04-last.md). Suppose the
maximum $B=C(k)+j$ exceeds the stable score, and some maximizing
list of least mass $M$ uses values outside $r,1/r$, after zeros
are omitted. This suffices since both proposed scores are attainable.
Here $1\le j\le k$ by the elementary diagonal bound.
Write $U(c)=k+\min(1,\tau_j(c))$ for the
stable price with the full-row cap, with $\tau_j=1$ for $j\ge3$.
Let $L(c)$ be the minimum two-value price for at least $B$.
Thus $`M<U(c)`$, $M\le L(c)$ and $M\le k+\beta+ck/3+\delta_k$.

Fix all positive pair demands of the chosen list of mass $M$.
Take its minimum-mass realization $x_i$ at zero, of mass $Y=k+v$.
There are no isolated vertices. We have $`k<Y\le M<k+1`$ by the
elementary diagonal bound and monotonicity of the thresholds.

**The cap at zero.** For $j=1,2$ suppose $Y\ge U(0)$. Put
```math
H_j(v)=2a-1+2\sqrt{[(1+2v-a)k+v^2-av+(a-1/2)^2-2j]_+}.
```
Use the last-crossing argument of [XIII](13-growth.md) with the smaller support bound at the final cap. At every strict intermediate point the excess over $k$ is below $`v_*=.928`$ for $j=1$ and below $`v_*=1`$ for $j=2$. Thus
```math
M\ge U(0)+(t-1)(U(0)-H_j(v_*)),\qquad t=r/a,
```
since $`M<U(c)`$. Only the pointwise support estimate and concavity enter, valid here by [Part XIII B](13-transfer.md), concluding paragraph. Use $t-1\ge c/4$.

For $j=2$, $`U(0)>k+.944`$ and $`k+.944-H_2(1)>k/4`$. If $ck\le1.5$ the padded line is below $k+.944$, and otherwise $t-1\ge c/4$ makes the lower bound exceed $k+1$. For $j=1$, $`U(0)>k+.813`$.

* At $k=12$, $`H_1(.928)<9.75`$. The line $.813+3.063c/4$ exceeds $\beta+4c+\xi/12$ at $c=0,1/8$, hence throughout.
* At $k=13$, eight copies of $r$ and three reciprocals score 80 and cost at most $`8\sqrt{15/7}+3\sqrt{7/15}<13+.77`$, contradicting $Y\ge U(0)$.
* At $k\ge14$, $`(k+.813-H_1(.928))/4>.8+.016k/1.23`$. If $ck\le1.23$ the padded line is below $k+.813$. Otherwise the lower bound exceeds $k+.829+.8c\ge k+2r-2$. The last comparison follows by convexity at $0,1/8$.

Both inequalities in $k$ follow at their initial row and by differentiation afterwards. Thus $`Y<U(0)`$ in all cases.

In the ordinary realization let $n$ count the exact ones, $S$ be
the mass below one, and call entries above one high. As usual there
are nonnegative weights on tight edges, with incident sum $x_i$
at vertex $i$. Here tight means that the product equals the original
integer demand. The support estimate (3) of the growth argument
gives $`n+2S\le H_1(v)\le H_1(1)`$. We shall use
```math
E_1=\sum_i\{x_i\}\ge1+v,\qquad E_2=\sum_i\{a x_i\}\ge1/2. \tag{1}
```
The first follows from $`Y<U(0)`$ by Part I.

For the second, the proof of Section 2 of
[the third-price lemma](14-front.md) applies
with the following details for smaller rows. For $`1/4\le E_2<1/2`$
its comparison needs just $t-1\le1/28$, $`(t-1)Y<.95`$ and
$`\#\{\text{odd labels}\}\le aY`$, all valid here since
$`(t-1)(k+1)\le c(k+1)/(4(1-c))<.95`$. The comparison is strict.
For $`E_2<1/4`$ and $c=0$, take the original list as the ordinary realization. The replacement in [the fixed-interval proof](09-sharp.md), Section 1, contradicts the assumed nonpure least-mass optimum. For $`E_2<1/4`$ and $`c>0`$ use the replacement and oversize-label argument of
Section 1 of the transfer lemma. Ones are absent. An oversized
label gives a strict saving since $`t>1`$ and $`(t-1)Y<.95`$.
In the remaining case there are $N$ copies of $a$ and $l$
reciprocals at zero, with
$`2N+l<a(k+1)`$ and $N(N+l-1)\ge B$. If the surplus
$N(N+l-1)-B$ is at least $l$, the replacement $(N-1,l+2)$
again saves strictly, by the lower bound
$`(t-1)(a(1+1/t)-(t-1)l/(at))>0`$ on the saving.
For smaller surplus the matching step needs
the missing-edge count below $N-1$ and $N\ge6$. The latter follows
from $`5(a(k+1)-6)<C(k)+1`$. If $`l<N`$ the count is below $l$.
If $l\ge N$, put $P=a(k+1)$. Then
```math
N(N+l-2)\le (P/3)(2P/3-2)\lt C(k),
```
so the count is at most $`N(N+l-1)-B<N-1`$ again.
The resulting matching proves that $N$ copies of $r$ and $l$
reciprocals minimize the mass for these demands. The minimizer is
unique by strict convexity in log coordinates, contrary to the
chosen list. This proves (1).

In particular $`Y>k+\beta`$. Otherwise
$Y\le (H+\sqrt{8B-34/5})/2$, and the diagonal argument in
Section 1 of the transfer lemma already forces $`E_2<.225`$ before
any shifted price comparison.

## 2. The allowed defect

Write $S_2$ for the total weight on low-high edges of demand at least
two and $X_2$ for the doubled weight on high-high edges of demand two.
Define
```math
L=n+2S-\tfrac32 S_2+X_2/4.
```
AM–GM on the ratios of new to old coordinates gives
```math
M\ge Y+(z-1)(Y-L). \tag{2}
```
Indeed every edge of demand at least three supplies the multiplier
$z$, and for demand two the shortfall $z-t$ is at most $(z-1)/4$.
Edges involving ones need at most $n$ units of shortfall in units
of $z-1$ (the zero-shift inequality just reads $M\ge Y$), since a high tight with a one has demand at least two.

Use $s=c$ unless the line $k+\beta+ck/3+\delta_k$ reaches the cap
$k+\min(1,2r-2)$ for $j=1$, or $k+1$ for $j\ge2$, earlier. For $k=13,j=1$ take the constant cap $13+.77$ instead, by the two-value bound above.
In that case use the first intersection $s$ and put
$Z=\sqrt{a_3(s)/3}$ in all cases. Then
```math
Y+(Z-1)(Y-L)\le k+\beta+sk/3+\delta_k. \tag{3}
```
For a constant cap this follows immediately from (2).
For the increasing cap an intersection requires $k\ge14$,
as is seen at $c=1/8$ for row twelve using
$`(2r)'<1<k/3`$. For $k\ge14$,
```math
Y-L\ge\tfrac34(Y-H_1(1))\gt 2.5,\qquad
\frac{d(2r-2)}{dz}=\frac{3z}{r}\lt 2.2.
```
The first bound follows at fourteen and increases thereafter.
The right side of (2) therefore grows faster than the cap,
which proves (3).

Let $B_x$ denote the actual ordinary score and $D=Y^2-2B_x$. Put
```math
Z=\sqrt{a_3(s)/3},\quad A=Y+k+\beta-H,\quad
B_0=2k-A=1+\beta-(Y-k),\quad w=A(1-1/Z).
```
We have $`\beta<B_0<1`$ and $`B_0>.552`$ if $j=1$, since then $`Y<k+13/\sqrt5-5<k+.814`$. We claim
```math
\boxed{
\begin{array}{ll}
 j=1:& 0\le w\lt 1.085,\quad HY+wL-D\ge 2.5+\beta w+1.25w^2-2\xi ,\\
 j\ge2:& 0\le w\lt 1.28,\quad HY+wL-D\ge 2j+.5+\beta w+1.19w^2-2\xi .
\end{array}} \tag{4}
```
In particular $`2\xi<.7842`$.

**Bounds on the clipped shift.** For $s\le1/8$ let $g=\sqrt{(1-s)(1-s/3)}$. By squaring, $g\ge1-.675s$, so
```math
1-1/Z=\frac{2s}{3(1-s/3+g)}\le\frac{s}{3-1.5125s},\qquad
\frac{Z(3Z+2)}{3Z^2-1}=\frac{3-s}{2}+g\ge2.5-1.175s .
```
For $j=1$ at $k=12$ use $ks\le1.5$. At $k=13$ use $`ks\le3(.77-\beta-\xi/13)<1.13`$. At $k=14$ one has $`s<.11189`$ by substitution at $.11189$, where $`2r-2<.91616`$ while the padded line exceeds $.91618$ after subtracting $k$. For $k\ge15$, convexity gives $2r(s)-2\le.82843+.8s$, whence
```math
ks\le \frac{.46243-.392/k}{1/3-.8/k}\lt 1.559 .
```
The right side decreases with $k$. Thus $`ks<1.567`$ throughout. Substituting in $w\le(2-.552/k)ks/(3-1.5125s)$ gives the following convenient bounds.

| $k$ | 12 | 13 | 14 | $\ge15$ |
|---|---:|---:|---:|---:|
| Upper bound for $w$ | 1.044 | .772 | 1.085 | 1.077 |

In row fourteen use $`ks<14\cdot.11189=1.56646`$ before rounding. For the last column the bound after inserting $ks=1.559$ increases in $1/k$. For $j\ge2$, use $s\le1/8$ up to row 14. Thereafter $ks\le3(.634-.392/k)$ gives $`w<1.28`$ since, with $x=1/k$,
```math
(.634-.392x)(2+1.5796x)\lt 1.28\qquad(0\le x\le1/15),
```
by checking the increasing quadratic at $1/15$. Here we used the weaker denominator $3-1.52s$.

**The ordinary price when $j=1$.** For $k\ge14$ we have $`B_0>.6`$. Indeed suppose $`.766\le v=Y-k<.814`$. If $v\le v_0$, use $`Y-L\ge3(Y-H_1(v_0))/4`$ in (3) and $Z-1\ge s/3$ to obtain
```math
v\le \beta+\frac{\xi}k+ks\left(\frac13-\frac14
               \left(1+\frac{.766-H_1(v_0)}{k}\right)\right).
```
For $v_0=.814,.775$ the function $`(H_1(v_0)-.766)/k`$ decreases from row 14 by differentiation. Substitution of $k=14$ and $ks=1.567$ gives respectively $`v<.774`$ and then $`v<.7656`$. This contradiction proves the claim.

**The coefficient.** Since $(k+\beta)^2-H(k+\beta)-2B=-2j-1/2$, substitution of (3) gives
```math
HY+wL-D\ge2j+\tfrac12+\beta w+
\frac{k}{A}\frac{Z(3Z+2)}{3Z^2-1}w^2
-\xi\,\frac{A-w}{k}+2(B_x-B).
```
For $j\ge2$ the quadratic coefficient is at least $1.19$ since $`ks<1.903`$ and $`(2.5-1.175s)/(2-.366s/1.903)>1.19`$ on $`[0,1/8]`$. For $j=1$ it is sufficient to check
```math
(1.25 B_0-1.175ks)w^2+\xi(2-B_0/k)(B_0+w)\gt 0.
```
The expression increases with $B_0$ on the indicated range. For rows 12 and 13 substitute $B_0=.552$, $k=12$, $ks=1.5$, $\xi=.392$, $0\le w\le1.044$. For all later rows substitute $B_0=.600$, $k=14$, $ks=1.567$, $\xi=.392$, $0\le w\le1.085$. In either case the resulting quadratic is concave and both endpoint values exceed $.008$. This proves (4), retaining an additional $2(B_x-B)$ on the right when useful.

## 3. The diagonal and the mixed losses

Put $F=HY+wL-D$, $V=H+w$, $\rho=V-1$, $R=2H+w/2$,
$d(x)=R-x-2/x$, $\eta=H-a+w/4$.
Write $\lambda$ for an individual tight-edge weight. Charge the
high diagonal by summing its endpoint values with these weights.
All low weight goes to highs. If $`v_0<1`$ is paired to a high $z_0$
at demand $m$, write $`h=1/v_0>1`$, so $z_0=mh$.
The low block, including its diagonal, costs $S^2$ in $D$. The
diagonal of ones and all losses involving ones cost $n(1+2E_1)$.
On the remaining high endpoint mass $Y-n-2S$, charge $H$ per unit.
Each high-high edge of demand two with smaller endpoint $x$ then
requires $d(x)\lambda$ in $F$, including the term from $wL$.
All other such high endpoints allow the charge on average.
Consequently
```math
\begin{aligned}
F\le {}& 2V S-S^2
-\sum_{\rm low\ edges}\lambda (z_0+1.5w\,\mathbf1_{m\ge2})
+ n(\rho-2E_1)\\
&+\sum_{\rm high\ pairs\ of\ demand\ two}\lambda d(x)
-\mathcal R-\mathcal G. \tag{5}
\end{aligned}
```
Here $\mathcal R$ contains all ordered losses $`\{xy\}`$ on distinct
highs and in both directions on mixed pairs. The excess $\mathcal G$
on the other high endpoints is nonnegative and pays at least $2-H$
per unit on high pairs of demand at least four and highs tight with
ones. Also $`2E_1-\rho\ge2-w>2-H`$.

For any selected set of high vertices $I$, write
```math
b_h(z)=z-h\lfloor z/h\rfloor .
```
The mixed losses against $I$ add $`2\sum_{z\in I} b_h(z)`$
to the coefficient subtracted per unit of low weight in (5).
This uses $`\{v_0z\}=v_0 b_h(z)`$. Call the resulting coefficient
the low price. A lower bound $P$ for every low price leaves
at most $(V-P/2)^2$ from $2VS-S^2-PS$.

Let $b$ count exact copies of $a$. The deduction on their equal
pairs is bounded by $`\eta ab<.94b`$ when $`b>0`$. Their incident
losses in $\mathcal R$ equal $2b(E_2-n(a-1))$.

### Without a positive-weight unequal high pair of product two

Write $g=2-H$. We first handle positive weight on equal pairs of
product two, so $b\ge2$. Seek low price $P=H+w/4\le2.053$.
Only partners $`z_0=h<P`$ of demand one need help. At $h=a$
each unit of low weight removes a unit of available equal-pair
endpoint weight, saving $\eta=P-a$ in (5).

Let $`S_*`$ count the remaining low weight needing help, with
$h\ne a$, and put $E'=E_2-n(a-1)$. If $`S_*>0`$, then
```math
E'\ge\max\{2a-2,S_*/a\}.
```
Indeed for $`1<h<a`$, $`\{ah\}+\{a/h\}=a(h+1/h)-2\ge2a-2`$.
Per unit of edge weight the two vertices supply
$`\{ah\}/h+h\{a/h\}=2a-h-1/h\ge1/a`$.
At $`a<h<P`$ the first sum is $a(h+1/h)-2\ge1$
since $`ah<3`$, and the second has contribution $a$ from
the low alone. The per-unit calculation splits the errors by
the incident weights. Thus $`2bE'\ge.94b+1.06S_*`$, as required.

If $`S_*=0`$ and $n=0$, (1) gives $2bE'\ge b$.
For $`S_*=0`$ and $n=1$, use $2E_1+2bE'\ge2S+b$
from $E_1\ge S+b(a-1)$ and (1).
For $`S_*=0`$ and $n\ge2$, retain two ones and use
$4E_1-.94b\ge4S+1.42$ since $b\ge2$.
In these cases and the case $`S_*>0`$, writing $W=V-P/2$,
(5) is bounded above by one of
```math
W^2,\qquad (W-1)^2+\rho,\qquad
(W-2)^2+2\rho-1.42 . \tag{6}
```

Suppose instead there is no positive-weight high pair of demand
two at all. If there is also none of demand three, use the
excess $g$ on $Y-n-2S$ and the ones, with low price one,
giving
```math
F\le(1.5+w)^2-12.36g. \tag{7}
```
Otherwise use all highs in $I$. If every low price reaches
$1.88$, then $F\le(V-.94)^2$.
A low edge falling short must have $m=1$ and $h$ equal to
the smallest high, since a smaller high $z$ gives $`b_h(z)=z>1`$.
Thus all low prices below $1.88$ come from $h$. For a tight
high pair $x\le y$ of product three we have $`h\le x\le H\le y<3h`$.

**First case.** For some such pair $y\ge2h$.
Then $h\le\sqrt{3/2}$, and
```math
1.88\gt h+2b_h(x)+2b_h(y)=2(x+y)-5h\ge3/h-h.
```
The last step uses $`y\ge2h>H`$. Hence $`h>1.03`$. Every pair
of product three now has $y\ge2h$, since $`y<2h`$ would give
low price at least $`4H-3h>1.88`$. In particular all their smaller
endpoints satisfy $x\le1.5/h$.

Let $m_0$ count the highs at most $1.5/h$. Any two of those,
say $`v_1,v_2`$, have sum at most $`2h+(1.88-h)/2<2a`$, by the
same low price. Thus their product is below two and each ordered
loss is at least $h^2-1$. For $m_0\ge3$,
```math
F\le(V-1.5/h+h/2)^2-6(h^2-1)
\lt (V-1.5/1.03+1.03/2)^2-6(1.03^2-1).
```
The derivative is below $`4V-12h<0`$.
For $m_0\le2$ write $`S_*`$ for the weight on the cheap low edges.
The weight on high pairs of product three is at most $`3/h-S_*`$.
Hence the excess on the other high endpoints, together with the
ones, pays at least $`g(Y-2S-6/h+2S_*)`$.
The low price before this charge is at least $`3/h-h>1.22`$
on cheap low edges and at least $`1.88>1.22+2g`$ on the others.
We conclude
```math
F\le (2+w-.61-g)^2-g(12.36-6/1.03).
```

**Second case.** A high pair of product three has $`y<2h`$.
The low price is at least $4H-3h\ge H$, so $`h>1.68`$.
The bound $F\le(V-H/2)^2$ suffices if $j\ge2$, or if
$`B_x>B`$ since that adds 2 to (4). Otherwise it suffices to
save $g$ more. A single one provides this. So does any high
$z\ge2h$, since every unit of its weight goes to a high edge
of demand at least four or pays low price at least $`2h>H+g`$.
We can therefore take $n=0$ and assume all highs are at most
$`.94+h/2<2`$, by the low price at $h$. Every low is $1/h$.
Indeed a low with a different partner $`h'>h`$ has demand one,
so its price is at least $h'+2h$, saving at least $`(h'+2h-H)/h'>1>g`$.
If $`h<H`$, even a second high $\le H$ would cost more than
$`2(1.68^2-2)>g`$ in ordered losses with $h$. All positive
weights would then be incident to the single $h$, forcing
$Y=2h$. If $h=H$, no larger high can carry weight.
This leaves only $N$ copies of $H$ and $\ell$ copies of $1/H$.

In this case $B_x=3C(N)+N\ell=C(k)+1$, and
```math
F=\ell+2w\ell/H-\ell^2/3,\qquad
(6N+2\ell-3)^2-3(2k-1)^2=21+(2\ell-3)^2.
```
For $0\le\ell\le2$ and for $\ell\ge5$, substitution of
$\ell=0,1,2,5$ suffices by monotonicity beyond five.
At $\ell=3$ the norm would be 30, impossible since 3 is a
nonsquare modulo 5. For $\ell=4$, $k\ge40$. Indeed in
$`1\le k<40`$ the number $46+3(2k-1)^2$ is a square with
positive root 5 modulo 6 only for $k=3,5$, by direct inspection.
For $k\ge40$, Section 2 gives
$`ks\le.46243/(1/3-.8/40)<1.476`$ and
$`w\le2ks/(3-1.5125s)<1.02`$.
On this shorter interval $`4+8w/H-16/3<2.5+.366w+1.25w^2-.785`$
by checking the right endpoint.

For clarity, the following are strict lower bounds on the right side of (4) minus the
individual upper bounds just used. Take $\mathcal C=2j+.5+.366w+ a_j' w^2$ with $`a_1'=1.25,\ a_{j\ge2}'=1.19`$ and use
$\mathcal C-.785$ on the left. They follow by substitution
at the endpoints and at an interior minimum if present.
For the pure case with $\ell\le2$ or $\ell\ge5$ we give the
bound for $j=1$, the only case needing that test.
```math
\begin{array}{c|rr}
 &j=1,\ w\le1.085& j\ge2,\ w\le1.28\\\hline
 (6) & .28&2.18\\
 (7)&.21&1.71\\
 (V-.94)^2 & .06&1.83\\
 m_0\ge3 &.43&2.21\\
 m_0\le2 &.46&2.11\\
 (V-H/2)^2-g &.045&1.79\\
 (V-H/2)^2 &\text{use the pure case}&1.52\\
 \ell=0,1,2,5 &.27& -
\end{array}\tag{8}
```
This excludes every possibility in the present case.

## 4. Unequal tight high pairs of product two

Let $I_-$ consist of **all copies** of smaller endpoints of
positive-weight unequal tight high pairs of product two. Define
$I_+$ likewise for larger endpoints. Write
```math
p=|I_-|,\quad q=|I_+|,\quad x_0=\min I_-,\qquad y_0=2/x_0=\max I_+ .
```
For the next estimates put $\mathcal C_0=2j+.5+.366w+1.15w^2$. Now $E_2-n(a-1)\ge1$, since on the pair $`x_0,y_0`$
the two errors sum to $`a(x_0+y_0)-3\ge1`$.
Thus the copies of $a$ are paid for by their incident losses
and we may ignore both them and the ones.

Use $`I=I_-\cup I_+`$ in the low price. Let $M_2$ denote the
remaining deduction $\sum\lambda d(x)$ on unequal pairs after
subtracting the ordered losses within $I_-$ and within $I_+$.
For $`X=\sum_{I_-}x`$ we have
```math
M_2\le RX-X^2+p^2-3p,\qquad
G_p(l)=p(Rl-pl^2+p-3). \tag{9}
```
Indeed each smaller endpoint contributes at most $xd(x)$ and
any pair in $I_-$ scores one. If $X\ge pl\ge R/2$, the first
bound is at most $G_p(l)$. The low price always satisfies
```math
P\ge
\begin{cases}
2x_0+y_0\ge4,&h\gt x_0,\\
2y_0-x_0,&h\le x_0.
\end{cases} \tag{10}
```
For $`x_0<h\le y_0`$ take $`b_h(x_0)=x_0`$, $`b_h(y_0)=y_0-h`$.
For $`h>y_0`$ the smaller endpoint alone suffices. For $h\le x_0$
use just $`b_h(y_0)=y_0-h`$.

### The range $x_0\ge2/H$

In this range we can add $d(x_0)$ to the second line of (10)
when using (9). If $m\ge2$, the unused $z_0-h+1.5w$ covers
it. For $m=1$ and $h=x_0$, the matched endpoint belongs to
$I_-$ and that weight was unavailable for the deduction in (9).
If $m=1$ and $`h<x_0`$, the matched endpoint $h$ lies outside both
sets. Its two products with $`x_0,y_0`$ are strictly between one
and two. Their ordered losses supply at least
$`2(x_0+y_0-2/h)\ge4a-4>d(x_0)`$ per unit of weight at $h$.
These high-pair losses have not entered (9).

Thus the strengthened second price is at least
$`2H+w/2+y_0-2x_0`$. For $2/H\le x_0\le1.3$ this gives
$V-P/2\le.531+.75w$. For $x_0\ge1.3$ it gives
$V-P/2\le a/2+.75w$. The same bounds hold on the first
line of (10). For $p=1$, $`M_2\le G_1(a)`$. For $p\ge2$
the bounds $`G_p(2/H),G_p(1.3)`$ respectively apply, and
decrease for $p\ge3$ by taking differences.
Consequently one of the following bounds applies to $F$,
using $i=2,3$:
```math
(a/2+.75w)^2+G_1(a),\qquad
(.531+.75w)^2+G_i(2/H),\qquad
(a/2+.75w)^2+G_i(1.3). \tag{11}
```

### The range $`x_0<2/H`$, with $q=1$

For $p=1$, (9) and (10) give
$F\le (1/H+w)^2+G_1(2/H)$.
For $p\ge2$ write $x=x_0$. All smaller endpoints equal $x$
and their weights total at most $y_0$. Therefore
```math
\begin{aligned}
F&\le (V-2/x+x/2)^2+y_0d(x)-2(x^2-1)\\
 &=V^2+Vx-7x^2/4-2-3w/x .
\end{aligned}
```
After subtracting $\mathcal C_0$ the last expression increases
in $w$ throughout the range in (4), by differentiation.
For a common bound on the larger interval, at $w=1.36$ it increases in $1\le x\le2/H$. The same check applies at $w=1.085$.
Thus it suffices to check
```math
(1/H+w)^2+G_1(2/H),\qquad
(1/H+w)^2+1/3+Hw/2. \tag{12}
```

### The range $`x_0<2/H`$, with $q\ge2$

For $h\le x_0$ use another larger endpoint $y$ and its smaller
partner $x$. In addition to $y_0-h$ this supplies at least
$x+y-2h\ge2a-2h$ to the sum of the $b_h$. This also holds
when $y=y_0$, since the original smaller endpoint has not
been used. Hence
```math
P/2\ge\min(2,y_0+2a-5/y_0)
\ge\begin{cases}
H-.06,& y_0\ge H,\\
H+.19,& y_0\ge1.83 .
\end{cases} \tag{13}
```
For $p\le2$ we have $M_2\le R^2/4-2$ by (9).
For $p\ge3$ and $y_0\le1.83$, (9) gives $G_p(2/1.83)$,
which decreases for $p\ge4$. For $p=3$ and $y_0\ge1.83$
use $G_3(1)=3(R-3)$. Thus in these cases it suffices to check
```math
(.06+w)^2+R^2/4-2,\qquad
(.06+w)^2+G_i(2/1.83)\ (i=3,4),\qquad
(w-.19)^2+3(R-3). \tag{14}
```

It remains that $p\ge4$, $y_0\ge1.83$.
The mutual losses on $I_-$ total at least
$`2(p-1)\sum_{I_-}(x-1)`$. Distributing them over the weights
at each smaller endpoint gives, per unit of weight at the
larger endpoint $y$, an upper bound on the remaining deduction
```math
f_p(y)=R-2(p-1)+(p-2)y-2/y .
```
Choose one largest vertex $y_0$. Its deduction is at most
$2(R-3)$ since $f_p$ is increasing to $R-3$ at two.
For each other $y$, use both ordered losses with this vertex.
As the weight at $y$ is at most $y$, the further reduced
deduction per unit is at most
```math
g_p(y)=R-2(p-1)+(p-2)y+4/y-2y_0,
```
using $\lfloor y_0 y\rfloor\le3$.

For $p=4$, $`g_4(y)\le R-6+4/y_0\le f_4(y_0)`$.
The total weight is at most $4a$, with at most $y_0$ at the
first vertex. Thus the total after its allowance is bounded by
```math
M_2\le2(R-3)+(4a-1.83)[R-6+4/1.83]_+
      \le 2(R-3)+1+2[w-1.2]_+ .
```
For $p\ge5$ we have $`g_p(y)\le g_5(y)`$, with
$`g_5(H)<0`$ even at $w=1.36$, $y_0=1.83$. It is increasing
on $`[a,2]`$. Only $`y>H`$ can require more. Allow one further
largest vertex a deduction at most
$`2[R-6+4/1.83]_+<1`$. Against it every other $`y>H`$
has two ordered losses paying at least $2(y-3/y)$ per unit.
This suffices since $g_5(y)-2(y-3/y)$ decreases above $H$
and is negative there. The common final bound for $F$ is
```math
(w-.19)^2+2(R-3)+1+2[w-1.2]_+. \tag{15}
```

## 5. Completing the unequal-pair case

For a quadratic $Q=$ lower estimate minus upper estimate, on $`[l,h]`$, take the three coefficients
```math
Q(l),\qquad 2Q((l+h)/2)-(Q(l)+Q(h))/2,\qquad Q(h).
```
They express $Q$ as a convex combination with weights $(1-t)^2,2t(1-t),t^2$ at $w=l+t(h-l)$. All the checks here and in (8) can use $`1.4142135<a<1.4142136,\ 1.7320508<H<1.7320509`$.

For $j\ge2$, subtract each bound (11), (12), (14), (15) from $\mathcal C_0$, using $j=2$. The lower bounds on the least coefficient on $`[0,1.2]`$ are $2.20,2.06,2.35,2.35$ respectively, and on $`[1.2,1.36]`$ they are $2.12,1.85,2.10,2.10$, with the appropriate linear piece in (15). Thus (4) is impossible. For (12) these checks of the increasing difference at the right endpoints suffice even for its intermediate expression.

It remains to exclude $j=1$. Put
```math
C_*=2.5+.366w+1.25w^2 .
```
We will prove $`F<C_*-.785`$, contradicting (4).

### Reductions by unused losses

With $`C_*`$ in place of $\mathcal C_0$, bounds (11), (12),
(14)–(15) already give margins greater than $.340,.312,.397$,
respectively. For (12) the derivative in $w$ of its intermediate
upper bound minus $`C_*`$ is $`2H+x-3/x-.366-.5w>0`$, and the
derivative in $x$ at $w=1.085$ is positive up to $2/H$.
Thus any additional $.475$ suffices. In using a uniform price
$P$ below we bound the low block by $`[V-P/2]_+^2`$, since $S\ge0$.

Write $x=x_0$, $y=y_0$. The ones and the copies of $a$ leave at
least $(2-w)n$ and $(2-.94)b$, respectively, so take $n=b=0$.
If some $y'\in I_+$ is smaller than $y$, then $`a<xy'<2`$.
Both ordered losses on this pair are unused and sum to more than
$2(a-1)$. Hence all of $`I_-,I_+`$ have values $x,y$, respectively.
We may also assume every high is at least $x$. Indeed a high $`u<x`$
has ordered losses $2u(x+y)-4$ against $x,y$. At most $u d(x)$
was used to improve (10) in deriving (11), leaving at least
```math
u(3x+3y-R)-4\ge6a-R-4\gt .478 .
```

Every positive-weight high pair $u,v$ of product three may now be
assumed to meet $`I_-\cup I_+`$. Otherwise each of $(xu,yv)$ and
$(xv,yu)$ has product six and neither is $`\{2,3\}`$ as an unordered
pair. For $AB=6$, $`1<A\le B`$, $A\ne2$, one has
$`\{A\}+\{B\}\ge1/5`$ by splitting at $A=6/5,3/2,2$ and using
that $A+6/A$ decreases up to $\sqrt6$. These four cross pairs
in both directions therefore supply at least $.8$ unused loss.
The argument counts distinct vertices even when $u=v$ in value.

### The range $x\ge2/H$

If a positive-weight high pair of product three meets a copy of
$y$, its other endpoint $z=3x/2$ is a separate vertex, possibly
another copy of $y$. We can use $V-P/2\le.32+.75w$ with (9).
Indeed $`h>x`$ gives $P\ge4$, and $h\le x$, $m\ge2$ give
$P\ge2y+1.5w$. For $h\le x$, $m=1$ we have $h=x$.
Add $2b_x(z)=x$ and the unavailable deduction $d(x)$ to the
second line of (10), giving $P\ge 2y+d(x)\ge R$.
Consequently
```math
F\le(.32+.75w)^2+
\max\{G_1(a),G_2(2/H),G_3(2/H)\}. \tag{A}
```

Otherwise all positive-weight high pairs of product three meet
$x$. Charge $g=2-H$ per unit of high endpoint weight on all
high pairs of demand at least three. For demand three the excess
in (5) and the unavailable deduction at $x$ supply, per unit of
edge weight,
```math
x+3/x-2H+d(x)=1/x+w/2\gt 2g.
```
The weight used here is disjoint from that used for low matches
in (11). These high endpoints have total weight at least
$Y-2S-2X$. Subtracting $g(Y-2S-2X)$ in the derivation of (11)
therefore gives
```math
F\le (t+.75w+g)^2+G_i(l)+2gil-12.36g \tag{B}
```
for one of the triples
```math
(i,l,t)=(1,a,a/2),\quad (i,2/H,.531),\quad (i,1.3,a/2)
\quad(i=2,3\text{ in the last two}).
```
Indeed in (9) the linear coefficient of $X$ becomes
$R+2g=4+w/2$. For $p=1$ the quadratic increases up to $a$.
For $p\ge2$ one still has $`pl>(R+2g)/2`$,
and $`(R+2g)l-3+(2p+1)(1-l^2)<0`$ for $p\ge3$ at both lower
endpoints.

### The range $`x<2/H`$

If $q=1$, a positive-weight high pair of product three meeting
$y$ would give the other endpoint $z=3x/2$ with $`1.5<xz<2`$,
leaving more than one unused loss. Each remaining high pair of
product three supplies $`x+3/x-2H\ge1/(2H)>.2`$ per unit of
edge weight. As the total unequal-pair weight is at most $y$,
we can subtract $.1(Y-2S-2y)$ in the proof of (12).
Completing the square with $V-y+1/y$ increased by $.1$ improves
each bound by at least
```math
.1(Y-2V-2/y-.1)\gt .54.
```

For $q\ge2$ we have $P/2\ge H$. Indeed for $h\le x$ the two
copies of $y$ give $P/2\ge2y-3/y\ge H$, and for $`h>x`$ use (10).
Thus $F\le w^2+M_2$. For $p\le2$ or $y\le1.83$ use the first
three bounds for $M_2$ from (14). For $y\ge1.83$ and $p=3$,
subtract also $`2(y^2-3)>.69`$ in (9). For $y\ge1.83$ and $p\ge4$,
the per-unit estimate preceding (15) gives
$`f_p(y)\le f_4(y)=R-6+2y-2/y`$. If this is nonpositive we are
done. Otherwise each successive copy of $y$ contributes at most
$yf_4(y)-2(i-1)(y^2-3)$ for $i=1,\ldots,q$. The first term
is at most $2(R-3)$, the second is $`y(R-6)+4<.36`$, and all
later terms are negative. In summary
```math
F\le w^2+\max\left\{R^2/4-2,\ G_3(2/1.83),\ G_4(2/1.83),
\ 3(R-3)-.69,\ 2(R-3)+.36\right\}. \tag{C}
```

### Arithmetic check

Use the three coefficients above with $`[l,h]=[0,1.085]`$
and $`Q=C_*-B_0`$ for each upper bound $B_0$. Direct substitution
with $`1.4142135<a<1.4142136`$, $`1.7320508<H<1.7320509`$ gives
the following strict lower bounds on the least coefficient.

| Bounds | (11) | (12) | (14)–(15) | (A) | (B) | (C) |
|---|---:|---:|---:|---:|---:|---:|
| Margin | .340 | .312 | .397 | 1.042 | 1.344 | .786 |

Together with the reductions this proves the stated inequality and finishes the proof.

## 6. A bound on the entire remainder of the row

The proof gives an upper bound at **every** $u$ in the same rows. Suppose $k\ge12$, $0\le c\le1/8$. Write $T=k+u$, let $\mathcal L$ be the right side of the theorem, and put
```math
R_0=T/z,\qquad w_0=(1-1/z)(T+R_0-H).
```
With $\Psi$ as below, write
```math
\begin{aligned}
\Psi(w)&=\max\{1.715+.366w+1.25w^2,(H/2+w)^2\}&& (0\le w\le1.085),\\
\Psi(w)&=3.81+5.31(w-1.085)&& (1.085\lt w\le1.36).
\end{aligned}
```
Then
```math
\boxed{\displaystyle
\widehat F_c(T)\le\max\{\mathcal L,\ C(k)+2,\
           \lfloor(R_0^2-HR_0+\Psi(w_0))/2\rfloor\}.} \tag{16}
```
Set $\Psi=+\infty$ outside its range. In fact if $`w_0>1.36`$ the theorem already gives $\widehat F_c(T)=\mathcal L$. In (16) we can omit any $C(k)+j$, $j=1,2$, as a possible exceptional value when
```math
T\lt  k+b_j+(t-1)(k+b_j-H_j(v_j)),\qquad
(b_1,b_2)=(.813,.944),\qquad(v_1,v_2)=(.928,1).
```
In other words, replace $C(k)+2$ by $C(k)$ plus the greatest index not excluded by these tests, or by $C(k)$ if neither survives. In the limit of bounded $ck$, the floor in (16) is $C(k)+k(u-\beta-ck/3)+O(1)$. This retains a bounded error without a lower cutoff such as $10^{12}$ and is a one-sided estimate for scores missed by the first two branches.

**Proof.** Outside the line of the theorem $`ck<1.902-1.176/k`$, so Section 2 gives
```math
w_0\le (2+.268/k)(1.902-1.176/k)/(3-1.5125/8)\lt 1.36 .
```
Suppose the true answer $B$ exceeds $\mathcal L$, and take its least-mass graph. The only use of the line in Section 1 is to exclude $Y\ge U(0)$. That case already gives $j=1,2$ and the necessary tests above by the last-crossing argument. Otherwise (1), $`Y>k+\beta`$ and (2) still hold.

For this one ordinary graph consider the affine function
$F(w)=HY+wL-D$. Sections 3–5 give $F(w)\le\Psi(w)$ up to $1.085$. Indeed (6)–(8) and Section 5 exclude the value $1.715+.366w+1.25w^2$ or higher, except in the second case of Section 3 with price at least $H$, where $(H/2+w)^2$ always suffices. These comparisons use (1) and $`Y>k+\beta`$, independently of (4). At $w=1.085$ the bound is below $3.81$. At $w=1.36$ use the unrefined estimates (11), (12), (14), (15), whose respective maxima are below $5,5.265,5.03,4.98$. In (12) the intermediate expression increases in $x$ at this endpoint. The bounds in Section 3 at $1.36$, using $(H/2+w)^2$ in the second case, are all below $5$. For the equal pairs there, $`P=H+w/4<2.073`$, $`a\eta<.94`$, and $`2bE'\ge.94b+1.08S_*`$ when needed, by the same two lower bounds on $E'$. Thus $`F(1.36)<5.27`$. Linear interpolation gives the second formula.

Finally $Y\le R_0+(1-1/z)L$ by (2), and $Y\le T$. Hence
```math
(Y-R_0)(Y+R_0-H)\le w_0L,\qquad
2B+HR_0-R_0^2\le F(w_0)\le\Psi(w_0).
```
This proves (16). The asymptotic form follows by expanding $1/z=1-c/3+O(c^2)$. $\square$
