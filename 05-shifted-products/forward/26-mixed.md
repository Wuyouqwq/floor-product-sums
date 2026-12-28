# XXVI B. Mixed limits of maximizing score graphs

Use the normalized notation of [Part I](01-stable.md), with $C(q)=q(q-1)/2$,
$\delta=c/(1-c)$, $a_0=0$, $a_j=j+(j-1)\delta$ for $j\ge1$,
$`z_j=\sqrt{a_j}`$ and $f(v)=\lfloor(1-c)v+c\rfloor$. Consider
$k\to\infty$, $`c>0`$, $`ck\to\lambda<\infty`$ and budgets $k+u$,
$`0\le u<1`$. Write $j=\widehat F_c(k+u)-C(k)$. For each maximizing
score graph delete isolates and minimize the total mass subject to
its positive edge demands. Every score persists exactly by maximality.
The minimum is unique, since in logarithmic coordinates the constraints
are linear and the objective is strictly convex.

Suppose the mass probability measures tend to
$`(1-2\rho)\delta_1+2\rho\delta_2`$ for $`0<\rho<1/2`$.
Eventually the following is the complete list. Take $n$ ordinary ones,
$m$ ordinary twos, a vertex $v$ of label $b$ and $t$ special ones,
where
```math
n+2m+b+t=k,\qquad m/k\longrightarrow\rho .
```
Labels here specify the graph and need not equal the shifted floors
of the minimizing coordinates. Scores are the label products with one
added on each edge from $v$ to an ordinary two or a special one.
Thus $j=t-C(b)$. The last column gives the limiting excess mass of
the special vertices over their labels.

| $b$ | $t$ | $j$ | $\tau_{bt}$ |
|---:|---:|---:|---:|
| 0 | 0 | 0 | $1/2$ |
| 1 | 0 | 0 | $1/2$ |
| 2 | 1 | 0 | $7/10$ |
| 1 | 1 | 1 | $5/6$ |
| 2 | 2 | 1 | $9/10$ |

Put $D=a_{2b+1}$ and $L=a_{b+1}$. The exact price of this graph is
```math
T_{bt}(m)=
\min_{z_4\le y\le a_2}
\left\{\left(m+\frac{tL}{D}\right)y+\frac{n a_2+D}{y}\right\}. \tag{1}
```
The minimizing $y$ is the square root of the ratio of the reciprocal
coefficient to the linear coefficient, clipped to the indicated
interval. The ordinary ones and twos, $v$ and the special ones have
coordinates $a_2/y,y,D/y,Ly/D$, respectively. Conversely each listed
graph with the actual maximizing gain $j$ occurs exactly when
$T_{bt}(m)\le k+u$.

## Reduction to a tail with one large error

The band argument of [Part II](02-transition.md), Section 2, and the equality argument
of [Part III A](03-graphs.md), Section 1, apply here up to the equality in the mixed
case. Those steps use only bounded $ck$, positive $c$ and minimality
for the given graph. In detail, retain the two bands
$`[1,1+\delta]`$ and $`[z_4,2(1+\delta)]`$, of labels $q=1,2$,
with counts asymptotic to $(1-2\rho)k,\rho k$. On the remaining
set $W$ write
```math
V=\sum_W y_i=o(k),\qquad b_i=f((1+\delta)y_i)=\lfloor y_i+c\rfloor,
\qquad A=\sum_W b_i.
```
For the retained set $G$ let $`M=\sum_G q_i`$ and
$`\sigma=\sum_G(y_i-q_i)\gg\delta k`$. Part II, (9)–(11), gives
$M+A=k$ and each retained row into $W$ scores at most
$`q_i A+C(q_i)`$. The resulting score bound is
$C(k)+B_W-C(A)$, where $B_W$ is the score within $W$.
Raising each discarded entry to at least $`a_{b_i}`$ and appending
$M$ ones attains or exceeds this bound at a cost increase on $W$
of $O(\delta V)=o(\sigma)$. Hence all row bounds are equalities,
all retained pairs score their label products and $B_W=C(A)+j$.
Every retained one scores $b_i$ against $i\in W$.

Each retained two scores at most $`\lfloor 2y_i+c\rfloor\le2b_i+1`$
against $i\in W$. Scoring $2b_i+1$ requires
$`y_i-b_i\ge(1-c)/2`$. Since each negative deviation has size at most
$c$ and occurs at a positive label,
```math
\sum_W(y_i-b_i)^+\le u-\sigma+cA\lt 1-c.
```
Here $A=o(k)$ and $\sigma/c\gg k$, even when $\lambda=0$.
The row equality $2A+1$ now forces a common unique exceptional
vertex $v$, of label $b$, with score $2b+1$ against every retained
two. Their other scores into $W$ are exactly $2b_i$.

In the comparison with appended ones raise each $y_i$ on $W$ to
at least $`a_{b_i}`$ and also raise $v$ to at least
```math
\max\{b+1/2,\ a_{2b+1}/a_2\}.
```
The total increase is $O(\delta(V+1))=o(\sigma)$.
All labels against ones and all scores within $W$ persist by
maximality. Use the lifted entries $`b_i+e_i`$ from now on, and put
```math
a=e_v\ge1/2,\qquad E=\sum_W e_i\lt u,\qquad R=E-a,\qquad
g_{i\ell}=f((b_i+e_i)(b_\ell+e_\ell))-b_i b_\ell .
```
These gains are nonnegative by Part I. Every two in $W$ other than
$v$ gains at least one against $v$. The tail value
$`K=\sum g_{i\ell}-\sum C(b_i)`$ equals $j$, and every subset has
value at most $j$ by filling with ones.

We can replace ten of the appended ones by five copies of $a_2$.
This costs $5\delta=o(\sigma)$ and cannot lower the score, since
each new two gains at least one against $v$. The extended tail still
has error less than one and value $j$. By Part I, Theorem 2, five
twos exclude $j\ge2$. The gain-one and gain-two constructions of
Part I therefore give, for all sufficiently large $k$,
```math
\begin{array}{ll}
 j=0:\quad E\lt u\lt 0.815 & (13/\sqrt5-5\lt 0.815),\\
 j=1:\quad E\lt u\lt 0.945 & (4\sqrt5-8\lt 0.945).
\end{array} \tag{2}
```
In particular $`R<0.445`$. Among vertices other than $v$ of labels
$0,1,2$ no pair gains. Indeed the product increase is at most
$`2R+R^2/4<1`$.

## The arithmetic reduction

The next two arguments concern just the lifted entries. They apply
also at $\delta=0$ if the following hypotheses are supplied directly.
One distinguished vertex has error $a\ge1/2$, every other label 2
gains at least once against it, the gain is $`j\in\{0,1\}`$, every
sublist has gain at most $j$, and $`E<0.815`$ or $`E<0.945`$,
respectively. No assumption about a large clique is needed.

### Gain zero

Here $`R<0.315`$. Partition $`W\setminus\{v\}`$ into $H$ of labels
$`p_i=b_i\ge3`$ and $Q$ of labels at most two. Write $`X=\sum_H e_i`$.
The total gain on pairs avoiding $v$ is at most
```math
\sum_{i\in H}(p_i+e_i)
\left(X-e_i+\frac{R-X}{1-2e_i}\right)
\le R\sum_{i\in H}(p_i+e_i).
```
Indeed the first term covers $H,H$ pairs by the product bound.
On a gaining pair from $i\in H$ to $\ell\in Q$ use
$`(1-2e_i)g_{i\ell}\le(p_i+e_i)e_\ell`$ by integrality.
The last inequality follows from $X\ge e_i$ and $`2R<1`$.

Write $`q=\sum_{\ell\in Q}(g_{v\ell}-C(b_\ell))\ge0`$.
For each such $\ell$,
```math
(1-a)(g_{v\ell}-C(b_\ell))\le (b+a)e_\ell .
```
For labels at most one this follows from the integer gain and
$`g_{v\ell}\le a b_\ell+(b+a)e_\ell`$. For a two the only case to
check is $g_{v\ell}\ge2$, when
$`(1-a)(g_{v\ell}-1)\le g_{v\ell}-2a`$.
The gains from $v$ to $H$ sum to at most
$`a\sum_H p_i+(b+a)X`$. Combining the bounds yields
```math
\begin{aligned}
 0=K
 &\le -C(b)+q+(b+E)X+\sum_H(Ep_i-C(p_i))\\
 &\le -C(b)+F_b-\sum_H\left((1-E)p_i+p_i(p_i-3)/2\right),\\
 F_b&=\frac{(b+a)(E-a)}{1-a}.
\end{aligned} \tag{3}
```
We used $b+E\le(b+a)/(1-a)$.

For $b=0$, $`F_0\le(1-\sqrt{1-E})^2<0.33`$. For $b\ge1$ the
derivative of $F_b$ in $a$ with $E$ fixed is
$`1-(b+1)(1-E)/(1-a)^2<0`$, so $`F_b<0.63(b+1/2)`$.
Thus $b\le2$ and $`F_b-C(b)<1`$. Each member of $H$ costs more
than $0.555$ in (3), and a label at least four costs more than two.
The sole remaining possibility for nonempty $H$ is a single three.
If its error is $x$, it gains nothing against $Q$, since
```math
\frac{(3+x)(0.315-x)}{1-2x}\lt 1 .
```
Against $v$ its gain is at most two, as
$`3a+(b+a)x\le3E<3`$. This would give
$`K\le -C(b)+q-1\le -C(b)+F_b-1<0`$. Hence $H$ is empty.

Now $q=C(b)$. For $b=0,1$ there is no extra edge beyond the
prescribed one gain on each two. For $b=2$ one extra gain is needed.
It cannot come from a zero, since $`(2+a)(0.815-a)<1`$ for
$a\ge1/2$, or from a two, since a gain of two would require
$`E\ge2\sqrt6-4>0.815`$. Thus one special unit gains one against
$v$. This proves the first three rows.

### Gain one

Delete vertices of nonpositive marginal as in Part I, Section 3.
All deletions preserve $K=1$ because every subset has value at most
one. Of the seven gain-one cores in Part I, Section 4, only
$(1,1)$ and $(1,1,2)$ can occur. Indeed the cores $(2,2,2)$,
$(2,2,2,2)$, $(0,2,2)$ and $(1,2,2)$ all require a gaining
pair of labels at most two avoiding $v$. The core $(1,2,2,3)$
has gains on both edges from the one to the twos. Their only
common endpoint is the one, so that vertex must be $v$.
If the three has error $h$, its gains against the twos require
```math
R\ge h+2(1-2h)/(3+h)\ge1/2 ,
```
contrary to (2). The surviving cores necessarily contain $v$.
In the second it must be the two. The first has one unit partner
and the second has two, each gaining one against $v$.
Thus $(b,t)$ is $(1,1)$ or $(2,2)$.

Each unit partner costs error at least $(1-a)/(b+a)$. Therefore
the core costs at least
```math
a+t(1-a)/(b+a)\ \ge\
\begin{cases}5/6 &(b,t)=(1,1),\\9/10 &(b,t)=(2,2),\end{cases}
```
since both expressions increase on $a\ge1/2$. The error $D_0$
outside the core is less than $0.112$ or $0.045$, respectively.

Restore vertices in reverse order. Every restoration has zero
marginal. Suppose a first vertex of label $p\ge3$ is restored with
error $x$. Against the previously restored vertices, all of labels
at most two, its total gain is at most
```math
(p+x)(D_0-x)/(1-2x)\le(p+x)D_0.
```
Against the core the product bound gives at most
$(p+x)(E-D_0)+4x$. Thus $p\ge4$ is impossible, since
$`(p+0.112)0.945+0.448<C(p)`$. For $p=3$ the gain outside the core
is zero, and against $v$ at most two, as $`3a+(b+a)x\le3E<3`$.
In the second core each unit error is less than
$0.945-a-(1-a)/(2+a)\le0.245$, so
$`3.045\cdot1.245<4`$ excludes a further gain. In the first core the
unit partner has error below $0.445$, so its gain against the three
is at most one. To reach the required three gains it would need
one while $v$ contributes two, forcing
$E\ge x+(3-2x)/(3+x)\ge1$. This excludes the first restored
label at least three.

Consequently each restored two gains exactly one against $v$,
each restored one gains nothing, and any restored zero is isolated.
In both gain cases all nonspecial ones and twos in $W$ can now be
included in the ordinary classes, since their entire score rows have
the stated form. Isolated zeros are absent. This proves completeness.

## Exact price and the boundary of the set of limits

Graph symmetry and uniqueness make the ordinary classes constant,
say $x,y$, and all special ones equal. Write $s$ for the coordinate
of $v$. The constraints give
```math
x\ge\max(1,a_2/y),\qquad y\ge z_4,\qquad s\ge D/y .
```
The special vertices together cost at least $s+tL/s$. On
$`z_4\le y\le a_2`$ this last expression is increasing for $s\ge D/y$
since $`(D/a_2)^2>tL`$ for small $c$. At $c=0$ the two closest
comparisons are $`9/4>2`$ and $`25/4>6`$. Taking the indicated lower
bounds at equality gives the coordinates following (1).
All demands hold. The ordinary products have scores $1,2,4$,
and the two special kinds of augmented edges are tight.
The remaining products have strict limiting margins, since $s$
tends to $b+1/2$ and the special ones, when present, tend to $4/3$
or $6/5$. Thus all scores are exact for small $c$.

For $`y>a_2`$ the relaxed special cost
$\min_{s\ge D/y}(s+tL/s)$ can decrease by at most
$D(1/a_2-1/y)$ from its value at $a_2$, by the derivative bound
$1-tL/s^2\le1$. The ordinary twos then cost an extra
$m(y-a_2)$ and the ordinary ones still cost at least $n$.
This proves (1) globally in the mixed regime.

The same formula holds up to both ends, for $k\ge10^{12}$,
$`0<\delta\le10^{-6}`$, $m\ge1$ and $n\ge0$. When $m=1$ the
missing bound $y\ge z_4$ is immaterial, since $n\ge k-6$ and
the relaxed expression in (1) decreases all the way to $a_2$.
For $`y>a_2`$ and $n\ge2$, use cost at least $n$ for the ones.
The derivative of the remaining lower bound is $m+tL/D-D/y^2$
when $s=D/y$ is active and $m$ otherwise. The first expression
is at least $0.24$ by substitution in the five rows. If $n\le1$,
use $na_2/y$ and $m\ge(k-5)/2$ instead. The product checks on
the clipped interval hold on this whole range. In fact
$2\le y\le 2.000001$, $1\le x\le1.000001$, and all remaining
nontight special products have distance at least $0.19$ from
the nearest score change. Thus no nonuniformity in the class sizes
affects the price.

Write
```math
g(r)=\min\{r,1/8+r/2\}.
```
Uniformly over the same five families, including the ends,
```math
T_{bt}(m)-k
=\tau_{bt}+\delta k\,g(m/k)+O(\delta+\delta^2 k). \tag{4}
```
Indeed $y=2+\theta\delta$ with
$3/4+O(\delta)\le\theta\le1$, and
$x=1+(1-\theta)\delta/2+O(\delta^2)$. Minimizing
$(1-2r)(1-\theta)/2+r\theta$ over $`[3/4,1]`$ gives $g(r)$.
For $`\rho<1/4`$ the exact minimum in (1) is eventually at $a_2$,
and for $`\rho>1/4`$ at $z_4$, by the sign of the derivative.
Formula (1) also covers $\rho=1/4$.

Along a sequence with fixed maximizing gain $`j\in\{0,1\}`$, a given
row of that gain can realize the prescribed mixed limit along the
whole sequence exactly when
```math
\liminf\frac{u-\tau_{bt}}{\delta k}\ \ge\ g(\rho). \tag{5}
```
Necessity follows from (4). For sufficiency put
$`h_k=(g(\rho)-(u-\tau_{bt})/(\delta k))^+`$.
Taking $m=\lfloor k(\rho-\sqrt{h_k+1/k+\delta})\rfloor$
eventually covers the deficit and the normalized error in (4),
since every slope of $g$ is at least $1/2$. For a subsequential
limit use $\limsup$ in (5). Allowing all rows at that gain amounts
to using $\tau=1/2$ for $j=0$ and $\tau=5/6$ for $j=1$.
For $`\lambda>0`$ and $u\to u_0$ the condition becomes
$u_0\ge\tau+\lambda g(\rho)$. Formula (5) retains the finer
information needed at $\lambda=0$, $u_0=\tau$.

## Existence when only the two limiting parameters are fixed

If one may choose the sequence $k,c,u$, the exact condition for a
specified row and a specified $`0<\rho<1/2`$ is
```math
\boxed{\quad \tau_{bt}+\lambda g(\rho)\le u_0\le U_j(\lambda),\qquad
\begin{aligned}
 U_0(\lambda)&=\min(13/\sqrt5-5,\ 2/3+3\lambda/8),\\
 U_1(\lambda)&=\min(4\sqrt5-8,\ 5/6+3\lambda/8).
\end{aligned}\quad} \tag{6}
```
The lower bound follows from (4). For the upper bound apply the
stable and $d=4$ offers of gain $j+1$ in Part II, Section 1.

First assume both inequalities strict and $`\lambda>0`$. Set
$c=\lambda/k$, $u=u_0$ and $m=\lfloor\rho k\rfloor$. The price
is affordable by (4), and the stable and $d=4$ offers have gains at
most $j$. To exclude the other offers put
```math
m_d=(\sqrt d-1)/2+\lambda(d-1)/(2d),\qquad
\mathcal D=\{2,3,5,6,7\}.
```
For $j=0,1$ and every $\lambda\ge0$,
```math
U_j(\lambda)\lt \sqrt2-1/2+\lambda/4
=\min_{d\in\mathcal D}(m_d+1/\sqrt d).
```
The minimum follows by monotonicity in $d\ge2$. For the strict
inequality it suffices to check $U_1$ at the intersection of its
two linear pieces, since the gap is smallest there.

By Kronecker's theorem one can choose arbitrarily large $k$ with
all the fractional parts
```math
v_d=\{d(k+u)/z_d\}
```
in a fixed small open interval near one but bounded away from one,
such that $`u-m_d-v_d/\sqrt d`$ is uniformly negative for every $d$.
Indeed the arguments are $`\sqrt d\,k`$ plus constants and $o(1)$,
and $1$ and the five square roots are rationally independent by
the multiquadratic basis theorem. Each ordinary offer in Part II
then loses a positive multiple of $k$ to $C(k)$. For the extra
numerator, Part II, (2), requires $\gg k$ tail entries, since
$1-v_d$ is bounded below and $\delta\asymp1/k$. Some label
$`1\le b'<d`$ occurs $\gg k$ times. As $d$ is squarefree, products
within that class have a loss bounded below by a positive constant
per pair, since $(b')^2/d$ is nonintegral. Hence the extra offer
loses order $k^2$. The exact envelope of Part II proves maximality.

For weak inequalities in (6) approximate by strict ones and take a
diagonal subsequence. At $`\lambda>0`$ decrease $\rho$ slightly to
open the lower bound, then approximate $u_0$ in the open interval.
At $\lambda=0$, the gain-zero rows allowed by (6) have a nonempty
open interval for small positive $\lambda$. The only gain-one
possibility there is $(b,t)=(1,1)$ and $u_0=5/6$. A positive
$\lambda$ tending to zero opens the interval because
$`g(\rho)<3/8`$. This proves both endpoint inclusions.
