# XIII. Growth of the minimum mass between two shifts

Use the normalized notation of [Part I](01-stable.md) and
the log-coordinate multiplier argument of
[Part IV](04-last.md). Allow the unshifted endpoint $c=0$.
For fixed integers $k\ge14$, $j\ge1$, let $M_j(c)$ be the minimum
mass realizing score **at least** $C(k)+j$. Fix $`0<u\le1`$ and put
```math
P(c)=\min\{k+u,M_j(c)\},\qquad
U(c)=k+\min\{u,\tau_j(c)\},\qquad z(c)=\sqrt{a_2(c)} ,
```
where $`\tau_1,\tau_2`$ are the two prices of Part I and
$\tau_j=1$ for $j\ge3$. Thus $P\le U$ by the stable constructions.
The default choice $u=1$ clips to the full row.

Put $a=\sqrt2$, $s=a-1/2$ and define
```math
R(x)=(1+2x-a)k+x^2-ax+s^2-2j,\qquad
H(x)=2s+2\sqrt{[R(x)]_+}.
```

**Growth inequality.** For $`0\le v\le c<1`$, take $h=H(u)$. Then
```math
\boxed{\quad P(c)\ \ge\
\min\left\{U(c),\ h+(P(v)-h)\frac{z(c)}{z(v)}\right\} .\quad} \tag{1}
```
One may always use the smaller $h=H(U(c)-k)$.
In particular $`H(1)=2\sqrt2-1+ 2\sqrt{[(3-\sqrt2)k+13/4-2\sqrt2-2j]_+}<k`$.
Since $`(\log z)'=1/[2(1-c)(2-c)]\ge1/4`$, (1) implies
```math
P(c)\ge \min\{U(c),P(v)+(k-h)(c-v)/4\}.
```
The order $\sqrt{k}$ of the loss in the slope is necessary.

## An integer estimate for the exact ones

Take any list of score $B\ge C(k)+j$ and mass $`T=k+x<U(c)`$.
The diagonal estimate $T^2-2B\ge T-1/4$ implies $`0<x<1`$.
Use the Part I labels $`b_i=f_c(y_i)`$, errors $`e_i=y_i-b_i`$,
and gains $`g_{it}=f_c(y_i y_t)-b_i b_t`$. We have
```math
0\le g_{it}\le b_i e_t+b_t e_i+e_i e_t .
```
Write $\sum b_i=k-l$. Then $l\ge1$ since $l=0$ would give a
tail of total error $`x<1`$ contradicting the two prices and the
gain bound of Part I. Put $E=\sum e_i=l+x$, let $n$ count the
exact ones and $S$ denote the mass below one. We claim
```math
n+7S\le8E+1. \tag{2}
```

Delete the exact ones, which have zero incident gains. Split the
remaining indices into $G$, those with $b_i=1,2$ and $`e_i<1/9`$,
and the rest $D$. No edge within $G$ has positive gain since
$`4/9+1/81<1`$. Call an index of $D$ active if it has positive
gain with some member of $G$. Write
```math
L=\sum_G e_i,\quad F=\sum_D e_i,\quad p=l+1-F\gt L,\qquad
Y=\sum_D y_i,\quad Y_*=\sum_{D\ {\rm active}}y_i.
```
For each $i\in G$ the integer
```math
t_i=\sum_{q\in D}g_{iq}-l b_i-C(b_i)
\le 1-b_i p+e_i Y_*
```
uses $`b_i-C(b_i)=1`$. A positive $t_i$ requires $`e_iY_*\ge p`$,
so at most $`LY_*/p\le Y_*`$ such indices occur. Consequently
$`\sum_G t_i\le Y_*+LY_*\le Y_*+pY`$.

Now $`B=C(k-l)+\sum_{i<q}g_{iq}-\sum_i C(b_i)`$, and the
within-$D$ gains sum to at most
$`F\sum_D b_i+F^2/2-\sum_D b_i e_i`$. It follows that
```math
\begin{aligned}
ln+j
&\le Y_*+pY+(F-l)\sum_D b_i+F^2/2
      -\sum_D(C(b_i)+b_i e_i)-C(l)\\
&\le (3l+1)/2+Y_*+\sum_D (b_i-C(b_i)-b_i e_i),
\end{aligned}
```
using $p+F=l+1$ and $pF+F^2/2\le(l+1)^2/2$.

The contribution of an index of $D$ to the last two terms is
at most $8e_i$, and at most $e_i$ for $b_i=0$. Indeed, at an
inactive index only labels 1 and 2 need checking, and there
$e_i\ge1/9$. At an active index, $`1\le2e_i+(b_i+e_i)/9`$ gives
$`e_i\ge(9-b_i)/19`$. For $1\le b\le4$ use
$2b-C(b)\le(7+b)(9-b)/19$ directly, and for $b\ge5$ use
$2b-C(b)\le0$. Hence
```math
ln+j\le(3l+1)/2+8F-7S.
```
For $n\ge2$ this gives (2), since
$(3l+1)/2-(l-1)n-j\le1$. For $n\le1$ use $S\le E$.

## The support and the price cap

Consider a minimum-mass realization of a fixed positive edge-demand
graph of total demand at least $C(k)+j$ with $`T=k+x<U(c)`$.
Here $B$ denotes its actual score, allowing surplus. As in Part IV,
in logarithmic coordinates we have nonnegative weights $\lambda_e$
on tight edges with sum at each vertex equal to its coordinate.
All weight at lows is matched to highs above one. The highs have
mass $Q=T-n-S$, and $Q-S$ of their incident weight remains
after matching lows. Each remaining tight edge at a high has demand
at least two. A high-high pair has average endpoint at least $a$,
and a high tight with a one is at least $a_2(c)\ge a$.
Summing endpoint values against incident weights therefore gives
the high diagonal bound $S+a(Q-S)$. Add the block below one,
the diagonal of the ones and the twice-counted losses incident
to ones to obtain
```math
T^2-2B \ge S^2+S+a(T-n-2S)+n+2nE .
```
Using $B\ge C(k)+j$ gives
```math
(S-s)^2 \le R(x)-n(2E+1-a).
```
Adding $n(S-s)+n^2/4$ gives the pointwise bound
```math
(S+n/2-s)^2
\le R(x)+\tfrac n4(n+4S-8E-2)\le R(x) \tag{3}
```
by (2). As $R$ is increasing on $`[0,1]`$, this gives
$n+2S\le H(x)$ and $`2\sum_{d_e\ge2}\lambda_e\ge T-H(x)`$.
In particular $R(U(c)-k)\le0$ precludes a strict realization.

Parametrize the graph minimum by $q=z(c)$ and call it $Y(q)$.
The demand thresholds $a_d=(d-1)q^2-(d-2)$ show by uniform
rescaling that $Y$ is continuous and nondecreasing. For $`q'>q`$,
apply AM–GM to the new-to-old coordinate ratios on the tight
edges. Each edge contributes at least
$`2\lambda_e\sqrt{a_{d_e}(q')/a_{d_e}(q)}`$ to the new mass,
and the square root is at least $q'/q$ if $d_e\ge2$. Thus at a
strict point $`Y(q)=k+x<U(q)`$,
```math
Y(q')\ge Y(q)+(Y(q)-H(x))(q'/q-1). \tag{4}
```
Here and below write $U(q)$ for the cap at the shift parametrized
by $q$. It is nondecreasing and concave. Indeed, with
$w=\sqrt{4q^2-3}$ the four nonconstant candidate prices are
```math
2q-2,\qquad (5w+1/w)/2-5,\qquad 4q-1/q-4,\qquad 4w-8 .
```
The second has second derivative $`(96-104q^2)/w^5<0`$ and the
other checks are immediate. A minimum of concave functions is
concave.

If $`P(c)<U(c)`$ fix a graph attaining $M_j(c)$ by prescribing its
positive scores. Existence follows from the compactness argument
of Part I, or by prescribing only $C(k)+j$ units of demand and
removing isolated vertices. Set $q_1=z(v)$, $q_2=z(c)$ and take
the left endpoint $q_0$ of the component of $`Y<U`$ containing $q_2$
inside $`[q_1,q_2]`$. For $`v<c`$, apply (4) from the interior to $q_2$
and pass to $q_0$, replacing $H(x)$ by $h=H(U(q_2)-k)$. Thus
```math
P(c)\ge h+q_2\,\frac{Y(q_0)-h}{q_0}.
```
If $`q_0=q_1`$, use $Y(q_0)\ge P(v)$. Otherwise $`Y(q_0)=U(q_0)`$
and concavity bounds $`(U(q_0)-h)/q_0`$ below by the lesser of its
values at $`q_1,q_2`$. This proves (1), including the trivial cases
$P(c)=U(c)$ and $v=c$.

### A certified upper bound for the forward problem

The growth inequality can turn a lower bound into an exact value even outside the ranges in Parts II, IV and IX. Suppose $`0\le u<1`$, $t=k+u$ and $B$ is an attained score at least $C(k)+P_c(u)$. Set $j=B+1-C(k)$. If the true answer is at least $B+1$, then $`u<\tau_j(c)`$, so applying (1) with clipping height $`u'>u`$ and letting $u'\downarrow u$ gives
```math
M_j(0)\le h+(t-h)\sqrt{2/a_2(c)},\qquad h=H(u).
```
Indeed the cap stays strictly above the price and $`M_j(0)\le M_j(c)`$ throughout. The same bound holds for the other choices of $h$ valid at $v=0$. It follows that
```math
\boxed{\quad \widehat F_c(t)\le\max\{B,F_0(h+(t-h)\sqrt{2/a_2(c)})\}.\quad}
```
Increasing $h$ or rounding the argument of $F_0$ upwards preserves this bound. The [evaluator](shifted.py) uses directed rational rounding and the [unshifted formula](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md). In particular it can prove optimality by meeting this upper bound. For a higher trial target in place of $B+1$ the same inequality for $M_j(0)$ remains necessary, allowing bisection.

## Why a bounded loss in the slope fails

Use the [first-quarter theorem](09-first.md) at shift zero.
Fix $j=1$ and put $m=\lceil a(k-1/2)\rceil$,
$\xi=m-a(k-1/2)$. By density of irrational rotations there are
arbitrarily large $k$ with $`.02<\xi<.04`$. Choose the largest
integer $d\ge0$ of parity $m$ with
```math
d^2\le m^2-2k(k-1)-4j=2a(k-1/2)\xi+\xi^2+1/2-4j.
```
Thus $d$ has order $\sqrt k$. Put $b=d+1$ and $N=(m-d)/2$.
The list of $N$ copies of $z(c)$ and $b$ copies of $1/z(c)$
scores $N(N+b-1)=(m^2-d^2)/4\ge C(k)+j$. Its cost at zero is
```math
T_0=(m+1)/a=k+(a-1)/2+\xi/a\lt k+1/4 .
```
This is $M_j(0)$ by the first-quarter theorem. Indeed every cheaper
two-value list has numerator $2N'+b'\le m$, so scores at most
$`(m-1)^2/4<C(k)+j`$. At $c=0$ the right derivative of the displayed
list's cost is
```math
\left.\frac{d}{dc}(Nz(c)+b/z(c))\right|_{0}
=\frac{T_0-a b}{4}.
```
This bounds the upper right derivative of $M_j$ from above.
For $u=1$ the cap at zero is strictly greater than $T_0$, hence
no growth bound with slope $(k-O(1))/4$ holds uniformly.

## The slope starting at zero

Here we also use the stabilization bound $ck\ge6-2\sqrt2$ of
[Part IV](04-last.md). For $k\ge32$ or $j\ge3$, (1)
is valid with the additional choice
```math
h_v=2s+2\sqrt{\max\{5,R(P(v)-k)\}}. \tag{5}
```
At $v=0$ and for **all** $k\ge14$, (1) therefore holds with
```math
h=\min\{H(U(c)-k),\,2s+2\sqrt{ak+4}\}. \tag{6}
```
In particular the slope in the linear estimate may be taken to
be $`(k-2\sqrt[4]{2}\sqrt k-O(1))/4`$ uniformly at $v=0$.

To prove (5), suppose $`P(c)<U(c)`$ and use the same fixed graph.
In this range $(U(q)-H(1))/q$ is strictly decreasing. For $j\ge3$
the cap is constant. For $k\ge32$ one has $`k-H(1)>16`$, while
$`qU'(q)<16`$ on every smooth piece. Indeed the cap is constant
above $3/2$ and the four derivatives below $3/2$, multiplied by
$q$, are bounded above by $`16q^2/w\le36/\sqrt6<16`$.
Consequently the left endpoint argument with $h=H(1)$ rules
out any point of equality $`Y(q_0)=U(q_0)`$ at that endpoint.
We may use (4) directly at $q_1$, with $Y(q_1)=k+x\ge P(v)$.

Write $`t=q_2/q_1`$ and $\rho=1-1/t$. A strict point requires
$`c<(6-2a)/k<16/(5k)`$. Hence
```math
0\le\rho\le1-\sqrt{(2-2c)/(2-c)}\le1/k
```
by squaring for $k\ge14$. The function
```math
k+x-\rho\big(2s+2\sqrt{\max\{5,R(x)\}}\big)
```
is increasing for $0\le x\le1$, since
$`(2k+2-a)/(k\sqrt5)<1`$. Replacing $H(x)$ in (4) by this enlarged
loss and then taking $x=P(v)-k$ proves (5).

At zero shift, take $m=\lceil\sqrt{2k(k-1)+4j}\rceil$.
At numerator $m+1$, the two-value list with zero or one reciprocal
according to parity has score $\lfloor m^2/4\rfloor\ge C(k)+j$.
Thus $P(0)\le(m+1)/a$. If $R(1)\le0$ the conclusion is immediate.
Otherwise $`j<k`$, and with $N=2k(k-1)+4j$,
```math
R(P(0)-k)\le (m^2-N)/2+7/4-a
\le\sqrt N+9/4-a \lt  ak+2.
```
This gives (6) for $k\ge32$. For $k\le31$ simply use
$R(1)\le ak+4$ in (1).

### The best leading coefficient for each fixed target

Define
```math
\theta_1=2/3,\qquad \theta_2=5/6,\qquad
\theta_j=a-1/2\quad(j\ge3).
```
For $j=1,2$ and $k\ge32$, one may use $h=H(\theta_j)$ at $v=0$
in (1). In fact at shift zero take $n$ copies of 2, $b$ copies
of $3/2$ and $j$ copies of $2/3$, where $b=j+1$ for odd $k$,
$b=j+3$ for even $k$ and $4n=2k-3b-(j-1)$. This has mass
$k+\theta_j$ and score
$4C(n)+3nb+nj+2C(b)+bj=C(k)+j$. Apply (5) and
$`R(\theta_j)>5`$. Together with (6) this gives the slope
```math
\big(k-2\sqrt{1+2\theta_j-a}\,\sqrt k-O(1)\big)/4.
```

The displayed coefficient of $\sqrt k$ is optimal **for every
fixed positive integer $j$**. For this sharpness assertion only,
use the large-$k$ envelope of [Part II](02-transition.md).
For
$`d\in\{2,3,5,6,7\}`$ put
```math
\beta_d=(\sqrt d-1)/2,\quad
p_d=\lceil\sqrt d(k+\beta_d)\rceil,\quad
\xi_d=p_d-\sqrt d(k+\beta_d),\quad
x_d=\beta_d+\xi_d/\sqrt d.
```
Choose $k\to\infty$ with $\xi_2$ approaching
$`\eta=a(\theta_j-\beta_2)\in(0,1]`$ from below,
$k(1-\xi_2)\to\infty$ and $`.97<\xi_d<.99`$ for all other $d$.
This follows from Kronecker
density, since $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$ are
linearly independent over $\mathbb Q$. For example, take
$`1/(2r)<\eta-\xi_2<1/r`$ and $`k>r^2`$ successively.
Then $`x_2<\theta_j<1`$
and $`x_2<x_d`$ for all the other $d$.

We claim $`M_j(0)=k+x_2`$. The construction above for the bounded-loss
obstruction applies with this $j$, $m=p_2-1$ and $\xi=\xi_2$, giving
the upper bound. If a cheaper list existed, choose $T'$ strictly
between its cost and $k+x_2$, avoiding all $`\sqrt d\,T'\in\mathbb Z`$.
The cheaper list, expanded by $1/\sqrt{1-c}$, would still fit at
$T'$ and meet the target for all sufficiently small $`c>0`$.
In Part II the stable and exceptional $d=4$ candidates cannot meet
the target. For $j\ge3$ they give at most $C(k)+2$, while for
$j=1,2$ their limiting prices for the target are at least
$\theta_j$. Each ordinary numerator is at most $p_d-1$,
giving score at most
```math
H_d(p_d-1)+3
= C(k)-k(1-\xi_d)/\sqrt d+O(1)\lt C(k)
```
for large $k$. For each fixed such $k$, no extra numerator is
possible once $c$ is small enough. Its limiting cost is
$`(\lfloor\sqrt d\,T'\rfloor+1)/\sqrt d>T'`$, and the number of
tails at that numerator is finite. This contradiction proves
the claim.

Now the reciprocal count $b$ in the two-value construction satisfies
$b/\sqrt k\to\sqrt{2a\eta}$, so $ab/\sqrt k\to2\sqrt{1+2\theta_j-a}$.
The same derivative comparison proves the asserted sharpness.

## Sharp growth from an arbitrary starting shift

Use the notation and inequalities (1)–(4) above. In particular $a=\sqrt2$, $s=a-1/2$, $z(c)=\sqrt{(2-c)/(1-c)}$, $`0\le v\le c<1`$, $`0<u\le1`$, $k\ge14$, $j\ge1$, and
```math
P(c)=\min\{k+u,M_j(c)\},\qquad U(c)=k+\min\{u,\tau_j(c)\}.
```
Here $M_j$ is the minimum mass for score at least $C(k)+j$ and $\tau_j=1$ for $j\ge3$. Put
```math
\theta_1=2/3,\quad \theta_2=5/6,\qquad
\Theta_j=\begin{cases}
(2\theta_j+\tau_j(0))/3&j=1,2,\\
a-1/2&j\ge3,
\end{cases}
\qquad A_j=1+2\Theta_j-a .
```
Thus $\tau_1(0)=13/\sqrt5-5$, $\tau_2(0)=4\sqrt5-8$, and $`1<A_j\le a`$.

**Theorem.** For every starting shift $v$ one may use
```math
h=\min\left\{H(U(c)-k),\ 2\sqrt{ak}+5,\ 2\sqrt{A_jk}+7\right\}
```
in both estimates
```math
\begin{aligned}
P(c)&\ge\min\{U(c),h+(P(v)-h)z(c)/z(v)\},\\
P(c)&\ge\min\{U(c),P(v)+(k-h)(c-v)/4\}.
\end{aligned}
```
For each fixed $j$, the leading coefficient $2\sqrt{A_j}$ of the loss in the slope numerator is best possible uniformly in $v$. Over all $j$ the sharp coefficient is $`2\sqrt[4]2`$. For $j=1,2$ allowing a positive starting shift increases the sharp coefficient compared with the estimate from $v=0$.

### Keeping the losses between high entries

The first choice of $h$ was proved in (1). For $`14\le k<32`$ it suffices on its own since
```math
H(1)\le 2s+2\sqrt{(3-a)k}\lt \min\{2\sqrt{ak}+5,2\sqrt{A_jk}+7\}.
```
Suppose $k\ge32$, $`v<c`$ and $`P(c)<U(c)`$. Then $`ck<6-2a`$ by [Part IV](04-last.md). Fix a demand graph attaining $P(c)$ and write $Y(q)$ for its minimum mass at $q=z(\cdot)$. At $q_1=z(v)$ we have $`Y(q_1)<U(v)`$. Indeed $(U-H(1))/q$ is strictly decreasing in $q$ since $`k-H(1)>16`$ and $`qU'(q)<16`$ on each smooth piece. If the component of $`Y<U`$ containing $q_2=z(c)$ had a left endpoint in $`[q_1,q_2)`$ with $Y=U$, (4) above, by passage to the endpoint, would give $`Y(q_2)>U(c)`$.

Write
```math
T=Y(q_1)=k+x,\quad p=P(v)-k\le x,\quad
\lambda=kv,\quad w=\min\{v,1/(2k)\}.
```
Use the exact ones count $n$, low mass $S$ and high mass $Q=T-n-S$ of a minimizing list for this graph at $v$. Write $b$ for the number of highs and $D$ for their sum of squares. In addition to the bound $D\ge D_0=aQ+(1-a)S$ we have
```math
D\ge 2b-S .
```
Indeed, sum high endpoint values against the tight-edge weights to obtain $D$, and reciprocals to obtain $b$. A high pair $y,y'$ has $yy'\ge2$ and hence $y+y'\ge2(1/y+1/y')$. A high tight with a one has $y\ge2$. A high matched to a low satisfies $y\ge2/y-1$, and all low weights sum to $S$.

Each ordered pair of distinct highs contributes loss at least $w(yy'-1)$. Set $`b_0=(D_0+S)/2\le Q`$, using $S\le Q$. Thus the high diagonal and these losses contribute at least
```math
(1-w)D+w(Q^2-b^2)\ \ge\ D_0+w(Q^2-b_0^2-D_0).
```
For $b\le b_0$ this follows directly. For $`b>b_0`$ use $`D-D_0\ge2(b-b_0)`$ and $`w(Q+1)<1`$. By (3) above,
```math
n+2S\le H(1)\lt 3\sqrt k,\qquad
Q\ge k-3\sqrt k,\quad b_0\le(k+1)/a,\quad D_0\le a(k+1).
```
It follows that $`Q^2-b_0^2-D_0\ge k^2/2-6k\sqrt k`$. Keeping this additional loss in (3) gives
```math
(S+n/2-s)^2\le R(x)-wk^2/2+3\sqrt k. \tag{A}
```

### Two bounds for the initial price

We first prove
```math
R(p)-wk^2/2\le ak+4. \tag{B}
```
If $\lambda\ge1/2$, use $`R(p)\le R(1)<(3-a)k`$ and $wk^2/2=k/4$. Otherwise, strict feasibility implies $`R(1)>0`$ and thus $`j<k`$. Put
```math
N=2k(k-1)+4j,\quad m=\lceil\sqrt N\rceil,\quad T_0=(m+1)/a .
```
The zero-shift list with numerator $m+1$ and zero or one reciprocal according to parity has score $\lfloor m^2/4\rfloor\ge C(k)+j$. Its deformation to shift $v$ has price at most $T_0z(v)/a$. We have $`T_0<k+2`$ and
```math
R(T_0-k)=(m^2-N)/2+7/4-a\le\sqrt N+9/4-a\lt ak+2 .
```
Since $v\le1/(2k)$, squaring gives $z(v)/a\le1+v/4+v^2/4$. Thus $P(v)\le T_0+\lambda(1+3/k)/4$. The increase in $R$ is at most
```math
(2k+6)\lambda(1+3/k)/4\le k\lambda/2+2 ,
```
which proves (B).

For $j=1,2$ we also have
```math
R(p)-wk^2/2\le A_j k+26. \tag{C}
```
First, $p\le\tau_j(0)+13/k$. Indeed the winning zero-shift stable prices $J,V$ of [Part I](01-stable.md) have derivatives at most $8/\sqrt5$ in $\delta=v/(1-v)$ and $`v<(6-2a)/k<.1`$.

If $\lambda\le1/2$ use the following list as well. Put $b=j+1$ for $k$ odd and $b=j+3$ for $k$ even, $4N=2k-3b-(j-1)$, $Z=\sqrt{4+3\delta}$ and $y=(3+2\delta)/Z$. Take $N$ copies of $Z$, $b$ of $y$, and $j$ of $1/y$. These give at least
```math
4C(N)+3Nb+Nj+2C(b)+bj=C(k)+j
```
by $Zy=3+2\delta$, $`Z/y>1`$ and $y^2\ge2+\delta$. The cost at zero is $k+\theta_j$. The derivatives in $\delta$ satisfy $Z'\le3/4$ and $`0<y'\le7/16`$, so the cost derivative is at most $3N/4+7b/16\le3k/8$. Hence $p\le\theta_j+3\lambda/8+1/k$.

For $0\le\lambda\le1/2$, the maximum of
```math
\min\{\tau_j(0),\theta_j+3\lambda/8\}-\lambda/4
```
is $\Theta_j$, attained at $`\lambda_* = 8(\tau_j(0)-\theta_j)/3\in(0,1/2)`$. For larger $\lambda$ use $`\tau_j(0)-1/8<\Theta_j`$. We obtain $p-\min(\lambda,1/2)/4\le\Theta_j+13/k$. Since $`p^2-ap+s^2-2j<0`$, this proves (C).

### From the graph to the price

Take $(A,B)=(a,4)$ in (B), or $(A,B)=(A_j,26)$ in (C). Since $R(x)-R(p)\le3k(x-p)$, (A) gives
```math
n+2S\le L(x):=2s+2\sqrt{Ak+B+3\sqrt k+3k(x-p)}.
```
Put $`t=q_2/q_1`$, $\rho=1-1/t$. The bound $`ck<6-2a`$ gives $\rho\le1/k$ by squaring. The tight-edge comparison behind (4) above now yields
```math
P(c)\ge t[k+x-\rho L(x)]\ge t[P(v)-\rho L(p)]
```
because $`\rho L'(x)\le3/\sqrt{Ak}<1`$. For (B),
```math
L(p)\le2\sqrt{ak}+2s+(3+4/\sqrt k)/\sqrt a\lt 2\sqrt{ak}+5.
```
For (C) and $k\ge96$,
```math
L(p)-2\sqrt{A_jk}\le 2s+2(\sqrt{k+3\sqrt k+26}-\sqrt k)\lt 7.
```
The right side decreases with $\sqrt k$ and is below 7 at 96. For $`k<96`$ use $`H(1)<2\sqrt{A_jk}+7`$, since $`\sqrt{3-a}<1.26`$ and $`A_j>1`$. This proves the first estimate. The second follows from $t\ge1+(c-v)/4$ and $`P(v)>k>h`$.

### Sharpness for each fixed target

Use the large-row envelope of [Part II](02-transition.md) only for this step. Set $`\lambda=\lambda_*`$ for $j=1,2$ and $\lambda=1/4$ for $j\ge3$. For $d=2,3,5,6,7$ let
```math
\beta_d=(\sqrt d-1)/2,\qquad p_d=\lceil\sqrt d(k+\beta_d)\rceil,\qquad
\xi_d=p_d-\sqrt d(k+\beta_d),\quad x_d=\beta_d+\xi_d/\sqrt d .
```
Set $`\eta=a(\Theta_j-\beta_2)\in(0,1]`$. For successive large integers $r$ choose $`k>r^4`$ increasing with
```math
1/(2r)\lt \eta-\xi_2\lt 1/r,\qquad .97\lt \xi_d\lt .99\quad(d\ne2).
```
This is possible by Kronecker density since $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$ are rationally independent. Then $`x_2<\Theta_j<x_d`$ for $d\ne2$ and $k(1-\xi_d)\to\infty$ for all $d$.

Put $v=\lambda/k$ and $m=p_2-1$. Choose the largest nonnegative integer $D\equiv m\pmod2$ with $D^2\le m^2-2k(k-1)-4j$, and put $b=D+1$, $N=(m-D)/2$. There are $N$ copies of $z(v)$ and $b$ reciprocals in the proposed list. Its score is $(m^2-D^2)/4\ge C(k)+j$, and
```math
b/\sqrt k\to\sqrt{2a\eta},\qquad
T_v=Nz(v)+b/z(v)=k+x_2+\lambda/4+O(k^{-1/2}).
```
At $u=1$ this price is strictly below the stable cap and below every applicable exceptional $d=4$ price for the target. Indeed for $j=1,2$ the stable and $d=4$ target prices both equal $k+\Theta_j+\lambda/4+O(1/k)$, while $`\Theta_j-x_2>1/(2ar)`$. For $j\ge3$ neither branch reaches the target and $`\Theta_j+\lambda/4<1`$.

We claim $`M_j(v)=T_v`$. Suppose a cheaper budget $T$ sufficed. By the diagonal estimate $`k<T<T_v<k+1`$, so Part II applies in this same row. For every $d$, the neutral price of numerator $p_d$ is strictly above this budget. For $d=2$ it exceeds $T_v$ by $\delta b/(2z(v))$. For $d\ne2$ it is
```math
p_d z_d(v)/d=k+x_d+(1-1/d)\lambda/2+O(1/k),
```
above $T_v$ by a fixed positive margin. Thus all ordinary numerators are at most $p_d-1$. Their scores are bounded by
```math
H_d(p_d-1)+3=C(k)-k(1-\xi_d)/\sqrt d+O(1)\lt C(k).
```

The extra numerators $P$ of Part II satisfy $P\le p_d$. If the number of tail labels is $L$, formula (2) there bounds their score by
```math
(P^2-dP)/(2d)+O_d(L)-\Omega_d(L^2).
```
Indeed after removing the floors, the remaining correction is $`\sum_i b_i(d-b_i)/(2d)`$. Equal labels lose at least $1/d$ per pair under flooring since $d$ is squarefree and $`1\le b_i<d`$. There are at least $L^2/(2(d-1))-L/2$ such pairs. The correction is therefore bounded above by a constant, excluding $`P<p_d`$. At $P=p_d$ the target forces $L=O(\sqrt k)$, allowing only $O(k^{-1/2})$ savings from the neutral price. This excludes $d\ne2$. At $d=2$ the maximal feasible reciprocal count at the target is precisely $b$, which minimizes price at this numerator. This contradiction proves the claim.

At the starting shift $v$ the displayed list bounds the upper right derivative (the limsup of the right difference quotient) of $M_j$ by
```math
\frac{T_v-2b/z(v)}{2(1-v)(2-v)}
=\frac{k-2\sqrt{A_j}\sqrt k+o(\sqrt k)}4 ,
```
since $a\sqrt{2a\eta}=2\sqrt{A_j}$. The cap is strictly above $T_v$ and stays so for sufficiently small right increments. This proves sharpness of both estimates.
