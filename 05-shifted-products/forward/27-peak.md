# XXVII A. The peak in the number of maximizing graphs

Count score graphs up to permutation, with isolated vertices removed.
Minimize mass separately for each graph. Write $G(c)$ for the maximum
number at a single budget, over all $k,u$. Use the normalization of
[Part I](01-stable.md) and the component convention of
[Part XXVI](26-graphs.md), and set
```math
\begin{gathered}
d=\delta=c/(1-c),\quad a=2+d,\quad b=3+2d,\quad p=5+4d,\quad
 z=\sqrt{4+3d},\quad A=z/2-1,\\
t_1=13/\sqrt5-5,\qquad t_2=4\sqrt5-8,\qquad
q=t_1-1/2,\quad \nu=t_1-7/10,\quad \lambda_0=8q/3,\\
L=(13+10d)/\sqrt p-5,\qquad V=p/a+ab/p-3 .
\end{gathered}
```
For small positive $c$, $L$ is the first stable jump, so the
zero-gain condition requires $`u<L`$. We separate the graph counts
coming from limits supported on $`\{1,2\}`$, called the basic count
below, and the occasional ties from the squarefree roots.

**Theorem.** As $c\downarrow0$ we have
```math
G(c)=\frac{\lambda_0+\nu}{c}+O(1),\qquad
\lambda_0+\nu=0.9505147188\ldots .
```
Every maximizing budget has score $C(k)$, with
$k=\lambda_0/c+O(1)$, $u=t_1+O(c)$. Sections 3–5 give a
26-row search including the strict endpoints. The generic correction
has support $`[\mathcal C-16/3,\mathcal C]`$. Its left endpoint is
the global lower limit. [Part F](27-pell.md) proves that the global
upper limit exceeds the right endpoint by at least $0.90606$, and
[Part G](27-cluster.md) studies the full cluster set. No effective
cutoff for the entire peak theorem is claimed.

## 1. Individual prices, including the endpoints

For $`Z_m,O_m,D_m`$ put $(i,t)=(0,0),(1,0),(2,1)$ respectively.
Use $m\ge1$ ordinary twos, $n=k-2m-i-t\ge0$ ordinary ones, a
center of label $i$ and $t$ special ones. Scores are the label
products with one added between the center and each two or special
one. For $D=a_{2i+1}$ and $B=a_{i+1}$ the exact excess price is
```math
P_i(k,m)=\min_{z\le y\le a}
\left[\left(m+\frac{tB}{D}\right)y+\frac{na+D}{y}\right]-k .
\tag{1}
```
Thus the minimizer is the clipped square root of
$(na+D)/(m+tB/D)$. The coordinates of the ordinary twos, ordinary
ones, center and special ones are $y,a/y,D/y,By/D$.

[Part XXVI B](26-mixed.md) proves this minimum including the
cases $m=1$ and $n\le1$. Its argument also covers the two
gain-one rows used in Section 2.

Uniformly for $dk=O(1)$,
```math
P_i(k,m)=\tau_i+d k\,g(m/k)+O(d),\qquad
(\tau_0,\tau_1,\tau_2)=(1/2,1/2,7/10),\qquad
g(r)=\min(r,1/8+r/2).                                      \tag{2}
```
This follows by expanding (1) at $y=2+\xi d$,
$3/4+O(d)\le\xi\le1$. At the peak
$`k=\lambda_0/c+O(1),\ u=t_1+O(c)`$, any affordable $D_m$ has
$`m/k\le\nu/\lambda_0+o(1)<1/4`$. Its exact price is $V+md$.
The all-ones graph costs zero excess and the triangle costs
$3\sqrt p-6$, both affordable here. The latter price follows
from AM–GM on the triangle and the unit clique.

The other possible basic graphs at this scale are the fourth-root
graphs with at least three odd labels. The pure-limit comparison
at 2 gives total doubled error $o(1)$, odd numerator $2k+1$ and
a bounded tail in this case. Tail scores are bounded by
$`\lfloor b_i b_j/4\rfloor`$. Let $o$ be the number of odd labels,
$a',b'$ the numbers of residues 1 and 3, and $r$ the number of
residues 2. Eight times the gain is at most
```math
(o-1)(3-o)-4a'b'-4r(o-1).                              \tag{3}
```
Indeed the exact bound before reducing labels is
$`\sum_i b_i(4-b_i)-3-2\sum_{i<j}(b_i b_j\bmod4)`$.
Reducing modulo four increases it strictly for any label above
four. Hence equality requires $o=3$, no twos, and three equal odd
labels $h$, with $h=1$ for odd $k$ and $h=3$ for even $k$.
Zeros are isolated and fours belong to the main block by
minimality. The three coordinates $a_h/z$ attain their lower bounds
and all demands. The price is
```math
\frac{2k+1-3h}{4}z+3a_h/z-k .
```
These lists minimize globally since the main clique has
$\asymp k$ vertices and the tail is bounded, as in the pure-limit
proof. All graph types here are distinct. In particular for $m\ge2$
the endpoints of the score-four edges identify the ordinary twos.
The exceptional edges of scores zero, three and five distinguish the
stars and the triangle, and the three odd vertices have identical
demands to the entire fourth-root clique. With $m=1$ there is no
score-four edge, and the three stars are distinguished by their
maximum edge scores $2,3,5$.

## 2. Localization of the maximum

We use the individual-graph classification for limits at 1, mixed
limits, the pure limit at 2 and the squarefree limits. At gain zero
the three stars account for all but $O(1)$ graphs, uniformly along
sequences with $ck$ bounded. Indeed the stable lists are Part I A,
the one-odd fourth-root lists are star endpoints, and the other
fourth-root and squarefree lists have bounded multiplicity. These
sequential bounds give uniform bounds by taking subsequences.
For $s\ge0$ and $Q\ge0$ set
```math
F_Q(s)=\min\{s/2,\ \max(Q,2Q-s/4)\}.
```
By (2) the count at gain zero is at most
```math
d^{-1}\left[2F_{(u-1/2)^+}(dk)+F_{(u-7/10)^+}(dk)\right]+O(1).
                                                              \tag{4}
```
For $`u<L`$ the expression in brackets is bounded by
$`2F_q(dk)+F_\nu(dk)+O(d)`$. This last profile has a unique maximum
$\lambda_0+\nu$ at $dk=\lambda_0$, with strict linear decrease
on either side locally. Indeed the first term increases with slope
one up to $\lambda_0$, then decreases with slope $-1/2$ to $4q$
and is constant thereafter. The second term has minimum slope
$-1/4$ and is constant for $`dk\ge4\nu<\lambda_0`$.

For gain one the only families that can contribute unbounded
multiplicity have $(i,t)=(1,1),(2,2)$ in the mixed formula, with
cost constants $5/6,9/10$. This follows also at the ends from
Part I B and the one-odd fourth-root list. The three other stable
families have limiting initial costs above $t_2$. Thus the coefficient
of $1/d$ is at most
$`4(t_2-5/6+t_2-9/10)/3`$ by $`\max_s F_Q(s)=4Q/3`$.
For gains at least two the count is bounded. If $ck\to\infty$,
the stable lists alone apply, and even at gain zero the coefficient
is at most $2q+\nu$. Bounded $k$ permits only boundedly many
graphs by the bound on the number of nonisolated vertices.

Section 4 below supplies $(\lambda_0+\nu)/c-O(1)$ graphs. Hence
every maximizing budget has gain zero,
$k=\lambda_0/c+O(1)$ and $u=t_1+O(c)$. For the last assertion
first obtain $u\to t_1$ from (4), then use that the $D_m$ term in
(4) is locally $u-7/10$ before division by $d$.

## 3. The integer count and the unrestricted basic peak

Throughout the peak window the only potentially unaffordable
$`Z_m,O_m`$ have $n=O(1)$ by (2). They have $y=z$ in (1), giving
the exact price
```math
\mathcal P_\ell=kA+\frac{1-d\ell/2}{z},\qquad \ell=n-i .
                                                              \tag{5}
```
The extra three-odd graph has price $\mathcal P_0$ at even $k$
and $\mathcal P_3$ at odd $k$. Thus at the costly end the index
multiset consists of

* two copies of each $0,2,4,\ldots$ and one additional 0 at even $k$,
* one $-1$, two copies of each $1,3,5,\ldots$ and one additional 3
  at odd $k$.

There are $k-1$ stars $`Z_m,O_m`$ before removing unaffordable ones.
For any $u=t_1+O(c)$ with maximizing gain zero set
```math
\alpha=\frac{d}{2zA}=\frac{z+2}{3z}\lt 2/3,\quad
X_u=\frac{u-1/z}{A},\quad Y_u=\frac{u-V}{d},\quad
w=(k-X_u)/\alpha .
```
The **exact basic count** is
```math
k+2+\lfloor Y_u\rfloor-N_k(w),                              \tag{6}
```
where $N_k(w)$ counts multiset entries $`\ell<w`$. Explicitly,
```math
\begin{aligned}
 N_{\rm even}(w)&=2\max(0,\lceil w/2\rceil)+\mathbf1_{w\gt 0},\\
 N_{\rm odd}(w)&=\mathbf1_{w\gt -1}
      +2\max(0,\lceil(w-1)/2\rceil)+\mathbf1_{w\gt 3}.
\end{aligned}
```
For a strict upper budget $`u<U`$ use $`X_U,Y_U`$ and replace
$\lfloor Y_u\rfloor$ by $\lceil Y_U\rceil-1$, $N_k(w)$ by
$N_k^+(w)$ counting $\ell\le w$. These are the left limits of
the graph counts in the budget variable.

In particular, to apply the strict cap $L$ put
```math
X=X_L,\qquad Y=Y_L,\qquad
E=2(\lceil X/2\rceil-1),\quad \theta=X-E\in(0,2],
\quad \psi=Y-\lceil Y\rceil+1\in(0,1].
```
The candidate basic count at $k=E+l$ is
```math
E+2+\lceil Y\rceil-1+f_l,\qquad
f_l=l-N_{E+l}^+((l-\theta)/\alpha).                         \tag{7}
```
Here the cap $L$ ignores possible earlier squarefree wins. The
maximum of $f_l$ is $`\mathbf1_{\theta>1+\alpha}`$, with all
maximizing offsets as follows.

| Range of $\theta$ | Offsets $l$ |
|---|---|
| $`(0,1-\alpha]`$ | $0$ |
| $`(1-\alpha,3-3\alpha]`$ | $0,1$ |
| $`(3-3\alpha,1+\alpha]`$ | $0,1,3$ |
| $`(1+\alpha,2]`$ | $1$ |

Indeed negative offsets give at most $-1$, $f_0=0$, and
$`f_2,f_4,f_5\le-1`$ by the multiset. On advancing two rows the
cut in the multiset increases by more than two. Once past the
first pair of equal indices this adds at least two losses.
The table follows by checking $l=1,3$.

Write
```math
\begin{aligned}
 X&=\lambda_0/c+x_0+O(c),
 &x_0&=64/(5\sqrt5)+1/2-13\lambda_0/16,\\
 Y&=\nu/c+y_0+O(c),
 &y_0&=24/(5\sqrt5)-119/100-\nu,\\
 \mathcal C&=2+x_0+y_0=8.3873329327\ldots .
\end{aligned}
```
These expansions use $L'(0)=24/(5\sqrt5)$, $V'(0)=119/100$
with derivatives in $d$. Thus (7) equals
```math
(\lambda_0+\nu)/c+\mathcal C-\theta-\psi+f_l+O(c).          \tag{8}
```
In all floor and endpoint tests use the exact phases $X,Y$.

## 4. The two competing roots and a uniform lower bound

For $s=2,3,5,6,7$ use
```math
\beta_s=(\sqrt s-1)/2,\quad
\Delta_s=\lambda_0(s-1)/(2s),\quad
h_s=\sqrt s(t_1-\Delta_s-\beta_s),\quad
x_s=\{\sqrt s(E+t_1-\Delta_s)\}.
```
Only $h_2=0.5621293368\ldots$ and $h_3=0.2924371696\ldots$
are positive. In any bounded set of offsets the true phases at
$u=t_1+O(c)$ are $x_s+l\sqrt s+O(c)$ modulo one.
Call $l$ safe when
```math
\{x_s+l\sqrt s\}\in(h_s,1)\quad(s=2,3).
                                                              \tag{9}
```
At fixed positive clearance from the boundaries, safe offsets
attain (7) by choosing $u$ sufficiently close to $L$ from below.
The ordinary offers lose a positive multiple of $k$ and the extra
numerators would require $\gg k$ small entries, hence quadratic
pair losses. For $s\ge5$ even an extra numerator capable of tying
would require $`u\ge\beta_s+\Delta_s-o(1)`$ by the pure-limit bound.
Conversely, a phase strictly inside a dangerous arc $(0,h_s)$
with fixed clearance forces a positive linear gain. The fourth-root
gain-one price tends to $`2/3+3\lambda_0/8>t_1`$.

Every seven consecutive offsets contain a safe one with uniform
clearance. [Part B](27-returns.md) gives the sharp gap and the return frequencies. Indeed the circular order of $i\sqrt2$, $0\le i\le6$,
is $0,5,3,1,6,4,2$ with largest gap $`3-2\sqrt2<0.172`$.
The first safe arc, shortened by $0.02$ at each end, contains two
neighbors in that order. Their index difference is 2 or 5.
In the second coordinate their circular separation is at least
$`9-5\sqrt3>h_3+0.04`$. Thus one of them passes both tests, with
the stated clearance.

The offsets $-3,\ldots,3$ all have $f_l\ge-3$. If
$`\theta>4-4\alpha`$, the offsets $-2,\ldots,4$ all have $f_l\ge-2$.
These statements follow directly from (5). Consequently (8)
gives the lower bound promised in Section 2 and in fact
```math
\liminf_{c\downarrow0}
\left[G(c)-(\lambda_0+\nu)/c\right]\ge\mathcal C-16/3.        \tag{10}
```
For the first range use $\theta\le4-4\alpha=4/3+o(1)$ and
$\psi\le1$. In the other range $\theta+\psi\le3$ suffices.

With only basic graphs counted, the actual maximum needs at most
the eleven offsets $-3,\ldots,7$. For $`l<-3`$ this is immediate.
For $l\ge8$ we have
$N_{E+l}^+((l-\theta)/\alpha)\ge1+(l-\theta)/\alpha$.
Thus $`f_l<-3`$ if $\theta\le4-4\alpha$ and $`f_l<-2`$ otherwise.
On each candidate row one can apply (6) at the strict cap
```math
U_k=\min\{u\in[0,L]:\ \widehat F_c(k+u)\gt C(k)\}
```
using the exact envelope of Part II. If a cap is too low for
the local formula, the row is uncompetitive by Section 2.

## 5. A uniform bound on the sparse ties

Use the separate counts for [ordinary root two](27-two.md),
[ordinary root three](27-three.md) and [extra numerators](27-sparse.md).
In a single column their maxima are three and five for ordinary
roots 2 and 3, and one and two for the corresponding extra columns.
In fact **in the entire bounded peak window, only one row and one
root can give such ties** for all sufficiently small $c$. The
window can have any fixed constants in $k=E+O(1)$ and
$u=t_1+O(c)$.

This is [Part E, §3](27-sparse.md). Its two expansions, in the
notation of §4, are
```math
P_s=\sqrt s(k+\beta_s)+O(k^{-1})                             \tag{11}
```
for ordinary ties and
```math
P_s=\sqrt s(k+t_1-\Delta_s)+\gamma_s/\sqrt k+O(k^{-1}),
\quad \gamma_s=\frac{\lambda_0(s-1)}{s}
                \sqrt{2s(t_1-\Delta_s-\beta_s)}              \tag{12}
```
for extra ties. The separation combines the algebraic main terms
with the subspace theorem. In particular it holds even when the
budget changes within the window.

The complete count on any such row is at most the basic
count plus five. At the actual strict cap $U_k$ one can add the
ties present immediately below that cap, since every graph persists
as the budget increases while the maximum score stays constant.
This gives the global closed bounds
```math
\mathcal C-16/3\ \le\ \liminf_{c\downarrow0}
     [G(c)-(\lambda_0+\nu)/c]
\ \le\ \limsup_{c\downarrow0}
     [G(c)-(\lambda_0+\nu)/c]\ \le\ \mathcal C+5.             \tag{13}
```
For the upper bound use $`\max_l f_l\le\theta`$ in (8). A complete
search needs only $-8\le l\le17$. For $`l<-8`$ even the five
additional graphs cannot match $f_l\ge-3$ on a safe row.
For $l\ge18$ and $\theta\le4-4\alpha$, the estimate in Section 4
gives $`f_l<1-l/2\le-8`$. For $l\ge18$ and $`\theta>4-4\alpha`$
it gives $`f_l<2-l/2\le-7`$, while a safe row gives at least $-2$.

## 6. Generic correction and the exact lower limit

Let $`\Theta,\Psi,X_2,X_3`$ be independent and uniform respectively
on $(0,2),(0,1),(0,1),(0,1)$. Define
```math
\mathcal F=\max_{\substack{-3\le l\le7\\
               \{X_s+l\sqrt s\}\gt h_s,\ s=2,3}}
      \left[l-N_l^+\big(3(l-\Theta)/2\big)\right],
                                                              \tag{14}
```
where $N_l^+$ uses the parity of $l$. If $c$ is sampled uniformly
from $`[\varepsilon,2\varepsilon]`$ as $\varepsilon\downarrow0$,
then
```math
G(c)-(\lambda_0+\nu)/c
\quad\Longrightarrow\quad
\mathcal C-\Theta-\Psi+\mathcal F .                          \tag{15}
```
The same conclusion holds for uniform $c\in(0,\varepsilon)$ by
dyadic subdivision. This describes the generic correction, leaving
room for exceptional values in (13).

Indeed $`(\theta,\psi,x_2,x_3)`$ becomes uniformly distributed on
the indicated box. In the variable $1/c$, replace $X,Y$ by their
affine expansions, with a vanishing error off the cut points.
On an interval where $E$ is a given even integer and $\theta$
runs through $(0,2)$, the other three phases are translates of
```math
\left(\frac{\nu}{\lambda_0}E,\ \sqrt2 E,\ \sqrt3 E\right)
\pmod1
```
by a vector depending continuously on $\theta$. These translates
are equidistributed for fixed $\theta$ by Kronecker's theorem,
since $\nu/\lambda_0\in\mathbb Q(\sqrt5)\setminus\mathbb Q$.
The inverse-square density in $1/c$ is asymptotically constant on
each such interval relative to its value there. Partial summation
preserves equidistribution over the expanding range. This proves
the joint assertion by integration over $\theta$.

Off the finitely many boundary planes from (7), (9) on the larger
search range in Section 5, safe rows attain (7) and unsafe rows
cannot win. No squarefree tie occurs there by (11)–(12).
The estimates are uniform away from those planes, whose shrinking
neighborhoods have vanishing limiting probability. We may therefore
use $\alpha=2/3$ in (7) and restrict to the eleven offsets of
Section 4. This proves (15).

The support of (15) is the full interval
$`[\mathcal C-16/3,\mathcal C]`$. For the containment use Sections 3
and 4. For the reverse inclusion the following choices persist on
open neighborhoods. For $`0<\Theta<1/3`$ the four pairs
```math
(.8,.5),\qquad (.04,.05),\qquad (.16,.012),\qquad (.074,.744)
```
for $`(X_2,X_3)`$ give $\mathcal F=0,-1,-2,-3$ respectively by
(14). The last pair gives $\mathcal F=-3$ for the full range
$`0<\Theta<4/3`$. Indeed the only safe offsets in the eleven-row
range are $-3,4,7$. Allowing $`0<\Psi<1`$ gives the entire stated
support after closure.

Consequently the lower endpoint in (13) is **the exact global
lower limit**, and the global upper limit is at least $\mathcal C$.
The generic law alone gives no upper bound of $\mathcal C$ for
sequences deliberately hitting a squarefree tie.

## 7. Exact price tests and a finite example

[graph_peak.py](graph_peak.py) takes a rational $`0<c\le10^{-6}`$.
For every such input it **certifies a lower bound** on $G(c)$.
By the theorem this bound equals $G(c)$ for all sufficiently small
$c$. The input limit is only a convenient range for validating
the constructions. It is not an effective threshold for equality.

The program finds $E$ as the last even row satisfying
$`kz/2+1/z<k+L`$. In this range $`0<d<2\cdot10^{-6}`$,
$A=3d/(2(z+2))$ and $`.81377<L<.81379`$, so
$`800000<E<2/c`$. In each of the 26 rows from $E-8$ through
$E+17$, take the first price $`T_*=k+U_k`$ strictly improving
$C(k)$, using [the forward formula](19-main.md) via
[jumps.py](jumps.py). Count only lists of mass **strictly less**
than $`T_*`$. All lists in the count therefore maximize at a
common budget, since the count is finite and every list scores
$C(k)$. The test is exact even if two prices coincide.

For each star in (1), on the entire clipping interval the slope
in $m$ at fixed $y$ is $`y-2a/y\ge d/y>0`$. Thus binary search
counts the whole prefix. For the finite lower bound one only
needs the displayed coordinates to realize their demands.
Indeed $`z\le y\le a<2.000002`$, $`1\le a/y<1.000001`$.
The two-to-two products lie in $`[a_4,a_5)`$, and two-to-one,
two-to-center and center-to-special products are exactly
$a,D,B$ respectively when present. Center-to-one products
differ from $i+1/2$ by less than $0.00002$, and the special
one for $i=2$ differs from $6/5$ by less than $0.00002$.
These bounds give the other scores directly. The unit list,
triangle and three-odd list use Section 1.

For a nonsquare column $s=2,3$, take the last integer $p$
with $`p z_s/s<T_*`$. At $H_s(p)=C(k)$ test the lists of
[Part C](27-two.md) and [Part D](27-three.md). For $P=p+1$
use the square and congruence in [Part E](27-sparse.md), (2),
and test the actual masses of the resulting lists. The code
retains $n\ge14$ and at least $\lfloor k/3\rfloor$ main
copies for this extra column. These restrictions hold eventually
for every extra tie in the peak window by (12) and Part E.
The score checks use rational squared coordinates. In both
columns the large main clique is identifiable by its common
edge score and size. Its tail labels recover the word, including
the numerator. No basic graph has a clique of that size with
constant score 2 or 3. Distinctness among the basic graphs was
checked in Section 1. This proves the finite lower bound without
invoking an asymptotic exclusion at a particular input.

For $c=10^{-6}$ both $k=836742$ and $k=836745$ give, already at
$u=0.81377888$,
```math
\underbrace{418371+418370+113777}_{Z,O,D}
+\underbrace{1+1+1}_{\text{units, triangle, three odd}}
=950521 .
```
Here $U_k=L$ for both rows. At $u=0.81377889$ the maximum
is $C(k)+1$, so **all 950521 graphs leave at once**. The
verification command checks both budgets and the counts by exact
comparisons. It also compares bisection with exhaustive star
counts in nine smaller rows and runs the window at
$c=10^{-12},10^{-24}$.
