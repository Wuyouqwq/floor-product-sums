# XII A. A universal cube-root law for the peak

Put $\beta=(\sqrt2-1)/2$. Fix $`\beta<u<1`$, or more generally take deterministic $`\beta<u=u_h<1`$ with $\epsilon=u-\beta$ and $\epsilon/\sqrt h\to\infty$. Draw $c$ uniformly from $`[h,2h]`$. Write
```math
r=\sqrt{a_2(c)},\qquad
\sigma=\frac{1+(2-c)(u-1/r)}{2},\qquad
H=\frac{\sigma^2}{c}+\frac{2-c}{4}(u-1/r)^2.
```
Let $M_2$ denote the maximum of $n(n+\ell-1)-C(k)$ over nonnegative integers $k,n,\ell$ with $nr+\ell/r\le k+u$. These are the gains of the two-value lists with entries $r,1/r$.

**Theorem.** For a random unimodular lattice $\Lambda$ in the plane, chosen according to invariant probability, and a uniform translate $\mathcal L$ of it modulo $\Lambda$, put
```math
Z=\min_{(x,y)\in\mathcal L,\ y\ge0}\left\{\frac{x^2}{4}+\sqrt2\,y\right\}.
```
Then, as $h\downarrow0$,
```math
\boxed{\qquad\frac{H-M_2}{(\epsilon^2/c)^{1/3}}\ \Longrightarrow\ Z.\qquad}
```
By the [peak theorem](12-peak.md), $M=M_2$ for all $`c\in[h,2h]`$ once $h$ is sufficiently small. Thus all results here apply directly to the unrestricted problem. In fact if $k$ is any maximizing row, the joint limit is
```math
\boxed{\quad
\left(\frac{k-\kappa}{(\epsilon/c^2)^{1/3}},\,
      \frac{H-M}{(\epsilon^2/c)^{1/3}}\right)
\ \Longrightarrow\ (X_*, Z),\qquad \kappa=2\sigma/c .
\quad}
```
Here $`X_*`$ is the horizontal coordinate of the almost surely unique minimizing point. Its distribution is symmetric by reflection. The limiting variable is independent of the limiting value of $c/h$. Its tails satisfy
```math
\begin{aligned}
\Pr(Z\le z)&=\frac{4\sqrt2}{3}z^{3/2}+O(z^3) &&(z\downarrow0),\\
\Pr(Z\gt  z)&\sim \frac{17\sqrt2}{24\pi^2}z^{-3/2} &&(z\to\infty).
\end{aligned} \tag{1}
```
These are tails **after** the limit $h\downarrow0$. In particular the cube-root order is tight in probability in both directions.

The proof below derives the lattice equidistribution it uses. The background facts needed are ordinary weak convergence of probability measures on locally compact metric spaces, weak subsequential compactness of bounded sequences in a separable Hilbert space, and equidistribution of a line of irrational slope on a torus. The last follows by integrating each nonconstant Fourier character.

## 1. From the score to a moving lattice

Write $`s=c/h\in[1,2]`$, $a=r^2$, $\nu=2/r$, and
```math
L=(\epsilon^2/h)^{1/3},\qquad W=(\epsilon/h^2)^{1/3}.
```
Then $hW^2=L\to\infty$, $WL=\epsilon/h$, and $Wh\sqrt L=\epsilon^{2/3}h^{1/6}=o(1)$. Put
```math
\kappa=2\sigma/c,\quad n_*=\frac{r(k+u)-1}{2(a-1)},\quad
\tau=r(k+u)-an-\ell .
```
For $B=n(n+\ell-1)-C(k)$, completing two squares gives
```math
H-B=\frac c4(k-\kappa)^2+(a-1)(n-n_*)^2+n\tau. \tag{2}
```
The budget is exactly $\tau\ge0$. With $p=2n+\ell$,
```math
\tau=\frac a2\left(\nu(k+u)-p+\frac{c}{2-c}\ell\right).
```
Consider the affine unimodular lattice
```math
\mathcal L_h=\left\{\left(\frac{k-\kappa}{W},\ W(\nu(k+u)-p)\right):k,p\in\mathbb Z\right\}. \tag{3}
```
For any fixed bound on $(H-B)/L$, (2) gives $k=\kappa+O(W)$ and $`n=n_*+O(\sqrt L)`$. Uniformly in $s$,
```math
\kappa=\frac{2\epsilon}{hs}+O(1),\quad
\frac{n}{WL}=\frac{\sqrt2}{s}+o(1),\quad
\tau=O(1/W),\quad \ell=O(1+\sqrt L).
```
For the last assertion use $`r(k+u)-an_*=O(1+ck)=O(1)`$. Thus the corresponding $(x,y)$ of (3) remains bounded, $y\ge-o(1)$, and
```math
\frac{H-B}{L}\ge \frac{s x^2}{4}+\frac{\sqrt2}{s}y-o(1). \tag{4}
```
Conversely for any bounded $(x,y)$ in (3) with $y\ge0$, take $\ell=p\bmod 2$ and $n=(p-\ell)/2$. For small $h$ these are feasible with $`k,n>0`$. Now $`n-n_*=O(1)`$ and (4) is an equality up to $o(1)$.

We will prove that $(s,\mathcal L_h)$ tends in law to the independent pair $(s,\mathcal L)$. Given this assertion, (4) and its converse give the limit of $(H-M_2)/L$ as the minimum of $`s x^2/4+\sqrt2\,y/s`$ over $\mathcal L$ with $y\ge0$. Indeed for every fixed level the relevant test regions are compact with area-zero boundaries, and a uniform translate almost surely misses those boundaries. One may sandwich the event by the regions with the level and lower cutoff on $y$ enlarged and reduced by any fixed positive amount, then let that amount decrease to zero. Finally $(\epsilon^2/c)^{1/3}=L s^{-1/3}$. The determinant-one substitution $(x,y)\mapsto(s^{2/3}x,s^{-2/3}y)$ absorbs the factor $s^{1/3}$ in the limit and preserves the random affine lattice law. This also gives independence.

To include the winning row, conditional on the underlying lattice, a tie between two distinct points after translation has probability zero. If the horizontal coordinates agree their costs differ, and otherwise the cost difference is a nonconstant affine function of the horizontal translation. Use a countable union over pairs. Almost surely there is also no point on the horizontal axis. Near any such affine lattice with a unique minimum, finitely many points in a compact region decide the minimum, with a positive gap to the rest. Under convergence of affine lattices those points continue individually by choosing nearby bases and translations. The lower and upper comparisons in (4) therefore force every winning location to converge to the same horizontal coordinate. This is the almost-everywhere continuity criterion for joint convergence in distribution, or one may apply the preceding sandwich on a compact set of arbitrarily high probability where the gaps are bounded below. Finally $s^{2/3}(k-\kappa)/W=(k-\kappa)/(\epsilon/c^2)^{1/3}$, as asserted.

## 2. Equidistribution of the lattice before translation

Use column vectors and write $X=G/\Gamma$ for $G=\mathrm{SL}_2(\mathbb R)$, $\Gamma=\mathrm{SL}_2(\mathbb Z)$. Put
```math
D_R=\begin{pmatrix}1/R&0\\0&R\end{pmatrix},\quad
N_v=\begin{pmatrix}1&0\\v&1\end{pmatrix},\quad
\bar N_v=N_v^{\mathsf T}.
```

**Invariant probability and compactness.** An oriented reduced basis can be written
```math
v=d e_\theta,\qquad w=bv+d^{-1} e_\theta^\perp,\qquad
0\le\theta\lt \pi,\quad |b|\le1/2,\quad d^4(1-b^2)\le1,
```
where $e_\theta=(\cos\theta,\sin\theta)$ and $e_\theta^\perp$ is its counterclockwise quarter turn. Choose a shortest nonzero vector up to sign, extend it to a positive basis using primitivity and reduce the second vector modulo the first. Conversely these inequalities make $v$ shortest. For combinations with second coefficient $\pm1$ this follows from $`|w|\ge d`$, and with absolute second coefficient at least 2 from $`2/d>d`$. The basis is unique away from the equality boundaries.

On the full group the measure given by planar Lebesgue measure on $v$ times $db$ is left invariant, since a determinant-one map preserves area and only shifts the second-vector parameter for a given $v$. It is also right invariant. For example, right translation acts on the left-invariant volume by a positive multiplicative factor, which is 1 on each unipotent subgroup by conjugating an element to its square. These subgroups generate $G$. The reduced domain therefore gives invariant probability $\mu$ on $X$ with density
```math
\frac6{\pi^2}d\,dd\,d\theta\,db, \tag{5}
```
by integration. A uniform positive lower bound on $d$ confines the lattice to a compact set by the same basis description.

**Mixing.** Write $\pi(g)f(x)=f(g^{-1}x)$ on $L^2(X,\mu)$. This representation is strongly continuous by approximation with continuous compactly supported functions. Any weak subsequential limit of $\pi(D_R)f$, $R\to\infty$, is fixed by every $N_v$, since $`D_R^{-1}N_v D_R=N_{v/R^2}`$. Such a vector $w$ is fixed by all $G$. Indeed for $`a>0`$ the product
```math
N_{(1/a-1)/t}\,\bar N_t\,N_{(a-1)/t}
\longrightarrow\operatorname{diag}(a,1/a)\qquad(t\to0).
```
Its matrix coefficient against $w,w$ tends to $`\|w\|^2`$ because the outer factors fix $w$. Thus the diagonal group fixes $w$, and conjugating $\bar N_v$ to the identity by diagonal matrices gives invariance under $\bar N_v$ as well. A $G$-fixed function is constant almost everywhere, as is seen by smoothing it against a compactly supported smooth density on $G$ and using transitivity. Every weak subsequential limit is therefore the constant $`\int f\,d\mu`$. This proves mixing.

**Expanding intervals.** For $F\in C_c(X)$ and $\rho\in L^1(\mathbb R)$,
```math
\int \rho(v)F(D_R N_v x)\,dv
\ \longrightarrow\ \int\rho\,\int F\,d\mu \tag{6}
```
uniformly for $x$ in a fixed compact subset of $X$. Approximate $\rho$ by smooth compactly supported functions. Thicken $N_v$ on the left to $`D_{e^a}\bar N_b N_v`$ by averaging over $a,b$ with a smooth probability density supported within $\eta$ of zero. The error tends to zero with $\eta$, uniformly in $x$ and $R\ge1$, because the resulting left factor after expansion is $`D_{e^a}\bar N_{b/R^2}`$. A compactly supported continuous function varies uniformly little under such group elements. The thickened integral has the form
```math
\int_G \psi(g) F(D_R g x)\,dg
```
with $\psi$ smooth of compact support, since $(a,b,v)$ are smooth coordinates on the open cell with positive bottom-right entry. For fixed $x$, projecting this density to $X$ gives a bounded compactly supported density, by local charts and discreteness of the stabilizer. Mixing proves the limit, by pairing the projected density with $F$ after expanding the density by $\pi(D_R)$. Along $x_i\to x$ write $`x_i=g_i x`$ with $g_i\to I$. The change from $\psi$ to its right translate by $g_i^{-1}$ tends to zero in $L^1$, independently of $R$. Compactness now gives the uniformity in (6).

The underlying lattice of (3) is $`D_W N_\nu\mathbb Z^2`$. With $q=\sqrt2$ write it as
```math
D_{W\sqrt h}\ N_{(\nu-q)/h}\ x_h,\qquad
x_h=D_{1/\sqrt h}N_q\mathbb Z^2 .
```
The $x_h$ remain in a compact set. For $k\ne0$ and $p$ nearest to $qk$, the product of the absolute coordinates satisfies $`|k(qk-p)|=|k(2k^2-p^2)/(qk+p)|\ge1/(2q+1/2)`$, and other $p$ only increase it. The nonzero vertical vectors with $k=0$ have length at least $1/\sqrt h$. Finally $W\sqrt h=\sqrt L\to\infty$ and
```math
\frac{\nu(hs)-q}{h}\longrightarrow-\frac q4 s
```
in $`C^1[1,2]`$. Changing variables to this parameter sends any continuous weight in $s$ to densities converging in $L^1$. Thus (6) gives joint convergence of $s$ and the underlying lattice to the product of uniform measure and $\mu$.

## 3. Uniform translation from a smaller change of parameter

The affine lattice laws are tight as well. Above a compact set of lattices the translations can be represented in bounded fundamental parallelograms, by the reduced bases. Take any subsequential limit of the joint laws with $s$. For fixed real $t$ change $\nu$ to
```math
\nu'=\nu+\frac{t}{W^2 L}=\nu+\frac{th}{L^2}.
```
This changes the sampling law of $s$ by $o(1)$ in total variation, since the rescaled parameter $(\nu-q)/h$ has densities converging in $L^1$ and the translation in that parameter tends to zero. Also $s'-s=O_t(L^{-2})$ by the uniform derivative bound for the inverse change of variable. One may discard the vanishing endpoint portions leaving the original interval.

The underlying lattice is left multiplied by $N_{t/L}$. Its translation in (3) is $v=(-\kappa/W,W\nu u)$. Denoting the new quantities by primes gives
```math
v'-N_{t/L}v
=\left(\frac{\kappa-\kappa'}W,\ \frac{tu}{WL}+\frac{t\kappa}{WL}\right)
=\left(o(1),\frac{2t}s+o(1)\right)
```
uniformly. Indeed $`|d\kappa/d\nu|=O(\epsilon/h^2)`$ on this interval, giving $`|\kappa-\kappa'|/W=O(1/L)`$. As $N_{t/L}\to I$, the limit law is invariant under
```math
(s,\mathcal L)\mapsto (s,\mathcal L+(0,2t/s)).
```
This follows by testing on compactly supported continuous functions and using tightness. For $\mu$-almost every lattice no nonzero lattice vector is vertical, by (5). On each such translation torus the vertical line has irrational slope in basis coordinates. Averaging the invariance identity over $0\le t\le T$ and letting $T\to\infty$ gives uniform translation on that torus, by line equidistribution and dominated convergence. Since the underlying lattice and $s$ already have product law, the entire subsequential limit is uniquely determined. This proves the joint convergence required in Section 1.

## 4. Exact tail constants

Put
```math
K=\{(x,y):0\le y\le(1-x^2/4)/\sqrt2,\ |x|\le2\}.
```
The event $Z\le z$ means a hit of the corresponding region at level $z$. By the determinant-one map $\operatorname{diag}(z^{1/4},z^{-1/4})$ this has the probability of a hit of $tK$ with $t=z^{3/4}$. For any fixed underlying lattice the mean number of points under a uniform shift equals the area, by tiling with a fundamental parallelogram. This both proves the boundary assertion used in Section 1 and gives the small-level asymptotic. Indeed if $`d>t\,\operatorname{diam} K`$ there is at most one point, so the probability of a hit equals $`t^2|K|`$. The complementary lattices have measure $O(t^2)$ by (5), and their conditional hit probability is at most $`t^2|K|`$. Hence the answer is $`t^2|K|+O(t^4)`$, with $`|K|=4\sqrt2/3`$.

Now let $t\to\infty$. For an empty $tK$ one must have $d=O(1/t)$ since $K$ contains a disk of positive radius and the reduced basis bounds the covering radius by $`(|v|+|w|)/2=O(1/d)`$. Set $d=p/t$ and let $w(\theta)$ be the width of $K$ in the direction perpendicular to the shortest vector. After dividing coordinates by $t$, the translated lattice consists of rows parallel to that vector, separated by $1/p$, with spacing $p/t^2$ along each row. Their common normal offset is uniform modulo $1/p$. A row crossing the interior of $K$ contains a chord of positive length and must eventually hit, regardless of its shift along the row. Tangencies have zero probability. Thus for fixed $p,\theta,b$ the conditional probability of avoiding $tK$ tends to $`[1-pw(\theta)]_+`$. By (5) and dominated convergence on a bounded $p$-interval,
```math
\lim_{t\to\infty} t^2\Pr(\mathcal L\cap tK=\varnothing)
=\frac6{\pi^2}\int_0^\pi\int_0^\infty p[1-pw(\theta)]_+\,dp\,d\theta
=\frac1{\pi^2}\int_0^\pi\frac{d\theta}{w(\theta)^2}.
```
For clarity use the normal angle $\varphi$ in the first quadrant, with $a=\cos\varphi$, $b=\sin\varphi$, $q=\sqrt2$. Maximizing and minimizing $ax+by$ on $K$ gives width $4a$ if $b\le qa$ and $(b+qa)^2/(qb)$ otherwise. By symmetry and the change of variable $v=\tan\varphi$,
```math
\int_0^\pi w(\theta)^{-2}\,d\theta
=2\left(\int_0^q\frac{dv}{16}
       +\int_q^\infty\frac{q^2v^2}{(v+q)^4}\,dv\right)
=\frac{17q}{24}.
```
This proves (1). The [distribution formula](12-distribution.md) gives the exact left tail through $z=1/2$, the next two right-tail coefficients, and integrals for every intermediate level and finite positive moment.

## 5. Uniform tails before the limit and a moment transition

Set $`Z_h=(H-M_2)/(\epsilon^2/c)^{1/3}`$. There is an absolute $`\eta>0`$ such that for all sufficiently small $h$,
```math
Z_h\ll \sqrt L,\qquad
\Pr(Z_h\gt z)\asymp z^{-3/2}\qquad (1\le z\le\eta\sqrt L). \tag{7}
```
The upper tail bound holds for all $z\ge1$. Consequently, for fixed $`p>0`$,
```math
\begin{array}{ll}
\mathbb E Z_h^p\longrightarrow\mathbb E Z^p,&p\lt 3/2,\\
\mathbb E Z_h^p\asymp\log L,&p=3/2,\\
\mathbb E Z_h^p\asymp L^{p/2-3/4},&p\gt 3/2.
\end{array} \tag{8}
```
This passage uses the tail integral for moments and dominated convergence below $3/2$. In particular the mean has the typical scale even though higher moments are sensitive to rare resonances. See the [critical moment formula](12-critical.md) for the exact coefficient of the logarithm and the jump of its bounded remainder. The [rare-event formula](12-rare.md) gives the leading coefficient at every higher order, including the clipping of resonances at the ends of the sampling interval.

**Upper bound.** Work in the variable $\nu$, whose density is comparable to $1/h$ on an interval $I_h$ of length comparable to $h$ within $O(h)$ of $\sqrt2$. Use $N=\lfloor W\sqrt z\rfloor$ with $1\le z\le C\sqrt L$ for a fixed constant $C$. By the pigeonhole principle there is a reduced $a/b$ with $1\le b\le N$ and $`|\nu-a/b|\le1/(bN)`$. The inequality $`|\sqrt2-a/b|\gg1/b^2`$ forces $b\gg1/\sqrt h$ since $N\sqrt h\to\infty$. Among any $b$ consecutive $k$, the phases $\nu(k+u)$ modulo one are a shifted mesh of step $1/b$ with individual errors at most $1/N$. Thus among $N$ consecutive $k$ centered at $\kappa$ some phase has fractional part at most $3/b$. Taking the ordinary parity choice after (4) gives
```math
Z_h\ll z+W/b.
```
Indeed $N=o(WL)$, so $n\asymp WL$, $`n-n_*=O(1)`$ and $\tau\ll1/b+h$ in (2). At $z=1$ this gives the deterministic bound using $W\sqrt h=\sqrt L$. For a sufficiently large absolute $C_1$, the event $`Z_h>C_1 z`$ requires $b\ll W/z$. For dyadic $`B\le b<2B`$ the rational centers are within $O(h)$ of $\sqrt2$ and separated by at least $1/(4B^2)$, so there are $O(hB^2)$ of them. Their intervals have probability $O(B/N)$ in total. Summing dyadically gives $O(W/(zN))=O(z^{-3/2})$. Rescaling $z$ by a fixed factor and using the deterministic bound proves the upper estimate.

**Lower bound.** Conversely, for $1\le z\le\sqrt L$, (2) implies
```math
Z_h\le z\quad\Longrightarrow\quad
|k-\kappa|\le C_2 W\sqrt z,\qquad
\|\nu(k+u)\|_{\mathbb R/\mathbb Z}\le C_2 z/W
```
for some $k$. Indeed $n\asymp WL$, $\tau\ll z/W$ and $\ell\ll1+\sqrt{zL}$, giving $Wh\ell=o(z)$ uniformly. Put $B=\gamma W/z$ for a small fixed $`\gamma>0`$. In the middle half of $I_h$ there are $\gg hB^2$ reduced fractions $a/b$ with $B\le b\le2B$, provided $B\sqrt h$ exceeds an absolute constant.

Here is an elementary count. The trapezoid of possible $(a,b)$ has area comparable to $hB^2$. Map it by $`(a,b)\mapsto(\sqrt h\,b,(\sqrt2\,b-a)/\sqrt h)`$, preserving area. Both coordinates are now $O(B\sqrt h)$, and the image lattice has a uniformly bounded reduced basis by Section 2. Passing to that basis gives an ordinary integer-point problem of area $A\asymp R^2$ and perimeter $O(R)$, where $R=B\sqrt h$. Unit squares along the boundary give $A+O(R+1)$ points. Points divisible in both coordinates by $d\ge2$ number $A/d^2+O(R/d+1)$ and occur only for $d=O(R)$, since the origin is excluded. As $`\sum_{d\ge2}1/d^2<1`$, a positive fraction of points are primitive for $R$ sufficiently large.

For each such fraction take
```math
|\nu-a/b|\le \frac{\gamma}{b W\sqrt z}.
```
These intervals are disjoint for small $\gamma$ by rational separation, and lie in $I_h$ since their lengths are $O(h\sqrt z/L)=o(h)$. On each, the function
```math
F(\nu)=au+(b\nu-a)(\kappa(\nu)+u)
```
has derivative comparable to $bWL$. Indeed $`|\kappa'|=O(WL/h)`$ and $`|\nu-a/b|=o(h)`$. Its range has length $\gg\gamma L/\sqrt z\to\infty$, so a fixed positive fraction of each interval has $`\|F(\nu)\|_{\mathbb R/\mathbb Z}\ge1/4`$. There the two necessary inequalities cannot both hold, because
```math
\|F(\nu)\|_{\mathbb R/\mathbb Z}
\le b\|\nu(k+u)\|_{\mathbb R/\mathbb Z}+|b\nu-a|\,|k-\kappa|
\le3C_2\gamma\lt 1/4.
```
Fix such a $\gamma$ and then take $\eta$ small enough that $B\sqrt h=\gamma\sqrt L/z$ exceeds the counting threshold. Summing the retained probabilities gives $\gg hB^2\gamma/(h B W\sqrt z)\gg z^{-3/2}$. This proves (7).
