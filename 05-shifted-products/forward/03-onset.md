# III. The last exceptional integer and its two fluctuation scales

Use the normalization of [Part I](01-stable.md). Write
```math
\alpha=\sqrt2,\qquad \Lambda=2(3-\alpha),\qquad
N=\Lambda/c,\qquad r=\sqrt{2+\delta},\qquad
G(c)=N-k_0(c).
```
Here $k_0(c)$ is the least integer from which the stable formula holds for every $`u\in[0,1)`$. Call an integer $k$ exceptional if the formula fails for at least one $u$.

**Theorem.** As $c\downarrow0$,
```math
\boxed{\quad
\liminf G(c)=\frac{99-44\sqrt2}{14},\qquad
\limsup \sqrt c\,G(c)=1+2\sqrt2 .
\quad}
```
The sets of finite subsequential limits of $G(c)$ and $`\sqrt c\,G(c)`$ are respectively
```math
\left[\frac{99-44\sqrt2}{14},\infty\right)
\quad\text{and}\quad [0,1+2\sqrt2].
```
In particular, the error in $k_0(c)=\Lambda/c+O(c^{-1/2})$ has optimal order. The upper envelope of $k_0(c)$ comes from a negative Pell equation. The lower envelope comes from covering the plane by right triangles.

The asymptotic argument needs only the elementary tail theorem and Section 2 of [Part II](02-transition.md). In particular it is independent of the computer-assisted ordinary-floor theorems. For an effective inversion at every $`0<c\le0.01`$, see [Part V](05-inversion.md).

## 1. The only competitors at the last transition

We need two facts.

1. For all sufficiently small $`c>0`$, the correction equals 2 throughout a fixed interval $`u_*\le u<1`$, and for all sufficiently large $k$ the stable value is attainable throughout $`0\le u<1`$.
2. Along any exceptional sequence $`c\downarrow0,\ k\to\infty,\ \liminf ck\ge\Lambda`$, necessarily $ck\to\Lambda$ and the witnessing $u$ tends to 1. A winning vector can be taken to have $n$ copies of $r$ and $z=o(k)$ copies of $1/r$.

The first fact follows from Part I, since $`\tau_2\to4\sqrt5-8<1`$. For the second, a failure for $k\ge8$ is necessarily a strict excess. Part I bounds $`ck<16`$, so pass to a subsequence with $ck\to\mu$. By Part II (3), a nonstable winner with main value tending to $h$ requires
```math
1\ge \liminf u\ge(h-1)/2+\mu(1-h^{-2})/2.
```
On $`[\sqrt2,3)`$ the upper bound $(3-h)/(1-h^{-2})$ for $\mu$ decreases strictly from $\Lambda$. Thus $h=\sqrt2$, $\mu=\Lambda$, and $u\to1$. Part II gives $m_0\sim k/\sqrt2$ exact copies of $r$ in a least-mass optimizer.

Off these copies set $`b_i=f(ry_i)`$, $`e_i=ry_i-b_i\ge0`$. With $D=T^2-2B$ as in Part I, counting the contributions to the loss on the exact copies gives
```math
3k+1\ge D\ge m_0r^2+m_0(m_0-1)\delta+2m_0\sum e_i.
```
The first two terms on the right already sum to $(\sqrt2+\Lambda/2+o(1))k=(3+o(1))k$. Thus $E=\sum e_i=o(1)$.

Let $`L_3=\sum_{b_i\ge3} b_i`$. For any pair off the exact copies,
```math
f(y_i y_j)\le \left\lfloor b_i b_j/2+X_{ij}\right\rfloor,\qquad
X_{ij}=(b_i e_j+b_j e_i+e_i e_j)/2.
```
Any positive gain over $`\lfloor b_i b_j/2\rfloor`$ requires $X_{ij}\ge1/2$ and is at most $2X_{ij}$, by the half-integrality of the baseline. The terms in $2X_{ij}$ involving a factor $b\le2$, together with $`e_i e_j`$, sum to at most $4E+E^2=o(1)$ per pair. Hence the positive gain is at most
```math
2\big(b_i\mathbf1_{b_i\ge3}e_j+b_j\mathbf1_{b_j\ge3}e_i\big)
```
for large $k$, and the total gain is at most $2L_3 E$.

Replace term $i$ by $\lfloor b_i/2\rfloor$ copies of $r$ and one $1/r$ if $b_i$ is odd. This deletes terms with $b_i=0$. For $b\ge1$, $`a_b\ge\lfloor b/2\rfloor a_2+(b\bmod 2)`$, so cost does not increase. The interactions with the original $m_0$ copies are unchanged. Between two replacement groups the score is exactly $`\lfloor b_i b_j/2\rfloor`$, and within each group it is $`H_2(b_i)\ge b_i/3`$ if $b_i\ge3$. Thus $`L_3>0`$ would strictly improve the score. When $L_3=0$, minimal mass forces every remaining term to equal its replacement. This proves the required form. In fact $z=o(\sqrt k)$ since the $z$ small terms contribute another $z^2/r^2$ to $D$.

## 2. An integer test for the last exception

For each sufficiently large integer $k$ put
```math
\begin{aligned}
m_k&=\left\lceil\sqrt{2k(k-1)+12}\right\rceil,\qquad p_k=m_k+1,\\
R_k&=m_k^2-2k(k-1)-12,\\
z_k&=1+\max\{\ell\in\mathbb Z_{\ge0}:\ \ell^2\le R_k,\ \ell\equiv m_k\pmod2\},\\
T_k(c)&=\frac{(p_k-z_k)r}{2}+\frac{z_k}{r}.
\end{aligned}
```
The maximum exists since $`R_k\equiv m_k^2\bmod 4`$. For any fixed sufficiently large $K$ and all sufficiently small $`c>0`$,
```math
\boxed{\quad k_0(c)=1+\max\{k\ge K:T_k(c)\lt k+1\}.\quad} \tag{A}
```
In particular, the endpoint is strict. One may equivalently test
```math
r\lt \frac{k+1+\sqrt{(k+1)^2-2z_k(p_k-z_k)}}{p_k-z_k}.
```
Indeed $z_k=O(\sqrt k)$, so $T_k$ increases strictly with $r\ge\sqrt2$ for large $k$, and $`T_k(0)\le k+\sqrt2-1/2+O(1/k)<k+1`$.

To prove (A), first consider a vector of the stated form with $p=2n+z$ and $m=p-1$. Its cost and score are
```math
T=\frac{pr}{2}-\frac{\delta z}{2r},\qquad
S=n(n-1)+nz=\frac{m^2-(z-1)^2}{4}.
```
Thus $S\ge C(k)+3$ requires $m\ge m_k$, and at $m=m_k$ the cheapest such vector has $z=z_k$. Each strict hit $`T_k(c)<k+1`$ makes $k$ exceptional by taking $u$ sufficiently near 1. For a fixed $`c>0`$ these hits are bounded in $k$ since $`T_k(c)/k\to r/\alpha>1`$.

Conversely, along an exceptional sequence with $\liminf ck\ge\Lambda$, the structural facts give $S\ge C(k)+3$ and
```math
p\lt \frac{2(k+1)}r+\frac{\delta z}{r^2}
=\alpha(k-1/2)+1+o(1).
```
Since $`p_k>\alpha(k-1/2)+1`$, the integer $p$ must equal $p_k$. Hence $`T_k(c)<k+1`$. To apply this argument to the last exceptional integer, we still need a hit with $ck=\Lambda+o(1)$ for every small $c$. We prove a sharp version next, independently of (A).

## 3. The scale $c^{-1/2}$

Set
```math
h=\sqrt{\frac{c}{2\alpha}},\qquad
x=h(N-k),\qquad y=\frac{m-\alpha(k-1/2)}h .
```
For integers $k,m$ these points run over the affine lattice
```math
(hN,\alpha/(2h))+L_h,\qquad
L_h=\{(hn,(\alpha n+j)/h):n,j\in\mathbb Z\}. \tag{B}
```
If a sequence of such points tends to a point with $`0<y<x`$, then eventually $`T_k(c)<k+1`$. In fact $m=m_k$ since
$\sqrt{2k(k-1)+12}=\alpha(k-1/2)+O(1/k)$
and $1/k=O(h^2)$. Taking $z=1$ for even $m$ and $z=0$ for odd $m$ suffices for $S\ge C(k)+3$. With this bounded $z$,
```math
T-k-1=\frac h\alpha(y-x)+O(h^2).
```

We also require the converse for boundary hits. Use $`m=m_k,\ z=z_k`$ and write
```math
\xi=m-\alpha(k-1/2),\qquad s=N-k,\qquad q=\frac{\alpha-1}{2}.
```
For $ck\to\Lambda$ we have $`0<\xi\le1+O(1/k)`$ and
```math
z\le1+\sqrt{2\alpha k\xi+\xi^2}.
```
Expanding $r/\alpha=1+c/4+7c^2/32+O(c^3)$ gives
```math
\frac4c(T_k(c)-k-1)
=\frac{4\xi}{\alpha c}-s+q+\frac{7\Lambda}8-\alpha z
+O\bigl(\xi+c(1+|s|+z)\bigr). \tag{C}
```
Consequently a strict hit implies
```math
s\ge \frac{4\xi}{\alpha c}-O(1+\sqrt{\xi/c}).
```
In particular $s$ is bounded below. If $x=hs$ is bounded above, then $\xi=O(h)$, $z=O(h^{-1/2})$, and every limit point satisfies $0\le y\le x$. Indeed, multiplying (C) by $h$ gives $y-x+o(1)$ on the right.

We now identify the largest triangle that can be missed in the limit. Put $\lambda=1+\alpha$. Write $`\lambda^j=P_j+Q_j\alpha`$ with positive integers $`P_j,Q_j`$. Successive pairs have determinant of absolute value 1, by multiplication by $1+\alpha$. For $h\to0$ choose an odd index $j$ such that
```math
1\le \tau=\frac{2\alpha}{h^2\lambda^{2j}}\le\lambda^4.
```
Passing to a subsequence we may suppose $\tau$ has a limit, also denoted by $\tau$. Since $`P_j-\alpha Q_j=(-1)^j\lambda^{-j}`$, the vectors in $L_h$ corresponding to $`(Q_j,-P_j)`$ and $`(Q_{j+1},-P_{j+1})`$ converge to
```math
a(1,\tau),\qquad a(\lambda,-\tau/\lambda),\qquad
a=(2\alpha\tau)^{-1/2}.
```
The affine shifts may be reduced modulo these bases, so a further subsequence converges to a translate of the limiting lattice. Here convergence of bases and shifts carries every fixed integer combination to its limit. Conversely, bounded sequences of points have bounded integer coefficients after this reduction, since the limiting basis is invertible.

In coordinates $`X=x-y,\ Y=y`$, the triangle becomes $`X,Y>0,\ X+Y<t`$ and the limiting lattice has basis
```math
v=a(1-\tau,\tau),\qquad w=a(\lambda+\tau/\lambda,-\tau/\lambda).
```
We claim that every translate contains a point with $X,Y\ge0$ and
```math
X+Y\le \rho_*=\frac{1+2\alpha}{\sqrt{2\alpha}}. \tag{D}
```
For a general basis $(-A,B),(C,-D)$ with $`0\le A\le C,\ 0\le D\le B,\ B>A,\ C>D`$, choose in the translate a nonnegative point with least sum. Such points exist since a full-rank lattice has bounded fundamental parallelogram. Subtracting the two basis vectors separately shows $`Y<B,\ X<C`$. Subtracting their sum shows $`X<C-A`$ or $`Y<B-D`$. Hence
```math
X+Y\le B+C-\min(A,D).
```
For $1\le\tau\le\lambda^2$ use $v,w$, and for $\lambda^2\le\tau\le\lambda^4$ use $v+w,w$. The sign and order conditions follow directly from $\lambda^2=2\lambda+1$. The displayed bound is respectively
```math
\begin{cases}
a\max\{\lambda+1+\tau/\lambda,\ \lambda+\tau\},
    &1\le\tau\le\lambda^2,\\
a\max\{\lambda^2+\tau/\lambda,\ \lambda+(1-1/\lambda)\tau\},
    &\lambda^2\le\tau\le\lambda^4 .
\end{cases}
```
Each expression is convex as a function of $\log\tau$. At $1,\lambda^2,\lambda^4$ the values, multiplied by $\sqrt{2\alpha}$, are $`1+2\alpha,\ 1+\lambda,\ 1+2\alpha`$, proving (D).

For every $`t>\rho_*`$, applying (D) to a translate shifted by $(-\varepsilon,-\varepsilon)$ and then shifting back yields a point in the open triangle $`X,Y>0,\ X+Y<t`$. By the subsequence argument for (B), every sufficiently small $c$ therefore admits a hit with $`0<h(N-k)<t`$. This shows $\liminf c(k_0(c)-1)\ge\Lambda$. The structural facts now apply to the last exception, proving (A) and
```math
\limsup_{c\downarrow0}\sqrt c\,G(c)\le\sqrt{2\alpha}\,\rho_*.
```

To see sharpness, take $\tau=1$. In $X,Y$ coordinates the basis is $(0,a),(2\alpha a,-a/\lambda)$. For $`0<t<\rho_*`$, the translate through $(2\alpha a-\varepsilon,a-\varepsilon)$ misses the closed triangle $`X,Y\ge0,\ X+Y\le t`$ for small enough $`\varepsilon>0`$. Indeed the first nonnegative column has least nonnegative height $a-\varepsilon$, and the next column already has $`X>t`$.

A translate missing the same triangle is attainable as a limit of (B). Choose $`h_j=\sqrt{2\alpha}\,\lambda^{-j}`$ for odd $j$, and $`N_j=\Lambda/(2\alpha h_j^2)`$. Pass to a subsequence along which the reduced shifts converge. For any fixed real $w_0$ replace $N_j$ by $`N'_j=N_j+w_0/h_j`$ and set $`h'_j=\sqrt{\Lambda/(2\alpha N'_j)}`$. In the original $x,y$ coordinates the new affine lattice is the old one shifted by $(w_0,0)$, then scaled by $`\operatorname{diag}(h'_j/h_j,h_j/h'_j)`$, which tends to the identity. Thus the limiting shift may be moved horizontally by any fixed amount. These horizontal translations are dense modulo the limiting lattice, since its two vertical components have irrational ratio $-\lambda$. For instance, one may first approximate the required vertical displacement by an integer combination of the vertical components, then choose the horizontal displacement exactly. Missing the compact closed triangle persists for nearby shifts, so some fixed $w_0$ suffices.

If the last exception along this new sequence had $`h'_j(N'_j-k)\le t`$ infinitely often, (C) and compactness would produce a limiting point in the missed closed triangle. Hence $`\limsup \sqrt c\,G(c)\ge\sqrt{2\alpha}\,t`$. Let $`t\uparrow\rho_*`$ to obtain the claimed constant $1+2\sqrt2$.

## 4. The bounded scale and a negative Pell equation

By (C), any strict hit with $ck\to\Lambda$ and $s$ bounded above has $\xi=O(c)$, so the integer
```math
D=2m^2-(2k-1)^2
=2\xi\bigl(m+\alpha(k-1/2)\bigr)
```
is bounded, as is $z$. The score constraint gives $D\ge23+2(z-1)^2$. Formula (C) now reads
```math
\frac4c(T_k(c)-k-1)=\frac{D}{2\Lambda}
+\frac{19-5\alpha}{4}-\alpha z-s+o(1).
```
The quadratic lower bound obtained by replacing $D$ by $23+2(z-1)^2$ has real minimizer $1+\alpha\Lambda/2=3\alpha-1$. Its unique integer minimizer is $z=3$, requiring $D=31$ for equality. Thus the last exception satisfies
```math
\liminf (N-(k_0(c)-1))\ \ge
s_*=\frac{31}{2\Lambda}+\frac{19-5\alpha}{4}-3\alpha
=\frac{113-44\alpha}{14}.
```
For the reverse inequality write
```math
(2k-1)+m\alpha=(1+4\alpha)(3+2\alpha)^j,\qquad j=1,2,\ldots .
```
The first coefficient is odd and $m$ is even. The norm is $-31$, so $m=m_k$ for all large $j$ and $z_k=3$. For any fixed $`\varepsilon>0`$ choose $`c=\Lambda/(k+s_*+\varepsilon)`$. The last display for the cost gives a strict hit for all large $j$. Since $`G(c)\le s_*+\varepsilon-1`$, the lower limit follows.

Finally (A) shows that $k_0(\Lambda/N)$ is nondecreasing for large real $N$, since each $T_k(c)$ increases with $c$. Therefore $G(\Lambda/N)$ increases by at most $d$ when $N$ increases by $`d>0`$. Once $G$ is positive, the corresponding bound for $`\sqrt{\Lambda/N}\,G(\Lambda/N)`$ is $d\sqrt{\Lambda/N}$. Crossing any interior value from below to above along meshes with $d\to0$ proves the two assertions about finite subsequential limits.

## 5. A limiting distribution for the onset

Write $`Z(c)=\sqrt c\,G(c)`$, $L=\log\lambda$, and use the phase and its folded parameter
```math
\theta(c)=\log(8/c)-2L\pmod {4L},\qquad
p(\theta)=\exp\!\big(\tfrac12\operatorname{dist}(\theta,4L\mathbb Z)\big)
\in[1,\lambda].
```
For $p=p(\theta)$ put
```math
b=p,\quad d=\lambda/p+p/\lambda,\quad e=(1+\lambda)/p,\quad
v=e+p/\lambda,\quad w=\lambda/p+p.
```
Define
```math
\boxed{\displaystyle
H_\theta(t)=\frac{t_+^2-(t-b)_+^2-(t-d)_+^2-(t-e)_+^2
                   +(t-v)_+^2+(t-w)_+^2}{4\alpha}.}
```

**Theorem.** For $N$ uniform on $`[M,M+J]`$, where $M\to\infty$, $J/\sqrt M\to\infty$ and $J/M\to0$, the distribution function of $Z(\Lambda/N)$ is $H_{\theta(\Lambda/M)}+o(1)$, uniformly in $t$. The same holds on any fixed arithmetic progression of $N$ with positive spacing.

* Sampling $\log c$ uniformly on any interval of length $4L$ tending to $-\infty$ gives the limiting distribution
```math
\overline H(t)=\frac1L\int_1^\lambda H_{2\log p}(t)\,\frac{dp}{p},
\qquad \mathbb E_{\overline H}Z=\frac{3}{2\log\lambda}.
```
The same limit holds on growing log intervals with a fixed upper endpoint below zero.
* Sampling $c$ uniformly on $(0,\varepsilon)$ gives, along $\theta(\varepsilon)\to\eta$, the limiting distribution
```math
K_\eta(t)=\int_0^\infty e^{-s}H_{\eta+s}(t)\,ds .
```
These are all the subsequential laws. They are distinct for different phases modulo $4L$.

All these distribution functions equal $t^2/(4\alpha)$ on $0\le t\le1$. At phases $0$ and $2L$, the local laws are sums of two independent uniforms on $`[0,1]`$ and $`[0,2\alpha]`$, or $`[0,\alpha]`$ and $`[0,2]`$, respectively. At the opposite endpoint $`t_*=1+2\alpha`$ the log average has a cubic tail,
```math
1-\overline H(t_*-\varepsilon)\sim \frac{\varepsilon^3}{36\alpha L}
\qquad(\varepsilon\downarrow0).
```

### Proof

**Local averaging.** Freeze the affine lattice (B) at $N=M$, writing $h_0=\sqrt{\Lambda/(2\alpha M)}$. Its exact change at $N$ is horizontal translation by $h_0(N-M)$ in the original $(x,y)$ coordinates followed by the scaling $`\operatorname{diag}(h/h_0,h_0/h)`$. The scaling tends uniformly to the identity. Pass to a subsequence where the frozen bases converge as in (B), with $`\tau\in[1,\lambda^4]`$. We have $\log\tau\equiv\theta(\Lambda/M)$ in the limit, since the indices there are odd.

Modulo the frozen bases, the translated shifts approach uniform area measure on the unit torus, regardless of the starting shifts. Indeed, if the basis matrices are $U_M\to U$, each nonzero integer frequency $q$ has limiting horizontal frequency $q^\top U^{-1}(1,0)^\top\ne0$, by the irrational ratio of the vertical components. Its exponential average on a segment of length $h_0J\to\infty$ vanishes. For a fixed arithmetic progression the geometric sum gives the same bound $`O_q(1/(h_0J))`$ since the step in horizontal displacement tends to zero. Trigonometric approximation proves the claim.

In the coordinates $\sqrt{2\alpha}(X,Y)$ the limiting event $Z\le t$ is that the uniformly translated limiting lattice meets the triangle with nonnegative coordinates of sum at most $t$. Indeed $`Z=\sqrt{2\alpha}\,x-\sqrt c`$ at the last exception. An interior point forces a hit, and by (C) any sequence of hits in this range produces a point of the closed triangle after passage to a subsequence. Shifts giving a point on an edge have area zero. Off this closed null set the event therefore stabilizes along any converging sequence of reduced shifts, and compactness gives uniform stabilization outside any neighborhood of the set. This justifies the event limit even with strict hits.

**Area formula.** In these scaled coordinates write the chosen basis from (D) as $(-A,B),(C,-D)$. Every translate has a point of minimum nonnegative coordinate sum in the first quadrant. The subtraction argument in (D) puts such a point in
```math
R=[0,C)\times[0,B)\ \setminus\ \big([C-A,C)\times[B-D,B)\big).
```
The area $BC-AD=2\alpha$ equals the covolume. Integrating the number of representatives over a fundamental parallelogram thus gives exactly one representative almost everywhere. The minimizing point is uniform on $R$. Intersecting the two rectangles with the triangle gives the displayed formula with
```math
(b,d,e,v,w)=(B,C,B+C-A-D,B+C-A,B+C-D).
```
For $\tau\le\lambda^2$ substitution gives the stated five numbers with $p=\sqrt\tau$. For $\tau\ge\lambda^2$ it gives them with $p=\lambda^2/\sqrt\tau$, interchanging $b,e$ and $v,w$. This continuous formula proves the local assertion on every subsequence. Continuity of the limit distribution functions and bounded support give uniformity in $t$ by a finite mesh.

**Averaging over phases.** On any fixed bounded interval of $s=\log(N/M)$, partition the $N$ range into blocks of length $M^{3/4}$, discarding a final negligible piece. The local assertion is uniform over the blocks by its sequential formulation. Both phase and any continuous density in $s$ vary by $o(1)$ per block, so the limit is the corresponding mixture. A log interval of length $4L$ covers one period, and growing intervals follow by averaging periods. Uniform $c$ on $(0,\varepsilon)$ gives $s=\log(\varepsilon/c)$ of density $e^{-s}$ for $`s>0`$, with exponentially small discarded tail.

Finally the local mean, by integration of the quadratic formula, is
```math
\frac{v^3+w^3-b^3-d^3-e^3}{12\alpha}
=\frac{(3\lambda+1)/p+(5-\lambda)p}{4\alpha}.
```
Integrating against $dp/(pL)$ yields the claimed mean.

**Upper tail and phase recovery.** For $`t>1+\lambda`$ all knots except possibly $v$ are below $t$, so $`1-H_\theta(t)=(v-t)_+^2/(4\alpha)`$. Writing $r=\log p$, the function $v=(1+\lambda)e^{-r}+e^r/\lambda$ decreases strictly on $`[0,L]`$ and is $`t_*-3r+O(r^2)`$ near zero. Integration against $dr/L$ gives the cubic tail. For $K_\eta$ the second derivative of its survival function here equals $`\Pr(v>t)/(2\alpha)`$, determining the distribution of $r$ near zero. Summing the exponential weights of the preimages $\eta+s\equiv\pm2r\pmod{4L}$, its density for sufficiently small $`r>0`$ is
```math
\frac{2}{1-e^{-4L}}
\begin{cases}
e^{\eta-4L}(e^{2r}+e^{-2r}), &0\lt \eta\lt 4L,\\
e^{-2r}+e^{2r-4L}, &\eta=0.
\end{cases}
```
These functions are pairwise distinct, which proves phase recovery.

## 6. The last row, its width and its largest gain

Put $K=k_0(c)-1$. In this row let $e$ be the first $u$ giving a strict excess over $C(K)+P_c(u)$, let $\ell$ count the small entries in its least-mass realization, and put $`g=\max_{0\le u<1}\widehat F_c(K+u)-C(K)`$. Use the scales
```math
E=\frac{4(1-e)}{\sqrt c},\qquad Y=\frac{\ell^2}{K\sqrt c},\qquad
H=\frac{4g}{K\sqrt c},\qquad Z=\sqrt c\,G(c).
```

**Joint law.** Under the local sampling of Section 5, along $\theta\to\theta_0$,
```math
\boxed{\qquad (Z,E,Y,H)\ \Longrightarrow\ (U+V,U,V,V).\qquad}
```
Here $(U,V)$ is uniform on the area-$2\alpha$ region $R$ of Section 5 at the **unfolded** phase $\theta_0$. Explicitly, take $t=\exp(\theta_0/2)$ with $`0\le\theta_0<4L`$. Then
```math
C=\lambda/t+t/\lambda,\qquad D=t/\lambda,\qquad
(A,B)=
\begin{cases}
(t-1/t,t), & t\le\lambda,\\
((1-1/\lambda)t-(1+\lambda)/t,(1-1/\lambda)t), & t\gt \lambda .
\end{cases}
```
The phase mixtures of Section 5 apply unchanged to this joint law. In particular the log average uses $dt/(2Lt)$ on $`[1,\lambda^2]`$ and gives
```math
\mathbb E U=\frac{4-\alpha}{3L},\qquad
\mathbb E V=\frac{1+2\alpha}{6L}.
```

**All subsequences.** Let $\mathcal R$ be the closure of the union of the interiors of these regions. The full set of limit points consists of
```math
\{(U+V,U,V,V):(U,V)\in\mathcal R\}
\ \cup\
\{(V,0,V,W):0\le W\le V\le1+\lambda\}.
```
In particular, as $c\downarrow0$,
```math
\boxed{\begin{aligned}
\limsup\frac{1-e}{\sqrt c}&=\frac1{\sqrt2},\\
\limsup\frac{\ell}{K^{1/4}}&=\Lambda^{1/4}\sqrt{2+\sqrt2},\\
\limsup\frac{g}{\sqrt K}&=\frac{\sqrt\Lambda}{4}(2+\sqrt2).
\end{aligned}}
```
Each scaled lower limit is zero. Even without scaling, $\liminf\ell=1$ and $\liminf g=3$ simultaneously.

**Growth within the row.** Write $a=\sqrt{K\sqrt c}$ and $b=\delta a/(2r)$. Uniformly for $s\ge0$ with $`e+bs<1`$,
```math
\frac{4\big(\widehat F_c(K+e+bs)-C(K)\big)}{K\sqrt c}
=Y-(\sqrt Y-s)_+^2+O(c^{1/4}).
```
Thus the typical winning interval has width of order $\sqrt c$, but its rise to the plateau takes only order $c^{3/4}$. At a boundary the budget may truncate the parabola before the plateau.

### Proof

For small $c$, Sections 1–3 give $e=T_K(c)-K$, $\ell=z_K$, and every strict winner of least mass has numerator $m_K+1$. Indeed all strict wins have $u\to1$, where the stable gain is two. See also [Part V, Section 5](05-inversion.md). Write
```math
(U_c,V_c)=\sqrt{2\alpha}\,(x-y,y)
```
for the point of (B) at $(K,m_K)$. It is bounded and all limits are nonnegative. Since $`\xi=\sqrt c\,V_c/(2\alpha)`$, we have
```math
R_K=K\sqrt c\,V_c+O(1),\quad
\ell=\sqrt{R_K}+O(1),\quad
Z=U_c+V_c-\sqrt c,\quad E=U_c+O(c^{1/4})
```
by (C). Thus $Y=V_c+o(1)$ and $H\le V_c+o(1)$ by the score formula. At budget $K+e+bs$ the smallest feasible small count is $(\ell-as)_++O(1)$ by the affine cost at fixed numerator, and $R_K=(\ell-1)^2+O(\ell+1)$ by maximality at that parity. The score formula gives the uniform profile with error $O((\ell+1)/(K\sqrt c))=O(c^{1/4})$. Whenever $U_c$ tends to a positive number, taking just one or two small entries according to parity costs only $O(c\ell)=o(\sqrt c)$ extra and still fits. This gives $H=V_c+o(1)$.

For almost every limiting translate the first point is unique and interior, by Section 5. The same compactness argument therefore gives convergence of the point itself, proving the joint law. Integrating the two rectangle moments gives the displayed means. For instance the conditional mean of $V$ is $(CB^2-AD(2B-D))/(4\alpha)$, and the mean of $U+V$ was computed in Section 5.

For an arbitrary converging subsequence, a limiting first point $(U,V)$ cannot have a point of strictly smaller sum in the open quadrant of its translate. Such a point would force a later hit by (B). Choose the basis with $`A>0`$, using the preceding phase interval at a change of basis. Subtracting each basis vector and their sum gives
```math
U\le C,\quad V\le B,\quad U\le C-A\ \text{or}\ V\le B-D.
```
These regions lie in $\mathcal R$, including the limiting vertical segment when $A=C$, by approaching the endpoint from below. Conversely every interior point occurs as a limit by the local law, and closure gives the whole first set. The largest $C$ is $2\alpha$ and the largest limiting $B$ is $1+\lambda$.

It remains to realize the extra segment of possible gains when $U=0$. Fix $`0<V<1+\lambda`$ and start with a sequence approaching an interior point $(U,V)$ with $`U>0`$, possible by taking $t$ sufficiently close to $\lambda^2$ from below. For $0\le W\le V$, choose counts $z$ of the required parity with $3\le z\le\ell$ and $z/\ell\to\sqrt{1-W/V}$. Increase $c$ until the list with $z-2$ small entries and the same numerator costs exactly $K+1$. Its cost derivative is asymptotic to $K/4$, so the change is $O(c^{3/2})$. No higher row can become a hit by (A) and monotonicity of its price. The list with $z$ small entries still fits, and is now the highest scoring feasible list at this numerator. Its slack is $\delta/r$, while the earliest list has slack $(\ell-z+2)\delta/(2r)=o(\sqrt c)$. Hence $E\to0$, $Y\to V$ since $K,m_K,\ell$ are unchanged, and $H\to W$ by the score formula. Closure supplies the endpoints. This proves the asserted limit set and the upper limits.

Finally take
```math
2K-1+m\alpha=(3+4\alpha)(3+2\alpha)^j,\qquad c=\Lambda/(K+6).
```
The norm is $-23$, so $m=m_K$, $R_K=0$ and $z_K=1$. The bounded-scale price constant in Section 4 is $`23/(2\Lambda)+(19-5\alpha)/4-\alpha<6`$, giving a strict hit. A later last hit would be a bounded positive number of rows away and would also have $\xi=O(c)$ by (C), impossible by irrationality of $\alpha$. Thus these are last rows with $\ell=1$ and $g=3$.
