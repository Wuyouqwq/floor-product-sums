# XII B. Distribution of the affine parabolic minimum

This is the limiting law of the normalized peak loss in [Part XII A](12-law.md).

Let $\Lambda$ be a plane unimodular lattice with invariant probability law and let $\mathcal L$ be its uniform translate modulo $\Lambda$. Put $q=\sqrt2$ and
```math
Z=\min_{(x,y)\in\mathcal L,\ y\ge0}(x^2/4+qy),\qquad
T=z^{3/2},\qquad F(T)=\Pr(Z\le z).
```
The minimum exists since the lattice meets the upper half-plane and the sublevel sets there are compact. The distribution has no atoms, by uniform translation. Its two ends satisfy
```math
\begin{aligned}
F(T)&=\frac{4q}{3}T-\frac{32}{3\pi^2}T^2
                 &&(0\le z\le 1/2),\\
1-F(T)&=\frac{17q}{24\pi^2 T}
       +\frac9{80\pi^2 T^2}
       +\frac{281q}{9216\pi^2 T^3}+O(T^{-4})
                 &&(z\longrightarrow\infty).
\end{aligned} \tag{1}
```
The first formula is a strict lower bound for every $`z>1/2`$. Formulas (4) and (8) below give the full distribution and a positive integral for its right tail. Section 5 gives compact integrals for the mean and all finite positive moments.

## 1. Two integration rules

For $`z>0`$ the determinant-one map $\operatorname{diag}(z^{1/4}/2,2z^{-1/4})$ takes the sublevel set to $\sqrt T P$, where
```math
P=\{(x,y): |x|\le1,\ 0\le y\le q(1-x^2)\},\qquad A=|P|=4q/3 .
```
Thus $F(T)$ is the probability of hitting $\sqrt T P$. For any integrable $f$, tiling by a fundamental cell gives $`\mathbb E[\sum_{x\in\mathcal L}f(x)\mid\Lambda]=\int f(x)\,dx`$.

The second rule marks a directed primitive lattice vector $v$. Write $`d=|v|`$, let $J$ be rotation by $\pi/2$, and complete $v$ to an oriented basis with second vector $\xi v+Jv/d^2$. The marked lattice has $\xi$ well defined modulo one. For nonnegative measurable $g$,
```math
\mathbb E\sum_{v\in\Lambda_{\rm prim}}g(v,\xi)
=\frac6{\pi^2}\int_{\mathbb R^2}\int_{-1/2}^{1/2}g(v,\xi)\,d\xi\,dv. \tag{2}
```
Indeed $`dv\,d\xi`$ on oriented bases of determinant one is left invariant because a linear map of determinant one preserves $dv$ and shifts $\xi$ for each fixed $v$. It is right invariant as well. Right translations scale this volume by a positive character, trivial on the generating upper and lower unipotents since each is conjugate to its square. A fundamental domain for lattices chooses a shortest $v$ up to sign, with angle in $`[0,\pi)`$, $`|\xi|\le1/2`$, $d^4(1-\xi^2)\le1$. These conditions suffice because a combination with second coefficient $\pm1$ has length at least $d$, and one with larger absolute coefficient has length at least $`2/d>d`$. Ties have zero measure. The domain volume is
```math
\frac\pi2\int_{-1/2}^{1/2}(1-\xi^2)^{-1/2}d\xi=\pi^2/6 .
```
For a marked directed primitive vector only changes of the second basis vector by integral multiples of $v$ remain. Summing the lattice domain over the possible markings therefore unfolds it to all $v\ne0$ and one period of $\xi$, giving (2). The reduced basis also gives covering radius at most
```math
\frac12\big(d+\sqrt{d^{-2}+d^2/4}\big)\le\frac2{\sqrt3\,d},
\qquad d^2\le 2/\sqrt3 . \tag{3}
```

## 2. An exact three-dimensional integral at all levels

For $n=(\cos\varphi,\sin\varphi)$ write $L(h)=L_\varphi(h)$ for the length of the chord of $P$ on $n\cdot x=h$, zero off its projection $`[h_-,h_+]`$. These lengths require only quadratic inequalities. With $e=Jn$, substitute $x=hn+\lambda e$ into $`0\le x_2\le q(1-x_1^2)`$ and take the length of the resulting interval in $\lambda$. For $`T>0`$,
```math
\boxed{\displaystyle
F(T)=AT-\frac{3}{\pi^2 T}
\int_0^{2\pi}\int_{h_-}^{h_+}\int_0^{T L(h)}
(1+u h)(T L(h)-u)
\,[u-TL(h+1/u)]_+\,du\,dh\,d\varphi .} \tag{4}
```
Here $`[a]_+=\max(a,0)`$, and $u=0$ can be ignored.

To prove this, take the $m$ points of $\mathcal L$ in $\sqrt T P$. Count directed pairs $(x,x+v)$ with $v$ primitive and all the points weakly to the left of the directed line. Then
```math
\mathbf1_{m\gt 0}=m-\frac12\sum_{(x,x+v)}(1+\det(x,v)). \tag{5}
```
For a polygonal hull the pairs are consecutive lattice points along its positively oriented boundary. If there are $B$ such pairs, the determinants sum to twice its area. Triangulating with all $m$ points gives $2m-B-2$ triangles by Euler's formula. Each has area $1/2$ since any lattice triangle of larger area contains another lattice point. Indeed its two side vectors generate a sublattice of index at least two, so their half-open parallelogram contains a nonzero lattice point, which can be reflected through the center if necessary. Convexity ensures that all lattice points in the hull were included. This proves (5). For a segment the $m-1$ adjacent pairs occur in both directions and the determinants cancel. The cases $m=0,1$ are immediate.

Only the first exterior row needs checking for each candidate pair. In lattice coordinates take the pair to $(0,0),(1,0)$ and choose the second coordinate positive on the exterior. If $(j,k)$ lies in the body with $k\ge1$, the triangle at height one contains the interval $`[j/k,(j+k-1)/k]`$, hence an integer. Conversely any point on that row disqualifies the pair.

Apply translation averaging and (2) to (5). Take $v=d e$ with outward normal $n$, and write $n\cdot x=\sqrt T h$. The range of starting positions along the chord has length $`[\sqrt T L(h)-d]_+`$. The determinant is $d\sqrt T h$. In the first exterior row, the offset along $e$ is uniform modulo $d$ by the shear $\xi$ in (2), so the probability of an empty row is
```math
\left[1-\frac{\sqrt T}{d}L\left(h+\frac1{d\sqrt T}\right)\right]_+ .
```
Multiplying by $`\sqrt T\,dh`$ and $`dv=d\,dd\,d\varphi`$ and putting $u=d\sqrt T$ gives (4). The signed integrals are absolutely convergent since the body is bounded and the expected number of primitive pairs is finite.

The inner integral of (4) is elementary, so a two-dimensional quadrature also suffices. To see this, reflect the horizontal coordinate or reverse the sign of the normal and height to reduce to $n=(a,b)$ with $`a,b>0`$, ignoring null directions. Put $X=a/(2qb)$, $Y=qb+a^2/(4qb)$ and $R(h)=\sqrt{(Y-h)/(qb)}$. Within the projection the chord is
```math
L(h)=\frac1b\begin{cases}
h/a-X+R(h),&h\le a,\\
2R(h),&h\gt a.
\end{cases}
```
Indeed the abscissa lies between $X-R(h)$ and $X+R(h)$ and is at most $h/a$. Split at the support and branch boundaries for the shifted height $h+\sigma/u$, where $\sigma=1$ or $-1$ according to the normal reversal. The factor $1+uh$ in (4) becomes $1+\sigma uh$ under the same change of height. On each piece the shifted chord is $C+D/u+E\sqrt{Y-h-\sigma/u}$ or zero. The positive part switches only at roots of
```math
(u^2-TCu-TD)^2-T^2E^2((Y-h)u^2-\sigma u)=0 .
```
Check the unsquared sign on each subinterval. Where the root expression occurs, $s=\sqrt{Y-h-\sigma/u}$ makes the integral rational by $u=\sigma/(Y-h-s^2)$.

For the exact left tail, the expected number of **unordered** primitive pairs, without the supporting-line condition, is $3(AT)^2/\pi^2$ by (2) and translation averaging. On any nonempty configuration their number is at least $m-1$, with equality exactly for collinear points. Indeed their graph is connected by subdividing all segments, and a nondegenerate hull supplies a cycle. Every triangle in $P$ has doubled area at most $2q$, the area of its bounding rectangle, attained by the two base corners and the top. The rectangle bound follows by maximizing the absolute determinant in each vertex separately. Thus when $`2qT<1`$ all configurations are collinear, and equality of the distribution formula extends by continuity to $2qT=1$. When $`2qT>1`$ a homothetic contraction of the extremal triangle inside $\sqrt T P$ gives three interior points with doubled area one. They form part of an affine unimodular lattice and remain interior on an open set of positive measure. This proves the first line of (1) and strictness beyond it.

## 3. A positive right-tail integral

For an unoriented normal use $`0\le\varphi<\pi`$ and $`w=h_+-h_-`$. Write $`\delta_-(r),\delta_+(r)`$ for the distances removed from the two ends of $`[h_-,h_+]`$ to obtain the interval where $L(h)\ge r$. At $r=0$ use zero distances. The interval property follows from convexity. Set
```math
W(x,y)=w-\delta_-(x)-\delta_+(y),\qquad m=\max(x,y).
```
For $T\ge4$, let $U,V$ be independent uniforms on $`[0,1]`$. Then
```math
1-F(T)=\frac6{\pi^2 T}\int_0^\pi\int_0^{2/w}
p\,\mathbb E\left(\left[1-pW(pU/T,pV/T)\right]_+\right)\,dp\,d\varphi. \tag{6}
```

Indeed $P$ contains the disk of radius $\rho=3/5$ centered at $(0,\rho)$. On that disk $`y+qx^2\le \rho+q\rho^2+1/(4q)<q`$. By (3), absence of points implies that the shortest length $d$ satisfies
```math
p=d\sqrt T\le 2/(\sqrt3\,\rho)\lt 2,\qquad d\lt 1,\qquad r=p/T\lt \rho .
```
The reduced domain therefore has the full independent uniform shear $\xi$. After division by $\sqrt T$ the row separation is $1/p$, and the spacing within a row is $r$. Contracting $P$ toward the disk center by a factor $1-r/(2\rho)$ gives a body whose projection consists of levels with chord length at least $r$, since one can add a disk of radius $r/2$ there. These levels have width greater than $w/2$ and contain the projection midpoint. Thus $`p>2/w`$ precludes emptiness. Conversely throughout the integration range $p\le2/w\le1/\rho$ the same bounds $`d<1`$, $`r<\rho`$ hold.

Only the nearest rows on either side of the projection midpoint can meet $P$, up to null endpoints. Conditional on their normal positions their phases along the rows are independent uniform. The first is uniform by translation, and the other differs from it by the independent uniform shear modulo one. A row at height $h$ hits with probability $\min(1,L(h)/r)$, realized by $L(h)\ge rU$ or $L(h)\ge rV$ respectively. Both threshold intervals contain the midpoint. For fixed $U,V$ the lower row must be below $`h_-+\delta_-(rU)`$ and the upper row above $`h_+-\delta_+(rV)`$ to miss. Their uniform common normal offset gives the positive part in (6). The reduced density from Section 1 is $`(6/\pi^2)p\,dp\,d\varphi/T`$ after averaging the shear.

For explicit evaluation, symmetry permits doubling the first quadrant integral, with $a=\cos\varphi$, $b=\sin\varphi$, $\lambda=1/(2q)$ and
```math
H=\frac{[b-\lambda a]_+^2}{2\lambda b},\qquad
w=2a+H,\qquad f(r)=1-\sqrt{1-ar/q}.
```
Use $H=0$ at $b=0$. For $`0<r\le1/(2w)`$ the endpoint formulas are
```math
\begin{aligned}
\delta_-(r)&=a(f(r)+br),\\
\delta_+(r)&=
\begin{cases}
H+a(f(r)-br),& f(r)\ge br,\\
qb^3r^2/4,& f(r)\lt br .
\end{cases}
\end{aligned} \tag{7}
```
At $r=0$ take the continuous extension. Indeed the support levels are $-a$ and $a+H$. An endpoint chord from the base to the parabola has upper endpoint $(\pm\sqrt{1-ar/q},ar)$ and base abscissa $\pm\sqrt{1-ar/q}+br$. The positive sign is possible exactly when $f(r)\ge br$. Otherwise at the upper support both endpoints lie on the parabola and their horizontal separation is $br$. Completing the square gives the second case. A normal in the second quadrant is handled by reflection across the vertical axis, which preserves the two support labels.

Define $\Psi(v)=v-1-\log v$ for $`0<v<1`$, zero for $v\ge1$. In (6) substitute $x=pU/T$, $y=pV/T$. Since $`W>w/2`$ throughout the relevant square, the integral in $p$ is that of $`[1/p-W]_+`$ from $Tm$ to $2/w$. Equivalently,
```math
\boxed{\displaystyle
1-F(T)=\frac{6T}{\pi^2}\int_0^\pi
\int_{[0,\,1/(2w)]^2} \Psi(TmW(x,y))\,dx\,dy\,d\varphi ,
\qquad T\ge4 .} \tag{8}
```
The enlargement from $m\le2/(Tw)$ adds zero. The singularity at $m=0$ is integrable.

## 4. Evaluating the right tail

Write
```math
A_-=a(\lambda a+b),\qquad A_+=a[\lambda a-b]_+,\qquad
D_-=\lambda^2a^3/2,\qquad
D_+=\begin{cases} D_-,& b\le\lambda a,\\ b^3/(8\lambda),&b\gt \lambda a.\end{cases}
```
For $0\le r\le 2/(wT)$, (7) gives $`\delta_\pm(r)=A_\pm r+O(r^2)`$ uniformly. The expansion $`A_\pm r+D_\pm r^2+O(r^3)`$ holds outside an angular interval of length $O(1/T)$ and holds everywhere for the minus sign. Indeed $f(r)/r=\lambda a+O(r)$, and in the transition where $`b>\lambda a`$ but $f(r)\ge br$ we have $b-\lambda a=O(r)$ and $H=O(r^2)$. The derivative of $b-\lambda a$ is positive and bounded away from zero in the quadrant. Since the positive part is Lipschitz, the integrated effect of the exceptional interval on the inner integral of (6) is $O(T^{-3})$.

Put $`R=A_-U+A_+V`$, $`S=D_-U^2+D_+V^2`$. Up to that integrated error, the integral in $p$ before averaging is
```math
\begin{aligned}
\int_0^{2/w} p[1-pw+R p^2/T+S p^3/T^2]_+\,dp
={}&\frac1{6w^2}+\frac{R}{4w^4 T}\\
&+\frac1{T^2}\left(\frac{S}{5w^5}+\frac{R^2}{2w^6}\right)+O(T^{-3}).
\end{aligned}
```
To see the last term, integrate to $1/w$ first. The bracket is strictly decreasing for large $T$ and its zero is $1/w+R/(w^3 T)+O(T^{-2})$. On the extra interval the linear approximation $R/(w^2T)-w(p-1/w)$ has uniform error $O(T^{-2})$, giving the stated triangular contribution. In particular that interval makes **no** contribution to the coefficient of $T^{-2}$ in (1).

In the following table every integral is over $`0\le\varphi<\pi`$, with reflection as in Section 3.

| Integrand | Integral |
|---|---:|
| $w^{-2}$ | $17\lambda/6$ |
| $`(A_-+A_+)/w^4`$ | $6\lambda^2/5$ |
| $`(D_-+D_+)/w^5`$ | $335\lambda^3/336$ |
| $`(A_-^2+A_+^2)/w^6`$ | $275\lambda^3/504$ |
| $`A_-A_+/w^6`$ | $\lambda^3/48$ |

For verification, put $v=\tan\varphi$ in the first quadrant. Then $w/a$ is $2$ for $v\le\lambda$ and $(v+\lambda)^2/(2\lambda v)$ otherwise. The first two integrals are
```math
2\lambda\left(\tfrac14+4\int_1^\infty\frac{x^2}{(1+x)^4}\,dx\right),
\qquad
2\lambda^2\left(\tfrac18+16\int_1^\infty\frac{x^4}{(1+x)^7}\,dx\right).
```
The last three, divided by $2\lambda^3$, are $`1/32+16J_5+4J_8`$, $1/24+64J_6$ and $1/96$ respectively, where
```math
J_k=\int_1^\infty\frac{x^k}{(1+x)^{10}}\,dx
=\int_{1/2}^1 t^k(1-t)^{8-k}\,dt .
```
Using $`\mathbb E R=(A_-+A_+)/2`$, $`\mathbb E S=(D_-+D_+)/3`$ and $`\mathbb E R^2=(A_-^2+A_+^2)/3+A_-A_+/2`$ in (6) gives the second line of (1).

## 5. A compact integral for the mean and other moments

For $`0<\alpha<1`$ we compute $\mathbb E Z^{3\alpha/2}$, in particular the mean at $\alpha=2/3$. Put
```math
G_\alpha(v)=\int_v^1 t^\alpha(t-1-\log t)\,dt\quad(0\lt v\lt 1),\qquad
G_\alpha(v)=0\quad (v\ge1).
```
This elementary function has finite limit $1/((\alpha+1)^2(\alpha+2))$ at zero. In the domain of (4) at $T=4$ set $l=L(h)$, $j=L(h+1/u)$, $c=u/l$, $d=\min(4,u/j)$, interpreting division by zero as infinity. Define $B_\alpha=0$ for $u=0$ or $c\ge d$, and otherwise
```math
B_\alpha=
\left[\frac{u(l+j)t^\alpha}{\alpha}
-\frac{lj t^{\alpha+1}}{\alpha+1}
-\frac{u^2 t^{\alpha-1}}{\alpha-1}\right]_{t=c}^{d}.
```
Then
```math
\begin{aligned}
\mathbb E Z^{3\alpha/2}
={}&4^\alpha-\frac{A\alpha\,4^{\alpha+1}}{\alpha+1}
+\frac{3\alpha}{\pi^2}\int_0^{2\pi}\int_{h_-}^{h_+}
\int_0^{4L(h)}(1+uh)B_\alpha\,du\,dh\,d\varphi\\
&+\frac{6\alpha}{\pi^2}\int_0^\pi\int_{[0,\,1/(2w)]^2}
\frac{G_\alpha(4mW)}{(mW)^{\alpha+1}}\,dx\,dy\,d\varphi .
\end{aligned} \tag{9}
```
Indeed integrate $\alpha T^{\alpha-1}(1-F(T))$ to $4$ using (4), then from $4$ to infinity using (8). The first interchange is absolutely convergent since the $u$-interval and both linear factors in (4) are $O(T)$ for $T\le4$. The second has nonnegative integrands, with a singularity bounded by a constant times $m^{-\alpha-1}$ in a two-dimensional square. By (1), all positive moments of order at least $3/2$ diverge.

As a numerical check, quadrature at $\alpha=2/3$ gives about $0.5904054$ from $T\le4$ and $0.1288278$ from $`T>4`$, hence $\mathbb E Z\approx0.719233$. In the last integral one can use the two triangles $(x,y)=(m,mv),(mv,m)$ with $`0<v<1`$ and substitute $m=s^3/(2w)$ to remove the singularity at zero. Equations (4) and (6) both give $1-F(4)\approx0.02616$. These decimals are numerical checks without certified error bounds.
