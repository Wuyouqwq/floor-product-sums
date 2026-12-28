# XII C. The exact borderline moment

Use the notation and equation numbering of the [cube-root law](12-law.md), in particular $s=c/h$ uniform on $`[1,2]`$, $q=\sqrt2$, $`\epsilon=u-\beta>0`$, $L=(\epsilon^2/h)^{1/3}$ and $W=(\epsilon/h^2)^{1/3}$. Throughout $\epsilon/\sqrt h\to\infty$, with no rate assumption. By [Part XII](12-peak.md) the unrestricted peak equals $M_2$ throughout these intervals for all sufficiently small $h$.

**Theorem.** For $`Z_h=(H-M_2)/(\epsilon^2/c)^{1/3}`$ one has
```math
\boxed{\displaystyle \mathbb E Z_h^{3/2}
 =\frac{17\sqrt2}{32\pi^2}\log L+O(1).}
```
In fact, for a sufficiently large absolute $z_0$, uniformly on $z_0\le z\le\sqrt L$,
```math
\boxed{\displaystyle
 z^{3/2}\Pr(Z_h\gt z)=\frac{17\sqrt2}{24\pi^2}
 +O\left(z^{-3/2}+\frac1{\sqrt{Lz}}+
          \frac{\log^2(2R)}R\right),\qquad R=\frac{\sqrt L}{z}.}
\tag{9}
```
Thus the constant in the limiting tail remains valid along every $z\to\infty$ with $z=o(\sqrt L)$. The proof counts primitive directions and averages the translation along each short interval where that direction matters. It needs no rate of mixing.

## 1. The scaled lattice and its rows

Put
```math
D=z^{-3/2},\quad B=W/z,\quad T=L/\sqrt z,\quad
\Delta=R/T=(Lz)^{-1/2}.
```
Thus $B\sqrt h=R$, $R^2/T=D$, $1/T\le\Delta$. Use the affine lattice of covolume $D$ with points
```math
(X,Y)=\left(\frac{s^{2/3}(k-\kappa)}{W\sqrt z},\
       \frac{s^{-2/3}W}{z}\big(\nu(k+u)-p\big)\right),
       \qquad k,p\in\mathbb Z .
```
Let $`K=\{Y\ge0,\ X^2/4+qY\le1\}`$, $o=(0,1/4)$ and $K_\eta=o+(1+\eta)(K-o)$. For some absolute $C$ we have
```math
\text{hit of }K_{-C\Delta}\quad\Longrightarrow\quad Z_h\le z
\quad\Longrightarrow\quad\text{hit of }K_{C\Delta}.
\tag{10}
```

Indeed, for a list with $p=2n+\ell$ and gain $J=n(n+\ell-1)-C(k)$, (2) becomes, with $a=r^2$,
```math
\frac{s^{1/3}(H-J)}{Lz}
=\frac{X^2}{4}+\frac{s^{1/3}(a-1)(n-n_*)^2}{Lz}
+\frac{san}{2WL}
 \left(Y+s^{-2/3}\frac{Wc\,\ell}{(2-c)z}\right).
```
If the left side is at most 1, feasibility gives $k=\kappa+O(W\sqrt z)$, $`n=n_*+O(\sqrt{Lz})`$ and $n/(WL)=q/s+O(1/T)$. Also $\ell=O(1+\sqrt{Lz})$ since $`r(k+u)-an_*=(cr(k+u)+2-c)/2`$. As $Wh=\epsilon/L$, the correction inside parentheses is $O(\Delta)$. Hence $Y\ge-O(\Delta)$ and $X^2/4+qY\le1+O(\Delta)$. Conversely for bounded $(X,Y)$ with $Y\ge0$, choose $\ell=p\bmod2$ and $n=(p-\ell)/2$. This is feasible, $`k,n>0`$, and $`n-n_*=O(1)`$ since $z/W\le\sqrt h$. The left side is then $X^2/4+qY+O(\Delta)$. Convexity and the strict inequalities at $o$ give (10).

If the inner body is missed, a shortest nonzero vector of the underlying lattice has length $O(D)$. Indeed for shortest length $d$ the reduced basis bounds the covering radius by $O(D/d)$, and the body contains a fixed disk. Such a vector is primitive and cannot be vertical since a vertical vector has length at least $s^{-2/3}W/z$. Choose its sign to obtain the vector $D\lambda$, where
```math
\lambda=(s^{2/3}x,s^{-2/3}\rho),\qquad
x=b/B,\qquad \rho=W\sqrt z\,(b\nu-m),\qquad
b\gt 0,\quad \gcd(b,m)=1 .
```
Restrict to $`0<x\le A`$, $`|\rho|\le A`$ with a large fixed $A$. For large enough $z_0$ there is at most one such primitive vector at any $s$, since two independent vectors of length $O_A(D)$ have determinant below $D$.

The lattice lies on parallel lines given by
```math
\det(\lambda,(X,Y))\in F+\mathbb Z,\qquad
F=mu+(b\nu-m)(\kappa+u).
```
All lines occur since the omitted integer is $mk-bp$, and points on each have spacing $`D|\lambda|`$. For a body $J$ write $`I_\lambda(J)=\{\det(\lambda,v):v\in J\}`$. Define
```math
\Psi(\lambda)=[1-|I_\lambda(K)|]_+ ,
```
where $`|I|`$ is interval length. This Lipschitz function vanishes outside a fixed disk since $K$ contains a disk. Take $A$ large enough to include that support in the $(x,\rho)$ coordinates as well.

For a candidate direction, absence of a line meeting $K_{C\Delta}$ suffices for $`Z_h>z`$. Conversely $`Z_h>z`$ requires absence of a line meeting $K_{-C'(\Delta+D)}$ for sufficiently large fixed $C'$. Indeed such a line contains a point of the smaller body, at distance $\gg C'D$ from the complement of $K_{-C\Delta}$. The nearest lattice point along the line is within $`D|\lambda|/2`$ of it. Enlarge $z_0$ if needed. In these two line tests, the intervals $I_\lambda$ have endpoints within $O(\Delta+D)$ of those for $K$.

## 2. Averaging each primitive direction

Write
```math
f(s)=\frac{q-\nu(hs)}h,\qquad
y=\frac{qb-m}{hB}.
```
On $`[1/2,5/2]`$, $f(s)=qs/4+O(h)$ in $C^2$, so $f'$ is bounded away from zero. We have
```math
\rho=T(y-x f(s)).
```
Every candidate satisfies $b\gg1/\sqrt h$. Indeed $`1/b\ll|qb-m|\ll hb+1/(W\sqrt z)`$ by the irrational quadratic norm, and $W\sqrt h=\sqrt L$. Thus $x\gg1/R$ and $1/(Tx)\ll\Delta$. There is a unique center $s_0=f^{-1}(y/x)$ with $`|s-s_0|\ll\Delta`$. Conversely, directions with $`s_0\in[1,2]`$ satisfy the same lower bound on $b$ by the norm argument. Except for centers within $O(\Delta)$ of an endpoint, every center in $`[1,2]`$ gives the full interval $`|\rho|\le A`$, and every center outside gives none.

On the full interval use $\rho$ as parameter. Uniformly,
```math
\left|\frac{ds}{d\rho}\right|=\frac{1+O(\Delta)}{Tx f'(s_0)},
\qquad
\frac{dF}{d\rho}=T\left(\frac{2}{s_0}+O(\Delta)\right).
```
For the second identity write $`F=mu+T\rho\,(\kappa+u)/(WL)`$. The last ratio is $2/s+O(1/(WL))$ with bounded derivative in $s$, and $1/(WL)\ll\Delta$.

Consequently the contribution of this direction to $`\Pr(Z_h>z)`$ is
```math
\frac1{Tx f'(s_0)}
\left(\int_{-A}^A\Psi(s_0^{2/3}x,s_0^{-2/3}\rho)\,d\rho
      +O(\Delta+D)\right).
\tag{11}
```
To see this, divide the $\rho$ interval into full periods of $F$ and at most two end pieces of total length $O(1/T)$. Each full period has length $O(1/T)$ and its phase density, normalized to mass one, is $1+O(\Delta)$. Freeze the projected interval of $K$ at $s_0$ and any $\rho$ in the period. The two line tests differ from this frozen test only within $O(\Delta+D+1/T)$ of its endpoints modulo one, since projection endpoints are Lipschitz in $\lambda$. The fraction avoiding a fixed interval is precisely its complementary length $\Psi$ on the circle, including when the projected length exceeds one. Summation gives (11). For a center near an endpoint the crude bound $O(1/(Tx))$ suffices.

## 3. Summing the directions

The points $(x,y)$ above are primitive points of $R^{-1}\Gamma_h$ where
```math
\Gamma_h=\{(\sqrt h\,b,(qb-m)/\sqrt h):b,m\in\mathbb Z\}.
```
These unimodular lattices have uniformly bounded reduced bases by the quadratic norm argument of Section 2 of the cube-root law.

We record a weighted count. On a region $`0<x\le A`$, $y/x\in I$ with $I$ an interval in a fixed bounded set, let $G(x,y/x)$ be uniformly bounded and Lipschitz in its two arguments. Then
```math
\frac1{R^2}\sum_{\rm primitive}\frac{G(x,y/x)}{x}
=\frac6{\pi^2}\iint\frac{G(x,y/x)}{x}\,dx\,dy
+O\!\left(\frac{\log^2(2R)}R\right).
\tag{12}
```
Both sides are restricted to this region. For a dyadic shell $`v<x\le2v`$, rescale by $v$ to a bounded trapezoid. After extracting $1/v$ the weight has bounded Lipschitz norm. On the trapezoid dilated by $P=Rv$ the primitive count with that weight equals $6/\pi^2$ times its weighted area plus $O(P\log(2+P))$ for $P\gg1$. Indeed tiling with bounded fundamental parallelograms gives area error $O(P/j+1)$ for points divisible by $j$, including the variation of the weight on interior cells. Apply Möbius inversion up to $j=O(P)$, beyond which no nonzero vector is possible. The density sum $\sum\mu(j)/j^2=1/\zeta(2)=6/\pi^2$ has truncation error $O(1/P)$. The shell error after normalization is $O(\log(2+P)/R)$. Shells with $v$ below a small constant times $1/R$ contain no points and their total integral is $O(1/R)$. This proves (12).

Apply (12) to (11) using $R^2/T=D$. The weight in parentheses without its error, divided by $f'(s_0)$, is uniformly bounded and Lipschitz in $(x,y/x)$. The endpoint strips contribute $O(\Delta+\log^2(2R)/R)$ after division by $D$, by (12) with weight one. The same count controls the sum of the errors in (11). Changing variable $y=x f(s)$ in the integral gives
```math
\frac{\Pr(Z_h\gt z)}D
=\frac6{\pi^2}\int_1^2\int_0^\infty\int_{\mathbb R}
\Psi(s^{2/3}x,s^{-2/3}\rho)\,d\rho\,dx\,ds
+O\!\left(D+\Delta+\frac{\log^2(2R)}R\right).
```
The map $(x,\rho)\mapsto\lambda$ preserves area. Integrating radially on the half-plane $`\lambda_1>0`$ gives exactly the width integral of Section 4,
```math
\frac6{\pi^2}\int_{\lambda_1\gt 0}\Psi(\lambda)\,d\lambda
=\frac1{\pi^2}\int_0^\pi w(\theta)^{-2}\,d\theta
=\frac{17\sqrt2}{24\pi^2}.
```
This proves (9).

The same geometry also gives the deterministic cutoff $Z_h\ll\sqrt L$. At $z=w\sqrt L$ for any fixed $`w>1`$, (10) still holds with constant depending on $w$, since $1/T=w\Delta$. For large $L$ the inner disk has an absolute radius, so a miss still requires $b\le A B=A/(w\sqrt h)$ with absolute $A$. This contradicts the absolute lower bound $b\gg1/\sqrt h$ when $w$ is a sufficiently large fixed constant.

Finally integrate $`(3/2)z^{1/2}\Pr(Z_h>z)`$. Below $z_0$ the contribution is bounded. Above $\sqrt L$ it is also bounded by the cutoff and (9) at $\sqrt L$. All three errors in (9) have bounded integrals against $dz/z$ on the stated range, using $`\int_1^\infty\log^2(2R)\,dR/R^2<\infty`$. The main term contributes $(3/2)(17\sqrt2/(24\pi^2))\log\sqrt L+O(1)$ as claimed.

## 4. The bounded remainder oscillates

Put $g=3+2q$, $`A_*=17q/(24\pi^2)`$ and
```math
C_h=\mathbb E Z_h^{3/2}-\tfrac34 A_*\log L .
```
Even for fixed $u$, the two sequences $h_j^\pm=8g^{-2j}(1\pm g^{-j/4})$ give distinct limits, with
```math
\boxed{\displaystyle \lim_j C_{h_j^-}-\lim_j C_{h_j^+}=\frac{17}{48}.}
```

First take $h_j=\eta g^{-2j}$ for fixed $`\eta>0`$. Reindex the primitive vectors of $`\Gamma_{h_j}`$ by $`m_j+qb_j=\gamma g^j`$ with $\gamma=m+qb$, $\gcd(m,b)=1$. This is a bijection by the integral unit of norm one. Their coordinates converge to
```math
X_\gamma=\frac{\sqrt\eta\,\gamma}{2q},\qquad
Y_\gamma=-\frac{\bar\gamma}{\sqrt\eta},\qquad
s_\gamma=\frac{4Y_\gamma}{qX_\gamma}=-\frac{8\bar\gamma}{\eta\gamma},
```
where $s_\gamma$ is the limiting center. Exclude for now the countable set of $\eta$ giving a center 1 or 2.

For fixed $`w>0`$ put $z=w\sqrt L$. Then $R=1/w$, $T=L^{3/4}/\sqrt w$, and (10)–(11) still apply with constants depending on $w$, since $1/T=w\Delta$. Only finitely many primitive indices are relevant, uniformly for $\eta$ near 8, because their coordinates lie in a bounded set and the basis matrices converge to invertible ones. Thus (11) gives
```math
L^{3/4}\Pr(Z_h\gt w\sqrt L)\ \longrightarrow\
Q_\eta(w)=\frac4{q\sqrt w}
\sum_{\substack{\gamma\gt 0\ \mathrm{primitive}\\1\lt s_\gamma\lt 2}}
\frac1{X_\gamma}\int_{\mathbb R}
\Psi(s_\gamma^{2/3}wX_\gamma,s_\gamma^{-2/3}\rho)\,d\rho .
```
Consequently
```math
\lim_j C_{h_j}=C_0+\frac32\int_0^\infty
w^{1/2}\left(Q_\eta(w)-A_*w^{-3/2}\mathbf1_{w\le1}\right)dw ,
```
where $C_0$ is the same integral with $Q_\eta(w)$ replaced by $`\Pr(Z>w)`$ and $\mathbf1_{w\le1}$ by $\mathbf1_{w\ge1}$. Indeed subtract $`A_*z^{-3/2}\mathbf1_{1\le z\le\sqrt L}`$ in the tail integral. For fixed large $P$, use weak convergence below $P$ and the scaled limit above $\sqrt L/P$, with the deterministic cutoff just proved. The middle range contributes $O(P^{-3/2}+(LP)^{-1/2}+\log^2(2P)/P)$ by (9). Let $P\to\infty$. The integrals converge absolutely, since (9) gives an $O(w^{-3})$ error for the limiting tail at infinity and an $O(w^{-1/2}\log^2(2/w))$ error for $Q_\eta(w)$ at zero, uniformly in $\eta$.

At $\eta=8$ the only boundary ray is $\gamma=q$, with $s_\gamma=1$ and $X_\gamma=q$. Indeed $s_\gamma=1$ requires $m=0$, and $s_\gamma=2$ would require $3m+qb=0$. The ray occurs on the side $`\eta<8`$. Hence the two one-sided limits through regular phases differ by exactly
```math
\frac{6}{q^3}\int_{\lambda_1\gt 0}\Psi(\lambda)\,d\lambda
=\frac{17}{48}.
```
Here one may pass to the limit at each fixed $w$ in the finite sum and then integrate by the uniform bounds just proved. The same one-sided limits hold along the displayed $h_j^\pm$ for fixed $u$. The center of this ray is then at distance asymptotic to $g^{-j/4}$ from 1, larger than the entire $`O_w(L^{-3/4})=O_w(g^{-j/2})`$ half-width. Its contribution is full for $h_j^-$ and absent for $h_j^+$. Every other ray in each finite sum has the same limit from both sides.
