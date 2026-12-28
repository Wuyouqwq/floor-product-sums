# XII. The largest gain and the row where it occurs

Use the normalization of [Part I](01-stable.md). Fix a fractional budget $u$ but allow a free choice of integer row. Define
```math
M(c,u)=\max_{k\ge0}\{\widehat F_c(k+u)-C(k)\},\qquad
\alpha=\sqrt2,\quad\beta=(\alpha-1)/2,\quad\epsilon=u-\beta .
```
We study the whole range
```math
c\downarrow0,\qquad \beta\lt u\lt 1,\qquad R=\epsilon/\sqrt c\longrightarrow\infty .
```
This includes fixed $`u>\beta`$. For bounded $R$ use the finite Pell test in [Part X](10-fraction.md), Section A. It gives each gain and hence also the maximum.

Put
```math
\begin{gathered}
r=\sqrt{a_2(c)},\quad a=r^2,\quad \nu=2/r,\quad \zeta=c/(2-c),\quad
\sigma=[1+(2-c)(u-1/r)]/2,\\
H=\sigma^2/c+(2-c)(u-1/r)^2/4,\qquad
\kappa=2\sigma/c,\qquad J=\sqrt{R/c}.
\end{gathered}
```
Thus $H=R^2+O(1)$, $\kappa=2\epsilon/c+O(1)$ and $J=o(\kappa)$. Below, $`\{x\}`$ denotes fractional part.

**Peak theorem.** Eventually at **every** maximizing row, every least-mass optimizer consists solely of copies of $r$ and $1/r$, up to zeros. For any maximizing row $k$ put
```math
X=\frac{k-\kappa}{J},\qquad Y=\frac{H-M(c,u)}R .
```
Then
```math
\boxed{\quad X^2/4\ \le\ Y\ \le\ \alpha+o(1).\quad} \tag{1}
```
In particular the leading peak is $\epsilon^2/c$ at row $k\sim2\epsilon/c$, half the last-exception location from Part X. At every fixed $u$ the separate limit sets of $X,Y$ are exactly
```math
[-2\sqrt\alpha,2\sqrt\alpha],\qquad [0,\alpha].
```
For almost every fixed $u$ their joint limit set fills the entire region (1). It also fills that region when $u$ may approach any prescribed value in $`[\beta,1]`$ from the permitted range. Some fixed budgets, for example $u=1/2$, have holes. Section 3 gives the exact criterion for all of them.

For a shift sampled uniformly on $`[h,2h]`$, $h\downarrow0$, these sharp extremal scales are much too large for a typical observation. A [probability theorem](12-law.md) gives the joint law on scales $(\epsilon/c^2)^{1/3}$ and $(\epsilon^2/c)^{1/3}$ for row error and lost gain, respectively.

## 1. Two squares, a remainder and a uniform reduction

Write $M_2$ for the largest gain over lists with $n$ entries $r$ and $\ell$ entries $1/r$. At row $k$ put
```math
\begin{gathered}
B=n(n+\ell-1)-C(k),\qquad
n_*=\frac{r(k+u)-1}{2(a-1)},\qquad p=2n+\ell,\\
\tau=r(k+u)-an-\ell=\frac a2\big(\nu(k+u)-p+\zeta\ell\big).
\end{gathered}
```
The budget is $\tau\ge0$. Completing two squares gives the identity
```math
\boxed{\quad H-B=\frac c4(k-\kappa)^2+(a-1)(n-n_*)^2+n\tau.\quad} \tag{2}
```
Indeed $B=n(r(k+u)-1)-(a-1)n^2-C(k)-n\tau$. In particular $M_2$ is attained.

For any such feasible list with $H-B=O(R)$ we have
```math
k=\kappa+O(J),\quad n\sim\alpha\epsilon/c,\quad
\tau=O(\sqrt c),\quad \ell=O(\sqrt R),\quad n-n_*=-\ell/2+O(1).
```
The first three follow directly from (2). For the last two use
$`r(k+u)-an_*=cr(k+u)/2+(2-c)/2=O(1)`$.
Thus with $X=(k-\kappa)/J$ and $y=(\nu(k+u)-p)/\sqrt c$ we have
```math
y=O(1),\qquad y\ge-o(1),\qquad
\frac{H-B}R=\frac{X^2}{4}+\frac{\ell^2}{4R}+\alpha y+o(1). \tag{3}
```
Conversely at bounded $X$, any integer $p$ giving bounded nonnegative $y$ is usable with $\ell=1$ or $2$ according to parity. Then (3) holds with vanishing middle term. We call this the ordinary choice.

**Upper bound for the loss.** The pigeonhole principle gives coprime $P,q$ with
```math
1\le q\le N=\lfloor R^{1/4}/\sqrt c\rfloor=o(J),\qquad
|\Delta|=|q\nu-P|\le1/N .
```
Necessarily $q\sqrt c\ge1-o(1)$. Indeed along any subsequence with $q\sqrt c$ bounded,
```math
D=2q^2-P^2=q^2(2-\nu^2)+O(q/N)=cq^2+o(1)
```
is a nonzero integer. Among any $q$ consecutive rows near $\kappa$, the phases $\nu(k+u)$ form a translated mesh of step $1/q$ with individual errors at most $1/N$. One fractional part lies in $`[0,1/q+2/N]`$, by aiming at the first mesh point at least $1/N$ beyond zero. The ordinary choice gives $0\le H-M_2\le(\alpha+o(1))R$. This and (2) give (1) for the restricted peak.

**Why no other list wins.** Suppose a sequence of maximizing rows admitted least-mass optimizers of another type. Pass to $u\to u_0$. For $u_0=\beta$ the [first-quarter theorem](09-first.md) and its replacement proof suffice. Otherwise $`M\ge M_2\sim(u_0-\beta)^2/c`$, diverging. By Part I a maximizing row exists, and $k\to\infty$, since each fixed row has bounded scores. The diagonal estimate gives gain $O(k)$, and stability excludes $ck\ge16$. Pass to $`ck\to\lambda>0`$. The concentration argument in [Part II](02-transition.md), Section 2, gives a main value tending to $`h\in\{\sqrt2,\sqrt3,2,\sqrt5,\sqrt6,\sqrt7\}`$ with
```math
(u_0-\beta)^2\le\liminf cM\le\limsup cM
\le\lambda\left(u_0-\frac{h-1}2\right)
      -\frac{1-h^{-2}}2\,\lambda^2
\le (u_0-\beta)^2 .
```
Equality forces $h=\alpha$ and $\lambda=2(u_0-\beta)$.

There are $m\sim k/\alpha$ exact copies of $r$. For the remaining entries let $`E=\sum(ry_i-f_c(ry_i))`$. The total defect at mass $T\le k+u$ satisfies
```math
ma+m(m-1)(a-2)+2mE
\le T^2-2(C(k)+M)\le (1+2u)k+u^2-2M .
```
The first two terms on the left and the entire right side are both $(\alpha+\lambda/2+o(1))k$. Hence $E=o(1)$. The replacement in [Part III](03-onset.md), Section 1, or the quantitative [two-value lemma](09-sharp.md), Section 1, forces every remaining entry of a least-mass optimizer to be $1/r$. This contradicts the supposed failure. It proves $M=M_2$ throughout the stated limit regime. This argument uses none of the ordinary-floor computer-assisted classifications.

## 2. Resonances and the two marginal limit sets

We keep the approximation $P,q,\Delta$ from Section 1. If $Y$ has a positive limit we may pass to
```math
q\sqrt c\to\sqrt D,\quad D=2q^2-P^2\ge1\ \text{fixed},\quad
J\Delta\to t\in\mathbb R,\qquad
Pu+\Delta(\kappa+u)\to w\pmod1 . \tag{4}
```
Indeed $q\sqrt c\to\infty$ would give $Y\to0$ by the mesh bound. If $`J|\Delta|\to\infty`$, move from $\kappa$ by at most $`1/|\Delta|`$ so $Pu+\Delta(k+u)$ crosses an integer. Among rows in the residue class making that integer cancel $Pk$ modulo $q$, take the nearest row on the nonnegative side. It is $`O(1/|\Delta|+q)=o(J)`$ from $\kappa$ with $`0\le q\sqrt c\,y\le q|\Delta|=o(1)`$. This too gives zero loss in the limit.

Write $A=\alpha/\sqrt D$. For $t\ne0$ the limiting loss is exactly
```math
\min_{x\in\mathbb R}\left(\frac{x^2}4+A\{w+tx\}\right), \tag{5}
```
and every limit of the row coordinate minimizes this expression. For $`t=0,\ 0<w<1`$ the same conclusion holds. Indeed
```math
q\sqrt c\,y=Pk-qp+Pu+\Delta(\kappa+u)+J\Delta X . \tag{6}
```
Every nonnegative limiting residue is at least $`\{w+tx\}`$, so (3) gives the lower bound, also at a discontinuity. When $w+tx$ is nonintegral choose $k$ in the required class modulo $q$ within $q=o(J)$ of $\kappa+Jx$. Equation (6) then permits the ordinary choice attaining this limit. For $t\ne0$ approach each jump from the side with residue tending to zero. In all cases of (4), even $w=t=0$, the mesh gives $Y\le A+o(1)$.

**Tuning the phase for fixed $u$.** Use the infinitely many positive solutions
```math
P+\alpha q=(1+\alpha)^{2i+1},\qquad
\nu_0=P/q,\qquad c_0=\frac{2}{2q^2+1}.
```
Here $`\nu(c_0)=\nu_0`$, $D=1$. A subscript zero denotes evaluation at $c_0$. Start at $`\nu=\nu_0+t/(qJ_0)`$ and vary by $O(1/(q\kappa_0))$. All these shifts satisfy $c/c_0\to1$ and $J\Delta\to t$. The derivative of $Pu+\Delta(\kappa+u)$ with respect to $\nu$ is asymptotic to $q\kappa_0$, since $`|d\kappa/d\nu|=O(\epsilon/c^2)`$ and $`\nu-\nu_0=o(c_0)`$. Thus every desired $w$ can be imposed.

With $t=0$ we obtain $X\to0$ and every limiting loss $\alpha w$, $`0<w<1`$. For any $`0<x_0<2\sqrt\alpha`$, take $`t>0`$ sufficiently small and $w=1-tx_0$. For $`|x|<x_0`$ the expression in (5) is at least $`\alpha(1-tx_0)-\alpha^2t^2>x_0^2/4`$. At $x_0$ the residue vanishes, at $-x_0$ it is positive, and larger absolute coordinates cost strictly more. The unique minimizer is $x_0$. Reflecting $t$ changes its sign. Taking closures by diagonal sequences proves both marginal statements and the entire lower boundary $Y=X^2/4$.

## 3. The exact joint limit set at fixed budget

For each $D\ge1$ define $\mathcal T_D(u)$ as the set of limits on the circle of $Pu\bmod 1$ along
```math
P,q\gt 0,\quad \gcd(P,q)=1,\quad 2q^2-P^2=D,\quad q\to\infty .
```
An empty set is allowed. For a given positive loss only finitely many norms can enter the following criterion.

**Joint criterion.** Fix $`\beta<u<1`$. Besides the lower boundary of (1), a point $`(x_0,y_0)`$ with $`x_0^2/4<y_0\le\alpha`$ occurs if and only if at least one of the following conditions holds.
```math
\begin{aligned}
&\sqrt{y_0}+|x_0|/2\le\sqrt\alpha , \tag{7}\\
&\text{For some }1\le D\le 2/y_0^2,\qquad
      b\sqrt D\,\epsilon\bmod1\in\mathcal T_D(u),\qquad
      b=-\frac{x_0}{2\sqrt{y_0-x_0^2/4}} . \tag{8}
\end{aligned}
```
Each admitted point can be obtained with all maximizing rows on the chosen subsequence converging to the same normalized location.

**Ordinary residues.** Suppose $x_0\ne0$, as the vertical axis was settled above. In (5), an interior point of a smooth branch can minimize only if $t=-x_0/(2A)$. Reflect $x_0,t$ together to assume $`x_0>0`$. The neighboring residue zeros on the right and left are
```math
x_+=x_0/2+2y_0/x_0,\qquad x_-=x_+-2A/x_0 .
```
In particular the left zero must satisfy $`x_-\le-2\sqrt{y_0}`$. This is equivalent to $`\sqrt{y_0}+x_0/2\le\sqrt A`$, hence implies (7). Conversely take $`D=1,\ t=-x_0/(2\alpha)`$, $`w=(y_0+x_0^2/4)/\alpha`$ when (7) is strict. Then $`0<w<1`$ and the two zeros lie strictly outside $`[-2\sqrt{y_0},2\sqrt{y_0}]`$. Inside this interval the expression (5) is $`y_0+(x-x_0)^2/4`$. This gives the unique desired minimizer by Section 2. Equality in (7) follows by taking limits.

**Approach to a residue zero.** It remains to analyze $t=w=0$ in (4). Put
```math
\theta=q\zeta\sqrt R\to0,\qquad
b_c=-\frac{J\Delta}{\theta},\qquad
d_c=\frac{m_c-Pu-\Delta(\kappa+u)}{\theta},
```
where $m_c$ is a nearest integer. By (6)
```math
q\sqrt c\,y=m-\theta(d_c+b_c X),\qquad m=Pk-qp+m_c\in\mathbb Z. \tag{9}
```
At a maximizing row we may pass to a fixed $m$. Necessarily $m\ge0$ by (3), since $`\theta d_c,\theta b_c\to0`$. If $m\ge1$ then $Y\ge X^2/4+A+o(1)$. This is impossible for limiting $x_0\ne0$ since the mesh gives $Y\le A+o(1)$. Hence $m=0$ and feasibility is precisely
```math
\ell/\sqrt R\ \ge\ d_c+b_c X . \tag{10}
```
The left side is bounded. If $`|b_c|\to\infty`$, pass to a fixed sign. At a fixed point arbitrarily close to $x_0$ on the side decreasing $b_c X$, the right side of (10) tends to $-\infty$. Choose the nearest row in the residue class $m=0$, changing $X$ by $O(q/J)=o(1)$. The ordinary choice works there with $y\to0$. This contradicts $`y_0>x_0^2/4`$ on letting the point approach $x_0$. Similarly if $b_c$ stays bounded and $d_c\to-\infty$ the ordinary choice gives loss zero at the center in the limit. Divergence of $d_c$ to $+\infty$ when $b_c$ stays bounded violates (10). Thus pass to $`b_c\to b,\ d_c\to d`$ finite.

For any limiting location $x$, the best limiting loss from $m=0$ is
```math
f(x)=x^2/4+[(d+bx)_+]^2/4 . \tag{11}
```
Indeed (10) and (3) give the lower bound. Conversely use the required class modulo $q$ and the least nonnegative $\ell$ satisfying (10) and $\ell\equiv p\pmod 2$. The change due to rounding is at most $2/\sqrt R$ in $\ell/\sqrt R$. The entries fit, $n\sim\alpha\epsilon/c$, and $y=o(1)$, so (3) applies. The best overall limiting loss is $\min(A,\min_x f(x))$, by the mesh and the lower bound for $m\ge1$.

The strictly convex function (11) must attain its minimum $y_0$ at $x_0$. Set $`a_0=\sqrt{y_0-x_0^2/4}>0`$. Here $`d+bx_0=2a_0`$. Differentiation gives $`b=-x_0/(2a_0)`$ and $`d=2a_0-bx_0`$. Now
```math
\theta\,\frac{\kappa+u}J\longrightarrow\sqrt D\,\epsilon,
\qquad Pu=m_c+b_c\theta(\kappa+u)/J-\theta d_c .
```
This proves the necessity of (8).

**Realizing (8).** Choose approximations $P,q$ witnessing the required limit. Write
```math
c_0=\frac D{q^2+D/2},\qquad \nu_0=P/q,\qquad
\nu=\nu_0-\frac{b\theta_0}{qJ_0}.
```
Here and below $\theta_0$ is evaluated using this $q$. We have $c/c_0\to1$, with $b_c\to b$. At this preliminary shift $Pu+(q\nu-P)(\kappa+u)$ is an integer plus $o(1)$. Its derivative with respect to $\nu$ is asymptotic to $q\kappa_0$. An adjustment of $o(1/(q\kappa_0))$ suffices to make it that integer minus $\theta_0 d$. This preserves $b_c\to b$, because $`\theta_0\kappa_0/J_0\to\sqrt D\,\epsilon>0`$. Hence $d_c\to d$. Equations (9)–(11) apply directly to these approximations. For $`y_0<A`$ the unique minimizer is $x_0$. For $y_0=A$ first take $`(\rho x_0,\rho^2 y_0)`$ with $`0<\rho<1`$, which has exactly the same $b$, then let $\rho\uparrow1$.

For almost every $u$ the sequence $P_i u\bmod 1$ from the construction with $D=1$ (field norm $-1$) of Section 2 is equidistributed. Indeed for each nonzero integer frequency the mean square of the first $n$ exponential average on $0\le u\le1$ equals $1/n$ by orthogonality. Use summability along squares and interpolation between them, then all frequencies. Thus $\mathcal T_1(u)$ is the entire circle for almost every $u$. In contrast, for $u=1/2$, the point $(1,5/4)$ fails (7) and (8). The only possible norm is 1, all $P$ are odd, and $b\epsilon=-\epsilon/2$ is not a half-integer.

**Moving budgets.** For any prescribed limit $`u_0\in[\beta,1]`$, take fixed budgets with full limit set tending to $u_0$, one at a time. Choose a sufficiently late term for each to ensure $R\to\infty$ and convergence to the desired point. This proves the assertion for moving $u$, including both endpoints.
