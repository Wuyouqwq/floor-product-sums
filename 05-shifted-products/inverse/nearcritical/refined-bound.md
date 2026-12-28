# The optimal additive shift in a uniform stability bound

Put

```math
L=6-2\sqrt2,\qquad \Gamma=(35\sqrt2-49)/4,\qquad
A_*=\frac{4(3-\Gamma)}{L}=3.626757375\ldots .
```

**Theorem.** For every $`0<c\le1/65`$ and every integer $k$,

```math
c(k+A_*)\ge L\quad\Longrightarrow\quad
\widehat F_c(k+u)=C(k)+P_c(u)\quad(0\le u\lt 1).
```

Thus $`k_0(c)\le\lceil L/c-A_*\rceil`$. No larger additive constant works
even on an arbitrarily short interval $`0<c\le c_0`$, since the
[last-competitor theorem](../stability/stability-window.md) gives
$`\limsup_{c\downarrow0}(k_0(c)-L/c)=1-A_*`$.

In particular

```math
\boxed{k_0(1/65)=203.}
```

The upper bound gives 203. For $k=202$, take 141 copies of
$s=\sqrt{129}/8$ and four reciprocals. Their cost is
$`18445/(8\sqrt{129})<203`$ and their score is $141\cdot144=C(202)+3$,
whereas $P_c\le2$ by [the tail theorem](../stable-formula.md).

## 1. Retaining the integer number of low entries

By [the uniform bound](sharp-uniform-bound.md) it suffices to consider
$`c(k+A_*)\ge L>ck`$. In particular $k\ge203$. Write

```math
a=a_2(c)=\frac{2-c}{1-c},\quad s=\sqrt a,\quad
\beta=\frac{c}{2-c},\quad p=2/s,\quad K=k+1 .
```

We have $`s<1.42`$, $\beta\le1/129$ and $`\beta K<1.61`$.
Use the minimum-sum maximizer, weights and blocks of Sections 1–2 of
[the uniform bound](sharp-uniform-bound.md), now with $\tau=c$.
After deleting $n$ ones, let $m=k-n$, $B$ be the remaining score,
$Z\le m+u$ the mass, $S$ the low mass and $N$ the number of low entries.
The strong blocks have mass $G=Z-2S$, of which $G_2$ pairs high
endpoints with product $a$. Mixed blocks pair highs with lows.

We claim that $D=Z^2-2B$ satisfies

```math
\begin{aligned}
D&\ge D_*(Z)-7\mathbf1_{\{Z\lt 100\}},\\
D_*(Z)&=\beta Z^2+pZ+\min_{j\in\mathbb Z_{\ge0}}
 \left[\frac{j^2}{s^2}-(p+2\beta Z)\frac{j}{s}\right]. \tag{1}
\end{aligned}
```

Two refinements are needed. The coefficient on strong pairs increases
from $\beta-\beta^2/2$ to $\beta$, and the minimization over low mass
retains a lattice of spacing $1/s$.

**Strong blocks.** In the corrected diagonal identity of the uniform
proof let $\phi(x)=(1-c)x+c/x$. For disjoint type-two blocks each
ordinary cross product $v\ge a/2$ has relative loss at least $\beta$.
Indeed, for $`a/2\le v<a`$ this follows from $1-1/v\ge1-2/a=\beta$,
and for $v\ge a$ from $c(1-1/v)\ge\beta$. Thus a shortfall requires
both blocks to have a small endpoint $`x<a/2`$. Call such type-two blocks
extreme. Their other endpoint $y$ exceeds two.

The uniform proof gives average loss at least $\beta-\beta^2/2$
for every strong pair except overlapping type-two blocks. If $H=G-G_2$
and $J$ is the mass of extreme blocks, the total shortfall for the
nonexceptional pairs is at most

```math
G\beta^2(H+J)\lt 0.013(H+J)
```

when $`H+J>0`$, and zero otherwise. Here we count both orders.
For overlapping type-two blocks the same linear calculation as in the
uniform proof starts at $c(1-1/a)=\beta$. Per unit mass of the first
block its shortfall is at most

```math
\frac{c(x+y)(x+y+2s)}{2a^2}(x+y-2s)
\lt 0.034(x+y-2s)
```

when $`x+y>2s`$, and zero otherwise. This uses $x+y\le a+1$.
The type-two diagonal surplus over $p$ is
$(1-\beta)(x+y-2s)/2$. After the overlap charge an extreme block
still has surplus greater than $`0.46(3-2s)>0.07`$ per mass.
For other strong blocks outside type two the surplus is at least
$`(1-2c)(\sqrt3-s)>0.30`$. These reserves cover the shortfall above,
leaving at least $H/5$ in addition to the strong contribution
$\beta G^2+pG$.

**Mixed blocks.** The strong-mixed contribution remains at least
$2\beta GS$. For a mixed edge of weight $\lambda$ with high $x$ and
low $y$, the diagonal supplies $\lambda\phi(x)$. If $`x<s`$, then
$xy=1$, and the extra loss on crossing type-two blocks supplies at
least $G_2\lambda(1-c)(1-x/s)$ as proved in Section 2 of the uniform
bound.

Suppose $G_2\ge3$. Together these contributions give at least

```math
\lambda\left[p+\tfrac12|1/y-s|\right].
```

For $`x<s`$ this follows because $p-\phi(x)\le(1-c)(s-x)$ and
$`(1-c)(3/s-1)>1/2`$. For $x\ge s$, $\phi(x)-p\ge(1-2c)(x-s)$.
If $1/y\ge s$ then $x\ge1/y$. Otherwise $`xy>1`$ forces $x\ge a/y$,
so $`x-s>a-s\ge s-1\ge s-1/y`$. Summing over mixed edges gives
$`pS+|N-sS|/2`$, since the incident weights at each low sum to $y$.

Adding the low-low loss $S^2$ gives

```math
D\ge\beta Z^2+pZ+S^2-(p+2\beta Z)S+\tfrac12|N-sS|.
```

For $`\theta=\{sS\}`$ the linear interpolation of this quadratic in
$S$ between adjacent multiples of $1/s$ exceeds it by exactly
$`\theta(1-\theta)/s^2\le |N-sS|/2`$. This proves (1) in this case.

If $`G_2<3`$, use $\phi(x)\ge1$ and the reserve $H/5\ge(G-3)/5$.
Then

```math
D\ge\beta Z^2+pZ+S^2-(2p-1+2\beta Z+2/5)S+(Z-3)/5 .
```

For $Z\ge100$ the last three terms together are positive, since
the coefficient in parentheses is less than $5.46$. For $`Z<100`$
discard the reserve instead. The last terms become
$S^2-(2p-1+2\beta Z)S\ge-7$. Taking $j=0$ in (1) suffices in both cases.

## 2. Solving the lattice bound

If the remaining entries would earn $m$ points against a unit anchor,
the stable upper bound follows directly by the definition of $P_c$.
Otherwise the score above $C(k)$ is at most $\Delta=B-C(m)-n$.
We show $`\Delta<3`$ always, and $`\Delta<1`$ for $`u<39/40`$.

For $`Z<3`$ the claim follows from $2B\le Z^2$ and
$m(m-1)+2n\ge2k-2$. For $Z\ge3$ define

```math
R_j(Z)=(5-p)Z-4-2k-\beta Z^2-j^2/s^2+(p+2\beta Z)j/s .
```

Equation (1) gives

```math
2\Delta\le\max_j R_j(Z)+7\mathbf1_{\{Z\lt 100\}}
 -(m+1-Z)(m+Z-4). \tag{2}
```

Each $R_j$ has derivative at least $`5-p-2\beta K>1/3`$ on $`[0,K]`$.
It remains to prove $`\max_j R_j(K)<6`$. Indeed, for $`Z<100`$ the
decrease from $K\ge204$ more than absorbs the error seven and gives
$`2\Delta<2`$. For $Z\ge100$ the last product in (2) is nonnegative,
and if $`u<39/40`$ it exceeds $`195/40>4`$.

Put $r=\sqrt2$, $\ell=3-r$ and

```math
\alpha=A_*-1-\ell=\frac{19}{2\ell}-\frac{7r}{2}
=1.0409709\ldots .
```

Then $`K\ge K_*=\ell/\beta-\alpha`$ and
$`1.57<\ell-\alpha\beta\le\beta K<1.61`$. The nearest integer to
$1+s\beta K$ is three. Therefore

```math
\max_j R_j(K)=R_3(K)
=(3-p+3p\beta)K-\beta K^2-\tfrac72+\tfrac32\beta.
```

The right side decreases in $`K\ge K_*`$ at fixed $\beta$. At $`K_*`$
it becomes, using $(r-p)/\beta=2/(r+p)$,

```math
(\ell-\alpha\beta)
 \left(\alpha+3p+\frac2{r+p}\right)-\tfrac72+\tfrac32\beta
\lt 6+\beta\left(\tfrac32-\frac{19\alpha}{2\ell}\right)\lt 6 .
```

Here $3p+2/(r+p)$ increases with $`p<r`$, giving the bound
$\alpha+7r/2=19/(2\ell)$ for the parenthesis. This proves both
claims about $\Delta$.

Finally, when $u\ge39/40$, the stable tail $(s,s,a_3(c)/s)$ has
gain two and excess mass
$`4s-1/s-4\le113/(2\sqrt{129})-4<39/40`$.
For smaller $u$ the baseline already suffices to dominate $\Delta$.
The stable lower bound follows by padding the witnesses of integer
mass at most eight. This proves the theorem, including equality in
the hypothesis.
