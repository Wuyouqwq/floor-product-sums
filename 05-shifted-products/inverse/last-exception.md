# How far can the last exception move?

Write $k_0(c)$ for the first integer such that the [two-jump formula](stable-formula.md) holds on **every** interval $`[k,k+1)`$ with $k\ge k_0(c)$. Let

```math
\alpha=\sqrt2,\qquad L=6-2\alpha,\qquad X=L/c,\qquad
R=\sqrt X,\qquad Z(c)=\frac{X-k_0(c)}{R}.
```

The [last-competitor theorem](stability/stability-window.md) describes the smallest possible additive shortfall from $X$. Here we determine the opposite extreme and the whole limiting distribution. The first-order prediction $X$ can miss by almost $2.15\sqrt X$ rows.

**Theorem.** As $c\downarrow0$, the set of subsequential limits of $Z(c)$ is exactly

```math
\boxed{\displaystyle
\left[0,\frac{1+2\sqrt2}{\sqrt{6-2\sqrt2}}\right]
=[0,2.1497256437\ldots].}
```

In particular $ck_0(c)\to L$, and no error $o(c^{-1/2})$ in $k_0(c)=L/c+O(c^{-1/2})$ is possible. Under logarithmic averaging of $X$, the limit law is continuous. With $b=\alpha L/4$ and $A=1/\sqrt L$, its distribution function satisfies

```math
\mathcal F(H)= bH^2/2 \qquad (0\le H\le A).
```

Section 4 gives an explicit integral for the rest of the distribution. No randomness in the original extremum is assumed.

## 1. From the last winning row to a thin triangle

For $k=X+O(R)$ and $c$ sufficiently small, a strict improvement over the stable value for at least one $`u\in[0,1)`$ is equivalent to the existence of integers $n,\ell\ge0$ with

```math
nq+\ell/q\lt k+1,\qquad n(n+\ell-1)\ge C(k)+3,
\qquad q=\sqrt{(2-c)/(1-c)},\quad C(k)=\binom k2. \tag{1}
```

Indeed the two-value reduction in the [last-competitor theorem](stability/stability-window.md) applies here. Along any sequence of strict improvements in this window, $ck\to L$ and the normalized loss tends to $3$, hence $u\to1$. Equivalently, in the inequality below one can weaken $+3$ to $+1$ and replace $k+1$ by $k+u$. The same estimates then force $1-u=O(1/R)$. The stable term already includes both extra points since $`4\sqrt{a_5}-8\to4\sqrt5-8<1`$. Conversely a list satisfying (1) beats the stable value for some $`u<1`$. The stable lower bound is always attainable in these large rows.

Put $w=2n+\ell-1$ and $\tau=c/(2-c)$. Condition (1) becomes

```math
w^2-\alpha^2(k-\tfrac12)^2\ge \tfrac{23}{2}+(\ell-1)^2,\qquad
w+1\lt 2(k+1)/q+\tau\ell. \tag{2}
```

Indeed $4n(n+\ell-1)=w^2-(\ell-1)^2$. We require $w+1-\ell$ to be even and nonnegative. For a winning pair $`w>0`$. Set

```math
s=w-\alpha(k-\tfrac12),\qquad x=(X-k)/R,\qquad y=Rs .
```

The expansion $2/q=\alpha(1-c/4+O(c^2))$ and $3\alpha/2-1=b$ give

```math
0\lt s\lt bx/R+\tau\ell+O(1/X).
```

Here and below the estimates are uniform for bounded $x$. Since $\ell\le w+1$ and the cost bounds $w=O(X)$, the first inequality in (2) gives $(\ell-1)^2=O(R+\ell+1)$. Thus $\ell=O(\sqrt R)$ and

```math
0\lt y\lt bx+O(R^{-1/2}). \tag{3}
```

For the converse, whenever $y$ and $bx-y$ are bounded below by a fixed positive number and $x$ is bounded, take $\ell=0$ or $1$ according to parity. Then $w^2-\alpha^2(k-\tfrac12)^2$ grows at least as a positive multiple of $R$ and the cost inequality holds strictly. So every point a fixed distance inside the triangle gives a genuine failure. Replacing $+3$ by $+1$ changes only the positive constant in (2). Replacing $k+1$ by $k+u$ additionally subtracts $2(1-u)/q$ in the bound for $s$, proving the assertion above.

For clarity, the following three objects are different. A row satisfying (1) always witnesses a failure. A region containing only such candidates does not by itself certify global optimality. It is the last-competitor theorem that excludes other failures in the window and all failures at $k\ge X$ for sufficiently small $c$.

## 2. A periodic family of lattices

Define the area-one lattice map

```math
\mathcal L_R(i,j)=
\left(-\frac{i+j/\alpha}{2R},\ R(j-\alpha i)\right).
```

Taking $i=k-1/2$, $j=w$ gives

```math
(R-1/(2R),0)+\mathcal L_R(i,j)
=\left(x-\frac{s}{2\alpha R},y\right).
```

The change in $x$ for bounded $y$ is $O(R^{-2})$. It is harmless both in (3) and in the strict interior test. Let $p=1+\alpha$ and $U=p^2=3+2\alpha$. The integer change

```math
(i,j)\longmapsto(3i+2j,4i+3j)
```

has determinant one, preserves $(\mathbb Z-1/2)\times\mathbb Z$, and gives the same image if $R$ is replaced by $UR$. Thus the shape of the lattice repeats exactly.

Introduce coordinates $(r,v)$ by

```math
r=x/A-y/(bA),\qquad v=y/(bA).
```

The open triangle $`0<y<bx`$, $`x<H`$ becomes $`r,v>0`$, $`r+v<H/A`$. Its area scale is $1/(bA^2)=2\alpha$. Write

```math
R=U^m t,\qquad t=t_*z,\qquad t_* = Abp,\qquad 1\le z\lt U .
```

In these coordinates the integer directions $(-2,-3)$ and $(-1,-1)$ form a basis with images

```math
D=(p/z+z/p,-z/p),\qquad B_0=(1/z-z,z).
```

For $`1\le z<p`$ put $B=B_0$ and for $`p\le z<U`$ put $B=D+B_0$. In either case write

```math
D=(a,-e),\qquad B=(-g,d).
```

The coefficients are

| Range | $a$ | $e$ | $g$ | $d$ |
|:---|:---|:---|:---|:---|
| $`1\le z<p`$ | $p/z+z/p$ | $z/p$ | $z-1/z$ | $z$ |
| $`p\le z<U`$ | $p/z+z/p$ | $z/p$ | $(1-1/p)z-(1+p)/z$ | $(1-1/p)z$ |

Direct substitution gives $`a>e`$, $`d>g`$, $`a>g\ge0`$, $`d>e>0`$ and $ad-eg=2\alpha$ throughout the indicated half-open ranges.

## 3. The first point in a translated lattice

In any translate of this lattice, consider a point $(r,v)$ of smallest $r+v$ in the **open** positive quadrant. It exists, since $D+B$ has both coordinates positive and bounded triangles contain only finitely many lattice points. Subtracting $D$, $B$ or $D+B$ shows that it must belong to

```math
\mathcal D_z=(0,a]\times(0,d]\ \setminus\
\bigl((a-g,a]\times(d-e,d]\bigr). \tag{4}
```

Conversely every point in (4) is the first point of its translate. Indeed, suppose subtracting $mD+nB$ lowers the sum. If one coefficient is nonpositive, the other must be positive, and the vector being subtracted has first coordinate at least $a$ or second coordinate at least $d$. With both positive, $`m>n`$ gives first coordinate at least $a$, and $`n>m`$ gives second coordinate at least $d$. If $`m=n>0`$, the missing rectangle in (4) precludes subtraction. A tie between different points is impossible because the two original coordinate sums have irrational ratio $p$. This also proves that (4) is a fundamental region.

The greatest possible $r+v$ is

```math
M(z)=\max(a+d-e,a+d-g)
=\begin{cases}
\max\{p/z+z,\ (1+p)/z+z/p\}, &1\le z\lt p,\\
\max\{p/z+(1-1/p)z,\ U/z+z/p\},&p\le z\lt U.
\end{cases}
```

Each expression inside the maxima is convex on its interval. Checking the endpoints gives $\sup_z M(z)=1+2\alpha$, reached at $z=1$. Thus the triangle of height $A(1+2\alpha)+\epsilon$ contains a strict interior point of every translate, for every phase.

This assertion is uniform for the actual moving lattice. Otherwise take a sequence of failures of the assertion, extracting a convergent phase $`z\in[1,U]`$ and a convergent translation modulo the original lattice basis. The endpoint $U$ has the same lattice as $1$. A strict point of the limiting translate persists under these perturbations and has a fixed positive margin in the triangle. By Section 1 it supplies an actual failure, a contradiction. Consequently the last failure is at distance $O(R)$ from $X$ and

```math
\limsup_{c\downarrow0}Z(c)\le A(1+2\alpha).
```

The shift from the last failure to $k_0$ changes the normalized distance by $1/R$. To see that the bound is sharp we next show that every open set of phases and translates occurs with positive logarithmic frequency.

## 4. An explicit law for the fluctuations

In a full cycle $`t_*^2 U^{2m}\le X<t_*^2 U^{2m+2}`$, sample $X$ with probability element $dX/(2X\log U)$. Then $z$ has element $dz/(z\log U)$. In the original $(i,j)$ basis, reducing the translate modulo the lattice gives

```math
(-1/2,0)-\frac{X-1/2}{U^m}(1,\alpha)\pmod{\mathbb Z^2}.
```

This follows by inverting $\mathcal L_t$ at $(R-1/(2R),0)$. In the limit $m\to\infty$ the translation is uniform on the two-dimensional torus, independently of $z$. Indeed each nonconstant Fourier character $(h,j)$ contributes an oscillatory factor with phase proportional to $`(h+\alpha j)t_*^2 U^m z^2`$, and $h+\alpha j\ne0$. Integration by parts gives convergence to zero for smooth weights in $z$. Uniform approximation by trigonometric polynomials in the torus variables and smooth functions in $z$ proves the claim for continuous test functions.

For a uniform translate the first point is uniform by area in (4), whose area is $2\alpha$. The translations putting any point on the sides of a given bounded triangle have measure zero for each phase. Thus (3) and the strict interior converse give convergence of the distribution for the actual $Z(c)$ too. Explicitly, with $x_+=\max(x,0)$, put

```math
J(h;a,d)=\frac{h_+^2-(h-a)_+^2-(h-d)_+^2+(h-a-d)_+^2}{2}.
```

This is the area of the part of the $a$ by $d$ rectangle below $r+v=h$. Subtract the upper corner of (4) to obtain

```math
\boxed{\displaystyle
\mathcal F(H)=\frac{1}{2\alpha\log U}
\int_1^U
\left[
J(H/A;a,d)-J(H/A-a+g-d+e;g,e)
\right]\frac{dz}{z}.}
```

Averages over $`X\in[X_0,Y]`$ with density proportional to $1/X$ have the same limit as $Y\to\infty$, for any fixed $`X_0>L`$. This follows by averaging complete cycles, with at most two partial cycles of bounded logarithmic length.

For $0\le H\le A$, the first rectangle contains the whole triangle and its missing corner does not meet the interior, since $a,d,a-g+d-e\ge1$. Hence $\mathcal F(H)=bH^2/2$. For any nonempty open subinterval of $(0,A(1+2\alpha))$, a positive-area part of (4) has its scaled sum in that interval for phases near $z=1$. This proves full support, the matching lower bound on the limsup, and the theorem.

There is a different power at the upper endpoint. Write $`H_*=A(1+2\alpha)`$. As $\varepsilon\downarrow0$,

```math
1-\mathcal F(H_*-A\varepsilon)
\sim\frac{\varepsilon^3}{18\alpha\log U}.
```

Indeed only phases close to $1$ or $U$ contribute. At logarithmic distance $t$ from either endpoint the larger corner sum is $1+2\alpha-3t+O(t^2)$ and the other corner stays a fixed distance below. The contributing cap is a single triangle of area $(\varepsilon-3t+O(t^2))_+^2/2$. Integrating both caps gives the stated constant.

## Reading the two extremes together

On sequences that approach the continuous prediction most closely, the [additive upper-limit formula](stability/stability-window.md) gives

```math
\liminf_{c\downarrow0}(X-k_0(c))=\frac{61-35\sqrt2}{L}-1
=2.626757375\ldots .
```

At the opposite extreme the shortfall grows like $`H_*\sqrt X`$ along a subsequence. These are compatible because the drift is one-sided. See the [exact integer search](cert/pair_witness.md) for evaluating the last two-value witness, and [the step sizes](sharp/monotone-start.md) for the gaps between consecutive attained values of $k_0$.
