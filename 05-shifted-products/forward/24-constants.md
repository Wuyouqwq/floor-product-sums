# XXIV C. Certified integrals for the number of components

This note evaluates (2) of [Part XXIV A](24-count.md) for the
two-label terms and (1) of [Part XXV C](25-two.md) for the target
$M=C(k)+2$. Write $C_{3,2}$ for the latter coefficient.
For every row the number shown is a strict lower bound on
$10^{20}$ times the constant. Adding one gives a strict upper bound.

| Constant | Lower integer |
|---|---:|
| $`C_*`$ | 762451383437272975 |
| $C_2$ | 5628742576684535 |
| $`C_*+C_2`$ | 768080126013957510 |
| $C_{3,2}$ | 176246919965992 |

Run [components.py](components.py) with assertions enabled.
It uses the interval operations of [jump_mean.py](jump_mean.py).
All decisions about the integration regions use rational arithmetic.

## 1. Four free intercepts

Use slopes $\alpha_i=(i-1)/(2i)$, and write $Y_i$ for the intercepts.
Fix $`d>e>1`$. For the pair terms $`Y_d=b_d+u^2,\ Y_e=b_e+v^2`$
and the remaining four intercepts are independent uniforms on
their intervals. For the last row take $`d=6,7,\ e=4`$,
$`Y_d=b_d+u^2,\ Y_4=5/6,\ Y_1=4\sqrt5-8`$ and the four remaining
intercepts uniform. Here $v$ is a dummy variable on $`[0,1]`$.
The change $w=u^2$ gives $`dw/\sqrt w=2\,du`$, explaining
the multiplier $`4\sqrt[4]8/\pi^2`$ in this case.

For $`a>b`$ let $`z_{ab}=(Y_b-Y_a)/(\alpha_a-\alpha_b)`$.
Testing line $i$ above both at their intersection amounts to
```math
(\alpha_a-\alpha_b)Y_i+(\alpha_b-\alpha_i)Y_a
                         +(\alpha_i-\alpha_a)Y_b\ge0 .
```
Boundary ties in these probabilities have measure zero.
Require $`Y_e>Y_d`$ throughout. To test whether $d,e$ both win,
first require every higher label $`h>d`$ and lower label $`l<e`$
above at $z_{de}$. The first time available to $d$ ignoring
the middle labels is $`\max(0,\max_h z_{hd})`$ and the last time
for $e$ is $`\min_l z_{el}`$. Thus for $`e<i<d`$ require
$`Y_i\ge Y_d`$ and line $i$ above at every $`z_{hd},z_{el}`$.
These conditions are necessary and sufficient by comparing slopes.
For adjacency replace those middle conditions by the single
test per $i$ at $z_{de}$. The difference of the two volumes
gives the separated-pair event.

In the last row we need both pairs $d,4$ and $4,1$ separated.
Label 1 wins eventually. To impose adjacency of $4,1$ require
all other lower labels above at $z_{41}$. Then the last time
for 4 is precisely $z_{41}$ and one keeps only $l=1$ in the
preceding tests. Inclusion-exclusion in the two adjacency events
proves the four-term formula in the script.

## 2. Rational endpoints and the error allowance

Set $P=10^{72}$. Round all $b_i$, interval lengths and the two
special intercepts down to multiples of $1/P$. The code stores
them multiplied by $P$. The error in any intercept, coupling the
uniform variables by common quantiles, is at most $2/P$.
The upper integration endpoints in $u,v$ move by at most
$P^{-1/2}$. After multiplying the slopes by 840 the tests above
have integer coefficients of modulus at most 420. Each change of
decision on the common domain is confined to a strip where the old
linear test has modulus at most $2520/P$. When a free intercept
occurs, conditioning on the others bounds this probability by
$3\cdot5040/P$ since each length exceeds $1/3$. Otherwise the
test has a nonzero integer coefficient of $u^2$ or $v^2$, so
its affected length in that variable is below $72/\sqrt P$.
These alternatives cover all comparisons, including the test
involving three fixed lines in the special case.

There are fewer than 30 comparisons in any event, all integration
sides are at most one, each multiplier is below 2 and fewer than
50 weighted terms are used in any output. Thus $10^{-28}$ is
a conservative absolute bound for this replacement in every
reported integral. The script adds it before rounding. The same
argument bounds any singleton event of equality by measure zero.

## 3. Polynomial volume from the vertices

For fixed $s=P u^2,t=P v^2$, let $x$ denote the four free
intercepts multiplied by $P$. The tests are of the form
$`a_j x+R_j(s,t)\ge0`$, with affine $R_j$. Include the four
interval bounds. For any four independent active normals let
$A$ be their row matrix, $`D=|\det A|`$, $N=D A^{-1}$.
The candidate vertex is $`x_*=-NR/D`$, and its inward edge
directions in a simple polytope can be taken as the columns
$n_i$ of $N$. For $g=(1,37,37^2,37^3)$, put $`c_i=g\cdot n_i`$.
All used $c_i\ne0$ are checked. The contribution of this vertex
to the volume, before dividing by the product of the four stored
lengths, is
```math
\frac{(\sum_i c_i R_i)^4}{24D\prod_i c_i}.
                                                  \tag{1}
```

For a proof, integrate $\exp(\lambda g\cdot x)$ by the divergence
theorem in the direction $g$. On each facet use the tangential
projection of $g$ and repeat. In dimension $m$ the resulting
vertex coefficient multiplying
$`\lambda^{-m}\exp(\lambda g\cdot x_*)`$ is
```math
\frac{(-1)^m |\det(n_1,\ldots,n_m)|}
     {\prod_j g\cdot n_j}.
```
Indeed the face opposite direction $n_i$ has outward unit normal
$\nu_i$ with $`\nu_i\cdot n_i<0`$. The face determinant is the
full determinant in absolute value divided by $`-\nu_i\cdot n_i`$.
The coefficients combine by
$`\sum_i (g\cdot\nu_i)(g\cdot n_i)/(\nu_i\cdot n_i)=|g|^2`$,
the dual-basis identity. This proves the formula by induction
starting with a point. Taking the constant coefficient in
$\lambda$ and using $`|\det N|=D^3`$ proves (1).

For nonsimple vertices relax the inequalities by adding successive
distinct positive powers of a common infinitesimal to their
right-hand slacks. A nonselected row has slack with its own power
and terms from the four selected rows. Hence no extra row is
tight for sufficiently small positive perturbations at fixed
parameters. If the unperturbed slack is identically zero, its
first nonzero perturbation coefficient decides whether the basis
is used. Otherwise clip to the corresponding affine half-plane
in $(s,t)$, ignoring boundaries of area zero. Rows independent of
$x$ are applied directly to this parameter polygon. The perturbed
polytopes stay bounded and converge in volume by bounded convergence.
The same limit in the finite vertex sum justifies the rule in all
degenerate cases.

## 4. Exact integration on each polygon

The polygon is oriented counterclockwise. For an edge
$v^2=a+b u^2$ use the integral in $v$ from 0 to the edge,
then integrate from the ending $u$ to the starting $u$.
Vertical edges vanish. This is vertical slicing, since upper
edges point left. For the fourth power in (1), the inner integral
at the upper endpoint is
```math
\sqrt{a+b u^2}
\sum_{j=0}^4\binom4j
   \frac{h^j}{2j+1}(f+g_0u^2)^{4-j}(a+b u^2)^j
```
where $`f+g_0u^2+h v^2=\sum c_i R_i/P`$.
For $`F_j=\int u^{2j}\sqrt{a+b u^2}\,du`$ and $b\ne0$ use
```math
(2j+2)b F_j=u^{2j-1}(a+b u^2)^{3/2}-(2j-1)aF_{j-1},
\quad
2 F_0=u\sqrt{a+b u^2}+a\int\frac{du}{\sqrt{a+b u^2}} .
```
On $`[l,r]`$ the last integral is $`2/\sqrt{|b|}`$ times
$\operatorname{artanh}$ for positive $b$, or $\arctan$ for
negative $b$, at
```math
\frac{\sqrt{|b|}(r-l)}
     {\sqrt{a+b r^2}+\sqrt{a+b l^2}} .
```
This follows by differentiation and equality at $r=l$.
The script checks positivity at both endpoints for all nonconstant
edges. Constant edges use monomials directly. Half-angle reduction
places every series argument below $1/2$, and the interval
operations bound the Taylor remainder as in [Part XX C](20-mean.md).
For $\pi$ use $16\arctan(1/5)-4\arctan(1/239)$, verified by
the tangent addition formula. No floating point decisions are used.
