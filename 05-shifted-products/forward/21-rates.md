# XXI D. Best, typical and worst errors in the jump maxima

Use the three winning words of [the ordinary phase optimization](21-max.md).
Write $`d_1,\ldots,d_r`$ for a winning word, $`\lambda_*`$ for its
maximizing parameter, and $`C_*`$ for its value. The row index is $k$,
and $n=k+1$. For $d$ in the word put
```math
\alpha_d=\sqrt d,\qquad b_d=\frac{d-1}{2d}\sqrt d,\qquad
\alpha_d(c)=d/z_d=\alpha_d-cb_d+O(c^2).
```
Here $z_d^2=(d-c)/(1-c)$. The expansions are analytic at zero.

## 1. Three distinct exponents

Let $G(c)$ be the difference between $`C_*`$ and the supremum over
rows of the ordinary record functional, using the actual marks
$P/\alpha_d(c)-k$ in $(0,1)$ and the macroscopic heights at
$\lambda=kc$. At a tie one may use the better ordered limit.
For $`I_X=[1/X,2/X]`$ write $`\mu_X(A)=X|A\cap I_X|`$ for relative
Lebesgue measure. Define
```math
a=\frac1{r+1},\qquad b=\frac1{r+1/2},\qquad d_*=\frac1{r-1/2}.
```

**Theorem.** As $X\to\infty$,
```math
\sup_{c\in I_X}G(c)=X^{-a+o(1)},\qquad
\inf_{c\in I_X}G(c)=X^{-d_*+o(1)} .
\tag{1}
```
For each sufficiently small fixed $`\eta>0`$, outside a set of relative
measure $O(X^{-\sigma})$ for some $`\sigma=\sigma(\eta)>0`$,
```math
X^{-b-\eta}\le G(c)\le X^{-b+\eta}.
\tag{2}
```
In particular $G(t2^{-j})=2^{-jb+o(j)}$ for almost every $`t\in[1,2]`$,
by Borel–Cantelli. These are exponent statements. The use of Schmidt's
theorem below gives no effective cutoff.

| Weights | Active roots | Worst exponent | Typical exponent | Best exponent |
|---|---|---:|---:|---:|
| $L$ | $7,6,5,3,2$ | $1/6$ | $2/11$ | $2/9$ |
| $A$ | $6,5,3,2$ | $1/5$ | $2/9$ | $2/7$ |
| $B$ | $3,2$ | $1/3$ | $2/5$ | $2/3$ |

Put $h=r+1/2$. For $\epsilon=X^{-s}$ the tails have the
following orders throughout the gaps between the three exponents.
```math
\begin{aligned}
\mu_X\{G\gt \epsilon\}&\asymp(X\epsilon^h)^{-1}
                               &&(a\lt s\lt b),\\
\mu_X\{G\lt \epsilon\}&\sim K X\epsilon^h
                               &&(b\lt s\lt d_*).
\end{aligned} \tag{3}
```
The same statements hold with any fixed positive factor in
$\epsilon$. Section 7 gives $`K>0`$ explicitly. In particular,
near the worst and best endpoints the logarithmic probability
exponents tend to $a/2$ and $`d_*`$, respectively.

At the typical scale, both $X^bG$ and $1/(X^bG)$ are tight.
More precisely for each sufficiently large fixed $T$,
```math
\mu_X\{X^b G\gt T\}\asymp T^{-h},\qquad
\mu_X\{X^b G\lt 1/T\}\asymp T^{-h}
```
for all sufficiently large $X$ depending on $T$, with comparison
constants independent of $T$. For the second probability, the
liminf and limsup as $X\to\infty$ both equal
$K T^{-h}+O(T^{-2h})$ as $T\to\infty$.

## 2. What is needed from the phase problem

Use $`\|\cdot\|_{\mathbb T^r}`$ for maximum distance of the coordinates
to integers. Define the two-sided geometric error
```math
D(c)=\inf_{n\ge2}\max\bigl(
|(n-1)c-\lambda_*|^2,\ \|n\alpha(c)\|_{\mathbb T^r}\bigr).
```
For the other direction choose a fixed vector $v$ with
$`v_{d_i}=(r+1-i)\sqrt{d_i}`$ and a small fixed $`\rho>0`$, say $.01$.
A **separated hit** at scale $\epsilon$ means that there exist
$n\ge2$ and $p\in\mathbb Z^r$ with
```math
|(n-1)c-\lambda_*|\le\sqrt\epsilon,\qquad
|n\alpha(c)-p-\epsilon v|_\infty\le\rho\epsilon.
\tag{4}
```
The proof below gives the lower bounds even for $D$ and supplies
the upper bounds by separated hits.

Indeed $D(c)\ll G(c)$, and a separated hit gives $G(c)\ll\epsilon$.
To see the first assertion, the spacing $1/\alpha_d(c)$ is at least
$1/\sqrt d$, so all word exclusions in the ordinary optimization
still hold. A near maximizer has the winning word, $\lambda$ near
$`\lambda_*`$ and all its marks near one. Write
$`y_i=x_{i+1}-x_i`$ for $`i<r`$ and $`y_r=1-x_r`$.
Relative to the endpoint increments $t_i(\lambda)$, the first
increment loses $`\sum_i y_i`$, and increment $i+1$ gains $y_i$.
By the strict marginal inequalities in that optimization and the
strictly negative second derivative at $`\lambda_*`$, the deficit
is comparable, with uniform positive constants, to
```math
(\lambda-\lambda_*)^2+\sum_i y_i .
```
Now $`1-x_i=(n\alpha_{d_i}(c)-p_{d_i})/\alpha_{d_i}(c)`$.
Conversely (4) places the marks in the correct order with their
successive separations and final clearance comparable to $\epsilon$.
No other positive mark intervenes, by the strict spacing and
omission inequalities at the winning parameter.

For transfer to an integer statistic it suffices for the exponents that its
normalized deficit is at least a positive constant times $D(c)$
minus $O(\sqrt c)$, and at most $O(\epsilon+\sqrt c)$ at the
separated hits used here, provided $\epsilon\gg\sqrt c$ with ratio
tending to infinity. Under these conditions the exponents in
(1)–(2) and the two-sided orders in (3) transfer for $r=5,4$.
For $r=2$ this works for the worst and typical conclusions and
for the tails at scales $\epsilon/\sqrt c\to\infty$. The exponent
$2/3$ in that row belongs to the ordinary phase problem, since
the integer error can dominate it. The constant $K$ requires a
matching first-order expansion for the integer problem as well.

## 3. Arithmetic and covering facts

Write $`\alpha=(\sqrt{d_i})_i`$ and $`\mathbf b=(b_{d_i})_i`$.
In vector subscripts use the order of the winning word.
The numbers $`1,\alpha_1,\ldots,\alpha_r`$ are rationally independent
by the multiquadratic sign changes. The parameter $`\lambda_*`$ is
algebraic. Indeed the derivative specifying it is a nonzero
algebraic function of the parameter with algebraic coefficients.
After clearing denominators, its minimal polynomial has a nonzero
constant term as a polynomial in the function value. At a zero of
the derivative that constant term vanishes.

We use [Schmidt's subspace theorem in the form of Part XI, Section 4](11-counting.md).
A first consequence is the dual bound
```math
\|q\cdot\alpha\|_{\mathbb T}
     \gg_\delta |q|_\infty^{-r-\delta}
\qquad(0\ne q\in\mathbb Z^r,\ \delta\gt 0). \tag{5}
```
For completeness take the form $q\cdot\alpha-p$ and complete it by
coordinate forms. If (5) fails, the product inequality confines the
exceptional integer vectors to finitely many proper rational
subspaces. On each such space the first form is still nonzero on
every nonzero rational vector. Complete its restriction to a basis
of forms there and repeat in smaller dimension, using a fixed
integral lattice basis. This ends in dimension one.

Take the invertible algebraic coordinate change
```math
\ell(z)=z_1/\mathbf b_1,\qquad
\pi_i(z)=z_i-\mathbf b_i\ell(z)\quad(2\le i\le r).
```
For $z=n\alpha-p-\tau\mathbf b$ with $\tau=0$ or $`\lambda_*`$ and
$`|z|_\infty=O(1)`$, for all sufficiently large $`|n|`$ we have
```math
|n|\,|\ell(z)|\prod_{i=2}^r|\pi_i(z)|
            \ge |n|^{-\delta} . \tag{6}
```
For $\tau=0$ use the independent forms $n,\ell,\pi_i$ in the
variables $(n,p)$. For the translated case use variables $(u,n,p)$
with $u=1$, take the additional form $u$, and replace the translation
by $`u\lambda_*\mathbf b`$. The forms are independent by triangularity.
A rational relation holding on an infinite exceptional subsequence,
divided by $n$, would give a relation between $1$ and the $\alpha_i$.
Their independence forces all coefficients except possibly that
of $u$ to vanish, and $u=1$ then rules out the relation.
In particular no independence hypothesis involving $`\lambda_*`$
is needed.

Here is the needed fixed-dimensional form of Minkowski's second
theorem. In Euclidean coordinates the successive minima $\nu_i$
of a full-rank lattice $\mathcal L$ satisfy
$\prod\nu_i\asymp\det\mathcal L$. The lower bound follows from
the volume of a parallelepiped of independent short vectors.
For the upper bound, project orthogonally along a shortest vector
of length $\nu_1$. It is primitive, so the projected lattice has
determinant $\det\mathcal L/\nu_1$, by completing to a lattice basis.
Each nonzero projected vector lifts with last component at most
$\nu_1/2$ in absolute value along the deleted direction. Hence its
length before lifting is at least $`\sqrt3\,\nu_1/2`$. Independent
short vectors in the projection thus lift with lengths increased
by at most a constant factor, and together with the first vector
prove the upper bound by induction. The largest minimum bounds the
covering radius up to a dimensional factor by rounding coordinates
in independent short vectors. Also
$`\nu_i(\mathcal L)\nu_{m+1-i}(\mathcal L^*)\ge1`$ by integral pairings
and dimension, where $m$ is the dimension. Applying the product
bound to both lattices shows that each such product is $O(1)$.

* If some translate of the box $`|n|\le M`$,
  $`|n\gamma-p|_\infty\le\epsilon`$ misses all integer points,
  with $M$ large, then
  $`\displaystyle 0<|q|_\infty\ll1/\epsilon,\qquad \|q\cdot\gamma\|_{\mathbb T}\ll1/M . \qquad\text{(7)}`$
  Indeed scale these coordinates by $1/M,1/\epsilon$.
  A short dual vector has coordinates
  $(M(k-q\cdot\gamma),\epsilon q)$ with integral $k,q$.
* In dimension $r+1$, if a scaled lattice has determinant
  $\asymp V^{-1}$, $V\ge X^\xi$ for fixed $`\xi>0`$, and
  $\nu_1^{r+1}\ge V^{-1}X^{-o(1)}$, then its covering radius
  is $O(X^{-\chi})$ for some $`\chi>0`$. This follows from
  $`\nu_{r+1}\ll V^{-1}\nu_1^{-r}`$. Thus fixed bounded Jordan
  measurable sets with positive volume contain asymptotically their
  volume divided by $\det\mathcal L$ points, uniformly in translation.
  Indeed the Voronoi cells have volume $\det\mathcal L$ and radius
  $O(X^{-\chi})$. An upper bound for any set follows by enlarging
  it by this radius before dividing its volume by $\det\mathcal L$.

## 4. Typical parameters

All probability estimates use $\mu_X$. Take
$\epsilon=X^{-s}$ with $`0<s<1`$ fixed. If $D(c)\le\epsilon$, then
$n\asymp X$ and $`z=n\alpha-p-\lambda_*\mathbf b`$ satisfies
```math
|\ell(z)|\ll\sqrt\epsilon,\qquad
|\pi_i(z)|\ll\epsilon . \tag{8}
```
This uses $n\alpha(c)=n\alpha-nc\mathbf b+O(1/X)$.
For two distinct candidate integers the difference satisfies (8)
with translation zero. This difference must tend to infinity in
absolute value, since a nonzero fixed multiple of $\alpha$ cannot
be integral. By (6) consecutive candidates are separated by at least
$\epsilon^{-(r-1/2)}X^{-o(1)}$. For each candidate $n$ the admissible
$c$ occupy length $O(\epsilon/X)$ by the first coordinate and its
derivative of order $X$. Hence
```math
\mu_X\{D\le\epsilon\}
\ll \epsilon+X^{1+o(1)}\epsilon^{r+1/2}. \tag{9}
```
This proves the small-deficit side of (2).

For the other direction put $Q=1/\epsilon$, $M=X\sqrt\epsilon$,
and take $`s<b`$. Failure of (4) implies failure of a translated
box with radii a small constant times $M,\epsilon$, centered at
$`n=1+\lambda_*/c`$ and $n\alpha(c)-p=\epsilon v$.
By (7) some nonzero $q$ satisfies
```math
|q|_\infty\ll Q,\qquad
\|q\cdot\alpha(c)\|_{\mathbb T}\ll\sqrt Q/X .
```
Let $`R_q=|q\cdot\mathbf b|`$. Taylor's formula has remainder
$O(Q/X^2)=o(\sqrt Q/X)$. Thus
$`\|q\cdot\alpha\|_{\mathbb T}\ll(R_q+\sqrt Q)/X`$.
By (5), $R_q\gg XQ^{-r-o(1)}\gg\sqrt Q$ with a power saving.
In a dyadic range $R_q\asymp R$, the points $q\cdot\alpha\bmod1$
are $Q^{-r-o(1)}$-separated by (5), so there are
$O(RQ^{r+o(1)}/X)$ candidates. For each, the derivative in $c$
has magnitude $\asymp R$, and its total variation over $I_X$
is $O(Q/X)=o(1)$ for the function $q\cdot\alpha(c)$.
Thus its bad set has relative length $O(\sqrt Q/R)$.
Summing over the ranges,
```math
\mu_X\{\text{no separated hit at }\epsilon\}
\ll Q^{r+1/2+o(1)}/X . \tag{10}
```
This proves (2), with a power saving on both sides.

## 5. The worst parameters and the detuning obstruction

If $`s<a`$, the same necessary condition
$Q^{-r-o(1)}\ll (R_q+\sqrt Q)/X\ll Q/X$ is impossible.
This proves the uniform upper estimate.

Conversely fix $s=a+\eta$ with $`\eta>0`$ small and put $Q=X^s$.
We first choose integers $q,p$ so that every $q_i/Q$ lies within
$.01$ of one and
```math
q\cdot\alpha-p\in(1.49,1.51)\,(Q/X)\sum_i\mathbf b_i .
```
Scale the lattice coordinates $q,q\cdot\alpha-p$ by $1/Q,X/Q$,
respectively. Here $V=Q^{r+1}/X$ grows by a power.
A shortest vector of length $\nu_1\le1$ has $q\ne0$, and (5)
gives $\nu_1^{r+1}\ge V^{-1}X^{-o(1)}$. The covering consequence
in Section 3 gives the required point in this fixed open box.

The decreasing function $g(c)=q\cdot\alpha(c)-p$ has derivative
of magnitude $\asymp Q$ and a zero $c_0\in(1.4/X,1.6/X)$.
On a centered interval of radius $\delta/(X\sqrt Q)$ for a small
fixed $`\delta>0`$, we have $`|g(c)|\ll\delta\sqrt Q/X`$.
The function $`\lambda_*g(c)/c`$ has derivative of magnitude
$\asymp QX$ of constant sign there. It traverses order $\sqrt Q$
periods, so on a fixed positive fraction of this interval its
distance to the integers is at least $1/3$.

On that set $D(c)\gg1/Q$. Otherwise, for a sufficiently small
constant $`\kappa>0`$ a candidate at error $\kappa/Q$ would have
```math
|n-\lambda_*/c|\ll1+X\sqrt{\kappa/Q},\qquad
\|ng(c)\|_{\mathbb T}\le |q|_1\kappa/Q\ll\kappa .
```
But $`|ng(c)-\lambda_*g(c)/c|\ll o(1)+\delta\sqrt\kappa`$,
a contradiction. This obstruction allows phase errors on either
side of each integer. Together with the uniform upper estimate
it proves the supremum assertion in (1). The constructed set has
relative measure $\gg Q^{-1/2}$. Section 8 packs many disjoint
copies of this construction.

## 6. The best parameters

Applying (6) with the translation $`\lambda_*`$ directly to (8)
gives $X\epsilon^{r-1/2}\ge X^{-o(1)}$. In particular no error
$X^{-s}$ is possible for $`d_*<s<1`$.

For attainability put $`\epsilon=X^{-d_*+\eta}`$ with small fixed
$`\eta>0`$. Scale the lattice of coordinates
```math
n,\qquad \ell(n\alpha-p),\qquad
(\pi_i(n\alpha-p))_{i=2}^r
```
by $1/X,1/\sqrt\epsilon,1/\epsilon$ respectively.
Here $V=X\epsilon^{r-1/2}$ grows by a power.
A shortest vector of length at most one has $n\ne0$ with
$`|n|\to\infty`$. The homogeneous form of (6) gives
$\nu_1^{r+1}\ge V^{-1}X^{-o(1)}$. Therefore the covering radius
tends to zero. Target the point corresponding to
$`n=(2/3)\lambda_*X`$ and $`n\alpha-p=\lambda_*\mathbf b+\epsilon v`$
in these scaled coordinates. An integer vector reaches it with
scaled errors $o(1)$. Put
```math
\tau=\ell(n\alpha-p-\lambda_*\mathbf b-\epsilon v),\qquad
c=(\lambda_*+\tau)/n .
```
Then $\tau=o(\sqrt\epsilon)$, $c=(1.5+o(1))/X$ and
$n\alpha(c)-p=\epsilon v+o(\epsilon)$ because $1/X=o(\epsilon)$.
This proves (4). It also holds on an interval of radius a small
constant times $\epsilon/X$ about that $c$. These intervals give
the infimum statement in (1).

## 7. The small-deficit tail and its leading constant

Let $\epsilon$ be a fixed positive multiple of $X^{-s}$,
$`b\le s<d_*`$. Put
```math
A_0=-f_D''(\lambda_*)/2\gt 0,\qquad
\beta_i=P_1-P_{i+1}\quad(i\lt r),\qquad \beta_r=P_1
```
using $P_i$ for the marginal derivatives called $p_i$ in Section 3 of
[the optimization](21-max.md). The positive constant in (3) is
```math
K=\frac{(\log 2)\,\sqrt\pi\,\prod_i\sqrt{d_i}}
         {\sqrt{A_0}\,\Gamma(r+3/2)\prod_i\beta_i} . \tag{11}
```

**Counting rows with multiplicity.** Let $N(c)$ count rows with
ordinary deficit below $\epsilon$. Then
```math
\int N\,d\mu_X\sim K X\epsilon^h. \tag{12}
```
To verify this, use Section 6's scaled lattice, translated by
$`\lambda_*\mathbf b`$. For an integer pair $(n,p)$ put
```math
z=n\alpha-p-\lambda_*\mathbf b,\quad x=n/X,\quad
u=\ell(z)/\sqrt\epsilon,\quad v_i=\pi_i(z)/\epsilon\quad(i\ge2),
\qquad v_1=0 .
```
Here $v$ is a variable of integration, independent of the fixed
target in (4). The covolume in $`(x,u,v_2,\ldots,v_r)`$ is
$1/(\mathbf b_1 V)$, where $V=X\epsilon^{r-1/2}$.
For the continuous parameter introduce
$`t=(nc-\lambda_*-\ell(z))/\epsilon`$. Then
$`d\mu_X=\epsilon\,dt/x`$ on the window. All these variables are
bounded for counted rows, and $x$ stays bounded away from zero.
Uniformly on such boxes,
```math
n\alpha(c)-p=\epsilon(v-\mathbf b t)+o(\epsilon),\qquad
((n-1)c-\lambda_*)/\sqrt\epsilon=u+o(1).
```
The first approximation uses $X^{-1}=o(\epsilon)$.

In the limiting variables put
$`w_i=(v_i-\mathbf b_i t)/\sqrt{d_i}`$,
$`Y_i=w_i-w_{i+1}`$ for $`i<r`$ and $`Y_r=w_r`$.
The limiting conditions for a counted row are
```math
\lambda_*/2\lt x\lt \lambda_*,\qquad
Y_i\gt 0,\qquad A_0 u^2+\sum_i\beta_iY_i\lt 1 .
```
Indeed $w_i$ gives $(1-x_i)/\epsilon$ to leading order, and the
deficit expansion in Section 2 has this quadratic and linear part.
These conditions are also sufficient away from the boundaries,
since all limiting increments are positive and the excluded
families have strictly negative available height. The boundary sets
have measure zero. Each near-maximal row uses a unique integer
vector $p$, by the endpoint localization. The translated lattice
counting statement of Section 3 therefore turns the sum and
$t$-integral into the corresponding volume integral. This also
follows directly by surrounding each point by its Voronoi cell
and using bounded convergence off the boundaries.

The absolute Jacobian from $`(t,v_2,\ldots,v_r)`$ to $Y$ is
$`\mathbf b_1/\prod_i\sqrt{d_i}`$. Integrating $dx/x$ gives $\log2$,
and the remaining simplex integral is
```math
\frac1{r!\prod_i\beta_i}
\int_{-1/\sqrt{A_0}}^{1/\sqrt{A_0}}(1-A_0u^2)^r\,du .
```
This gives (11)–(12). Restricting to any small open box inside the
limiting region still gives order $X\epsilon^h$. In particular a
box around the separated target (4), with its scale reduced by a
small fixed factor, suffices for the matching lower order.

**Overlapping rows.** Write
```math
B=X\sqrt\epsilon,\qquad W=X\epsilon^r=V\sqrt\epsilon .
```
Suppose two distinct candidate rows occur for a common $c$.
Their index difference $`j>0`$ is $O(B)$. Write $j\asymp H$
dyadically and $z'=j\alpha-p'$ for their difference vector.
Then $`|\ell(z')|\ll H/X+\epsilon`$ and
$`|\pi_i(z')|\ll\epsilon`$. Cases with $H\le X\epsilon$ are
impossible by (6), since $X\epsilon^{r+1}$ tends to zero by a
power. For $`H>X\epsilon`$ the number of possible $j$ is at most
```math
X^{o(1)}W(H/B)^2. \tag{13}
```
Indeed, applying (6) to differences gives separation at least
$X^{1-o(1)}/(H\epsilon^{r-1})$, and applying it to a single $j$
absorbs the additive one. The integer vector $p'$ is unique.
For fixed $j$, the condition
$`|j\alpha(c)-p'|_\infty\ll\epsilon`$ confines $c$ to an interval
of length $O(\epsilon/H)$. Hence the first index $n$ is confined
to length $O(B+X^2\epsilon/H)=O(B^2/H)$.
By the separation argument of Section 4 its number of possibilities
is at most
```math
1+X^{o(1)}W B/H. \tag{14}
```
Summing (13) times (14) gives $O(X^{o(1)}(W+W^2))$ pairs.
Each pair occupies relative measure $O(\epsilon)$ by the condition
on a single row. If $`s>b`$, this contributes $o(X\epsilon^h)$,
since $(W+W^2)/V=\sqrt\epsilon+X\epsilon^h$ tends to zero by a power.
This proves the second line of (3).

At $s=b$, $W$ grows by a power. Scale the homogeneous lattice
as in Section 6 with first coordinate $n/B$ in place of $n/X$.
It has covolume $\asymp W^{-1}$ and covering radius
$O(X^{-2\chi})$ for some $`\chi>0`$, by the very same use of (6).
The count (14) is therefore $O(WB/H)$ by covering its box with
unit boxes, or by the cell bound of Section 3.
For $H/B\ge X^{-\chi}$, (13) improves to $O(W(H/B)^2)$ because
both the first and second sides of its box are $O(H/B)$ and the
other sides are bounded. For smaller $H/B$ the factor $X^{o(1)}$
is absorbed in the geometric sum. The number of pairs is now
$O(W^2)$, with an absolute comparison constant for each fixed
winning word. Thus
```math
\int N\,d\mu_X-O((X\epsilon^h)^2)
        \le\mu_X\{G\lt \epsilon\}\le\int N\,d\mu_X .
```
This proves the stated typical-scale bound at $\epsilon=X^{-b}/T$.
The pair bound applies also to any fixed box of separated hits.

## 8. The large-deficit tail

Fix $`a<s\le b`$ and let $Q$ be any fixed positive multiple of
$X^s$. Write $V=Q^{r+1}/X$, which grows by a power of $X$.
We will count the resonances both for the transference test (7)
and for the elementary Dirichlet bound. In both applications we
need only pairs $(q,p)$ satisfying
```math
0\lt |q|_\infty\ll Q,\qquad
|q\cdot\alpha(c)-p|\ll Q^{-r}+\sqrt Q/X
      \quad\text{for some }c\in I_X .
```
Write $`R_q=|q\cdot\mathbf b|`$. The needed weighted count is
```math
\sum_{R_q\le\delta Q}1/R_q\ll \delta V/Q \tag{15}
```
for each fixed $`\delta>0`$, when $X$ is sufficiently large.
The implied constant is independent of $\delta$ and of the fixed
multiplier in $Q$.

**Proof of (15).** For $`|q|_\infty\ll Q`$ and
$`|q\cdot\alpha-p|\ll Q/X`$ one has
```math
R_q |q\cdot\alpha-p|\ \ge\ X^{-o(1)}Q^{1-r} \tag{16}
```
when $q\ne0$. Indeed, use the subspace theorem with the two
independent forms $q\cdot\alpha-p,q\cdot\mathbf b$ and $r-1$
coordinate forms completing a basis. In a proper exceptional
rational subspace of dimension $m\le r$, the restriction argument
of (5) gives $`|q\cdot\alpha-p|\gg Q^{1-m-o(1)}`$ since this linear
form never vanishes on a nonzero rational vector. This excludes
the subspace because $Q/X=o(Q^{1-r})$ by a power saving.
The argument applies to differences as well.

For the candidate pairs,
```math
|q\cdot\alpha-p|\ll (R_q+XQ^{-r}+\sqrt Q)/X .
```
Since $XQ^{-r}=Q/V$ and $V\ll Q^{1/2}$, (16) implies
```math
R_q\ge Q V^{-1/2}X^{-o(1)}\gg XQ^{-r}+\sqrt Q
```
with a power saving. Thus for $R_q\asymp R$ the last-coordinate
bound is $O(R/X)$. The number of pairs in this range is
$O(X^{o(1)} V(R/Q)^2)$. Indeed (16) on differences separates their
last coordinates by $\gg X^{-o(1)} Q^{1-r}/R$. If $q$ is identical
then $p$ is identical, and (16) on one pair absorbs the additive
one.

For $R/Q\ge X^{-\chi}$, this count improves to $O(V(R/Q)^2)$.
Use the lattice of Section 5 with coordinates $q/Q$ and
$X(q\cdot\alpha-p)/Q$, taking $`\chi>0`$ small enough that its
covering radius is $O(X^{-2\chi})$. In the scaled box, the two
independent coordinates $q\cdot\mathbf b/Q$ and
$X(q\cdot\alpha-p)/Q$ range over intervals of length $O(R/Q)$.
All other coordinates remain bounded. The cell bound of Section 3
gives the claim. After dividing by $R$, summing these estimates for
$R\ll\delta Q$ costs $O(\delta V/Q)$, and the smaller ranges cost
$o(V/Q)$. This proves (15).

**Upper bound.** For the resonances in the failed covering test in
Section 4 each relative length is $O(\sqrt Q/R_q)$. Taking $\delta$
large in (15) gives $O(V/\sqrt Q)$ in total. A hit at scale $1/Q$
gives $G\le C/Q$, so take $Q$ a sufficiently large constant times
$1/\epsilon$.

**Lower bound.** For every $c$ in the middle half of $I_X$, the
pigeonhole principle applied to $q\cdot\alpha(c)$ modulo one for
$`q\in\{0,\ldots,\lfloor Q\rfloor\}^r`$ gives
```math
0\lt |q|_\infty\le Q,\qquad |q\cdot\alpha(c)-p|\ll Q^{-r}.
```
Each candidate covers relative measure $O(XQ^{-r}/R_q)$ since
the derivative has magnitude $\asymp R_q$. By (15), those with
$R_q\le\delta Q$ cover at most $O(\delta)$ of the window. Fix
$`\delta>0`$ small enough that a positive fraction remains. The
remaining candidates have actual zeros $c_0$ of
$g(c)=q\cdot\alpha(c)-p$ within $O(Q^{-r-1})$ of each covered
parameter, by the derivative estimate. These zeros lie well inside
$I_X$ because $Q^{-r-1}=1/(XV)$. Consequently we can choose
$\gg V$ disjoint intervals of radius $C Q^{-r-1}$ about such zeros.
Indeed take a maximal disjoint family of these equal intervals,
whose triples cover the original union.

In each selected interval repeat Section 5's argument on a centered
interval of radius $\delta'/(X\sqrt Q)$ for a small fixed $\delta'$.
The sign of the derivative does not matter. These intervals fit
when $V/\sqrt Q$ is small, which holds for $`s<b`$ or for $s=b$
with a sufficiently small multiplier in $Q$. On a positive fraction
of each, $D(c)\ge c_1/Q$ with $`c_1>0`$ independent of that multiplier.
Thus $`G>\epsilon`$ on relative measure $\gg V/\sqrt Q$ upon choosing
$Q$ a sufficiently small constant times $1/\epsilon$. As
$V/\sqrt Q=Q^{r+1/2}/X$, this proves the first line of (3) and
the remaining typical-scale claim.

## 9. The integer maxima and their moments

Define the signed error
```math
E_w(c)=C_*-\sqrt c\,\max_{k\ge0} N_{w,c}(k)
```
for [the actual counts](20-hits.md). For $w=L,A$ all assertions
(1)–(3) hold **with $E_w$ in place of $G$**, including the constant
$K$ and the typical-scale tail estimates. In particular $E_w$
is positive for all sufficiently small shifts. For $w=B$ the
supremum in (1), (2) and the same two tail laws hold wherever
$`s<1/2`$, including the typical scale. For this weight the signed
error can be negative, as proved in [Part XXI E](21-large.md).

To prove these statements, first use [Part XXI C, (2) and (6)](21-local.md)
to obtain $E_w\gg D(c)-O(\sqrt c)$ in the sense
$`E_w\ge c_0 D(c)-C_0\sqrt c`$ for fixed $`c_0,C_0>0`$.
This follows by choosing the maximizing row and bounding
$`|1-x_i|`$ by the sum of the gaps and the last clearance in that
formula. The leading maximum theorem places this row in the required
neighborhood. Conversely (4) gives the separated upper estimate of
Section 2 whenever $\epsilon/\sqrt c\to\infty$. All such hits are
separated on the scale of the rise of a column. Thus the upper
and lower estimates of Sections 4 through 6 and 8 carry over.
The small-error probability in Section 7 uses one additional fact.
For a counted row $`E_{\rm row}<\epsilon`$, all the variables in its
scaled boxes are bounded by Part XXI C. Any limit has $Y_i\ge0$
including the last clearance, since an overshoot is at most
$O(\sqrt c(\epsilon+\sqrt c))$. On compact subsets of $`Y_i>0`$
the gaps and clearance are much larger than $\sqrt c$. Hence
the record formula is exact up to $O(\sqrt c)$ in normalized
count, and the scaled deficit converges there to
$`A_0u^2+\sum_i\beta_iY_i`$. The faces $Y_i=0$ have volume zero.
This proves (12) with the same constant by the same volume argument.
The overlap estimates used only the bounding boxes and apply without
change. Since $`d_*<1/2`$ at $r=5,4$, the lower bound from (6)
also implies strict positivity uniformly for both these weights.

Finally for each fixed real $p$, for $Y=G$ or $`Y=E_L,E_A`$ with the
corresponding word, one has
```math
\lim_{X\to\infty}
\frac{\log\int Y(c)^p\,d\mu_X(c)}{\log X}
=\max\{-bp,\ -a(p+1/2),\ -d_*(p+1)\}.
```
The lower bounds follow from typical values and the appropriate
tail in (3) with $s$ tending to its endpoint. For the upper bound
partition $-\log Y/\log X$ into intervals of small fixed length
within the range of (1), using (3) at interior endpoints and
probability at most one across the typical exponent. The two
resulting affine exponents take their maxima at $`a,b,d_*`$.
Let the mesh decrease to zero. This proves the logarithmic
moment formula, including $p=\pm h$.
