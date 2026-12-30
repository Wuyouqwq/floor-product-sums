# How far away is the fourth score?

Count left endpoints $M\le X$ that admit a [four-score plateau](four-hits.md)
for **some** positive shift. Each admits only one such shift.
Let $N_4(X)$ denote the count and put $C(k)=\binom k2$,
$C(k)\lt M\le C(k+1)$. The scores relative to $M$ are $0,1,j,\ell$,
where $j$ is either 2 or 3, as determined by the higher row.

**Theorem.** With the natural logarithm,
```math
 N_4(X)=a\sqrt X-bX^{1/4}\log X+o(X^{1/4}\log X),
 \qquad a=0.02560552649\ldots,\quad b=0.00225904642\ldots .
```
Here $a=2w_6+w_7$ from the [persistent tie count](persistent-ties.md#3-a-frequency-for-every-line).
The [second term](four-hits-collisions.md) counts first exits
that supply no new score. The typical scale of $\ell$ depends
on the [degree of the shift](four-hits-shifts.md).

| Degree | Limiting fraction of these endpoints | Scale of $\ell$ |
|---:|---:|:---|
| 2 | $0.6192134141\ldots$ | $k\sim\sqrt{2M}$ |
| 3 | $0.3807865859\ldots$ | $\sqrt k\sim(2M)^{1/4}$ |

The exact distributions follow below. A [fixed fourth score](four-hits-gaps.md)
requires a different count, of order $X^{1/4}$.
The leading terms here use only elementary equidistribution.
The sharper errors and the second term use the Subspace Theorem.

## 1. The first exit

Use one of the three higher rows $(d,U,j)$ in
[the table](four-hits.md#1-three-ways-to-get-the-first-three-scores).
Write $t=(dR+U)/\sqrt d$. For $i\in\{1,2,3,5,6\}$ with $i\lt d$ put
```math
 \alpha_i=\frac{1-1/i}{2},\quad
 \delta_i=\frac{\lceil t\sqrt i\rceil}{\sqrt i}-t,\quad
 B_i=1-\frac{\sqrt{di}-i}2,\qquad
 a_i=\sqrt i(\alpha_d-\alpha_i).
```
Define $\alpha_d$ by the same formula. Write
$\lambda_* = B_1/a_1$. The limiting frequency measure of exits
to a lower label $e$ with $kc$ in $d\lambda$ is
```math
 \boxed{\displaystyle
 \sqrt{2/d}\ a_e \prod_{i\lt d,\ i\ne e}(B_i-a_i\lambda)\,d\lambda,
 \qquad 0\lt\lambda\lt\lambda_* .}                             \tag{1}
```
The indices in products run over the indicated labels only.
Multiply these measures by $\sqrt X$ to count endpoints, once
per higher row. The distinction between exits and four scores
does not affect this leading term.

Indeed the $\sqrt i\,\delta_i$ are asymptotically independent
uniform variables on $[0,1]$. The steps $\sqrt{di}$ have distinct
nontrivial squarefree parts. Disregard arbitrarily small neighborhoods
of the limiting boundary planes. For the higher row to win first,
all $\sqrt i\,\delta_i$ must be less than $B_i$, by the
[ordinary minimum test](persistent-ties.md#3-a-frequency-for-every-line).
Then each lower integer index is $p_i=\lceil t\sqrt i\rceil$.
Its baseline exceeds $M$ by order $k$ and the preceding baseline
falls short by order $k$. Likewise $k+1=p_1$, and the target is
away from the first two points in its row. Any label higher than
$d$ starts more expensive and cannot enter later by descent.

The normalized prices for bounded $\lambda=kc$ are
$t+\delta_i+\alpha_i\lambda+O(k^{-1/2})$ by the
[price expansion](record-density.md#2-which-integral-solutions-give-a-switch),
with $\delta_d=0$. Thus the first exit is to the label minimizing
$\delta_i/(\alpha_d-\alpha_i)$. The smallest $B_i/a_i$ is
$B_1/a_1$ by direct comparison. Requiring the other ratios to
exceed the winning one gives (1). The number of possible $R$
is $\sqrt{2X/d}+O(1)$. The planes we set aside have zero measure.

The integral in (1) is elementary. Summing before integrating
gives the negative derivative of $\prod_i(B_i-a_i\lambda)$
times $\sqrt{2/d}$. For reference the separate integrals are

| Higher label | $e=1$ | $e=2$ | $e=3$ | $e=5$ | $e=6$ |
|---:|---:|---:|---:|---:|---:|
| 6 | .007660419 | .003234226 | .001234484 | .000148226 | |
| 7 | .000534448 | .000370708 | .000123208 | .000016973 | .000005480 |

Row 6 counts twice. Dividing the sum in the first column of
integrals, with this multiplicity, by $a$ gives the quadratic
fraction in the theorem.

## 2. The conditional distribution

Given the exit $d\to e$ and the limiting value $\lambda$ put
```math
 v_e(\lambda)=(\sqrt d-\sqrt e)/2+(\alpha_d-\alpha_e)\lambda .
```
The joint law with (1) is obtained by the following rules. Here
$Z$ is a fresh uniform variable on $(0,1)$.
```math
 \begin{array}{c|c}
 e=1 & \ell/k\ \longrightarrow\ v_1(\lambda)\\
 e\gt1 & \ell/\sqrt k\ \longrightarrow\
              Z\sqrt{2e\,v_e(\lambda)} .
 \end{array}
```
In the first case expand $C(k+1)-M$ with $k+1=t+\delta_1$.
In the second case put $q=\lceil\sqrt e\,t\rceil$ and
```math
 D_e(S)=qS-eS(S+1)/2,\qquad
 \rho=\frac{q-e/2-\sqrt{(q-e/2)^2-2eM}}e .
```
Here $\rho$ is the smaller root of $D_e(S)=M$.
The [joint rounding proof](score-range.md#distribution-of-the-roundings)
shows that $\lceil\rho\rceil-\rho$ tends to a uniform variable
independently of all the phases in Section 1. For clarity, replace
the higher label 7 in that proof by $d$, use $n=R$ and modulus
$30$, and replace its function multiplying $\sqrt n$ by
```math
 \frac{d^{1/4}}{\sqrt e}
 \sqrt{\sqrt d-\sqrt e+2(\lceil30y\rceil-30y)/\sqrt e},
 \qquad y=\{t\sqrt e/30\}.
```
This follows by expanding the displayed radical. On each of the
30 intervals this function is positive and smooth up to the two
one-sided endpoints. The required quadratic step is $\sqrt{de}/30$,
so the same lower bound on the translating denominator applies.

Outside a vanishing neighborhood of the two rounding boundaries,
$S=\lceil\rho\rceil$ is the winning main count. Indeed the previous
baseline misses by more than three and the new one qualifies.
The [longest partition rule](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
therefore gives $\ell=D_e(S)-M$. Its derivative at the root is
$\sqrt{2ek\,v_e(\lambda)}+o(\sqrt k)$ along the indicated phases.
Taylor expansion gives the asserted law. One may first keep fixed
positive distances from the boundaries and then let them decrease.
In particular only $o(\sqrt X)$ exits fail to supply a fourth score.

## 3. Two plateaus at one shift

Count shifts for which **both** four-score plateaus start by $X$.
By [the rescaling theorem](four-hits-shifts.md#3-what-proportionality-permits)
there are two first exits to the pure row, with high indices
$i(6r+1)$ for $i=5,6$. Put $y=(6r+1)/\sqrt6$,
$\delta=\lceil y\rceil-y$, and use $B_e,a_e$ from Section 1
at $d=6$. For $e=2,3,5$ set $h_e=a_e/\alpha_6$ and
```math
 D_e(\delta)=
 \sum_{m=0}^4\sum_{n=0}^5
 \left(\min\left(\frac{m+B_e}{5},\frac{n+B_e}{6}\right)
 -\max\left(\frac m5,\frac n6\right)-h_e\delta\right)_+ .
```
Here $x_+=\max(x,0)$. The count is
```math
 D_*\sqrt X+O(X^{1/4}),\qquad
 D_*=\frac1{\sqrt{108}}\int_0^{B_1/6}
       D_2(\delta)D_3(\delta)D_5(\delta)\,d\delta
     =0.00001283258717\ldots .
```
In particular there are infinitely many. The term $m=n=0$ in
each factor is already positive near zero. The integral can be
evaluated by integrating a cubic on each interval between the
zeros of the affine functions in the positive parts.

Indeed the larger target is $108r^2+18r-3$. The variables
$\delta$ and $x_e=\{-\sqrt e\,y\}$ are asymptotically independent
uniform variables. The pure gaps must equal $i\delta$, requiring
$6\delta\lt B_1$. Both first exits must be to the pure price.
For each $i=5,6$ the two inequalities on $x_e$ are
```math
 i h_e\delta\lt\{i x_e\}\lt B_e .
```
Intersect the two unions of intervals to obtain $D_e$.
The error in this criterion lies within $O(r^{-1/2})$ of a
finite collection of planes by Section 1. On each dyadic block
$r\asymp N$ the [algebraic polytope estimate](../../forward/24-count.md#2-an-algebraic-polytope-estimate)
bounds the count in these strips by $O(\sqrt N)$ and gives
the same error or better in the fixed region. Summing gives
the stated error. The same estimate applies to (1) for pure
exits, which always supply a fourth score. The number of
**distinct shifts** producing at least one four-score plateau
starting by $X$ thus has the expansion in the theorem with $a$
replaced by $a-D_*$ and $b$ unchanged.
