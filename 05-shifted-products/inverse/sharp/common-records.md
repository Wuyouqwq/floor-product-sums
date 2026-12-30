# How close does the longest interval get to the upper bound?

A [common plateau](../common.md) is an interval of consecutive
targets with identical minimum-sum functions for *every* shift.
Exclude the last plateau of each triangular row. For integer $X$
let $R(X)$ be the greatest remaining length, counting only
plateaus whose last target is at most $X$. Take zero if none
qualify. Write
```math
 P=\sqrt{2X},\qquad \sigma=\sqrt{6\sqrt2-3\sqrt3},\qquad
 D(X)=\sigma\sqrt P-R(X).
```

**Theorem.** For every $\epsilon\gt0$,
```math
 -O(1)\le D(X)\ll_\epsilon X^{1/12+\epsilon}.
```
On a set of natural density one the difference is positive and
$D(X)=X^{1/12+o(1)}$. There are also arbitrarily large $X$
with $|D(X)|\le X^\epsilon$ for every fixed $\epsilon\gt0$.

The exceptional values have an asymptotic count. For fixed
$0\lt b\lt1/6$ and $A\gt0$,
```math
 \boxed{\displaystyle
 \#\{X\le Y:D(X)\le A(2X)^{b/2}\}
 \ \sim\
 \frac{4\sqrt6\,\sigma\,Q A^3}{27(3/2+3b)}
        (2Y)^{3/4+3b/2},\qquad
 Q=\prod_{i=5,6,7}\left(1-\sqrt{2i}+\frac i2\right).}          \tag{1}
```
The factor $4\sqrt6\,\sigma Q/27$ is $0.0903275022\ldots$.
Two irrational fractional parts govern closeness to the bound.
They concern competing rows 1 and 2 even though **row 3**
supplies every sufficiently close record. The argument uses
the [algebraic box estimate](../../forward/24-count.md#2-an-algebraic-polytope-estimate)
from the Subspace Theorem. It does not give effective thresholds.

## 1. Necessary conditions near equality

For now allow $0\lt b\lt1/2$, and set
$\delta=P^{b-1/2}$. Let $[L,J]$ be a nonterminal common plateau
with $J\le X$ and length
$W\ge\sigma\sqrt P-A P^b$. Write $t=\sqrt{2L}$, $g=S_0(L)$.
By [the width estimate](common-widths.md#2-a-uniform-bound-for-every-other-interval)
we have $P-t=O(P\delta)$. Its strict gap between the best two
coefficients forces the first winning label to be 3. Thus
$g=p/\sqrt3$ for an integer $p$. Put
```math
 a=t+\sqrt2-g,\quad
 \eta_i=\frac{\lceil\sqrt i\,g\rceil}{\sqrt i}-g\quad(i=1,2),\quad
 h_i=\sqrt{2i}-i/2\quad(i=5,6,7).
```
The width bound before maximizing $g-t$ gives
```math
 W\le\sqrt{(\sigma^2-6a)t+O(1)}+O(1),\qquad 0\le a=O(\delta).
```
At any other label $i$ the ordinary baseline at
$\lfloor\sqrt i\,g\rfloor$ costs strictly less than $g$ and
must miss $L$. Thus
$\lfloor\sqrt i\,g\rfloor\lt\sqrt i\,t+i/2$. This implies
```math
 0\lt\eta_2\lt a,\qquad
 \{\sqrt i\,g\}\gt h_i-O(\delta)\quad(i=5,6,7).              \tag{2}
```
In particular the row-2 index $\lceil\sqrt2\,t+1\rceil$
is $\lceil\sqrt2\,g\rceil$.

The further condition on the pure price is
```math
 0\lt\eta_1\le4\eta_2+O(P^{-1/2}).                            \tag{3}
```
To prove it use $\lambda=tc$ and divide prices by $\sqrt{1-c}$.
At $\lambda=12\eta_2+t^{-1/2}$ the row-2 baseline gives an
upper bound $g+\eta_2+\lambda/4+O(\lambda/\sqrt t)$.
In general an active digit price with index $q$ in label $i$
has normalized cost
```math
 q/\sqrt i+\alpha_i\lambda+O(\lambda/\sqrt t),\qquad
 \alpha_i=(1-1/i)/2.
```
This follows by expansion with length $q/i+O(\sqrt t)$ and
$q=\sqrt i\,t+O(1)$, for bounded $\lambda$.
The same estimate holds for the indicated row-2 baseline.
For row 3 we have $q/\sqrt3\ge g$, since removing the shift
at its integer index preserves the digit scores in this range.
Thus row 3 is strictly more expensive than the row-2 bound,
as $\alpha_3-\alpha_2=1/12$ and $\lambda=o(1)$.

The highest score at the minimum for this shift must still
be at least $J$. Apart from the pure price, only a digit
price can have this much excess. A winning digit price would
have $q/\sqrt i\le t+\sqrt2+o(1)$. The width argument in
[Section 2 of the width theorem](common-widths.md#2-a-uniform-bound-for-every-other-interval)
therefore again forces label 3, just excluded. This leaves
the pure price $\lceil g\rceil$ since $k\lt g\lt k+1$.
Comparing it with the row-2 bound proves (3).

Finally $P-g\ge-O(1)$. Expand the square root in the bound for
$W$ and use (2). The necessary inequality is
```math
 \frac{\sigma}{2}\frac{P-g}{P\delta}
       +\frac3{\sigma}\frac{\eta_2}{\delta}\le A+o(1).         \tag{4}
```

## 2. Sufficiency inside these boundaries

Suppose the rescaled quantities
```math
 s=\frac{P-g}{P\delta},\qquad u=\eta_2/\delta,\qquad v=\eta_1/\delta
```
lie in a compact interior of
```math
 s\gt0,\quad u\gt0,\quad 0\lt v\lt4u,\quad
 \sigma s/2+3u/\sigma\lt A .                                  \tag{5}
```
For $i=5,6,7$ require $\{\sqrt i\,g\}$ to be in compact
interiors of $(h_i,1)$. We show that this $p$ supplies a
qualifying plateau.

Take $a=\eta_2+\delta P^{-b/2}$ and
$t_0=g-\sqrt2+a$. Choose a target nearest $t_0^2/2$.
Throughout any fixed multiple of $\sqrt P$ targets around it
we have $t=\sqrt{2M}=t_0+O(P^{-1/2})$. The indices are
$p$ in row 3 and $\lceil\sqrt i\,g\rceil$ in all other rows,
including 1. Indeed
```math
 \sqrt i\,t+i/2=\sqrt i\,g-(\sqrt{2i}-i/2)+\sqrt i\,a+O(P^{-1/2}).
```
For row 2 the expression is just above the preceding integer
by order $\delta P^{-b/2}\gg P^{-1/2}$. For every other row
it stays a positive distance from the bin endpoints.
Consequently all the short corrections to the indices are
absent. Even in row 2 the distance to the nearer ordinary
score endpoint tends to infinity faster than $\sqrt P$.
Here we use the [compact formula](../compact.md).

The winning labels are exactly $3,1$. Indeed on $0\le\lambda\le4$
the leading normalized prices for labels $3,1,2$ are
```math
 g+\lambda/3,\quad g+\eta_1,\quad g+\eta_2+\lambda/4 .
```
The third exceeds the lesser of the first two by at least
$\eta_2-\eta_1/4\gg\delta$ and the other three labels start
a fixed distance above $g$ with higher slopes than label 3.
The $O(P^{-1/2})$ errors cannot change these comparisons.
Both first labels win on open pieces by the strict inequalities.
For larger scaled shifts only the pure label wins by
[the uniform cutoff](../nearcritical/line-ties.md).

Use the row-3 baseline block containing the chosen target.
With its main count $R$, small count $U=p-3R$ and baseline
$B=3\binom R2+RU$, its interval is $[B-U+1,B]$.
The [length table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
or the quadratic identity for the two roundings gives
```math
 U=\sqrt{(\sigma^2-6a)t_0}+O(1).
```
The whole interval and its two neighbors are within the window
just considered. Row 3 has constant price there, strictly
changing at both ends, and the pure price is unchanged.
Thus it is a common plateau. It ends before $X$ since
$P-g\gg P\delta$, and its length passes the required threshold
by (5). The gap $\delta P^{-b/2}$ in the choice of $a$ costs
$o(P^b)$ in length.

## 3. How often can the conditions hold?

The five coordinates of
```math
 p\left(1/\sqrt3,\ \sqrt{2/3},\ \sqrt{5/3},
                    \sqrt{6/3},\ \sqrt{7/3}\right)
```
are taken modulo one. The step entries are independent with 1
over the rationals, by their distinct square classes. For any
box, over any $N$ consecutive indices its count is its volume
times $N$, up to $O_\epsilon(N^\epsilon)$. We use exactly
[Part XXIV A, equation (4)](../../forward/24-count.md#2-an-algebraic-polytope-estimate).

First take $b\gt1/6$ and $A=1$. In any fixed small box inside
(5) the interval for $p$ has length comparable to $P\delta$ and
the phase box has volume comparable to $\delta^2$. Their product
$P^{3b-1/2}$ dominates the discrepancy. This proves the asserted
upper bound for every sufficiently large $X$. The constant lower
bound for $D(X)$ is immediate from (1) of the width theorem.

Now suppose $0\lt b\lt1/6$. For each large $X$ at most one
integer $p$ can satisfy the necessary conditions. Otherwise their
difference $q\ne0$ has $|q|\ll P^{1/2+b}$ and
```math
 \|q/\sqrt3\|+\|q\sqrt{2/3}\|\ll P^{b-1/2}
```
where the norms denote distance to integers. Its first
$\lfloor P^\eta\rfloor$ positive multiples in absolute value
would then lie in boxes around zero of side $O(P^{b-1/2+\eta})$
up to index $O(P^{1/2+b+\eta})$. Choose $\eta\gt0$ so that
$3b-1/2+3\eta\lt0$. The volume term is bounded and the discrepancy
can be made $O(P^{\eta/2})$, a contradiction.

We can therefore sum the lengths of the allowed $X$ intervals
over $p$. On a dyadic shell of $g$ put $\delta_g=g^{b-1/2}$.
Replacing $P$ by $g$ in scaling factors gives relative error
$o(1)$ uniformly. A fixed interval of $s$ corresponds to
$g^2\delta_g\,ds$ integers $X$ to leading order, since $X=P^2/2$.
The density of $p$ per unit $g$ is $\sqrt3$. The phase measure
in $u,v$ is $\sqrt2\,\delta_g^2\,du\,dv$ and the other three
coordinates give $Q$.

For precision, partition the shell into a fixed number of small
relative intervals. On each use upper and lower boxes in
$u,v,s$ and the three other coordinates, with the extreme
values of the scaling factors on that interval. The unweighted
phase count has scale $g\delta_g^2=g^{2b}$, greater than the
discrepancy for sufficiently small exponent. Counting integers
$X$ for each such $p$ costs at most one rounding error per
interval, negligible against $g^2\delta_g$. At the top cutoff
$g=\sqrt{2Y}$ the possible loss lies in a vanishing relative
neighborhood and is bounded by the same boxes. The boundaries
of (5) have zero volume, so the necessary and sufficient box
bounds give the same integral on refinement. The shell bounds
are summable geometrically.

The volume of (5) is
```math
 \int_0^{A\sigma/3}4u\,\frac2\sigma(A-3u/\sigma)\,du
         =\frac{4A^3\sigma}{27}.
```
Multiplying by $\sqrt6\,Q$ and integrating
$g^2\delta_g^3=g^{1/2+3b}$ through $\sqrt{2Y}$ gives (1).
For any fixed $b$ in that range the count tends to infinity
but has density zero. Letting $b$ approach zero gives the
exceptionally small gaps. Letting it approach $1/6$ from below,
together with the uniform upper bound and a diagonal choice of
thresholds, gives the exponent $1/12$ on a density-one set.
