# A later piece can shorten the common plateau

Consider the [plateaus shared by all shifts](../common.md).
Only three types of first piece can yield three different exact
scores inside one of them. Two give a logarithmic correction to
the count. The other gives a smaller correction. The reason is
a difference between two quadratic polynomials in the main count.

We prove the [estimates for $T_2,T_3$](common-count.md#3-when-three-scores-survive).
In this note $M$ is the first target in the plateau. All asymptotic
counts are through $M\le X$. Put $H=(2X)^{1/4}$.

## 1. Which competing scores can shorten the interval?

Use [the three first pieces](four-hits.md#1-three-ways-to-get-the-first-three-scores)
with
```math
 M=d\binom R2+UR-j,\qquad
 (d,U,j)=(6,5,2),(6,6,3),(7,5,2).
```
Their open-piece scores are $M,M+1,M+j$. Each starts a common
plateau and each type occurs
$w_d\sqrt X+O_\epsilon(X^\epsilon)$ times by the
[persistent tie count](persistent-ties.md#3-a-frequency-for-every-line).
It lasts through $M+j$ precisely when **every** later piece has
highest score at least $M+j$. This follows from (1) of the
[common plateau rule](../common.md#1-one-pass-gives-the-last-target).

The final pure piece has excess greater than three. A fixed tail,
a bounded remainder or a bounded distance from a lower ordinary
endpoint costs $O(\log(2X))$ targets, by the
[bounded norm argument](record-density.md#2-which-integral-solutions-give-a-switch).
Indeed both $8dM$ and $8eM$ then differ from squares by bounded
integers for two different square classes, using $e=1$ also for
label 4. The remaining obstructions come from a winning lower
label $e\in\{2,3,5,6\}$, $e\lt d$. Write
```math
 M=e\binom S2+uS+z,\qquad
 D=(2U-d)^2+8d(j+z).
```
By the [large-remainder table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint),
the complete list of obstructing offsets is

* $z=0,-1,\ldots,1-j$ at zero slack, with highest score $M-z$,
* $z=1$ for $e=5,6$, and $z=2$ for $e=6$, at positive slack,
  with highest score $M$.

We require $e$ to win on an open piece, possibly **after**
other intervening winners. For each fixed nonsquare $D$ the
[quadratic count](four-hits-gaps.md#3-why-the-same-count-applies)
is $O(H)$ even before the other winners are tested. Its compact
positive displacement condition holds because the higher row
wins first and $(\sqrt d-\sqrt e)/2\gt0$. For $j=3$ all the
obstructing $D$ are nonsquares. There are also $\gg H$ actual
losses, since an [immediate exit with excess two](four-hits-gaps.md)
in this row alone has that order and reduces the endpoint to
at most $M+2$. This proves the assertion about $T_3$. Any
contribution from this row to $T_2$ is $O(H)$.

For $j=2$ exactly two square cases remain. The last columns are
the [direction weights](four-hits-collisions.md#2-the-direction-weights)
multiplied by $\pi^2$.

| $(d,U)$ | $z$ | $D$ | $2(M-z)$ | $e$ even | $e$ odd |
|:---|---:|---:|:---|---:|---:|
| $(6,5)$ | $-1$ | $64$ | $(3R-1)(2R+2)$ | $9/2$ | $3$ |
| $(7,5)$ | $0$ | $121$ | $(R+1)(7R-4)$ | $7/2$ | $7/2$ |

## 2. Why two later obstructions cost less

In either line of the last table, count a specified lower
label $e$ with its displayed offset. Imposing a second obstruction
from any different lower label $i$ costs $o(H\log H)$ targets.
We give the argument since uniformity of just the first indices
does not establish this.

Fix a shell of
$\rho=\sqrt{2M}/H^2$ bounded away from zero. Use the
[split line count](four-hits-collisions.md#3-counting-the-lines)
and its [primitive directions](record-density.md#3-why-a-square-adds-a-logarithm).
Keep the two orders of the factors and only the disjoint middle
ranges
```math
 H^{1/2+\nu}\le B\le H^{1-\nu},\qquad 0\lt\nu\lt1/4 .
```
The loss is $O(\nu H\log H+H)$. In a dyadic range $B\asymp B_*$
there are $O(B_*^2/H)$ possible directions. Along each permitted
progression the variable $R$ has step a fixed rational multiple
of $AB\asymp B_*^2$, so the full shell has
$N\asymp H^2/B_*^2\gg H^{2\nu}$ terms. We may count the entire
progression as an upper bound.

Put $a=2U-d$, $\widetilde t=(2dR+a)/(2\sqrt d)$.
Then $\sqrt{2M}=\widetilde t+O(H^{-2})$. Let
```math
 y=\{(\sqrt i\,\widetilde t+i/2)/i\}.
```
The step of $y$ is a nonzero fixed rational multiple of
$\sqrt{di}\,AB$. For each fixed positive integer $h$ the
[direction estimate](record-density.md#4-direction-density-and-the-competing-prices)
shows that an $O(\xi)+o(1)$ fraction of the enclosing box of
directions has this step times $h$ within $\xi$ of an integer.
Indeed $1,\sqrt{de},\sqrt{di}$ are rationally independent.
This applies to each of the finitely many step multiples.
By a slow diagonal choice, outside $o(B_*^2/H)$ directions we have
$N\|h\,\mathrm{step}\|\to\infty$ for every fixed $h$.
For clarity one can impose the first $m$ tests with
$\xi=m^{-3}$, increasing $m$ only after their total exceptional
count is $O(m^{-2}B_*^2/H)$ and $N\ge m^4$.
All discarded progressions cost $o(H)$ on this dyadic range.

Write $p_i=\lceil\sqrt i\sqrt{2M}+i/2\rceil$ and
$\theta=\lceil iy\rceil-iy$. Away from the bin boundaries the
[continuous root](score-law.md#1-two-roundings-give-the-answer)
satisfies
```math
 \rho_i=\frac{p_i}{i}-\frac12
        -H\sqrt{\widetilde t/H^2}\,
                \frac{\sqrt{2\sqrt i\,\theta}}i +O(H^{-1}).
```
The first term modulo one depends only on the bin of $y$.
The scale $\widetilde t/H^2$ is affine in the normalized progression
index with slope bounded above and below by positive constants.
Since $H\ll N^{1/(2\nu)}$, the
[varying-step rounding lemma](joint-rounding.md#3-varying-steps-and-amplitudes)
gives uniformity of $\rho_i\bmod1$ jointly with $y$. It holds
uniformly among the retained progressions, by applying the
sequential lemma to any proposed exceptional subsequence.

To obstruct with label $i$ one must have a baseline at an
integer within $O(H^{-1})$ of $\rho_i$, outside fixed small
neighborhoods of the bin boundaries. Indeed the offset is bounded
and the derivative there has order $H$, by the quadratic score
identity. This root is the increasing-side root since the remainder
is positive and grows with $H$. The first index is the indicated
$p_i$ off the same neighborhoods. First bound this event by a
fixed neighborhood of the integers and then shrink both types of
neighborhood. Thus it costs $o(N)$ per retained progression,
or $o(H)$ on the dyadic range. Sum the ranges, send $\nu$ to zero
and sum shells by geometric domination. This proves the claim.

## 3. Integrating over all later pieces

Write $h_{de}$ for the last two columns of the square table.
Take the six [limiting lines](score-law.md#3-conditional-score-law)
with slopes $\alpha_i=(i-1)/(2i)$. Fix the intercepts of $d,e$
to be $\sqrt d/2$ and $\sqrt e/2+w$ respectively. Use independent
uniform intercepts in $[\sqrt i/2,\sqrt i/2+1/\sqrt i]$
for the remaining labels. Define
```math
 I^+_{de}=\int_0^{1/\sqrt e}
 \Pr(d\text{ wins first and }e\text{ wins somewhere})\,
                 \frac{dw}{\sqrt w}.
```
The [split count for the five lines](four-hits-collisions.md#3-counting-the-lines)
applies directly. Its continuous measure is taken before imposing
any path test. As in the [two-index proof](record-density.md#2-which-integral-solutions-give-a-switch),
away from the finitely many boundary planes the entire path agrees
with the limiting one. At a fixed positive displacement the
remainder of label $e$ grows, so the listed offset has exactly
the required highest score. Section 2 permits summing over $e$
with error $o(H\log H)$. Hence the desired coefficient is
```math
 \boxed{\displaystyle b_0=
  \sum_{d=6,7}\sum_{1\lt e\lt d}
    \frac{h_{de}\,I^+_{de}}{2^{5/4}\sqrt d\,\pi^2}.}
```
Here and below the inner indices are restricted to the six labels.
Each integral is positive since even an immediate exit has positive
weight. This completes the proof of the two asymptotic formulas.

## 4. A short evaluation

Put $a=(\sqrt d-\sqrt e)/2$, $v=w-a$,
$b_i=1/\sqrt i+(\sqrt i-\sqrt d)/2$,
$r_i=\alpha_i-\alpha_e$. Only $0\le v\le r_d b_1/\alpha_d$
can contribute, by comparing with $d$ and 1. The probability
in Section 3 equals
```math
 \int_{v/r_d}^{(b_1-v)/\alpha_e} -G'(t)J(t)\,dt,\qquad
 G(t)=\prod_{i\lt e}\sqrt i\,(b_i-v+r_i t),\quad
 J(t)=\prod_{e\lt i\lt d}\sqrt i\,(b_i-(v-r_i t)_+).
```
Indeed the first time a lower label overtakes $e$ has survival
weight $G$. At that time $e$ must have passed the intermediate
labels, and all must have started above $d$. This gives $J$.
Higher labels than $d$ never intervene. There is no missing
truncation in these factors, since
$b_i\gt(\alpha_d-\alpha_i)b_1/\alpha_d$ for $1\lt i\lt d$.

Split $v$ at $r_i b_1/\alpha_i$ for $e\le i\le d$.
Within each band the order of the inner splits $t=v/r_i$
and the endpoints is fixed. The inner integrand has total degree
at most three, so Simpson's rule is exact on each part. After
integration it has degree at most four in $v$. Substitute
$z=\sqrt{a+v}$, so $dw/\sqrt w=2\,dz$. The resulting polynomial
has degree at most eight. The nine displayed closed quadrature
weights divided by 28350 integrate all monomials of degrees
zero through eight on $[0,1]$, by substitution.

Run from [forward](../../forward/README.md) using the interval
operations of [components.py](../../forward/components.py).
The final bounds are 6209720560366 and 6209720560367 at scale
$10^{16}$.

~~~python
from components import D, I, PI, bounds, sqrt
from math import prod

def integral(d, e):
    low = [i for i in (1, *D) if i < e]
    mid = [i for i in D if e < i < d]
    edge = [e, *mid, d]
    a = (sqrt(d)-sqrt(e))/2
    b = {i: (sqrt(i)-sqrt(d))/2+1/sqrt(i) for i in low+edge}
    slope = {i: I(i-1)/(2*i) for i in low+edge}
    r = {i: slope[i]-slope[e] for i in low+edge}
    assert all((b[i]-(slope[d]-slope[i])*b[1]/slope[d]).lo > 0
               for i in [*low[1:],*edge[:-1]])
    def height(z, k):
        v = z*z-a
        total = I(0)
        for j in range(len(edge)-1,k-1,-1):
            i = edge[j]
            p = v/r[i]
            q = v/r[edge[j-1]] if j > k else (b[1]-v)/slope[e]
            def f(t):
                h = prod(sqrt(l)*(b[l]-v+r[l]*t if l<i else b[l]) for l in mid)
                return h*sum(-r[l]*sqrt(l)*prod(sqrt(m)*(b[m]-v+r[m]*t)
                    for m in low if l!=m) for l in low)
            total += (q-p)*(f(p)+4*f((p+q)/2)+f(q))/6
        return total
    x = [sqrt(a+r[i]*b[1]/slope[i]) for i in edge]
    W = (989,5888,-928,10496,-4540,10496,-928,5888,989)
    return sum((q-p)*sum(w*height(p+(q-p)*j/8,k) for j,w in enumerate(W))/14175
               for k,(p,q) in enumerate(zip(x,x[1:]),1))

b = I(0)
for d in (6,7):
    for e in D:
        if e>=d: continue
        t = integral(d,e)
        h = I(9)/2 if d==6 and e==2 else I(3) if d==6 else I(7)/2
        b += h*t/(sqrt(2*sqrt(2))*sqrt(2)*sqrt(d)*PI*PI)
        print(d,e,bounds(t,14))
print(bounds(b,16))
~~~
