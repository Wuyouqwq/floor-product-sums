# One calculation for every rational shift

Fix $M$. How much must we recalculate each time $c$ changes?
The [calculator](compact.py) lets us calculate the integer
indices and lengths just once. Try this from [inverse](README.md).

~~~python
from compact import prepare, solve

query = prepare(484416)
assert query.labels == (2,)
for c in ('0', '0.000001', '0.000002', '1/5'):
    s = query(c)
    print(c, s.cost, s.points)
    assert (s.cost,s.points) == (solve(484416,c).cost,solve(484416,c).points)
~~~

The minimum is the sum of the square roots of the two fractions
in `s.cost`. The last score at the minimum is first 484,416 and
then 484,620. Only the second digit row and the equal list are
needed. [Why this target?](sharp/square-steps.md)

**Theorem.** Preparation takes at most ten integer square roots
and a bounded number of other rational operations. It gives the
minimum $S_c(M)$ and the highest score $J$ there for **any**
number of rational shifts $0\le c\lt1$, using no further square
roots to query those values. Under uniform sampling of targets
through $X$, the limiting mean number of integer square roots in
`prepare` is
```math
 \boxed{\quad 2.37650728404168\ldots+0.54254140212646\ldots
             =2.91904868616814\ldots .\quad}
```
The two terms count index and length calculations. The error
in the mean is $O(X^{-1/4})$. The second term equals the limiting
mean number of changes of winning label.

The bound concerns the two indicated values. List decoding and
[the other endpoint](../forward/plateau.md) are optional extra
operations. A [higher-precision construction](../forward/four-roots.md)
also covers the other endpoint with one set of ten roots.
If the shift itself is unknown and one wants a piecewise formula,
[the tangent calculation](sharp/tangent.md) uses the same preparation.

## 1. When to stop reading the indices

Use $C(k)\lt M\le C(k+1)$, $j=M-C(k)$ and $C(k)=\binom k2$.
Start with $g=k+1$. Read the digit rows $d=2,3,5,6,7$ in this
order. For $k\ge64,\ j\gt2$, **before** reading $d$, stop if
```math
 2g\lt \sqrt d+\sqrt{8(M-3)} .                                \tag{1}
```
Otherwise take the [first digit index](compact.md#1-six-ordinary-prices)
$p_d$ and replace $g$ by $\min(g,p_d/\sqrt d)$.
Store $g^2=W/V$ as two integers. Test (1) by putting
$A=4W+(d-8(M-3))V$ and checking $A\lt0$ or $A^2\lt16dWV$.
This uses no new root. The [Newton step](roots.md#1-row-6-comes-from-three-other-rows)
uses three earlier indices to read row 6 without a root either.

Indeed $g$ is the cost of an available offer at zero. Every
selected price of a label $i\ge d$ has ordinary cost at least
$p/\sqrt i$ for some index $p$ with $M\le H_i(p)+3$ by the
[selection table](all-targets.md#1-the-formula-for-m66).
Here $H_i(p)=\lfloor(2p-i)^2/(8i)\rfloor$. Thus its cost
is at least $(\sqrt i+\sqrt{8(M-3)})/2$.
There is no label 4 or short exception in this range.
The strict test therefore rules out all those labels at zero
and throughout a positive neighborhood of zero. The
[descent theorem](sharp/all-paths.md) rules them out at every
later shift, including ties. Keeping the right endpoint at zero
is valid too, since the [ordinary table](../forward/six-rows.md)
excludes even a higher-row score of $M$ at this cost.
A skipped label may still determine the maximum **below** this
price. Consequently `s.first` completes any missing indices when
needed at zero.

## 2. Which lengths need a square root?

For $k\ge64$ put $p_1=k+1$, $w_d=(p_d/d)^2$ and
$H=2^{\lceil\operatorname{bitlength}(k)/2\rceil}$.
Use the linear functions
```math
 L_d(c)=(d-c)w_d,\qquad E=8kH .
```
For each scanned digit label $d$ intersect $[0,4/k]$ with
the following half-lines, for every scanned $i$ and $i=1$:
```math
 \boxed{\quad d w_d-i w_i\le c(w_d-w_i+E).\quad}             \tag{2}
```
An empty result means that the length is unnecessary.
This takes only integer comparisons after multiplication by
$210^2$. The [price bound](roots.md#2-no-lengths-until-the-squared-prices-are-close)
gives $0\le L_d(c)-S_d(c)^2\le cE$ for the actual digit offer
$S_d(c)$. A winning label must therefore pass (2).
Above the interval use [stability](nearcritical/line-ties.md).
Short corrections remain independent of the length test and
are evaluated using every retained **index**.
For $k\lt64$ keep all the lengths. These rules preserve the
minimum, the right endpoint and every positive-shift minimizing
list. The property `query.labels` reports the digit rows passing
the test. Some of them may still lose everywhere.

## 3. The exact mean cost

Use $a_i=(\sqrt i-1)/2$, $b_i=a_i+1/\sqrt i$ and independent
uniform intercepts $Y_i$ on $[a_i,b_i]$ for $i=1,2,3,5,6,7$.
With $t=\sqrt{2M}$ the index costs at zero, minus $t-1/2$,
have these limiting intercepts by the
[six-line law](plusone/inverse-switches.md). Test (1) reaches
$d$ in the limit exactly when all earlier $Y_i$ exceed $a_d$.
The probability is
```math
 w(d)=\prod_{i\lt d}\left(1-\frac{\sqrt{id}-i}{2}\right),
```
where the product uses only the six labels. Thus the first
mean is $1+w(2)+w(3)+w(5)+w(7)$. Skipping 6 in this **sum**
uses the Newton step. The product for 7 still includes 6.

For lengths set $\lambda=kc$. Subtract $t^2$ from $L_i$,
divide by $2t$, then add $1/2+\lambda/2$. In the limit the
lines become $Y_i+\alpha_i\lambda$ with $\alpha_i=(1-1/i)/2$.
Their allowed tolerance in (2) is $O(k^{-1/2})$. Outside
neighborhoods of the finitely many endpoint and triple ties,
the rows passing (2) are exactly those on the lower envelope.
The stopping rule cannot remove a winner. It also cannot uncover
a new winner by deleting higher lines, since those have larger
slopes and start strictly above a retained line. The envelope
ends in 1, so the number of nonpure labels equals the number
of changes. Taking the mean in the [exact path distribution](sharp/path-law.md)
proves the second constant.

Here are details for the error. On $K\le k\lt2K$ put
$j=\lceil ku\rceil$ and integrate $0\lt u\le1$ with weight $k$.
This counts each target once. At fixed $u$ the first-index
arguments are $\sqrt i(k+u+a_i)+O(1/K)$.
In the five fractional parts of $k\sqrt i$, exclude strips of
width $O(K^{-1/2})$ around the rounding boundaries, the stopping
equalities and the hyperplanes where an endpoint tie or a triple
intersection can occur. Every relevant normal is algebraic.
The intercept of label 1 is $1-u$ here. When its comparison
with a constant has no phase variable, exclude the corresponding
$u$ interval of length $O(K^{-1/2})$ directly. This also permits
discarding $j=1,2$ and the finitely many small-offset cases.

The [polytope estimate](../forward/24-count.md#2-an-algebraic-polytope-estimate)
bounds the number of excluded rows for each other strip by
$O(\sqrt K)$ uniformly in the translations. Away from them the
index cost errors are $O(1/K)$ and all the length decisions are
stable, since slope gaps are fixed and positive. Apply the same
estimate to the remaining polyhedral cells and use partial
summation for weight $k$. The error is $O(K^{3/2})$ on the
dyadic range, also for the frequency of any particular path.
Integrating over $u$ gives the independent $Y_1$ used above.
Summation to $X$ and division by $X$ give $O(X^{-1/4})$.
