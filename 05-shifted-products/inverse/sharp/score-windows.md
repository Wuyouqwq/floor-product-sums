# All 120 orders in a short interval of targets

In the [score law](score-law.md) a typical path of winning labels
is fixed by six intercepts. Within a much shorter interval of
targets those intercepts barely change. The scores can nevertheless
change their relative order many times.

**Theorem.** Put $t=\sqrt{2M}$ and $h_M=\lfloor\sqrt t\rfloor$.
Condition on any of the 32 typical paths at a uniformly sampled
target $M\le X$. In the two limits $X\to\infty$ followed by
$N\to\infty$, with probability tending to one the targets
```math
 M,\ M+h_M,\ \ldots,\ M+Nh_M
```
have the same path and realize **every order** of the scores
before the final piece. The same shifts can be used at all the
sampled targets, one in the interior of each piece. In particular
there is an absolute constant $N$ for which the full set of
120 orders occurs on such progressions starting at a set of
positive density.

The scale is sharp in probability. In any interval of
$o((2M)^{1/4})$ consecutive targets starting at a typical $M$,
with probability tending to one **all the lists and their scores
stay the same** at interior sample shifts. In fact the whole
sequence of winning formulas stays fixed in such an interval.

## 1. Watching the next jump

Use $p_d,w_d,D_d,\rho_d,Z_d$ and $\sigma_d$ of the
[score law](score-law.md#1-two-roundings-give-the-answer).
For $d\gt1$, change the target by $\lfloor h\sqrt t\rfloor$
with fixed $h\ge0$. Away from the phase boundaries all $p_d$
stay fixed. Since the derivative of $\rho_d$ with respect to
the target at fixed index is $1/D_d$, we have
```math
 \rho_d(M+\lfloor h\sqrt t\rfloor)
   =\rho_d(M)+h/\sigma_d+O(t^{-1/2}).
```
The second derivative is $d/D_d^3$. The estimate holds
uniformly for bounded $h$ and phases in compact interiors.
For a fixed finite collection of times, the joint limiting law
of the new excesses divided by $\sqrt t$ is therefore
```math
 \boxed{\quad \sigma_d\,\{Z_d-h/\sigma_d\},\qquad d=7,6,5,3,2 .\quad}
```
The same uniform $Z_d$ is used at every time in row $d$.
This formula applies also to $h h_M$ for integer $h$.
Each reset increases the number of main entries by one and
removes $d$ small entries. Between resets the list and its actual
score stay fixed, so the excess falls one unit per target.

The limiting discontinuities have probability zero at the
specified times. Off small neighborhoods of them the preceding
baseline misses by order $\sqrt t$ at every sampled point,
and the current one overshoots by order $\sqrt t$. This excludes
the short corrections simultaneously. The pure label has constant
multiplicity and its excess has order $t$. For $o(\sqrt t)$
increments, a fixed positive distance of the original $Z_d$
from zero and one protects the same baseline throughout.
Sending the excluded neighborhoods to zero proves the short
interval assertion.

## 2. Why every order recurs

For almost every choice of limiting phases,
$1,1/\sigma_7,1/\sigma_6,1/\sigma_5,1/\sigma_3,1/\sigma_2$
are rationally independent. For any proposed nontrivial linear
relation containing a nonconstant term, fix all other phases
and vary its coordinate. The equation has at most one solution.
The countable union of these null sets remains null after
conditioning on a positive-probability path.

Thus the integer translates in Section 1 are dense in the
five-dimensional torus, by the Fourier criterion. Every requested
strict ordering occupies a nonempty open set there. One can
place all the excesses in any order inside the shortest allowed
interval. Almost surely a finite initial segment visits all
these open sets. For fixed $N$ the event has null boundary,
so the joint limit applies first at that $N$ and then as
$N\to\infty$. The limiting cost lines have strict interiors
and do not change on this finite segment. Choose one rational
value of $tc$ inside each piece and use these common sample
positions. One can equally divide by the initial triangular
index $k$ in place of $t$ to get rational shifts.

For example all six pieces can be sampled at the fixed scaled
positions $1,3,5,7,9,11$ divided by 80 on a positive-probability
set. Take the starting intercept $A_7=1.34$ and choose consecutive
crossings at $2,4,6,8,10$ divided by 80, adding each slope
difference times its crossing position to get the next intercept.
All intercepts lie strictly in their allowed intervals
$(\sqrt d/2,\sqrt d/2+1/\sqrt d)$, since they lie between 1.34
and $1.34+\alpha_7/8\lt\sqrt2$. An open neighborhood works too.
This proves the positive-density conclusion even with these six
scaled positions prescribed.

## 3. A finite example

The six rational shifts below reuse those from the
[example with four distinct values](../required-values.md).
An arithmetic progression of step 13,843 works here.
Run from [inverse](..) with assertions enabled.

~~~python
from fractions import Fraction
from compact import solve
labels = (7, 6, 5, 3, 2, 1)
shifts = [Fraction(a, 10**12) for a in (30, 34, 40, 70, 110, 120)]
seen = set()
for j in range(3000):
    M = 2940013377860000000 + 13843*j
    answers = [solve(M, c) for c in shifts]
    excess = [s.points-M for s in answers]
    if min(excess) < 4 or len(set(excess)) != 6:
        continue
    order = tuple(d for _, d in sorted(zip(excess, labels)))
    if order in seen:
        continue
    for d, c, s in zip(labels, shifts, answers):
        v, = s.ties
        assert len(v) == (1 if d == 1 else 2)
        assert v[0][0] == (d-c)/(1-c)
    assert order[-1] == 1
    seen.add(order)
    if j in (105, 614):
        print(M, excess)
assert len(seen) == 120
print(len(seen))
~~~

The code verifies uniqueness at each retained shift and identifies
the largest coordinate from its normalized square. By
[descent](all-paths.md), visiting these six labels in order
away from the first two targets in a triangular row exhausts
the path. The output includes the two extreme orders in the
[opening table](score-law.md) and the final count 120.
