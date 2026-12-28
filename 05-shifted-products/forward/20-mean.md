# XX C. Phase means for the jump counts

Use $\mathcal D=(2,3,5,6,7)$, $h_d=\sqrt d$,
$`\beta_d=(h_d-1)/2`$, $\kappa_d=(d-1)/(2d)$,
$`m_d=m_d(\lambda)=\beta_d+\kappa_d\lambda`$ and
$\Lambda=6-2\sqrt2$. Take the weights in this order.
Weights $B=(1,1,1,1,1)$ count jumps of size greater than one, $L=(1,1,2,3,3)$
counts all strict jumps, and $A=(1,2,3,4,4)$ is the weighting for
distinct targets attained at their minimum budgets.

**Certified values.** Each printed decimal $b$ denotes the rational
interval $`[b,b+10^{-24}]`$. The last row bounds each sum directly
before rounding.

| $d$ | $B$ | $L$ | $A$ |
|---:|---:|---:|---:|
| 2 | 0.716026743118136810047480 | 0.716026743118136810047480 | 0.716026743118136810047480 |
| 3 | 0.141537205552435684849171 | 0.141537205552435684849171 | 0.283074411104871369698342 |
| 5 | 0.005205752892957611290480 | 0.010411505785915222580961 | 0.015617258678872833871441 |
| 6 | 0.000502843985670251343499 | 0.001508531957010754030498 | 0.002011375942681005373997 |
| 7 | 0.000013873617067226175507 | 0.000041620851201678526523 | 0.000055494468268904702030 |
| sum | 0.863286419166267583706138 | 0.869525607264700150034633 | 1.016785283312830923693292 |

Run `python -B jump_mean.py` in this directory with the Python standard
library. The [certificate](jump_mean.py) prints the endpoints as
integer numerators over $10^{24}$.

## 1. From record increments to phase averages

The local input is [the row formula](20-hits.md). For generic limiting
phases, each point $x\in(0,1)$ of grid $d$ offers height $x-m_d$.
Write $\Delta$ for the increase it gives over the previous record,
starting at zero. The normalized count in the row is equal up to $o(1)$ to
the sum of $w_d\sqrt{2\Delta/d}$ over the points. We use this input
and a uniform $O(\sqrt k)$ row bound. [Part XX B](20-law.md) also gives a uniform remainder for the resulting limit.

For each $\lambda$ use independent uniformly translated grids
of spacings $1/h_d$. With $`[s]_0^1=\min(1,\max(0,s))`$, the
coefficient for weights $w$ is
```math
\begin{aligned}
K(w)&=\sum_{d\in\mathcal D} w_d C_d,\\
C_d&=\frac1{\sqrt2}\int_0^\Lambda\sqrt\lambda
\int_{m_d}^{\min(1,m_d+1/h_d)}
\frac{1-y}{\sqrt{y-m_d}}
\prod_{e\ne d}[1-h_e(y-m_e)]_0^1\,dy\,d\lambda .
\end{aligned}                                                    \tag{1}
```
An empty inner range contributes zero. In particular $K_J=K(L)$.

To see the normalization, let $J_c^{(w)}(k)$ denote the corresponding
row count. Then
```math
c^{3/2}\sum_{1\le k\le\Lambda/c}J_c^{(w)}(k)
=c\sum_{1\le k\le\Lambda/c}\sqrt{ck}\,\frac{J_c^{(w)}(k)}{\sqrt k}.
```
The phases at the row start are $`h_d k-h_d\kappa_d ck+O(c)`$ modulo
one, uniformly on this range, by expanding $dk/\sqrt{(d-c)/(1-c)}$.
The numbers $`1,h_2,h_3,h_5,h_6,h_7`$ are rationally independent
by the distinct sign characters in the multiquadratic field.
Thus $`(ck,(\{h_d k\})_d)`$ with mass $c$ per point tends to Lebesgue
measure on $`[0,\Lambda]`$ times Haar probability. Indeed each
nonconstant Fourier mode has bounded partial sums on every interval
of rows by the geometric series formula. The translation depending
on $\lambda$ preserves Haar measure. Boundary points, collisions
and ties lie in finitely many null hypersurfaces in these coordinates.
The generic sequential row limit is uniform on compact sets away
from those hypersurfaces by subsequence compactness. The uniform
row bound controls their shrinking neighborhoods.

For the expectation in grid $d$, average its translate by integrating
over a distinguished point $x$ with density $`h_d\,dx`$. Its own
predecessor is exactly one spacing away. For $`s>0`$ put $y=m_d+s$.
The event $`\Delta>s`$ requires $`x>y`$, $`s<1/h_d`$ and, for every
$e\ne d$, absence of an $e$-point in
$`[x-y+m_e,x)`$, interpreted as empty when $y\le m_e$.
These conditions suffice up to null endpoints. The left end is
positive since $`x>y`$. Thus the exclusion probability in grid $e$
is precisely $`[1-h_e(y-m_e)]_0^1`$. Use
$\sqrt\Delta=\int_0^\Delta ds/(2\sqrt s)$ and integrate first
over $`y<x<1`$ to get the factor $1-y$. The remaining prefactor is
$h_d\sqrt{2/d}/2=1/\sqrt2$, proving (1).

## 2. Finite partition and polynomial integration

Both $m_d$ and $`m_d+1/h_d`$ increase with $d$. Hence all active
integrands in (1) have common upper bound
$`B=\min(1,m_2+1/h_2)`$. Write
```math
\tau=6-4\sqrt2,\qquad r_i=(1-\beta_i)/\kappa_i.
```
The two upper lines meet at $\tau$ and
$`0<\tau<r_7<r_6<r_5<r_3<r_2=\Lambda`$. On $`[0,\tau]`$ we have
$`m_7<m_2+1/h_2`$ by checking both ends. For a fixed $d$ take
each $i\ge d$ in $\mathcal D$. The band beginning at $m_i$
has the following upper boundary.

* For $`i<7`$ and next index $j$, use $m_j$ on $`[0,r_j]`$ and
  $1$ on $`[r_j,r_i]`$.
* For $i=7$ use $`m_2+1/h_2`$ on $`[0,\tau]`$ and $1$ on $`[\tau,r_7]`$.

On this band the numerator polynomial is
```math
P(y,\lambda)=(1-y)\prod_{e\le i,\ e\ne d}(1-h_e(y-m_e)).
```
Use its antiderivative from $m_d$ for each endpoint and subtract
the lower one. At an endpoint $m_d+a+b\lambda$ substitute
$y=m_d+(a+b\lambda)v^2$. This gives
```math
\int_{m_d}^{m_d+a+b\lambda}\frac{P(y,\lambda)}{\sqrt{y-m_d}}\,dy
=2\sqrt{a+b\lambda}\sum_{j,n}\frac{p_{jn}\lambda^j}{2n+1},
```
where $p_{jn}$ are the coefficients of $\lambda^j v^{2n}$ after
substitution. The zero endpoint gives zero. All the others have
$`a>0`$ and $a+b\lambda\ge0$ from zero to the end of the interval.

## 3. Certified moments

Put $q(u)=u(a+bu)$ and $`J_j(u)=\int_0^u s^j\sqrt{q(s)}\,ds`$.
For $b=0$ this is $2u^{j+1}\sqrt{q(u)}/(2j+3)$. Otherwise,
with $K(u)=\int_0^u ds/\sqrt{q(s)}$, differentiation gives
```math
J_0=\frac{(2bu+a)\sqrt q-a^2K/2}{4b},\qquad
J_{j+1}=\frac{u^j q\sqrt q-(j+3/2)aJ_j}{(j+3)b}.
```
Here $q=q(u)$ and the formulas extend to $q=0$ by continuity.
For $\epsilon=\operatorname{sgn}(b)$ take
```math
v=\frac{\sqrt{|b|u}}{\sqrt a+\sqrt{a+bu}},\qquad
w=\frac{v}{1+\sqrt{1-\epsilon v^2}}.
```
Substitution and the half-angle formulas give
```math
K(u)=\frac8{\sqrt{|b|}}\sum_{n\ge0}
    \frac{\epsilon^n w^{2n+1}}{2n+1}.
```
The series is the inverse hyperbolic tangent for $`b>0`$ and the
arctangent for $`b<0`$. The script checks $`0\le w<1/2`$ at each call.
After 160 terms the absolute remainder inside the sum is at most
$`4/(3\cdot321\cdot2^{321})<10^{-88}`$.

All operations use closed rational intervals of common denominator
$10^{88}$, rounding outwards by integer division and integer square
root. At a known nonnegative radicand the lower endpoint is first
clipped at zero. The series bound is added on both sides. Each
reported interval is checked to span one unit of the last quoted
place. No quadrature error or floating-point assumption enters the
certificate.
