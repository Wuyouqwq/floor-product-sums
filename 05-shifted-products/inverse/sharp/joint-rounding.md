# Joint rounding on an irrational rotation

In an integer row of the minimum-sum problem two roundings occur.
The first selects a digit sum. The second selects a multiplicity.
At a large target it is useful to know how all the second roundings
are related, even after conditioning on all first roundings.

**Lemma.** Suppose $1,\alpha_1,\ldots,\alpha_m$ are linearly
independent over $\mathbb Q$. Set $y_n=\{n\alpha+\psi\}$ coordinatewise.
For a subset $I$ of the coordinates take functions $f_i$ on $[0,1)$
that on each interval of a finite partition have the form
```math
 f_i(u)=a_i\sqrt{b_i+c_i u},\qquad a_i c_i\ne0,
 \qquad b_i+c_i u\gt0
```
in the interior. Values at endpoints do not matter. Then
```math
 \boxed{\left(y_n,\ \left(\{\sqrt n f_i(y_{i,n})\}\right)_{i\in I}
         \right)\ \text{is uniformly distributed on the full cube}.}
```
One may translate, scale by a nonzero constant or reverse each
second phase **before** taking its fractional part, allowing
translations depending piecewise continuously on $y_n$. Vanishing
errors off arbitrarily small fixed neighborhoods of the partition
boundaries are harmless.

The result uses only the rotation criterion and finite differencing.
In particular it has no Diophantine type hypothesis. See
[the score law](score-law.md) and
[the eight-score count](score-range.md#distribution-of-the-roundings)
for two applications.

## 1. A common step on the right scale

Use the Fourier criterion on $N\lt n\le2N$ and write
$e(x)=\exp(2\pi i x)$. The terms to average are
```math
 z_n=e\left(h\cdot y_n+\sqrt n\sum_{i\in J}l_i f_i(y_{i,n})\right),
```
where $h$ is integral, $J\subset I$ is the support of the second
frequencies and the $l_i$ are nonzero integers. If $J$ is empty
use a geometric sum. Otherwise choose an integer $r$ with
$2r\ge |J|+1$ and set $\epsilon=N^{-1/(2r)}$.

We need a step $H$ with
```math
 H/N=\epsilon A_N,\qquad
 H\alpha_i\bmod1=\epsilon B_{i,N}\bmod1\quad(i\in J),
 \qquad 1\le\max(A_N,\max_i|B_{i,N}|)\le3.
```
Indeed partition the $|J|$-cube into $Q^{|J|}$ boxes with
$Q=\lfloor1/\epsilon\rfloor$. Pigeonholing gives a positive
step at most $Q^{|J|}\le N\epsilon$ with errors at most
$1/Q\le2\epsilon$. If the scaled maximum is below one, multiply
the step and the signed errors by the least positive integer
bringing it to at least one. This keeps the errors small and
proves the claim. Along a subsequence take limits $A,B_i$.
They cannot all vanish. Every sequence of $N$ has such a
subsequence.

## 2. Why several differences suffice

Define $\Delta_h z_n=z_{n+h}\overline{z_n}$. For fixed positive
integers $j_1,\ldots,j_r$ take differences with steps $j_a H$.
The linear rotation term contributes only a constant of absolute
value one. Set
```math
 G(x,u)=\sqrt x\sum_{i\in J}l_i f_i(u_i),\qquad
 D=A\partial_x+\sum_{i\in J}B_i\partial_{u_i}.
```
With $x=n/N$, the other phase tends, uniformly away from the
partition boundaries, to
```math
 j_1\cdots j_r D^rG(x,u),\qquad u=(y_{i,n})_{i\in J}.
```
Indeed the differences of the argument have size $\epsilon$ in
these coordinates and $\sqrt N\,\epsilon^r=1$. Iterating the
fundamental theorem of calculus gives the formula on each compact
interior. A fixed boundary neighborhood costs at most its volume
in the limit by rotation uniformity. Also $H=o(N)$, so every fixed
number of translates preserves the averaging interval up to $o(N)$.
The pair $(n/N,y_n)$ has uniform limiting measure on
$[1,2]$ times the cube, by applying rotation uniformity on each
subinterval.

For almost every $u$, the function $D^rG(x,u)$ is nonconstant
in $x$. If $A\ne0$, the coefficient of $x^{1/2-r}$ is a nonzero
constant times $\sum_i l_i f_i(u_i)$, nonzero almost everywhere
by varying one coordinate. If $A=0$ the whole function is
$\sqrt x\sum_i l_i B_i^r f_i^{(r)}(u_i)$. Some $B_i\ne0$, and
that derivative is strictly monotone on each interval, so this
coefficient too is nonzero almost everywhere. In either case
the derivative in $x$ has only finitely many zeros since after
multiplication by a power of $x$ it is a nonzero polynomial.
Integrating off small neighborhoods of the zeros and then using
dominated convergence gives
```math
 \left|\int_1^2\int e(j_1\cdots j_r D^rG(x,u))\,du\,dx\right|
 \longrightarrow0\qquad(j_r\to\infty)
```
for every fixed choice of the other $j_a$.

For completeness, if $|v_n|\le1$, averaging $L$ translates
with step $H$ and applying Cauchy–Schwarz bounds the upper limit
of its squared mean by
```math
 \frac1L+\frac2L\sum_{j=1}^{L-1}
    \limsup_N\left|\frac1N\sum_{N\lt n\le2N}\Delta_{jH}v_n\right| .
```
Use this first on the $(r-1)$-fold differences and let $L$ grow.
Their means tend to zero for every fixed set of preceding steps.
Repeat down to $z_n$. The argument holds on each selected subsequence,
so the original means vanish. Dyadic summation proves the lemma
on initial intervals. Nonzero constant factors are absorbed in
$a_i$. Conditional translations preserve uniform measure, and
the boundary assertion follows by removing small neighborhoods
before taking limits.

## 3. Varying steps and amplitudes

Here is the form needed for the
[exceptional plateaus](common-three.md#2-why-two-later-obstructions-cost-less).
It allows a different rotation on each finite interval.
For $1\le n\le N$ let
```math
 y_n=\{n\alpha_N+\psi_N\},\quad
 x_n=x_{0,N}+b_N n/N,\quad
 1\ll x_n\ll1,\quad 1\ll b_N\ll1 .
```
Assume that for every fixed nonzero integral vector $h$,
```math
 N\|h\cdot\alpha_N\|_{\mathbb R/\mathbb Z}\longrightarrow\infty .
```
If $A_N\to\infty$ and $A_N\le N^C$ for some fixed $C$, then
the phases
```math
 \left(y_n,\ \big\{A_N\sqrt{x_n}\,f_i(y_{i,n})\big\}_{i\in I}\right)
```
are jointly uniform, also with $n/N$ as a further coordinate.
The braces here take each fractional part separately.
Translations of the second phases may depend piecewise
continuously on the first variables and on $x_n$, with fixed
partitions and null boundaries.

Indeed the geometric sum criterion first gives uniformity of
$(n/N,y_n)$. Work on a subsequence with limiting positive
step scale $b$ and limiting initial point $x_0$. Test a Fourier
mode of the full vector and use the proof above with
$\epsilon=A_N^{-1/r}$ and $r\gt C(|J|+1)$.
Now $\epsilon^{-|J|}\le N\epsilon$, so the same common step
exists by pigeonholing. In the scaled difference vector the
first coordinate is $b_N H/(N\epsilon)$, which still gives
a nonzero limiting vector together with the other coordinates.
The identity replacing $\sqrt N\epsilon^r=1$ is
$A_N\epsilon^r=1$. After $r$ differences use the integral over
$[x_0,x_0+b]$ with density $1/b$. Nothing else changes in
the derivative and averaging arguments. This proves the varying-step assertion.
