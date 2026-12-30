# Counting the nonsquare cases

This note proves the nonsquare part of the [record frequency theorem](record-density.md).
The main point is joint uniformity. The variables recording the other
prices contain coefficients as large as the sides of the counting box.
An unweighted count of integral points alone would miss the competition
from these prices.

Take one line of [the two index equations](first-records.md#1-the-lists-forced-by-equality)
with $D=160,208,233$ or $113$. Use $a=2U-d$ and $D=a^2+8d(z-b)$.
Let $H$ grow, write $r=\sqrt{2M}$, and put

```math
\rho=r/H^2,\qquad w=\frac{Y}{2\sqrt e}-r,\qquad
\mathcal J=\{1,2,3,5,6,7\}\setminus\{d,e\}.
```

Here $P=2p-d$, $Y=2q-e$, $Z=2u+e(2h-1)$ as in the index equations.
Count solutions in compact positive intervals of $\rho,w$, requiring
$P,Y,Z\gt0$ and

```math
d(Y^2-Z^2)=e(P^2-D),\qquad
P\equiv a\pmod{2d},\quad Y\equiv Z\pmod{2e},\quad Z\equiv e\pmod2 .
\tag{1}
```

These congruences recover the original integer parameters and
$8dM=P^2-a^2+8db$. Write $\mathbb T=\mathbb R/\mathbb Z$
and let $d\theta$ denote probability measure on $\mathbb T^{\mathcal J}$.

**Claim.** In these intervals and the phases
$\theta_i=-\sqrt i\,r-i/2\bmod1$ the count on Jordan measurable
regions is given by the following measure up to $o(H)$.

```math
\frac{K}{\sqrt{2d}} H
\frac{d\rho}{\sqrt\rho}\frac{dw}{\sqrt w}\,d\theta .             \tag{2}
```

The constants in the table use the quadratic character $\chi_f$ of
fundamental discriminant $f$ and $L(1,\chi_f)=\sum_{n\ge1}\chi_f(n)/n$.

| $D$ | $d$ | $f$ | $K\zeta(2)/L(1,\chi_f)$ |
|---:|---:|---:|---:|
| 160 | 6 | 40 | 1 |
| 208 | 6 | 13 | $3/2$ |
| 233 | 7 | 233 | $7/12$ |
| 113 | 7 | 113 | $7/12$ |

## 1. Reduce the size and retain the residues

Take $L=A+B\sqrt{de}\asymp H$ of norm one with
$(A,B)\equiv(1,0)\bmod 2de$. Powers of the units in
[records.py](../records.py) in a fixed progression suffice since
the units are invertible modulo $2de$. Set

```math
x=AP-dBY,\qquad y=AY-eBP,\qquad
s=(y-Z)/(2e),\qquad l=(y+Z)/2 .
```

Changing the sign of $B$ inverts the first map. The new equations are

```math
x^2-4dsl=D,\quad x\equiv a\pmod{2d},\quad
l-es\equiv e\pmod2,\qquad y=es+l,\quad Z=l-es .              \tag{3}
```

For $\gamma=\sqrt{e/d}$ we have, uniformly on our intervals,

```math
y+\gamma x=\frac{Y+\gamma P}{L}
           =\frac{4\sqrt e\,r}{L}+O(H^{-1}),\qquad
y-\gamma x=L(Y-\gamma P)=2\sqrt e\,Lw+O(H^{-1}) .             \tag{4}
```

Hence $x,y,s,l,Z=O(H)$ with $y,l,Z\asymp H$. For $Z$ use
$Z^2=y^2-\gamma^2x^2+eD/d$. In particular $s\gt0$ for large $H$,
since $s=0$ would make $D$ a square and $s\lt0$ would force
$4dl\le D$.

## 2. Count the roots in one period

At fixed $s$ write $x=a+2dR'$, with $R'$ allowed to be negative.
Then (3) is equivalent to

```math
dR'^2+aR'+2(b-z)\equiv es(s+1)\pmod{2s}.
```

Let $g(s)$ be **half** the number of roots modulo $2s$. We claim

```math
\sum_{s\le T} g(s)\sim KT .                                  \tag{5}
```

The Chinese remainder theorem makes $g$ multiplicative. At an odd
prime power dividing $s$ the right side is zero. At $2^j$ exactly
dividing $s$, impose the congruence modulo $2^{j+1}$ with right side
$e2^j$ when $j\ge1$. For odd $s$ both parities work modulo 2.
The factor one half thus belongs entirely to the 2-part.

For odd primes not dividing $d$, complete the square. The number of
roots of $x^2\equiv D$ modulo a prime power gives the coefficients of

```math
\frac{\zeta(t)L(t,\chi_f)}{\zeta(2t)} .
```

Indeed a split prime gives two roots at every positive exponent by
lifting, an inert prime gives none, and an odd ramified prime here
divides $D$ just once. At the odd prime dividing $d$ there is one root
at every exponent since $a$ is a unit there. That prime splits in
each of the four cases. Its correction factor at $t=1$ is $3/4$
or $7/8$, respectively.

For $d=7$ the derivative is odd and both residues modulo 2 work,
so $g(2^j)=1$ for all $j$. For $d=6$ divide by 2 and complete the
square, giving
$(3R'+1)^2\equiv D/16+2^{j-1}\bmod 2^j$ for $j\ge1$.
At $D=160$ the positive-exponent counts start $1,2$ and then
vanish. At $D=208$ they start $1,0,4$ and then vanish.
Thus the local series at 2 has value 2 in every case, instead of
$3/2,1,3,3$ for the uncorrected series in table order.

For clarity, the mean of the uncorrected coefficients is
$L(1,\chi_f)/\zeta(2)$. Splitting the sum over $mn\le T$ of
$\chi_f(n)$ at $n=\sqrt T$ gives $T L(1,\chi_f)+O(\sqrt T)$
by bounded partial sums. Convolve with the coefficients $\mu(j)$
at squares $j^2$ to divide the mean by $\zeta(2)$. The finitely many
local corrections have absolutely summable coefficients weighted by
the reciprocal index, by their geometric series. This proves (5).

One consequence is that $s\le\epsilon H$ costs $O(\sqrt\epsilon H)$
for $0\lt\epsilon\lt1$. Indeed $|x|\ll\sqrt{sH}$ by (3).
Each $s$ gives $O((1+\sqrt{H/s})g(s))$ possibilities. Sum using (5).

## 3. Integral forms in a compact range

Keep $s\ge\epsilon H$ for now, and use coordinates

```math
\sigma=s/H,\qquad \tau=x/(2s).
```

We show that the measure in any fixed compact box with $\sigma\gt0$
is

```math
(K/d)H\,d\sigma\,d\tau\,d\theta + o(H).                     \tag{6}
```

In this assertion use $P=Ax+dBy$ and replace $r$ in the phases by
$P/(2\sqrt d)$, so the box need not satisfy (4). On (4) the replacement
changes the phases by $O(H^{-2})$.

The form $sX^2+xXY+dlY^2$ has discriminant $D$. All integral forms
of this discriminant fall into finitely many classes under integral
changes of variables of determinant one, including imprimitive forms.
Here are the details needed for the count.

* For a form $F=a_0X^2+b_0XY+c_0Y^2$ use a primitive vector $v$
  from an approximation to either real root of $F(x,1)$ with
  error less than the reciprocal squared denominator. Such
  approximations with unbounded denominator follow by pigeonholing.
  Factoring the quadratic gives $0\lt|F(v)|\le\sqrt D+1$ eventually.
  Extend $v$ to a basis of determinant one and add multiples of the
  first column to the second until the absolute middle coefficient
  is at most $|F(v)|$. The discriminant bounds the last coefficient.
* For each representative write $F=\ell_1\ell_2$ with real linear
  factors. Their coefficient determinant has absolute value $\sqrt D$.
  The determinant-one stabilizer preserves each factor up to reciprocal
  scalings. Interchanging them would have determinant $-1$. The
  positive scalings form a discrete subgroup, by integrality, and
  include a nontrivial element. Indeed for $u^2-Dv_0^2=1$ the matrix
  with rows $(u-b_0v_0,-2c_0v_0)$ and $(2a_0v_0,u+b_0v_0)$ preserves
  $F$. Existence of a nontrivial unit follows by the
  [bounded norm argument](../../forward/25-determinant.md#1-an-integral-change-of-scale).
  Let $\lambda_F\gt1$ generate the positive scalings of $\ell_1$.
  Use the common sign change and that generator to choose exactly
  one first column with both factors positive and
  $1\le\ell_1(v)/\ell_2(v)\lt\lambda_F^2$.

Accordingly count bases $(v,w_0)$ of determinant one, with
$v/\sqrt H$ in a compact region bounded away from zero. The conditions
in (3) on the coefficients of $F(vX+w_0Y)$ select a fixed set of
residue classes of the basis modulo $m=2d$. If $J$ denotes rotation
by a positive right angle, then

```math
w_0=t v+Jv/|v|^2,\qquad t=(v\cdot w_0)/|v|^2,\qquad
x=2st+O(1).
```

Sections 4 and 5 prove that in the variables $V=v/\sqrt H,t$ each
allowed residue class contributes a constant times $H\,dV\,dt$,
with independent uniform phases. This constant does not depend on
$V,t$. Since $t=\tau+O(H^{-1})$ and

```math
dV=\frac{1}{\sqrt D}\,d\sigma\,d\log(\ell_1(V)/\sqrt\sigma),
```

integration over the chosen range of factor ratios gives a constant
times $H\,d\sigma\,d\tau\,d\theta$. To identify the constant for the
sum of all classes use $0\le\tau\lt2d$. At each $s$ this gives
exactly one period of $R'$ and hence $2g(s)$ points. Equation (5)
fixes the constant at $K/d$, proving (6).

## 4. Counting bases near rational slopes

Fix a box for $V$ inside $c_1\le |V|\le c_2$ and a bounded interval
for $t$. First take a reduced rational $p'/q'$, $q'\gt0$. Choose
integers $b',d'$ with $-p'd'-q'b'=1$ and make the basis change

```math
v'=q'w_0-p'v,\quad w'=b'v+d'w_0,\qquad
v=d'v'-q'w',\quad w_0=-b'v'-p'w'.
```

At fixed primitive $v'$ all choices of $w'$ have the form
$w'=\nu v'+Jv'/|v'|^2$ with $\nu$ in one translate of $\mathbb Z$.
The residue of an allowed $v'$ and the prescribed basis class select
one translate of $m\mathbb Z$ for $\nu$. Indeed the second columns
modulo $m$ with determinant one differ by multiples of the first,
which is primitive modulo $m$.

On $|t-p'/q'|\le b_*$ we have $|v'|\ll q'b_*\sqrt H+q'/\sqrt H$.
At fixed $v'$ there are $O(1+\sqrt H/(q'|v'|))$ choices from the
bound on $v$. Thus for a fixed interval of this kind the upper count
divided by $H$ has limit superior

```math
O\big((q'b_*)^2+b_*\big) .                                    \tag{7}
```

The implied constant is independent of the rational and the radius.

Two elementary consequences allow us to work only on intervals
$I$ with radius $\delta/q'^2$, for arbitrarily small fixed
$\delta\gt0$.

1. Every fixed interval $J_0$ has upper count $O(|J_0|H)+o(H)$,
   uniformly in the constant. Cover it using the intervals
   $|t-p'/q'|\le1/(q'Q)$ with $1\le q'\le Q$ from the pigeonhole
   principle. For each denominator there are $O(q'|J_0|+1)$ relevant
   numerators. Apply (7) for fixed $Q$, then let $Q$ grow. The
   resulting upper bound after division by $H$ is
   $O(|J_0|+(\log Q)/Q)$.
2. Finitely many disjoint intervals $I$ inside $J_0$ can leave
   arbitrarily little total length uncovered. To see this, discard
   from the preceding cover $q'\lt cQ$ with an absolute small $c$.
   Their total length is $O(c|J_0|+\log(Q)/Q)$. Thus for $Q$ large
   there are $\gg |J_0|Q^2$ distinct reduced centers with
   $cQ\le q'\le Q$ inside $J_0$, even omitting an endpoint strip of
   width $2/(cQ^2)$. The centers are spaced by at least $1/Q^2$.
   For $\delta\lt c^2/3$ the shorter intervals are disjoint and
   cover at least a fixed multiple of $\delta |J_0|$. Repeat on
   the finitely many gaps.

Now work on one $I$. Put $V'=v'/\sqrt H$ and $T=d'-q'\nu$.
We have $|V'|\ll\delta/q'$ in the limit. We can remove
$|V'|\lt\delta^2/q'$ at total cost $O(\delta |I|H)+o(H)$ by
the estimate preceding (7). On the rest, for fixed $I$,

```math
V=T V'+o(1),\qquad
t=p'/q'+1/(q'T)+o(1).
```

The limiting change from $V',\nu$ to $V,t$ has Jacobian of absolute
value one. The planar dilation contributes $T^2$ and the last
derivative contributes $1/T^2$. It is one-to-one off the center.
For fixed $V'$ the limiting box conditions give boundedly many
intervals of $\nu$ of total length $O(1/(q'|V'|))$. The same
bounds hold before passing to the limit, by the exact affine
formula for $v$ and the quadratic inequalities for $t$.

For the zero Fourier mode replace the count on each progression
by the length divided by $m$. The $O(1)$ rounding error per $v'$
costs $O(\delta |I|H)+o(H)$. Primitive $v'$ in each allowed class
have the same planar density by Möbius inversion. In fact this
density is $m^{-2}\prod_{p\nmid m}(1-p^{-2})$, with $p$ prime,
as the prescribed residue excludes common factors at primes dividing
$m$. Truncating the divisor sum after $J_0'$ costs
$O(H/J_0'+\sqrt H\log H)$ in a fixed scaled box. The integral
after the change of variables therefore has constant density
independent of $p',q'$. The omitted disk also has integral cost
$O(\delta|I|)$ by integration of the length bound above. For
fixed $\delta,I$ the passage to the integral uses ordinary Riemann
sums. On the truncated region $\nu$ lies in a fixed bounded interval
and the limiting boundaries have measure zero.

## 5. Cancellation of the other phases

Fix a nonzero integer mode on $\mathbb T^{\mathcal J}$. Up to a
constant and sign its phase is $\beta P$, where

```math
\beta=\sum_{i\in\mathcal J}h_i\frac{\sqrt i}{2\sqrt d}.
```

The three numbers $1,\sqrt{de},\beta$ are linearly independent
over the rationals by the distinct squarefree parts. In the
notation of Section 4 the coefficient of $\nu^2$ in $P=Ax+dBy$ is

```math
C_H F(v'),\qquad C_H=2p'q'A+(p'^2+de\,q'^2)B.
```

Indeed the leading terms of $s,x,dl$ have coefficients
$q'^2,2p'q',p'^2$ times $F(v')$. For fixed $p',q'$ we have
$C_H\asymp H$ since the limiting factor is $(p'+q'\sqrt{de})^2$.
Moreover $\sqrt{de}\,C_H$ is within $O(1/H)$ of the integer
$2p'q'de B+(p'^2+de\,q'^2)A$.

For every fixed nonzero integer $j$ and $\eta\gt0$,

```math
\|j\beta C_H\|\gg H^{-\eta}.                                  \tag{8}
```

This is the [Subspace Theorem argument used for the split case](../../forward/25-two.md#3-uniform-phases-on-the-logarithmic-range).
Use the forms $X,\sqrt{de}X-Y,j\beta X-Z_0$ at $C_H$ and the two
nearest integers. The product of the first two absolute values is
bounded. Failure of (8) along a subsequence would put infinitely many
points in a proper rational subspace. Division by $C_H$ contradicts
the independence above.

Consequently the leading coefficients
$m^2\beta C_H F(v')$ on the allowed progressions are uniform modulo
one as $v'$ ranges over an unrestricted fixed box scaled by $\sqrt H$.
For each nonzero Fourier frequency, difference by a fixed positive
step in the first coordinate. The resulting frequency in that
coordinate is a fixed nonzero integer times $\beta C_H$, since the
first coefficient of $F$ cannot vanish for nonsquare $D$. The
normalized linear sum tends to zero by (8) with $\eta\lt1/2$.
Averaging $J_1$ fixed translates and using Cauchy–Schwarz bounds
the squared limiting mean by $1/J_1$. Let $J_1$ grow. The same
conclusion holds on any fixed annulus by box approximation.

Here are details of how this uniformity applies even to short
intervals of $\nu$. Fix a large $J_2$ and small $\xi\gt0$.
Call a direction bad when some $1\le j\le J_2$ has

```math
\|2j m^2\beta C_H F(v')\|\lt\xi .
```

On each dyadic annulus in $\delta^2/q'\le |V'|\ll\delta/q'$ the
bad directions occupy at most $O(J_2\xi)$ of the unrestricted
area in the limit. This upper bound suffices under all residue and
primitivity conditions. Summing the length bound in Section 4
over those annuli shows that they cost
$O(J_2\xi |I|H)+o(H)$ in total.

For every other direction, a quadratic exponential sum over $N$
successive progression terms is
$O(N/\sqrt{J_2})+O_{J_2,\xi}(1)$. Indeed average $J_2$ translates,
losing $O(J_2)$ endpoints, and square by Cauchy–Schwarz. Every
off-diagonal linear sum is $O(1/\xi)$. This gives the stated bound
by absorbing the square root of the linear error. Thus the total
nonconstant mode on $I$, including the omitted disk, is bounded by

```math
O\big((J_2^{-1/2}+J_2\xi+C_{J_2,\xi}\delta)|I|H\big)+o(H).
```

The constants in the main bound do not depend on the center.
Choose $J_2$ large, then $\xi$ small, then $\delta$ small, and
finally the finite disjoint cover from Section 4. The uncovered
intervals cost arbitrarily little by (7) and its first consequence.
This proves cancellation and the uniform zero mode asserted in (6).
Only after fixing this finite cover do we let $H$ grow.

## 6. Return to the target

Write $\Lambda=L/H$ and put
$A_\pm=(y\pm\gamma x)/H$. From (3) we obtain in the limit

```math
A_\pm=\frac{\sigma}{d}(\tau\pm\sqrt{de})^2,\qquad
Z/H=\sigma(\tau^2/d-e).
```

Keep $|\tau|\gt\sqrt{de}$ since $Z\gt0$. On this set the map to
the positive pair $(A_+,A_-)$ is one-to-one off the diagonal, and
its Jacobian has magnitude $4\sqrt{e/d}\sqrt{A_+A_-}$.
By (4) the limiting values are
$A_+=4\sqrt e\,\rho/\Lambda$ and $A_-=2\sqrt e\,\Lambda w$.
Consequently

```math
d\sigma\,d\tau=\sqrt{d/2}\,
      \frac{d\rho}{\sqrt\rho}\frac{dw}{\sqrt w}.
```

This gives (2) by (6). To justify the limit one may take any
subsequence along which $\Lambda$ converges in its compact positive
range. With $\sigma\ge\epsilon$ all coordinates lie in compact boxes,
and the limiting boundaries have measure zero. Let $\epsilon$
decrease to zero using Section 2. The omitted diagonal has zero
area. The result is independent of the subsequence.
