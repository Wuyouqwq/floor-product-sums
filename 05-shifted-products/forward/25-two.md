# XXV C. Three components at the first two targets in a row

Use the notation and the all-target input of [Exact components](../inverse/sharp/exact-components.md).
Write $N_{3,j}(Y)$ for the number of $M=C(k)+j\le Y$ with exactly
three components, for fixed $j=1,2$. Then
```math
N_{3,1}(Y)=0,\qquad
N_{3,2}(Y)\sim
\frac{2^{7/4}}{\pi^2}
\left(\sum_{d=6,7}\int_0^{1/\sqrt d}P_d(w)\,\frac{dw}{\sqrt w}\right)
Y^{1/4}\log Y .                                               \tag{1}
```
The coefficient is strictly positive and [its certified value](24-constants.md)
is $0.00000176246919965\ldots$. This is a lower-order contribution
in the [general three-component count](24-count.md), since the
[eight-factor family](25-products.md) already gives $\gg Y^{1/4}(\log Y)^4$.

To define $P_d(w)$ put $`\mathcal D=\{2,3,5,6,7\}`$,
$b_e=(\sqrt e-1)/2$ and $\alpha_e=(e-1)/(2e)$. Compare the seven
lines $`A_e+\alpha_e\lambda`$ on $\lambda\ge0$, where
```math
A_1=4\sqrt5-8,\quad A_4=5/6,\quad A_d=b_d+w,
\qquad A_e\sim{\rm Unif}[b_e,b_e+1/\sqrt e]\quad
(e\in\mathcal D\setminus\{d\})
```
independently. Mark only labels $d,4,1$. Then $P_d(w)$ is the
probability that all three occur on open pieces of the lower
envelope with at least one unmarked piece between each consecutive
pair. This is a bounded polyhedral integration problem. The strict
windows for the path $6,5,4,2,1$ in [Exact components](../inverse/sharp/exact-components.md), §3 give
positivity on an interval for $d=6$.

## 1. Reduction to two quadrics per label

The small tables and isolated points in [Exact components](../inverse/sharp/exact-components.md), §1
give no three-component exceptions. In a three-run path at least
one of labels 6 and 7 must hit.
Otherwise the five remaining bits would have to be $10101$ in order
$5,4,3,2,1$, impossible because 4 hits whenever present.

For $j=1$, $k\ge12$ label 4 costs $k+2/3$ at zero shift.
By descent it suffices to show that both higher labels 6 and 7
cost strictly more there. Their lookup requires $H_d(p)\ge M-2$
and their price at zero is at least $p/\sqrt d$, directly from the
integer and $D_s$ formulas. If $p\le\sqrt d(k+2/3)$, then
```math
2(H_d(p)-C(k))
\le (7/3-\sqrt d)k+4/9-2\sqrt d/3+d/4.
```
This is less than $-2$ for $d=7$ at $k\ge12$ and for $d=6$ at
$k\ge20$. For $d=6$, $k=12,\ldots,19$, substitution at
$p=\lfloor\sqrt6(k+2/3)\rfloor$ gives $M-H_6(p)$ respectively
$2,4,7,4,7,4,7,4$. The sole remaining case is $M=67,p=31$,
where the table replaces the infeasible tail by the integer test
at 32. This proves the zero in (1).

Take $j=2$ from now on. We count rows in $`K/2<k\le K`$ and put
$X=\sqrt K$. For each $d\in\mathcal D$ we may discard rows with
$H_d(p)-C(k)=O(1)$ for the bounded offsets needed in the all-target
lookup. In fact these give only $O(\log K)$ rows up to $K$.
For $P=2p-d$ and $T=2k-1$, the integer $P^2-dT^2$ is then bounded.
It cannot vanish. Multiplication of $P+T\sqrt d$ by powers of a
fixed positive norm-one unit reduces its size to a compact interval
away from zero, bounding the conjugate too. Thus there are finitely
many representatives and $O(\log K)$ relevant powers.

Off those exceptions each label uses the unique index
```math
p=\lceil\sqrt d(k+b_d)\rceil,\qquad
w=p/\sqrt d-k-b_d\in(0,1/\sqrt d).
```
Indeed $H_d(p)-C(k)=kw+O(1)$, with the preceding index below
$C(k)$ by $k(1/\sqrt d-w)+O(1)$. The discarded bounded offsets
remove the endpoint ambiguity, fixed tails, and all bounded small
counts in the longest-word rule. By [Exact density](../inverse/sharp/exact-density.md), (4), the
possible exact hits are precisely
```math
C(k)+2=\frac{p(p-d)-U(U-d)}{2d}+a,\qquad
U\equiv p\pmod d,\qquad 0\le a\lt m_d,
```
where $`(m_2,m_3,m_5,m_6,m_7)=(1,2,3,4,4)`$ and $U$ is large and
positive. Conversely the formula forces $U=O(X)$ and leaves plenty
of main entries. The representation is unique for fixed $k,d$
since successive large admissible $U$ give score differences tending
past the bounded range of $a$. With $Z=2U-d$ the equation becomes
```math
P^2-dT^2=Z^2+d(15-8a),\qquad Z\gt 0,\quad
T\equiv1\pmod2,\quad P\equiv Z\pmod{2d},\quad Z\equiv d\pmod2.
                                                              \tag{2}
```

Now fix $d=6$ or 7. Let $`L=L_0+L_1\sqrt d\asymp X`$ be a positive
norm-one unit congruent to 1 modulo $2d$ in $`\mathbb Z[\sqrt d]`$.
We can impose the same condition modulo any further fixed integer.
Use powers of $5+2\sqrt6$ or $8+3\sqrt7$ in a fixed progression of
exponents, by periodicity in the finite unit group. Write
```math
P+T\sqrt d=L(x+v\sqrt d).
```
Then $x,v,Z=O(X)$, since
```math
x+\sqrt d\,v=(P+\sqrt d\,T)/L\asymp X,\qquad
x-\sqrt d\,v=2\sqrt d\,Lw.
```
The new congruences are the same with $(P,T)$ replaced by $(x,v)$.
The reduced equation is
```math
(x+Z)(x-Z)=d(v^2+15-8a).                 \tag{3}
```

For $a=0,1$ this gives only $O(X)$ rows. Put $c_0=15-8a=15$ or
7 and $m=x+Z$. Then $`0<m\ll X`$, $`|v|\ll\sqrt{mX}`$ and
$m\mid d(v^2+c_0)$. The number $\rho(m)$ of roots modulo $m$
satisfies $\sum_{m\le H}\rho(m)\ll H$. Indeed off the primes of
$2dc_0$ it is bounded by $\sum_{t\mid m}\chi(t)$, for the nonprincipal
quadratic character $\chi(t)=(t/c_0)$, by quadratic reciprocity
and lifting simple roots. This nonnegative convolution has sum
$O(H)$ by summing $\sum_{t\le H/n}\chi(t)=O(1)$ over $n\le H$.
The excluded prime powers have bounded root counts, so adjoining
them costs a bounded factor by geometric summation. Now sum
$O((1+\sqrt{X/m})\rho(m))$ over $m\ll X$.

## 2. Two parametrizations of each remaining quadric

For $a=2$ or 3 put $r=\sqrt{8a-15}=1$ or 3. For either sign
$s=\pm r$ the following matrix has rank one. Write its columns
as multiples of a common primitive vector, with $`A>0`$ since
$`x+Z>0`$.
```math
\begin{pmatrix}x+Z&d(v+s)\\v-s&x-Z\end{pmatrix}
  =\binom AB (C,E),\qquad
AE-dBC=2ds,\qquad (A,B)=1 .                                  \tag{4}
```
With $\gamma=(A,d)$ the solutions on this line are
```math
C=C_0+(A/\gamma)t,\qquad E=E_0+(dB/\gamma)t,\qquad t\in\mathbb Z .
```
Choose $`0\le C_0<A/\gamma`$ so that $`C_0,E_0=O(H)`$ for
$`H=\max(A,|B|)`$. Then
```math
x\pm\sqrt d\,v=\frac{(A\pm\sqrt d B)^2}{2\gamma}t+O(H^2),
\qquad Z=\frac{A^2-dB^2}{2\gamma}t+O(H^2).                    \tag{5}
```

The heights for the two signs satisfy $`H_+H_-\asymp X`$. Indeed
the height for the other sign is the primitive height of $(dC,E)$,
because its first column is $(AC,v+s)=(A/d)(dC,E)$.
Here $(dC,E)$ has gcd dividing $2ds$ by (4), and
$`H\max(|C|,|E|)\asymp X`$ by the size of the matrix.
Consequently it suffices to count both signs up to $H\le C_1\sqrt X$
for a large constant $C_1$. Each dyadic range $H\asymp H_0$ contributes
$O(X)$ since each line has $O(1+X/H_0^2)$ choices of $t$.
The overlap of the two signs costs $O(X)$. More precisely we can
work with both signs in
```math
X^\nu\le H\le X^{1/2-\nu},\qquad 0\lt \nu\lt 1/4,  \tag{6}
```
with no overlap and an error $O(\nu X\log X+X)$, then let
$\nu\downarrow0$. In this range $H^2=o(X)$ in (5).

The congruences in (2) are exactly
```math
BC\equiv0\pmod2,\qquad BE\equiv0\pmod{2d},\qquad
AC-BE\equiv2d\pmod4.                                         \tag{7}
```
Let $\chi$ be the fraction of $t$ modulo $4d$ satisfying them.
The weighted fraction has the simple form
```math
\gamma\chi=
\begin{cases}
 1/2 & d=6,\ A\ {\rm even},\ \text{or } d=7,\ AB\ {\rm odd},\\
 1/4 & \text{otherwise}.
\end{cases}                                                 \tag{8}
```
In fact for an odd prime $\ell\mid d$, $E\equiv0\pmod\ell$
is automatic if $\ell\nmid A$. Otherwise $B$ is a unit and this
condition selects a fraction $1/\ell$, cancelling the factor in
$\gamma$. For $d=6$ the 2-part requires $4\mid BE,AC$ and
$2\mid BC$. If $A$ is odd choose $C\equiv0\pmod4$, which forces
$4\mid E$. If $A$ is even choose $E\equiv0\pmod4$, which forces
$C$ even. These are necessary and sufficient in the respective
cases, each with fraction $1/4$. For $d=7$ and both $A,B$ odd it
suffices and is necessary that $C$ be even, since (4) then gives
$E$ even and $AC-BE\equiv2\pmod4$. When $A$ alone is odd take
$C\equiv2\pmod4$, and when $B$ alone is odd take $E\equiv2\pmod4$.
Each free coordinate used here runs uniformly modulo 4 by its step.

Each of the three primitive parity classes has planar density
$`\frac14\prod_{\ell>2}(1-\ell^{-2})=2/\pi^2`$. Thus the weighted
density of primitive directions in (8) is the same
```math
D=2/\pi^2 .                       \tag{9}
```
This density holds on scaled bounded Jordan measurable regions by
Möbius inversion, also with any fixed extra residue conditions at
odd primes. At each such prime the primitive residues are uniform
over the nonzero pairs, independently across primes. For example,
truncating the common-divisor sum above $J$ costs $O(H_0^2/J)$
in a box of side $O(H_0)$ with $`A>0`$.

## 3. Uniform phases on the logarithmic range

For any fixed positive integer $W$ the phases
```math
(k\sqrt e/W\bmod1)_{e\in\mathcal D,\ e\ne d}  \tag{10}
```
are uniform and independent of the continuous parameters counted
below. This remains true on fixed residue classes of $(A,B,t)$,
and also when taking only the $t$ satisfying (7). We give details
because the step of the rotation on a line depends on the direction
and on the reducing unit.

For a fixed nonzero character of (10) let
$`\beta=\sum_{e\ne d}h_e\sqrt e/W`$, with $e\in\mathcal D$ and
integral coefficients. Then $1,\sqrt d,\beta$ are rationally
independent. For every fixed nonzero integer $m$,
```math
\|m L_1\beta\|\gg_{\eta,m,\beta}X^{-\eta}
       \qquad(\eta\gt 0).                         \tag{11}
```
Indeed use Schmidt's subspace theorem in the form stated in
[Part XI, Section 4](11-counting.md), with the three independent algebraic forms
$`Y_1,\sqrt d\,Y_1-Y_2,m\beta Y_1-Y_3`$ on
$`(L_1,L_0,\operatorname{nint}(m\beta L_1))`$.
Since $`L_0^2-dL_1^2=1`$, the product of the first two absolute
values is bounded. No proper rational subspace recurs infinitely
often, by division by $L_1$ and rational independence.

On each admissible progression of $t$ with step $F$, a fixed
multiple of $4d$ chosen to handle any extra congruences, the step
in the character $k\beta$ is
```math
\theta(A,B)=\frac{F\beta}{4\gamma}
         \left(L_1(A^2+dB^2)+2L_0AB\right).                  \tag{12}
```
This follows from $`2k-1=L_1x+L_0v`$. For each fixed possible
$\gamma$ use (12) on the entire box
$`1\le A\le 2H_0,\ |B|\le 2H_0`$ for $H\asymp H_0$ in (6).
These steps are uniform modulo one on the box, with error tending
to zero uniformly over the dyadic ranges in (6). Indeed for fixed
$B$ and each fixed nonzero Fourier frequency, a fixed nonzero
shift in $A$ gives a linear phase of frequency $mL_1\beta$
for some fixed nonzero integer $m$. Its normalized sum tends to
zero uniformly by (11) with $`\eta<\nu`$. Averaging a fixed number
$J$ of translates and applying Cauchy–Schwarz bounds the limsup
of the squared original mean by $1/J$. Then let $J$ tend to infinity.
This proves uniformity by the Fourier criterion.

For any fixed $`\xi>0`$ at most $`O(\xi H_0^2)+o(H_0^2)`$ directions
therefore have $`\|\theta(A,B)\|<\xi`$, even if we restrict to
primitive directions or impose congruences, by summing this bound
over the finitely many $\gamma$. These directions cost
$O(\xi X)+o(X)$ points in the dyadic range. On all other lines
the character sum over any interval of each $t$ progression is
$O(1/\xi)$. Their total is $`O_F(H_0^2/\xi)=o(X)`$ by (6).
Letting $\xi$ tend to zero proves the asserted cancellation, with
error $o(X)$ per range. The argument allows an arbitrary bounded
number of intervals per line. In particular restrictions to boxes
in $k/K,w$ and the sign condition $`Z>0`$ are allowed, since all
three quantities are affine in $t$. Approximation by boxes gives
the product measure for Jordan measurable conditions once the
continuous marginal is established.

## 4. Continuous measure and the coefficient

Write $\Lambda=L/X$, $\rho=k/K$, $u=\sqrt d B/A$. For (6) and
$`1/2<\rho\le1`$, (5) gives
```math
\rho=\frac{\Lambda A^2(1+u)^2}{8\sqrt d\,\gamma X}t+o(1),
\qquad
w=\frac{2\rho}{\Lambda^2}\left(\frac{1-u}{1+u}\right)^2+o(1).
                                                              \tag{13}
```
Here the errors are uniform. Indeed $`|t|\ll X/H^2`$, and
$`x+\sqrt d\,v\asymp X`$ forces $`t>0`$ and
$`|A+\sqrt d B|\gg H`$. The condition $`Z>0`$ gives
$A^2-dB^2\ge-o(H^2)$, hence $A\asymp H$. Thus $`-1<u<1`$ in
the limit, up to endpoints of measure zero. The bound
$`0<w<1/\sqrt d`$ keeps $u$ away from $-1$.

For each sign and each fixed $a=2,3$, the count in boxes of
$(\rho,w)$ and (10) is given by the following measure, times
independent probability Haar measure on (10), with total error
$o(X\log X)$ for fixed boxes.
```math
\frac{D}{\sqrt2}X\log X\,
      \frac{d\rho}{\sqrt\rho}\frac{dw}{\sqrt w},
\qquad 1/2\lt \rho\le1,\quad 0\lt w\lt 1/\sqrt d.                       \tag{14}
```
Here and below the two signs are counted using their respective
short directions, as in §2.

To check the normalization, the density of $t$ satisfying (7)
is $\chi$. The reciprocal derivative of $\rho$ in (13) times this
density is
```math
(1+o(1))\frac{8\sqrt d\,\gamma\chi X}
            {\Lambda A^2(1+u)^2}.
```
In fact the derivative has the displayed leading value inverted
without $\chi$, by the exact expression in (12) for the step of $k$
and $`L_0=(L+1/L)/2,\ L_1=(L-1/L)/(2\sqrt d)`$.
Rounding the interval endpoints costs $O(1)$ per line.
Integrating directions by (9) with
$`dA\,dB=A\,dA\,du/\sqrt d`$ therefore gives
```math
\frac{8DX}{\Lambda}\frac{dA}A
          \frac{du}{(1+u)^2}\,d\rho .
```
These are ordinary Riemann sums on dyadic ranges of $A$ with
uniform error $o(X)$ per range. Indeed after rescaling the dyadic
range to $1\le A/H_0\le2$, the weights are bounded and the box
boundaries given by (13) have measure zero. One may pass to any
subsequence with $\Lambda$ convergent in a compact positive interval,
then take small neighborhoods of the limiting boundaries.
This also handles $u=1$, $w=0$. The two height cutoffs may be
replaced by cutoffs on $A$ since $A\asymp H$, at a cost $O(X)$.

The radial integral in (6) is $(1/2-2\nu)\log X$. With
$`z=(1-u)/(1+u)>0`$ we have
```math
\frac{|du|}{(1+u)^2}=\frac{|dz|}{2}
         =\frac{\Lambda\,dw}{4\sqrt{2\rho w}}.
```
The dependence on $\Lambda$ cancels. Letting $\nu\downarrow0$
with the error bound of §2 proves (14).

## 5. Removing simultaneous hits

For each fixed $`e\in\mathcal D\setminus\{d\}`$, only $o(X\log X)$
of the counted points also have an exact test at $e$. Outside the
bounded-offset exceptions of §1 this would require, for one of
the boundedly many $a'$ of that label, that
```math
(2p_e-e)^2-e\big((2k-1)^2+15-8a'\big)
                  \quad\text{be a square}.                  \tag{15}
```
Take $W$ to be a product of finitely many distinct large odd
primes not dividing $de$ and choose $L\equiv1\pmod W$. At
$\ell\mid W$ the step of $k$ per unit $t$ equals
$AB/(2\gamma)$ modulo $\ell$. Thus when $AB\not\equiv0\pmod\ell$
the residues of $k$ are uniform as $t$ runs modulo $\ell$,
independently of (7). By (9) the fraction of bad directions is
$2/(\ell+1)$. These tests are independent across the chosen primes.
By §3, $p_e\bmod W$ is uniform independently of those residues and
of $`A_e=p_e/\sqrt e-k`$, since (10) is uniform and
$`p_e=\lceil\sqrt e(k+b_e)\rceil`$. To see the independence directly,
translating the uniform phase by $`\sqrt e\,b_e/W`$ and multiplying
by $W$ gives a uniform point on an interval of length $W$, whose
integer part modulo $W$ and fractional part are independent.

At a good direction at most two residues of $k$ make the subtracted
constant in (15) zero modulo $\ell$. For every other residue the
proportion of $p_e$ making (15) a square is at most
$(\ell+1)/(2\ell)$. Indeed $x^2-y^2=D_0$ with $D_0\ne0$ has
$\ell-1$ pairs by factoring, and at most two have $y=0$.
The limiting fraction surviving all tests is therefore at most
$\prod_{\ell\mid W}(1/2+O(1/\ell))$ by the Chinese remainder theorem.
First keep $W,\nu$ fixed and take $K\to\infty$, then let $\nu\downarrow0$.
Enlarging the
finite set of primes proves the claim, also after summing over
$e,a'$. The residue of $t$ giving a prescribed class of $k$ may
depend on the direction through $`C_0,E_0`$. This causes no loss,
since the cancellation estimate of §3 holds for any choice of
progression residues on each line, and the count in §4 has only
bounded rounding error per line for fixed $W$.

## 6. Counting runs and summing the ranges

We can now mark just the labels $d,4,1$ wherever they appear.
All other exact nonsquare hits have negligible measure by §5.
The all-target tests have shift-independent indices and lengths.
For $0\le\lambda\le4$ their prices satisfy
$`T_e-k=A_e+\alpha_e\lambda+O(k^{-1/2})`$ uniformly, as in
[Exact components](../inverse/sharp/exact-components.md), (3). Indeed every integer test has length
$p_e/e+O(\sqrt k)$, and one expands its price
$(p_e-cn)/\sqrt{(1-c)(e-c)}$ at $c=\lambda/k$ with that length $n$.
The two special labels follow directly from their formulas.
At $\lambda=4$ every line of labels $2,\ldots,7$ exceeds
$A_1$ by a fixed margin. Thus label 1 wins on a nonpure piece
for large $k$. The actual labels descend, and label 1 hits on all
its nonpure pieces, followed only by the final unmarked pure piece.

The actual path therefore agrees with the line comparison for
counting runs outside arbitrarily small neighborhoods of the
exceptional hyperplanes of equal intercepts at zero and triple
intersections. All have measure zero in (14) and (10), since only lines 1 and 4 are fixed.
Indeed each strict winning piece persists at an interior point,
each unused line stays strictly above the envelope on $`[0,4]`$,
and the descending path rules out repetitions.

For fixed $d$ multiply (14) by $P_d(w)$ and sum over the two
values of $a$ and the two signs. No leading term is counted twice
by §§1, 2 and 5. The upper bound $O(X\log X)$ on a dyadic range
permits summation first over finitely many ranges and then over
the geometric tail. Thus for all $k\le K$ the factor
$\int_{1/2}^1d\rho/\sqrt\rho$ becomes $\int_0^1d\rho/\sqrt\rho=2$.
The resulting coefficient of $X\log X$ is
```math
\frac{8\sqrt2}{\pi^2}\sum_{d=6,7}
             \int_0^{1/\sqrt d}P_d(w)\,\frac{dw}{\sqrt w}.
```
Finally $K=\sqrt{2Y}+O(1)$ gives (1).
