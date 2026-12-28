# XXVII H. The square condition saves a power in the peak window

Use the window (1) of [the sparse ties note](27-sparse.md),
with fixed width $D$. For every $`\varepsilon>0`$,
```math
\boxed{\#\{k\le Y:\text{some admissible budget has an extra tie}\}
                 \ll_{D,\varepsilon}Y^{1/8+\varepsilon}.}         \tag{1}
```
The proof combines two different descriptions of the same points.
The exact square produces a pair of rational numbers with a small
common denominator for their mixed monomials. A local determinant
puts the points on curves of bounded degree. Pell coordinates
then put their integer projections inside much shorter boxes.

Section 5 gives two supplementary finiteness results. They exclude
strongly unbalanced factorizations and too accurate an algebraic
third term. Finiteness of the entire set in (1) remains open here.

## 1. Two rational coordinates

Fix $d=2$ or 3 and put $\alpha=\sqrt d$. We use the necessary
conditions from Section 1 of the sparse ties note. On a shell
$K\le k\le2K$ put $T=\sqrt K$ and $A=\sqrt T$. Thus
```math
\begin{aligned}
P&=\alpha k+b_d+\gamma_d/\sqrt k+O_D(k^{-1}),\\
Q^2&=(2P-d)^2-4d k(k-1),\qquad
Q=2n-d=2\tau_d\sqrt k+O_D(1),\qquad n\equiv P\bmod d .
\end{aligned}
```
Set
```math
R=(P-n)/d,\quad S=2P-d-dR,\quad
\Theta=2P-d-\alpha(2k-1),\quad
h=2\alpha\rho_d,\quad g=4\tau_d\gamma_d .
```
Then $R,S$ are positive integers of order $T^2$,
$RS=k(k-1)$, $S-dR=Q$, and
```math
\Theta=h+g/Q+O_D(Q^{-2}),\qquad h\gt 0.            \tag{2}
```
In particular $h\notin\mathbb Q(\alpha)$, since the formula for
$\rho_d$ has a nonzero $\sqrt5$ coefficient.

Introduce
```math
t=k/R,\qquad s=(k-1)/R,\qquad \xi=t-\alpha,\qquad \zeta=s-\alpha .
```
These are auxiliary coordinates, so $t$ in this note is not the
original budget. The crucial identities are
```math
t-s=1/R,\quad ts=S/R,\quad
\Theta=R\xi\zeta,\quad Q-\alpha=R(t+\alpha)\zeta.
```
It follows that
```math
\xi=\frac{2\alpha\Theta}{Q-\alpha-\Theta}
    =\frac{2\alpha h}{Q}+O_D(Q^{-2}),\qquad
\zeta=\xi-\frac{\xi^2}{\Theta+\xi}
    =\phi(\xi)+O_D(T^{-4}),                                    \tag{3}
```
where
```math
\phi(X)=X-X^2/h+(1+g/(2\alpha h))X^3/h^2.
```
Indeed $1/Q=\xi/(2\alpha h)+O(\xi^2)$. The rational point $(t,s)$
determines the row since $k=t/(t-s)$.

For $0\le i,j\le N$ one has
```math
R^N t^i s^j\in\mathbb Z.                \tag{4}
```
Pair off $\min(i,j)$ factors using $ts=S/R$, then use $t=k/R$ or
$s=(k-1)/R$. The single power $R^N$ for this entire square of
monomials uses the exact discriminant equation.

## 2. The local determinant

Fix $`0<\eta<1/16`$. Divide the range $\xi\asymp T^{-1}$ into
$O_D(T^{1/8+\eta})$ intervals of length $T^{-9/8-\eta}$.
In one interval of center $\xi_0$ use coordinates
```math
X=\xi-\xi_0,\qquad Z=\zeta-\phi(\xi).
```
These are $O_D(T^{-a})$ and $O_D(T^{-b})$ with
$a=9/8+\eta$, $b=4$. In general the average of the smallest $L$
weights $a i+b j$, $i,j\ge0$ integers, counting multiplicities, is
at least
```math
\frac23\sqrt{2abL}-O_{a,b}(1).                 \tag{5}
```
Indeed the count up to $w$ is $w^2/(2ab)+O_{a,b}(w+1)$ by unit
squares in a triangle. Invert and sum.

Take $L=(N+1)^2$ points in the interval and form the square
matrix with rows $(R^N t^i s^j)_{0\le i,j\le N}$. Its determinant
is integral. Expand each column after removing the row factors
$R^N$ into monomials of $X,Z$. The coefficients are bounded for
fixed $N$. A nonzero determinant requires $L$ distinct monomials.
By (5) the absolute determinant is at most
```math
O_{N,D,\eta}(1)\,
T^{L\left(2N-\frac23\sqrt{9+8\eta}\,(N+1)+O_\eta(1)\right)}.
```
Choose $N$ sufficiently large in terms of $\eta$ and then $K$
large. The determinant vanishes. Thus all points in this interval
lie on a nonzero polynomial $F(t,s)=0$ of bidegree at most $(N,N)$.
This includes intervals with fewer than $L$ points.

Substitute $`t=k/R,\ s=(k-1)/R`$ and clear denominators to get
a nonzero polynomial in $k,R$, using the rational inverse from
Section 1. Eliminate $R$ with
```math
dR^2-(2P-d)R+k(k-1)=0.
```
The resultant is a nonzero polynomial in $k,P$ of degree bounded
in terms of $N$. Indeed the latter equation is irreducible as a
primitive linear polynomial in $P$ over the ring of polynomials
in $k,R$ and cannot divide a polynomial independent of $P$.

## 3. Small boxes in the integer plane

Use the Pell map in Section 2 of the sparse ties note. Recall
that $p^2-dq^2=1$, $q\asymp A^3$, and $(P,k)$ maps invertibly to
the integer pair
```math
(qP-pk,\ pP-dqk).
```
For $`x=k/K\in[1,2]`$ the image is a translate of
```math
A\,L(x,x^{-1/2})^{\mathsf T}+O_D(A^{-1}),     \tag{6}
```
where $L$ and $L^{-1}$ are bounded uniformly. By (3) and the
expansion of $Q$,
```math
\xi=\frac{\alpha h}{\tau_d T\sqrt x}
             +O_D(T^{-2}).
```
In one interval of Section 2 the $x$ range therefore has length
$O_D(T^{-1/8-\eta})$. By (6) the integer pairs lie in a box of side
$O_D(T^{3/8-\eta})$ on a plane algebraic curve of bounded degree.
Split that curve into irreducible factors over $\mathbb C$.

**Lines.** Each line contains only $O_D(1)$ points of the full
tube (6), by the line estimate of the sparse ties note. A nonreal
line can contribute at most one real point.

**Degrees at least three.** The elementary plane curve estimate
proved below gives $O_{D,\eta,\varepsilon}(T^{1/8+\varepsilon})$
integer points on each such factor.

**Conics with nonsingular quadratic part.** Each irreducible conic
of this kind contributes $O_{D,\eta,\varepsilon}(T^\varepsilon)$
points, by the uniform norm argument below.

**Parabolas.** Undo the translation and linear transformation in
(6), dividing by $A$. Points now lie within $O_D(A^{-2})$ of
$(x,x^{-1/2})$. The quadratic part remains singular. Normalize the
transformed conic
```math
aX^2+bXY+cY^2+d'X+eY+f=0
```
to coefficient norm one, so $b^2=4ac$. On putting $z=\sqrt x$ and
multiplying by $z^2$, the parameters of the points satisfy
```math
|a z^6+d'z^4+bz^3+fz^2+ez+c|\ll_D A^{-2},
                    \qquad 1\le z\le\sqrt2.                 \tag{7}
```
The polynomial cannot have a root of multiplicity at least five
at any $z_0$ in this interval. Such a polynomial would have to be
$`a(z-z_0)^5(z+5z_0)`$ with $a\ne0$ by the missing fifth power.
Then $b=40az_0^3$, $c=-5az_0^6$, contradicting $b^2=4ac$.
Compactness gives a uniform positive lower bound for the maximum
of the absolute values of the polynomial and its first four
derivatives. Split at the points where any of these absolute
values crosses half this lower bound. There are boundedly many
pieces. On a piece with the $`j`$th derivative bounded away from
zero, $1\le j\le4$, each interval satisfying (7) has length
$O_D(A^{-2/j})$ by taking a $`j`$th finite difference on equally spaced
points. There are boundedly many such intervals by the degree.
Consequently the original integer points are in $O(1)$ boxes of
side $`O_D(A^{1/2})=O_D(T^{1/4})`$. The degree-two plane curve estimate
gives $O_{D,\varepsilon}(T^{1/8+\varepsilon})$ points.

Thus each interval contributes $O_{D,\eta,\varepsilon}(T^{1/8+\varepsilon})$
rows and the shell contributes $O_{D,\eta,\varepsilon}(T^{1/4+\eta+\varepsilon})$.
Taking $\eta$ and the internal error exponents sufficiently small
and summing dyadically proves (1).

## 4. Uniform plane curve estimates used in Section 3

We supply proofs to make clear the uniformity in the moving curves.

**Plane curve bound.** On an irreducible plane curve of degree
$e\ge2$, the number of integer points in any box of side $B\ge2$
is $O_{e,\varepsilon}(B^{1/e+\varepsilon})$. Here is a determinant
proof of this form of the Bombieri–Pila bound. If the curve is
not proportional to its complex conjugate, their intersection
has bounded size by Bézout. Otherwise take real coefficients.

Translate and scale the box to a unit square. For any fixed $M$,
the part of the curve there splits, apart from $O_{e,M}(1)$ points,
into $O_{e,M}(1)$ graphs $y=f(x)$, interchanging the axes as
necessary, with $`|f'|\le1`$ and the derivatives through order
$M+1$ of constant sign or identically zero. Indeed cut at the
boundary, singularities, horizontal and vertical tangencies, slopes
$\pm1$, and zeros of the successive implicit derivative numerators
in either coordinate. These polynomial numerators have bounded
degrees for fixed $e,M$, and one discards identically vanishing
conditions. Bézout bounds the cuts. Slicing at their coordinates
gives at most $e$ graphs on each regular strip.

On each graph take dyadic subintervals of length comparable to
their distance $\delta$ from the nearer endpoint. Omit endpoint
pieces of length $O(B^{-1})$, each containing $O(1)$ points by
horizontal spacing. There are $O(\log B)$ retained intervals.
On them $`|f^{(j)}|\ll_M\delta^{1-j}`$ for $1\le j\le M$.
For instance use the $`(j-1)`$st finite difference of $f'$ on a
segment of length comparable to $\delta$ on the side where
$`|f^{(j)}|`$ is larger, by monotonicity. After rescaling each
interval to unit length, derivatives through $M$ are bounded.

Choose an auxiliary degree $l\ge e$. Among the monomials of total
degree at most $l$ keep those not divisible by the leading monomial
of the curve equation in graded lexicographic order. Their number
and sum of degrees are
```math
m=e l+O_e(1),\qquad S=e l^2/2+O_e(l).
```
Use $M=m$. The determinant of these monomials at $m$ integer points
equals $B^S$ times the determinant in unit coordinates, since the
set is closed under taking divisors and translations are triangular.
Within a parameter subinterval of length $\Delta$ the latter
determinant is $O_{e,l}(\Delta^{m(m-1)/2})$. This follows by
successive divided differences in the parameter and the derivative
bounds. Take $\Delta=B^{-1/e-\varepsilon/2}$ and $l$ sufficiently
large. The integer determinant vanishes for large $B$. Hence on each
such subinterval a nonzero auxiliary polynomial vanishes on all
the points and is not a multiple of the original polynomial by
its leading monomial. Bézout gives $O_{e,l}(1)$ points there.
Summation and absorption of the logarithm give the bound.

**Conics of nonzero quadratic discriminant.** Translate the box by
an integer vector so that all coordinates are $O(B)$. If an
irreducible conic contains at least five integer points, the
quadratic interpolation matrix at five of them has rank five,
since two independent conics cannot meet at these five points.
Its minors give an integral equation of height $B^{O(1)}$.
For a nonsingular quadratic part, completing squares and clearing
denominators gives an injective affine map on these points to
```math
X^2-LY^2=M,
```
with nonzero integers $L,M$ and all quantities of size $B^{O(1)}$.
Indeed one first translates to the rational center and diagonalizes
the nondegenerate binary quadratic part, using a shear if both pure
square coefficients vanish. The centered constant is nonzero by
irreducibility. All operations use boundedly many rational operations.

If $L$ is a square, factor and use the divisor bound. Otherwise
absorb square factors into $Y$ so that $L$ is squarefree. Divide
out the gcd of $X,Y$, whose square divides $M$, leaving a primitive
equation with right side $M'$. Then $Y$ is invertible modulo $`|M'|`$,
and $X/Y$ there is a square root of $L$. There are
$O_\varepsilon(B^\varepsilon)$ possible residues by the prime-power
root count and the divisor bound. At an odd prime not dividing $L$
there are at most two roots, at 2 at most four, and for a prime
dividing squarefree $L$ there is no root modulo its square.
Two primitive solutions with the same residue have quotient a
norm-one unit of $`\mathbb Z[\sqrt L]`$, by multiplying by the
conjugate and dividing by $M'$. For $`L<0`$ there are boundedly
many such units. For $`L>0`$, distinct positive unit values have
a uniform multiplicative separation since a norm-one unit above
one and its inverse have integral sum at least three. Solutions
and their inverses are polynomially bounded in $B$, so each
residue gives $O(\log B)$ possibilities including signs. This
proves the asserted $O_\varepsilon(B^\varepsilon)$ bound after
rescaling the internal exponents.

## 5. Two finiteness consequences of the same rational coordinates

Every sufficiently large extra tie has the factorization
```math
k=ab,\quad R=ac_0,\quad k-1=c_0 e,\quad S=be,
    \qquad ab-c_0e=1,
```
where $a=\gcd(k,R)$. This follows from $R\mid k(k-1)$ by
coprimality. In particular $`t=b/c_0,\ s=e/a`$.

**Balance.** For every $`\varepsilon>0`$ all four factors are
eventually between $k^{1/3-\varepsilon}$ and $k^{2/3+\varepsilon}$.

**Third term.** For a fixed real algebraic number $J$ and fixed
$`\nu>1/2`$, there are only finitely many extra ties satisfying
```math
|\Theta-h-g/Q-J/Q^2|\ll Q^{-2-\nu},               \tag{8}
```
with any fixed implied constant. These assertions use the subspace
theorem from [Part XI](11-counting.md), §4. The finite
exceptional sets are not computed here.

### Forcing an algebraic relation

When $\xi\ll T^{-a_1}$ and
$Z=\zeta-\Phi(\xi)\ll T^{-a_2}$ for a fixed algebraic-coefficient
polynomial $\Phi$, consider all monomials $t^i s^j$ of bidegrees
$`i\le N,\ j\le M`$, with a common multiplier $H$ making the
coordinates integral. Expand in $\xi,Z$. Among the coefficient
functionals on this space, taken in increasing weight
$`a_1i+a_2j`$ of the expansion monomials, keep each that adds rank.
They reach full rank since the substitution is invertible. Gaussian
elimination gives a basis of polynomials with distinct first
expansion monomials, breaking weight ties in a fixed order.
The resulting independent algebraic linear forms on the integral
vector have sizes $O_{N,M}(H T^{-w})$ for these distinct weights
$w$. Their mean weight obeys (5) with $L=(N+1)(M+1)$.

For balance, suppose $c_0\le k^{1/3-\varepsilon}$ infinitely often.
Take $(N,M)=(2l,l)$, $H=R^l c_0^l$ and use (3), with
$`(a_1,a_2)=(1,4)`$. The mean weight is at least $8l/3-O(1)$,
whereas $H\ll_l T^{(8/3-2\varepsilon)l}$. When $a$ is the small
factor interchange the two degrees and take $H=R^l a^l$.
These are valid denominators by (4). Since $b\asymp c_0$,
$e\asymp a$ and $ac_0\asymp k$, the other claimed bounds follow
from the same assertions with a smaller $\varepsilon$.

For (8), the identity
```math
1/Q=\frac{\xi}{(2\alpha+\xi)\Theta+\alpha\xi}
```
and (8) expand $\Theta$ as an algebraic-coefficient polynomial in
$\xi$ through degree two with error $O(\xi^{2+\nu'})$, where
$\nu'=\min(\nu,1)$. This follows by inserting $\Theta=h+O(\xi)$
first, then its linear approximation. Hence
$\zeta=\xi-\xi^2/(\Theta+\xi)$ has an algebraic polynomial
approximation through degree four with error $O(\xi^{4+\nu'})$.
Take $N=M=l$, $H=R^l$ and weights $(1,4+\nu')$. The mean weight
is at least $`\frac23\sqrt{8+2\nu'}\,l-O(1)`$, strictly greater than
$2l$ for large $l$, while $H\ll_l T^{2l}$.

In either case, for sufficiently large fixed $l$, the product of
the forms is smaller than a negative power of $T$ and the height
is polynomially bounded in $T$. The subspace theorem gives a fixed
nonzero rational polynomial relation $F(t,s)=0$ along an infinite
subsequence if the respective exception occurs infinitely often.

### Excluding every fixed algebraic relation

Choose an irreducible factor over $\mathbb Q$ still vanishing
infinitely often. Denote it by $F$ and let $e$ be the sum of its
two degrees. The points are distinct since they determine $k$.
In particular $F(t,t)$ is not identically zero. In local coordinates
write
```math
r=\frac{s-t}{\xi^2}\longrightarrow r_0=-1/h,\qquad
F(\alpha+\xi,\alpha+\xi+\xi^2 r)=\xi^j G(\xi,r),
```
where $G(0,r)$ is a nonzero polynomial of degree at most $j/2$.
Then $G(0,r_0)=0$. Let its multiplicity there be $m$. Because
$r_0\notin\mathbb Q(\alpha)$ its conjugate over that field has
the same multiplicity, so $2m\le j/2$. The rational polynomial
$F(t,t)$ has roots at $\alpha$ and $-\alpha$ of orders at least
$j$, hence $2j\le e$. In all,
```math
1\le m\le e/8.                    \tag{9}
```

Take the space of polynomials of bidegree at most $(N,N)$ modulo
multiples of $F$. For large $N$ its dimension is
$L=eN+O_F(1)$ by subtracting the dimension of the multiples.
Choose a basis among the original monomials and evaluate them
at $(t,s)$ with common multiplier $R^N$, giving integral vectors.

On the span of the chosen basis, vanishing to order $l$ along
these points costs at most $ml$ algebraic linear conditions.
Here is the elementary construction. Substitute
$`t=\alpha+\xi,\ s=\alpha+\xi+\xi^2r`$ into a polynomial of the
span. Reduce the constant coefficient in $\xi$ modulo $G(0,r)$
in the ring of rational functions regular at $r_0$. The remainder
can be taken to be its Taylor polynomial of degree below $m$
in $r-r_0$, since $G(0,r)/(r-r_0)^m$ is a unit there.
Subtract the remainder and the corresponding regular multiple
of $G(\xi,r)$, then divide by $\xi$ and repeat. After $l$ steps
the remainders have at most $ml$ coefficients, linear and algebraic
in the original polynomial coefficients. If all vanish, evaluation
at $G(\xi,r)=0$ is $`O_l(|\xi|^l)`$ as $r\to r_0$.
The conditions are nested as $l$ increases.

Choose an algebraic basis adapted to these nested kernels. The
mean guaranteed order is at least $L/(2m)-O(1)$, by summing
$\max(L-ml,0)$ over positive integers $l$ and dividing by $L$.
By (9) this is at least $4N-O_F(1)$, while the common multiplier
is only $O_N(T^{2N})$. A second application of the subspace
theorem yields another rational polynomial relation on an infinite
subsequence. It is not a multiple of $F$ by the choice of basis.
This contradicts the finiteness of the intersection of two coprime
plane curves, completing both finiteness proofs.
