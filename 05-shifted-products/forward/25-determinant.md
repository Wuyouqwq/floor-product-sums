# XXV B. Three integer representations and a determinant estimate

[Part XXV E](25-grouped.md) uses Sections 1–2 below to improve
the general three-row exponent to $15/32$ and the exponent with
exactly two equal offsets to $11/24$. The argument on this page
also gives a self-contained bound without the Subspace Theorem.

Let $`\mathcal D=\{1,2,3,5,6,7\}`$. A representation of $M$ in
row $d\in\mathcal D$ means
```math
2(M-z_d)=R_d(2V_d+d(R_d-1)),\qquad
p_d=dR_d+V_d,\qquad R_d\gt 0,\quad |V_d|\le C M^{1/4},           \tag{1}
```
with integral parameters and $`|z_d|\le C`$. The constant $C$ is
fixed. In particular $p_d=\sqrt{2dM}+O(1)$, since
```math
(2p_d-d)^2-(2V_d-d)^2=8d(M-z_d).
```
These conditions hold for the two integer hits in the
[component bound](../inverse/sharp/exact-components.md#5-how-many-targets-have-a-hit).
The [block description](../inverse/sharp/exact-density.md#2-parametrizing-the-rare-targets)
allows the offsets $`0\le z_d<m_d`$ with $m_d=1,2,3,4,4$ in the
five nonsquare rows, up to the bounded endpoint choices.
Fixed tails also have (1) with bounded $V_d$, by using the
residue of $p_d$ as $V_d$. The targets $C(k)+1,C(k)+2,C(k+1)$
use $d=1$, $V_1=0$, with $R_1=k,k,k+1$ respectively.

**Bounds.** Count representations, which also bounds the number
of distinct targets $M\le Y$.

* For two distinct rows $d,e$ with $`z_d\ne z_e`$ the count is
  $O(\sqrt Y)$. With equal offsets it is $O(\sqrt Y\log(2Y))$.
  If one $V$ is bounded, either count is $O_\epsilon(Y^{1/4+\epsilon})$.
* For three distinct rows the count is
  $O_\epsilon(Y^{1/2-1/896+\epsilon})$, including equal offsets.
  In the equal-offset case Section 5 gives the stronger elementary
  bound $O_\epsilon(Y^{3/8+\epsilon})$.

All constants may depend on $C$. No winning-price assumption is
needed. We prove the three-row bound first for targets with a
specified pair of representations and at least one representation
in the third row. For a fixed $M$ that third row has only $O(1)$
possibilities, by the formula for $p_d$ and the square identity.
Sections 2–4 deal with a pair of unequal offsets. Section 5 handles
the remaining rank-one case by a positive overcount.

## 1. An integral change of scale

Work on $`H^4\le M<2H^4`$ with large $H$, fixing the rows and offsets.
Choose the first two rows with unequal offsets whenever possible.
Put $D=de$ and
```math
A=\begin{pmatrix}u&v\\w&x\end{pmatrix}
  =\begin{pmatrix}
     R_d&R_e\\ 2V_e+e(R_e-1)&2V_d+d(R_d-1)
    \end{pmatrix},
\qquad \det A=T=2(z_e-z_d).
```
Choose $`\xi=a+b\sqrt D>1`$ with $a,b$ positive integers and
$a^2-Db^2=1$. To see existence, the pigeonhole approximation
$`|p-q\sqrt D|<1/q`$ gives infinitely many positive pairs of
bounded nonzero norm. Two with the same norm and the same
residues modulo its absolute value have quotient in
$`\mathbb Z[\sqrt D]`$ of norm one. Take the larger divided by
the smaller. Define
```math
P=\begin{pmatrix}a&b\\Db&a\end{pmatrix},\qquad
Q=\begin{pmatrix}a&eb\\db&a\end{pmatrix},\qquad
B=P^{-n} A(Q^{-n})^{\!t},\qquad H\le \xi^{2n}\lt \xi^2H .
```
This is an integral bijection preserving determinant. To measure
its effect, use the four linear coordinates of a matrix
```math
J=\frac{du+x}{\sqrt d},\quad K=\frac{ev+w}{\sqrt e},\quad
R=\frac{x-du}{\sqrt d},\quad S=\frac{w-ev}{\sqrt e}.
```
Direct multiplication shows that $J+K,J-K,R,S$ are multiplied
respectively by $\xi^{-2n},\xi^{2n},1,1$. At $A$,
$J+K\asymp H^2$ and $R,S=O(H)$. The identity
```math
4T=(J+K)(J-K)-R^2+S^2
```
gives $J-K=O(1)$. Thus $`|B|\asymp H`$, in the maximum norm.
Conversely the coefficients of $u,v,w,x$ as integral linear forms
in $B$ are $O(H)$.

For fixed $T\ne0$ there are $O_T(H^2)$ integral matrices in this
box. The gcd $g$ of the entries of the first column divides $T$.
For the primitive column of maximum norm $m$ there are $O(m)$
choices. The possible second columns form a progression of that
step, giving $O(1+H/m)$ choices. Sum to $O(H)$ in $m$.
At $T=0$ allow also $O(H/m)$ choices of $g$, giving
$O(H^2\log H)$, including the zero first column.
If $V_d$ is bounded then $`B_{22}-dB_{11}=2V_d-d`$ is bounded.
For each $B_{11}$ factor
$`B_{12}B_{21}=B_{11}B_{22}-T`$. The divisor bound gives
$O_\epsilon(H^{1+\epsilon})$ in total. A zero right side occurs
for only boundedly many $B_{11}$ and costs $O(H)$.
For bounded $V_e$ interchange the rows of the problem.
Here and below the elementary divisor bound follows by absorbing
$j+1$ into $p^{\epsilon j}$ at all sufficiently large primes,
and using a constant for each remaining prime. This proves the
pair bounds by dyadic summation.

## 2. A Fourier estimate on a determinant surface

Write $\mathrm e(t)=\exp(2\pi i t)$ and $`\|\Theta\|`$ for the
maximum of the distances of the four entries to the nearest integer.
Let $W$ be smooth, supported in a fixed compact subset of
$\mathbb R^4$ away from zero, with uniformly bounded derivatives.
For fixed $T\ne0$ suppose
```math
\|q\Theta\|\ge H^{-3/4}\qquad(1\le q\le H^{1/8}).        \tag{2}
```
Then, with the entrywise scalar product,
```math
\sum_{\det B=T} W(B/H)\,\mathrm e(\Theta\cdot B)
                   \ll_\epsilon H^{2-1/32+\epsilon}.          \tag{3}
```
Matrices in such sums are integral. We include a proof to make
the required power saving independent of spectral estimates.

**A divisor identity.** Take smooth $\omega$ supported in $(1,2)$
with integral 1 and $`Z_H=\sum_{j\ge1}\omega(j/H)=H+O(1)`$.
Put
```math
h(x,y)=\sum_{j\ge1}
       \frac{\omega(xj)-\omega(|y|/(xj))}{xj}.
```
For an integer $m$, sum
$`\omega(r/H)-\omega(|m|/(rH))`$ over all positive divisors $r$
of $m$. At $m=0$ all $r$ divide it and the result is $Z_H$.
Otherwise the terms cancel by complementary divisors. Inserting
the additive characters for $r\mid m$ and reducing their fractions
to lowest terms gives exactly
```math
[m=0]=\frac1{H Z_H}\sum_{q\ge1}\sum_{a\bmod q}^{*}
      \mathrm e(am/q)\, h(q/H,m/H^2),                        \tag{4}
```
where a star denotes unit classes.

On $`|y|\le C_0`$, $h$ vanishes for $x$ above a fixed constant,
and for each integer $j\ge0$,
```math
\int_{-C_0}^{C_0}|\partial_y^j h(x,y)|\,dy
     \ll_j x^{-j}.                            \tag{5}
```
For $`|y|\le2x`$ use the pointwise bound $O_j(x^{-1-j})$ directly.
Else the two sums defining $h$ are
$\sum f(xr)$ and $`|y|^{-1}\sum g(xr/|y|)`$ with
$f(t)=\omega(t)/t$, $g(t)=\omega(1/t)/t$ on $`t>0`$, extended by
zero. Their integrals agree. For a smooth compactly supported
function $F$ one has
```math
\sum_{r\in\mathbb Z}F(\rho r)
=\rho^{-1}\left(\int F+O_A(\rho^A)\right)
```
by the Fourier series of its periodization and integration by
parts. Thus the main terms cancel. For derivatives of order $`j>0`$
the second sum uses $`|y|^{-1-j}`$ and another smooth function of
integral zero, by differentiating the rescaling. The error is
$`O_{A,j}(x^{-1}|y|^{-j}(x/|y|)^A)`$, with the additional
$O_A(x^{A-1})$ for $j=0$. Integration proves (5).

**The real integral.** Set
```math
I_q(\eta)=\int_{\mathbb R^4} W(X)
    h(q/H,\det X-T/H^2)\,\mathrm e(-\eta\cdot X)\,dX .
```
Uniformly for $q\ll H$ we have both bounds
```math
|I_q(\eta)|\ll_A (1+q|\eta|/H)^{-A},
\qquad |I_q(\eta)|\ll (1+|\eta|)^{-1}.                      \tag{6}
```
Partition the support into patches where one entry stays away
from zero. On a patch with $`|X_{11}|\gg1`$, write
$X=(a,b,c,(bc+y+T/H^2)/a)$, with Jacobian $`1/|a|`$.
Thus (5) bounds the integral of the absolute value of each
order-$j$ derivative of the original amplitude by $O_j((H/q)^j)$.
This gives the first estimate by integration by parts.
For the second, hold $y$ fixed. If $`|\eta_{22}|`$ is below a
sufficiently small multiple of $`|\eta|`$, one of the other three
phase derivatives is bounded below in absolute value by a constant
times $`|\eta|`$. Integrate once in that variable. Otherwise integrate
in $b$ to get $`O((1+|\eta_{12}+\eta_{22}c/a|)^{-2})`$, then
integrate in $c$. In either case apply (5) with $j=0$.
The other patches work by permutation.

**Complete sums.** Denote by
```math
S(a,b;q)=\sum_{r\bmod q}^{*}\mathrm e((ar+b\bar r)/q)
```
the sum with $\bar r$ the multiplicative inverse. For fixed
$a\ne0$ we need only
```math
|S(a,b;q)|\ll_{a,\epsilon} q^{3/4+\epsilon}        \tag{7}
```
uniformly in $b$. For a prime $p$, summing the fourth power of
the absolute value over both arguments gives at most $3p^4$.
Indeed orthogonality leaves $p^2$ times the number of quadruples
of units with $r+s=t+u$ and $1/r+1/s=1/t+1/u$. For nonzero
sum the products agree and there are at most two choices of
the second pair. For zero sum there are at most $p^2$ quadruples.
When one argument is a unit, multiplication and inverse multiplication
of the arguments by a common unit give $p-1$ distinct pairs with
the same sum, proving the prime estimate.

For $p^j$, $j\ge2$, suppose first that $a$ is a unit, interchanging
the arguments if necessary. Write $r=y+p^{\lceil j/2\rceil}t$.
Summing over $t\bmod p^{\lfloor j/2\rfloor}$ forces
$ay^2\equiv b\bmod p^{\lfloor j/2\rfloor}$ by linear expansion
of the inverse. There are at most four unit roots modulo that
power. At odd primes lift simple roots, and at 2 use that of
the difference and sum of two odd roots one has valuation exactly
one, so the roots agree up to sign modulo the preceding power.
The bound is $4p^{\lceil j/2\rceil}\le4p^{3j/4}$.
Common prime powers dividing both arguments and the modulus can
first be removed at cost their size, including a trivial bound
if the entire prime power divides both. Chinese remaindering
multiplies the sums with arguments changed by units. The common
factor costs at most $`|a|`$, and the product of the absolute
constants is absorbed by the divisor bound. This proves (7).

Apply (4) with $m=\det B-T$ and periodize in each residue class
of $B\bmod q$. The four-dimensional complete sum is
```math
\sum_{X\bmod q}\mathrm e((a\det X+U\cdot X)/q)
                  =q^2\mathrm e(-\bar a\det U/q),
```
by summing over the first row. Thus the left side of (3) equals
```math
\frac{H^3}{Z_H}
\sum_{q\ll H}q^{-2}\sum_{U\in\mathbb Z^{2\times2}}
      S(-T,-\det U;q)\ I_q\big(H(U/q-\Theta)\big).             \tag{8}
```
The first estimate of (6) bounds the sum of absolute integral
weights over $U$ by $O(1)$ for each $q$. Hence $`q>H^{1/8}`$ costs
$O_\epsilon(H^{2-1/32+\epsilon})$ by (7).
For $q\le H^{1/8}$ the argument of $I_q$ has size at least
$H^{1/8}$ by (2). Taking the geometric mean of the two estimates
of (6) gives a summable majorant
$`O(H^{-1/16}(1+|U-q\Theta|)^{-5})`$. This proves (3).

## 3. A quantitative external phase

Take $`f\in\mathcal D\setminus\{d,e\}`$, $\alpha=\sqrt{f/d}$,
and define $p_d=(du+x+d)/2$ on all integral $B$ by the inverse
change of variables in Section 1. We allow half-integers in this
extension. For $1\le r\le H^{1/8}$, fix any two residue conditions
$`u\equiv u_0,\ x\equiv x_0\bmod r`$ and an interval $I$ on the
unit circle. With $W\ge0$ as above, uniformly,
```math
\sum_{\substack{\det B=T\\u\equiv u_0,\ x\equiv x_0\bmod r}}
W(B/H)\left(\mathbf1_{\{\alpha p_d/r\}\in I}-|I|\right)
                   \ll_\epsilon H^{2-1/32+\epsilon}.           \tag{9}
```
The estimate is absolute and requires no count of the matrices
in the given residue class.

Indeed write $\xi^{2n}=U+V\sqrt D$. The coefficient matrix of
$du+x$ in $B$ is
```math
(P^n)^t\operatorname{diag}(d,1)Q^n
 =\operatorname{diag}(d,1)Q^{2n}
 =\begin{pmatrix}dU&DV\\dV&U\end{pmatrix}=C_n.
```
After inserting additive characters for the two congruences,
any Fourier mode $`1\le|\ell|\le H^{1/8}`$ in (9) therefore uses,
apart from a constant, a frequency
```math
\Theta=(\ell\alpha C_n+J)/(2r)
```
with $J$ an integral matrix. We verify (2) even for arbitrary $J$.
Otherwise for some $q\le H^{1/8}$ there would be integers $m,l$
with
```math
|q\ell\alpha U-m|+|q\ell\alpha dV-l|\ll H^{-5/8}.
```
Set $Z=(m+l\sqrt D/d)/(U+V\sqrt D)$. This gives
$`|Z-q\ell\alpha|\ll H^{-13/8}`$. For the conjugate of $Z$ use
the same two approximations in the numerator with the opposite
sign. Its denominator is $\xi^{-2n}\asymp H^{-1}$, so this
conjugate is $O(H^{3/8})$. Both conjugates of $q\ell\alpha$
are $O(H^{1/4})$.

The quadratic fields of $\alpha$ and $\sqrt D$ are distinct
because the three squarefree indices are distinct. The number
$d(Z-q\ell\alpha)$ is nonzero and integral over $\mathbb Z$,
since $\xi$ is a unit and $d\alpha=\sqrt{df}$. Multiplying its
four signed conjugates gives a nonzero integer of absolute value
$O(H^{-13/8+9/8})$, impossible. Thus (3) applies. The normalized
congruence characters have total coefficient norm one.

Smooth the interval from above and below by enlargement and
contraction by $\rho=H^{-1/32}$ followed by convolution with
a smooth probability kernel supported on $`[-\rho,\rho]`$.
The mean errors cost $O(\rho H^2)$ by Section 1. The nonconstant
coefficients are $`O(1/(|\ell|(1+\rho|\ell|)^2))`$ by integration
by parts. Up to $H^{1/8}$ apply (3), losing at most a logarithm.
The remaining tail costs $O(H^2(\rho H^{1/8})^{-2})$ trivially.
This proves (9), with either convention for interval boundaries.

## 4. The third square

The third integer $p_f$ must be $\lfloor\alpha p_d\rfloor+j$
for one of boundedly many integers $j$. Fix $j$ and the three
offsets. By (1) the following integer must be a square, with zero
allowed.
```math
L_B=(2\lfloor\alpha p_d\rfloor+2j-f)^2-A_B,\qquad
A_B=4f\big(ux+2(z_d-z_f)\big).
```
Choose a nonnegative smooth majorant $W(B/H)$ as in Section 2,
equal to one on all the original matrices, with $u,x\asymp H^2$
throughout its support. Such cutoffs are uniform since $u/H^2$
and $x/H^2$ are linear forms in $B/H$ of bounded coefficients.
In particular $`|A_B|\asymp H^4`$ on this support.

Let $P_0=H^{1/224}$ and let $\mathcal P$ consist of the odd
primes in $`(\sqrt{P_0},P_0]`$, with $`J_0=|\mathcal P|`$.
We have $`J_0\gg P_0/\log P_0`$. Indeed the exponent of each prime
in $\binom{2m}{m}$ is at most $\lfloor\log(2m)/\log p\rfloor$
by the factorial valuation formula, so
$4^m/(2m+1)\le(2m)^{\pi(2m)}$. Take $2m$ just below $P_0$
and discard the primes up to $\sqrt{P_0}$.

For a prime $p$ use the quadratic character $\chi_p$ with
$\chi_p(0)=0$, and put $`F_p(v)=\chi_p(v)+[p\mid v]`$.
It is bounded by one in absolute value and is one at every
square. Thus our count is bounded by
```math
\sum_{\det B=T}W(B/H)
     \left(\frac1{J_0}\sum_{p\in\mathcal P}F_p(L_B)\right)^2.
```
Equal primes cost $O(H^2/J_0)$. For distinct $p,p'$ set $r=pp'$.
At fixed $u,x\bmod r$, the product depends only on the bin
of $`\{\alpha p_d/r\}`$ among the $r$ equal half-open intervals,
since that bin gives $\lfloor\alpha p_d\rfloor\bmod r$.
Apply (9) to all $r^2$ choices of residues and all $r$ bins.
The total error for this prime pair is
```math
O_\epsilon(r^3 H^{2-1/32+\epsilon}).
```
The remaining sum has the original matrix weights, with the
product replaced by its bin average. By Chinese remaindering
this is $`\mu_p(A_B)\mu_{p'}(A_B)`$, where
```math
\mu_p(A)=p^{-1}\sum_{y\bmod p}F_p(y^2-A),\qquad
|\mu_p(A)|\le
\begin{cases}
1/p & p\nmid A,\\
1   & p\mid A .
\end{cases}
```
Indeed for $p\nmid A$ the equation $(y-z)(y+z)=A$ has $p-1$
solutions, so the character sum alone is $-1$, and there are
zero or two roots of $y^2=A$.

For each individual $B$ only $O(1)$ primes of $\mathcal P$ divide
$A_B$, since its nonzero size is $O(H^4)$. This gives an upper
bound $`O(H^2(P_0^{-1/2}+1/J_0)^2)`$ for the averaged off-diagonal
main term. Adding the diagonal and the error gives
```math
O_\epsilon\left(H^2\frac{\log P_0}{P_0}
           +P_0^6 H^{2-1/32+\epsilon}\right)
                 =O_\epsilon(H^{2-1/224+\epsilon}).
```
Summing the dyadic target ranges proves the asserted bound when
the offsets are not all equal.

## 5. Three equal offsets

Here is a shorter argument for this case. Use $M\asymp X^4$ on this shell and reserve $H$ below
for a factor of the common product. Put $`S_i=d_i(R_i-1)+2V_i`$ in the three rows
and note $`S_i/R_i=d_i+O(1/X)`$.
Treat the three labels as $d_i$, $i=1,2,3$. The three products $`R_iS_i`$ coincide. They can be written
```math
R_i=H b_i a_j a_k,\qquad S_i=G a_i b_j b_k,
                 \qquad \{i,j,k\}=\{1,2,3\}.
```
Indeed for each prime distribute its occurrences in the common
product among eight classes. Each occurrence belongs to either
$R_i$ or $S_i$ in each of the three factorizations. The two
constant choices give $H,G$ and the other six give $`b_i,a_i`$.
Extract the gcd from each of the four pairs
$`(H,G),(b_i,a_i)`$ and denote the product of these gcds by $g$.
Each $`R_i,S_i`$ acquires the same factor $g$. We now use the
primitive pairs, with ratios $r_0=H/G$, $`r_i=b_i/a_i`$. Then
```math
r_i/r_0=\sqrt{d_jd_k}\,(1+O(X^{-1}))
```
by multiplying $`S_j/R_j`$ and $`S_k/R_k`$. Hence the quotient
of **any** two distinct ratios is within relative $O(X^{-1})$
of a fixed positive quadratic irrational.

Put the eight variables into dyadic intervals. Sort the products
of the two side lengths of each pair as $`x_0\le x_1\le x_2\le x_3`$,
relabeling the ratios accordingly. Then
$\prod x_i\asymp X^4/g^2$. Consider the first two ratios.
The unreduced numerator and denominator of their quotient both
have size $`L\asymp\sqrt{x_0x_1}`$. Write them as $u,v$. The condition
$`|u-\theta v|\ll L/X`$ with $\theta$ quadratic irrational requires
$L^2\gg X$ and admits $O(L^2/X)$ pairs. For $L\le X$ this follows
by spacing $`\|\theta n\|\gg 1/L`$ for $`0<|n|\ll L`$, and for $`L>X`$
by the interval length. There are $O_\varepsilon(X^\varepsilon)$
factorizations into the original four integers by the divisor bound.
In particular $x_1\gg\sqrt X$.

Once these are fixed, each of the other two primitive ratios
lies in a relative interval of length $O(1/X)$. For numerator
and denominator sizes $A,B$, distinct ratios are separated by
$\gg1/B^2$. Thus the number of choices is $O(1+AB/X)$.
For fixed $g$ and boxes the count is therefore bounded, up to
$O_\varepsilon(X^\varepsilon)$ factors, by
```math
\frac{x_0x_1}{X}(1+x_2/X)(1+x_3/X).
```
If $x_2\ge X$ this is $O(X/g^2)$. If $`x_2<X\le x_3`$ it is
$O(X^2/(g^2x_2))=O(X^{3/2}/g^2)$. If $`x_3<X`$ it is
$O(X/g)$ since $`x_0x_1\le(\prod x_i)^{1/2}`$.
The primitive pairs and $g$ determine the common product and all
three original factorizations.
Summing over $g\ll X^2$ and the dyadic boxes proves
$O_\varepsilon(X^{3/2+\varepsilon})$.


For the labels $7,5,2$ forced by three components on ordinary
rows, a further [rational projection](25-equal.md) improves
this exponent. See [Part XXIV A](24-count.md) for the counting
theorem and [Part XXV A](25-products.md) for a construction.
