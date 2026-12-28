# XXV D. Three small ratios and a rational projection

For three representations in labels $7,5,2$ with a common offset,
[Part XXV B, Section 5](25-determinant.md) admits the stronger bound
```math
O_\varepsilon(Y^{5/14+\varepsilon}).
```
The last section improves the exponent to $37/104$. Both estimates
use only the three representations and the linear forms consequence
of [Schmidt's subspace theorem in Part XI, Section 4](11-counting.md).
No winning-price conditions are needed.

Use the dyadic shell $M\asymp X^4$, the primitive pairs, the extracted
factor $g$ and the sorted products $`x_0\le x_1\le x_2\le x_3`$ of Section 5
of Part XXV B, so $`x_0x_1x_2x_3\asymp X^4/g^2`$. If $x_2\ge X$ or $`x_3<X`$,
that section already gives $O_\varepsilon(X^{1+\varepsilon})$
targets after summation. Assume $`x_2<X\le x_3`$ and set
$`T=x_0x_1x_2`$. We claim that the three small ratios admit at most
```math
O_\varepsilon(X^\varepsilon T^3/X^5)             \tag{1}
```
choices in their boxes, so a nonempty triple has
$T\gg_\varepsilon X^{5/3-\varepsilon}$.

Use indices $i=0,1,2$ cyclically. Let $`r_i=u_i/v_i`$ be the three
primitive ratios in their new order. Write
```math
P_i=u_{i+1}v_{i+2},\qquad Q_i=v_{i+1}u_{i+2},\qquad
P_i/Q_i=\theta_i(1+O(1/X)).
```
The constants $\theta_i$ are the positive limiting quotients of the
fixed radical multiples in the repeated-offset proof. In particular
$`\theta_0\theta_1\theta_2=1`$ and the three square classes are
$10,14,35$ in some order. Indeed the squares of the four original multiples,
$1,10,14,35$, represent a subgroup of order four in
$\mathbb Q^\times/(\mathbb Q^\times)^2$. Hence the three $\theta_i$ are rationally
independent. The unreduced products satisfy
```math
P_0P_1P_2=Q_0Q_1Q_2=T'=\prod_{i=0}^2u_iv_i\asymp T.
```
Thus the constant term cancels, giving
```math
\begin{aligned}
0\ne A&=\prod_{i=0}^2(P_i-\theta_iQ_i)=\sum_{i=0}^2\theta_i a_i,\\
a_i&=\frac{T'}{P_iQ_i}\left(\frac{P_i^2}{\theta_i^2}-Q_i^2\right)
    =u_iv_i\left(\frac{P_i^2}{\theta_i^2}-Q_i^2\right).
\end{aligned}                                                    \tag{2}
```
All $a_i$ are nonzero rationals of fixed bounded denominator, with
```math
|a_i|\ll T/X,\qquad |A|\ll T/X^3 .
```
After clearing denominators, the linear forms estimate gives a
spacing $\gg_\varepsilon (T/X)^{-2-\varepsilon}$ between distinct
values in (2), including their distance from zero. To see this
directly, divide the linear form in a difference by $\theta_0$.
The resulting coefficients are 1 and two rational multiples of
distinct radicals among $\sqrt{10},\sqrt{14},\sqrt{35}$. Use the
same proof as Part XI, §4 on these radicals, clearing the fixed
multipliers. A form with only its rational term is immediate.
Consequently the number of coefficient triples is
$O_\varepsilon(X^\varepsilon T^3/X^5)$, with no additive constant
thanks to separation from zero.

For each triple, $`u_iv_i`$ divides the nonzero integer obtained
by clearing a fixed denominator in $a_i$. Hence all six variables
are recovered with $O_\varepsilon(X^\varepsilon)$ multiplicity by
the divisor bound. This proves (1) after changing $\varepsilon$.

The last ratio has $O(x_3/X)$ choices by spacing.
Together with the original two-ratio bound this gives, for fixed
$g$ and boxes, at most
```math
\begin{aligned}
O_\varepsilon\left(\frac{X^\varepsilon}{g^2}
\min\left(\frac{X^2}{x_2},\frac{T^2}{X^2}\right)\right)
&\ll_\varepsilon \frac{X^\varepsilon}{g^2}
\min\left(\frac{X^2}{x_2},\frac{x_2^6}{X^2}\right)\\
&\le \frac{X^{10/7+\varepsilon}}{g^2}
\end{aligned}
```
choices up to the implied constant, by splitting at $x_2=X^{4/7}$.
Sum over $g$, boxes and shells to obtain the stated exponent.

## Further saving by the square norm

The same linear forms input, with an elementary square test,
improves the preceding exponent $5/14$ to **$37/104$**.
Here are the details. Put
```math
L=T/X^{5/3},\qquad B=T/X .
```
We show that the right side of (1) can be reduced from
$O_\varepsilon(X^\varepsilon L^3)$ to
$O_\varepsilon(X^\varepsilon L^{12/5})$. Throughout we may assume
$L\gg_\varepsilon X^{-\varepsilon}$ by (1).

Multiply the coefficient triple $a$ in (2) by a fixed integer
to get an integer vector $b$, and take $c_i$ to be a common integer
multiple of the $\theta_i$ with $c_i^2$ integral. In the biquadratic
field $K=\mathbb Q(\sqrt{10},\sqrt{14})$ put
```math
F(b)=\operatorname{Norm}_{K/\mathbb Q}\left(\sum c_i b_i\right).
```
This integral homogeneous quartic is a square at every solution.
Indeed the norm of each factor of $A$ is
$`(P_i^2-\theta_i^2 Q_i^2)^2`$ and rational scaling multiplies a norm
by a fourth power. A rational square which is integral is an integer
square.

**Putting the thin region into a box.** Define a linear map
```math
\Phi(b)=\left(b_0/B,\ b_1/B,\ X^2\sum c_i b_i/B\right).
```
It has absolute determinant $\asymp L^{-3}$ and the triples in
question satisfy $`|\Phi(b)|_\infty\ll1`$. For every small fixed
$`\delta>0`$ and every nonzero integer $b$,
```math
|\Phi(b)|_\infty\gg_\delta X^{-\delta/4}/L.
```
Indeed it suffices to check $`R=|\Phi(b)|_\infty\le1/L`$.
Then $`|b|_\infty\ll BR\ll X^{2/3}`$ and the preceding linear forms
estimate gives $BR/X^2\gg_\delta(BR)^{-2}X^{-3\delta/4}$.

There exist three independent integer vectors $w_i$ with
$`|\Phi(w_i)|_\infty\le X^\delta/L`$. To see this, a translate
of a cube of side $X^\delta/L$ contains $\gg X^{3\delta}$ points
of $\Phi(\mathbb Z^3)$ by averaging over a fundamental domain.
Subtract one of the points. If all the differences were in a
plane, separation would bound their number by $O_\delta(X^{5\delta/2})$,
impossible. Write $W$ for the integer matrix of the three columns
and $D=\det W$. Thus $`0<|D|\ll X^{3\delta}`$. For a solution $b$,
```math
n=\operatorname{adj}(W)b\in\mathbb Z^3,\qquad
Wn=Db,\qquad |n|_\infty\ll X^{2\delta}L .
```
The bound follows by replacing one column by $b$ in the determinant
and applying $\Phi$ to all columns. The map is injective, and
$F(Wn)=D^4 F(b)$ is a square.

**The square test in a box.** For an odd prime $p$ not dividing
$`D\prod_i c_i^2`$ use
$`\chi_p^*(m)=(m/p)+\mathbf1_{p\mid m}`$. Every complete additive
Fourier sum of $`\chi_p^*(F(Wn))`$ over $n\bmod p$ is $O(p^2)$
uniformly in $W$. At frequency zero, change variables by $W$.
The product of the $c_i^2$ is a square. After permutation, one is
a square modulo $p$ and the other two are in the same square
class. Thus by a further invertible linear change, the quartic
modulo $p$ becomes
```math
(x^2-t u^2)(x^2-t v^2)
```
with $t\ne0$. Indeed, multiply the four sign conjugates and take
the sum and difference of the last two scaled variables.
For the unmodified character the complete sum is
```math
\sum_{x\bmod p}\left(\sum_{u\bmod p}
            \left(\frac{x^2-tu^2}{p}\right)\right)^2=p(p-1).
```
The inner sum has absolute value one for $x\ne0$ and $p-1$ at zero,
by the elementary quadratic character sum. Restoring the zeros costs
$O(p^2)$. At nonzero frequency group the nonzero vectors by their
projective directions. The character is constant on each punctured
line through zero by homogeneity. The exponential sum on that line
is $-1$ except on the $p+1$ directions in the kernel, where it
equals $p-1$. This proves the uniform bound.

Take $R\asymp\max(1,X^{2\delta}L)$ large enough to cover the
$n$ box. If $R\le X^{3\delta}$ the trivial bound $O(R^3)$ suffices
up to $X^{O(\delta)}$. Otherwise use primes between $R^{3/10}$ and
$R^{3/5}$ with the above exclusions. There are
$\gg_\delta R^{3/5}/\log R$ of them by the central binomial argument
in Part XXV B, Section 4, since only $O(\log X)$ primes
are excluded. For two distinct such primes take $r=pp'$.
The complete sums modulo $r$ are $O(r^2)$ by the Chinese remainder
theorem. Fourier expansion of the three intervals now gives
```math
\left|\sum_{|n|_\infty\le R}\chi_p^*(F(Wn))\chi_{p'}^*(F(Wn))\right|
\ll r^2(R/r+\log(2r))^3
\ll R^{12/5}(\log(2R))^3 .
```
Indeed the sum of absolute values of the normalized Fourier
coefficients of an interval modulo $r$, counting multiplicities,
is $O(R/r+\log(2r))$ by the geometric series bound, and
$`R^{3/5}<r\le R^{6/5}`$. Squaring the prime average as in that proof
gives the same bound for the number of squares, including the
diagonal terms. Letting $\delta$ be sufficiently small and using
the divisor bound after (2) proves the asserted improvement to (1).

Finally multiply by $x_3/X\asymp X^3/(g^2 T)$.
The resulting bound for fixed boxes and $g$, combined with the
original two-ratio estimate, is
```math
\ll_\varepsilon\frac{X^\varepsilon}{g^2}
\min\left(\frac{X^2}{x_2},\frac{T^{7/5}}{X}\right)
\ll_\varepsilon\frac{X^{37/26+\varepsilon}}{g^2}.
```
Here $T\le x_2^3$ and the two bounds meet at $x_2=X^{15/26}$.
Summing proves $O_\varepsilon(Y^{37/104+\varepsilon})$.
