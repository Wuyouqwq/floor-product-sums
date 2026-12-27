# A pointwise upper bound with exponent $7/11$ for two numerators not divisible by the lattice parameter

Suppose $g(M)=p/\sqrt d$ with $d=2,3,5,6,7$. Write $p=dn+j,\ 0\le j<d$ and define the deficit $h=d\binom n2+nj-M$. Consider lattice optimizers with exactly two numerators $b,c$ besides the main numerator $d$, neither divisible by $d$. Write their multiplicities as $u,v$ and put
```math
 a=b^2\bmod d,\qquad e=c^2\bmod d,\qquad s=bc\bmod d,\qquad
 Q=2dh-j(d-j).
```
Equation (3) in Section 2 of [count estimates and the limiting distribution for at most three distinct positive values](three-values-estimates-and-limit-laws.md) gives the necessary condition
```math
 a u^2+2suv+e v^2+L_bu+L_cv=Q,\qquad
 L_b=b(b-d)-a,\quad L_c=c(c-d)-e .
```
We refer to that article as the companion paper and use the two tools in its Section 1. For an upper bound we may drop the congruence $bu+cv\equiv j\bmod d$, the condition on filling the remaining numerator sum and the ordering of the numerators. For each fixed $\epsilon>0$, the number of positive integer solutions above satisfies
```math
\boxed{\#(b,c,u,v)\ll_\epsilon h^{7/11+\epsilon}.}
```
This bounds the contribution from two numerators not divisible by the lattice parameter. For sufficiently large deficits in [Class C](counting-with-at-most-three-values.md), it covers all $K_3(M)$ optimizers. Combining it with the [pointwise lower bound](three-values-square-root-lower-bound.md) gives
```math
 \sqrt h\ll K_3(M)\ll_\epsilon h^{7/11+\epsilon}.
```
In Classes A and B we must also count constructions with multiples of the lattice parameter. Here $7/11=2/3-1/33$, improving the exponent in (5) of the companion paper by $1/33$. The proof also covers the part of the integer plateau count with $d=4$ and both $b,c$ odd. Below $\lesssim$ permits a factor $h^\epsilon$ with arbitrarily small positive exponent.

## 1. Splitting the range by the product of the multiplicities

Fix the two numerator residues. Then $a,e>0$ and $s\ge0$ are constants. Split the multiplicities into dyadic ranges $u\asymp U,\ v\asymp V$, interchanging them if necessary so that $1\le U\le V\ll\sqrt h$. We have
```math
b\ll B=\sqrt{h/U},\qquad c\ll C=\sqrt{h/V},\qquad C\le B.
```
Each block admits the following two estimates. The labels (A) and (B) simply distinguish the methods.
```math
\#(b,c,u,v)\lesssim BC+\sqrt h, \tag{A}
```
```math
\#(b,c,u,v)\lesssim VC/P+U^{3/2}P^2+\sqrt U(V+C)+\sqrt h. \tag{B}
```
In the second estimate we may take $h^{1/23}\le P\le h$. It uses the fact that after fixing $u$, the remaining pair $(v,c)$ satisfies both a divisibility condition and a square condition.

First combine the estimates. When $UV\ge h^{8/11}$, (A) gives $BC=h/\sqrt{UV}\le h^{7/11}$. In the other blocks take
```math
P=(VC/U^{3/2})^{1/3}.
```
Since $U\le h^{4/11}$, we have $P^3=\sqrt{hV}/U^{3/2}\ge\sqrt h/U\ge h^{3/22}$. The first two terms in (B) are equal, both being
```math
h^{1/3}U^{1/2}V^{1/3}\le h^{1/3}(UV)^{5/12}\le h^{7/11}.
```
For the remaining terms we have $\sqrt U C\le\sqrt h$ and $\sqrt U V=\sqrt{UV}\sqrt V\ll h^{4/11+1/4}$. Summing over the $O(\log^2 h)$ blocks gives the claim.

For (A) simply replace the square in the proof of Section 2 of the companion paper by a rectangle. A nondegenerate conic gives $\lesssim1$ solutions per pair $(b,c)$, and the exceptional lines contribute $\lesssim\sqrt h$ solutions in all. When the equation degenerates into a quadratic congruence, **fix $c$, which has the shorter range**, and vary $b$. Now $Z_c=4eQ+L_c^2$ and $A=eL_b-sL_c$. For each $k\mid Z_c$ with $k\mid A\ne0$ we have $k\ll B^2$, and the number of admissible $b$ is $\lesssim B/\sqrt k+1$. Multiplying back by $\sqrt k$ gives $\lesssim B$. Sum over $k,c$.

## 2. The square sieve

Put
```math
x=2b-d,\quad y=2c-d,\quad N=4Q,\quad
D_u=N-4au^2+(d^2+4a)u,\quad
\lambda=8su-d^2-4e,\quad \mu=4e.
```
Multiplying the original equation (3) by 4 gives the equivalent equation
```math
u x^2=f(v,y),\qquad f(v,y)=D_u-v(y^2+\lambda+\mu v).
\tag{1}
```
We may enlarge the ranges of $v,y$ to full integer intervals of lengths $O(V),O(C)$, respectively. For $x=0$ fix $b,v$ and complete the square. The positive definite quadratic form estimate (2) of the companion paper gives $\lesssim1$ pairs $u,c$. The case $D_u=0$ involves at most two values of $u$. Fixing $u,c$ again gives $\lesssim1$ pairs $b,v$. Both cases together contribute $\lesssim\sqrt h$.

For each remaining $u$ take the set $\mathcal P$ of primes in $[P,2P]$ not dividing $2\mu uD_u$ and write $`J=\#\mathcal P\gg P/\log P`$. Only a bounded number of these primes can divide any nonzero square $x^2\ll h$, so
```math
1\ll J^{-2}\left(\sum_{p\in\mathcal P}\left(\frac{x^2}p\right)\right)^2 .
```
Sum the right-hand side over all pairs $(v,y)$ in the intervals with $u\mid f(v,y)$, replacing $x^2$ by $f(v,y)/u$. Each pair $(v,y)$ gives at most two values of $x$. Expand the square, let $\chi_q$ denote the Jacobi symbol with $\chi_1=1$, and put
```math
T_u(q)=\sum_{v,y}\mathbf1_{u\mid f(v,y)}\chi_q(f(v,y)).
```
Since $p\nmid u$, division by $u$ in the character contributes only a fixed sign. Thus the number of solutions for fixed $u$ is at most
```math
\lesssim P^{-1}T_u(1)
+\max_{p\ne p'\in\mathcal P}|T_u(pp')| .
\tag{2}
```
We prove that for the moduli $q$ here, including $q=1$,
```math
|T_u(q)|\lesssim W(u)\left(\frac{VC}{uq}+\sqrt u\,q+
\frac{V+C}{\sqrt u}\right),\qquad
\sum_{u\asymp U}W(u)\lesssim U .
\tag{3}
```
Substituting (3) into (2) and summing over $u$ gives (B).

## 3. The curve modulo the multiplicity

Besides the prime number theorem we use Bombieri's exponential sum bound for curves in the [affine form, Theorem 5.8](https://www.math.ias.edu/~avi/PUBLICATIONS/MYPAPERS/DGW07/DGW09.pdf#page=21), corresponding to Theorem 6 of Bombieri's original paper. For sufficiently large primes $p$, suppose a curve in $n$ variables is defined by $n-1$ equations of bounded degree. If a polynomial of bounded degree is nonconstant on each geometrically irreducible component, the sum of a nontrivial additive character of that polynomial over the curve is $O(\sqrt p)$. Below $n\le4$ and the degrees are at most 3, so $p>100$ suffices. Write $e_m(t)=\exp(2\pi i t/m)$.

Factor $u$ as $r w$, where $r$ is the product of all primes satisfying $p>100,\ p\nmid\mu N,\ p\Vert u$ and $w=u/r$. The two factors are coprime. Put
```math
W(u)=\sqrt{w\gcd(u,N)}.
```
For all integers $i,j$,
```math
\left|\sum_{\substack{v,y\bmod u\\f(v,y)\equiv0\bmod u}}e_u(iv+jy)\right|
\lesssim W(u)\sqrt u\,\sqrt{\gcd(i,j,r)} .
\tag{4}
```
First take $p\mid r$. Since $D_u\equiv N\not\equiv0\bmod p$, the curve
```math
y^2=D_u/v-\lambda-\mu v
```
is geometrically irreducible. The right-hand side has a simple pole at $v=0$, so it cannot be the square of a rational function, and there is no solution at $v=0$. A nonzero linear form is nonconstant on this curve, giving a sum $O(\sqrt p)$. For the zero form use $2p$.

Now work modulo $w$. A point count alone gives
```math
\#\{v,y\bmod w:w\mid f(v,y)\}\lesssim w\sqrt{\gcd(w,N)}.
\tag{5}
```
Indeed, put $g=\gcd(v,w)$. Necessarily $g\mid D_u$ and hence $g\mid N$. Write $m=w/g,\ v=g z$ with $z$ invertible modulo $m$. The square-root count bounds the number of $y\bmod w$ for each $z$ by
```math
\lesssim g\sqrt{\gcd(m,D_u/g-\lambda z-\mu g z^2)} .
```
For each $k\mid m$, the number of $z\bmod k$ making the quadratic divisible by $k$ is $\lesssim\sqrt{g k}$. Completing the square fixes the square of $2\mu g z+\lambda$ modulo $4\mu gk$, so the arithmetic progression description in (1) of the companion paper gives this estimate. Bound the square root of the greatest common divisor by the corresponding sum $\sum_{k\mid m}\sqrt k$. Each $k$ contributes at most
```math
\lesssim g\sqrt k\,\frac{m}{k}\sqrt{g k}=w\sqrt g .
```
Summing over $k,g$ proves (5). Combining the bounds by the Chinese remainder theorem proves (4), since the product of the constants from individual primes can be absorbed into $h^\epsilon$.

Finally, $\gcd(u,N)=\gcd(w,N)$. For any given $w$ the number of its multiples among $u\asymp U$ is at most $O(U/w)$. Split $w=w_1w_2$ according to whether a prime divisor belongs to $`\{p:p\le100\text{ or }p\mid\mu N\}`$. Every remaining prime occurs in $w_2$ with exponent at least 2. Thus $w_2$ has the form $m_1^2m_2^3$, giving $\sum_{w_2\le 2U}w_2^{-1/2}\ll\log(2U)$. For the first part,
```math
\sum_{w_1}\sqrt{\gcd(w_1,N)/w_1}
=\prod_{p\le100\ \text{ or }\ p\mid\mu N}
\left(1+\operatorname{ord}_pN+\frac1{\sqrt p-1}\right)
\lesssim 1,
```
where the last step uses the divisor bound. Multiplying gives the mean estimate in (3).

## 4. Two-dimensional sums at auxiliary primes

For any $p\in\mathcal P$ and any $A,B\bmod p$ let $\chi$ denote the Legendre symbol. We need the estimate
```math
\left|\sum_{v,y\bmod p}\chi\big(D_u-v(y^2+\lambda+\mu v)\big)e_p(Av+By)\right|
\ll p .
\tag{6}
```
For $B=0$ sum over $y$ first. The absolute value is 1 except at the at most three values of $v$ satisfying $v=0$ or $D_u-v(\lambda+\mu v)=0$. Indeed, for $k\ne0$ the equation $z^2=y^2-k$ has $p-1$ solutions.

Suppose $B\ne0$. Write $G=\sum_t\chi(t)e_p(t)$, expand using $\chi(k)=G^{-1}\sum_{\tau\ne0}\chi(\tau)e_p(\tau k)$ and evaluate the quadratic Gauss sum in $y$. The term $v=0$ vanishes. After the substitution $t=\tau v$ the sum in (6) becomes
```math
\chi(-1)\sum_{t\ne0}e_p\left(-\lambda t+\frac{B^2}{4t}\right)
\sum_{v\ne0}\chi(v)e_p\left((A-\mu t)v+\frac{D_u t}{v}\right).
```
For $R\ne0$ we have the Salié sum identity
```math
\sum_{v\ne0}\chi(v)e_p(Lv+R/v)
=G\chi(R)\sum_{z^2=4RL} e_p(z).
```
To verify it, multiply both sides by $e_p(-kL)$ and sum over $L$. For $k=0$ both sides vanish, and for $k\ne0$ both equal $p\chi(k)e_p(R/k)$, using $G^2=\chi(-1)p$.

Set $R=D_ut\ne0$. After removing constant factors it suffices to bound the following sum by $O(\sqrt p)$,
```math
\sum_{\substack{tr=1\\z^2=4D_ut(A-\mu t)}}
\chi(t)e_p\left(z-\lambda t+\frac{B^2r}4\right).
```
Using $`\chi(t)=\#\{w:w^2=t\}-1`$, write this as the difference of additive character sums over two curves. The first is given by the two equations in the summation conditions, and the second adds $w^2=t$. On every geometric component of either system, $t$ is nonconstant since each fixed $t$ gives only finitely many points and each component has dimension at least 1. The phase is nonconstant too. If it were identically $L_0$, we would have
```math
\left(L_0+\lambda t-\frac{B^2}{4t}\right)^2=4D_ut(A-\mu t)
```
as a rational function identity in $t$, but the left-hand side has a pole at 0. Thus the curve bound cited in Section 3 applies on every component, even for $A=0$. Using $|G|=\sqrt p$ now proves (6).

## 5. Completing the two intervals

Put $m=uq$. By the Chinese remainder theorem and (4), (6), for any frequencies $i,j$ we have
```math
\left|\sum_{v,y\bmod m}\mathbf1_{u\mid f(v,y)}\chi_q(f(v,y))e_m(iv+jy)\right|
\lesssim W(u)\sqrt u\,q\,\sqrt{\gcd(i,j,r)} .
```
For an interval of length $O(L)$ the normalized Fourier coefficients of its indicator completed modulo $m$ have absolute value at most $O(L/m)$ for $i=0$ and $O(1/|i|)$ for $0<|i|\le m/2$. For the zero frequency pair $(0,0)$ use $\gcd(0,0,r)=r\le u$ directly, giving a contribution $\lesssim W(u)VC/(uq)$.

For the remaining frequencies bound $\sqrt{\gcd(i,j,r)}$ by $\sum_{k\mid r,\ k\mid i,\ k\mid j}\sqrt k$. For each $k$ the sum of products of absolute Fourier coefficients for the two intervals, excluding the zero frequency pair, is at most
```math
\lesssim \frac{V+C}{mk}+\frac1{k^2}.
```
Multiplying by $\sqrt k$ and summing over $k\mid r$ gives
```math
\lesssim W(u)\sqrt u\,q\left(\frac{V+C}{uq}+1\right)
```
as the total contribution. These are the remaining two terms of (3), completing the proof.
