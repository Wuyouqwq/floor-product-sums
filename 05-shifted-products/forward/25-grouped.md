# XXV E. A stronger bound for three exact intervals

Let $N_3(Y)$ count targets $M\le Y$ with three connected components
of shifts $0\lt c\lt1$ admitting an exact minimum-sum list.
The [lower construction](25-products.md) and the bound proved here give
```math
 \boxed{\displaystyle
 Y^{1/4}(\log Y)^4\ll N_3(Y)\ll_\epsilon Y^{15/32+\epsilon}.}
```
The true order remains open. The advance on the
[earlier exponent $1/2-1/896$](25-determinant.md) comes from
averaging the Fourier modes of the third index together and
keeping the two residue variables in a single finite Fourier sum.

More generally take three distinct labels $d,e,f$ in
$\{1,2,3,5,6,7\}$ and the integer representations
```math
 2(M-z_i)=R_i(i(R_i-1)+2V_i),\qquad
 R_i\gt0,\qquad |V_i|\ll M^{1/4},\qquad |z_i|\ll1 .
```
With all offsets different the number through $Y$ is
$O_\epsilon(Y^{15/32+\epsilon})$. With exactly two equal it is
$O_\epsilon(Y^{11/24+\epsilon})$. With all three equal the
[previous elementary argument](25-determinant.md#5-three-equal-offsets)
already gives $O_\epsilon(Y^{3/8+\epsilon})$.
These bounds need no winning-price test. They imply the upper bound
for $N_3$ by the [reduction to three marks](24-count.md#4-from-marks-to-components).
The use of the Subspace Theorem makes the implied constants ineffective.

## 1. Setup and two inputs

Order the labels so that $z_d\ne z_e$, and choose $z_f=z_d$
when two are equal. Fix these bounded integers. Use the shell
$H^4\le M\lt 2H^4$ and the
[determinant change of variables](25-determinant.md#1-an-integral-change-of-scale).
In its notation
```math
 A=\begin{pmatrix}u&v\\w&x\end{pmatrix}
   =P^n B(Q^n)^t,\qquad \det B=T=2(z_e-z_d)\ne0,\qquad
 \|B\|_\infty\asymp H,\quad u,x\asymp H^2 .
```
The linear forms $u,x$ in the entries of $B$ are denoted by
$L_u,L_x$ when used as coefficient vectors. They are two rows
of an integral unimodular transformation in four variables.
Put $D=de$, $\alpha=\sqrt{f/d}$ and
$U+V\sqrt D=\xi^{2n}\asymp H$ as in
[the phase calculation](25-determinant.md#3-a-quantitative-external-phase).
Then
```math
 C=dL_u+L_x=
 \begin{pmatrix}dU&DV\\dV&U\end{pmatrix},\qquad
 p_d=(du+x+d)/2 .
```
The third index has the form $\lfloor\alpha p_d\rfloor+j$
for a bounded integer $j$. Fix it. A necessary condition is that
```math
 L_B=(2\lfloor\alpha p_d\rfloor+2j-f)^2-4f(ux+\Delta)
 \quad\text{is a square},\qquad \Delta=2(z_d-z_f).            \tag{1}
```
Zero would force $2V_f=f$. This costs $O_\epsilon(H^{1+\epsilon})$
by the bounded-remainder pair estimate in Part XXV B.
Use its nonnegative smooth majorant $W(B/H)$ with
$u,x\asymp H^2$ throughout the support. Its scaled supports and
derivatives are uniformly bounded. In particular $|L_B|\ll H^4$.
There are $O(H^2)$ matrices in the support and each determines
$M$ and the first two representations. The third has bounded
multiplicity.

We use two classical results.

* [Schmidt's Subspace Theorem, statement 10.1.2 in Evertse's notes](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3)
  applies to the four linear forms in Section 2.
* For the Kloosterman sum $S(a,b;q)$ in
  [Part XXV B, Section 2](25-determinant.md#2-a-fourier-estimate-on-a-determinant-surface)
  we use the [Weil bound, Lemma 2.6.1 in Lichtman's thesis](https://ora.ox.ac.uk/objects/uuid%3A61089b6c-7a44-4064-a27b-5bcaeca598a4/files/d000000766#page=73),
  $|S(a,b;q)|\ll\tau(q)q^{1/2}(a,b,q)^{1/2}$, with $\tau$ the divisor function.

Throughout, a factor $H^\epsilon$ can absorb fixed powers of logarithms
and divisor functions of polynomially bounded positive integers.
We decrease the intermediate exponents as necessary.

## 2. Spacing after grouping the frequencies

For a vector write $\|\cdot\|$ for the maximum of the distances
of its components to integers. For every fixed $A_0\gt0$,
```math
 \|m\alpha C\|\gg_{\epsilon,A_0} H^{-\epsilon}/m
                  \qquad(1\le m\le H^{A_0}).                   \tag{2}
```
To prove this choose nearest integers $y,z$ to $m\alpha U$
and $m\alpha dV$. At $(X_1,X_2,X_3,X_4)=(mU,mV,y,z)$ use
the independent algebraic forms
```math
 X_1,\quad X_1-\sqrt D\,X_2,\quad
 \alpha X_1-X_3,\quad \alpha dX_2-X_4 .
```
The product of the first two absolute values is $O(m^2)$ by
the norm-one relation. A sequence violating (2) would therefore
give a product of all four smaller than a fixed negative power
of the height, which is $O(H^{A_0+1})$. By the Subspace Theorem
infinitely many points would lie in one proper rational subspace.
Divide by $mU$ and pass to the limit. The resulting vector
$(1,1/\sqrt D,\alpha,\sqrt{f/e})$ has rationally independent
coordinates. Indeed the square classes $1,de,fd,fe$ are distinct.
This contradiction proves (2).

Whenever $1\le Z\le H^{A_0}$ we obtain
```math
 \sum_{m\le Z}\frac1{\|m\alpha C\|}\ll_\epsilon Z H^\epsilon .   \tag{3}
```
In fact two indices with norm at most $\delta$ differ by at
least a constant times $H^{-\epsilon}/\delta$ by (2), and the
first such index satisfies the same bound. Sum over dyadic
$\delta$. The point is that (3) will be applied to $m=q|\ell|$,
where $q$ is a modulus and $\ell$ a Fourier frequency. The divisor
bound pays for all ways of making the same $m$.

## 3. Fourier coefficients of the square test

Take distinct large odd primes $p,p'$ and $r=pp'\le H^{1/3}$.
Set $s=1/2$ when $\Delta\ne0$, and $s=0$ otherwise.
Write $\chi_r$ for the product of their quadratic characters,
extended by zero. With $e(x)=\exp(2\pi ix)$ define
```math
 F_r(u,x,y)=\chi_r((2y+2j-f)^2-4f(ux+\Delta)),\qquad
 c_r(a,b,l)=r^{-3}\sum_{u,x,y\bmod r}
         F_r(u,x,y)e(-(au+bx+ly)/r).
```
For each prime $p$ the analogous coefficient is, up to a factor
of modulus one,
```math
 p^{-2}S(-4f\Delta,\ ab/(4f)-l^2/16\ ;p).                   \tag{4}
```
All divisions in this expression are in the prime field.
Indeed expand the quadratic character by its Gauss sum, change
variable to $2y+2j-f$ and complete the square. The Gauss sum and
the sign character of the summation variable cancel those from
the expansion. Summing first over $x$ forces a unique $u$
and contributes $p$. This gives (4). Hence
```math
 |c_p(a,b,l)|\ll
 \begin{cases}
 p^{-3/2} & \Delta\ne0,\\
 p^{-2}+p^{-1}[4ab=f l^2\bmod p] & \Delta=0 .
 \end{cases}                                                  \tag{5}
```
Use Weil in the first case, taking the primes larger than all
fixed nonzero factors. In the second the complete sum is $p-1$
or $-1$. Chinese remaindering multiplies these bounds, scaling
all three frequencies by a common unit at each prime.

We need a localized version of the resulting coefficient mass.
For any real matrix $\Theta_0$, integer $q$, $g=(q,r)$ and
$0\le\delta\le1$,
```math
 \sum_{\substack{a,b\bmod r\\
   \|\Theta_0+q(aL_u+bL_x)/r\|\le\delta}}
       |c_r(a,b,l)|\ll r^s(\delta+g/r).                        \tag{6}
```
Here are details of the localization. Modulo either prime, the map
$(a,b)\mapsto aL_u+bL_x$ is injective. At a prime not dividing
$q$, the grid has that prime as denominator. In a box restricting
each coordinate to $O(1+p\delta)$ consecutive residues, there
are $O((1+p\delta)^2)$ choices, by a nonzero two-coordinate minor.
On the conic $4ab=f l^2$ there are $O(1+p\delta)$ choices.
For a nonzero right side take any nonzero linear projection
given by one coordinate. Each fiber has at most two points.
For zero use each axis separately with a nonconstant projection.

For two active primes restrict the integer coordinates of the
grid of denominator $r$ to intervals of length $O(r\delta)$,
splitting at wraparound. At the first prime use the same argument
with interval bound $\min(p,1+r\delta)$. Once these residues
are fixed the remaining grid has denominator $p'$ up to translation,
so its interval bound is $O(1+p'\delta)$. The affected residue
coordinates are still given by the same rank-two map up to units
and translations. At each prime the weight in (5) times these
counts is bounded by a constant times $p^s$ times the interval
bound divided by $p$, since the square of a proportion is at most
the proportion. Multiplying the two proportions costs
$O(\delta+1/r)$, by splitting at $r\delta=p$. A prime dividing
$q$ contributes its full mass $O(p^s)$ and imposes no grid test.
This proves (6), also for $g=r$.

## 4. Averaging the determinant estimate

For any real coefficient matrix $\Theta$ use the identity (8)
and decay estimates (6) of
[Part XXV B, Section 2](25-determinant.md#2-a-fourier-estimate-on-a-determinant-surface).
With $T\ne0$ fixed, Weil gives
```math
 \left|\sum_{\det B=T} W(B/H)e(\Theta\cdot B)\right|
 \ll_\epsilon H^{2+\epsilon}
 \sum_{q\ll H} q^{-3/2}
     \min\left(1,\frac{q}{H\|q\Theta\|}\right).                  \tag{7}
```
A zero norm gives weight one. For clarity, for the nearest lattice
points in the integral sum use the second decay estimate directly.
For the others use the lesser of $O_N((1+|U'-q\Theta|)^{-N})$
and $O(q/(H|U'-q\Theta|))$. Interpolating with arbitrarily
small weight on the first, then choosing $N$ large, makes the
sum over $U'$ absolutely convergent at cost $H^\epsilon$.
The gcd in Weil's bound divides $|T|$.

For $\ell\ne0$ the matrix needed in (7) is
```math
 \Theta=\frac{\ell\alpha C+2aL_u+2bL_x}{2r}.
```
Fix $Q\le q\lt2Q$ and put $A=Q/H$,
$w_0=\min(1,4rA/\|q\ell\alpha C\|)$. Every weight in (7)
is at most $w_0$, by multiplication by $2r$. Thus (6) gives
```math
 \sum_{a,b\bmod r}|c_r(a,b,\ell)|
   \min\left(1,\frac{q}{H\|q\Theta\|}\right)
 \ll_\epsilon r^s H^\epsilon\left(A+\frac gr w_0\right).
 \tag{8}
```
For example split the weight into dyadic levels up to $w_0$.
At level $w$ the norm is $O(A/w)$, giving $O(A)$ per level
from the first term in (6) and a geometric sum from $g/r$.
Weights below $A$ use just the total mass.

For a dyadic range $L\le|\ell|\lt2L$, $L\le H^5$, we have
```math
 \sum_{\ell\sim L}\sum_{q\sim Q}g w_0
 \ll_\epsilon H^\epsilon LQ\min(1,r^2 Q/H).                    \tag{9}
```
The first bound uses $\sum_{q\sim Q}(q,r)\ll Q\tau(r)$.
For the second bound use $g\le r$ and (3) at $Z=4LQ$
with the divisor bound. This is where grouping the two indices
is needed.

Combining (7)–(9), summing absolutely over $a,b,\ell$ with
the indicated weights and dividing by $L$, costs at most
```math
 H^{2+\epsilon}r^s Q^{-1/2}
 \left(\frac QH+\frac1r\min(1,r^2 Q/H)\right)
 \ll H^{3/2+\epsilon}r^s
```
per dyadic $Q$. The second term is largest at $Q=H/r^2$.

## 5. The floor and the prime average

Evaluate the step function $F_r(u,x,\lfloor r\theta\rfloor)$
at $\theta=\alpha p_d/r$. Its Fourier coefficient at $(a,b,\ell)$
in the two residues and the continuous phase is
```math
 c_r(a,b,\ell)\int_0^1 e(-\ell v/r)\,dv .
```
The integral is $O(\min(1,r/|\ell|))$ for $\ell\ne0$.
The phase is at distance $\gg 1/(rH^2)$ from the bin boundaries.
Indeed $2p_d$ is a positive integer of order $H^2$ and $\alpha$
is quadratic irrational, so clearing its fixed denominator and
taking the difference of squares proves the bound. Smooth in
$\theta$ by a probability kernel of radius $H^{-3}$. This
preserves all values in the sum, and the rapidly decaying
Fourier transform makes the terms $|\ell|\gt H^5$ negligible
by absolute summation. The constant from $d/2$ in $p_d$ has
modulus one in each Fourier term. Section 4 therefore bounds
all nonzero continuous modes together by
```math
 \ll_\epsilon H^{3/2+\epsilon} r^{1+s} .                     \tag{10}
```
Indeed each dyadic $L$ supplies the additional factor
$L\min(1,r/L)\le r$.

Use primes $\sqrt P\lt p\le P$, with $J\gg P/\log P$ of them
by [the central binomial estimate](25-determinant.md#4-the-third-square).
A nonzero square of size $O(H^4)$ has character one at all but
$O(1)$ of these primes when $P$ is a fixed positive power of $H$.
Thus a constant times the squared prime average of
$\chi_p(L_B)$ majorizes the indicator of nonzero squares.
The diagonal costs $O(H^2/J)$. The zero continuous mode on each
off-diagonal pair replaces the character product at each matrix
by its average in $y\bmod r$. The single-prime average is $-1/p$
unless $p\mid 4f(ux+\Delta)$, in which case it is $(p-1)/p$,
by counting a difference of two squares. Since
$|4f(ux+\Delta)|\asymp H^4$, there are again only $O(1)$ such
primes for each matrix. Hence the total zero-mode contribution
is $O(H^2(P^{-1/2}+1/J)^2)$.

Including (10), the shell bound is
```math
 \ll_\epsilon H^\epsilon\left(H^2/P+H^{3/2}P^{2+2s}\right).
```
Take $P=H^{1/8}$ for $s=1/2$ and $P=H^{1/6}$ for $s=0$.
Both respect $r\le H^{1/3}$. The bounds are $H^{15/8+\epsilon}$
and $H^{11/6+\epsilon}$ respectively. Summing shells through
$H\asymp Y^{1/4}$ proves the claim.
