# Improving the exponent in the upper bound for the minimum number of exceptions with at most three distinct positive values

Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$ consider only those with at most three distinct positive values. Choose a most frequent positive value and remove all its occurrences. Call the remaining positive entries exceptions. Denote the minimum number of exceptions by $R_3(M)$, setting it to $\infty$ if no such optimizer exists. Suppose the minimum sum is $p_{\mathrm{tot}}/\sqrt d$ and write
```math
 d\in\{1,2,3,5,6,7\},\qquad p_{\mathrm{tot}}=dn+j,\quad 0\le j \lt d,\qquad
 h=d\binom n2+nj-M.
```
The [pointwise upper bound](maximum-exception-count.md) gives $R_3\ll\sqrt h\exp(-c\log h/\log\log h)$ with $c>0$. Can we reduce the exponent $1/2$ by a fixed positive amount? **This is possible on integer plateaus and in all classes with $\gcd(d,j)=1$.** For the other classes test divisibility first and then check small primes.

All pointwise results below require sufficiently large $h$. Put
```math
 w=2dh-j(d-j),\qquad D=1+d^2/4,\qquad G(z)=(z^2-D)^2+4w .
```
The simple-root test asks for a prime $q\le h^\eta$ with $q\nmid 2d$ such that $G(z)\equiv0\pmod q$ has a solution satisfying $zG'(z)\not\equiv0\pmod q$. Interpret denominators using inverses modulo $q$. The parameters $\eta,\delta$ are fixed positive constants.

| Scope | Hypothesis | Conclusion | Proof |
|---|---|---|---|
| All six lattices, pointwise | $\gcd(d,j)\mid h$ | $R_3\ll h^{1/2-1/2500}$ | Part I |
| $d>1$, pointwise | Passes the simple-root test | $R_3\ll h^{1/2-\eta/4}$ | Part II, Sections 1–3 |
| $d>1$, each fixed $(d,j)$ | Consider $1\le h\le Y$ | At most $O(Y^{1/2-\delta})$ deficits fail the simple-root test | Part II, Section 4 |
| $d>1$, all sufficiently large deficits | **Assume the generalized Riemann hypothesis for Dedekind zeta functions of number fields** | $R_3\ll_\varepsilon h^{7/15+\varepsilon}$ for every fixed $\varepsilon>0$ | Part II, Section 5 |

The first three rows are unconditional. The first two give sufficient conditions. The third counts deficits $h$, and the same $h$ may occur on several plateaus. When both tests fail, the pointwise upper bound at the outset still applies. Saving a fixed positive amount in the exponent unconditionally for all large deficits remains open.

## Part one divisibility conditions and explicit exponents

Assume $\gcd(d,j)\mid h$. This is precisely the condition for solvability of the congruence $jz\equiv h\pmod d$ at the start of Section 2. In Section 1 we take one exceptional numerator to be a multiple of $d$. Its products with all other numerators leave zero remainder, so it can supply the rest of the deficit. The congruence counts in the next three sections determine the value and multiplicity of the other exceptional numerator. We aim to prove
```math
 \boxed{\displaystyle R_3(M)\ll h^{1/2-1/2500}.}
```
In this part abbreviate $p=p_{\mathrm{tot}}$. If $\gcd(d,j)\nmid h$, go directly to Part II, Section 1, which uses a different system of congruences.

### 1. Arranging two exceptional values with one congruence

Let
```math
 R=\begin{cases}1,&d>1,\\0,&d=1,\end{cases}
 \quad q(x)=x(x-d)-R,\qquad F(m,x)=R m^2+q(x)m.
```
Take $m$ copies of numerator $x\equiv1\bmod d$ and $v$ copies of numerator $dP$ and complete the sum with $d$. Provided $m\equiv j\bmod d$, the [deficit identity](../../02-counts-and-inverse-questions/recurring-counts.md) makes $\Phi(x)=M$ equivalent to
```math
 w=F(m,x)+vQ,\qquad Q=d^2P(P-1).
 \tag{1}
```
We check below that the numerator sum can be completed.

Take a prime $\ell\ll\log h$ satisfying
```math
 \ell\equiv-1\bmod 4620,\qquad
 \ell\nmid w\big((d^2+4)^2+64w\big).
```
Existence follows immediately from the [prime number theorem for a fixed modulus](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2). The product of primes in this class up to a sufficiently large constant times $\log h$ already exceeds the positive integer whose prime factors are forbidden. Take the smallest positive odd integer $r$ such that
```math
 L=81r,\qquad P=\ell^L\ge h^{1/4+1/5000}.
```
Then $P=h^{1/4+1/5000+o(1)}$ and $L\to\infty$. Write
```math
 A=\frac{\ell^L-1}{\ell^r-1},\qquad B=\frac{\ell^r-1}2,\qquad Q=2d^2 A B P .
```
The four factors $2d^2,A,B,P$ on the right are pairwise coprime. Since $L,r$ are odd, $P-1$ contains just one factor of 2 and none of $3,5,7,11$, and $A\equiv81\bmod(\ell^r-1)$. In particular $A\asymp P^{80/81}$ and $B\asymp P^{1/81}$.

Put
```math
 N=2d^2 A B\ell,\qquad K=\left\lfloor\frac{w}{8N^2}\right\rfloor .
```
The key is to find $1\le x\le N,\ 1\le m\le K$ satisfying $F(m,x)\equiv w\bmod Q$ and the congruences required for the numerator sum. Then $K=o(N^2)$, so $|F(m,x)|\le w/2$. Equation (1) gives a nonnegative integer $v$, and
```math
 m+v\ll h/P^2\le h^{1/2-1/2500},
 \qquad mx+vdP\ll h/P=o(p).
```
The second bound uses $h=O(p)$ on actual plateaus, so we can complete the numerator sum with copies of the main value.

### 2. Local conditions and the counting objective

Modulo $2d^2$ fix $m\equiv j,\ x\equiv1+dz$ with $jz\equiv h\bmod d$. For $d>1$,
```math
 F(j,1+dz)=j(j-d)+2dj\left(z+d\binom z2\right)\equiv w\bmod 2d^2 .
```
For $d=1$ we need only a congruence modulo 2, which also holds.

At each prime divisor $l$ of $ABP$ use only solutions of $F(m,x)\equiv w\bmod l$ that are simple roots in $m$. Lift them to the full power of $l$ dividing $Q$. For every $l\ge13$ the number of such local solution pairs $(m,x)\bmod l$ is at least a constant times $l$, as follows.

- For $R=0$ exclude only $x=0,1\bmod l$.
- For $R=1$ we need $D(x)=q(x)^2+4w$ to be a nonzero square. If $l\mid w$ simply exclude $q(x)=0$. Otherwise put $C=d^2/4+1$ and let $\chi$ be the quadratic character. Substituting $u=(x-d/2)^2$ gives
```math
 \sum_x\chi(D(x))
 =\sum_u (1+\chi(u))\chi\big((u-C)^2+4w\big).
```
The first term on the right is $-1$ by factoring a difference of squares. The second is a character sum of a cubic polynomial. If there are no repeated roots, [Weil's bound for quadratic character sums](https://www.math.toronto.edu/swastik/courses/rutgers/finitefields-F13/weil.pdf) bounds its absolute value by $2\sqrt l$. With a repeated root the only possibility is $u^2(u-2C)$, giving absolute value at most 1. For $l\ge13$ even after deleting up to four zeros we already have $l-1-2\sqrt l-4$ positive.

Let $\mathcal R(x)$ be the set of $m\bmod Q$ satisfying all these local conditions. Write $e(z)=\exp(2\pi i z)$ and set
```math
 S_a=\sum_{x=1}^N\sum_{m\in\mathcal R(x)}e(am/Q).
```
The number of simple roots at each prime depends only on the residue of $x$ modulo that prime and is at most 2. The integer $N$ is divisible by $2d^2$ and by the product of the required primes. Thus by the Chinese remainder theorem and $\omega(Q)=o(\log P)$,
```math
 S_0\ge N P^{-o(1)},\qquad
 |\mathcal R(x)|\le P^{o(1)} .
```
Here $\omega$ counts distinct prime factors. The bound follows since the product of the first $\omega$ primes is at least $\omega!$.

We will prove
```math
 \ell^{\,\lfloor L/100\rfloor+1}\nmid a
 \quad\Longrightarrow\quad
 |S_a|\ll N P^{-1/200+o(1)} . \tag{2}
```
We first show why this suffices. Expand the indicator of the interval $1\le m\le K$ in a Fourier series modulo $Q$. The zero frequency contributes
```math
 \frac KQ S_0
 \ge N P^{-8/2502-o(1)}
```
Here we used $N=P^{1+o(1)}$ and $K/Q=P^{1/(1/4+1/5000)-4+o(1)}$. For the nonzero frequencies choose representatives $0<|a|\le Q/2$. The interval coefficients are $O(1/|a|)$. The frequencies covered by (2) contribute at most $N P^{-1/200+o(1)}$ in total. For the remaining nonzero frequencies the trivial bound and their common factor give a total contribution of at most $N P^{-1/100+o(1)}$. Since $8/2502<1/200$, the count is strictly positive.

### 3. Two evaluations modulo a prime power

Write $\mathcal R_P(x)$ for the roots obtained by retaining only the conditions modulo $P=\ell^L$. For $\ell$-adic valuation $\alpha=v_\ell(a')\le L/100$, a nonzero integer $s$ satisfying $\beta=v_\ell(s)\le L/100$ and any integer $u$, we use
```math
 \left|\sum_{x\bmod P}
 \sum_{\substack{m\in\mathcal R_P(x)\\n\in\mathcal R_P(x+s)}}
 e\left(\frac{a'(m-n)+ux}{P}\right)\right|
 \le P^{1-47/2000+o(1)} . \tag{3}
```

Group $x$ by residue classes modulo $\ell^{\lceil L/2\rceil}$. Within a class lift a root to a nearby point $x+y$ where $y$ is a multiple of $\ell^{\lceil L/2\rceil}$. The root becomes exactly
```math
 m+m'y\bmod P,\qquad
 m'=-q'(x)m/(2Rm+q(x)).
```
Indeed, the denominator is a unit and $y^2\equiv0\bmod P$, so direct substitution verifies the formula. The other root changes analogously. Summing the geometric progression over $y$ gives zero for the entire group unless
```math
 a'(m'-n')+u\equiv0\bmod\ell^{\lfloor L/2\rfloor},
```
Thus we may assume $\ell^\alpha\mid u$. Removing the common factor and dividing by a unit gives some fixed $\lambda$ for which we require
```math
 m'-n'\equiv \lambda\bmod\ell^b,\qquad
 b=\lfloor L/2\rfloor-\alpha .
```
For each $x$ there are at most four root pairs. To obtain (3) it suffices to convert this necessary condition into an integer polynomial congruence of degree at most 20 whose coefficients are not all divisible by $\ell^{2\beta+1}$.

**Linear case $R=0$.** We have $m'=-w q'(x)/q(x)^2$. Substitute and multiply by $q(x)^2 q(x+s)^2$ to get a polynomial. Reducing it further modulo $q(x)$ gives remainder
```math
 -w q'(x)q(x+s)^2\bmod q(x).
```
The polynomial $q(x)=x(x-1)$ has no repeated roots modulo $\ell$, and $w$ is a unit. If $\beta=0$ the two-point set $`\{0,1\}`$ cannot be invariant under a nonzero translation. If $\beta>0$, modulo $q(x)$ we have $q(x+s)\equiv s(q'(x)+s)$ with the parenthesis a unit modulo $\ell$ in the quotient. Both cases give the required coefficient condition.

**Quadratic case $R=1$.** Use $D(x)=q(x)^2+4w$ and $H(x)=q'(x)q(x)$. At a simple root,
```math
 2m'=-q'(x)\pm H(x)/\sqrt{D(x)} .
```
For $n'$ use $x+s$. Since $q'(x+s)-q'(x)=2s$, we need only eliminate the two radicals. For brevity write $D_1=D(x),D_2=D(x+s)$ and $H_1=H(x),H_2=H(x+s)$. For some fixed integer $c$ a necessary condition is that the following polynomial vanish modulo $\ell^b$,
```math
 (c^2D_1D_2-H_1^2D_2-H_2^2D_1)^2
      -4H_1^2H_2^2D_1D_2 .
```
Its degree is at most 20. By the choice of $\ell$ the polynomial $D_1$ has no repeated root modulo $\ell$. Indeed, a common root of $D_1$ and $D_1'=2H_1$ would imply $w\equiv0$ or $(d^2+4)^2+64w\equiv0$. Thus $H_1$ is invertible modulo $(\ell,D_1)$. Reducing the polynomial above modulo the monic polynomial $D_1$ gives $H_1^4D_2^2\bmod D_1$.

If $\beta=0$, the four distinct roots of $D_1$ in the algebraic closure cannot be invariant under a nonzero translation, since every translation orbit has $\ell>4$ points. Thus the remainder is not identically divisible by $\ell$. If $\beta>0$ then $D_2\equiv s(D_1'+sJ)\bmod D_1$, where $J$ is an integer polynomial and the parenthesis is invertible modulo $(\ell,D_1)$. Hence the exact common power in the remainder is $\ell^{2\beta}$. Since $D_1$ is monic, the coefficients of the original polynomial cannot all be divisible by $\ell^{2\beta+1}$ either.

**Root count.** Remove the common power of $\ell$ from all coefficients. We now require the value of a polynomial nonzero modulo $\ell$ and of degree at most 20 to be divisible by $\ell^{b-2\beta}$. Its solutions occupy a proportion of at most
```math
 20\ell^{-\lceil(b-2\beta)/20\rceil}
```
Indeed, otherwise we could choose one solution in each of 21 distinct classes modulo $\ell^{\lceil(b-2\beta)/20\rceil}$. In Lagrange interpolation the valuation of each denominator is the sum of the valuations of 20 differences, strictly below $b-2\beta$. Hence all coefficients would be divisible by $\ell$, a contradiction. Now $b-2\beta\ge0.47L-1$ and $\ell=P^{o(1)}$, giving (3).

### 4. One differencing step

By the Chinese remainder theorem split the summand of $S_a$ into three factors
```math
 U(x)\,V(x)\,W(x),
```
of respective moduli $2d^2 A,B,P$. Each factor is an exponential sum over the corresponding roots, with its frequency multiplied by a unit in the corresponding modulus. Each is periodic with that modulus and bounded in absolute value by $P^{o(1)}$. In particular, the frequency $a'$ of $W$ satisfies the hypothesis of (3).

Put $D_0=2d^2 A$ and $J=\lfloor P^{1/100}\rfloor$. Extend $V(x)W(x)$ by zero outside $1\le x\le N$ and denote the resulting function by $G(x)$. By periodicity of $U$, for $0\le j<J$,
```math
 S_a=\sum_{x\in\mathbb Z} U(x) G(x+j D_0).
```
Since $J D_0\ll P^{1/100+80/81}=o(N)$, averaging over $j$, applying Cauchy–Schwarz and expanding the square gives
```math
 |S_a|^2\ll N P^{o(1)}
 \left(\frac NJ+\max_{1\le j \lt J}
 \left|\sum_x G(x)\overline{G(x+jD_0)}\right|\right).
```
The off-diagonal term is the sum over an interval of a periodic function of period $BP$. For $s=jD_0$ we have $v_\ell(s)\le L/100$. Over a complete period, even with any additional linear phase $e(ux/(BP))$, we may still sum the two factors separately. Use the trivial bound modulo $B$ and (3) modulo $P$. Thus the total is at most
```math
 B P^{1-47/2000+o(1)}
     =P^{1+1/81-47/2000+o(1)}.
```
The interval has length at most $N=P^{1+o(1)}< BP$, so Fourier expansion of the interval indicator costs only a factor $O(\log P)$. Since $47/2000-1/81>1/100$ the off-diagonal term is smaller even than $N/J$. Taking square roots gives (2), proving the result under the divisibility condition.

## Part two simple roots at small primes and their coverage

This part is restricted to $`d\in\{2,3,5,6,7\}`$. In Part I, Section 2 the quadratic equation in $m$ has discriminant $q(x)^2+4w$, exactly $G(x-d/2)$. Here we instead take two exceptional numerators both congruent to 1 modulo $d$ and use a simple root of $G$ to shorten the congruence period for admissible multiplicities. Below $q$ denotes a prime and $p$ is also a prime variable. We retain $p_{\mathrm{tot}}$ for the numerator of the minimum sum. Also write $F(z)=G(dz/2)$.

**Which additional deficits does the simple-root test cover?** For instance, when $d=2,j=0$ Part I covers only even deficits. Take $h\equiv5\bmod6$. Then $G(z)=(z^2-2)^2+16h$, with $G(1)\equiv0\pmod3$ and $G'(1)=-4\not\equiv0\pmod3$. Thus $q=3$ suffices. This test works for all $h\equiv2\bmod3$.

In general a nonzero simple root requires $z^2-D\not\equiv0\bmod q$, so $-w$ is a nonzero square modulo $q$. Sections 1–3 prove that passing the simple-root test implies $R_3(M)\ll h^{1/2-\eta/4}$. Section 4 estimates the number of deficits that fail the test. Section 5 separately gives a uniform improvement under the generalized Riemann hypothesis.

### 1. Shortening the congruence period

Take positive odd integers $U\equiv1\bmod d$ and $\ell$ with $d\ell=o(U)$. Use $m$ copies of numerator $a=U+d(1+\ell)/2$ and $t-m$ copies of numerator $b=U+d(1-\ell)/2$, completing the sum with $d$. By the deficit identity we need only
```math
 P(t,b)=t^2+t\big((b-d/2)^2-D\big)\equiv w\bmod Q,\qquad
 Q=2d U\ell,\qquad t\equiv j\bmod 2d,
```
and $P(t,b)\le w\le P(t,a)$. Then $m=(w-P(t,b))/Q$. Modulo $2d$, since $b\equiv1\bmod d$ and $b(b-d)-1\equiv-d\bmod 2d$, the stated residue of $t$ suffices.

Take the least $k$ such that $q^k\ge h^\eta$, so $h^\eta\le q^k<h^{2\eta}$. Arrange that
```math
 U\asymp h^{1/4+\eta/8},\quad G(U)\equiv0\bmod q^{2k},\quad
 q^{2k}\Vert\ell,\quad (2d,U\ell)=(U,\ell)=1 .
```
Modulo $q^{2k}$ the discriminant in $t$ equals $G(U)\equiv0$. After completing the square we need only $2t+U^2-D\equiv0\bmod q^k$. Thus choosing one root at each remaining prime power yields an entire class modulo $Q/q^k$ of admissible $t$.

Let $t_a,t_b$ be the positive real roots of $P(t,a)=w,P(t,b)=w$, respectively. Both are $\asymp h/U^2$, and
```math
 t_b-t_a=\frac{Q t_a}{t_b+t_a+b(b-d)-1}\asymp Qh/U^4\asymp Qh^{-\eta/2}.
```
This exceeds the required period, so the chosen class contains an integer $t\in[t_a,t_b]$. The exceptional numerator sum is $\le a t_b\ll h/U=o(p_{\mathrm{tot}})$. Since the actual deficit satisfies $h=O(p_{\mathrm{tot}})$ we can complete the numerator sum with the main value. Thus $R_3\le t\ll h^{1/2-\eta/4}$.

### 2. Finding a suitable $U$ among primes in prescribed residue classes

We need only a classical consequence. There is an absolute $C$ such that if $X\ge L^C$, $(c,L)=1$ and $L$ is sufficiently large, then
```math
 \#\{X \lt p\le2X:p\ \text{prime},\ p\equiv c\bmod L\}
 \gg X/(L^2\log X).
```
Subtract the estimates at $2X,X$ in [the quantitative Linnik theorem, Theorem 2](https://terrytao.wordpress.com/2015/02/22/254a-notes-7-linniks-theorem-on-primes-in-arithmetic-progressions/). If there is an exceptional zero $\beta=1-\epsilon/\log L$, the worst main term is $`\varphi(L)^{-1}\int_X^{2X}(1-v^{\beta-1})\,dv\gg \epsilon X/\varphi(L)`$. For sufficiently large $C$ the exponential error term in the theorem is $O(\epsilon^{cC})$ times $X/\varphi(L)$ and can be absorbed. By [Siegel's theorem, Theorem 62](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) we may take $\epsilon\gg L^{-1/4}$, so the other term $O((\log L)^2/L)$ is also sufficiently small. Without an exceptional zero subtract directly. Finally remove higher prime powers. Their error $O(\sqrt X\log^2 X)$ is also absorbed.

Fix $0<\eta<\min(10^{-4},1/(100C))$. Choose $p_0$ from $101,103$ distinct from $q$. Put $X=h^{1/10}$ and choose $e$ so that $h^{1/4+\eta/8}\le p_0^e X < p_0 h^{1/4+\eta/8}$, then set $U=p_0^e p$. By hypothesis we can lift a nonzero simple root of $G$ modulo $q^{2k}$. Combine it with $U\equiv1\bmod d$ to prescribe a reduced residue class for $p$ modulo $L=dq^{2k}$. By the bound above there are at least $X^{0.95}$ candidate primes in $X<p\le2X$. Remove the $O(1)$ primes dividing $w((d^2+4)^2+64w)$.

We also require that every nonzero residue class modulo $p_0$ contain $\gg Z/\log Z$ primes $s\in[Z,2Z]$ for which $G(U)$ is a nonzero square modulo $s$. Here $Z=(\log h)^{20}$ and we exclude $s=q$. In each class the total number of candidate primes is $N\asymp Z/\log Z$ by the prime number theorem for a fixed modulus. For each $s$ let $I_s(n)$ indicate that $G(p_0^e n)$ is a nonzero square modulo $s$. It has mean $\mu_s\ge1/3$. Indeed, when $w\equiv0$ we need only exclude at most two roots. Otherwise $G$ has a nonzero simple root over the algebraic closure, and [Weil's bound for quadratic character sums](https://www.math.toronto.edu/swastik/courses/rutgers/finitefields-F13/weil.pdf) gives a character sum of size $O(\sqrt s)$.

Over all integers $X<n\le2X$ take $r=\lfloor\log X/(4\log(2Z))\rfloor$ and expand to obtain
```math
 \sum_n\left|\sum_s(I_s(n)-\mu_s)\right|^{2r}
 \ll X N^r(2r)^{2r}+N^{2r} X^{1/2}.
```
If no prime appears exactly once there are at most $r$ distinct primes. Recording them in order of first appearance and the index at each position gives the first term. If some prime appears just once, the mean over a complete period is zero and the period is at most $(2Z)^{2r}\le X^{1/2}$. Hence the number of integers with $\sum_s I_s(n)<N/6$ is at most
```math
 O\big(X(12r)^{2r}N^{-r}+6^{2r}X^{1/2}\big)
 =X^{\,1-(1-2/20)/4+o(1)}\ \text{or less}.
```
The union over a fixed number of residue classes still has size less than $X^{0.95}$, so we can choose $p$ to meet all the conditions.

### 3. Using two products to meet the conditions modulo $p_0^e$ and $p$ simultaneously

First choose a nonzero $\ell_0$ modulo $p_0$ such that $F(\ell_0)$ is a nonzero square. As in the preceding section, apart from the immediate case $w\equiv0$ there are at least $(p_0-1-4-3\sqrt{p_0})/2>0$ suitable residues. From the primes selected there choose one $s_0\equiv\ell_0 q^{-2k}\bmod p_0$. Divide the remaining suitable primes congruent to $1\bmod p_0$ into two groups, each containing $\gg Z/\log Z$ primes. From each group form products of
```math
 n_0=\lfloor0.07\log h/\log Z\rfloor
```
distinct primes, giving sets $\mathcal A,\mathcal B$, respectively. Unique factorization and the binomial coefficients give
```math
 A,B=h^{0.07+o(1)},\qquad
 |\mathcal A|,|\mathcal B|\ge h^{0.07(1-1/20)+o(1)}.
```
Write $\ell=q^{2k}s_0 AB$. This is smaller than $U$ by a power, and the discriminant $F(\ell)$ modulo $p_0$ is already a nonzero square, which lifts to $p_0^e$. At every $s\mid s_0 AB$ the discriminant $G(U)$ is already a nonzero square.

Finally make $F(\ell)$ a nonzero square modulo $p$ as well. Write $f(x)=F(q^{2k}s_0 x)$. By the choice of $p$, the polynomial $f$ modulo $p$ has four distinct nonzero roots over the algebraic closure. For the quadratic character $\chi\bmod p$, Cauchy–Schwarz gives
```math
 \left|\sum_{A\in\mathcal A,B\in\mathcal B}\chi(f(AB))\right|^2
 \le |\mathcal A|\sum_{B,B'\in\mathcal B}
 \sum_{x\bmod p}\chi(f(xB)f(xB'))
 \ll |\mathcal A|\big(p|\mathcal B|+\sqrt p|\mathcal B|^2\big).
```
Here $A,B<p$. For each $B$ at most four $B'$ give coincident root sets. Use Weil's bound for the rest. Since both sets have size greater than $p^{0.6}$, the preceding bound is $o(|\mathcal A|^2|\mathcal B|^2)$. There are at most $4|\mathcal A|$ zeros in total, so we can choose a nonzero square. Thus all local conditions hold, completing the construction of Part II, Section 1.

### 4. A fixed power saving over the square-root bound for the number of deficits failing the test

Fix $d,j$. There is an absolute $\delta>0$ such that only $O(Y^{1/2-\delta})$ deficits in $1\le h\le Y$ fail the simple-root test. This also gives the pointwise bound $R_3\ll h^{1/2-\eta/4}$ outside the same exceptional set.

We need only consider $Y\le h<2Y$ and then sum over dyadic intervals. Write
```math
 E=d^2+4,\qquad A=-w,\qquad B=E^2+64w,\qquad Z=Y^{\eta/2}.
```
For an odd prime in $Z<q\le2Z$, if $(A/q)=1$ and $(B/q)=-1$, write $u^2=A\bmod q$. The two numbers $D+2u,D-2u$ have product $B/16$, so exactly one is a nonzero square. This gives a nonzero simple root of $G$. Below we consider only $h$ for which no such simple root can be found.

#### 1. At least one of three integers has very few possible squarefree parts

Let $\mathcal P$ be the set of all primes in the indicated interval, with $N=|\mathcal P|\asymp Z/\log Z$. Apart from the $O_\eta(1)$ primes dividing $AB$, each satisfies
```math
 (1+(A/q))(1-(B/q))=0.
```
Thus among $A,B,AB$ some $T$ satisfies
```math
 \left|\sum_{q\in\mathcal P}(T/q)\right|\ge N/4.
```
Write $T=k s^2$ with $k$ signed and $|k|$ squarefree. Replacing the argument by $k$ changes at most $O_\eta(1)$ terms. For odd primes $q$ the symbol $(k/q)$ equals the primitive quadratic character $\psi_k(q)$ of fundamental discriminant $k$ or $4k$, taking the former precisely when $k\equiv1\bmod4$. Its conductor is $\ll Y^2$. Count $k=1$ separately as one choice.

Fix an integer $r>10/\eta$ and let $a_n$ count ordered products of $r$ primes from $\mathcal P$ giving $n$, with repetitions allowed. Then $\sum_n |a_n|^2\le r!N^r$. The multiplicative large sieve gives
```math
 \sum_{|k|\ll Y^2}^{*}\left|\sum_{q\in\mathcal P}\psi_k(q)\right|^{2r}
 \ll \big(Y^4+(2Z)^r\big) r! N^r ,
```
where the star restricts the sum to the squarefree $k$ above. Thus only $O_\eta((\log Y)^r)$ values of $k$ reach $N/5$ in absolute value.

This large sieve follows directly from the spacing estimate on the circle in [Section 3 of the article on the maximum number of exceptions](maximum-exception-count.md). Indeed, for a primitive character $\psi$ of conductor $m$ put $\tau=\sum_{b\bmod m}\overline{\psi(b)}e(b/m)$. Then $\sum_b\overline{\psi(b)}e(bn/m)=\tau\psi(n)$. In the coprime case simply change variables. Otherwise primitivity gives a unit $v\equiv1\bmod m/(m,n)$ with $\psi(v)\ne1$. Changing variables by multiplication by $v$ forces the left-hand side to vanish. Parseval's identity gives $|\tau|^2=m$. Hence
```math
 \left|\sum_n a_n\psi(n)\right|^2
 \le \frac{\varphi(m)}m\sum_{\substack{b\bmod m\\(b,m)=1}}
 \left|\sum_n a_ne(bn/m)\right|^2.
```
Each $m$ corresponds to at most two $k$, and distinct reduced fractions are separated by $\gg Y^{-4}$. Apply the spacing estimate on the circle with interval length parameter a sufficiently large constant times $Y^4+(2Z)^r$.

#### 2. Fixing the squarefree part and counting square multiples

Let $C$ be the constant in Part II, Section 2, enlarged to satisfy $C\ge 2$, and put $\kappa=\eta/(100C)$. If $T=A$ or $B$, with $|k|>Y^\kappa$, then since $T$ is linear in $h$, there are at most $O(Y^{1/2-\kappa/2})$ values of $s$, each determining one $h$.

If $T=AB$ put $k'=-k>0$. Then $w(E^2+64w)=k's^2$, so
```math
 x^2-k'y^2=E^4,\qquad x=128w+E^2,\quad y=16s .
```
In all there are only $O(\log Y)$ such $h$. Indeed, order the positive solutions by increasing $x$ and write $`\alpha=x+\sqrt{k'}\,y`$. Consecutive solutions satisfy
```math
 \frac{\alpha_2}{\alpha_1}-\frac{\alpha_1}{\alpha_2}
 =\frac{2\sqrt{k'}(x_1 y_2-x_2 y_1)}{E^4}\ge\frac{2}{E^4},
```
The determinant is a positive integer since $y/x$ increases strictly with $x$. Thus $\alpha$ grows by at least a fixed factor and is always $\ll Y$.

It remains to consider $T=A,B$ with $|k|\le Y^\kappa$. Then $1\le s\le S\ll\sqrt Y$. In each case we select at least $Y^{\eta/3}$ primes $q\in\mathcal P$ such that at each prime at least $q/10$ residue classes of $s$ yield a nonzero simple root of $G$.

* If $A=k s^2$ take $q\equiv1\bmod 4|k|$. The interval prime lower bound of Part II, Section 2 gives at least $\gg Z/(k^2\log Z)\ge Y^{\eta/3}$ such primes, using the prime number theorem for a fixed modulus for the finitely many small moduli. Then $(k/q)=1$. Take $v^2=k\bmod q$. We need only $s\ne0$ and that $D+2v s$ be a nonzero square.
* If $B=k s^2$ all $q\in\mathcal P$ are available. Since $16G(X/2)=X^4-2E X^2+k s^2$, it suffices to have $k s^2=X^2(2E-X^2)$ and $X\ne0,\ X^2\ne E$. Summing the number of solutions over $X\ne0$ gives $q+O(1)$ since $\sum_X((2E-X^2)/q)=O(1)$, the latter by counting differences of squares. Exclude the $O(1)$ solutions with $X^2=E$. Each $s$ corresponds to at most four $X$, leaving enough admissible residues.

Let $J$ denote the number of selected primes and $I_q(s)$ the indicator of an admissible residue, of mean $\mu_q\ge1/10$ modulo $q$. Summing by periods and applying the Chinese remainder theorem gives
```math
 \sum_{1\le s\le S}\left|\sum_q(I_q(s)-\mu_q)\right|^2
 \ll S J+Z^2 J^2.
```
The off-diagonal terms have zero mean over a full period $q q'$, and the endpoint error is at most $q q'$. Here all $I_q(s)$ must vanish, so there are only $O(S/J+Z^2)$ such $s$.

Combining the cases and multiplying by the power of the logarithm from step 1 allows $\delta=\kappa/3$.

### 5. A uniform consequence under the generalized Riemann hypothesis

Assuming the generalized Riemann hypothesis for Dedekind zeta functions of number fields, for every fixed $\varepsilon>0$ and all sufficiently large $h$ we have
```math
 R_3(M)\ll_\varepsilon h^{7/15+\varepsilon}.
```
This section uses the period-shortening argument of Part II, Section 1 independently.

First put $g(X)=(X^2-d^2-4)^2+64w=16G(X/2)$ and take
```math
 B=\operatorname{rad}\big(2d\,g(0)\,|\operatorname{disc}(g)|\big).
```
Here $\operatorname{rad}$ denotes the product of distinct prime divisors, and $w>0$ ensures that $g$ has no repeated roots. Let $K$ be the compositum of the splitting field of $g$ with $\mathbb Q(\sqrt B)$. Its degree is at most $48$ and its absolute discriminant at most $h^{O(1)}$. Indeed, products of the powers from $0$ through $3$ of each of the four roots with powers $0,1$ of $\sqrt B$ span $K$. Extract a basis. All conjugates of these algebraic integers are $h^{O(1)}$, giving the stated bound for the basis discriminant, which is an integer multiple of the field discriminant.

By the [effective Chebotarev theorem, Theorem A in the introduction](https://www.numdam.org/item/10.5802/aif.3274.pdf#page=3) choose an unramified prime $q\ll(\log h)^2$ splitting completely in $K$. Every prime divisor of $B$ ramifies in $\mathbb Q(\sqrt B)$, so $q\nmid B$. Thus $G$ has a nonzero simple root modulo $q$ and $G(0)\not\equiv0\bmod q$.

We may assume $0<\varepsilon<1/100$. Take
```math
 \lambda=1/15-\varepsilon,\qquad X=h^{4/15-\varepsilon/2},\qquad
 k=\left\lceil\lambda\log h/\log q\right\rceil,\qquad \ell=q^{2k}.
```
Use a simple root of $G$ to prescribe a unit $u$ modulo $\ell$ with $G(u)\equiv0\bmod\ell$. Take the residue $c$ modulo $L=8d\ell$ satisfying both $u\bmod\ell$ and $1\bmod 8d$. We seek a prime in $X<U\le2X$ with $U\equiv c\bmod L$ such that $F(\ell)$ is a nonzero square modulo $U$.

Since $\ell$ is odd, $A=F(\ell)$ is a positive integer and $A\equiv G(0)\not\equiv0\bmod q$. Let $\chi_A(n)=(A/n)$ be the quadratic character modulo $4A$, allowing the principal character when $A$ is a square. By the [character sum estimate under the generalized Riemann hypothesis, Exercise 46](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/), for any Dirichlet character $\psi$ of modulus $h^{O(1)}$,
```math
 \sum_{X \lt n\le 2X}\Lambda(n)\psi(n)
 =[\psi\ \text{principal}]X+O(\sqrt X\log^2 h).
```
Expand $1_{n\equiv c\bmod L}$ in characters modulo $L$, multiply by $1$ and $\chi_A(n)$ in turn and sum. The first term has main term $X/\varphi(L)$. If the second term has a main term, the primitive conductor of $\chi_A$ divides $L$ and is coprime to $q$. It therefore divides $8d$ and the character takes the value 1 at $c$, so this main term is also positive. The total error is $O(\sqrt X\log^2 h)$ since the absolute values of the expansion coefficients sum to 1. Removing higher prime powers and prime divisors of $A$ leaves the error of the same order. Since $L=h^{2\lambda+o(1)}=o(\sqrt X/\log^2 h)$ the sum with weight $1+\chi_A$ is positive, proving existence of the required prime.

Now $\ell=o(U)$. The congruence is soluble modulo $U$, and modulo $\ell$ the period shortens to $q^k$. The admissible interval of Part II, Section 1 has length $\asymp Qh/U^4$, whose ratio to the period $Q/q^k$ is $\asymp hq^k/U^4\gg h^\varepsilon$. Hence $R_3\ll h/U^2\ll h^{7/15+\varepsilon}$.
