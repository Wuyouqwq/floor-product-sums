# A pointwise square-root lower bound for the count with at most three distinct positive values

We use the [classification of counts with at most three distinct positive values](counting-with-at-most-three-values.md). Suppose the minimum sum is $`p_*/\sqrt d`$, where $`d=2,3,5,6,7`$, $`p_*=dn+j`$ and $0\le j<d$. Put
```math
h=d\binom n2+nj-M.
```

**Theorem.** For every sufficiently large realized deficit $h$,
```math
\boxed{K_3(M)\gg\sqrt h.}
```
This remains true if we count only optimizers using exactly the three numerators $d,b_-,b_+$ with $d<b_-<b_+$ and $b_\pm\equiv1\bmod d$. The constant is independent of $h$. The theorem covers noninteger plateaus in all three classes A, B and C. In Class C it gives a lower bound matching the typical order.

**Why is this the best uniform lower bound for Class C?** For any sufficiently large $Y$ choose a long enough [plateau on the square-root-of-2 lattice with even numerator](comparing-two-sampling-laws.md) for all deficits $Y\le h<2Y$ to occur. About half are odd and belong to Class C. By [Section 3 of the classification](counting-with-at-most-three-values.md) the counts for these Class C targets sum to $O(Y^{3/2})$, so at least one deficit satisfies $K_3\ll\sqrt Y$. Thus no factor tending to infinity can be added to the uniform lower bound. Whether $K_3=O(\sqrt h)$ for every Class C deficit remains open. The current [pointwise upper bound](two-nonmultiple-numerators.md) is $O_\epsilon(h^{7/11+\epsilon})$.

**Proof strategy.** Choose $U\asymp h^{1/4}$ and a smaller $\ell$ to determine two numerators $b_\pm$, each of order $h^{1/4}$. The total number of exceptions in the construction satisfies $t\asymp\sqrt h$. We use it only to distinguish optimizers and need not attain the minimum $R_3(M)$. To compensate for losses from the congruence conditions, count both roots separately whenever a small prime factor admits two roots. We then separate the two large prime factors of $\ell$ by a power of the scale, so that a fourth moment estimate can handle the condition at the largest prime factor of $U$ separately.

## 1. From a choice of local roots to an optimizer

Write
```math
 x=h^{1/4},\quad L=\log x,\quad w=2dh-j(d-j),\quad
 D=d^2/4+1,\qquad F(y)=(y^2-D)^2+4w .
```
We invert the denominators 2 and 4 only at odd primes. Let $U,\ell$ be coprime squarefree positive integers, both coprime to $2d$, with $U\equiv1\bmod d$. Put
```math
 b_\pm=U+d(1\pm\ell)/2,\quad
 P(t,b)=t^2+t\bigl(b(b-d)-1\bigr),\quad
 \Delta=2dU\ell .
```
By [equations (5) and (6) in Section 3 on the maximum number of exceptions](../05-values-and-exceptions/maximum-exception-count.md), to have $t$ exceptions, of which $m$ are $b_+$ and the rest $b_-$, it suffices that
```math
 t\equiv j\bmod d,\qquad
 m=\frac{w-P(t,b_-)}{\Delta}\in\mathbb Z,\qquad 0 \lt m \lt t,
 \tag{1}
```
and that copies of $d$ can fill the remaining numerator sum. Since $b_-\equiv1\bmod d$, we have $b_-(b_--d)-1\equiv-d\bmod 2d$. If $t=j+dz$, then
```math
 (t^2-dt)-(j^2-dj)=d(2jz+dz(z-1))\equiv0\bmod 2d.
```
Thus the first condition takes care of the congruence modulo $2d$. At the remaining primes the discriminants of the quadratic congruence in $t$ are
```math
 \begin{cases}
 F(U) & \text{modulo }s,\ s\mid\ell,\\[0pt]
 F(d\ell/2) & \text{modulo }s,\ s\mid U ,
 \end{cases}\qquad s\text{ prime}.
 \tag{2}
```
This follows from $b_-(b_--d)-1=(U-d\ell/2)^2-D$. We use only cases in which the discriminant is a nonzero square, giving two distinct roots at each prime.

Fix a sufficiently large odd prime $r$ and require $r\mid\ell$. Choose a sufficiently small constant $c>0$ and impose
```math
 cx\le U<2cx,\qquad 0 \lt d\ell\le cx/10 .
 \tag{3}
```
Let $t_\pm$ be the positive real roots of $P(t,b_\pm)=w$. Now $d<b_-<b_+$, $b_\pm\ll cx$ and $t_\pm\asymp x^2$. By the quadratic formula both roots are $\sqrt w+O(c^2x^2)$. Hence
```math
 \frac{t_--t_+}{dU\ell}
 =\frac{2t_+}{t_-+t_++b_-(b_--d)-1}
 =1+O(c^2)>1-\frac1r .
```
Fix a root at every prime except $r$. Switching between the two roots modulo $r$ gives, by the Chinese remainder theorem, two residues modulo $dU\ell$ separated by a nonzero integer multiple of $1/r$ of a period. The largest gap is at most $1-1/r$ of a period. Thus the open interval $(t_+,t_-)$ contains an admissible $t$, automatically giving $0<m<t$. The two exceptional numerators contribute at most $`b_+t=O(x^3)=o(p_*)`$ in total. Indeed, taking $`n_0=\lceil p_*/\sqrt d\rceil-1`$ ones gives a coordinate sum strictly below $g(M)$, so $M>\binom{n_0}2$ and hence $`h=O(p_*)`$. The remaining numerator sum is a positive multiple of $d$.

Each choice of roots away from $r$ therefore gives at least one optimizer. Different choices yield different residues of $t$ at some prime. Different pairs $(U,\ell)$ cannot give duplicates either, since $b_-+b_+=2U+d$ and $b_+-b_-=d\ell$.

## 2. Local root counts and two mean estimates

For an odd prime $s\nmid d$ put
```math
 \nu_s(y)=2\,\mathbf1_{\{F(y)\text{ is a nonzero square modulo }s\}},
 \qquad
 \mu_s=\frac1{s-1}\sum_{y\in\mathbb F_s^\times}\nu_s(y).
```
For squarefree $n$ write $\nu_n=\prod_{s\mid n}\nu_s$ with $\nu_1=1$. Uniformly,
```math
 \mu_s\ge 1-C/\sqrt s .
 \tag{4}
```
If $s\mid w$ it suffices to exclude the zeros of $F$. If $s\nmid w$, the quadratic $(u-D)^2+4w$ has two distinct roots, at least one nonzero, so $F(y)$ has a nonzero simple root over the algebraic closure. Writing $\chi_s$ for the quadratic character, we have $`\nu_s=1+\chi_s(F)-\mathbf1_{\{F=0\}}`$. By the [Weil bound for quadratic character sums](https://www.math.toronto.edu/swastik/courses/rutgers/finitefields-F13/weil.pdf) the character sum is $O(\sqrt s)$, proving (4).

Below $q\sim Q$ means $Q\le q<2Q$. When $q$ denotes a prime we count only primes. Write
```math
 E(Q;k)=\max_{(b,k)=1}
 \left|\#\{q\sim Q:q\equiv b\bmod k\}
 -\frac1{\varphi(k)}\int_Q^{2Q}\frac{dt}{\log t}\right|.
```
By the [Bombieri–Vinogradov theorem, Vaughan, p. 3](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=3), for every fixed $A>0$,
```math
 \sum_{k\le Q^{1/3}}E(Q;k)\ll_A Q(\log Q)^{-A}.
 \tag{5}
```
The original theorem gives an estimate for the von Mangoldt function. Remove higher prime powers on $[Q,2Q]$ and use partial summation. The higher powers contribute an error of at most $O(\sqrt Q\log^2 Q)$ per modulus, so their total over the allowed range of moduli still admits a power saving.

We also need the [additive large sieve and duality principle, Vaughan, pp. 7–9](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=7). If $\mathcal Q$ is any set of primes $q\sim Q$ and $f_q$ has mean zero modulo $q$ and absolute value at most 2, then
```math
 \sum_{Y\le n<2Y}\left|\sum_{q\in\mathcal Q}f_q(n)\right|^2
 \ll(Y+Q^2)\#\mathcal Q .
 \tag{6}
```
Indeed, expand $f_q$ in a finite Fourier series with frequencies $b/q$ for $1\le b<q$. Their pairwise distances on the circle are at least $1/(4Q^2)$. For each $q$ the sum of squared absolute coefficients is at most 4, so the dual large sieve gives the result.

## 3. Choosing $U=vp$ while retaining many admissible primes

Choose a constant $z>2d$ sufficiently large that $C/\sqrt s<1/2$ for $s>z$, with $C$ as in (4). Choose the fixed prime $r>z$ above. By (4) we can choose a unit residue class $u_0$ modulo $dr$ satisfying
```math
 u_0\equiv1\bmod d,\qquad \nu_r(u_0)=2.
```
Put $Z=x^{1/1000}$. We use two estimates from [Mertens' theorem](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/),
```math
 \sum_{s\le Z}\frac1s=\log\log Z+O(1),\qquad
 \sum_{s\le Z}\frac{\log s}{s}=\log Z+O(1),
```
where both sums run over primes only.

### 1. The small factor $v$

Let $v$ range over products of distinct primes with $z<s\le Z$ and $s\ne r$, including the empty product 1. Retain only those with
```math
 v\le x^{0.04},\qquad \sum_{s\mid v}s^{-1/2}\le C_1 .
 \tag{7}
```
For sufficiently large $C_1$ the retained $v$ satisfy $\sum_v1/v\gg L$. Indeed, before truncation the total weight is $\prod_s(1+1/s)\asymp L$. Normalizing the weights $1/v$ gives each $s$ inclusion probability $1/(s+1)$. Thus the expectation of $\log v$ is at most $0.001L+O(1)$, and that of the second sum is at most $\sum_s s^{-3/2}=O(1)$. Apply Markov's inequality.

Require further that for each power of 2 denoted by $Q$ in $x^{0.31}\le Q\le x^{0.70}$ and each unit class $b$ modulo $v$,
```math
 \#\{q\sim Q:q\equiv b\bmod v\}\gg Q/(\varphi(v)L).
 \tag{8}
```
Fix $Q$. If some class contains fewer primes than half the main term in (5), then $1/v\ll LE(Q;v)/Q$. Since $x^{0.04}<Q^{1/3}$, applying (5) with $A=5$ and summing over the $O(L)$ choices of $Q$ shows that the total discarded weight is $O(L^{-3})$. Denote the remaining set by $\mathcal V$. Then
```math
 \sum_{v\in\mathcal V}1/v\gg L.
 \tag{9}
```
By (4), (7) and the Chinese remainder theorem, for each constant $b$ coprime to $v$ we also have
```math
 \frac1{\varphi(v)}\sum_{y\in(\mathbb Z/v\mathbb Z)^\times}\nu_v(by)
 =\prod_{s\mid v}\mu_s\ge \exp(-2CC_1)\gg1 .
 \tag{10}
```
For $v=1$ we take a single residue class by convention.

### 2. Choosing the large prime factor $p$ to retain enough medium-sized primes

Fix $v\in\mathcal V$ and take
```math
 Y=cx/v,\qquad p\sim Y,\qquad p\equiv u_0v^{-1}\bmod dr,\qquad U=vp ,
```
where $p$ is prime. By (5) for a fixed modulus there are $\asymp Y/L$ choices. Discard the at most $O(1)$ primes $p$ dividing $w$, since $w\asymp x^4$ and $p\gg x^{0.96}$.

For each $Q,b$ as in (8) let $\mathcal Q$ denote the set of primes in that class. Apart from $o(Y/L)$ exceptional $p$, we have simultaneously for all these $Q,b$
```math
 \#\{q\in\mathcal Q:\nu_q(U)=2\}\gg Q/(\varphi(v)L).
 \tag{11}
```
Apply (6) over all integers $Y\le n<2Y$, taking $f_q(n)$ to be $\nu_q(vn)$ minus its mean over all residues modulo $q$. Since $q\nmid v$, this mean is at least $3/4$ by (4) once $x$ is sufficiently large. If there are fewer than $`\#\mathcal Q/4`$ good primes, the absolute deviation is at least $`\#\mathcal Q/4`$. Thus for this $Q,b$ there are at most $`O((Y+Q^2)/\#\mathcal Q)`$ exceptional integers. Applying (8) and summing over $b$ gives at most
```math
 O\left((Y+Q^2)v^2 L/Q\right)
 \ll (Y x^{-0.23}+x^{0.78})L .
```
Summing over the $O(L)$ choices of $Q$ still gives $o(Y/L)$ uniformly in $v$.

### 3. Simultaneously securing a large enough reciprocal sum over small primes

Let $`\mathcal S=\{s:z<s\le Z,\ s\text{ prime},\ s\nmid rv\}`$. We can also arrange for $\gg Y/L$ choices of $p$ satisfying (11) to satisfy
```math
 \sum_{s\in\mathcal S}\frac{\nu_s(vp)}s\ge\log\log x-O(1).
 \tag{12}
```
Indeed, (4) and (7) give
```math
 \sum_{s\in\mathcal S}\frac{\mu_s}s\ge\log\log x-O(1).
```
Write $g_s(n)=\nu_s(vn)-\mu_s$, which has mean zero on the unit classes modulo $s$. Over all $p\sim Y$ in the original fixed progression we have
```math
 \sum_{p\equiv u_0v^{-1}\bmod dr,\ p\sim Y}
 \left|\sum_{s\in\mathcal S}\frac{g_s(p)}s\right|^2
 \ll Y/L .
 \tag{13}
```
Expand the square. The diagonal terms are controlled by $\sum_s s^{-2}<\infty$. For $s\ne s'$ separate the unit classes modulo $drss'$. There are $(s-1)(s'-1)$ classes in the original progression. The main term vanishes since both means are zero. After multiplication by $1/(ss')$ the total remaining error is at most $4E(Y;drss')$. Each modulus occurs at most twice and $drZ^2<Y^{1/3}$, so (5) bounds the sum of errors. Taking a sufficiently large fixed deviation threshold in (13) yields (12) after discarding at most half the original primes. Removing the few exceptions to (11) and the cases $p\mid w$ still leaves $\gg Y/L$ admissible choices of $p$.

For each such $p$ let $\mathcal A_0$ consist of all $a\le x^{0.02}$ for which $a$ is a product of distinct primes in $\mathcal S$ satisfying $\nu_s(U)=2$. Write $\omega(a)$ for the number of distinct prime factors. Then
```math
 \sum_{a\in\mathcal A_0}\frac{2^{\omega(a)}}a\gg L .
 \tag{14}
```
Without the size restriction on $a$, the left-hand side equals $\prod_{s\in\mathcal S}(1+\nu_s(U)/s)$. Taking logarithms and applying (12) shows that this product is $\gg L$. Normalizing these weights gives an expectation of $\log a$ at most $2\sum_{s\le Z}(\log s)/s\le0.002L+O(1)$, so restricting to $a\le x^{0.02}$ retains a fixed proportion of the weight.

## 4. Splitting $\ell$ into two parts of different orders

Fix $v,p$ as above. Let $J$ run over powers of 2 in $x^{0.32}\le J\le x^{0.38}$ and put
```math
 \kappa=\frac c{100dr},\qquad H=\frac{\kappa x}J,\qquad
 \ell=rAB,\qquad A=a q .
```
Choose $A,B$ by the following rules.

- Take a prime $B\sim J$ with $\nu_B(U)=2$.
- Choose $a\in\mathcal A_0$. For each $a$ take the unique power of 2 satisfying $H/a\le Q<2H/a$ and then a prime $q\sim Q$ with $\nu_q(U)=2$.

For sufficiently large parameters $x^{0.59}<Q<x^{0.70}$, hence $q>B$. We have $H\le A<4H$, so $d\ell<8dr\kappa x<cx/10$ as required in (3). The prime ranges and selection conditions ensure that $U,\ell$ are squarefree, pairwise coprime and both coprime to $2d$. Given $\ell$, its two largest prime factors in decreasing order are $q,B$, determining $J,a,A$ as well. Given $U$, the largest prime factor is $p$, so $v$ is also unique.

Fix two unit classes $i,k$ modulo $v$. Place the selected numbers with $A\equiv i$ in $\mathcal A_i$ and those with $B\equiv k$ in $\mathcal B_k$. Give $A$ weight $\alpha_A=2^{\omega(a)}$, the number of combinations of distinct roots at the prime divisors of $a$. By (11) and (14), uniformly,
```math
 W_i:=\sum_{A\in\mathcal A_i}\alpha_A
 \gg\sum_{a\in\mathcal A_0}\frac{2^{\omega(a)}H}{a\varphi(v)L}
 \gg\frac H{\varphi(v)},\qquad
 N_k:=\#\mathcal B_k\gg\frac J{\varphi(v)L}.
 \tag{15}
```
For each $a$ we take $q\equiv i a^{-1}\bmod v$. The sets of $A$ from different $a$ are disjoint because $q$ is the largest prime factor of $A$.

### The condition modulo $p$ costs only a constant factor

Put $\lambda=dr/2$ and let $\chi_p$ be the quadratic character modulo $p$. For each pair $i,k$ write $N=N_k$. We claim that
```math
 \sum_{A\in\mathcal A_i}\alpha_A
 \sum_{B\in\mathcal B_k}\chi_p(F(\lambda AB))=o(W_iN).
 \tag{16}
```
First bound the fourth moment. Since $p\nmid w$, the polynomial $F$ has a nonzero simple root over the algebraic closure. Expanding the left-hand side below gives
```math
 \sum_{y\bmod p}
 \left|\sum_{B\in\mathcal B_k}\chi_p(F(\lambda By))\right|^4
 \ll pN^2+\sqrt p\,N^4 .
 \tag{17}
```
For each quadruple $B_1,\ldots,B_4$ connect two positions when the corresponding polynomials $F(\lambda B_j y)$ share a nonzero root. If there is an isolated vertex the product still has a simple root, so the Weil bound above gives a sum $O(\sqrt p)$. Otherwise the graph has at most two connected components. For fixed $B_j$, at most 16 values can be adjacent to it, since their ratio must be the ratio of two nonzero roots of $F$, and the values of $B$ are distinct modulo $p$. Choose one value per component and then choose the others along a spanning tree. This gives $O(N^2)$ quadruples in all, for which the trivial bound $p$ suffices. This includes repeated values of $B_j$.

Since $`\#\mathcal A_i\ll H/v`$ and $A<4H<p$, and the divisor bound gives $\alpha_A\le x^{o(1)}$, we may apply Hölder's inequality over $A$ and extend the fourth moment to all residues modulo $p$. By (17) the absolute value of the left-hand side of (16) is at most
```math
 x^{o(1)}(H/v)^{3/4}(pN^2+\sqrt p\,N^4)^{1/4}.
```
Dividing by $W_iN$ and using (15) bounds the ratio by
```math
 x^{o(1)}\left(\frac p{(H/v)N^2}+
                     \frac{\sqrt p}{H/v}\right)^{1/4}=o(1),
```
since $H/v\gg x^{0.58}$, $N\gg x^{0.28}/L$ and $p\ll x$. Finally each $B$ excludes at most four values of $A$ for which $F(\lambda AB)=0\bmod p$. The total excluded weight is at most $4N x^{o(1)}=o(W_iN)$. Thus in each pair of unit classes at least a weight $W_iN_k/3$ satisfies $\nu_p(d\ell/2)=2$.

### Including the roots modulo $v$ and summing over all intervals

For fixed $i,k$ the number of choices of simple roots modulo $v$ is exactly $\nu_v(\lambda i k)$. Condition (2) is already satisfied at all prime divisors of $\ell$. At the divisors of $a$ count choices with weight $\alpha_A$. Leave the two choices at $r$ available to reach the interval, and fix one root at each remaining prime. Fix one root modulo $p$ as well. By Section 1, (10) and (15), the number of optimizers from this $J$ is at least
```math
 \frac13\sum_{i,k\in(\mathbb Z/v\mathbb Z)^\times}
 \nu_v(\lambda i k)W_iN_k
 \gg\frac{HJ}{\varphi(v)^2L}\sum_{i,k}\nu_v(\lambda i k)
 \gg\frac{x}{L}.
```
There are $\asymp L$ choices of $J$, recoverable from $\ell$, so each $U$ yields at least $\gg x$ optimizers. For fixed $v$ there are already $\gg x/(vL)$ choices of $p$. Finally (9) gives
```math
 K_3(M)\gg x\sum_{v\in\mathcal V}\frac{x}{vL}
 \gg x^2=\sqrt h .
```
With $v=1$ alone, the same argument gives $\gg\sqrt h/\log h$. Varying $v$ and counting the local roots as in (10) recovers precisely the last logarithmic factor.
