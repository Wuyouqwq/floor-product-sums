# The median minimum number of exceptions and the coverage count with at most three distinct positive values

Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, consider only those with at most three distinct positive values. Choose a most frequent positive value and remove all its occurrences. The remaining positive entries are called exceptions. Write $R_3(M)$ for the minimum number of exceptions, setting it to $\infty$ if no such optimizer exists. Let
```math
 F_C(X)=\#\{1\le M\le X:R_3(M)\le C\},\qquad
 H(X)=(\log X)^{1/4}\sqrt{\log\log X}\quad(X\ge3).
```

**Theorem.** The following two estimates hold.

1. For all $C,X\ge2$,
```math
 \boxed{\displaystyle F_C(X)\asymp
 X\min\left(1,\frac{C^2}{\log(2C)\sqrt{\log(2X)}}\right).} \tag{1}
```
2. For any fixed $0<\theta<1$ the $\theta$-quantile of $R_3(M)$ over $1\le M\le X$ satisfies
```math
 \boxed{\displaystyle
 \min\{C:F_C(X)\ge\theta\lfloor X\rfloor\}\asymp_\theta H(X)
 \qquad (X\to\infty).} \tag{2}
```

In particular, **the median has order exactly $(\log X)^{1/4}\sqrt{\log\log X}$**. If $C=o(H(X))$, the proportion of targets covered tends to zero. If $C/H(X)\to\infty$, the proportion tends to one.

**The two exceptional values can have very similar multiplicities.** For every fixed $0<\theta<1$ there exists a constant $K$ such that for sufficiently large $X$ at least a proportion $\theta$ of the targets admit an exact optimizer with exactly three distinct positive values. With the same $B=\lfloor K H(X)\rfloor$ for all these targets, one exceptional value occurs between $B$ and $1.01B$ times and the other between $1.02B$ and $1.03B$ times.

The two results present different difficulties. Substituting $C=\lfloor K H(X)\rfloor$, the fraction inside the minimum in (1) tends to $4K^2$. Thus the [uniform upper bound on coverage](growing-exception-bounds.md) already rules out very small $K$ and gives the lower bound in (2). Conversely, the lower bound in (1) guarantees only a positive proportion. To exceed any given $\theta$, Section 8 uses (25) to control the uncovered targets. The [bounds for the critical distribution](critical-distribution.md) further bound the upper limit of the uncovered proportion by $O(K^{-2})$. Whether the ratio of the median to $H(X)$ converges remains open.

**Proof strategy.** On an integer plateau $g(M)=k$ put $h=\binom k2-M$. We may use $b$ copies of $u$ and $c$ copies of $v$, filling the rest with ones. With $T_u=u(u-1)/2$ we must solve
```math
 h=bT_u+cT_v,\qquad 8h+b+c=b(2u-1)^2+c(2v-1)^2 .
```
Call each multiplicity pair $(b,c)$ a row. A row gives a set of candidate deficits, and the coverage count measures the union across rows. In a direct count, a few deficits with many representations would make the sum of squares too large. We therefore weight each representation according to the number of distinct small prime factors of $8h+b+c$, including a factor of $1/2$ for each such prime. We also weight the entire row by the number of prime factors of $bc$.

- When two representations come from the same row, factoring a difference of squares expresses their common value as a product of two independent binary quadratic forms. Two applications of the sieve bound the sum of squares at precisely the required order.
- For different rows with the same shift after completing the squares, an upper-bound sieve first shows that we can delete their shared deficits at little cost.
- For different shifts, the quaternary quadratic equation has a nonzero constant term. Section 9 uses finite exponential sum estimates to count its solutions sufficiently accurately. At large primes the two sieved representation counts are nearly independent on average. At small primes we prescribe residue classes in advance so that the rows have identical local densities for each given deficit.

## 1. Constructions on all lattices and the local results needed

Consider only $`d\in\{1,2,3,5,6,7\}`$, with minimum sum $p/\sqrt d$ and $p=dn_0+j,\ 0\le j<d$. Following Section 1 of the [deficit formula for at most three distinct positive values](three-values-coverage-increments.md), write
```math
 H_d(p)=dT_{n_0}+n_0j,\qquad h=H_d(p)-M .
```
Take main numerator $d$ and exceptional numerators $du+r,dv+s$ with multiplicities $b,c$, respectively. Choose residues as follows so that $br+cs\equiv j\pmod d$ and $r^2,rs,s^2<d$.
```math
\begin{array}{c|c|c}
 \text{Case}&r&s\\\hline
 d=1&0&0\\[0pt]
 d=2,\ j=1&0&1\\[0pt]
 d=6,\ j\text{ odd}&2&1\\[0pt]
 \text{Otherwise}&1&1
\end{array}
```
For given $d,j$ call each pair $(b,c)$ a row and label it by $i$. Put
```math
 \begin{gathered}
 g_r(u)=dT_u+ru,\qquad t_i=(br+cs-j)/d,\qquad K_i=dT_{t_i}+jt_i,\\[0pt]
 A_i(u,v)=b g_r(u)+c g_s(v)+K_i,\qquad n_i=bc,\qquad S_i=b+c .
 \end{gathered}
```
Once we complete the numerator sum with the main numerator, the objective equals $M$ precisely when $h=A_i(u,v)$, since $2dK_i=(br+cs)(br+cs-d)+j(d-j)$. Completing the squares gives
```math
 \begin{aligned}
 m_i(h):=8dh-D_i&=b(2du+2r-d)^2+c(2dv+2s-d)^2,\\[0pt]
 D_i&=4(br+cs)^2-b(4r^2+d^2)-c(4s^2+d^2)+4j(d-j).
 \end{aligned} \tag{3}
```

Below take $Y$ sufficiently large, put $L=\log Y$ and let $K$ be any fixed positive constant. The parameter $B\to\infty$ satisfies
```math
 B\le K L^{1/4}\sqrt{\log L},\qquad
 B\le b\le1.01B,\qquad 1.02B\le c\le1.03B. \tag{4}
```
Once $K$ is fixed, all terms tending to zero may depend on $K$. Let $P_{Y,B}$ be the proportion of integers $Y\le h\le 2Y$ that can be written as $A_i(u,v)$ by this construction with positive integers $u,v$ satisfying $u,v\ll\sqrt{Y/B}$. We will prove
```math
 \begin{aligned}
 P_{Y,B}&\gg\min\left(1,\frac{B^2}{\sqrt L\log B}\right),\\[0pt]
 1-P_{Y,B}&\le\varepsilon+
 O_\varepsilon\left(\frac{\sqrt L\log B}{B^2}\right)+o_{\varepsilon,K}(1)
 \qquad(\varepsilon>0). \tag{5}
 \end{aligned}
```
The constants in the first two terms are independent of $K$. We need the first line only for $d=1$ and must prove the second for every $d,j$.

Separating the two intervals gives two useful properties. If $r=s$, then $D_i$ is strictly monotone in $S_i$ for sufficiently large arguments, so $D_i=D_{i'}$ is equivalent to $S_i=S_{i'}$. In this case distinct rows necessarily have different $n_i$. If $r\ne s$, distinct rows have distinct $D_i$. Indeed, for $d=2$ we have $D_i=4c^2-4b-8c+4j(d-j)$, and different $c$ give quadratic parts differing by at least $8B-O(1)$. For $d=6$ we have $D_i=4(2b+c)^2-52b-40c+4j(d-j)$. Unequal quadratic parts differ by at least $24B$, while the linear parts differ by less than $B$. If both parts agree, solving gives the same $b,c$.

## 2. A short sieve and two applications

### 1. Replacing many prime conditions by conditions of small modulus

For each prime $\ell$ consider an event $E_\ell$ whose occurrence multiplies the sample weight by $v_\ell\in[0,1]$. Write $x_\ell=(1-v_\ell)\mathbf1_{E_\ell}$. First consider a model with independent events of probabilities $\lambda_\ell\le A/\ell$, assuming a uniform positive lower bound on $1-(1-v_\ell)\lambda_\ell$. Fix $A$. For any $\eta>0$ and $\beta>0$ we can choose a sufficiently small fixed $\delta>0$ such that the product
```math
 \prod_{\ell\le z}(1-x_\ell),\qquad z=N^\delta ,
```
has pointwise upper and lower bounds that are linear combinations of $\prod_{\ell\mid a}\mathbf1_{E_\ell}$ using only squarefree $a\le N^\beta$ and coefficients of absolute value at most 1. In the independent model the expectations of both bounds differ from
```math
 \prod_{\ell\le z}\big(1-(1-v_\ell)\lambda_\ell\big) \tag{6}
```
by at most $\eta$ times this product. We may restrict to any subset of the primes.

To prove this, divide the primes into blocks $(z^{2^{-k-1}},z^{2^{-k}}]$ for $k=0,1,\ldots$, omitting empty blocks. By the estimate for the sum of reciprocal primes, each block has $\sum\lambda_\ell$ bounded above by a fixed $A'$, and the expected true product in each block has a fixed positive lower bound. Truncate inclusion–exclusion in each block at even order $2J+2k$ to get an upper bound $U_k$, then go one order further for a lower bound $U_k-E_k'$. Here $E_k'$ is the corresponding elementary symmetric sum. The inclusion–exclusion inequalities follow by temporarily viewing $x_\ell$ as probabilities of independent events. The true block products are nonnegative, so the full product lies between
```math
 \prod_k U_k-\sum_k E_k'\prod_{j\ne k}U_j
 \quad\text{and}\quad \prod_k U_k
```
In the independent model the expectation of $E_k'$ is at most $(A')^{2J+2k+1}/(2J+2k+1)!$. By taking $J$ sufficiently large, the sum of these expectations divided by the respective true block expectations becomes arbitrarily small. Thus both bounds have the required accuracy. After expansion each $a$ is at most $z^{\sum_k (2J+2k+1)2^{-k}}$, so it suffices to take $\delta$ small. Each term occurs at most once since at most one block can use the extra odd order.

### 2. Weights in integer boxes

Consider a one- or two-dimensional integer box with each side of length at least $N^\alpha$ for fixed $\alpha>0$. If $E_\ell$ is specified by residue classes modulo $\ell$ of proportion $\lambda_\ell$, then for each $a\le N^\beta$ the actual frequency differs from the independent frequency by $O(a N^{-\alpha})$. By the Chinese remainder theorem we need only remove the incomplete final period in each coordinate. Take $2\beta<\alpha$. The total error is smaller than any fixed negative power of the logarithm, whereas (6) is bounded below by a fixed negative power of the logarithm. Thus the actual average is comparable to (6). The same holds for boxes of prescribed parity or for arithmetic progressions with step coprime to the sieving primes.

If the event is divisibility of an integer of absolute value between 1 and $N^{O(1)}$ by $\ell$, and $v_\ell$ has a fixed positive lower bound, extending the product to all primes changes it by only a bounded factor. Indeed, there are at most a bounded number of prime factors above $N^\delta$. In particular, writing $\omega(n)$ for the number of distinct prime factors, for fixed $0<t<1$,
```math
 \sum_{a\le x} t^{\omega(a)}\ll_t x(\log(2x))^{t-1}. \tag{7}
```
For the reciprocal prime estimates and the Euler product comparisons for characters used here and below, see Sections 1–3 of the [article on the uniform upper bound](growing-exception-bounds.md).

The prime estimates for sums of reciprocal primes and Euler product truncation follow by taking modulus 1 in the [prime number theorem for a fixed modulus, Section 2, page 2](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2) and applying partial summation. The mean square estimate for short sums cited in Section 3 also uses the Pólya–Vinogradov inequality as stated in [equation (1) at the beginning of Pomerance's article](https://math.dartmouth.edu/~carlp/pvrev.pdf#page=1). It requires a nonprincipal character, possibly imprimitive. We prove the quaternary count directly in Section 9.

## 3. Choosing multiplicities and controlling the average loss

Fix a small constant $\eta>0$. Take a large constant $P$ and then a fixed modulus $Q$ whose prime factors are exactly the primes $\ell\le P$. Initially prescribe any two unit classes for $b,c$ modulo $Q$ satisfying the congruence conditions of Section 1. Section 4 will specify the classes. The arguments below work for all such moduli and classes, with the threshold for $B$ allowed to depend on $Q$.

### 1. The retained rows

Let $\tau$ count positive divisors and let $\psi_n(m)=(-4n/m)$ be the Kronecker character. Within the intervals (4) and the prescribed classes we can choose a collection of rows satisfying
```math
 \begin{gathered}
 n_i=bc\text{ squarefree},\qquad
 \tau(n_i)\ge(\log B)^{11/20},\qquad
 \sum_{\ell>P,\,\ell\mid n_i S_i}\frac1\ell\le\eta,\\[0pt]
 A^{-1}\le L(1,\psi_{n_i})\le A,\qquad
 w_i=\frac1{\tau(n_i)},\qquad W=\sum_i w_i\asymp_Q\frac{B^2}{\log B}.
 \end{gathered} \tag{8}
```
Here $A$ is a sufficiently large fixed constant that may depend on $Q,\eta$. With two arguments $L(\sigma,\psi)$ denotes the Dirichlet $L$-function.

First weight the two multiplicities independently by $2^{-\omega(b)}$ and $2^{-\omega(c)}$. Write $E_Q=\prod_{\ell\mid Q}(1-1/(2\ell))^{-1}$. On each arithmetic progression Section 2 gives a total weight for a single variable of
```math
 \asymp \frac{B E_Q}{Q\sqrt{\log B}},
```
with implied constants independent of $Q$ since $B$ may be taken sufficiently large. Under this distribution, if $(a,Q)=1,\ a\le B^{1/3}$, the probability of any one class modulo $a$ is at most
```math
 \ll\frac1a\prod_{\ell\mid a}(1-1/(2\ell))^{-1}. \tag{9}
```
To obtain this upper bound on the refined progression, ignore primes $\ell\mid a$. The progression has length at least $B^{1/2}$, so the constants remain uniform.

For $\ell>P$ use (9) to control $\ell^2\mid b,\ \ell^2\mid c$ and $\ell\mid(b,c)$. The three bad events have combined probability $O(1/P)+o_Q(1)$. Here we sum directly over $\ell\le B^{1/6}$. For larger primes use unweighted counts and divide by the total weight, losing a factor of only $O_Q(\log B)$. Indeed, square divisibility gives at most $O(B\sum_{\ell>B^{1/6}}\ell^{-2})$ integers and a common prime factor at most $O(B^2\sum_{\ell>B^{1/6}}\ell^{-2})$ pairs. Similarly, the expectation of $\sum_{\ell>P,\ell\mid n_i S_i}1/\ell$ is $O(1/P)+o(1)$. To handle $S_i$ fix $b$ and apply (9) to $c$. Primes larger than $B^{1/3}$ contribute only $O(B^{-1/3})$. Taking $P$ sufficiently large makes the weight removed in these two steps together less than $1/4$ of the original weight.

On the remaining rows the independent weight is precisely $w_i$. For $\tau(n_i)<(\log B)^{11/20}$ the total weight is at most, by (7),
```math
 (\log B)^{11/40}
 \left(\sum_{a\le2B}2^{-3\omega(a)/2}\right)^2
 \ll B^2(\log B)^{11/40+1/\sqrt2-2}
 =o(B^2/\log B).
```

To restrict the $L$-values, use the short sums $P_\pm$ of Sections 3 and 4 of the [article on the uniform upper bound](growing-exception-bounds.md) with $\sigma=1$. Equation (6) there and the subsequent replacement of the short sum give
```math
 \sum_{b,c\le2B} \rho(bc)
 \big(L(1,\psi_{bc})+|P_-(bc)|^2\big)\ll B^2/\log B ,
```
where $\rho(n)=\prod_{\ell\mid n,\ \ell\ge11}\frac{\ell+1}{2(\ell-1)}\ge 2^{-\omega(n)}$. The ordered-pair consequence of (5) in that article also shows that for any fixed $\epsilon>0$ the number of pairs failing the conditions
```math
 |1-P_+(bc)P_-(bc)|\le1/2,\qquad
 |L(1,\psi_{bc})-P_+(bc)^2|\le\epsilon
```
is only $o(B^2/\log B)$. First impose a sufficiently large fixed upper bound on $L$ and $|P_-|$. Then choose $\epsilon$ sufficiently small. The remaining rows have a fixed positive lower bound on $L$. Even for large $Q$ we can choose the upper bound so that all steps together retain at least half the original weight. This proves (8). Henceforth average over retained rows with weights $w_i/W$. The average of any nonnegative function is at most twice its average under the original distribution.

### 2. Bad primes for two different shifts

Given any positive constant $C_1$ in advance, take $P$ sufficiently large. The retained rows satisfy
```math
 \frac1{W^2}\sum_{D_i\ne D_{i'}} w_i w_{i'}
 \prod_{\substack{\ell>P\\\ell\mid D_i-D_{i'}}}(1+C_1/\ell)
 \prod_{\substack{\ell>P\\\ell\mid(n_i,n_{i'})}}(1+C_1)
 \le 1+O(\eta)+o_Q(1). \tag{10}
```
The implied constant in $O(\eta)$ need depend only on $C_1$. To see why the upper bound can be made close to 1, define the first product to be 1 for equal shifts. It suffices to bound the expectation of the square of each product minus 1 and then apply Cauchy–Schwarz. After subtracting 1 the functions are nonnegative, so we can return to the original independent distribution at a cost of at most a factor of four.

Expanding the square of the first product minus one gives terms indexed by squarefree $a>1$ with all prime factors above $P$, weights at most $C_2^{\omega(a)}/a$ and condition $a\mid D_i-D_{i'}\ne0$. The contribution of $a>B^{1/3}$ for each pair is at most $B^{-1/3}(1+C_2)^{\omega(|D_i-D_{i'}|)}=o(1)$. Here we use $|D_i-D_{i'}|\ll B^2$ and the bound $C^{\omega(n)}\ll_\epsilon n^\epsilon$ for fixed $C$, obtained by separating the small prime factors. For smaller $a$ fix $c,b',c'$. Then $D_i-D_{i'}$ is a quadratic or linear polynomial in $b$ with leading coefficient a unit at every $\ell>P$. Thus it has at most $2^{\omega(a)}$ roots modulo $a$. By (9) the corresponding probability is $\ll C_3^{\omega(a)}/a$. Multiplying and summing over $a$ gives at most $O(1/P)$ since each local factor in the Euler product differs from 1 by $O(1/\ell^2)$.

Expanding the square of the second product minus one requires $a\mid bc$ and $a\mid b'c'$, with weight at most $C_4^{\omega(a)}$. For $a\le B^{1/3}$ assign each prime to $b$ or $c$. Equation (9) bounds the probability for one row by $\ll C_5^{\omega(a)}/a$. For larger $a$ the unweighted count for one row is at most $O(2^{\omega(a)}B^2/a)$, so by the total weight in (8) the probability is at most $O_Q(2^{\omega(a)}\log B/a)$. Multiplying the probabilities for two independent rows and summing over $a$ gives $O(1/P)+o_Q(1)$. This proves (10).

### 3. Sieving the values of a binary form

For $a a'=n_i$ write $Q_0(x,y)=a x^2+a' y^2$. The proportion of zeros modulo an odd prime $\ell$ is
```math
 \lambda_{i,\ell}=\frac{1+\psi_{n_i}(\ell)}{\ell}
                 -\frac{\psi_{n_i}(\ell)}{\ell^2}.
```
For $\ell\nmid n_i$ the zero set is two lines or just the origin. For $\ell\mid n_i$ squarefreeness gives exactly one line. Provided $\log z\ge A_1(\log B)^2$ with $A_1$ a sufficiently large fixed constant, we have
```math
 \sum_{3\le\ell\le z}\lambda_{i,\ell}=\log\log z+O_A(1). \tag{11}
```
Indeed, by the Euler product comparison in [Section 2 of the article on the uniform upper bound](growing-exception-bounds.md), the character contribution is $\log L(1+1/\log z,\psi_{n_i})+O(1)$. For $1\le\sigma\le2$ we have $|L'(\sigma,\psi_n)|\ll(\log(2n))^2$ by truncating the series at one period $4n$ and applying partial summation to the tail with partial sums bounded by $4n$. Thus (8) gives (11).

Suppose the box has side lengths at least $N^{1/4}$, all its values satisfy $1\le Q_0\ll N^{O(1)}$, and $\log N\ge A_2(\log B)^2$. Section 2 and (11) then give
```math
 \frac1{\#\text{points in the box}}\sum_{x,y}4^{-\omega(Q_0(x,y))}
 \ll (\log N)^{-3/4}. \tag{12}
```
Here choose $A_2$ sufficiently large for $z=N^\delta$ to satisfy the hypothesis of (11). In the upper bound we may increase the weight $1/4$ at each prime factor to $1/4+O(1/\ell)$, subject to a maximum of 1, since $\sum\lambda_{i,\ell}/\ell$ is bounded. Ignoring primes dividing a nonzero integer $m_0$ costs a factor of at most $C_6\prod_{\ell\mid m_0}(1+C_6/\ell)$ in the upper bound. Simply remove the corresponding factors in (6).

## 4. Giving all rows the same local densities at small primes

For each prime $\ell$ take uniform $\ell$-adic integers $u,v$, meaning that all residue classes modulo each $\ell^a$ are equally likely, compatibly across successive powers. Denote the probability density of $A_i(u,v)$ relative to the uniform measure $dh$ by $\sigma_{i,\ell}(h)$. We establish existence of the density and the required properties directly. Integrals may also be understood by averaging modulo $\ell^a$ and then letting $a\to\infty$.

### 1. Odd primes

If $\ell\nmid 2dn_i$, equation (3) and lifting one digit at a time give, outside the null set $m_i(h)=0$,
```math
 \sigma_{i,\ell}(h)=
 (1-\chi/\ell)\sum_{k=0}^{v_\ell(m_i(h))}\chi^k,\qquad \chi=\psi_{n_i}(\ell). \tag{13}
```
In the split case the form reduces to a product of two uniform variables. Sum over the valuation of the first. In the inert case each unit target modulo $\ell$ has $\ell+1$ representations, as follows from the norm in the quadratic extension of the finite field or from
$\sum_x (\frac{x^2-a}{\ell})=-1$ for $a\ne0$, proved by counting solutions of $(x-y)(x+y)=a$. Each lift has one free variable. A nonunit target forces both variables to be divisible by $\ell$, so divide out $\ell^2$ and recurse. If $\ell\mid n_i$ but $\ell\nmid 2d$, exactly one coefficient has valuation 1. Unit targets have density at most 2. Nonunit targets force the variable with the other coefficient to be divisible by $\ell$, and dividing the target by $\ell$ interchanges the two roles. The density remains at most 2. If an odd prime $\ell\mid d$, then $s=1$ and $c$ is a unit. The polynomial $g_s(v)$ reduces modulo $\ell$ to $v$ and its derivative is a unit, so the density is identically 1.

In particular, when $\ell>P$ and $\ell\nmid n_i$ we have $\sigma_{i,\ell}=1+O(1/\ell)$ wherever $m_i(h)$ is a unit, and on the nonunit set
```math
 \int_{\ell\mid m_i(h)}(1+\sigma_{i,\ell}(h)^2)\,dh\ll1/\ell .
 \tag{14}
```
This follows directly from (13) and the probability bound $\ell^{-a}$ for valuation $a$.

### 2. The prime 2

Take all $b,c$ odd. When $d$ is odd, both $g_s(2z)$ and $g_s(2z+1)$ reduce to linear permutations modulo 2 with odd derivative, so $\sigma_{i,2}=1$. For even $d$ the only possibilities are $d=2,6$. If $j$ is odd then $r$ is even. The polynomial $g_r(u)$ is identically 0 modulo 2 and has odd derivative, so it is uniform on the even integers. The two parities of $g_s(v)$ are equally likely, giving $\sigma_{i,2}=1$.

It remains to consider even $d$ and even $j$. Write $D=d/2$, an odd integer, and take $r=s=1$. Put $`C_*=(1-D)^2/(4D)\in\mathbb Z_2`$. After translating the variables the equation is
```math
 h-K_i+(b+c)C_*=bD x^2+cD y^2. \tag{15}
```
On the part where at least one variable is odd, the density is uniformly bounded and depends only on the target and coefficient classes modulo 8. Indeed, squares of odd integers are uniform on $1+8\mathbb Z_2$. Modulo $2^a$ each such class has exactly four odd roots for $a\ge3$, as seen by lifting from modulus 8, pairing roots differing by $2^{a-1}$ at each step. Integrate separately over odd $x$ and over even $x$ with odd $y$. When both variables are even, divide the right-hand side and the target by 4. The density factor is unchanged. Thus if the left-hand side has valuation $a$, the density is $O(a+1)$ and depends only on the left-hand side and the two coefficients modulo $2^{a+3}$.

All these densities are square-integrable. The finite densities modulo $\ell^a$ are precisely the averages over the corresponding cylinder sets, so they converge in mean square to the stated densities. Indeed, truncate at high valuations. The remaining functions depend on only finitely many congruences, and square integrability controls the tails.

### 3. Prescribing residue classes in advance

Given $\eta>0$ and a sufficiently large fixed $P$, we may choose a fixed modulus $Q$ supported only on primes $\ell\le P$ and partition all but a proportion at most $\eta$ of the $h$ into finitely many classes modulo $Q$. For each class prescribe unit classes for $b,c$ so that throughout that class all rows satisfy
```math
 \sigma_{i,\ell}(h)=\gamma_\ell>0\qquad(\ell\le P), \tag{16}
```
Here $\gamma_\ell$ may depend on the class of $h$ but is independent of $i$. With the following choices we can use the same $Q$ for all classes and make every $\ell\le P$ divide $Q$.

At each $\ell\mid d$ first choose units $b,c$ satisfying $br+cs\equiv j\bmod\ell$. At odd primes, if $r=s=1$ we need only two nonzero classes summing to $j$. If $d=6,r=2$ we also need a sum of two nonzero classes modulo 3. The table ensures the condition modulo 2. Since $d$ is squarefree, this gives the required congruence for the numerator sum. For each odd prime $\ell\le P$ with $\ell\nmid d$ fix $b\equiv1,\ c\equiv-1$ modulo a sufficiently high power of $\ell$, making (13) split. Omit the single class modulo $\ell^a$ with $\ell^a\mid m_i(h)$, losing a proportion $\ell^{-a}$. On each remaining class the density in (13) is fixed and positive.

Only (15) remains. First split $h$ into the eight classes modulo 8. For a given class determine the 2-adic conditions separately, combining them with the odd-prime conditions at the end by the Chinese remainder theorem. Start with any two odd integers satisfying $b+c\equiv j\bmod d$, put $x=1$ and choose $y=0$ or 1 to give the correct parity. Replacing $b$ by $b+2dk$ changes $t_i$ to $t_i+2k$. Solving the right-hand side of (15) back for $h$, the resulting value changes by
```math
 2k(j+d t_i-d/2)+2d k^2+2dk(D-C_*).
```
After division by 2 this is a polynomial over the integers or the 2-adic integers with odd linear coefficient and even quadratic coefficient, hence a permutation modulo 4. We can therefore make the two sides agree modulo 8. This gives positive density on the part with odd $x$. Fix these $b,c$ modulo a sufficiently high power of 2. Omit classes where the left-hand side of (15) is divisible by $2^a$ and refine the rest modulo $2^{a+3}$ to make the full density constant. To determine $K_i$ to this precision we can fix a few more digits of $b,c$ since $K_i$ has only the fixed denominator $2d$. The total loss over the eight classes is at most $8\cdot2^{-a}$. First reduce the sum of all omitted proportions below $\eta$. Then use the Chinese remainder theorem to take a common modulus $Q$ and refine the classes.

## 5. Weighting each representation and estimating different shifts first

Fix one of the classes $\mathcal A$ retained in Section 4 and select rows by (8) in the prescribed classes of $b,c$. Take a nonnegative smooth function $w$ supported in a fixed compact subinterval of $(0,\infty)$ and positive on $[1/10,3]$. Define the representation count
```math
 \mathcal R_i(h)=\sqrt{bc}\sum_{A_i(u,v)=h} w(u\sqrt{b/Y})w(v\sqrt{c/Y}).
```
The factor $\sqrt{bc}$ gives each row the same real density. Write $J(y)$ for the density of $d(x^2+z^2)/2$ under the weight $`w(x)w(z)\,dx\,dz`$, so for every continuous test function $\phi$,
```math
 \int J(y)\phi(y)\,dy=\iint w(x)w(z)\phi(d(x^2+z^2)/2)\,dx\,dz .
```
The function $J$ is smooth, compactly supported and bounded below by a fixed positive constant on $[1,2]$, as follows by taking $x=z=\sqrt{y/d}$ and changing variables. Write $`\mathcal I=\int J(y)^2\,dy`$.

### 1. Two counting formulas with congruences

When $h$ is restricted to a class $\mathcal B$ modulo $m$, let $\mathcal B_\ell$ denote the $\ell$-adic part of the condition, equal to all $\ell$-adic integers if $\ell\nmid m$. There exist fixed $C_0,c_0>0$ such that
```math
 \begin{aligned}
 \frac1Y\sum_{h\in\mathcal B} J(h/Y) \mathcal R_i(h)
 &=\mathcal I\prod_\ell\int_{\mathcal B_\ell}\sigma_{i,\ell}(h)\,dh
 +O((Bm)^{C_0}Y^{-c_0}),\\[0pt]
 \frac1Y\sum_{h\in\mathcal B} \mathcal R_i(h)\mathcal R_{i'}(h)
 &=\mathcal I\prod_\ell\int_{\mathcal B_\ell}
       \sigma_{i,\ell}(h)\sigma_{i',\ell}(h)\,dh
 +O((Bm)^{C_0}Y^{-c_0})\qquad (D_i\ne D_{i'}).
 \end{aligned} \tag{17}
```
Both sums may run over all integers because the weights restrict the support. The first formula follows directly from Riemann sums grouped by $u,v\bmod 2m$. After scaling to $x=u\sqrt{b/Y},z=v\sqrt{c/Y}$ the difference between $A_i/Y$ and $d(x^2+z^2)/2$ is $O(B^2/\sqrt Y)$, and the Riemann sum has mesh $O(m\sqrt{B/Y})$. If the mesh exceeds 1, increase the exponent in the error on the right. Section 9 proves the second formula. For primes not dividing $2dmn_in_{i'}(D_i-D_{i'})$ the local factor in its product is $1+O(1/\ell^2)$, an estimate we also use directly below.

### 2. Normalizing each row

Choose a very small fixed $\beta>0$ with $(C_0+2)\beta<c_0/2$. Then choose an even smaller $\delta>0$ for precision $\eta$ in Section 2 and put $z=Y^\delta$. Define
```math
 \begin{aligned}
 G_i(h)&=\prod_{\substack{P<\ell\le z\\\ell\mid m_i(h)}}\tfrac12,\qquad
 p_i^*=\prod_{P<\ell\le z}(1-\lambda_{i,\ell}/2),\\[0pt]
 Z_i(h)&=\mathcal R_i(h)G_i(h)/p_i^*,\qquad
 Z(h)=\frac1W\sum_i w_i Z_i(h),\qquad
 \Gamma=\prod_{\ell\le P}\gamma_\ell .
 \end{aligned}
```
Equation (11) gives $`p_i^*\asymp_{Q,A,\delta} L^{-1/2}`$. On the class $\mathcal A$ write
```math
 \langle f\rangle=\frac QY\sum_{h\in\mathcal A} f(h).
```
We use this notation only for compactly supported functions. Thus $\langle J(h/Y)^2\rangle=\mathcal I+o(1)$.

The first formula in (17) and Section 2 give
```math
 \langle J(h/Y)Z_i(h)\rangle
 =\big(1+O(\eta)\big)\Gamma\mathcal I+o(1). \tag{18}
```
Indeed, for $\ell>P$ the probability of $\ell\mid m_i(h)$ under $`\sigma_{i,\ell}\,dh`$ is exactly $\lambda_{i,\ell}$. Expand the short sieve bounds. Requiring every prime factor of a squarefree $a\le Y^\beta$ to divide $m_i(h)$ restricts $h$ to a single class modulo $a$, which combines with $\mathcal A$ into a single class modulo $Qa$. Thus each main term is computed in the independent model given by (17). The sum of errors over the expansion tends to zero even after multiplication by $Q$ and $`(p_i^*)^{-1}`$, by the choice of $\beta$. Here and below all $o(1)$ terms are uniform over the rows. First fix $\eta,P,Q,A,\delta,K$ and then let $Y\to\infty$.

### 3. Products for two distinct shifts

We prove
```math
 \frac1{W^2}\sum_{D_i\ne D_{i'}} w_i w_{i'}\langle Z_i Z_{i'}\rangle
 \le\big(1+O(\eta)\big)\Gamma^2\mathcal I+o(1). \tag{19}
```
The implied constant in $O(\eta)$ is independent of the choice of small primes and of $\Gamma$. This is important for the quantile upper bound below.

Fix two rows and write $\Delta=D_i-D_{i'}\ne0$. Call a prime ordinary if $\ell>P$ and $\ell\nmid n_in_{i'}\Delta$. Consider these primes first. The two nonunit sets $\ell\mid m_i(h)$ and $\ell\mid m_{i'}(h)$ are disjoint. For $\ell\le z$ write
```math
 f_i(h)=\sigma_{i,\ell}(h)
 \frac{1-\tfrac12\mathbf1_{\ell\mid m_i(h)}}{1-\lambda_{i,\ell}/2};
```
For $\ell>z$ simply take $f_i=\sigma_{i,\ell}$, and do the same for the other row. Both functions have mean 1, are $1+O(1/\ell)$ on their respective unit sets and have absolute deviations from 1 of integral $O(1/\ell)$ by (13) and (14). Thus
```math
 \int f_i f_{i'}\,dh
 =1+\int(f_i-1)(f_{i'}-1)\,dh=1+O(1/\ell^2).
```
With neither row sieved this also shows that the unsieved total local mass is $1+O(1/\ell^2)$.

When applying the second formula of (17), retain the sieve weights only at ordinary primes. The other sieve weights are at most 1 and may be discarded. At an ordinary prime $\ell\le z$ the events are disjoint, so the product weight multiplies by $1/2$ on their union. After normalizing the local measure $`\sigma_{i,\ell}\sigma_{i',\ell}\,dh`$, the probability of this union is $O(1/\ell)$. Thus the upper bound of Section 2 applies. In the expansion each $a$ gives at most $2^{\omega(a)}$ classes modulo $Qa$. By the choice of $\beta$ the sum of the errors in (17), even after division by $`p_i^*p_{i'}^*`$, is $o(1)$. At ordinary primes the sieved and normalized local factors of the main term are precisely the integrals $`\int f_i f_{i'}\,dh`$ above. Their product is at most $1+O(1/P)$, with a further factor $1+O(\eta)$ from the short sieve. If the total local mass at any nonordinary prime vanishes, every main term in the expansion is zero and the conclusion still holds.

The remaining primes $\ell>P$ fall into three classes. If $\ell$ does not divide $n_in_{i'}$ but divides $\Delta$, (14) and Cauchy–Schwarz bound the integral of the local product by $1+O(1/\ell)$. If the prime divides only one of $n_i,n_{i'}$, bound the density on that side by 2. The absolute deviation from 1 on the other side has integral $O(1/\ell)$, giving the same upper bound. If the prime divides both, a fixed constant upper bound suffices. Each such prime contributes at most another $1+O(1/\ell)$ from the denominator $`p_i^*p_{i'}^*`$. By (8), multiplying these factors $1+O(1/\ell)$ over $\ell>P$ dividing $n_in_{i'}$ gives only $1+O(\eta)$. Equation (10) controls the remaining loss. By (16) the small primes contribute $\Gamma^2/Q$, followed by the factor $Q$ in $\langle\cdot\rangle$. This proves (19).

## 6. Two representations in the same row

We prove
```math
 \frac1{W^2}\sum_i w_i^2\langle Z_i^2\rangle
 \ll_{\eta,P,Q,A,\delta}\frac{\sqrt L}{W}. \tag{20}
```
Fix a row and temporarily write $n=bc$. Let $r(m)$ count the representations in (3) with the two coordinates $X_1=2du+2r-d,\ X_2=2dv+2s-d$ positive integers of size $\ll U_0=\sqrt{Y/B}$. Dropping their congruence conditions only increases the upper bound. Since $m\ll Y$, the number of primes larger than $z$ dividing $m$ is bounded by a fixed constant, so $G_i(h)\ll_{P,\delta}2^{-\omega(m)}$. Also $\mathcal R_i(h)\ll B r(m)$. We prove
```math
 \sum_m r(m)^2 4^{-\omega(m)}
 \ll\frac{Y}{B L^{3/4}}+\frac{Y\tau(n)}{B^2\sqrt L}
 \ll\frac{Y\tau(n)}{B^2\sqrt L}. \tag{21}
```
The second inequality uses $\tau(n)\ge(\log B)^{11/20}$ in (8). It is immediate if $B<L^{1/4}$. Otherwise $\log B\ge(\log L)/4$ and (4) gives $B/(L^{1/4}\tau(n))=o_K(1)$. Thus the threshold may depend on $K$ while the implied constant need not. Multiplying by $O(B^2 L Q/Y)$ gives $\langle Z_i^2\rangle\ll \tau(n)\sqrt L$, and $w_i\tau(n)=1$ then gives (20).

### 1. Factoring the common value of two representations into two binary forms

For identical representations (12) gives the first term of (21). If the other representation has coordinates $X_1',X_2'$, interchange the representations if needed so that $X_1>X_1'$ and hence $X_2<X_2'$. Put
```math
 x=X_1-X_1',\quad y=X_1+X_1',\quad
 z_0=X_2'-X_2,\quad t=X_2'+X_2 .
```
These four positive integers satisfy $bxy=cz_0t$. Write $x=g a,\ z_0=g p,\ (a,p)=1$ and put
```math
 \lambda=(b,p),\quad\mu=(c,a),\quad
 b=\lambda b_0,\quad c=\mu c_0,\quad a=\mu a_0,\quad p=\lambda p_0 .
```
Since $bc$ is squarefree and $(a,p)=1$, the numbers $b_0a_0$ and $c_0p_0$ are coprime. Hence $y=c_0p_0 k,\ t=b_0a_0 k$ for some positive integer $k$. Averaging the two representations gives
```math
 \begin{aligned}
 4m&=b(x^2+y^2)+c(z_0^2+t^2)=Q_1 Q_2,\\[0pt]
 Q_1&=b_0\mu a_0^2+c_0\lambda p_0^2,\qquad
 Q_2=\lambda\mu g^2+b_0c_0 k^2 .
 \end{aligned} \tag{22}
```
In both binary forms the coefficients have product $n$, and the variables of the forms are disjoint. Multiplication by 4 changes the weight by at most a constant factor. These parameters uniquely determine the original collision, so for an upper bound we may drop the coprimality and original box restrictions, retaining only $Q_1Q_2\ll Y$ and positivity of all variables. There are $\tau(n)$ choices of $(\lambda,\mu)$.

### 2. Avoiding a double weight reduction in the two sieve steps

Fix $(\lambda,\mu)$ and split into intervals $2^a\le Q_1<2^{a+1}$. Put the two variables of $Q_1$ in the bounding rectangle given by $Q_1\le Z_1=2^{a+1}$, and those of $Q_2$ in the bounding rectangle given by $Q_2\le Z_2=C Y/2^a$, with $C$ fixed and sufficiently large. The rectangles contain $O(Z_j/\sqrt n)$ points each, with product $O(Y/B^2)$. Omit empty boxes. Each coefficient is at most $4B^2$, so when $\log Z_j\ge A_2(\log B)^2$ both corresponding side lengths are at least $Z_j^{1/4}$ and (12) applies.

First fix the form value $m_0$ corresponding to the smaller $Z_j$ and sum over the form values $m_1$ in the other rectangle. Since
```math
 4^{-\omega(m_0m_1)}
 =4^{-\omega(m_0)}
 \prod_{\ell\mid m_1,\ \ell\nmid m_0}\frac14 ,
```
the average over the larger rectangle is bounded by (12) and the remarks following it, giving at most
```math
 \ll L^{-3/4}\,4^{-\omega(m_0)}
 \prod_{\ell\mid m_0}(1+C_6/\ell).
```
Now average over the smaller rectangle. The last two factors together give weight $1/4+O(1/\ell)$ at each prime. Absorb the finitely many weights possibly exceeding 1 into the constant. Thus if $`Z_*=\min(Z_1,Z_2)`$ satisfies $`\log Z_*\ge A_2(\log B)^2`$, a second application of (12) gains a factor $`O((\log Z_*)^{-3/4})`$. Otherwise use a constant upper bound.

Summing over $a$, the contribution of fixed $(\lambda,\mu)$ is at most
```math
 \ll\frac{Y}{B^2} L^{-3/4}
 \left((\log B)^2+\sum_{1\le a\ll L}a^{-3/4}\right)
 \ll\frac{Y}{B^2\sqrt L}.
```
Indeed, measured from either end, $`\log Z_*`$ is comparable to the number of blocks from the nearer endpoint, and $(\log B)^2\ll L^{1/4}$. Multiplying by $\tau(n)$ gives (21).

## 7. Different rows with the same shift

Write $`\mathcal H_i=\{h:\mathcal R_i(h)>0\}`$. If $D_i=D_{i'}$ and $i\ne i'$, then by Section 1 we have $S_i=S_{i'}$ but $n_i\ne n_{i'}$. We prove
```math
 |\mathcal H_i\cap\mathcal H_{i'}|
 \ll \frac{Y(\log B)^{1/4}}{L^{3/4}}\,
 w_iw_{i'}2^{\omega((n_i,n_{i'}))}. \tag{23}
```
The implied constant may depend on all fixed parameters chosen earlier.

Use the elementary large sieve in [Section 2 of the article on the uniform upper bound](growing-exception-bounds.md), imposing necessary conditions at $P<\ell\le Y^{1/64}$. If $\ell\mid n_in_{i'}$, at least one row takes only zero and a single nonzero square class modulo $\ell$, retaining a proportion at most $(1+1/\ell)/2$. Multiplying these factors gives $O(w_iw_{i'}2^{\omega((n_i,n_{i'}))})$ by (8) and the fact that neither of $n_i,n_{i'}$ has any prime factor $\ell\le P$. For any remaining prime inert in at least one row, $8dh-D_i$ cannot be divisible by $\ell$ to exponent exactly one, giving forbidden proportion $(1-1/\ell)/\ell$. Truncate the large sieve denominator at squarefree $a\le Y^{1/4}$. Under the untruncated weights the expectation of $\log a$ is at most
```math
 \sum_{\ell\le Y^{1/64}}(\log\ell)/\ell+\log(n_in_{i'})+O(1)
 \le (\log Y)/64+O(\log B),
```
so the truncation retains a fixed proportion. As in the original proof the frequency denominators are at most $a^2\le\sqrt Y$.

At $\ell\nmid 2n_in_{i'}$ the indicator of being inert in at least one row is
```math
 \frac{3-\psi_{n_i}(\ell)-\psi_{n_{i'}}(\ell)-\psi_{n_i}(\ell)\psi_{n_{i'}}(\ell)}4 .
```
The sums of the individual characters weighted by reciprocal primes are bounded by (11) and (8). The product character is nonprincipal since $n_i,n_{i'}$ are distinct and squarefree. It has period $O(n_in_{i'})$ and sums to zero over a period, so its $L$-value at $\sigma=1+64/\log Y$ is at most $O(\log B)$ by partial summation beyond the first period. Comparing Euler products as in (11) gives the factor $(\log B)^{1/4} L^{-3/4}$ in (23).

Fix $i$. Over all rows satisfying $b'+c'=S_i$ we have
```math
 \sum_{i':\,S_{i'}=S_i} w_{i'}2^{\omega((n_i,n_{i'}))}\ll B/\log B .
```
Indeed, the weight is $`2^{-\#\{\ell:\ell\mid b'c',\ell\nmid n_i\}}`$. Drop the other restrictions on $b',c'$ and sum over $1\le b'<S_i$. At $\ell\nmid 2n_i S_i$ the polynomial $b'(S_i-b')$ has two distinct roots. Apply a factor $1/2$ at the roots. Using the sieve of Section 2, the corresponding factor in (6) is $1-1/\ell$. By (8) the omitted primes affect only the constant.

From each row delete every $h$ also occurring in another row with the same shift. Denote the indicator of the deleted positions by $E_i(h)$ and put
```math
 Z^*(h)=\frac1W\sum_i w_i Z_i(h)(1-E_i(h)).
```
By (23) and the preceding sum,
```math
 \sum_i\langle E_i\rangle\ll \frac{W B}{L^{3/4}(\log B)^{3/4}} .
```
Thus (20) and Cauchy–Schwarz give
```math
 \langle Z-Z^*\rangle
 \ll \left(\frac{\sqrt L}W\cdot
           \frac{W B}{L^{3/4}(\log B)^{3/4}}\right)^{1/2}
 =o_K(1). \tag{24}
```
The last step uses $B/(L^{1/4}(\log B)^{3/4})\to0$, verified separately for $B<L^{1/4}$ and $B\ge L^{1/4}$. After deletion no off-diagonal cross terms with equal shifts remain.

## 8. From weighted representations to the number of targets

By (18), (24) and boundedness of $J$,
```math
 \langle J(h/Y) Z^*\rangle=(1+O(\eta))\Gamma\mathcal I+o(1).
```
Also, by (19) and (20),
```math
 \langle (Z^*)^2\rangle
 \le(1+O(\eta))\Gamma^2\mathcal I
    +O_{\eta,P,Q,A,\delta}(\sqrt L/W)+o(1).
```
For the same class $\mathcal A$ take $`\langle (Z^*-\Gamma J(h/Y))^2\rangle`$, divide by $`\Gamma^2`$ and use $`\langle J(h/Y)^2\rangle=\mathcal I+o(1)`$ to obtain
```math
 \frac{\langle (Z^*-\Gamma J(h/Y))^2\rangle}{\Gamma^2}
 \le O(\eta)+O_{\eta,P,Q,A,\delta,\Gamma}(\sqrt L/W)+o(1). \tag{25}
```
The constant in the first term depends only on the fixed $d,w$. For $Y\le h\le2Y$ the function $J(h/Y)$ has a positive lower bound, so the proportion with $`Z^*=0`$ in this class has an upper bound of the same form. First take $\eta$ sufficiently small and then choose $P,Q,A,\delta$ in that order. The values of $\Gamma$ for the classes in (16) are fixed positive numbers, and there are only finitely many classes. Allowing also for the omitted classes of total proportion at most $\eta$ and using (8) gives the second line of (5).

For large $\sqrt L/W$ we also need a direct application of Cauchy–Schwarz. The support of $`Z^*`$ need not lie entirely in $`[Y,2Y]`$, so on the domain of $`J`$ take a nonzero nonnegative smooth function $`\phi`$ supported in $`(1,2)`$. In the first line of (17) replace $`J(h/Y)`$ by $`\phi(h/Y)`$ and replace $`\mathcal I`$ on the right by $`\int\phi J>0`$. The Riemann sum proof and the arguments in (18) and (24) are unchanged. Thus $`\langle\phi(h/Y)Z^*\rangle`$ has a fixed positive lower bound. The upper bound on $`\langle (Z^*)^2\rangle`$ shows that at least a constant times the proportion $`1/(1+\sqrt L/W)`$ satisfies $`Z^*>0`$. Fixing a sufficiently small $\eta$ once gives the first line of (5). Whenever $`Z^*>0`$, we obtain the positive integers $u,v\ll\sqrt{Y/B}$ required in (3).

**Lower bound on coverage.** Take $Y=\lfloor\sqrt X/30\rfloor$ and $d=1$ and set
```math
 B=\min\left(\lfloor C/3\rfloor,\,
      \left\lfloor L^{1/4}\sqrt{\log L}\right\rfloor\right).
```
For each integer $k$ in $\sqrt X/2\le k\le\sqrt X$ represent the $h$ supplied by (5) using $b$ copies of $u$ and $c$ copies of $v$. The exceptional entries sum to $O(\sqrt{BY})=o(k)$, so we may fill the sum with ones.

Put $q=\lfloor\sqrt2 k\rfloor$. From $h\le2\lfloor\sqrt X/30\rfloor$ and $k\ge\sqrt X/2$ we obtain $2h\le 4k/15$. Thus $4h\le k$ and, for sufficiently large parameters, $2h+1/2<(\sqrt2-1)k$. Hence
```math
T_k-h>\frac{(\sqrt2 k-1)^2}{4}\ge \left\lfloor\frac{(q-1)^2}{4}\right\rfloor.
```
By [Two possible minimum sums near triangular numbers](../../01-minimum-sum/near-triangular-numbers.md) the minimum sum is $k$, and all optimizers have only positive integer entries after removing zeros. Here $1\le M\le X$. Distinct pairs $k,h$ give distinct targets, and the number of exceptions is $\le b+c\le C$. Multiplying the first line of (5) by the interval length and the number of admissible integers $k$ gives the lower bound in (1). For bounded $B$ use $C=2$ in the [fixed-cap count](three-values-coverage-increments.md). Adjust the constant for the finitely many small $X$, since $M=1$ always qualifies.

**Upper bound on the quantiles.** By [Section 1 of the fixed-cap count](three-values-coverage-increments.md) and Section 3 of [The error distribution for the minimum sum](../../../01-bounds/error-distribution.md), only $O(\sqrt X)$ targets lie outside the six lattices for the minimum sum. On the lattices $p\ll\sqrt X$, and on each plateau $-O(1)\le h\ll p$. Thus there are $O(\sqrt X)$ plateaus, and each fixed $h$ gives at most one target per plateau.

First omit targets with $h<2X^{1/4}$, at most $O(X^{3/4})$ in total. Divide the remaining deficits into dyadic intervals. Use the same $B=\lfloor K H(X)\rfloor$ throughout. On each interval $Y\le h\le 2Y$ we have $X^{1/4}\le Y\ll\sqrt X$, hence $B\ll K L^{1/4}\sqrt{\log L}$, still within the range of (4), and $\sqrt L\log B/B^2\ll 1/K^2$. Given any small permissible proportion of failures, first take $\varepsilon$ in (5) sufficiently small, then $K$ sufficiently large. Beyond a fixed threshold, for every interval and every $d,j$ the number of unrepresented deficits is less than an arbitrarily small fixed multiple of the interval length. The lengths sum to only $O(\sqrt X)$. Multiplying by the number of plateaus, the loss is at most an arbitrarily small fixed multiple of $X$.

When a representation exists the exceptional numerators sum to $O(\sqrt{BY})=o(p)$. Thus we can complete the sum with main numerators, obtaining an optimizer with at most three distinct positive values and number of exceptions $\le b+c\ll K H(X)$. This gives the upper bound in (2). It remains to check whether the exceptional numerators can coincide. The constructed coordinates lie in the support of the weights, so $u,v\asymp\sqrt{Y/B}$. Both numerators differ from the main numerator, whose multiplicity is much larger than $B$. If the exceptional numerators coincide then $u=v$. On each interval there are at most $O(B^2\sqrt{Y/B})=o(Y)$ such $h$ since fixing $b,c,u$ determines $h$. Omitting these deficits still costs a vanishing proportion. This also proves the statement at the outset on the two exceptional multiplicities. Together with the converse implication from the original uniform upper bound, this proves the theorem. We now supply the technical proof of (17).

## 9. The quaternary equation for different shifts and the second line of (17)

This section requires only $\Delta=D_i-D_{i'}\ne0$. Let $\mathcal B$ be a class modulo $m$. Restrict representations in the first row to $A_i(u,v)\in\mathcal B$ and temporarily leave the second row unrestricted. This suffices when the two rows give equal values. Write $e(t)=\exp(2\pi i t)$ and put
```math
 F_i(\alpha)=\sqrt{bc}\sum_{u,v\in\mathbb Z}
 w(u\sqrt{b/Y})w(v\sqrt{c/Y})\,
 \mathbf1_{\mathcal B}(A_i(u,v)) e(\alpha A_i(u,v)).
```
Define $F_{i'}$ using the second row's parameters and omitting the indicator. The desired left-hand side is $`Y^{-1}\int_0^1 F_i(\alpha)\overline{F_{i'}(\alpha)}\,d\alpha`$.

### 1. Cancellation in finite sums

For $(a,q)=1$ put
```math
 C_i(a,q;k_1,k_2)=\frac1{(2qm)^2}\sum_{u,v\bmod 2qm}
 \mathbf1_{\mathcal B}(A_i(u,v))\,
 e\left(\frac{aA_i(u,v)}q+\frac{k_1u+k_2v}{2qm}\right).
```
Use the same modulus $2qm$ for $C_{i'}$, again omitting the indicator. Write
```math
 G(a,q;\mathbf k)=C_i(a,q;k_1,k_2)\overline{C_{i'}(a,q;k_3,k_4)} .
```
Factor $q$ into coprime parts $q_0q_1$ such that $q_0$ consists precisely of the prime factors dividing $2dn_in_{i'}m$ with their full exponents in $q$. The Chinese remainder theorem splits modulus $2qm$ into $2q_0m$ and $q_1$. The two parts depend only on the classes of $a$ modulo $q_0$ and $q_1$, respectively.

In the part modulo $2q_0m$ expand the indicator in additive characters modulo $m$. The absolute values of the coefficients sum to 1. The resulting frequency of $A_i$ has numerator $a\bar q_1 m+t q_0$ and denominator $q_0m$, where $\bar q_1$ is the inverse modulo $q_0$ and $t\bmod m$. The numerator has greatest common divisor at most $m^2$ with $q_0m$ since its greatest common divisor with $q_0$ is at most $m$. The squared absolute value of a single normalized quadratic sum is at most
```math
 \frac{(db(a\bar q_1m+tq_0),q_0m)}{q_0m}\le \frac{dbm}{q_0}.
```
Indeed, square the absolute value of the quadratic sum modulo $2q_0m$ and group by the difference of the two variables. The inner linear sum vanishes unless $q_0m$ divides the difference times $db(a\bar q_1m+tq_0)$. The same applies to the other three variables. Multiply the four bounds and sum trivially over $a\bmod q_0$ to obtain $O((Bm)^2/q_0)$.

In the part modulo $q_1$ all quadratic coefficients are units. Completing the squares gives this part of $G$ in the form
```math
 q_1^{-2}\xi\,e\left((M a+N\bar a)/q_1\right),\qquad
 M\equiv\Delta(8d q_0)^{-1}\pmod{q_1},\qquad |\xi|=1 . \tag{26}
```
Here $\bar a$ is the modular inverse, and $\xi,N$ are independent of $a$. Indeed, first complete the squares in (3) to remove the original linear terms, then remove those introduced by the frequencies. The latter step adds only constants and multiples of $\bar a$. Each quadratic Gauss sum with unit coefficient and odd modulus, divided by the square root of the modulus, varies with $a$ only by the Jacobi symbol $(a/q_1)$. These symbols cancel in the product of four sums. For odd primes this follows by grouping by quadratic residues. For prime powers group by the highest digit to reduce the exponent by 2, and for composite moduli use the Chinese remainder theorem. The absolute value follows by the preceding differencing argument. Treat the part modulo 1 as 1.

In (27) alone write $m,n$ for any two integers. For odd $Q'$ we have the elementary bound
```math
 \left|\sum_{a\bmod Q'}^{*}e((ma+n\bar a)/Q')\right|
 \ll_\epsilon (Q')^{3/4+\epsilon}(m,Q')^{1/4}. \tag{27}
```
It suffices to prove this for prime powers. For an odd prime $p$ denote the sum by $S(m,n)$. Its fourth moment over $m,n\bmod p$ equals $p^2$ times the number of quadruples satisfying
```math
 x+y=u+v,\qquad x^{-1}+y^{-1}=u^{-1}+v^{-1}
 \quad\text{with all four variables in }\mathbb F_p^*\text{.}
```
If the common sum is nonzero, the products agree, so only permutations are possible. If it is zero there are still only $O(p^2)$ quadruples. Thus the fourth moment is $O(p^4)$. When $m$ is a unit, $(m,n)\mapsto(\lambda m,n/\lambda)$ gives $p-1$ terms of the same absolute value, yielding $O(p^{3/4})$. Modulo $p^a$ with $a\ge2$, if $m$ is a unit, group by classes modulo $p^{\lceil a/2\rceil}$. The inner linear sum requires $m x^2\equiv n\bmod p^{\lfloor a/2\rfloor}$, with at most two roots. Thus the original sum is $\ll p^{\lceil a/2\rceil}$. If $n$ is a unit interchange the two. If neither is a unit first factor out the common divisor and reduce the modulus accordingly. Multiplication over prime powers gives (27), absorbing the product of constants by $C^{\omega(Q')}\ll_\epsilon (Q')^\epsilon$, where $\omega$ counts distinct prime factors.

If we further restrict $\bar a\bmod q$ to an interval, expand its indicator in a finite Fourier series modulo $q$. The sum of the absolute values of its coefficients is $O(\log(2q))$ by the geometric series formula. In the part modulo $q_1$ each frequency changes only $N$ in (26). For the part modulo $2q_0m$ still use the trivial summation bound above. Since $(M,q_1)\le|\Delta|\ll B^2$, for every frequency $\mathbf k$ and every interval we have
```math
 \left|\sum_{\substack{a\bmod q\\\bar a\in I}}^{*}G(a,q;\mathbf k)\right|
 \ll_\epsilon (Bm)^{C_1}q^\epsilon q_0^{-1}q_1^{-5/4}=:T(q). \tag{28}
```
The star denotes invertible classes. For any fixed $\lambda>0$,
$\sum_{q_0} q_0^{-\lambda}=\prod_{\ell\mid2dn_in_{i'}m}(1-\ell^{-\lambda})^{-1}\ll_{\lambda,\epsilon}(Bm)^\epsilon$.
Taking $\epsilon$ sufficiently small gives
```math
 \sum_{q\ge1} q^{1/8} T(q)\ll (Bm)^{C_2}. \tag{29}
```
Here $T(q)$ denotes the upper bound on the right including the implied constant. The condition $\Delta\ne0$ is crucial.

### 2. Farey arcs and Poisson summation

Set $V=\sqrt Y,\ U=\sqrt{Y/B}$. Dissect into arcs using the Farey fractions of order $Q'=\lfloor V\rfloor$, splitting the interval between consecutive fractions at their mediant. For a reduced fraction $a/q$ write the arc as $\alpha=a/q+\beta'$, with left and right lengths $1/(q(q+q_-))$ and $1/(q(q+q_+))$, respectively, where $Q'-q<q_\pm\le Q'$ and $q_\pm\equiv\mp\bar a\bmod q$. Indeed, consecutive fractions have cross products differing by 1 and denominators summing to more than $Q'$. Conversely, these conditions ensure that no fraction of denominator at most $Q'$ lies between them. Join the endpoints modulo 1 on the circle. Thus
```math
 |\beta'|\le1/(qQ'),\qquad
 |\beta'|\le1/(2qQ')\ \text{puts every }a\text{ inside its arc}.
```
For fixed $\beta'$ the condition that $a$ remain in their corresponding arcs restricts $\bar a$ to at most two intervals.

Put $t=Y\beta'$. Group by residue classes modulo $2qm$ and apply Poisson summation on each arithmetic progression to obtain
```math
 F_i(\alpha)\overline{F_{i'}(\alpha)}
 =Y^2\sum_{\mathbf k\in\mathbb Z^4}
 G(a,q;\mathbf k)\,I_{\mathbf k}(t,q).
```
The factor $I_{\mathbf k}$ is a product of four one-dimensional integrals times the constant phase $e(t(K_i-K_{i'})/Y)$. The first two integrals are
```math
 \int w(x)e\left(t\,\frac{b g_r(U_b x)}Y
                 -\frac{k_1 U_b x}{2qm}\right)dx,\quad
 \int w(x)e\left(t\,\frac{c g_s(U_c x)}Y
                 -\frac{k_2 U_c x}{2qm}\right)dx,\qquad
 U_a=\sqrt{Y/a}.
```
The last two use the parameters of the second row and the other two frequencies, followed by complex conjugation. Here Poisson summation also follows directly by periodizing a smooth compactly supported function and expanding its Fourier series.

Each one-dimensional integral is $O((1+|t|)^{-1/2})$. When $|t|\ge1$ the second derivative of the phase has absolute value $d|t|$. Remove the small interval where the first derivative has absolute value below $\sqrt{|t|}$, then integrate by parts once on either side. If $|k_a|U/(qm)$ exceeds a sufficiently large constant times $|t|+1$, the linear frequency controls the first derivative and repeated integration by parts gives decay of any fixed order. In particular, for $|t|\ll V/q$,
```math
 |I_{\mathbf k}|\ll (1+|t|)^{-2}
 \prod_a(1+|k_a|/(m\sqrt B))^{-4}.
```
Hence
```math
 \sum_{\mathbf k\ne0}\int_{|t|\le Y/(qQ')}|I_{\mathbf k}|\,dt
 \ll (Bm)^{C_3}\min(1,q/V). \tag{30}
```
More precisely, for bounded $U/(qm)$ the preceding estimate suffices directly. Otherwise for $|t|\le c U/(qm)$ with $c$ sufficiently small, choose a nonzero frequency and integrate by parts a few more times to gain an extra small factor $qm/U$. Outside this interval integrating $(1+|t|)^{-2}$ directly gives $O(qm/U)$.

After the change of variables $Y^{-1}d\alpha=Y^{-2}dt$. For nonzero frequencies, (28)–(30) and $\min(1,q/V)\le(q/V)^{1/8}$ give a total contribution of $O((Bm)^{C_4}V^{-1/8})$. The edges $|t|\ge Y/(2qQ')$ for the zero frequency fall within the same error since the integral tail is $O(q/V)$. Thus we may extend the zero-frequency integral to the whole real line, use the full sum over $a$ for every $q$ and extend the sum over $q$ to infinity, using (29) in the last step.

### 3. The real integral and congruence densities

The zero-frequency integral is independent of $q$. Dropping the linear and constant terms in the phase gives
```math
 \int_{\mathbb R}\left|\iint w(x)w(y)
          e(td(x^2+y^2)/2)\,dx\,dy\right|^2dt
 =\int J(y)^2\,dy=\mathcal I.
```
For $|t|\le V^{1/4}$ the resulting error in the integral is $O(B^2 V^{-1/2})$ since the phase changes by $\ll |t| B^2/V$. For larger $|t|$ the preceding integrable tail bound gives error $O(V^{-1/4})$. After multiplication by the absolutely convergent sum over denominators, the error still lies within that of (17).

Finally write $`\mathscr S_q=\sum_{a\bmod q}^*G(a,q;\mathbf0)`$. For $m\mid R$, orthogonality of additive characters gives
```math
 \sum_{q\mid R}\mathscr S_q
 =R\Pr\{A_i(u,v)\in\mathcal B,\ 
         A_i(u,v)\equiv A_{i'}(u',v')\pmod R\},
```
where the four variables are independent and uniform modulo $2R$. Reduce all frequencies modulo $R$ to lowest terms. The average modulo $2qm$ equals the average over the required period, so we do not need $qm\mid R$. The right-hand side factors into local factors by the Chinese remainder theorem. For each fixed prime let its exponent in $R$ tend to infinity. Mean square convergence from Section 4 gives the local limit $`\int_{\mathcal B_\ell}\sigma_{i,\ell}\sigma_{i',\ell}\,dh`$. First fix a finite set of primes containing all prime factors of $m$ and let the exponents within it tend to infinity. Then enlarge the set. The left-hand side converges absolutely by (29), while the right-hand side gives precisely the product in (17). This completes the proof.

## 10. Explicit error exponents for the quaternary count

In (17) we may take the error to be $O((Bm)^8Y^{-1/16})$. It suffices that $d\le7$ be fixed, $B\ge1$, the coefficients of both rows be comparable to $B$ and the shift difference satisfy $\Delta\ne0$ and $|\Delta|\ll B^2$. A nonzero shift difference is essential for absolute convergence of the sum over denominators.

Write $A=Bm,\ V=\sqrt Y,\ H=m\sqrt B,\ R=V/q$. In (26) the coefficient of the linear phase modulo $q_1$ is $\Delta(8dq_0)^{-1}$. Completing the interval indicator in $\bar a$ changes only the inverse term. Thus the greatest common divisor of the linear coefficient with $q_1$ is at most $|\Delta|$. Retain $O(A^2/q_0)$ for the bad part, and allow an exponent of $1/32$ each for (27) and interval completion. Then
```math
 T(q)\ll A^{5/2}q^{1/16}q_0^{-1}q_1^{-5/4}.
```
Hence
```math
 \sum q^{1/8}T(q)
 \ll A^{5/2}\zeta(17/16)
    \prod_{\ell\mid 2dn_in_{i'}m}(1-\ell^{-13/16})^{-1}
 \ll A^3.
```
The final step uses the product bound $\ll(2dn_in_{i'}m)^{1/8}\ll A^{1/2}$, obtained by comparing prime by prime and absorbing only finitely many small primes into the constant.

For $q\le V$ and $|t|\ll R$, the one-dimensional integral at each frequency is bounded by
```math
 \ll (1+|t|)^{-1/2}(1+|k|/H)^{-4}.
```
For $|k|\le C H$ use only the second derivative estimate. Otherwise the absolute first derivative is $\gg |k|R/H$, so six integrations by parts suffice. If $R/H$ is sufficiently large and $|t|\le cR/H$, we may use the latter estimate for any nonzero frequency, gaining an additional factor $H/R$ in the stated bound. On the outer interval integrate the tail of $(1+|t|)^{-2}$. After summing the four frequencies independently, the left-hand side of (30) is at most
```math
 C H^4\min(1,H/R)\le C A^5(q/V)^{1/8}.
```
Multiplying by the sum over denominators gives $O(A^8V^{-1/8})$. Completing the arcs and extending the denominator sum for the zero frequency costs only $O(A^3 V^{-1/8})$, and modifying the real integral costs only $O(A^5 V^{-1/4})$. The Riemann sum error in the first line of (17) is smaller. When the mesh exceeds 1, simply drop the congruence condition in the original expression to obtain $O(1)$.

To identify the singular series, if $m\mid R_0,\ q\mid R_0$ then the zero-frequency integrand has period dividing $2\operatorname{lcm}(m,q)$. Thus its averages modulo $2qm$ and modulo $2R_0$ agree without any need for $qm\mid R_0$. First fix a finite prime set and let each exponent increase. The two densities converge in mean square, so Cauchy–Schwarz gives convergence of the integral of their product. Then enlarge the prime set using the absolute convergence above. There is no additional factor of $m$ or 2.


[Further estimates for the probability of too many exceptions](critical-distribution.md) · [Order of the maximum of the minimum number of exceptions](maximum-exception-count.md)
