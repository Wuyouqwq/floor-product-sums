# Coverage with at most three distinct positive values as the exception cap grows with the target range

Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, consider only those with at most three distinct positive values. Choose a most frequent positive value and remove all its occurrences. The remaining positive entries are called exceptions. Denote the minimum number of exceptions by $R_3(M)$, setting it to $\infty$ if no such optimizer exists.

**Among $1\le M\le X$, the proportion of targets covered tends to zero whenever the cap on exceptions satisfies $C=o((\log X)^{1/4}\sqrt{\log\log X})$.** Thus the median of $R_3(M)$ is at least a positive constant times this scale. With at most four distinct positive values, [three exceptions already suffice for almost all targets](../../06-random-sampling/extremal-and-random-optimizers.md).

We prove an upper bound on the coverage count and hence a lower bound on the quantiles. The other direction requires showing that many distinct targets are attainable under this cap. See [The median and the coverage count](median-and-coverage-bounds.md).

## 1. Two results

Following the [fixed-cap count with at most three distinct positive values](three-values-coverage-increments.md), write
```math
 F_C(X)=\#\{1\le M\le X:R_3(M)\le C\},\qquad
 A_C=\lim_{X\to\infty} \frac{F_C(X)\sqrt{\log X}}{X}\quad(C\ge2).
```
All logarithms below are natural.

**Theorem.** For all $C,X\ge2$ we have the following uniform upper bound with an absolute implied constant,
```math
 \boxed{\displaystyle F_C(X)\ll
       \frac{X C^2}{\log(2C)\sqrt{\log(2X)}}.} \tag{1}
```
Equation (1) allows $C$ to vary with $X$. For the leading coefficient we take limits in a different order. First fix $C$ and let $X\to\infty$, then study the growth as $C\to\infty$. In this case
```math
 \boxed{\displaystyle A_C\asymp \frac{C^2}{\log(2C)} .} \tag{2}
```

With cap $C$ there are $\asymp C^2$ pairs of multiplicities for the two exceptional values, but (2) has an additional logarithmic divisor. The reason is that a prime dividing either multiplicity excludes about half the residue classes at that prime.

Put $H(X)=(\log X)^{1/4}\sqrt{\log\log X}$. For any fixed $\delta>0$ substitute $C=\lfloor\delta H(X)\rfloor$ to obtain
$\limsup F_C(X)/X\ll\delta^2$ with an implied constant independent of $\delta$. Choosing $\delta$ sufficiently small gives the median lower bound. Then letting $\delta\downarrow0$ yields the vanishing proportion stated at the outset.

The proof has two steps. First we bound the contribution of each multiplicity pair by a prime product times a factor involving a quadratic character $L$-value. We then show that under the appropriate weighted average the $L$-values can neither raise nor lower the order of magnitude. This second step uses only short sums, expansion of squares and elementary sieve weights.

**External results used.** Beyond the fixed-cap count cited above and the results it invokes, we use just two standard estimates from analytic number theory. The [prime number theorem for a fixed modulus with an error term](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2), used here with modulus 1, gives $\sum_{\ell\le y}\log\ell=y+O(y e^{-c\sqrt{\log y}})$. Partial summation yields the estimates $\sum_{\ell\le y}\log\ell/\ell=\log y+O(1)$ and $\sum_{\ell\le y}1/\ell=\log\log y+O(1)$ used below. The other result is the Pólya–Vinogradov inequality cited in Section 3. An elementary proof of the large sieve bound in Section 2 is already available in this project. We derive the sieve weights of Section 4 directly.

## 2. Sieving out impossible residues simultaneously

We need only consider $C\le X^{1/100}$. Beyond this range $F_C(X)\le X$ suffices. Omit $M\le\sqrt X$. Put $Y=\lceil100\sqrt X\rceil$, so $C\le Y^{1/50}$.

The structural reduction in [Section 1 of the fixed-cap count](three-values-coverage-increments.md) holds uniformly in this range. Indeed, the minimum sum is $T\gg X^{1/4}$ and the exceptional entries sum to $O(\sqrt{CT})=o(T)$, so the bounded main value has multiplicity comparable to $T$. The product of two copies of the main value must have zero fractional part. If the main value is at least $\sqrt8$, the bounds $\sqrt8 T-2C\le T^2-2M\le\sqrt8 T-7/2$ add only $O(C)$ targets per plateau. If the main value on an integer plateau is 1 but there are noninteger entries, then $T^2-2M\ge3T-9C/4$, which is impossible. A single exceptional value gives at most $O(C X^{1/4})$ targets per plateau. These errors, the special plateaus and the small targets omitted above all fall within the bound (1).

Fix the minimum sum and $`d\in\{1,\ldots,7\}`$. Let the two exceptional values have multiplicities $b,c$ with $b+c\le C$. Once the numerator residues are fixed, each target gives an integer deficit $h$ in an interval of length at most $Y$. This follows from $`2H_d(p)=T^2-\sqrt d\,T+O(1)`$ and $0\le T^2-2M\le\sqrt8 T$. The deficit must satisfy
```math
 8dh+T_0=bU^2+cV^2, \tag{3}
```
with $T_0$ fixed. For each $b,c$ there are at most an absolute constant number of choices. For an upper bound we may drop the congruence and sign restrictions on the coordinates.

For $n\ge1$ write $\psi_n(m)=(-4n/m)$ using the Kronecker symbol. This is a real odd character modulo $4n$, possibly imprimitive. Put
```math
 z=Y^{1/32},\qquad \sigma=1+1/\log z,\qquad
 \rho(n)=\prod_{\substack{\ell\mid n\\\ell\ge11}}
 \rho_\ell,\qquad \rho_\ell=\frac{\ell+1}{2(\ell-1)}.
```
In prime products and sums $\ell$ denotes a prime. For fixed $b,c$ the number of admissible $h$ satisfies
```math
 \ll \frac{Y}{\sqrt{\log Y}}\,\rho(bc)\sqrt{L(\sigma,\psi_{bc})} . \tag{4}
```

**First sieve step.** For $11\le\ell\le z$ the step $8d$ is invertible.

- If $\ell\mid bc$, the right-hand side takes at most $(\ell+1)/2$ values modulo $\ell$, giving a forbidden proportion of at least $(\ell-1)/(2\ell)$.
- If $\ell\nmid bc$ and $\psi_{bc}(\ell)=-1$, the exponent of $\ell$ on the left cannot be exactly one. The forbidden proportion modulo $\ell^2$ is $1/\ell-1/\ell^2$.

Write $\eta_\ell$ for the proportions above and take zero at other primes. By the [elementary large sieve in Section 3 of the count for two exceptions](minimum-two-exceptions.md) the number satisfies
```math
 \ll Y\prod_\ell(1-\eta_\ell).
```
To check uniformity in $b,c$, take squarefree products $d'\le Y^{1/4}$ and expand the product of the forbidden-set indicators after subtracting their means. Distinct $d'$ give disjoint sets of nonzero frequencies with denominators at most $(d')^2\le\sqrt Y$. The large sieve denominator is the sum $\sum_{d'}\prod_{\ell\mid d'}\eta_\ell/(1-\eta_\ell)$ truncated at $Y^{1/4}$. Normalizing by the full untruncated sum, the expectation of $\log d'$ is at most
$\log z+\frac12\log(bc)+O(1)\le(1/32+1/50)\log Y+O(1)$, so the truncated sum retains a positive proportion. If an actual forbidden set is larger, use just the proportion listed above.

**Second sieve step.** The Euler product gives uniformly
```math
 \sum_{\ell\le z}\frac{\psi_n(\ell)}{\ell}
 =\log L(\sigma,\psi_n)+O(1).
```
Indeed, higher prime powers contribute a bounded amount. For $\ell\le z$, replacing $\ell^{-\sigma}$ by $1/\ell$ costs at most $(\log z)^{-1}\sum_{\ell\le z}\log\ell/\ell=O(1)$. Larger primes contribute only $O(1)$ by the prime counting upper bound and partial summation. Thus the product for the second type of forbidden set satisfies
```math
 \ll\frac{\sqrt{L(\sigma,\psi_{bc})}}{\sqrt{\log Y}}
 \exp\left(\tfrac12\sum_{\ell\mid bc}\frac1\ell\right).
```
Here we used $1_{\psi=-1}=(1-1_{\ell\mid 4bc}-\psi)/2$ and then Mertens' estimate. Every $\ell\mid bc$ is at most $C\le z$. Combining the first type of factor with the exponential correction gives at most $\rho_\ell$ for each $\ell\ge11$. This proves (4).

## 3. Replacing $L$-values by short sums

The following lemma is uniform for $1\le\sigma\le2$, including $\sigma=1$ as needed for the lower bound. Take $V=C^2$ and $M=\lfloor V^{1/20}\rfloor$. Define two multiplicative functions $a_+,a_-$ on powers of each prime by
```math
 \sum_{j\ge0}a_\pm(\ell^j)x^j=(1-x)^{\mp1/2}
```
Then $|a_-|\le a_+\le1$, the arithmetic function $`a_+*a_+`$ is identically 1, and $`a_+*a_-`$ is 1 at 1 and zero elsewhere. The asterisk denotes Dirichlet convolution. Let
```math
 P_\pm(n)=\sum_{m\le M}a_\pm(m)\psi_n(m)m^{-\sigma}.
```

**Short sum lemma.** We have
```math
 \sum_{n\le V}\left(
  |L(\sigma,\psi_n)-P_+(n)^2|^2+|1-P_+(n)P_-(n)|^2
 \right)\ll V^{24/25}. \tag{5}
```
Up to $M$ the coefficients of the two products agree exactly with those of $L$ and the constant 1, respectively. Beyond this the error coefficients have absolute value at most 1. First truncate the series for $L$ at $U=\lfloor V^{3/4}\rfloor$. By the [Pólya–Vinogradov inequality for nonprincipal characters](https://math.dartmouth.edu/~carlp/pvrev.pdf#page=1) and partial summation, the tail for each $n$ is $O(\sqrt V\log(2V)/U)$. The second product already ends at $M^2$.

It remains to expand the squares over odd terms $M<m\le U$. Since $\psi_n(m)\psi_n(m')=(-4/(m m'))(n/(m m'))$, when $m m'$ is nonsquare the sum over $n$ is an interval sum of a nonprincipal Jacobi character, bounded by $O(\sqrt{m m'}\log(2V))$. The combined contribution is therefore $O(U\log(2V))$. When $m m'$ is a square write $m=r i^2,m'=r j^2$ with $r$ squarefree. This part is at most
```math
 V\sum_{r\ge1}\left(\sum_{i:\,ri^2>M}\frac1{ri^2}\right)^2
 \ll V\frac{\log(2M)}{M},
```
by splitting at $r=M$. This proves (5).

In particular, replacing $n$ by $bc$ and summing over $1\le b,c\le C$ still gives only $O(V^{97/100})$ on the left. Indeed, each $n$ has at most $\tau(n)\ll V^{1/100}$ ordered factorizations. This divisor estimate follows by comparing $j+1$ with $\ell^{j/100}$ at each prime, with an additional constant required for only finitely many small primes. The error is smaller than $V$ divided by any fixed power of the logarithm.

## 4. Bounded weighted mean squares of the short sums

We prove both bounds together in the form
```math
 \sum_{1\le b,c\le C}\rho(bc)\left(1+|P_+(bc)|^2+|P_-(bc)|^2\right)
 \ll\frac{C^2}{\log(2C)} . \tag{6}
```
Select each prime $11\le\ell\le C^{1/128}$ independently with probability $1-\rho_\ell$. The probability that none of the selected primes divides $bc$ equals the truncated product for $\rho(bc)$, which bounds the original weight from above. First fix the selected prime set $\mathcal P$ and write $P=\prod_{\ell\in\mathcal P}\ell$ and $D=\lfloor C^{1/10}\rfloor$.

**A sieve weight.** In the following formulas the indices $d,r$ range only over divisors of $P$ at most $D$. Let
```math
 G=\sum_r\frac1{\varphi(r)},\qquad y_r=\frac{\mu(r)}{\varphi(r)G},\qquad
 \lambda_d=d\sum_{d\mid r}\mu(r/d)y_r,\qquad
 W(b)=\left(\sum_{d\mid b}\lambda_d\right)^2.
```
Here $\mu$ is the Möbius function. We have $\lambda_1=1$ and $|\lambda_d|\le d$, so $W(b)\ge1_{(b,P)=1}$. By inversion and $\gcd(d,e)=\sum_{r\mid d,e}\varphi(r)$,
```math
 \sum_{d,e}\frac{\lambda_d\lambda_e}{\operatorname{lcm}(d,e)}
 =\sum_r\varphi(r)y_r^2=1/G,\qquad
 \sum_{b\le C}W(b)=C/G+O(D^4).
```
Write $\delta=\prod_{\ell\in\mathcal P}(1-1/\ell)$. Without truncation $G$ would equal $1/\delta$. After normalization by this total, the expectation of $\log r$ is at most $(\log C)/128+O(1)$, so $G\gg1/\delta$. Also $\delta\gg1/\log(2C)$, hence $\sum_{b\le C}W(b)\ll C\delta$.

**Preserving cancellation in the expansion of the square.** Fix $c$ and expand the short sum in $\sum_{b\le C}W(b)P_\pm(bc)^2$ over odd $m,m'\le M$. If $m m'$ is a square, we need only $W\ge0$ and
```math
 \sum_{m m'\ \text{a square}}\frac1{m m'}
 \le\sum_{r,i,j\ge1}\frac1{r^2 i^2 j^2}<\infty
```
to obtain $O(C\delta)$.

If $q=m m'$ is nonsquare, expand $W$ as well. Sum the Jacobi character $(b/q)$ over integers $b$ divisible by $\operatorname{lcm}(d,e)$. If the step and modulus have a common factor greater than 1 the character vanishes identically. If they are coprime every complete period cancels, leaving at most $q$. This cancels the factor $1/(m m')$ in the coefficient, giving $O(M^2D^4)\ll C\delta$ in total. It is essential to retain the nonnegative sieve weight before expanding the square. Taking absolute values of individual character sums before sieving would lose the cancellation over complete periods.

Thus for each $c$ the sum of squared short sums over admissible $b$ is at most $O(C\delta)$. There are at most $O(C\delta)$ admissible $c$ as well. Finally, averaging over the selected primes gives
```math
 \mathbb E\delta^2
 =\prod_{11\le\ell\le C^{1/128}}
 \left[1-(1-\rho_\ell)(2/\ell-1/\ell^2)\right]
 \ll\frac1{\log(2C)},
```
since each factor is $1-1/\ell+O(1/\ell^2)$. This proves (6).

By the ordered-pair consequence of (5) and Cauchy–Schwarz we may replace $P_+^2$ in (6) by $L(\sigma,\psi_{bc})$ at total cost $O(V^{197/200})$. Now use $\sqrt L\le(1+L)/2$, substitute in (4) and sum over $O(\sqrt X)$ plateaus to obtain (1). Taking the limit for fixed $C$ also gives the upper bound in (2).

## 5. Why the total leading coefficient cannot be smaller

For the lower bound use only integer plateaus with main value 1. Restrict to $1\le b,c\le C/2$ with $bc$ squarefree, so $b,c$ are coprime. The shift for this row is $b+c$, and the quadratic field is determined by $t=bc$. The sum and product uniquely determine the unordered pair. By [Sections 1–3 of the fixed-cap count](three-values-coverage-increments.md), the contributions of the unordered pairs add in the leading term, with no overlap of that order.

### 1. Total weight of these multiplicities

Define a nonnegative multiplicative function by
```math
 f(\ell)=\frac{1-1/\ell}{2},\qquad
 f(\ell^j)=0\quad(j\ge2).
```
We first prove
```math
 \mathcal W=\sum_{b,c\le C/2} f(bc)\gg C^2/\log(2C). \tag{7}
```
Let $B(x)=\sum_{n\le x}f(n)$ and $U(x)=\sum_{n\le x} f(n)/n$. For some constant $c_0>0$,
```math
 B(x)\sim c_0 x/\sqrt{\log x}.
```
We can derive this asymptotic directly. Set $\Lambda_f(\ell^a)=(-1)^{a-1} f(\ell)^a\log\ell$ and use zero elsewhere. Taking the logarithmic derivative of each Euler factor gives $f(n)\log n=\sum_{md=n} f(m)\Lambda_f(d)$. Since $f(\ell)=1/2+O(1/\ell)$, the prime number theorem and a crude bound for higher powers give
```math
 \sum_{d\le y}\Lambda_f(d)=y/2+O(y e^{-c\sqrt{\log y}}).
```
Put $y=x/m$ in this estimate and sum over $m$. Grouping by $2^k\le x/m<2^{k+1}$ gives an error of $O(x)$. Also, since $0\le f\le1$, replacing $\log n$ by $\log x$ costs $O(x)$. Thus
```math
 B(x)\log x=xU(x)/2+O(x).
```
Set $`V_0(t)=\int_1^{e^t}B(y)y^{-2}\,dy`$. Then $U(e^t)=V_0(t)+O(1)$. Integrating $(V_0(t)/\sqrt t)'=O(t^{-3/2})$ gives $U(e^t)=2c_0\sqrt t+O(1)$. The constant cannot vanish because $\sum f(\ell)/\ell$ diverges. Substitution gives the asymptotic for $B$.

Draw $b,c\le x$ independently, each with weight $f$. For a fixed prime $\ell$ let $B_\ell$ denote the count with multiples of $\ell$ removed. From
$B(x)=B_\ell(x)+f(\ell)B_\ell(x/\ell)$
repeated substitution yields $B_\ell(x)/B(x)\to(1+f(\ell)/\ell)^{-1}$. After $k$ iterations the remainder divided by $B(x)$ is at most $f(\ell)^k$. Thus the limiting probability that $\ell$ divides both numbers is $(f(\ell)/(\ell+f(\ell)))^2$. For every $\ell\le\sqrt x$ the probability of dividing a single number is at most $f(\ell) B(x/\ell)/B(x)\ll1/\ell$. For larger primes the sum of the probabilities of dividing both is at most $O(\log x\sum_{\ell>\sqrt x}\ell^{-2})=o(1)$. Hence the upper limit of the probability of a common prime divisor is at most
```math
 \sum_\ell (f(\ell)/(\ell+f(\ell)))^2
 \le\frac14\sum_{n\ge2}n^{-2}<1 .
```
For coprime pairs $f(bc)=f(b)f(c)$, and otherwise $f(bc)=0$. Taking $x=C/2$ gives (7).

### 2. Using a short sum for the reciprocal to keep $L$-values away from zero

Now take $\sigma=1$. Since $f(n)\le\rho(n)$, equations (6) and (7) give
```math
 \sum_{b,c\le C/2} f(bc)|P_-(bc)|^2\ll\mathcal W .
```
Choose a sufficiently large absolute constant $B_0$ so that ordered pairs with $|P_-(bc)|>B_0$ have total weight at most $\mathcal W/4$ under the weights $f(bc)$. By the ordered-pair consequence of (5) each of the following two cases has total weight $o(\mathcal W)$,
```math
 |1-P_+(bc)P_-(bc)|>1/2,\qquad
 |L(1,\psi_{bc})-P_+(bc)^2|>1/(8B_0^2).
```
At least half the weight remains, all satisfying
```math
 |P_+(bc)|\ge1/(2B_0),\qquad L(1,\psi_{bc})\ge1/(8B_0^2). \tag{8}
```
This step uses closeness of the product to 1 only on average. It makes no pointwise identification of the reciprocal short sum with the reciprocal of an $L$-value.

### 3. All these weights contribute to the leading term

For squarefree $t=bc$, the characters $\psi_t$ and $\chi_t$ of the fundamental discriminant agree on odd integers, so
$L(1,\psi_t)=(1-\chi_t(2)/2)L(1,\chi_t)$. By (8) the $K_t$ for these pairs have an absolute positive lower bound. The rational local weight is also at least $2 f(bc)$. Indeed, at 2 every $m\equiv b+c\bmod 8$ is attainable, a set of measure $1/8$. Solve for the square of a coordinate with odd coefficient, setting the other coordinate to 1. At an odd prime $\ell\mid bc$ set the coordinate with coefficient divisible by that prime to zero and take the other coordinate to be a unit. This gives measure at least $(1-1/\ell)/2$. Multiplying these measures and then multiplying by 16 as in [formula (4) of the fixed-cap count](three-values-coverage-increments.md) gives the stated lower bound.

Thus at least half the total weight in (7), multiplied by a positive constant independent of $C$, gives a lower bound for $A_C$. Passing from ordered to unordered pairs costs at most a factor of 2. The integer plateau length factor $\sqrt2 J_1(0)$ is also positive. This proves (2).

To distinguish the two limits, for a cap fixed in advance $C^2/\log(2C)$ gives the order of the leading coefficient in both directions. When the cap grows with $X$, this article proves only the uniform upper bound (1).
