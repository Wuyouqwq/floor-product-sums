# Maximum of the minimum number of exceptions with at most three distinct positive values

Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$ consider only those with at most three distinct positive values. Remove all occurrences of one most frequent positive value and denote the minimum number of remaining positive entries by $R_3(M)$. If no such optimizer exists, put $R_3(M)=\infty$. Write
```math
 B_3(X)=\max_{\substack{1\le M\le X\\R_3(M)<\infty}}R_3(M).
```
This excludes targets without exact optimizers and those for which every exact optimizer has at least four distinct positive values. We study the largest finite value of $R_3(M)$. [The median and the coverage count](median-and-coverage-bounds.md) considers a target chosen uniformly from $1\le M\le X$, for which the median has order only $(\log X)^{1/4}\sqrt{\log\log X}$.

**Theorem.** There is an absolute constant $c>0$ such that for all sufficiently large $X$,
```math
\boxed{\displaystyle
 \frac{\log X}{(\log\log X)^2}
 \ll B_3(X)
 \ll X^{1/4}\exp\!\left(-c\frac{\log X}{\log\log X}\right).}\tag{1}
```
Moreover, for every fixed $0<\epsilon<1$, at least $X^{1-\epsilon}$ targets in $1\le M\le X$ both admit an exact optimizer with at most two distinct positive values and satisfy
```math
 R_3(M)\gg_\epsilon \frac{\log X}{(\log\log X)^2}.
```

We may also require both decreases in the minimum number of exceptions, as the cap on distinct positive values rises from 2 to 3 and then from 3 to 4, to tend to infinity with $X$. The end of Section 2 estimates both decreases. This phenomenon can also [occur at consecutive targets](../../05-few-distinct-values/spikes-in-minimum-exceptions.md).

The upper bound holds pointwise. Suppose the minimum sum has the usual lattice form $p/\sqrt d$ with $d=1,2,3,5,6,7$, $p=dn+j$ and $0\le j<d$. Put
```math
 h=H_d(p)-M,\qquad H_d(p)=d\binom n2+nj .
```
For sufficiently large $h$,
```math
 R_3(M)\ll\sqrt h\exp\!\left(-c\frac{\log h}{\log\log h}\right).
 \tag{2}
```
Given a specific $(d,j,h)$ we may also test two sufficient conditions. First, if $\gcd(d,j)\mid h$, including all integer plateaus and all classes with $j$ coprime to $d$, we have the [explicit power saving](improving-the-exponent.md#part-one-divisibility-conditions-and-explicit-exponents)
```math
 R_3(M)\ll h^{1/2-1/2500} .
 \tag{3}
```

Second, for $`d\in\{2,3,5,6,7\}`$ the [simple-root condition at small primes](improving-the-exponent.md#part-two-simple-roots-at-small-primes-and-their-coverage) also gives a fixed power saving and allows $\gcd(d,j)\nmid h$. For every fixed $(d,j)$, among the first $Y$ deficits at most $O(Y^{1/2-\delta})$ fail this condition, for some $\delta>0$. We count deficits $h$ here. The same $h$ may occur on many plateaus.

Assuming the generalized Riemann hypothesis, we may use exponent $7/15+\epsilon$ uniformly for sufficiently large deficits on the five noninteger lattices. The unconditional bound common to all lattices remains (2). It is smaller than $\sqrt h$ divided by any fixed power of the logarithm but has yet to save a fixed positive amount in the exponent. The threshold in (2) is also very large, so the bound cannot predict the records in small tables.

## 1. Why every denominator admits a square-root bound

By the [pointwise classification of the minimum number of distinct positive values](../../04-structure/minimum-number-of-distinct-values.md), for positive offsets or $h<0$, whenever an exact optimizer with at most three distinct positive values exists, the tabulated construction uses only a constant number of exceptions. Absorb the finitely many small targets into the constant. In the remaining cases $h\ge0$.

- For an integer minimum sum choose the largest $u$ such that $\binom u2\le h$. Take one $u$ and $h-\binom u2<u$ copies of 2, then fill the rest with ones. Before adding ones the entries sum to at most $3u$.
- On the other lattices choose $u=da+j$ such that $H_d(u)\le h<H_d(u+d)$ and write $v=h-H_d(u)$. Take $u-v$ copies of numerator 1, $v$ copies of numerator $d+1$ and $n-a-v$ copies of numerator $d$. This is the construction with at most three distinct positive values from the cited classification. It has at most $u$ exceptions even if $d$ is not a modal numerator.

Both constructions give $R_3\ll\sqrt{1+h}$. On an actual plateau $h=O(p)$ and $g(M)=\sqrt{2M}+O(1)$, so this already gives the pointwise upper bound $O(\sqrt{g(M)})$. Equation (2) improves this to $o(\sqrt{g(M)})$. Substituting $h=O(\sqrt X)$ in (2) gives the upper bound in (1). Smaller values of $h$ can also be handled directly by the square-root bound above.

## 2. A construction for the lower bound on the minimum number of exceptions

We first outline the idea. For a positive integer $k$ put $M=\binom k2-h$ and take $0<h<k/6$. By [Section 3 of the coverage count with at most two distinct positive values](two-values-coverage.md), for large $k$ the minimum sum must be $k$. Since $2h-k<-1$, the [half-integer loss formula](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) allows only integer optimizers. Use $h$ copies of 2 and fill the rest with ones. This gives an optimizer with exactly the two positive values 1 and 2. In any optimizer the entries other than 1 sum to at most $2h$, so 1 is necessarily a mode.

If there is another optimizer with at most three distinct positive values and at most $C$ exceptions, where $C\ge2$, then necessarily
```math
 h=m\binom a2+n\binom b2,\qquad
 8h+s=m(2a-1)^2+n(2b-1)^2,\qquad s=m+n\le C ,
 \tag{4}
```
with $m,n\ge1$. We allow $a=b$ or padding with $\binom12=0$. If an odd prime $p\nmid mn$ makes $-mn$ a nonsquare modulo $p$, divisibility of the right-hand side by $p$ forces divisibility by $p^2$. Thus it suffices to make $8h+s$ divisible by such a prime $p$ to exponent exactly one. The key is that **many pairs $(m,n)$ with the same $s$ can share one prime**.

### How many multiplicity pairs can small primes exclude?

For each $s=2,\ldots,C$ we will find pairwise disjoint sets of primes $\mathcal P_s$, all between $C^3$ and $C^A$, where $A$ is a sufficiently large absolute constant. Each set needs only $O(\log C)$ primes. For every pair of positive integers with $m+n=s$ some $p\in\mathcal P_s$ satisfies $(-mn/p)=-1$, in Legendre symbol notation.

Let $\mathcal N$ consist of integers $1\le N\le C^A$ with no prime factor $\le C^3$. Let $\chi$ be the primitive quadratic character associated to $-mn$, of modulus $q\le4C^2$. It is nonprincipal. We first show that for a uniform sample $N\in\mathcal N$ the probability of $\chi(N)=-1$ is at least $1/3$.

Indeed, for each reduced residue class modulo $q$ sieve out only primes not dividing $q$ and satisfying $\le C^3$. By the [fundamental lemma of sieve theory, Lemma 1.4.2](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=42), the count in each class lies between $0.9$ and $1.1$ times
```math
 \frac{C^A}{q}\prod_{\substack{p\le C^3\\p\nmid q}}(1-1/p).
```
To check uniformity, first take the parameter $u$ of that lemma to be a sufficiently large absolute constant so that the relative error $O(u^{-u/2})$ is below $1/20$. Then take $A>3u+3$, so $C^3\le(C^A/q)^{1/u}$ and the remainder $O((C^A/q)^{3/4+o(1)})$ is smaller than the main term by a power. Among reduced residue classes the two signs of $\chi$ occur equally often. Also $|\mathcal N|\gg C^A/\log C$ by the same lemma with modulus 1.

For each $s$ independently sample $\lceil10\log C\rceil$ such integers. For any particular $(m,n)$ the probability that all samples fail to exclude it is at most $(2/3)^{10\log C}$, since $\chi(N)=-1$ ensures that $N$ has at least one prime factor of the required kind. Multiplication by fewer than $C^2$ pairs still gives $o(1)$. On the other hand, the probability that two given samples share a prime factor is at most
```math
 \sum_{p>C^3}\left(\frac{C^A}{p|\mathcal N|}\right)^2
 \ll \frac{(\log C)^2}{C^3}.
```
Multiplication by $O(C^2(\log C)^2)$ pairs of samples still gives $o(1)$. Thus a simultaneous successful choice exists. Let $\mathcal P_s$ consist of all prime factors sampled for this group. Each $N$ contributes at most $A/3$.

### Forcing all representations to fail simultaneously

For $p\in\mathcal P_s$ require $8h+s\equiv p\bmod p^2$. The Chinese remainder theorem gives a class $h\bmod Q$ with
```math
 \log Q=2\sum_s\sum_{p\in\mathcal P_s}\log p
 \ll C(\log C)^2 .
```
Every member of the class rules out (4). Take $C=\lfloor c_\epsilon\log X/(\log\log X)^2\rfloor$ with $c_\epsilon>0$ small enough that $Q\le X^{\epsilon/4}$. For $\sqrt X/2\le k\le\sqrt X$ choose $h$ in this class with $0<h<k/6$. If $\epsilon\ge1/2$ we may first use $\epsilon=1/2$. Different $k$ give different minimum sums, so the number of resulting targets is $\gg X/Q\ge X^{1-\epsilon/4}$, at least $X^{1-\epsilon}$ for sufficiently large parameters, and all satisfy $R_3>C$.

### How far the minimum drops at each of two increases in the cap on distinct values

Let $R_2$ be the minimum number of exceptions with at most two distinct positive values. **For each fixed $\epsilon>0$ at least $X^{1-\epsilon}$ targets in $1\le M\le X$ satisfy all three conditions in the table simultaneously, and each increase of one in the cap on distinct positive values reduces the minimum number of exceptions by an amount tending to infinity.**

| Maximum number of distinct positive values | Minimum number of exceptions |
|---:|---|
| 2 | $R_2>X^{1/2-\delta}$ |
| 3 | $\displaystyle c_\delta\frac{\log X}{(\log\log X)^2}\le R_3\ll X^{1/4}$ |
| 4 | Exactly 3 |

Here $\delta=\min(\epsilon,1/8)$ and $c_\delta$ is a positive constant. In each of the first two rows, reducing the number of exceptions any further requires at least one more distinct positive value. The third row shows that even lifting the restriction on distinct values does not allow just two exceptions.

In the preceding construction replace $\epsilon$ by $\delta$, initially obtaining $\gg X^{1-\delta/4}$ targets. By the [uniform counting bound with at most two distinct positive values](two-values-coverage.md), the number of targets in $1\le M\le X$ satisfying $R_2\le X^{1/2-\delta}$ is only
```math
 O\!\left(X^{3/4}\sqrt{X^{1/2-\delta}}\right)=O(X^{1-\delta/2}).
```
Removing them leaves at least $X^{1-\epsilon}$ targets. Section 1 gives the upper bound in the second row. By the theorem on three triangular numbers $h$ is a sum of three triangular numbers. The three corresponding entries sum to $O(\sqrt h)<k$, so we can fill the rest with ones. If two exceptions sufficed, there would be at most three distinct positive values including the mode, contradicting the lower bound for $R_3$. Thus the full list of minimal points is exactly $(2,R_2),(3,R_3),(4,3)$.

## 3. Beating the square-root bound by any fixed power of the logarithm on noninteger plateaus

We now prove (2). We need only consider $d>1$, since (3) covers integer plateaus. The difficulty is to specify both the values and the multiplicities of the two exceptional numerators. To [construct many distinct exact optimizers](../06-restricted-counts/three-values-square-root-lower-bound.md), one can allow a fairly wide range for the sum of the multiplicities. Here it must lie in a very short interval.

The idea is to make a quadratic congruence have exactly two roots at each of many small primes. Combining the two choices at each prime gives many solutions. We must also show that these solutions cannot all cluster on one side of the interval. We estimate their largest gap on the circle directly.

### 1. Length of the interval for the congruence solutions

Write $w=2dh-j(d-j)$. Take an odd prime $U\equiv1\bmod d$ and a positive odd integer $\ell$ coprime to $2dU$. Put
```math
 b=U+d(1-\ell)/2,\quad a=U+d(1+\ell)/2,\quad
 Q=2dU\ell,\quad P(t,b)=t^2+t(b(b-d)-1).
```
Take $m$ copies of numerator $a$ and $t-m$ copies of numerator $b$ and complete the sum with $d$. Since $a,b$ are both 1 modulo $d$, every pair of exceptional entries gives remainder 1. By the [deficit identity](../../02-counts-and-inverse-questions/recurring-counts.md) the required conditions are
```math
 t\equiv j\pmod d,\qquad w=P(t,b)+mQ,\qquad 0 \lt m \lt t. \tag{5}
```
The resulting vector has exactly three distinct positive values. We check the sum constraint below.

If $t\equiv j\bmod d$, then $P(t,b)\equiv w\bmod 2d$. Indeed, $b(b-d)-1\equiv-d\bmod 2d$, and substituting $t=j+dz$ gives $t(t-d)-j(j-d)=2djz+d^2z(z-1)$. Thus it remains only to solve
```math
 P(t,b)\equiv w\bmod U\ell .
```
The combined period is $L=dU\ell$. Let $t_a,t_b$ be the respective positive real roots of $P(t,a)=w,P(t,b)=w$. If a congruence solution $t$ lies in $(t_a,t_b)$, then $m=(w-P(t,b))/Q$ automatically meets the requirements.

Suppose $U\in[V,2V]$ and $V=h^{1/4}K$, where $K\to\infty,\ K=h^{o(1)}$, and arrange that $\ell=o(V)$. Then $a,b\asymp V$ and $t_a,t_b\asymp h/V^2$. Subtracting the two equations gives
```math
 \frac{t_b-t_a}{L}=
 \frac{2t_a}{t_b+t_a+b(b-d)-1}\gg K^{-4}. \tag{6}
```
If such a solution exists, the sum of the exceptional numerators is at most $a t_b\ll h/V=o(p)$. Since $h=O(p)$ on an actual plateau we may simply complete the sum with $d$. Hence $R_3\ll\sqrt h/K^2$.

### 2. Choosing the large and small primes together

Write $F(x)=(x^2-D)^2+4w$ with $D=d^2/4+1$. Since $b-d/2=U-d\ell/2$, the discriminant of the quadratic congruence in $t$ equals $F(U)$ at every prime factor of $\ell$ and equals $F(d\ell/2)$ at $U$. Below we say a value passes if it is a nonzero square.

Take
```math
 Z=(\log h)^4,\quad k=\left\lfloor\frac{\log h}{2000\log\log h}\right\rfloor,\quad
 K=\exp(\gamma k),\qquad \ell=RAB .
```
We will choose $\gamma>0$ sufficiently small later. Let $R$ be a product of $k$ distinct primes in $[Z,2Z]$, and let $A,B$ be primes satisfying
```math
 V^{0.60}\le A<2V^{0.60},\qquad
 V^{0.32}\le B<2V^{0.32}.
```
Since $R\le(2Z)^k<V^{0.01}$ we necessarily have $\ell=o(V)$. The three sets of primes are disjoint and all coprime to $2dU$. Denote the numbers of candidate primes by $n,n_A,n_B$, respectively. For the initial estimates retain all integers in the interval for $U$.

For each candidate prime $q$ let $\lambda_q$ be the proportion of $x\bmod q$ for which $F(x)$ passes. Regardless of $h$,
```math
 \lambda_q\ge \tfrac12-O(q^{-1/2}).
```
If $q\mid w$, every value passes apart from at most two zeros. Otherwise $F$ has a nonzero simple root over the algebraic closure, since $y^2+4w$ has two distinct roots and adding $D$ to at least one leaves a nonzero value. We may therefore apply [Weil's bound for quadratic character sums](https://www.math.toronto.edu/swastik/courses/rutgers/finitefields-F13/weil.pdf). Except when $q\mid w$ we also have $\lambda_q\le1/2+O(q^{-1/2})$.

**Many choices remain in each of the three sets.** Fix any sufficiently small $\eta>0$. Apart from $o(V/\log V)$ integers $U\in[V,2V]$, the three sets contain at least $(1/2-\eta)n,(1/2-\eta)n_A,(1/2-\eta)n_B$ primes, respectively, passing the test on $F(U)$.

Indeed, consider any set $Y\le q\le2Y$ of size $N$. Subtract $\lambda_q$ from each success indicator and expand in a finite Fourier series. All frequencies are reduced fractions $a/q$, separated by at least $1/(4Y^2)$, and the sum of squared coefficients is at most $N$. By the large sieve,
```math
 \sum_{V\le U\le2V}
 \left|\sum_q(\mathbf1_{\{F(U)\text{ passes modulo }q\}}-\lambda_q)\right|^2
 \ll (V+Y^2)N .
```
This form also has a direct proof. Take disjoint intervals of length $1/(4Y^2)$ around the frequency points. For a trigonometric polynomial $G$ of degree at most $2V$, compare its squared modulus at each center with the interval average. The errors sum to at most $2\int_0^1|GG'|$. Parseval's identity and Cauchy–Schwarz give a total bound $\ll (V+Y^2)\int_0^1|G|^2$. Taking the conjugate transpose of the linear transformation gives the stated inequality. By the prime number theorem the total number of failures is $\ll_\eta(V+Y^2)\log Y/Y=o(V/\log V)$, including for the smallest set $Y=Z$.

Thus by the [prime number theorem for a fixed modulus](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2) there are still $\gg V/\log V$ admissible primes $U\equiv1\bmod d$. Remove the bounded number of large primes dividing $w$. For each $U$ choose any $k$ successful small primes to form $R$.

**The test modulo $U$ must also succeed.** For fixed $U,R$ let $\mathcal A,\mathcal B$ be the two sets of successful $A,B$. At least one third of their ordered pairs make $F(dRAB/2)$ a nonzero square modulo $U$. We verify this separately.

Let $\chi$ be the quadratic character modulo $U$ and put $c=dR/2$. Apply Hölder's inequality with fourth powers and enlarge the range of $A$ to all residues to obtain
```math
 \left|\sum_{A\in\mathcal A,B\in\mathcal B}\chi(F(cAB))\right|^4
 \le |\mathcal A|^3
 \sum_{x\bmod U}\left|\sum_{B\in\mathcal B}\chi(F(cxB))\right|^4 .
```
Expand the right-hand side. If one of the four factors has a nonzero simple root that is not a root of any of the other three, the product still has a simple root, and Weil's bound gives $O(\sqrt U)$. Otherwise join indices sharing a nonzero root. The four vertices have no isolated vertex. For fixed $B$ there are at most 16 choices of an adjacent $B'$, since their ratio is a ratio of two nonzero roots and the $B$ are distinct modulo $U$. Hence there are at most $O(|\mathcal B|^2)$ such quadruples. Choose the first vertex of each connected component, allowing repeated indices as well. After division by $(|\mathcal A||\mathcal B|)^4$ the right-hand side is at most
```math
 O\!\left(\frac{\sqrt U}{|\mathcal A|}+
 \frac{U}{|\mathcal A||\mathcal B|^2}\right)=o(1).
```
There are at most four zeros for each $B$, giving the stated proportion. Thus the number of $(U,R,A,B)$ satisfying all local conditions is at least
```math
 \gg \frac V{\log V}\binom nk (1/2-2\eta)^k n_A n_B . \tag{7}
```
Here $k/n=o(1)$, so when choosing $k$ successful small primes without replacement it suffices to double $\eta$.

### 3. Distribution of congruence solutions over a period

Fix $(R,A,B)$ and temporarily let $U$ be any integer. Require it to be coprime to $R$ and to pass at each $q\mid R$. For now impose no conditions at the other factors.

Suppose we have chosen a prime $U$ satisfying all conditions. Divide $t\bmod L$ by $L$ and first fix the choices at $U,A,B,d$. Switching between the two roots at a single $q\mid R$ changes the position on the circle by
```math
 \frac{y_q}{q},\qquad
 y_q=\frac{\sqrt{F(U)}}{dU(\ell/q)}\pmod q . \tag{8}
```
This follows from the Chinese remainder theorem. The difference of the two roots is a square root of the discriminant, and either sign works. Averaging equally over the $2^k$ choices at the small primes gives a probability measure $\mu$ on the unit circle. The absolute value of its Fourier coefficient at $m$ is
```math
 |\widehat\mu(m)|=\prod_{q\mid R}|\cos(\pi m y_q/q)|.
```
The right-hand side makes sense even for $U$ that have yet to pass the remaining tests, using only $U\bmod R$. We can therefore estimate the bad cases directly among integers.

At $q$ choose $U$ uniformly among the nonzero successful residues. If $q\nmid m$, then
```math
 \mathbb E|\cos(\pi m y_q/q)|\le \rho<1 \tag{9}
```
for a constant independent of all parameters. Indeed, given $y_q$, squaring (8) gives a monic quartic in $U$ with at most four solutions. There are at least $q/3$ admissible choices for $U$. Even taking every residue $m y_q\bmod q$ at distance less than $q/100$ from zero, their preimages account for less than half the choices. On the other half the absolute cosine is at most $\cos(\pi/100)$.

Put $J=\lfloor\exp(\alpha k)\rfloor$ for sufficiently small $\alpha>0$. For $1\le m\le J$ at most $\log J/\log Z=o(k)$ small primes divide $m$. Thus for $U\bmod R$ satisfying the small-prime conditions above the choices at the primes are independent, and (9) gives
```math
 \mathbb E\sum_{m=1}^J|\widehat\mu(m)|
 \le J\rho^{k-o(k)} .
```
Take $0<\alpha<-\log(\rho)/4$. By Markov's inequality, except for a proportion at most $\exp(-\alpha k)$, the sum above is less than $1/8$.

**It follows that every open interval of length greater than $2J^{-1/2}$ contains a solution.** Use the Fejér kernel
```math
 \mathcal F_J(x)=\frac1J\left|\sum_{u=0}^{J-1}\exp(2\pi iux)\right|^2 .
```
Its constant coefficient is 1. The other frequencies have absolute value below $J$ and coefficients at most 1. Its convolution with $\mu$ is therefore at least $3/4$ everywhere. If some point were at circular distance at least $J^{-1/2}$ from the support, using $`|\sin\pi x|\ge2\|x\|`$ at that point would bound the convolution by $1/4$, a contradiction.

### 4. Satisfying all the conditions simultaneously

A result for most integers cannot be applied directly to primes. We still need a count comparison. There are at most $O(\log h/\log Z)$ primes with $q\mid w$ and $q\ge Z$. This need not be less than $k$, so remove all of them before selecting small primes in step 2. Their number is only $o(n/k)$, leaving the large sieve conclusion and (7) unchanged. Below $n$ still denotes the original count.

For each retained $R,A,B$, the proportion of residues passing simultaneously at the small primes and coprime to $R$ is at most $(1/2+O(Z^{-1/2}))^k$. Among these at most a proportion $\exp(-\alpha k)$ fail the gap bound of step 3. Since $R<V^{0.01}$, each residue class contains at most $2V/R$ integers in $[V,2V]$. Thus the total number of unsuitable quadruples is at most
```math
 2V\binom nk n_A n_B (1/2+O(Z^{-1/2}))^k \exp(-\alpha k).
```
Now choose $\eta$ small enough that $\log((1/2)/(1/2-2\eta))<\alpha/2$. Since $\log\log V=o(k)$, this upper bound is of smaller order than (7). Thus there must be a quadruple satisfying all the conditions and having no large gap.

Finally take $0<\gamma<\alpha/8$. The right-hand side of (6) is much larger than $2J^{-1/2}$, so there must be a solution in the open interval. This proves (2). The parameter choices deliberately leave slack. The proof gives no numerical constants suitable for estimating records in small tables.
