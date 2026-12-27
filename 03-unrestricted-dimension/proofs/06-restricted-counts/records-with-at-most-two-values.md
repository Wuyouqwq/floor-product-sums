# Record counts and growth rates with at most two distinct positive values

We use the [counting formula for at most two distinct positive values](counting-with-at-most-two-values.md). For target $M$ let $K_2(M)$ count the exact optimizers with at most two distinct positive values, ignoring permutations and zeros. Put
```math
B_2(X)=\max_{1\le M\le X} K_2(M).
```
All logarithms are natural. For fixed $r$, the targets with $K_2(M)=r$ have positive density. We ask two questions. How large is the maximum count among the first $X$ targets? In the limiting distribution, how small is the probability that the count reaches or exceeds a large threshold $r$?

**The bounds proved for the record** are
```math
\boxed{\frac{(\log X)^{1/4}}{\log\log X}
\ll\log B_2(X)\le(\kappa+o(1))\frac{\log X}{\log\log X},
\qquad\kappa=\tfrac12\log(3/2)=0.202732554054\ldots.}
\tag{1}
```
The lower bound holds for every sufficiently large $X$. The upper bound includes optimizers whose frequency tends to zero. By (1) the record eventually exceeds every fixed power of $(\log X)$, yet $B_2(X)=X^{o(1)}$. More precisely,
```math
 \frac14\le\liminf_{X\to\infty}\frac{\log\log B_2(X)}{\log\log X}
 \le\limsup_{X\to\infty}\frac{\log\log B_2(X)}{\log\log X}\le1 .
```
Equation (1) does not determine whether the two limits agree.

**Why rare optimizers matter.** Among the first $X$ targets, half-integer optimizers with nonintegral entries and optimizers on nonintegral lattices whose second numerator is not a multiple of $d$ occur at only $O(X^{7/8})$ targets. They can be omitted in computing limiting proportions but require separate bounds for the maximum. Section 3 reduces both types to the same problem of counting integral points on elliptic curves. Section 4 uses parity to lower their upper-bound constant to $0.20265$, slightly below the constant for the two common divisibility conditions. A direct application of the divisor bound to these two rare types would give $\tfrac12\log 2=0.34657359\ldots$.

**Tails of the two divisibility counts.** For a positive integer sampled according to natural density, let $U,V$ count the indices for which that integer is divisible by $T_b=b(b-1)/2$ and $S_b=b(b-2)$, respectively, with $b\ge3$. Let $K$ have the limiting distribution of $K_2(M)$. For any of $Z=U,V,K$, and also for the conditional law given $K>0$, we have
```math
\boxed{\left(\frac1{2\log(3/2)}-o(1)\right)\log r\,\log\log r
\le-\log\Pr(Z\ge r)
\ll(\log r\,\log\log r)^4.}
\tag{2}
```
For $Z=K$, equation (2) first takes the limit in the target cutoff $X\to\infty$ to obtain the limiting law, then lets $r\to\infty$. For simultaneous variation of $r$ and $X$, see the joint estimate in Section 2.

Thus both bounds are on the scale of powers of $\log r$. In particular, $\mathbb E\exp(tZ^\beta)=\infty$ for every $t,\beta>0$, whereas $\mathbb E Z^s<\infty$ for every fixed $s>0$.

## 1. Constructing many optimizers at a single target using consecutive divisors

Suppose the positive integer $H$ is divisible by many $T_b$. Take the integer $k=5H+100$ and the target
```math
M=\binom k2-H .
```
By the [bound on the lengths of integer plateaus](../../../01-bounds/error-distribution.md), $k(\sqrt2-1)/2-11/2>H$, so $g(M)=k$. Each $T_b\mid H$, including $b=2$, gives exactly one optimizer. Take $H/T_b$ copies of $b$ and fill the remaining sum with ones. The inequality $2H-k<-1$ rules out half-integer optimizers with nonintegral entries. Since consecutive integers are coprime, $T_b\mid H$ is equivalent to both $b-1,b$ dividing $2H$.

For example, take $H=210$. The pairs of consecutive divisors of $420$ are precisely
```math
(1,2),(2,3),(3,4),(4,5),(5,6),(6,7),(14,15),(20,21).
```
Thus [target 660,465](../../../reader.html#score/660465) has minimum sum $1150$ and deficit $210$, with exactly eight qualifying optimizers, each using two distinct positive values. For each divisor pair let $b$ be the larger divisor. Take $210/T_b$ copies of $b$ and fill the rest with ones. Since $T_{22}=231>210$, it suffices to check $b\le21$.

### Constructing a common multiple with many pairs of consecutive divisors

We need the following quantitative form. For every sufficiently large real $y$ there exists $H$ satisfying
```math
\log H=O(y),\qquad
\#\{b\ge3:T_b\mid H\}\ \ge\ \exp\left(c_0\,y^{1/4}/\log y\right)
\tag{3}
```
where $c_0>0$ is an absolute constant.

We use Proposition 2 of [Ha and Soundararajan](https://arxiv.org/pdf/1902.07397#page=3) and equations (6), (12) and (13) in its proof. One additional step is needed here. Restricting the set of prime factors still allows very high powers of a single prime, so the resulting common multiple may be too large. We remove repeated primes in each of the two lists before taking a common multiple.

Put
```math
\ell=\left\lfloor\frac{y^{1/4}}{100\log y}\right\rfloor,\quad k=3\ell,\quad
P=\#\{p:y/2 \lt p\le y\},\quad
\lambda=\sum_{y/4 \lt q\le y/2}1/q
```
where $p,q$ are primes. Consider ordered tuples satisfying
```math
p_1\cdots p_j\equiv a\pmod{q_1\cdots q_\ell},\qquad j=k\text{ or }k-2.
```
The right-hand side may depend on the modulus but must be coprime to it. The principal character contributes $(1+o(1))P^j\lambda^\ell$. Equations (6), (12) and (13) of the paper bound the **sum of absolute values** of the contributions from nonprincipal characters by
```math
O\left(\frac{P^j\lambda^\ell}{\log y}
+\ell^{j-\ell}(4\lambda P)^\ell y^{j/2}\right)
=o(P^j\lambda^\ell).
```
Because this estimate takes absolute values, the unit complex factor from the right-hand side $a$ does not affect the bound. Restricting the $q$-tuples to any subset also preserves the error bound. The parameters satisfy $j/4\le\ell\le j/2$. For $j=k$ the ratio of the second term to the main term is
```math
\left(4y^{3/2}(\ell/P)^2\right)^\ell,
```
The base tends to $16/100^2$. For $j=k-2$ the ratio acquires an additional factor $P^2/(\ell^2 y)=O(\sqrt y)$ and still tends to zero.

To check the parameters, one can also read the absolute-value estimate directly from equations (7), (10) and (11) of the paper. Let $C_t(h)$ denote the primitive character moment in their equation (7) for fixed $t$. This is the sum of $\lvert\sum_p\chi(p)\rvert^h$ over the moduli formed from $t$ primes $q$ as above and the primitive characters of those moduli. Their equation (7) bounds the error by a constant times
```math
\sum_{1\le t\le\ell}(4\ell/y)^t\lambda^{\ell-t} C_t(j).
```
Equations (10) and (11) give $C_t(2t)\ll y^tP^{2t}$ and $C_t(4t)\ll(tyP)^{2t}$, respectively. For $4t\le j$ use $C_t(j)\le P^{j-4t} C_t(4t)$. After division by the main term the resulting bound is a geometric sum with ratio at most $4\ell^3 y/(\lambda P^2)=O(y^{-1/4})$. For $2t\le j<4t$ interpolate between the two moments by Hölder's inequality to get $C_t(j)\ll t^{j-2t}P^{2t}y^{j/2}$. Increase $t^{j-2t}$ to $\ell^{j-2t}$. The last term now controls the geometric sum, and $P\le\lambda y$ gives the second term above.

Return to $j=k,a=1$. The fraction of the main term coming from tuples with a repeated $q$ is at most
```math
O\left(\ell^2\frac{\sum_{y/4 \lt q\le y/2}q^{-2}}{\lambda^2}\right)=o(1).
```
If the primes $p$ at two specified positions coincide, fix that prime. The product of the remaining $k-2$ primes must be congruent to $p^{-2}$. Applying the preceding estimate and summing over repeated positions and primes gives a total proportion $O(k^2/P)=o(1)$. Thus there remain $\gg P^k\lambda^\ell$ solutions with no repetition in either list.

Put $b=\prod p_i,\ q=\prod q_j$. Forgetting the order divides the count by at most $k!\ell!$. The positive integer $u=(b-1)/q$ is less than $4^\ell y^{k-\ell}$, so some fixed $u$ occurs at least
```math
\gg\frac{P^k\lambda^\ell}{k!\ell!\,4^\ell y^{k-\ell}}
\ge\exp(c_1\ell)
```
times. The last step uses only $P\ge y/(3\log y)$, $\lambda\ge1/(2\log y)$ and $n!\le n^n$. For fixed $u$ the values of $b$ are distinct. The two prime lists lie in disjoint intervals and have no repetitions, so each $b(b-1)=bqu$ divides
```math
H=u\prod_{y/4 \lt p\le y}p,\qquad \log H=O(y).
```
This proves (3).

Take $y=c_2\log X$ with $c_2>0$ sufficiently small to ensure $M\le X$ for the target above. This gives the lower bound in (1). Taking $y=C(\log r\log\log r)^4$ with $C$ sufficiently large gives at least $r$ divisors in (3). Multiples of $H$ have natural density $1/H$. Since $S_{2b}=8T_b$, a random multiple of $8H$ also has at least $r$ divisors from the second sequence. By the [mixture formula for the limiting distribution](counting-with-at-most-two-values.md), $K$ assigns positive weight to $1+U$, proving the right-hand inequality in (2).

## 2. Bounding records and tail probabilities from partial information on prime factors

Fix $a=1,2$, put $Q_b=b(b-a)$ and $q_b=Q_b/(3-a)$, and write $\rho=\log(3/2)$. Uniformly for $1\le m\le e^L$ and $z\ge1$ we have
```math
\#\left\{b\ge3:\frac{q_b}{\gcd(m,q_b)}\le z\right\}
\le \sqrt z\,\exp\left((\rho+o(1))\frac L{\log L}\right).
\tag{4}
```

**Proof.** Set $n=(3-a)m$ and $g=\gcd(n,Q_b)$. The condition in the count is exactly $Q_b\le gz$. Use the cutoff and scale
```math
w=L/(\log L)^3,\qquad s=L/\log L .
```
The part of $n$ supported on primes at most $w$ has at most $(O(L))^{\lfloor w\rfloor}=\exp(o(s))$ divisors. Index the prime factors exceeding $w$ with multiplicity. Their total number satisfies $N\le(L+O(1))/\log w\le(1+o(1))s$.

For each $b$, first record the small-prime part $g_0$ of $g$. Regard $g/g_0$ as the product of $h$ large prime factors of $n$ indexed by position, taking earlier positions first in the case of repetition. Select half of these $h$ positions, rounding either way for odd cardinality, so that the selected product is at least $\sqrt{g/g_0}$. By complementation at least half the subsets in the middle layer or layers qualify. Assign weight $4^{-j}$ to a record with $j$ selected positions. The total weight for each $b$ is at least $c/(N+1)$, since the middle layer has at least $2^h/(h+1)$ subsets and $j\le(h+1)/2$.

Conversely, fix $g_0$ and the $j$ selected positions, and let $d$ be the product of their primes times $g_0$. Necessarily
```math
d\mid Q_b,\qquad \sqrt g\le d,\qquad b\le2+d\sqrt z .
```
The congruence $b(b-a)\equiv0\pmod d$ has at most $2^{\omega(d)+1}$ roots, where $\omega$ counts distinct prime factors. There are at most two roots modulo odd prime powers and at most four modulo powers of 2. Hence each record corresponds to at most $`\sqrt z\,2^j\exp(o(s))`$ values of $b$. Summing weights over all records leaves just the key factor
```math
\sum_{j=0}^N\binom Nj\,2^j4^{-j}=(3/2)^N.
```
This proves (4). Taking $z=1$ and using $h,2h-k=O(\sqrt X)$ gives the record upper bound for optimizers from the two divisibility sequences.

### Adding divisibility conditions one at a time

For $Z=U$ or $V$, let $W(m)=\Pr(Z\ge r\mid m\text{ divides the random integer})$. Fix $\eta\in(0,1/2)$ and $\delta\in(0,1)$ and take
```math
L=\frac{1-\delta}{\rho}\log r\,\log\log r .
```
For $m<e^L$ put $d_b=q_b/\gcd(m,q_b)$. Sum (4) over blocks with endpoints $z=1,2,4,\ldots$. The geometric ratio is $2^{\eta-1/2}<1$, so
```math
\sum_{b\ge3} d_b^{\eta-1}
\ll_\eta\exp((\rho+o(1))L/\log L)=o(r).
\tag{5}
```

We prove $W(m)\le (m/e^L)^\eta$ by descending induction on integers $m<e^L$. The bound is immediate for $m\ge e^L$. The number of guaranteed divisors is precisely the number of indices with $d_b=1$, less than $r/2$ by (5). Thus $Z\ge r$ requires at least $r/2$ additional divisors. Each new divisibility event has conditional probability $1/d_b$, and adding it changes the conditioning modulus to $md_b>m$. Hence
```math
\frac r2 W(m)\le\sum_{d_b>1}\frac{W(md_b)}{d_b}
\le (m/e^L)^\eta\sum_{d_b>1} d_b^{\eta-1}.
```
This completes the induction. Take $m=1$ and then let $\eta\uparrow1/2,\delta\downarrow0$ to obtain the left-hand inequality in (2). For the mixture component $U+V$, at least one summand must be at least $r/2$, leaving the constant unchanged. Dividing by the positive probability of a nonzero count also preserves the estimate.

### Varying the target cutoff and the count threshold together

The same proof gives a version without first passing to a limit. Write
```math
F_X(r)=X^{-1}\#\{1\le M\le X:K_2(M)\ge r\}.
```
As $r\to\infty$, uniformly in $X$,
```math
F_X(r)\le \exp\left(-\left(\frac1{2\log(3/2)}-o(1)\right)\log r\,\log\log r\right)+O(X^{-1/8}).
```
In the induction above replace the probability by $`W(m)=\frac mY\#\{h\le Y:m\mid h,\ Z(h)\ge r\}`$, where $Z(h)$ counts divisors in one sequence and $h$ is a positive integer. This expression is at most 1 and satisfies the same induction inequality. For each plateau enlarge the range of the relevant positive integers $h,h/d$ or $2h-k$ to a full interval up to $Y=O(\sqrt X)$. The number of plateaus is also $O(\sqrt X)$. Summing the two counts and allowing for one fixed additional optimizer reduces the threshold at worst to $(r-1)/2$. Adding the $O(X^{7/8})$ targets with rare optimizers gives the estimate.

Conversely, there is an absolute constant $C>0$ such that whenever $`X\ge\exp(C(\log r\,\log\log r)^4)`$ and $r$ is sufficiently large,
```math
F_X(r)\ge\exp(-C(\log r\,\log\log r)^4).
```
Take $H$ from Section 1 with at least $r$ divisors in the sequence, choosing $C$ sufficiently large that $\sqrt X\ge100H$. For each integer $k$ satisfying $\sqrt X/2\le k\le\sqrt X$ the corresponding plateau covers $1\le h\le k/10$. Take all multiples of $H$ in this interval. This gives at least $k/(20H)$ targets per plateau and $\gg X/H$ in total. Targets with many optimizers can therefore occur on many different plateaus.

## 3. The effect of two rare types of optimizer on the record

This section is needed only for the upper bound in (1). It uses 2-descent on elliptic curves, local heights and spherical codes. The main difficulty is that the number of bad primes can increase as the right-hand side varies. For each large prime of bad reduction we express the height correction as a squared Euclidean distance, accounting for the dimension needed in terms of prime factor multiplicities.

### Reducing both equations to one curve

For each fixed positive integer $a$, consider the following equations in positive integers $m,n$ and a nonnegative integer $u$,
```math
u^2=a+m-n,\qquad mn=N.
\tag{6}
```
We will show that the number of solutions is at most
```math
\exp\left((2\kappa+o(1))\frac{\log N}{\log\log N}\right).
\tag{7}
```

First we explain why this estimate applies to the two rare types. The [pointwise criteria for at most two distinct positive values](../../04-structure/minimum-number-of-distinct-values.md) give the following parameters for the two remaining types of optimizer. In each row the map from the original parameters to (6) has bounded fibers.

| Original criterion | $u$ | $a$ | $m$ | $n$ | $N$ |
|---|---:|---:|---:|---:|---:|
| $L=v(v-2)+2v t(t-1)$ | $\lvert2t-1\rvert$ | $5$ | $2L/v$ | $2v$ | $4L$ |
| $W=vb(b-d)+v(v-1)c$ | $\lvert2b-d\rvert$ | $d^2+4c$ | $4W/v$ | $4cv$ | $16cW$ |

The first row concerns half-integer optimizers with nonintegral entries on the integer plateau $k$, with $L=2h-k$. In the second row $p=dn+j$, $W=2dh-j(d-j)$ and $c=b^2\bmod d>0$. Fix $d,c$ in turn. If $L$ or $W$ is nonpositive, the original equation directly bounds $v$ and the other parameter, leaving only a bounded number of possibilities. In both rows $N$ is $O(\sqrt X)$. There are also a bounded number of boundary cases, including [optimizers at the ends of intervals](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) and [optimizers off the square-root-of-2 lattice](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md). Thus (7) and Section 2 together give (1).

Put
```math
\mathcal K(c)=(1+\xi)\log(1+\xi)-\xi\log\xi,\qquad
\xi=\frac{1/\sqrt{1-c^2}-1}{2}.
```
We first account for translation by a rational point of order two. Section 3 alone proves the slightly weaker bound
```math
\boxed{\log B_2(X)\le
\left(\frac32\mathcal K(1/3)+o(1)\right)\frac{\log X}{\log\log X},\qquad
\frac32\mathcal K(1/3)=0.205211653531\ldots .}
\tag{A}
```
The constant for the two ordinary divisibility sequences remains $\frac12\log(3/2)=0.20273255\ldots$, slightly smaller than the constant in (A). The argument in this section needs no separate parity analysis in the component group for points with square abscissa.

### Representing one solution by two rational points differing by a point of order two

Put $D=a^2+4N$ and $R=4\sqrt N$. For
```math
u^2=a+m-n,\qquad mn=N,\qquad u,m,n>0
```
record two points on the same elliptic curve,
```math
\begin{aligned}
E:\quad & y^2=x(x^2+4ax-16N),\quad T=(0,0),\\[0pt]
P&=(-4n,8nu),\qquad P+T=(4m,8mu).
\end{aligned}                                                   \tag{8a}
```
Direct substitution gives the first point. Addition of the point $T$ of order two is given by $(x,y)\mapsto(-16N/x,16Ny/x^2)$, so the other point also has positive ordinate. Distinct solutions have distinct first-point abscissas because $n$ determines $m$ and $u>0$. The case $u=0$ adds at most one solution. From $n\le m+a$ we get $m\ge\sqrt N-O_a(1)$ and $n\le\sqrt N+O_a(1)$.

The curve has discriminant and invariant
```math
\Delta=2^{16}N^2D,\qquad c_4=2^8(a^2+3N).
```
Taking $A=4a,B=-16N$ in $y^2=x(x^2+A x+B)$, the constant coefficient in the quadratic factor for the 2-isogenous curve is $A^2-4B=16D$. By [Cremona's formula (3.6.2) for descent by 2-isogeny](https://johncremona.github.io/book/fulltext/chapter3.pdf#page=23),
```math
\operatorname{rank}E(\mathbb Q)\le\omega(N)+\omega(D)+O(1).              \tag{8b}
```
More explicitly, the two descent images lie in the square-class groups generated by $\pm1$ and the prime factors of the respective constant coefficients. Indeed, for $p\nmid B$ any nonzero valuation of the abscissa must be even, and at $(0,0)$ one uses the square class of $B$. The descent formula expresses the rank as the sum of the base-2 logarithms of the orders of the two images minus 2, giving the bound.

### Heights

Write the abscissa of $Q$ in lowest terms as $X/Z$ and put
```math
h_R(Q)=\log\max(|X|,R|Z|),\qquad
\widehat h(Q)=\lim_{j\to\infty}4^{-j}h_R(2^jQ).
```
At infinity take $[X:Z]=[1:0]$. For a fixed curve, $h_R$ differs from the usual height of the abscissa by a bounded amount. Thus $\widehat h$ is the canonical height in the normalization without the factor of one half. The homogeneous duplication polynomials are
```math
F=(X^2+16NZ^2)^2,\qquad
G=4XZ(X^2+4aXZ-16NZ^2).
```
Put $Z'=RZ$. Then $F=(X^2+Z'^2)^2$ and $RG=4XZ'(X^2+(4a/R)XZ'-Z'^2)$. Already $F$ is at least $\max(|X|,|Z'|)^4$, and both expressions are at most $O_a(1)$ times this quantity. Reducing to lowest terms at each step and passing to the limit gives the uniform decomposition
```math
\widehat h(Q)=h_R(Q)-\sum_p\Psi_p(Q)+O_a(1),\qquad \Psi_p(Q)\ge0 .        \tag{9}
```
At each step the cancellation at $p$ amounts to $\min(v_p(F),v_p(G))\log p$. Weighting the successive amounts by $4^{-1},4^{-2},\ldots$ and adding gives $\Psi_p$. The key observation is that at **every prime** the first step alone gives
```math
\Psi_p(P)\ge\tfrac12 v_p(n)\log p,\qquad
\Psi_p(P+T)\ge\tfrac12 v_p(m)\log p .                              \tag{9a}
```
Indeed, substituting $X=-4n,Z=1$ gives $n^2\mid F,G$, and substituting $X=4m,Z=1$ likewise gives $m^2\mid F,G$.

Take $L=\log N,\ s=L/\log L,\ w=L/(\log L)^3$. At each $p\le w$ group the points $P$ by their component in the minimal model. There are at most $\max(4,v_p(\Delta))$ possible components at each prime and $\exp(o(s))$ groups in all. The difference of two points in the same group lies in the identity component at all these minimal models, so the local correction on the minimal model is zero. By [Cremona, Prickett and Siksek, equation (12) on p. 15 and the change-of-model formula on p. 16](https://johncremona.github.io/papers/CPS.pdf#page=15), if the scaling factor from the original model to the minimal model has valuation $j_p$, the excess of the original correction over the minimal one lies in $[0,2j_p\log p]$. Here $p^{4j_p}\mid c_4,\ p^{12j_p}\mid\Delta$. For fixed $a>0$ the polynomials $c_4$ and $\Delta$ in $N$ are coprime. The resultant or a Bézout identity with denominators cleared gives $\sum_p j_p\log p=O_a(1)$. Hence all small-prime corrections for a difference of points in the same group sum to at most $O_a(1)$.

### Incorporating the large-prime corrections into the distance

For sufficiently large $N$ no prime $p>w$ divides $6a$. If $p^e\parallel N$ the reduction type is $I_{2e}$, and if $p^e\parallel D$ it is $I_e$, since $c_4$ is a unit in both cases. All other large primes give good reduction. For type $I_f$ label the components consecutively by $\mathbb Z/f$ around the cycle, starting at the identity component. This labeling is additive in the component group and also works in the nonsplit case after an unramified extension. By [Cremona, Prickett and Siksek, Proposition 5(b,c)](https://johncremona.github.io/papers/CPS.pdf#page=9) and equation (12) on p. 15, the correction on component $i$ is
```math
\Psi_p(Q)=\frac{i(f-i)}{f}\log p.
```
Represent this component by the vector
```math
z_i=\sqrt{\log p}\left(\sum_{j=1}^i\mathbf e_j-
   \frac i f\sum_{j=1}^f\mathbf e_j\right),\qquad 0\le i \lt f .
```
These vectors occupy only $f-1$ dimensions, and the squared distance is exactly the local correction for the difference of the components.

Concatenate these vectors with the point in the canonical height space, writing $v(Q)$ for the result. The total dimension is at most
```math
\begin{aligned}
&\omega(N)+\omega(D)+O(1)
+\sum_{p^e\parallel N,\ p>w}(2e-1)+\sum_{p^e\parallel D,\ p>w}(e-1)\\[0pt]
&\qquad \le o(s)+\frac{\log(N^2D)}{\log w}\le(3+o(1))s .
\end{aligned}
```
At the same time, (9) gives
```math
\|v(Q_1)-v(Q_2)\|^2
=h_R(Q_1-Q_2)-\sum_{p\le w}\Psi_p(Q_1-Q_2)+O_a(1).                  \tag{10}
```

### A center supplied by the point of order two

Choose $v(T)/2$ as the center. Since $T$ has order two and $F(0,1)=(16N)^2,\ G(0,1)=0$, its double is the point at infinity and there is no further cancellation. Hence
```math
\|v(T)\|^2=\sum_{p>w}\Psi_p(T)=\tfrac12\sum_{p>w}v_p(N)\log p .
```
The Euclidean identity, (10) and (9a) now give
```math
\begin{aligned}
\|v(P)-v(T)/2\|^2
&=\tfrac12\bigl(\|v(P)\|^2+\|v(P)-v(T)\|^2\bigr)-\tfrac14\|v(T)\|^2\\[0pt]
&\le \tfrac12\bigl(\tfrac12 L+\log m\bigr)
-\tfrac14\sum_{p\le w}v_p(N)\log p-\tfrac18\sum_{p>w}v_p(N)\log p+O_a(1)\\[0pt]
&\le \tfrac18 L+\tfrac12\log m+O_a(1).
\end{aligned}                                                       \tag{11}
```
Here $h_R(P)=\tfrac12 L+O_a(1)$ and $h_R(P-T)=h_R(P+T)=\log m+O_a(1)$. Inequality (9a) more than compensates for omitting the small-prime coordinates.

For distinct points $P,P'$ in the same group we also have
```math
\begin{aligned}
x(P-P')&=
 \left(\frac{8nu+8n'u'}{4(n-n')}\right)^2+4n+4n'-4a\\[0pt]
&\ge 4u^2+4n+4n'-4a=4m+4n'
\qquad(n>n').
\end{aligned}
```
If $n<n'$, interchange the points. Subdivide further by $m$ into $O_a(\log N)$ dyadic groups $M_0\le m<2M_0$. By (10) and the bounded small-prime corrections for differences within a group,
```math
\|v(P)-v(P')\|^2\ge\log M_0-O_a(1).
```
Put $A=\log M_0\ge L/2-O_a(1)$. By (11) the squared distances from the center within the group are at most $L/8+A/2+O_a(1)$. Translate the center to the origin and add one coordinate to put the points on a common sphere. This can only increase distances. After normalization the minimum squared distance is at least
```math
\frac{A-O_a(1)}{L/8+A/2+O_a(1)}\ge\frac43-o(1).
```
Thus the cosine of the angle is at most $1/3+o(1)$. Apply the spherical code bound of [Helfgott and Venkatesh, Proposition 3.7](https://arxiv.org/pdf/math/0405180#page=12), converting to natural logarithms. The number of groups above adds only $o(s)$ to the logarithm, giving
```math
\log\big(1+\#\{(m,n,u):u^2=a+m-n,\ mn=N,\ u\ge0\}\big)
\le(3\mathcal K(1/3)+o(1))\,\frac{\log N}{\log\log N}.
```
Using $N=O(\sqrt X)$ now yields (A). The elliptic curve input here consists only of standard results on counting rational points and formulas for local heights.

## 4. Using parity to reduce the overall upper bound to the constant for the two ordinary divisibility sequences

We can sharpen the estimate for the rare cases in (6) to
```math
\boxed{\log(1+\#\text{solutions})\le(0.4053+o(1))\frac{\log N}{\log\log N}.}   \tag{B}
```
Since $0.4053<\log(3/2)$, the overall record therefore satisfies
```math
\boxed{\log B_2(X)\le
\left(\frac{\log(3/2)}2+o(1)\right)\frac{\log X}{\log\log X}.}           \tag{C}
```
We now prove this bound. The first ingredient applies the linear programming argument for spherical codes simultaneously to binary strings and to points on a sphere. Crucially, we allow an additional positive semidefinite matrix, and the bound is independent of its rank.

### A bound for mixed codes

Write
```math
H(y)=-y\log y-(1-y)\log(1-y),\qquad
\mathcal B(b)=H\left(\frac{1-\sqrt{1-b^2}}2\right).
```
Take a scale $`s_*\to\infty`$. Each codeword $i$ carries a string of $n$ signs $\pm1$ and a unit vector in $\mathbb R^r$. Let $B_{ij}$ be the inner product of the strings divided by $n$, and $S_{ij}$ the inner product of the unit vectors. Assume $`n/s_*\to k\ge0,\ r/s_*\to d>0`$. Suppose there are a positive semidefinite matrix $J$ with uniformly bounded diagonal entries and a constant $V>0$ such that, uniformly for distinct $i,j$,
```math
k B_{ij}+V S_{ij}+J_{ij}\le C+o(1).
```
If $0<b,c<1$ and $kb+Vc\ge C$, the size $A$ of the code satisfies
```math
\limsup\frac{\log A}{s_*}\le k\,\mathcal B(b)+d\,\mathcal K(c).            \tag{12}
```
When $k=0$ we can simply omit the binary strings.

**Proof.** Equip both spaces with uniform probability measure. Each has positive definite kernels $Z_j(t)$ in the inner product variable $t$, normalized by $Z_j(1)=1$. By a positive definite kernel we mean one inducing a positive semidefinite matrix on any finite set of points. These kernels satisfy
```math
tZ_j=a_j Z_{j+1}+(1-a_j)Z_{j-1},\qquad
\int Z_j(t) Z_l(t)\,d\mu=\mathbf 1_{j=l}/m_j.
```
The integral is over the second point with the first fixed. The two cases have the following parameters.

| Space | $m_j$ | $a_j$ |
|---|---|---|
| Binary strings of length $n$ | $\binom nj$ | $(n-j)/n$ |
| Unit sphere in $\mathbb R^r$ | $\binom{r+j-1}j-\binom{r+j-3}{j-2}$ | $(r+j-2)/(r+2j-2)$ |

Binomial coefficients with negative lower index are zero. For binary strings take the correlation kernel of the product of coordinates in $j$ distinct positions and average over the $\binom nj$ subsets. The three-term recurrence follows by separating positions already present from new ones. On the sphere use the normalized Gegenbauer kernel from the addition formula for spherical harmonics. See [Delsarte, Goethals and Seidel, *Spherical Codes and Designs*, Theorems 3.2 and 3.3 on p. 367](https://www.math.unipd.it/~alvise/PHD_2024/LEZIONI/SPHERE/PDF/DELSARTE%20Spherical%20codes%20and%20designs.pdf#page=5). Alternatively, derive the coefficients from orthogonality. Symmetry and degree leave only the terms one degree above and below in the recurrence. Substituting $t=1$ gives coefficient sum 1, and self-adjointness gives $1-a_j=m_{j-1}a_{j-1}/m_j$.

In the orthonormal basis $\sqrt{m_j}Z_j$ truncate the matrix of multiplication by $t$ to indices $0,\ldots,h$. The adjacent off-diagonal entries are $\sqrt{a_j(1-a_{j+1})}$. Take a nonnegative unit eigenvector $(v_j)$ for the largest eigenvalue and set
```math
g(t)=\sum_{j=0}^h v_j\sqrt{m_j}\,Z_j(t).
```
If this eigenvalue is at least $\lambda$, both $g$ and $(t-\lambda)g$ are positive definite kernels. In the latter, all coefficients within the truncation are nonnegative. Only degree $h+1$ lies beyond it, also with nonnegative coefficient. Moreover, $g(1)^2\le\sum_{j\le h}m_j$, and $g(t)^2-1$ is positive definite. To see the last assertion, write $g(x,y)=\langle F(x),F(y)\rangle$. The inner product of $F(x)^{\otimes2}$ with the mean vector $\int F(y)^{\otimes2}d\mu(y)$ is identically $\int g(x,y)^2d\mu(y)=1$. Thus the mean vector is a unit vector, and we may remove the projection onto it.

For binary strings take $h/n\to \tau<1/2$ and for the sphere take $h/r\to\sigma>0$. Evaluating the Rayleigh quotient with the last $\lfloor\sqrt h\rfloor$ coordinates equal and all others zero gives respective lower bounds for the largest eigenvalues of
```math
2\sqrt{\tau(1-\tau)}-o(1),\qquad
\frac{2\sqrt{\sigma(1+\sigma)}}{1+2\sigma}-o(1).
```
Thus taking $\tau,\sigma$ slightly above $(1-\sqrt{1-b^2})/2$ and $(1/\sqrt{1-c^2}-1)/2$, respectively, gives the two kernels $g_B,g_S$ with $\lambda=b,c$.

First suppose $kb+Vc>C$. Put $G_{ij}=g_B(B_{ij})g_S(S_{ij})$ and consider the matrix
```math
M_{ij}=(kB_{ij}+VS_{ij}+J_{ij}-C-\varepsilon)G_{ij}^2
```
where $0<2\varepsilon<kb+Vc-C$. Entrywise products of positive semidefinite matrices remain positive semidefinite. Together with the positive definiteness of $(t-\lambda)g$ established above, this implies that $M-\varepsilon\mathbf 1\mathbf 1^{\mathsf T}$ is positive semidefinite. We may subtract the constant 1 from the kernel $G_{ij}^2$ since both factors $g^2$ have this property. All off-diagonal entries are nonpositive, so
```math
\varepsilon A^2\le\sum_{i,j}M_{ij}
\ll A\left(\sum_{j\le h_B}m_{B,j}\right)
       \left(\sum_{j\le h_S}m_{S,j}\right).
```
Taking logarithms, using the binomial entropy bound and decreasing the two truncation ratios to their thresholds proves (12). Equality follows by continuity.

### Which coordinates to retain as a binary string

Use the notation of Section 3 but take $`s_*=L/\log w=(1+o(1))s`$, so that every large prime satisfies
```math
x_p=\frac{\log p}{L}\ \ge\ \frac1{s_*}.
```
Within the largest group from Section 3, determined by the small-prime components and the size of $m$, put $\theta=\log M_0/L\ge1/2-o(1)$. Divide $v(P)-v(T)/2$ by $\sqrt{L/8}$ and add one coordinate to put the vectors on a common sphere. By (11) and the subsequent distance bound we may give all vectors squared norm $1+4\theta+o(1)$, with inner products of distinct vectors at most
```math
1+4\theta-4\theta+o(1)=1+o(1).
```
All the parameters below are bounded. Start with any subsequence approaching the limit superior and pass successively to convergent subsequences. For brevity we write proportions and normalized quantities directly as their limits.

Write $1-\delta$ for the sum of the exponents for $p>w,\ p^e\parallel N$ divided by $`s_*`$, with $`\delta\ge0`$. Select $`k s_*+o(s_*)`$ primes of exponent one, taking as many as possible subject to the cap $`k=0.56`$. Select all primes of higher multiplicity. Write $`q`$ for their number divided by $`s_*`$, with odd and even exponents contributing $q_o,q_e$, respectively. The same definitions apply if the selected proportion of primes of exponent one is zero or if either class of repeated primes is empty.

In the $2e-1$-dimensional space for $I_{2e}$ take the unit direction
```math
(1,-1,1,-1,\ldots,1,-1)/\sqrt{2e}.
```
The point $T$ lies on component $e$ because only that component gives $\Psi_p(T)=e\log p/2$. Thus after normalization and translation the coordinate in this direction of a point on component $j$ is exactly
```math
2\sqrt{x_p/e}\left([j\text{ odd}]-\tfrac12[e\text{ odd}]\right).
```
For each selected prime remove this direction from the remaining spherical space. Using the actual multiplicities in the dimension bound of Section 3, the remaining dimension divided by $`s_*`$ is at most
```math
d=3-2\delta-k-q.
```
Here the large primes from $N$ contribute at most $2(1-\delta)$ and those from $D$ at most 1. Finally subtract the number of coordinates removed. Padding with zeros to this dimension is allowed.

- Each selected prime of exponent one gives a coordinate $\pm\sqrt{x_p}$. Retain first the Gram matrix of the signs scaled to $`\pm1/\sqrt{s_*}`$, giving exactly $`kB_{ij}`$ in (12). The remainder is positive semidefinite with diagonal entries $`b_0=\sum_{\mathrm{selected\ single}}(x_p-1/s_*)`$.
- For odd exponents $e\ge3$ retain the coordinates only through a positive semidefinite matrix with diagonal entries $W_o=\sum_{\mathrm{odd\ repeated}}x_p/e$.
- For even exponents the coordinates are $0$ or $2\sqrt{x_p/e}$. Write $m_0=\sum_{\mathrm{even\ repeated}}4x_p/e$ and let $z$ be the squared norm of a point in this block divided by $m_0$, taking zero if $m_0=0$. Subdivide according to $z\in[0,1]$ into $\lceil L\rceil$ equal subintervals. This increases the number of groups by a factor of only $`\exp(o(s_*))`$. The diagonal entry for this block is $m_0z$, and the projection on direction $`(2\sqrt{x_p/e})_p/\sqrt{m_0}`$ is $\sqrt{m_0}z$. Separating this projection gives a constant inner product $\alpha=m_0z^2$ with uniform error $o(1)$ and leaves a positive semidefinite remainder. If $m_0$ tends to zero, all inner products in the block tend to zero.

Put $U=b_0+W_o+m_0z$. The squared norm in the spherical part outside these blocks is
```math
V=1+4\theta-k-U\ge3-k-U\ge2,
```
since $k+U\le\sum_{p^e\parallel N,\ p>w} e x_p\le1$. Normalize the spherical part separately and apply (12) with $C=1-\alpha,\ b=2/5$. We may take
```math
c_0=\frac{1-(2/5)k}{3-k},\qquad
c=\max\left(c_0,\frac{1-(2/5)k-\alpha}{3-k-U}\right).
```
Thus the logarithm of the size of the current group divided by $`s_*`$ is at most
```math
k\,\mathcal B(2/5)+d\,\mathcal K(c).
\tag{13}
```

### Controlling the effect of unequal prime weights

Denote the sums $`\sum e(x_p-1/s_*)`$ over repeated primes of odd and even exponents by $\delta_o,\delta_e$, respectively. Then
```math
b_0+\delta_o+\delta_e\le\delta,\qquad
W_o\le q_o/3+\delta_o/9,\qquad m_0\le 2q_e+\delta_e .
```
These inequalities use $\sum e x_p\le1$, the bound $e\ge3$ for odd repeated exponents and $e\ge2$ for even ones, respectively. From $\max_{z}(2z-3z^2)=1/3$ and $\max_z(z/3-z^2)=1/36$ we obtain
```math
2U-3\alpha\le 2\delta+q,\qquad
U/3-\alpha\le\delta/3+q/9.                                          \tag{14}
```

Put $\Delta_c=c-c_0$. Here $0.318<c_0\le1/3,\ c\le1/2$. If $\Delta_c>0$, then
```math
(3-k-U)\Delta_c=c_0U-\alpha,\qquad
\frac{d}{3-k-U}\le 1-3\Delta_c .
```
The second inequality is equivalent to $2\delta+q\ge (1+3c_0)U-3\alpha$ and follows from (14). Only rough numerical estimates are needed,
```math
0<\mathcal K'(c_0)<0.702,\qquad 0<\mathcal K''(x)<4\quad
(0.318\le x\le1/2).
```
Indeed, putting $t=\sqrt{1-x^2}$ gives
```math
\mathcal K'(x)=x\operatorname{arctanh}(t)/t^3,\qquad
\mathcal K''(x)=(1+2x^2)\operatorname{arctanh}(t)/t^5-1/t^4.
```
Positivity follows from $\operatorname{arctanh}(t)>t$. For the upper bound use endpoint estimates on $x\le0.4$ and $x\ge0.4$ separately. The resulting bounds are less than $2.700$ and $3.825$, respectively. Hence
```math
\begin{aligned}
d(\mathcal K(c)-\mathcal K(c_0))
&\le d\Delta_c(0.702+2\Delta_c)\\[0pt]
&\le (c_0 U-\alpha)_+(1-3\Delta_c)(0.702+2\Delta_c)\\[0pt]
&\le 0.702(\delta/3+q/9).
\end{aligned}
```
This also holds for $\Delta_c=0$. On the other hand $\mathcal K(c_0)\ge\mathcal K(0.776/2.44)>0.126$. Consequently (13) is at most
```math
F(k)-0.048q,\qquad
F(k)=k\mathcal B(2/5)+(3-k)\mathcal K\left(\frac{1-(2/5)k}{3-k}\right).
```
where we have discarded an additional saving of $(2\cdot0.126-0.702/3)\delta$. Since $\mathcal K''>0$, the function $F$ is convex. Direct differentiation gives $`F''(k)=0.04\,\mathcal K''(c_0)/(3-k)^3`$. Its endpoint values are
```math
F(0)=0.410423307062\ldots,\quad F(0.56)=0.405225968873\ldots .
```
Thus $F(k)\le0.410424-0.00925k$. If $k=0.56$ the right endpoint value alone is below $0.4053$.

If $k<0.56$, all large primes of exponent one have been selected. Each solution is determined by $n\mid N$, so the divisor bound also applies. The small-prime part has $`\exp(o(s_*))`$ divisors. For the remaining repeated primes use
```math
\log(e+1)\le \log64-63/64+e/64
```
(the tangent at $`e=63`$). The logarithm of the number of solutions divided by $`s_*`$ is then at most
```math
\frac1{64}+(\log2-1/64)k+(\log64-63/64)q .
```
If this bound is at most $0.4053$, we are done. Otherwise
```math
0.00925k+0.048q\ \ge
\ \frac{0.00925}{\log2-1/64}\,(0.4053-1/64)>0.00532.
```
In that case (13) is at most $0.410424-0.00532<0.4053$. All subdivisions together introduce only a factor with logarithm $`o(s_*)`$. Since $`s_*=(1+o(1))s`$, this proves (B) and (C).

Rational interval arithmetic suffices to check the numerical inequalities. Bisect the square roots to precision $10^{-14}$. First divide each logarithm's argument by an appropriate power of 2 to place it in $[1,2]$, then use $\log x=2\sum_{j\ge0}v^{2j+1}/(2j+1)$ with $v=(x-1)/(x+1)$. The tail after $j=18$ is at most $2\cdot3^{-39}/(39(1-1/9))$, sufficient to verify the stated comparisons.

**Along records for at most three distinct positive values, the count for at most two tends to infinity.** Let $M$ run through the successive targets setting records under the restriction to at most three distinct positive values. All sufficiently large such targets satisfy $K_2(M)\ge(\log M)^{\sqrt{\mathrm e}-\epsilon}$. This bound does not imply simultaneous records under the restriction to at most two distinct positive values. See [records for at most three distinct positive values and divisibility conditions](three-values-records-and-neighboring-counts.md).

## 5. The gap between the bounds

**The following argument is heuristic.** The [discussion of consecutive smooth numbers by Konyagin and Soundararajan](https://arxiv.org/pdf/math/0604453#page=2) suggests that if smoothness at consecutive integers is close enough to independent, one might find an integer $H$ divisible by many numbers $b(b-1)$, with the count reaching $\exp((\log H)^{1/2-o(1)})$. A construction at every sufficiently large scale would improve the exponent in the lower bound of (1) to $1/2$ and the exponent on the right of (2) to $2$. Both improvements depend on distributional properties unproved here. Even a resolution of the record problem for consecutive divisors would still leave the rare cases of (6) to be controlled separately, so it would not determine the exact exponent for the overall record.
