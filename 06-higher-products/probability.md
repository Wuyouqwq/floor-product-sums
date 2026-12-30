# Which IID law maximizes a tail probability?

[Higher products](README.md) · [Infinitely divisible laws](limits.md) · [Power moments](moments.md) · [Returns of full stars](stars.md)

Draw twice from a real distribution of mean zero and variance one. How often can the sum reach $`\sqrt2`$? Give the value $`1/\sqrt2`$ probability $`2/3`$ and the value $`-\sqrt2`$ probability $`1/3`$. The mean and variance are as required. Two positive draws land exactly on the threshold, so this law scores $`4/9`$. That is the maximum.

As the threshold rises, the best way to reach it changes. Eventually a single large positive draw should suffice, even when all other draws take the smaller value. The theorem below locates the switch and gives every equality case. The proof also explains why searching over Bernoulli laws alone would leave a substantial gap.

## 1. One threshold

Let $`k\ge2`$ be an integer and $`C\gt0`$. The variables $`Z_1,\ldots,Z_k`$ are independent with a common law $`\mu`$ on the real line, mean zero and variance one. Write

```math
Y=\frac{Z_1+\cdots+Z_k}{\sqrt{k}},
\qquad
a_k(C)=\frac{2}{2+C+\sqrt{C^2+4C(1-1/k)}}.
```

**Theorem 1.** Over all such laws,

```math
\begin{aligned}
P_k(C)&=\max_\mu\Pr(Y\ge\sqrt C)=\max\{p_-,p_+\},\\
p_-&=(1+C/k)^{-k},
&p_+&=1-(1-a_k(C)/k)^k .
\end{aligned}
```

For a Bernoulli variable $`B_q`$ with success probability $`q`$, put $`V_q=(B_q-q)/\sqrt{q(1-q)}`$. The two laws are

```math
Z^-=-V_{C/(k+C)},\qquad Z^+=V_{a_k(C)/k}.
```

There is one positive crossing $`C_k`$ of the two scores. Below it the unique maximizing law is that of $`Z^-`$. Above it the unique maximizing law is that of $`Z^+`$. At the crossing exactly these two laws maximize the probability.

To check both constructions, put $`c=C/k`$, $`X=\sqrt c\,Z`$, $`S_j=\sum_{i=1}^j X_i`$. Now $`\mathbb EX=0`$, $`\mathbb EX^2=c`$ and success means $`S_k\ge C`$. Write

```math
a=a_k(C)=\frac1{1+T},\quad r=\frac ak=\frac{c}{T^2+c},\quad
C=\frac{(1-a)^2}{a(1-a/k)}=\frac{T^2}{1+T-1/k}.
```

The negative Bernoulli law has values $`-1,c`$ in this scale. Its maximum sum is exactly $`C`$, attained with no Bernoulli successes. The positive Bernoulli law has values $`-c/T,T`$, the latter with probability $`r`$. One Bernoulli success gives $`T-(k-1)c/T=C`$. Both constructions use equality at the threshold.

**The crossing.** Put $`z=1/k`$. Then $`1+c=(1+z(T-1))/(1-za)`$ and

```math
\frac{d}{dT}\log\frac{p_+}{p_-}
=\frac1{1+z(T-1)}-\frac{a^2}{(1-za)p_+}.
```

Its sign is that of $`p_+/a-a(1+c)`$. The first term increases strictly with $`T`$ by strict concavity of $`p_+`$ in $`a`$ and its value zero at $`a=0`$. The second term decreases strictly. The ratio starts below one and tends to infinity, proving uniqueness.

The crossings decrease strictly to $`C_*=1.22596900235\ldots`$, where $`C_*=(1-M)^2/M`$ and $`e^{-C_*}+e^{-M}=1`$ for $`0\lt M\lt1`$. In fact, for fixed $`C\ge1.2`$ and continuous $`0\lt z\le1/3`$, the logarithmic derivatives with respect to $`z`$ of $`p_-`$ and $`p_+`$ are respectively above and below $`0.45`$. Comparing ratios at successive crossings gives the assertion for $`k\ge3`$, and $`C_3\lt1.5\lt C_2`$. See [the derivative bounds and first correction, §5](zh/proofs/iid_binomial.md).

## 2. A direct proof for two draws

Set $`h=\sqrt{C/2}`$, $`\rho=h/\sqrt{1+h^2}`$ and $`W=(Z-h)/\sqrt{1+h^2}`$. Then $`\mathbb EW=-\rho`$, $`\mathbb EW^2=1`$, and failure means $`W_1+W_2\lt0`$.

Rank draws by decreasing absolute value, putting nonnegative values first in a tie. Randomize uniformly within each atom. This gives a uniform rank $`U\in[0,1]`$, with $`|W|=f(U)`$ for a nonnegative nonincreasing function $`f`$ of unit $`L^2`$ norm. Write $`s(u)=2\Pr(W\lt0\mid U=u)-1`$. The earlier draw decides the sign, including the rule for equality. Hence

```math
\int_0^1 fs=\rho,\qquad Q=\Pr(W_1+W_2\lt0)=\int_0^1(1-u)(1+s(u))\,du .
```

Project $`s`$ in $`L^2`$ onto the closed convex cone of nonnegative nonincreasing functions. Call the projection $`d`$, put $`z=d^2`$, and let $`\delta=\int z`$. Truncation gives $`d\le1`$. The projection inequality gives $`\rho\le\int fd\le\sqrt\delta`$. Further, $`D(u)=\int_0^u(s-d)\le0`$ and $`\int(s-d)d=0`$. Integrating over the level sets of $`d`$ shows that $`D`$ vanishes at both ends of each positive plateau. Off these plateaus where $`d\gt0`$, it vanishes almost everywhere, so $`s=d`$ there almost everywhere.

On a plateau of width $`w`$ and height $`d=\beta\gt0`$, the negative mass is $`w(1+\beta)/2`$. Placing it as far right as possible minimizes its contribution to $`Q`$. Discarding the nonnegative contribution where $`d=0`$ gives

```math
Q\ge\mathcal Q(z)=
\int_{\{z>0\}}(1-u)(1+\sqrt z)\,du
-\frac14\sum_{b>0}(1-b)|\{z=b\}|^2 .
```

Here the sum runs over levels of positive length. Regard $`z`$ as the survival function of a random length in $`[0,1]`$ of mean $`\delta`$. Decompose that law into laws on at most two points with the same mean. Explicitly, pair lengths $`l\lt\delta\lt t`$ with mixing measure $`(t-l)\,d\mu_-(l)d\mu_+(t)/J`$, where $`\mu_-,\mu_+`$ are the restrictions below and above the mean and $`J=\int(\delta-l)d\mu_-(l)`$. Give the pair its unique probabilities of mean $`\delta`$ and retain any atom at the mean. If $`J=0`$, the length is constant.

Each component survival function $`Z_0`$ has at most three levels $`1,\beta^2,0`$, and $`z=\mathbb EZ_0`$. In fact

```math
\mathcal Q(z)\ge\mathbb E\mathcal Q(Z_0)
+\frac18\int_0^1(1-u)\operatorname{Var}(Z_0(u))\,du .
```

To see this, freeze the plateaus of $`z`$. Each component is almost surely constant on each such interval by monotonicity. With intervals fixed, the deduction is affine and $`\sqrt x+x^2/8`$ is concave on $`[0,1]`$. Merging plateaus can only increase the deduction. Dropping an interval of width $`w`$ that becomes zero removes at least $`w^2/2`$ from the integral and at most $`w^2/4`$ from the deduction.

For widths $`l,w,t`$ in that order, $`l+\beta^2w=\delta`$, $`l+w+t=1`$, and for $`0\lt\beta\lt1`$

```math
\mathcal Q(Z_0)=2l-l^2+(1+\beta)wt+\tfrac14(1+\beta)^2 w^2.
```

At fixed $`\delta,\beta`$ this quadratic in $`w`$ has positive initial slope for $`\delta\lt1`$. Its minimum is at an endpoint. For $`w=0`$ it gives $`2\delta-\delta^2`$. For $`t=0`$ the derivative of the success bound with respect to $`\beta`$ has the sign of $`\beta^2+4\beta-1`$. For $`l=0`$ the derivative of the failure bound has the sign of

```math
\delta-\frac{2\beta^2(2+\beta)}{6+3\beta-\beta^2}.
```

The fraction increases. Thus both comparisons reduce to endpoints, yielding

```math
Q\ge\min\{2\delta-\delta^2,(1+\sqrt\delta)^2/4\}
\ge\min\{2\rho^2-\rho^4,(1+\rho)^2/4\}.
```

Equality forces $`\delta=\rho^2`$, $`f=d/\rho`$, and by the variance term a single shape even at a tie. The two shapes are $`z=\mathbf1_{[0,\delta)}`$ and $`z\equiv\delta`$. They give respectively $`W\in\{-1/\rho,0\}`$ and $`W\in\{-1,1\}`$ with probabilities fixed by the mean. Transforming back gives Theorem 1. Equating the scores gives $`4\rho^3+4\rho^2-3\rho-1=0`$ and $`C_2=1.6420624812\ldots`$. See [the full projection argument, §§1–5](zh/proofs/iid_pair.md).

## 3. Arbitrary support and the largest possible value

Take $`k\ge3`$ and return to the scale $`X=\sqrt c\,Z`$. We will reduce the whole problem to the single value $`C_k`$. Two features of an optimizer make the reduction possible.

### A quadratic bound with equality on the support

A maximizing sequence of standardized laws has a weakly convergent subsequence by the variance bound. Its limit retains mean zero and has variance at most one. The product laws converge weakly, and success is a closed event, so the limit scores at least the upper limit of the scores. Variance zero is impossible since $`C\gt0`$ and $`p_-\gt0`$. Scaling up to unit variance preserves every success. This proves attainment and, by allowing the thresholds to converge too, upper semicontinuity of $`P_k`$.

Let $`\mu`$ now denote an optimizing law of $`X`$, with score $`p`$. Set $`D(x)=x(2+x)`$ and $`F(x)=\Pr(S_{k-1}\ge C-x)`$. There exists $`h\gt0`$ with

```math
F(x)\le p[1+h(D(x)-c)]\quad(x\in\mathbb R),
\qquad \text{with equality on }\operatorname{supp}\mu . \tag{1}
```

Indeed, mix $`\mu`$ with any law $`\nu`$ of finite second moment in proportion $`\epsilon`$. Keep the threshold fixed. The derivative of the score is $`k(\int F\,d\nu-p)`$. If the new mean and variance are $`b_\epsilon,V_\epsilon`$, the equivalent parameter after standardization is $`k c_\epsilon`$, where

```math
c_\epsilon=(c-b_\epsilon)^2/V_\epsilon,\qquad
c'_0=c-\int D\,d\nu .
```

Thus $`\int F\,d\nu\le p`$ when $`\int D\,d\nu\lt c`$, since the equivalent threshold increases. The same holds at equality by mixing in a vanishing mass at $`-1`$. Pairing points on opposite sides of $`D=c`$ orders the slopes $`(F-p)/(D-c)`$, with every slope for $`D\gt c`$ bounded above by every slope for $`D\lt c`$. Take $`ph`$ to be the supremum of the former. It is positive since $`F(+\infty)=1\gt p`$, and finite by comparison with $`-1`$. Equal integrals and upper semicontinuity of $`F`$ give contact on the entire support.

At $`-1`$ the quadratic must be nonnegative, so $`h\le1/(1+c)`$. No point below $`-1`$ can be a contact point since $`F`$ is nondecreasing and the quadratic decreases there. Since $`F\le1`$, the support has a finite maximum $`A`$. In particular we can now use exponential tilts and third moments.

### Removing the largest quantiles

Assume $`T\ge\sqrt2`$ and $`p\ge p_+`$. We claim that

```math
A\le T,\qquad h\ge h_+=\frac{1-p_+}{p_+[D(T)-c]}, \tag{2}
```

with either equality forcing the positive Bernoulli law. Write $`\tau=\mathbb E X^3/c`$ and $`I=\mathbb E(S_k-C)_+`$. Contact in (1) and a bound on the third moment give

```math
1+\frac{I}{Cp}=h(2+\tau),\qquad
\tau\le A-c/A .
```

For the identity, take expectations in (1) after multiplying by $`X`$ on the support and use symmetry. The inequality follows by expanding $`\mathbb E[(A-X)(X+c/A)^2]\ge0`$. Equality confines the support to the two roots.

Write $`x(s)`$ for the decreasing quantile function of $`X`$. Sample independently from its restriction to $`[s,1]`$ with uniform ranks there. Call the new score and expected excess $`p(s),I(s)`$. For $`0\le s\le r`$,

```math
p(s)\ge1-\frac{1-p}{(1-s)^k}\ge\frac p{p_+}w(s),
\qquad w(s)=1-\frac{1-p_+}{(1-s)^k}.
```

The first bound counts failures with every rank retained. Differentiate the integral for $`I(s)`$ over $`[s,1]^k`$ one face at a time. Replacing the first draw by $`x(s)`$ preserves all successes. By symmetry the expectation of the original first draw times the success indicator was $`(Cp(s)+I(s))/k`$. This gives $`-[(1-s)I(s)]'\ge k(x(s)-c)p(s)`$ almost everywhere. The integral is absolutely continuous even for atomic laws. Integrate until $`r`$ or until $`x(s)`$ falls below $`c`$, whichever comes first. Then

```math
I\ge k\frac p{p_+}\int_0^r (x(s)-c)_+w(s)\,ds .
```

Put $`B=\max(A,T)`$, $`b_0=\int_0^r w`$ and $`\kappa=(T^2+c)/(B^2+c)`$. The probability measure

```math
d\xi(s)=\frac{(x(s)+c/B)^2}{c+c^2/B^2}\,ds
```

has density at most $`(B^2+c)/c`$. On every initial interval the mass under $`w/b_0`$ on $`[0,r]`$ dominates the uniform mass on $`[0,r]`$, which dominates $`\kappa\xi`$ since $`r=c/(T^2+c)`$. Apply this to the decreasing function $`(x-c)_+`$, then bound it below by $`x-c`$ under $`\xi`$. This gives

```math
h\ge \frac{1+\gamma[(\tau+2c/B)/(1+c/B^2)-c]}{2+\tau},
\qquad \gamma=\frac{b_0\kappa}{cp_+}<\frac1{B^2+c}.
```

The fraction decreases strictly in $`\tau`$ since $`B^2\ge2`$. Substituting $`\tau\le B-c/B`$ gives

```math
h[D(B)-c]\ge B+\frac{b_0(T^2+c)}{cp_+}\frac{B(B-c)}{B^2+c}.
```

The right side increases strictly for $`B\ge T`$. At $`B=T`$ it equals $`(1-p_+)/p_+`$ by substitution of $`b_0=r-[(1-r)-(1-r)^k]/(k-1)`$. If $`A\ge T`$, contact at $`A`$ bounds the left side above by $`(1-p)/p\le(1-p_+)/p_+`$. This proves (2), including rigidity from the third moment equality. See [the quantile argument, §§2–3](zh/proofs/iid_small.md).

## 4. Why the crossing suffices

Suppose for now that $`P_k(C_k)=p_-=p_+`$. On the left, for $`c\lt c'`$ replace a draw by $`-1`$ independently with probability $`\epsilon=(c'-c)/(1+c')`$. If the result is $`W`$, then $`(W+\epsilon)/(1-\epsilon)`$ has mean zero and variance $`c'`$. Every previous success survives if no replacement occurs. Hence $`P_k(kc)(1+c)^k`$ is nondecreasing, and equals one up to the crossing.

At any interior point on the left, differentiating the mixed score times $`(1+c_\epsilon)^k`$ gives (1) with $`h=1/(1+c)`$. Set $`W=(1+X)/(1+c)`$, $`v=1/(1+c)`$. Then $`W\ge0`$ and $`\mathbb EW=\mathbb EW^2=v`$. Conditional on success, each marginal has density $`W^2/v`$ relative to its original law by (1). Jensen's inequality gives

```math
v^k=\mathbb E\prod_i W_i^2
\ge p\exp\left(\frac{2k}{v}\mathbb E[W^2\log W]\right)\ge p .
```

The last step uses $`w^2\log w\ge w^2-w`$, extended to zero. Equality requires $`W\in\{0,1\}`$, as desired.

On the right, $`(1-P_k)/(1-p_+)`$ is lower semicontinuous, at most one, and tends to one by the one-sided variance bound $`P_k(C)\le1/(1+C)`$. A dip below one would therefore give an interior minimum. At such a minimum differentiate the logarithm of the same ratio for the mixed score and its equivalent parameter. Using $`dc/dr=-[D(T)-c]/(1-r)`$ gives (1) with

```math
h=\frac{1-p}{p[D(T)-c]}\le h_+ .
```

At the crossing $`T\gt1.8785`$ by [the explicit parameter bounds, §6.1](zh/proofs/iid_high.md), so (2) applies everywhere to its right. It forces the positive law and rules out a dip. Now every interior point is a minimum, and the same argument proves uniqueness. The [full propagation proof, §4](zh/proofs/iid_small.md) never differentiates the optimum itself.

## 5. The two estimates at the crossing

Fix $`C=C_k`$ and write $`p_*=p_-=p_+`$. We have $`p\ge p_*`$, (1) and (2). Split at $`A_0=0.4+1.4c`$. The following arguments use the analytic estimates in the linked Chinese proofs. In those proofs $`n`$ denotes our $`k`$.

**When $`A\le A_0`$**, put $`q=1/(1+c)`$, $`a_0=cq`$, $`U=q(X-c)`$, $`H=h/q`$, $`R=(1+c)^k-1`$. Then $`-1\le U\le2/5`$, $`\mathbb EU=-a_0`$, $`\mathbb EU^2=a_0`$, and success means a nonnegative sum. The law weighted by $`(1+U)/q`$ has mean zero. Denote its variance divided by $`a_0`$ by $`\delta`$. If $`\delta=0`$, the original support lies in $`\{-1,0\}`$ in this scale and the negative law follows.

Suppose $`\delta\gt0`$. Tilt each draw by $`e^{sU}/M(s)`$, with $`M(s)=\mathbb E e^{sU}`$. The derivative of the success probability is a sum of covariances. Subtracting two independent draws $`x\gt y`$ in one coordinate leaves only the event that the remaining sum lies in $`[-x,-y)`$. Its untilted probability is exactly $`pH(x-y)(2+x+y)/q`$ by (1). On that event the exponential weight for the remaining sum plus both draws is bounded below by $`e^{sy}`$ for $`s\ge0`$ and above by it for $`s\le0`$.

Integrating the two bounds and subtracting the negative law's contribution gives, with $`\alpha=q(0.52-0.4c)`$,

```math
\begin{aligned}
1/H-1&\le k a_0\delta\int_0^\infty M(-s)^{-k}\,ds,\\
R(1/H-1)&\ge k a_0\delta\int_0^{5/2}e^{-s}(1+\alpha s)M(s)^{-k-1}\,ds .
\end{aligned}
```

The second inequality includes a kernel estimate. [The tilt identities, §§2–3](zh/proofs/iid_low.md) reduce the kernel to a convex combination of two explicit lower bounds. [The analytic estimates, §§8–9](zh/proofs/iid_tilt.md) give the displayed weight up to $`5/2`$ and a nonnegative integral thereafter.

To compare both integrals, use the two-point law with the same first two moments as $`U`$ and upper endpoint $`2/5`$. Its lower point is $`-c/(2/7+c)`$. Quadratic interpolation tangent there and exact at the upper point increases $`M(s)`$ and decreases $`M(-s)`$ for $`s\ge0`$, by the sign of the third derivative. Even after this replacement the second integral exceeds $`1.44+0.735c`$ and the first multiplied by $`R`$ is smaller. [The comparison, §§10–11](zh/proofs/iid_tilt.md) uses a series bound on the negative side and Jensen's inequality on the positive side. The final two polynomial signs follow from positive coefficients after substituting $`c=w/(2+2w)`$. This contradiction forces $`\delta=0`$.

**When $`A\ge A_0`$**, write $`b=c/T`$, $`Q=D(T)-c`$, $`\theta=1-h_+/h`$ and
$`\Delta=T-b-\tau=\mathbb E[(T-X)(X+b)^2]/c`$. On $`x\gt y`$, use the probability measure $`(x-y)^2\,d\mu(x)d\mu(y)/c`$ and denote its averages by angle brackets. The [reverse tilt estimates, §§1, 2.4, 3–5 and 7](zh/proofs/iid_tilt.md) give

```math
\langle D(y)\rangle\ge D(-b)-K\Delta,\qquad
\Delta\le K_\theta\theta,\qquad
K=(\sqrt{T+2-b}-\sqrt T)^2.
```

Here $`K_\theta`$ is the explicit coefficient at the start of [§5 of the upper range proof](zh/proofs/iid_high.md). The first bound comes from minimizing a concave integral functional with two fixed moments. Perturbing four disjoint pieces reduces a minimizer to at most three atoms, and moving the middle atom gives a concave function minimized at an endpoint. The second bound integrates the derivative under a negative exponential tilt, using the first to control the smaller of two draws.

Put $`V=S_k-C`$, $`J=\mathbb E V_+^2`$. For $`z\gt0`$ one has

```math
\begin{aligned}
J+CI&\ge Cp\{1+h[D(-b)-c-K\Delta]\},\\
\mathbb E[(V+z)^2\mathbf1_{\{V<0\}}]
&\ge ph[D(A)-c]\,(z-A-c/A)_+^2 .
\end{aligned}
```

For the first inequality symmetrize the covariance of $`X`$ with $`u\mapsto\mathbb E(S_{k-1}+u-C)_+`$ evaluated at $`X`$. Its secant slope from $`y`$ to $`x`$ is at least $`F(y)`$. For the second count failures that become successes on replacing the last draw by $`A`$. Their weights are proportional to $`D(A)-D(X)`$, under which the mean of $`X`$ is at least $`-c/A`$ by the third moment bound. Apply Jensen's inequality.

Choose $`w=0.782+0.7c`$ and $`z=T+b+w`$. The [two scalar inequalities, §§3 and 6](zh/proofs/iid_high.md) give

```math
\begin{aligned}
[D(A)-c]\,(z-A-c/A)^2 &\ge Qw^2,\qquad z>A+c/A,\\
g&=Qw^2/C+D(-b)-c\\
&\quad +(2z-C)(2+T-b-K_\theta)-K_\theta K>0 .
\end{aligned}
```

The first follows by log concavity between $`A_0`$ and $`T`$ once the endpoints are checked. The second uses polynomial bounds on $`0\lt c\lt1/2`$. Now expand $`\mathbb E(V+z)^2=C+(z-C)^2`$ over successes and failures. Inserting the last bounds and the identity for $`I`$ gives

```math
C+(z-C)^2\ge p\left[\frac{C+(z-C)^2}{p_*}+Ch\theta g\right].
```

The constant term is exact because the positive law attains all bounds at $`h=h_+,\Delta=0`$. As $`p\ge p_*`$, this forces $`\theta=0`$, giving the positive law by (2). Both ranges include their common boundary. This proves Theorem 1.

## 6. Several thresholds with a fixed average

Now choose real thresholds $`s_1\ge\cdots\ge s_m`$ with $`\sum_i s_i=m\sqrt C`$. Compare the same standardized sum $`Y`$ with every threshold. We maximize the expected number passed. Linearity of expectation gives the same answer if one draws a fresh sample at each threshold from the same law.

**Theorem 2.** For $`k\ge2`$, $`m\ge1`$, $`C\gt0`$, set $`u=mC`$, $`\theta=a_{mk}(u)`$, $`\lambda=\theta/m`$ and $`R=1-\lambda/k`$. Then

```math
U_{k,m}(C)=\max_{\mu,\,\sum_i s_i=m\sqrt C}
\sum_i\Pr(Y\ge s_i)
=\max\{m(1+C/k)^{-k},\ m-R^k\}.
```

The following are all optimizers up to permutation, each available precisely when its score is maximal.

* **Equal thresholds.** Use $`Z^-`$ from Theorem 1 and set every threshold to $`\sqrt C`$.
* **One difficult threshold.** Use $`V_{\lambda/k}`$. Multiply $`Y`$ and all thresholds by $`\sqrt{\lambda R}`$. In this scale the sum is $`\operatorname{Bin}(k,\lambda/k)-\lambda`$ and the thresholds are $`1-\lambda,-\lambda,\ldots,-\lambda`$. Only the highest can fail.

Indeed $`u=(1-\theta)^2/(\theta R)`$, so the scaled thresholds sum to $`1-\theta`$ as required. For instance, with $`k=m=2`$ and $`C=1`$, the two expected counts are $`8/9`$ and $`1.1347469\ldots`$. The latter guarantees one pass.

For $`m=1`$ this is Theorem 1. For $`m\ge2`$ compare the losses
$`A=m[1-(1+u/(mk))^{-k}]`$ and $`B=R^k`$. For $`u\le1/2`$ we have $`A\le u\lt B`$, while for $`u\ge2`$ we have $`A\ge mu/(m+u)\ge1\gt B`$. On the intervening interval $`A'\gt B'`$ by differentiating the formula for $`\theta`$, as detailed in [the two-threshold proof, §1](zh/proofs/iid_two_focus.md) and [the many-threshold proof, §1](zh/proofs/iid_multiple.md). Thus there is one crossing, with equal thresholds winning first.

### When failures are spread across thresholds

Put $`q_i=\Pr(Y\lt s_i)`$, $`L=\sum q_i`$, $`P=1-q_1`$. It suffices to consider $`L\le\min(A,B)\lt1`$. For $`m\ge3`$ first suppose $`P\gt1/m`$. [The layer estimate, §2.1](zh/proofs/iid_multiple.md) gives $`q_m\ge u/(m+u)`$. It conditions on the number $`J`$ of failures. If $`h_j`$ is the drop in conditional mean from $`J=j-1`$ to $`J=j`$, carrying the previous mean across empty layers, then

```math
m\sqrt C\le\sum_{j=1}^m (mq_j-m+j)h_j .
```

Only the last two coefficients can be positive by $`jq_j\le L\lt1`$ and the bound on $`P`$. The layer estimate applies Cauchy–Schwarz to these nested events.

Combining the lower bound for $`q_m`$ with $`L\le\min(A,B)`$ gives $`q_1\lt0.56`$ and $`q_1+q_2\lt2\gamma_k`$, where $`\gamma_k=1-(1-1/(2k+2))^k`$. The [three ranges in §2.2](zh/proofs/iid_multiple.md) separate $`m\ge4`$, $`m=3,k\ge3`$ and $`m=3,k=2`$. These failure rates are below the single-threshold crossing loss. Inverting Theorem 1 therefore gives

```math
s_i\le f(q_i),\qquad f(x)=\sqrt{k((1-x)^{-1/k}-1)} .
```

This holds automatically for nonpositive thresholds. Though $`f`$ changes curvature at $`\gamma_k`$, any unequal pair here increases its sum under averaging. Indeed $`g=1/(f')^2=4k[(1-x)^{2+1/k}-(1-x)^{2+2/k}]`$ increases up to $`\gamma_k`$ and has $`g'''\gt0`$ up to $`0.56`$. Integrating the convexity inequality for $`g'`$ about $`\gamma_k`$ gives $`g(\gamma_k+t)\gt g(\gamma_k-t)`$ in the required range. Thus $`f'(x)\lt f'(y)`$ whenever $`x\gt y\gt0`$ and $`x+y\le2\gamma_k`$ here. Pairwise averaging preserves the bounds, so

```math
m\sqrt C\le\sum_i f(q_i)\le mf(L/m)\le mf(A/m)=m\sqrt C .
```

All failure rates and thresholds coincide. Theorem 1 now fixes the law.

### Why two thresholds need a separate argument

For $`m=2`$, put $`F=2-L\gt1`$. Draw an independent copy $`Y'`$. If either sum passes the high threshold and the other passes the low one, their total is at least $`2\sqrt C`$. Inclusion–exclusion and Theorem 1 for $`2k`$ draws at parameter $`2C`$ give

```math
2FP-3P^2\le\Pr(Y+Y'\ge2\sqrt C)
\le\max\{(1-A/2)^2,1-B^2\}.
```

For $`F/6\le P\le F/2`$ the left side is at least $`F^2/4`$. The first upper bound is at most $`F^2/4`$. For $`F\lt6/5`$ the second is strictly smaller since $`B\ge2-F`$. For $`F\ge6/5`$ a winning or tied positive branch has score at most the crossing score for $`2k`$ draws, below $`0.36`$. Thus equality here requires the negative law for the combined sample. Its individual group maximum is $`\sqrt C`$, forcing both thresholds to equal it. In the remaining case $`P\le F/6`$, and $`P\ge F-1`$ gives $`P\le1/5`$.

### When failures concentrate on the highest threshold

It remains to treat $`P\le1/5`$ for two thresholds and $`P\le1/m`$ for three or more. Put $`S=\sqrt{\lambda R}\,Y`$, $`t_i=\sqrt{\lambda R}\,s_i`$, $`H=1-R^k`$. Then $`P\ge H`$ and the other thresholds have total failure probability at most $`P-H`$. Conditioning on failure at the highest threshold and using the one-sided variance bound gives

```math
1-\theta\le \frac{1-mP}{1-P}t_1+
\sqrt{\frac{(m-1)(P-H)}{(1-P)(1-2P+H)}}
\sqrt{\lambda R-\frac{P}{1-P}t_1^2}.
```

This forces $`t_1\gt3/4,\ \lambda\lt0.19`$ for two thresholds and $`t_1\gt0.82,\ \lambda\lt0.13`$ otherwise. See [§2 for two](zh/proofs/iid_two_focus.md) and [§3 for three or more](zh/proofs/iid_multiple.md).

Write $`S`$ as a sum of $`k`$ IID centered draws. Split each into ordinary and large values. If the ordinary conditional mean is $`-a`$, translate both classes by $`a`$ and put $`b_i=t_i+ka`$, $`b=b_1`$. Choose the split at $`b/2`$ in translated units. This is possible by increasing the original cutoff $`\eta`$ until $`2\eta-(k-2)a=t_1`$, splitting an atom if needed. The conditional ordinary draw $`X_0`$ now has mean zero. Put $`v=k\operatorname{Var}X_0`$ and let $`\Pi`$ be $`k`$ times the translated large part of the original measure, of mass $`\mu_0`$. Write $`W=1-\mu_0/k`$. The two moments give

```math
\int x\,d\Pi=ka,\qquad
Wv+\int x^2\,d\Pi=\lambda R+ka^2.
```

Let $`S_0,S'_0`$ be sums of $`k,k-1`$ independent ordinary draws. Write $`p=\sum_{i\ge2}\Pr(S_0\lt b_i)`$, $`R_0=\Pr(S_0\ge b)`$ and $`r(x)=\Pr(S'_0+x\lt b)`$. Counting only failures with zero or one large draw gives

```math
W^k(1-R_0+p)+W^{k-1}\int r\,d\Pi\le R^k . \tag{3}
```

Here is how the technical estimates force the ordinary variance to vanish. Put $`K=[k^{-1}\sum_{j=0}^{k-1}(R/W)^j]^{-1}`$, $`q=(1-\theta)/(2-a-\lambda/k)`$, $`D=(1-K)(b-q)`$, $`\alpha=1-1/k`$. Combining (3) and the moment identities with $`b-x\le(b-x)r(x)+\sqrt{\alpha v r(x)(1-r(x))}`$ gives

```math
\begin{aligned}
KW(b-q)(p-R_0)+qWv
&\le\lambda\sum_{i\ge2}b_i-\int G(x,r(x))\,d\Pi,\\
G(x,r)&=[x-qx(2-x)-D]r\\
&\quad+q(x-1)^2(1-r)-\sqrt{\alpha vr(1-r)} .
\end{aligned}
```

The coefficient of $`r`$ in brackets is strictly positive. For two thresholds $`G\ge-3\alpha vx/4`$, and for more thresholds $`G\ge-3\alpha vx^2/2`$. The other key estimate follows from convexity of $`f(s)=(s-b_i-b/2)_+`$ and $`X_0\le b/2`$. Compare the secant slopes from zero to $`X_0`$ and to $`b/2`$ after translating by $`S'_0`$. Summing over the omitted draw gives

```math
\frac b2\mathbb E[S_0 f(S_0)]+v\mathbb E f(S'_0)
\le v\mathbb E(S_0-b_i)_+ .
```

This bounds the lower thresholds in terms of $`p,R_0,v`$. For $`v\gt0`$, substitution and maximization of a quadratic in $`\sqrt p`$ give incompatible bounds.

* For $`m\ge3`$, [§§4–5, especially (13), (16) and (17)](zh/proofs/iid_multiple.md) establish this contradiction by elementary inequalities. The first and third terms in (17) sum to at most $`0.205`$. The remaining term is below $`0.092`$ for $`k\ge3`$, contradicting $`q\gt0.305`$. The proof treats $`k=2`$ separately.
* For $`m=2`$, the term $`v\mathbb E f(S'_0)`$ is retained. [§§3–5, especially (11), (14) and (15)](zh/proofs/iid_two_focus.md) include the full rational interval verification. It bounds a quadratic form for $`G`$ and tests a quadratic on a closed interval for the final contradiction. The code in §5.3 covers whole boxes by rational bounds and subdivision, terminating with 45,208 boxes for (11), 905 for (15) with $`k\ge3`$ and 5 with $`k=2`$.

Thus $`v=0`$, so $`S_0=0`$, $`R_0=0`$, and $`p\le(P-H)/W^k\lt1`$ from the same estimates forces every $`b_i\le0`$ for $`i\ge2`$. The integral inequality now forces all these thresholds to be zero and $`r(x)=0,\ x=1`$ almost everywhere under $`\Pi`$. Hence $`ka=\mu_0`$ and $`\mu_0(1-\mu_0/k)=\lambda(1-\lambda/k)`$. The bounds $`\mu_0\lt0.77`$, $`\lambda\lt0.19`$ select $`\mu_0=\lambda`$. Consequently $`b=1`$, giving the second law and completing the equality classification.

For quantitative control of nearly optimal laws, see [uniform stability in quadratic Wasserstein distance](zh/proofs/iid_uniform.md). The [limit theorem](limits.md) explains what becomes of the two Bernoulli counts as the number of draws grows.
