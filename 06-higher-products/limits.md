# Two Poisson laws for a sharp tail bound

[Higher products](README.md) · [Finite independent sums](probability.md) · [Complete stars](stars.md) · [Chinese proof index](zh/guide.md)

How often can a centered random variable of variance one reach a given positive level if its law is infinitely divisible? At low levels the best strategy is to start exactly at the threshold and hope for **no downward jumps**. At high levels it is to start below the threshold and wait for **one upward jump**. The switch occurs when the required height is about $`1.107`$ standard deviations.

Both strategies put positive mass exactly on the threshold. This matters for products rounded down, since a product equal to an integer earns the full point. Throughout this article equality counts as success.

## 1. One threshold

A law is infinitely divisible if, for every integer $`n\ge1`$, it is the law of a sum of $`n`$ independent identically distributed variables. The summand law can depend on $`n`$. Write $`N_v`$ for a Poisson variable of mean $`v`$. For $`C\gt0`$ put

```math
\theta(C)=\frac{2}{2+C+\sqrt{C^2+4C}},
\qquad C=\frac{(1-\theta)^2}{\theta},
\qquad 0\lt\theta\lt1 .
```

**Theorem 1.** Among infinitely divisible $`X`$ with $`\mathbb E X=0`$ and $`\operatorname{Var}X=1`$,

```math
P(C)=\max_X\Pr(X\ge\sqrt C)
=\max\{p_-(C),p_+(C)\},
\qquad
p_-=e^{-C},\qquad p_+=1-e^{-\theta(C)} .
```

Every maximizing law occurs in a row attaining this maximum.

| Law of $`X`$ | Success event | Probability |
| --- | --- | --- |
| $`X_-=(C-N_C)/\sqrt C`$ | $`N_C=0`$ | $`e^{-C}`$ |
| $`X_+=(N_\theta-\theta)/\sqrt\theta`$ | $`N_\theta\ge1`$ | $`1-e^{-\theta}`$ |

The two rows tie only at $`C_*=1.225969002\ldots`$, with probability $`0.293473186\ldots`$. Below the tie the first law is unique. Above it the second is unique. At the tie exactly these two laws maximize the probability.

To see that the curves cross once, differentiate $`e^C p_+(C)`$. Its derivative has the sign of

```math
(\theta^{-2}-1)(e^\theta-1)-1 .
```

The product here decreases strictly in $`\theta\in(0,1)`$, since $`\theta e^\theta/(e^\theta-1)\lt2`$. As $`C`$ increases, the ratio $`p_+/p_-`$ therefore first decreases and then increases. It starts at $`1-e^{-1}`$ and tends to infinity. Substitution gives $`1.225\lt C_*\lt1.226`$. The table follows directly from $`1-\theta=\sqrt{C\theta}`$.

## 2. Why other jump distributions cannot win

There is a quick upper bound from the [finite sample theorem, §6](zh/proofs/iid_small.md). Take an $`n`$th convolution root of $`X`$ and multiply it by $`\sqrt n`$. The new variable has mean zero and variance one. Indeed, each root has a finite second moment by restricting the sum of the other independent terms to a bounded interval of positive probability. Thus for every $`n\ge3`$,

```math
\Pr(X\ge\sqrt C)\le
\max\left\{(1+C/n)^{-n},\,1-(1-\alpha_n/n)^n\right\},
\qquad
C=\frac{(1-\alpha_n)^2}{\alpha_n(1-\alpha_n/n)},
\quad 0\lt\alpha_n\lt1 .
```

Let $`n\to\infty`$. Then $`\alpha_n\to\theta(C)`$, proving the value. The event on the left has stayed fixed, so this argument works even at an atom. The finite inequalities alone do not classify equality in their limit. Here is the additional argument.

### Varying the jump intensities

Use the scale $`S=\sqrt C\,X`$, so the variance and threshold both equal $`C`$. More generally let $`S`$ be infinitely divisible with mean zero and finite variance $`V`$. Then

```math
\Pr\left(S\ge\frac{C+V}{2}\right)\le P(C),
```

since $`(C+V)/(2\sqrt V)\ge\sqrt C`$ for $`V\gt0`$, and the probability vanishes for $`V=0`$. This leaves us free to vary the variance.

In the [finite variance representation, §3.3](zh/proofs/dense_edge.md), a centered infinitely divisible law has characteristic function

```math
\mathbb E e^{itS}=
\exp\left(-\frac{\gamma t^2}{2}
+\int_{\mathbb R\setminus\{0\}}(e^{itx}-1-itx)\,d\Pi(x)\right),
\qquad V=\gamma+\int x^2\,d\Pi(x).
```

Here $`\gamma`$ is the Gaussian variance and $`\Pi`$ is the jump measure. A mass $`v`$ at $`x`$ contributes $`x(N_v-v)`$. The total jump intensity can be infinite.

At an optimizer with $`V=C`$, put $`F(x)=\Pr(S\ge C-x)`$, $`p=F(0)`$ and $`q(x)=x+x^2/2`$. Consider a change $`\Pi\mapsto\Pi+\epsilon\eta`$ with $`\epsilon\downarrow0`$, where $`\eta`$ is finite, signed, supported in a bounded set away from zero, and its negative part has bounded density relative to $`\Pi`$. Write

```math
A=\int q\,d\eta,\qquad B=\int(F-p)\,d\eta .
```

The change in the deterministic compensation plus the threshold is $`\epsilon A`$. If $`A\le0`$, discarding that favorable shift leaves success probability $`p+\epsilon B+O_\eta(\epsilon^2)`$, by the zero and one jump terms of the Poisson expansion. Deletions follow by splitting off the affected finite Poisson component first. Hence $`A\le0`$ implies $`B\le0`$.

These pairs form a convex cone. Every slope $`B/A`$ for $`A\gt0`$ is therefore at most every such slope for $`A\lt0`$. Adding a sufficiently large positive jump gives a positive lower bound on a separating slope $`\rho`$, and a jump of size $`-1`$ gives $`\rho\le2p`$. Thus $`B\le\rho A`$ in every direction. Adding individual jumps and deleting portions of the existing measure gives the **contact condition**

```math
F(x)\le p[1+h x(2+x)]\quad(x\in\mathbb R),
\qquad
F(x)=p[1+h x(2+x)]\quad\Pi\text{-almost everywhere},
\qquad h=\frac{\rho}{2p}\in(0,1].
```

This derivation, [first variation, Theorem 1](zh/proofs/id_variation.md), never differentiates a probability across the threshold. Monotonicity of $`F`$ excludes contact below $`-1`$ and $`F\le1`$ bounds the positive jumps.

### Equality at the switch and on either side

At $`C=C_*`$, write $`M`$ for the essential supremum of positive jump sizes, with $`M=0`$ if there are none. Two estimates apply to a centered law of variance $`C_*`$ satisfying the contact condition and $`p\ge e^{-C_*}`$.

* If $`M\le7/20`$, [the two exponential tilts, §4, Theorem 2](zh/proofs/id_tilt.md) force $`S=C_*-N_{C_*}`$.
* If $`M\ge7/20`$, [the second moment of the excess, §6](zh/proofs/id_tensor.md) forces $`S=T(N_\theta-\theta)`$, where $`T=(1-\theta)/\theta`$ and $`\theta=\theta(C_*)`$.

The estimates allow a Gaussian component and arbitrary jump measures. Their overlap rules out the boundary $`M=7/20`$. This proves the tie classification.

For $`C\lt C_*`$, add the independent centered variable $`v-N_v`$ to an optimal $`S`$, with $`v=C_*-C`$. On $`N_v=0`$ every original success reaches $`C_*`$. This already supplies probability $`e^{-v}e^{-C}=e^{-C_*}`$, so the new law is optimal. It is unbounded below and hence must be the negative jump law. Dividing characteristic functions by that of $`v-N_v`$ recovers $`S=C-N_C`$ in law.

For $`C\gt C_*`$, vary the parameter at the same time as the jump measure, taking $`C'=C-2\epsilon A`$. Now the deterministic shifts cancel for either sign of $`A`$. The expansion gives $`p+\epsilon B+O_\eta(\epsilon^2)\le P(C')`$. Consequently the contact condition holds with the particular slope

```math
\rho=-2P'(C)=\frac{1-p}{q(T)},
\qquad T=\frac{1-\theta(C)}{\theta(C)} .
```

By [the positive jump bound, §2, Theorem 1](zh/proofs/id_tilt.md), for $`C\ge\sqrt5-2`$ and $`p\ge p_+`$ the contact multiplier satisfies $`h\ge(1-p_+)/[p_+T(2+T)]`$, with equality only for $`S=T(N_\theta-\theta)`$. Our slope gives equality, finishing the proof.

For a proof independent of finite sums, see [the reduction to one crossing, §§5–7](zh/proofs/id_variation.md) or [the direct integral proof, §§5–6](zh/proofs/id_single.md).

## 3. How close is a nearly optimal law?

Write $`\mu=\mathcal L(X)`$, $`\mu_\pm=\mathcal L(X_\pm)`$, $`p=\Pr(X\ge\sqrt C)`$ and $`P=P(C)`$. Let the squared Wasserstein distance $`\mathsf W_2^2`$ be the infimum of $`\mathbb E|U-V|^2`$ over couplings of two laws.

**Theorem 2.** There is an absolute $`b\gt0`$ such that, for every $`C\gt0`$ and every law in Theorem 1,

```math
P-p\ \ge\ b\min_{j\in\{-,+\}}
\left\{P-p_j+P(1-P)\mathsf W_2(\mu,\mu_j)^2\right\}.
```

Thus a deficit of at most $`\epsilon P(1-P)`$ puts the law within $`\sqrt{\epsilon/b}`$ of a branch whose own deficit is at most $`\epsilon P(1-P)/b`$. The same branch meets both bounds. Near the crossing the losing branch can itself be nearly optimal.

**Proof.** Apply the [uniform finite sample inequality, §1, equation (2)](zh/proofs/iid_uniform.md) to the standardized convolution root of order $`n`$. Denote its law by $`\nu_n`$ and the two standardized Bernoulli candidates by $`\nu_{n,j}`$. Couple a root to a candidate, take $`n`$ independent copies of the pair, sum and divide by $`\sqrt n`$. The differences are centered, so the mean squared cost is unchanged. If $`\mu_{n,j}`$ is the law of the resulting candidate sum, then

```math
\mathsf W_2(\mu,\mu_{n,j})^2\le\mathsf W_2(\nu_n,\nu_{n,j})^2 .
```

The binomial counts have success probabilities $`C/(n+C)`$ and $`\alpha_n/n`$, respectively. Their standardized signed versions converge weakly to the two Poisson laws. All second moments are one, so convergence holds in $`\mathsf W_2`$. Replace the distances in the finite inequality by the smaller ones on the left and take limits. The constant survives unchanged. See [§§6–7 for the transfer and sharpness examples](zh/proofs/iid_uniform.md).

For instance, fix $`0\lt C\lt C_*`$ and standardize a negative jump law of intensity $`C+\delta`$. For small positive $`\delta`$ only zero jumps succeed. The loss is of order $`\delta`$, and a mass of order $`\delta`$ must cross a fixed gap between atoms in any coupling with $`\mu_-`$. This prevents replacing the square by a smaller power. Doubling the rare negative intensity as $`C\downarrow0`$, or halving the rare positive intensity as $`C\to\infty`$, shows why the endpoint factor $`P(1-P)`$ is needed.

**Local maxima can coexist.** In the variable variance formulation of §2, take weak convergence of finite variance measures $`\gamma\delta_0+x^2\Pi(dx)`$, including convergence of total mass. The [local comparison, §4, Theorem 3](zh/proofs/id_variation.md) gives strict local maximality for the negative jump law when $`0\lt C\lt3`$ and for the positive jump law when $`C\gt1/2`$. Thus near the switch both laws resist small perturbations, including the addition of a Gaussian part, even when only one is globally optimal.

## 4. Several thresholds sharing one law

Choose $`m\ge2`$ real levels $`s_1\ge\cdots\ge s_m`$ with average $`\sqrt C`$, where $`C\gt0`$. Test the same $`X`$ against all levels. Let $`U_{\infty,m}(C)`$ denote the maximum expected number passed, $`\sum_i\Pr(X\ge s_i)`$, over both levels and laws in Theorem 1. Put

```math
u=mC,\qquad \theta=\theta(u),\qquad \lambda=\frac{\theta}{m}.
```

**Theorem 3.** The maximum is

```math
U_{\infty,m}(C)=\max\{m e^{-C},\,m-e^{-\lambda}\}.
```

Up to permutation, all maximizers are the rows attaining this value.

| Distribution | Levels | Expected failures |
| --- | --- | --- |
| $`(C-N_C)/\sqrt C`$ | All $`\sqrt C`$ | $`m(1-e^{-C})`$ |
| $`(N_\lambda-\lambda)/\sqrt\lambda`$ | One $`(1-\lambda)/\sqrt\lambda`$ and $`m-1`$ copies of $`-\sqrt\lambda`$ | $`e^{-\lambda}`$ |

In the second row all the low levels pass surely. The sum of the levels is $`(1-m\lambda)/\sqrt\lambda=m\sqrt C`$. A single jump reaches the highest level, and further jumps keep it above that level.

**Value.** Apply the convolution root argument to the [finite theorem for three or more levels, §1](zh/proofs/iid_multiple.md) and the [two-level theorem, §1](zh/proofs/iid_two_focus.md). For each $`n\ge3`$ the score is at most

```math
\max\left\{m(1+C/n)^{-n},\,
m-\left(1-\frac{\theta_n}{mn}\right)^n\right\},
\qquad
\theta_n=\frac{2}{2+u+\sqrt{u^2+4u(1-1/(mn))}} .
```

Sending $`n`$ to infinity gives the claimed upper bound, and the table realizes it.

### Why intermediate allocations lose

For $`m\ge3`$ set $`q_i=\Pr(X\lt s_i)`$ and $`L=\sum_i q_i`$. Suppose $`L`$ is at most the smaller loss in the table. Two estimates from the [multiple threshold proof](zh/proofs/id_multiple.md) distinguish the possibilities.

* If $`q_1\ge1-1/m`$, §4, Theorem 3, forces the second row. The proof splits off positive jumps above half the compensated high threshold. Counting failures with zero and with exactly one such jump bounds the variance left in the remainder. Equations (12)–(14) force that variance to vanish and all selected jumps to have size one on the scale $`\sqrt\lambda X`$.
* If $`q_1\lt1-1/m`$, §5.1, equations (15)–(17), gives $`q_m\ge u/(m+u)`$ and $`q_1\lt0.38`$. This estimate uses only the first two moments, by conditioning on the number of failed levels.

In the second case every $`q_i\lt1-e^{-0.48}`$. For positive $`s_i`$, Theorem 1 first gives $`s_i^2\lt0.48`$ and then $`s_i\le f(q_i)`$ with $`f(q)=\sqrt{-\log(1-q)}`$. The inequality also holds for nonpositive levels. Since $`-\log(1-0.38)\lt1/2`$, the function is strictly concave on this interval. Thus

```math
\sqrt C=\frac1m\sum_i s_i\le\frac1m\sum_i f(q_i)
\le f(L/m)\le\sqrt C .
```

Equality forces identical failure probabilities and identical levels. Theorem 1 now gives the first row.

For $`m=2`$, let $`F`$ be the score and $`c=\Pr(X\ge s_1)`$. With an independent copy $`X'`$, it suffices that one observation passes the high level and the other passes the low level. Inclusion and exclusion give

```math
2Fc-3c^2\le\Pr\left(\frac{X+X'}{\sqrt2}\ge\sqrt{2C}\right)
\le P(2C),\qquad F-1\le c\le F/2 .
```

For $`2C\ge C_*`$ write $`Q=2-e^{-\lambda}`$. Then $`P(2C)=1-(2-Q)^2\le P(C_*)\lt0.36`$, so $`Q\lt6/5`$. At an optimizer $`F\ge Q`$. The concave quadratic at the lower endpoint equals $`1-(2-F)^2\ge P(2C)`$, and at the upper endpoint it equals $`F^2/4\ge Q^2/4\gt P(2C)`$. Thus $`F=Q`$, $`c=F-1`$ and the low level passes surely. Equality for the sum forces the second row. Even at $`2C=C_*`$ the negative jump law is excluded, since it is unbounded below.

For $`2C\lt C_*`$, use

```math
2Fc-3c^2-F^2/4=3(c-F/6)(F/2-c).
```

When $`c\ge F/6`$, the optimizer has $`F^2/4\ge e^{-2C}=P(2C)`$, so equality forces the negative jump law. Its top atom at $`\sqrt C`$ and $`c\gt0`$ force the two levels to coincide. In both arguments the law of $`X`$ follows by taking the unique continuous square root of the characteristic function that equals one at the origin. For the positive law a sure low level cannot exceed the bottom atom, and the prescribed sum then forces the high level to be at least the next atom. Equality pins down both levels.

The only remaining range has $`\log(5/3)\lt C\lt C_*/2`$ and $`c\lt F/6\lt1/5`$. The [two-level proof, §§3–6](zh/proofs/id_two.md) treats this range by splitting off jumps at five eighths of the compensated threshold. Its equations (8)–(13) exclude positive residual variance, and §5.1 recovers the second row.

### Where the allocation switches

As functions of $`u=mC`$, the losses are $`A=m(1-e^{-u/m})`$ and $`B=e^{-\theta(u)/m}`$. For $`u\le1/2`$ we have $`A\le1/2\lt B`$. For $`u\ge2`$ we have $`A\gt1\gt B`$. In between, $`\theta\le1/2`$ and

```math
A'=e^{-u/m}\ge e^{-1},
\qquad B'=\frac{B\theta^2}{m(1-\theta^2)}\le\frac1{3m}.
```

There is a unique tie $`u_m`$. For example, with two thresholds the switch is at $`C=u_2/2=0.537181235\ldots`$. To locate it for large $`m`$, expand the losses uniformly on $`[1/2,2]`$ as $`u-u^2/(2m)+O(m^{-2})`$ and $`1-\theta(u)/m+O(m^{-2})`$. Writing $`\theta_1=(3-\sqrt5)/2`$ gives

```math
u_m=1+\frac{1/2-\theta_1}{m}+O(m^{-2}).
```

For fixed $`\xi`$, if $`mC=1+\xi/m+o(1/m)`$, the expected score is therefore

```math
U_{\infty,m}(C)=m-1+\frac{\max\{1/2-\xi,\theta_1\}}m+o(m^{-1}).
```

The score changes continuously at the tie, even though the failures move from all levels to just one.

## 5. Returning to rounded products

Let $`F_r(t)`$ be the maximum sum of the floors of all $`r`$-fold products of distinct coordinates of a finite nonnegative list with sum $`t`$. Suppose $`k=N-r\to\infty`$ and $`\beta=k/N\to0`$. For a fixed integer $`m\ge1`$ and fixed real $`d`$, put $`\mu_1=0`$ and $`\mu_m=(m-1)\log(m/(m-1))`$ for $`m\ge2`$. The [transition theorem, §1, equations (3) and (5)](zh/proofs/dense_edge.md) gives

```math
\frac{F_r(N+\mu_m+\beta(\mu_m-d)+o(\beta))}{\binom Nr}
\longrightarrow W_m(d).
```

Why does infinite divisibility enter? On a critical layer the omitted ordinary coordinates form a uniform sample of size $`k`$. After centering their logarithms and dividing by $`\beta`$, write their population values as $`z_j`$, with population size $`n\sim N`$ and sampling rate $`\rho=k/n`$. For a normalized score bounded away from $`m-1`$ on the high side, the [reduction in §§3.2–3.4](zh/proofs/dense_edge.md) gives $`\rho\sum_j z_j^2=O(1)`$. Replacing $`k`$ by an independent binomial count of mean $`k`$ in the same random permutation changes the sum by $`O(k^{-1/2})`$ in mean square. This produces independent inclusions. Their log characteristic function is

```math
\rho\sum_j(e^{itz_j}-1-itz_j)+o(1).
```

The variance measures $`\rho\sum_j z_j^2\delta_{z_j}`$ have bounded mass. In a subsequential limit, mass at zero gives a Gaussian part and mass at infinity drops out of the characteristic exponent. This gives precisely the class used above. Conversely, groups of $`\lfloor v/\beta\rfloor`$ coordinates with a common logarithmic displacement $`\beta x`$ realize a jump of size $`x`$ and intensity $`v`$. Section 3.4 makes the inequalities strict before approximation so that threshold atoms survive.

For a centered infinitely divisible $`Y`$ of variance $`\sigma^2`$, the resulting comparisons have the form $`Y\le c_i`$, with average cutoff $`-d-\sigma^2/2`$. For $`d\gt0`$ and $`\sigma\gt0`$ set $`X=-Y/\sigma`$. The mean level for $`X`$ is $`d/\sigma+\sigma/2\ge\sqrt{2d}`$. Equality holds at $`\sigma=\sqrt{2d}`$. Lowering all levels by the same amount until their average is $`\sqrt{2d}`$ can only increase the score. Conversely, take $`Y=-\sqrt{2d}\,X`$ and $`c_i=-\sqrt{2d}\,s_i`$ to realize the normalized comparisons. A constant law misses at least one level. Thus

```math
W_m(d)=
\begin{cases}
m,&d\le0,\\
P(2d),&d\gt0,\ m=1,\\
1+P(2d),&d\gt0,\ m=2,\\
U_{\infty,m}(2d),&d\gt0,\ m\ge3 .
\end{cases}
```

For $`d\le0`$ take $`Y=0`$ and $`c_i=-d`$. For positive $`d`$ the exceptional case $`m=2`$ comes from a product near two. It earns one point already and tests a single threshold for the next. This strictly beats two free levels. If their high level exceeds $`\sqrt{2d}`$, its success probability is strictly below $`P(2d)`$. If the levels coincide, their total is at most $`2P(2d)\lt1+P(2d)`$.

For example, at total sum $`N+\log 2`$ we have $`m=2`$ and $`d=\log 2`$. The two free levels give $`1.10400360\ldots`$, while the rounded products give

```math
W_2(\log 2)=2-\exp[-\theta(2\log 2)]=1.27881352\ldots .
```

When the number of omitted coordinates stays fixed, a finite sample correction remains. See [the fixed window, §§1 and 8](zh/proofs/fixed_window.md) and [the finite probability problem](probability.md).
