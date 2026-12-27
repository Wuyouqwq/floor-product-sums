# Ordering, partial sums and weight distributions of exceptional entries in a random exact optimizer

Fix a target $M$ with $N(M)>0$ and sample uniformly among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. Remove the principal entries of the selected branch and sort the exceptions by size. **Retain repeated positive values with their multiplicities.** The resulting order statistics usually differ from those obtained by [counting each positive value once](distinct-values-in-random-optimizers.md).

**Integral solutions first.** Suppose the minimum sum is an integer $k$. Under $T(x)\le k$ the maximum objective is $\binom k2$ and the principal value is 1. Combining $a$ ones into one entry $a$ preserves their sum $a$ and reduces the objective by $\binom a2$. Write $\ell=\binom k2-M$ for the deficit. Sample uniformly within this branch and let $\ell\to\infty$. Put
```math
K=\frac{\sqrt\pi}{4}\zeta(3/2)=1.1575786867\ldots,\qquad
B=(2\ell/K)^{1/3}.
```

- **Accumulating half the deficit.** Add contributions to the deficit in decreasing order. Reaching at least half the total typically takes about $`0.629972\,B`$ entries. The cutoff value is then about $`0.616329\,B`$. These entries sum to about $`0.575937\,B^2`$, a fraction of the total exceptional sum tending to zero in probability.
- **Accumulating half the exceptional sum.** In decreasing order it takes order $B^{3/2}$ entries to reach at least half the sum of the exceptions. Dividing the number of entries by $B^{3/2}$ gives limit $1/\sqrt E$. In increasing order divide the cutoff value by $\sqrt B$ to obtain limit $\sqrt E$. Both limits use **the same** mean-one exponential variable $E$.
- **Selecting half the exceptional entries.** In decreasing order the cutoff is bounded in probability. The number of exceptions has order $B^2$ and retains a nondegenerate limiting law after division by $B^2$. See the [exception count](multiplicity-of-the-mode.md).

**A finite example.** Take target [499,999,450,000](../../06-random-sampling/extremal-and-random-optimizers.md) with minimum sum one million and deficit 50,000. Only the integral branch occurs and $B=44.2062\ldots$. Fix threshold $0.616329\ldots B$, taking every entry at least 28. Exact counting gives **29.02 entries on average, contributing a mean fraction of 51.51% of the total deficit**. The fraction has standard deviation 8.15 percentage points. The Brownian bridge approximation in (5) gives 8.19 percentage points.

Here every solution uses the same threshold. If we instead select in decreasing order until the contributions reach at least half the deficit, the threshold varies with the solution. Use (6) in Section 3 to estimate the number selected.

We give unified results for the seven lattices. Section 2 treats counts and partial sums, Section 3 weights and fluctuations of cumulative curves, and Section 4 the normal approximation at any intermediate rank. Proofs begin in Section 5. Section 9 shows that on the integral branch knowing the exceptional sum reduces the prediction error of the weighted median from order $B^{1/2}$ to order $B^{1/4}$. Section 10 gives code for recomputation.

## 1. From a fixed target to the sampled branch

Fix a lattice $x_i=a_i/\sqrt d$ with $1\le d\le7$ and positive integer numerators $a_i$ summing to $p$. Sample uniformly on a branch with prescribed numerator sum and objective. For $d=4$ take only even $p$ and require an odd numerator to avoid double counting integral solutions. Suppose
```math
W=p(p-d)-2dM\to\infty,\qquad W\le 2p,\qquad
B=(W/K)^{1/3},\qquad t=B^{-1/3},\qquad h=t^{-2}=B^{2/3},\qquad L=\log(1/t).
```
Let $g(M)$ be the minimum sum and $F(t)$ the maximum, under $T(x)\le t$, of $\Phi(x)$. Take $\ell=F(g(M))-M\to\infty$ along zero-offset plateaus. [Section 2 of the pointwise estimate](../../03-growth-and-records/pointwise-bounds.md) gives the following table.

| Branch of the sampled solution | $d$ | $p$ | $W$ |
|---|---:|---:|---:|
| Usual lattice for nonintegral minimum sum $p/\sqrt d$ | $2,3,5,6,7$ | $p$ | $2d\ell+O_d(1)$ |
| Integral solutions on the plateau $g(M)=k$ | 1 | $k$ | $2\ell$ |
| Half-integral solutions with a nonintegral entry on the plateau $g(M)=k$ | 4 | $2k$ | $8\ell-4k$ |

For $d=2$ the two possible additional solutions have vanishing probability. On integral plateaus select a branch in proportion to the two counts. Normalizing $\mathcal B_1(2\ell)$ and $\mathcal B_4(8\ell-4k)$ from (1) of the [relative error estimate](relative-error-bounds.md) gives the weights with absolute error $o(1)$. Ignore the second branch if its $W$ stays bounded above. We use the parameters $d,B$ of the selected branch throughout, so the results also cover targets with substantial probability on both branches. Arbitrary values of the statistics on the exceptional events of vanishing probability do not affect the weak limits. Sampling is always conditional on the given target.

The principal value $\sqrt d$ has numerator $d$. Let $n_a$ be the multiplicity of numerator $a$ among exceptions, setting $n_d=0$. Write
```math
T=\sum_a a n_a,\qquad \mathcal R(y)=\sum_{a>y}n_a,\qquad A_1\ge A_2\ge\cdots
```
for the exceptional numerator sum, the number of exceptional entries with numerator above $y$ and the exceptional numerators in decreasing order padded with zeros, respectively. The exceptional entries sum to $T/\sqrt d$. Restoring $(p-T)/d$ copies of numerator $d$ recovers the solution. By [Section 1 on the exception count](multiplicity-of-the-mode.md), $T/p\to0$ in probability and the principal value is the unique mode with probability tending to 1. Thus weighting each entry by its value places almost all weight on the principal entries.

Use the constants from [Section 1 of the relative error estimate](relative-error-bounds.md). For indices $1\le r,s<d$ put
```math
H_{rs}=rs\bmod d,\quad
y_*=\arg\min_{y>0}\left(y^{\mathsf T}Hy+\frac{\pi^2}{4d^2}\sum_r y_r^{-1}\right),
\quad P_*=y_*^{\mathsf T}Hy_*,\quad \theta=2Hy_*,\quad \theta_0=0.
```
Also write
```math
v=\tfrac32 K,\qquad \gamma=-P_*/v,\qquad \lambda=1+\gamma t,\qquad
f(s)=\frac1{e^s-1},\qquad D(s)=f(s)(1+f(s)).
```
For $d=1$ take all sums and quadratic forms over nonzero residues to be zero.

## 2. The rank curve and numerator-weighted quantiles

### A uniform approximation for intermediate order statistics

For $a>0$ write
```math
b_r(a)=\lambda a^2/B^2+t^2\theta_r,\qquad
\rho_t(a)=\frac1d\sum_{r=0}^{d-1}f(b_r(a)),\qquad
m_t(y)=\int_y^\infty \rho_t(a)\,da .
```
The function $m_t$ decreases strictly from infinity to zero. Let $y_j$ be the unique solution of $m_t(y_j)=j$. For any $k_t\to\infty$, whenever the following range is nonempty,
```math
\boxed{\quad\sup_{k_t\le j\le B^2/k_t}\left|\frac{A_j}{y_j}-1\right|
\xrightarrow{\Pr}0 .\quad} \tag{1}
```
The ends have separate descriptions. See the [Poisson limit for the largest entries](../../06-random-sampling/largest-coordinate-of-a-random-optimizer.md) for fixed top ranks and the [random limit of the exceptional multiplicity sequence](multiplicity-of-the-mode.md) for ranks of order $B^2$. Equation (1) connects them across the intermediate range.

The following equivalents and limits for $y_j$ describe the curve.

| Rank | Numerator size |
|---|---|
| $j\to\infty,\ j=o(B)$ | $y_j\sim B\sqrt{\log(B/j)}$ |
| $j/B\to c\in(0,\infty)$ | $y_j/B\to z$ where $`\int_z^\infty f(x^2)\,dx=c`$ |
| $B=o(j),\ j=o(B^{4/3})$ | $y_j\sim B^2/j$ |
| $j/B^{4/3}\to c\in(0,\infty)$ | $y_j/h\to w$ where $\frac1d\sum_{r=0}^{d-1}\int_w^\infty \frac{dx}{x^2+\theta_r}=c$ |
| $B^{4/3}=o(j),\ j=o(B^2)$ | $y_j\sim B^2/(dj)$ |

The curve has two approximately reciprocal stretches. For numerators much smaller than $h$ the main contribution comes from multiples of $d$, reducing the proportionality constant to $1/d$ of its former value. The contributions of different ranges to the exceptional sum reflect the same transition.

### Two regimes for contributions to the exceptional sum on a logarithmic scale

Accumulate in increasing order of numerator and define
```math
P_t(y)=\frac{\sum_{a\le y}a n_a}{T}.
```
Assign arbitrary values on events such as $T=0$ where the statistic is undefined, here and below. Uniformly over real $s$,
```math
\boxed{\quad P_t(t^{-s})\ \xrightarrow{\Pr}
\ \begin{cases}
0&s\le0,\\[0pt]
s/(d+2)&0\le s\le2,\\[0pt]
[2+d(s-2)]/(d+2)&2\le s\le3,\\[0pt]
1&s\ge3 .
\end{cases}\quad} \tag{2}
```
In other words, sample an exceptional entry with weight proportional to its value and examine its numerator. On the scale $\log a/L$ the first two units of length carry mass $2/(d+2)$ and the last unit $d/(d+2)$, uniformly within each stretch. For $d=1$ the two stretches merge and $\log a/\log B$ is asymptotically uniform on $[0,1]$.

A refinement of (2) shows that **the entire cumulative numerator curve shares a single random shift**. Let
```math
c_0=-\log d-\frac12\sum_{r>0}\log\theta_r,\qquad
G_t=dT/B^2-(d+2)L-c_0,\qquad
\Phi_t(y)=\log(y/d)+\frac12\sum_{r>0}\log\left(1+\frac{y^2}{h^2\theta_r}\right).
```
By [equation (1) for the exception count](multiplicity-of-the-mode.md), $G_t\Rightarrow G$ with $\Pr(G\le x)=e^{-e^{-x}}$. On any interval $l_t\le y\le u_t$ satisfying $l_t\to\infty,\ u_t/B\to0$,
```math
\boxed{\quad \frac d{B^2}\sum_{a\le y}a n_a=\Phi_t(y)+G_t+o_{\Pr}(1)\quad} \tag{3}
```
with error uniform in $y$. Thus the exceptional numerator sum between any two such thresholds, scaled as in (3) and centered by the difference of the deterministic functions, has vanishing random error.

Let $`Q_q=\min\{a:P_t(a)\ge q\}`$. For every fixed $0<\epsilon<1/2$, simultaneously over $\epsilon\le q\le1-\epsilon$,
```math
\Phi_t(Q_q)=q\big((d+2)L+c_0\big)-(1-q)G_t+o_{\Pr}(1). \tag{4}
```
The derivative of $\Phi_t$ with respect to $\log y$ lies between $1$ and $d$. Inverting (4) therefore gives quantiles with relative error tending to zero in probability, even near the transition.

For example, for $d=1$ and each fixed $0<q<1$,
```math
\left(\frac{Q_q}{B^q},
\ \frac{\text{fewest leading numerators with sum at least }(1-q)T}{B^{2-q}}\right)
\Longrightarrow (E^{1-q},E^{-(1-q)}),\qquad E=e^{-G}\sim\operatorname{Exp}(1).
```
Different $q$ share the same $E$. In particular the numerator-weighted median has limiting distribution function
$\Pr(Q_{1/2}\le x\sqrt B)\to1-e^{-x^2}$ for $x\ge0$. This explains the two scales for the exceptional sum and deficit in the introduction.

### Distinguishing the two branches on integral plateaus by the weighted median

All seven lattices admit a simple formula,
```math
\boxed{\qquad \frac{\log Q_{1/2}}{\log B}\ \xrightarrow{\Pr}
\ \frac56-\frac1{3d}.\qquad}
```
The exponent is $1/2$ for $d=1$ and $2/3$ for $d=2$. On the remaining lattices it exceeds $2/3$. Except for $d=2$ we also have
```math
\frac{Q_{1/2}}{B^{5/6-1/(3d)}}\ \Longrightarrow
\ (e^{-c_0}E)^{1/(2d)}.
```
Indeed, $d=1$ was handled above. For $d>2$ equation (2) gives $Q_{1/2}/h\to\infty$ in probability. The left side of (4) then equals $d\log Q_{1/2}-2(d-1)L+c_0+o_{\Pr}(1)$, which we can invert directly. The case $d=2$ lies precisely at the transition. Equation (4) yields $Q_{1/2}/h\Rightarrow w$ where $w>0$ is uniquely determined by $w^2(1+w^2/\theta_1)=4e^{c_0}E$.

In particular, if both branch probabilities on an integral plateau have positive limits, the [leading terms of the two counts](relative-error-bounds.md) give $B_4/B_1\to1$. In the sampled solution select a mode and remove all entries of that value. Add the remaining **actual coordinate values** in increasing order until reaching at least half their sum. Write $Q^{\mathrm{real}}$ for the last value added. Then $\log Q^{\mathrm{real}}/\log B_1$ has a two-point limiting law, with the integral branch at $1/2$ and the half-integral branch at $3/4$ and probabilities equal to their limiting weights. Dividing the numerator by $\sqrt d$ does not change the exponent.

## 3. A Brownian bridge limit for the cumulative weight curve

Divide the residue loss of each numerator pair equally between its two entries. Define the weight of entry $i$ and the cumulative distribution by
```math
w_i=a_i(a_i-d)+\sum_{j\ne i}(a_i a_j\bmod d),\qquad
\sum_i w_i=W,\qquad
\mathcal F_t(z)=\frac1W\sum_{a_i\le Bz}w_i.
```
Principal entries have $w_i=0$. We show below that with probability tending to 1 all $w_i$ are nonnegative. Only on the integral branch does $w_i/2=\binom{a_i}2$ directly measure the reduction in the objective from merging. On a general branch (5) and (6) allocate total weight $W$. For nonintegral minimum sums $W/(2d)$ and the deficit $\ell$ differ by a bounded amount. On the half-integral branch of an integral plateau $W/8=\ell-k/2$, with a further fixed part $k/2$. Thus half the cumulative weight on this branch is $W/2$, excluding the fixed part.

Let
```math
\begin{aligned}
I(z)&=\int_0^z x^2 f(x^2)\,dx,& I(\infty)&=K,\\[0pt]
V(z)&=\int_0^z x^4 D(x^2)\,dx,& V(\infty)&=v,\\[0pt]
C(w)&=\frac1{2d}\sum_{r>0}\sqrt{\theta_r}\arctan\frac{w}{\sqrt{\theta_r}},&
C(\infty)&=P_*.
\end{aligned}
```
The totals in the first two lines follow by integrating exponential series and by parts. The third line uses $`\theta_r y_{*,r}=\pi\sqrt{\theta_r}/(2d)`$.

**Limiting curve and fluctuations.** The entire curve $\mathcal F_t$ tends uniformly in probability to $I/K$. Let $\mathbb B$ be a standard Brownian bridge with covariance $\min(u,w)-uw$. In the uniform metric on $[0,\infty]$ we have the process limit
```math
\boxed{\quad
\sqrt B\left[K\mathcal F_t(z)-\{I(z)-\gamma t V(z)-t C(z/t)\}\right]
\Longrightarrow Z(z):=\sqrt v\,\mathbb B\big(V(z)/v\big).
\quad} \tag{5}
```
Convergence is joint with $G$ of (3) and the limits are independent. For the sum of squared exceptional numerators alone replace $K\mathcal F_t(z)$ on the left by $B^{-3}\sum_{a\le Bz}a^2 n_a$ and $t C(z/t)$ by $2t C(z/t)$. The limit is the same process $Z$.

On a single branch, at any fixed $0<z<\infty$ the standard deviation of the cumulative weight fraction is asymptotic to
$\sqrt{V(z)(1-V(z)/v)}/(K\sqrt B)$. For the maximum absolute deviation over all thresholds, take the supremum of the absolute left side of (5) and divide by $\sqrt v$. It converges to the maximum absolute value of a standard Brownian bridge. Fixing the objective pins the centered curve at zero at its endpoint.

For $d>1$ the centering term of order $t=B^{-1/3}$ exceeds the fluctuations of order $B^{-1/2}$. At fixed $z>0$ we may replace $C(z/t)$ by $`P_*`$, but to include entries with $`a\asymp h`$ we need the arctangent. At the two endpoints one may check the center directly. It starts at zero and ends at exactly $`K`$ since $`-\gamma v=P_*`$.

### Number of entries needed in decreasing order for a given weight fraction

Fix $0<\eta<1$. Let $J_\eta$ be the minimum number of entries in decreasing numerator order needed to accumulate weight at least $\eta W$. We may take only some of a set of equal entries. Let $z$ solve $I(z)=(1-\eta)K$ and write
```math
R(z)=\int_z^\infty f(x^2)\,dx,\quad
C_1(z)=\int_z^\infty x^2D(x^2)\,dx,\quad
C_2(z)=\int_z^\infty D(x^2)\,dx .
```
Then $A_{J_\eta}/B\to z$ and $J_\eta/B\to R(z)$, both in probability. Also
```math
\frac1{B^2}\sum_{j=1}^{J_\eta} A_j
\xrightarrow{\Pr}\int_z^\infty x f(x^2)\,dx=-\tfrac12\log(1-e^{-z^2}).
```
In particular, to reach any prescribed fraction of $W$ one need only select large entries whose sum is a fraction $o_{\Pr}(1)$ of the exceptional sum.

The count also has a Gaussian limit. Evaluate all of $R,C_1,C_2,V$ on the right below at $z$.
```math
\begin{aligned}
r_t&=R-\gamma t C_1-t(P_*+\gamma V)/z^2,\\[0pt]
\sigma^2&=C_2+V/z^4-\frac{(C_1+V/z^2)^2}{v}.
\end{aligned}
```

```math
\boxed{\quad (J_\eta-Br_t)/\sqrt B\ \Longrightarrow\ N(0,\sigma^2).\quad} \tag{6}
```
We can treat all $\eta$ in any closed interval $[\epsilon,1-\epsilon]$ simultaneously. As a function of $\eta$ the left side of (6) converges in distribution to the continuous process given by the same bridge
```math
\int_z^\infty x^{-2}\,dZ(x)+Z(z)/z^2
=2\int_z^\infty \frac{Z(x)}{x^3}\,dx.
```
Thus a single ordinary integration of the bridge suffices to plot the full random error curve.

Taking $\eta=1/2$ gives the three introductory constants and $\sigma=1.287319\ldots$. On the integral branch $r_t=R$. On every other lattice $r_t<R$ since $C_1<(v-V)/z^2$ and $\gamma<0$.

## 4. When does the variance of an intermediate order statistic need correction?

The integral in (1) also gives the center of the normal approximation. Take any $j\to\infty,\ j=o(B^2)$ and write
```math
y=y_j,\quad
\Xi_t(y)=\frac1d\sum_{r=0}^{d-1}\int_y^\infty D(b_r(a))\,da,\qquad
s_j=\sqrt{\Xi_t(y)}/\rho_t(y).
```
If $j$ is away from both the $B$ and $B^{4/3}$ scales, meaning each ratio tends to zero or infinity, then
```math
\boxed{\quad (A_j-y_j)/s_j\ \Longrightarrow\ N(0,1).\quad} \tag{7}
```
For example, for $B=o(j),\ j=o(B^{4/3})$ we have $s_j\sim\sqrt{y_j/3}$, while for $B^{4/3}=o(j),\ j=o(B^2)$ we have $s_j\sim\sqrt{d y_j/3}$. The center here must be $y_j$. Relative equivalence alone generally does not suffice.

Two ranges require corrections. Applying these along subsequences covers every intermediate rank.

**$y_j/B\to z\in(0,\infty)$.** This corresponds to $j$ of order $B$. Replace the right side of (7) by
```math
N\!\left(0,\ 1-\frac{C_1(z)^2}{v C_2(z)}\right). \tag{8}
```
This correction comes from fixing the objective.

**$y_j/h\to w\in(0,\infty)$.** This corresponds to $j$ of order $B^{4/3}$. Define
```math
L_r(w)=\frac1d\int_w^\infty\frac{dx}{(x^2+\theta_r)^2},\qquad
c_r=\frac{L_r(w)}{\sqrt{\sum_{i=0}^{d-1}L_i(w)}}\quad (r>0).
```
Use the notation of the [relative error estimate](relative-error-bounds.md), with subscripts on the matrices to distinguish them from the curves,
```math
V_m=\operatorname{diag}\left(\frac{y_{*,r}}{2\theta_r}\right),\quad
R_m=V_m^{-1}+2H,\quad
\mu=-\frac\gamma2 y_*-\frac{\mathbf1}{d}\int_0^\infty\left(\frac1{x^2}-f(x^2)\right)dx,
\quad b=V_m^{-1}\mu-\gamma\theta .
```
Replace the right side of (7) by
```math
N\!\left(
c^{\mathsf T}V_m^{-1}(R_m^{-1}b-\mu),
\ 1-c^{\mathsf T}V_m^{-1}c+c^{\mathsf T}V_m^{-1}R_m^{-1}V_m^{-1}c
\right). \tag{9}
```
The correction here comes from total multiplicities of nonzero residues. It vanishes for $d=1$. Here we count every entry with multiplicity, whereas the [high-frequency limit for distinct values](distinct-values-in-random-optimizers.md) counts each positive value once.

## 5. From independence to conditioning on the objective

First relax $T\le p$ and restore the principal entries at the end. By [Section 5 on exception counts](multiplicity-of-the-mode.md) the discarded probability tends to zero when $W\le2p$. For now we need prove only weak convergence and estimates in probability.

Write $a=r+dq\ne d$ with $0\le r<d$. For $r=0$ use $q\ge2$ and otherwise $q\ge0$. Set
```math
e_a=d\binom q2+rq,\quad S=\sum_a e_a n_a,\quad
U_r=\sum_{a\equiv r\bmod d} n_a\quad(r>0).
```
Under the independent model $\Pr_0$ each $n_a$ is geometric starting at zero with ratio $e^{-\beta_a}$, where
```math
\beta_a=\lambda\{a^2-da+r(d-r)\}/B^2+t^2\theta_r.
```
From this section onward, numerator sums in the independent model omit $a=d$. The geometric multiplicities have means and variances $f(\beta_a),D(\beta_a)$ respectively. Given admissible residue multiplicities $m$, condition on
```math
U=m,\qquad 2dS=W-m^{\mathsf T}Hm+\sum_{r>0}(r(d-r)+H_{rr})m_r . \tag{10}
```
Every multiset on this stratum has equal probability. By [Section 3 of the relative error estimate](relative-error-bounds.md), weighting each stratum by its multiset count gives
```math
u=t^3(m-t^{-4}y_*)\Rightarrow N(R_m^{-1}b,R_m^{-1}).
```
It therefore suffices to prove the conditional statements uniformly on each fixed bounded set of $u$ and then let these sets increase to the whole space.

Center $2dS$ and $U$ at their means in the independent model and divide by $B^{5/2}$ and $B$, respectively. Denote the resulting pair by $(Y_0,Y_m)$. In the independent model the pair converges jointly to a centered normal vector with covariance $\operatorname{diag}(v,V_m)$. The standardized target specified by (10) is $(o(1),u-\mu+o(1))$ and the probability of hitting it is of order $\Delta_t=t^{15/2+3(d-1)}$. We use the following two principles repeatedly.

**For linear statistics, we may take the joint limit first and then condition the limiting normal vector.** Here the finitely many additional centered linear statistics must have bounded variances in the independent model, and we must have proved their joint convergence with $(Y_0,Y_m)$ to a normal vector. To justify conditioning at a single lattice point, let $\phi_a$ be the characteristic function of one geometric variable. In Fourier inversion for (10), the additional characteristic function shifts each phase $w$ to $w+\delta_a$. We have
```math
|\phi_a(w)|^{-2}=1+4D(\beta_a)\sin^2(w/2),\qquad
|\phi_a(w+\delta_a)|\le
|\phi_a(w)|^{1/2}\exp\big(D(\beta_a)\delta_a^2/2\big).
```
The second bound follows by squaring $|\sin(w/2)|\le|\sin((w+\delta_a)/2)|+|\delta_a|/2$. For fixed additional frequencies, $\sum_a D(\beta_a)\delta_a^2$ is precisely the variance of the corresponding linear combination and is bounded. Taking square roots in the exponential bounds of [equations (8) and (9) of the theorem on consecutive terms](../../03-growth-and-records/adjacent-ratios-and-records.md) changes only the constants. Hence, after rescaling, the integral of the absolute value outside a large box is still $O(\Delta_t)$ with an arbitrarily small implied constant. Inside the box, joint convergence gives the limit. Dividing by the original probability of hitting the target proves the conditional statement. The target phase factor has modulus 1 and the denominator has a uniform lower bound on compact sets, giving uniformity there. The same calculation retains any additional finite collection of linear statistics whose limits are independent of the joint normal limit, even if those statistics have nonnormal limits.

**Bounds on maximal deviations transfer by splitting the indices into two blocks.** By [Section 3, equation (3), of the proof on the number of exceptions](multiplicity-of-the-mode.md), we can split the indices into two blocks so that each block alone hits any translated target with probability at most $C\Delta_t$. The conditional probability given (10) of an event depending on one block is thus at most a constant times its original probability. For centered partial sums, subtract each block's own independent mean, apply a maximal inequality to each block and add the bounds. This also works when summing in decreasing order of numerator, first truncating to a finite sequence and then passing to the limit if necessary. We transfer all the $O_{\Pr}$ estimates and tightness arguments below in this way.

## 6. Proofs for the rank curve and weighted quantiles

### 1. Ranks

As $y\to\infty$, we have $b_r(a-d)\le\beta_a\le b_r(a)$ for $a>y$. For each residue class, use monotonicity and a shift by one lattice step to compare the sum with an integral. When $y\le B$, the term with $r=0$ gives a lower bound, and replacing all terms by their counterparts for $r=0$ gives an upper bound. We obtain
```math
\begin{gathered}
m_t(y)\asymp B^2/y,\qquad \rho_t(y)\asymp B^2/y^2,\qquad
\Xi_t(y)\asymp B^4/y^3,\\[0pt]
\mathbb E_0\mathcal R(y)=m_t(y)+O(B^2/y^2),\qquad
\operatorname{Var}_0\mathcal R(y)=\Xi_t(y)+O(B^4/y^4).
\end{gathered} \tag{11}
```
For $B\le y=Bz$ and $m_t(y)\ge1$, we have $z=O(\sqrt{\log B})$. The errors in the sums for the mean and variance are both $O(e^{-\lambda z^2})$, since shifting by a bounded number of steps multiplies this bound by only $e^{O(z/B)}$. In this range $\Xi_t(y)\asymp m_t(y)\asymp B e^{-\lambda z^2}/z$.

On the range $y\ge l\to\infty$ and $m_t(y)\ge k\to\infty$, we have $\mathcal R(y)/m_t(y)\to1$ uniformly in probability. Indeed, split the part with $y\le B$ into dyadic intervals $[a,2a]$ and consider the maximum absolute centered sum as the index descends from infinity to $a$. By the second-moment maximal inequality, the probability of an error exceeding $\epsilon B^2/a$ is at most $C/(\epsilon^2 a)$. Summing from $a=l$ gives a bound tending to zero. For $y\ge B$, split the range according to $m_t(y)\in[b,2b]$. The probability of an error exceeding $\epsilon b$ is similarly at most $C/(\epsilon^2 b)$, and we sum from $b=k$. The second principle in Section 5 gives the same conclusion for a fixed sum of floored pairwise products.

For the ranks in (1), $y_j$ tends uniformly to infinity. Bracket $A_j$ between the two points satisfying $m_t(y)=(1\pm\epsilon)j$. Since $-d\log m_t(y)/d\log y=y\rho_t(y)/m_t(y)$ has a fixed positive lower bound, this proves (1). Here we can also use the uniform estimate $\mathcal R(y)\sim_{\Pr} m_t(y)$ directly on any interval with $l\to\infty,\ u=o(B)$.

Changes of variables in the integrals give the equivalents in the table. When $y/B\to\infty$, we have $m_t(y)\sim B e^{-\lambda z^2}/(2\lambda z)$ with $z=y/B$. When $y/B$ has a finite positive limit, put $a=Bx$. When $y/B\to0$, replacing $f(b_r)$ by $1/b_r$ gives a total error of only $O(B)$. Indeed, the difference is bounded for $a\le B$ and is $O(B^2/a^2)$ thereafter. We then have
```math
m_t(y)=\frac{B^2}{dy}\sum_{r=0}^{d-1}
\int_1^\infty\frac{dx}{\lambda x^2+(h/y)^2\theta_r}+O(B).
```
Take limits according as $y/h$ tends to zero, a positive constant or infinity.

### 2. Quantiles weighted by numerator

The following antiderivative estimates the sum of the exceptional numerators above a threshold. For any $l\to\infty$, uniformly over $y\ge l$,
```math
\frac d{B^2}\sum_{a>y} a n_a
=-\frac1{2\lambda}\sum_{r=0}^{d-1}\log(1-e^{-b_r(y)})+o_{\Pr}(1). \tag{12}
```
Indeed, the variance of the left-hand side in the independent model is at most $C\sum_{a>y}a^{-2}\le C/y$. Sum from the upper end and apply the maximal deviation bound of Section 5. In computing the mean, the error from using $b_r(a)$ in place of $\beta_a$ is bounded by $O(1/l)$, by $D(s)\le1/s^2$ and $|\beta_a-b_r(a)|\le C a/B^2$. Replacing the sum for each residue by an integral also costs $O(1/l)$, since both the endpoint value of $a f(b_r(a))/B^2$ on $a\ge l$ and the integral of the absolute value of its derivative are $O(1/l)$. Integration gives (12).

If also $y\le u=o(B)$, we may replace $1-e^{-b_r}$ in the logarithm by $b_r$ and then $\lambda$ by 1, the latter with error $O(t\log B)$. The right-hand side then equals
```math
(d+2)L-\log y-\tfrac12\sum_{r>0}\log\big(\theta_r+y^2/h^2\big)+o_{\Pr}(1).
```
Subtracting this from $dT/B^2$ gives (3). Substitute $y=t^{-s}$ for $0<s<3$. Monotonicity and continuity of the limit then give uniformity over the entire domain in (2).

With high probability, (2) places all interior weighted quantiles between $t^{-\delta}$ and $t^{-3+\delta}$ for sufficiently small $\delta>0$. Apply (3) at both $Q_q-1,Q_q$. Since $\Phi_t(Q_q)-\Phi_t(Q_q-1)=O(1/Q_q)$, we obtain (4). The fewest numerators needed in descending order to attain a sum of at least $(1-q)T$ lies between $\mathcal R(Q_q)$ and $\mathcal R(Q_q-1)$. For $d=1$, the ratios of both bounds to $B^2/Q_q$ tend to 1 in probability, proving the joint limit in Section 2.

## 7. Proof of the Brownian bridge limit and the number of entries needed for a given share of the weight

### 1. Fluctuations of the sum of squares

Write $x_a=a/B$. The centered process in the independent model is
```math
Z_t^0(z)=B^{-1/2}\sum_{x_a\le z} x_a^2\{n_a-f(\beta_a)\}.
```
Its variance function $B^{-1}\sum_{x_a\le z}x_a^4 D(\beta_a)$ converges uniformly to $V(z)$. This is a Riemann sum. For $a\ge 2d$ we have $\beta_a\gg x_a^2$, so the summand before the mesh factor is bounded for $x_a\le1$ and has a Gaussian tail thereafter. Among the finitely many smaller $a$, the numerator $d$ has been removed, and the others satisfy $\beta_a\gg t^2$. Similarly, the absolute centered moment of order $k$ of a geometric variable is at most $C_k e^{-\beta_a}/(1-e^{-\beta_a})^k$. After rescaling, the sums of the individual third and fourth absolute centered moments are $O(B^{-1/2}),O(B^{-1})$, respectively.

We have $Z_t^0(\infty)-Y_0\to0$ in mean square. The numerator weights differ by only $da-r(d-r)=O_d(a)$, and the variance of the difference is $O(B^{-5}\sum_a a^2D(\beta_a))=O(B^{-1})$. The covariances of $Z_t^0(z)$ with the components of $Y_m$ are nonnegative and bounded above by the corresponding untruncated covariances. Thus they all tend to zero by the joint covariance limit in Section 5. The third-moment bound gives joint normal convergence of the finite-dimensional distributions. In the limit, conditioning on (10) fixes the terminal value of a Brownian motion with variance clock $V(z)$ at zero. This gives $Z$, independently of $u$.

To pass from finite-dimensional convergence to convergence of the whole curve, partition $[0,\infty]$ into $n$ intervals of equal length in the variable $V$. Within each block and each interval, a maximal inequality bounds the fourth moment of the largest absolute centered increment by a constant times
```math
(\text{sum of variances on the interval})^2+\text{sum of individual fourth moments on the interval}.
```
The variance sum on each interval is at most $v/n+o(1)$. After summing over the intervals, the bound tends to zero as first $B\to\infty$ and then $n\to\infty$. By the block argument of Section 5, the maximum oscillation within intervals under conditioning can also be made arbitrarily small in probability. This proves process convergence in the uniform metric, including both endpoints.

We may retain jointly any fixed number of the variables $d^2 n_{(k+1)d}/B^2$. In the independent model they converge to the mutually independent variables $\xi_k/[k(k+1)]$, where the $\xi_k$ are mean-one exponentials. The finitely many terms involved contribute vanishingly little in mean square to $Z_t^0,Y_0$ and contribute nothing to $U$. Hence the limits are independent. The Fourier bounds of Section 5 preserve this joint limit. By [Section 4 of the proof on the number of exceptions](multiplicity-of-the-mode.md), these terms approximate the centered random part of $G_t$. After retaining the first $k_0$ terms the remaining variance in the independent model is $O(1/k_0+t^2)$, and we transfer the bound blockwise. Thus the limiting bridge is independent of $G$.

### 2. An extra term in the deterministic centering near the origin

First compute the independent mean of the sum of squares. Uniformly for $0\le z\le\infty$,
```math
\begin{aligned}
B^{-3}\sum_{a\le Bz}a^2 f(\beta_a)
&=\frac1d\sum_{r=0}^{d-1}\int_0^z x^2 f(\lambda x^2+t^2\theta_r)\,dx
+O(B^{-1}\log B)\\[0pt]
&=I(z)-\gamma t V(z)-2t C(z/t)+O(t^2).
\end{aligned} \tag{13}
```
For the first step, when $2d\le a\le B$, replace $\beta_a$ by $b_r(a)$. The error per term in $x_a^2 f$ is $O(1/a)$. Use a Gaussian tail bound beyond this range. The finitely many small entries contribute $O(B^{-1})$. For each residue the error in replacing a sum by an integral is $O(B^{-1})$, since $x^2 f(\lambda x^2+\delta)$ is uniformly bounded and has at most one peak.

For the second step, first set $\delta=0$ and expand to first order in $\lambda$. The integral of the second derivative is uniformly bounded. Now restore $\delta=t^2\theta_r>0$. Write $`f(s)=1/s+\{f(s)-1/s\}`$. The expression in braces changes the integral by $O(\delta)$ since its derivative is bounded near zero and is $O(s^{-2})$ at infinity. The reciprocal term changes it by exactly
```math
\int_0^z\left(\frac{x^2}{\lambda x^2+\delta}-\frac1\lambda\right)dx
=-\frac{\sqrt\delta}{\lambda^{3/2}}\arctan\frac{\sqrt\lambda\,z}{\sqrt\delta}.
```
Here replacing $\lambda$ by 1 changes the expression by only $O(t^2)$, giving (13).

For $r>0$, write $U_r(z)=\sum_{a\le Bz,\ a\equiv r\bmod d} n_a$. Uniformly,
```math
t^4 U_r(z)=\frac1{d\sqrt{\theta_r}}\arctan\frac{z}{t\sqrt{\theta_r}}+O_{\Pr}(t). \tag{14}
```
In computing the independent mean, shifting one lattice step and accounting for the endpoints gives an error of $O(t^{-2})$. Replacing $f$ by the reciprocal gives a total error of $O(B)$. Integrate and replace $\lambda$ by 1. The total independent variance is $O(B^2)$, so the maximal deviation multiplied by $t^4$ is $O_{\Pr}(t)$. The block argument again transfers the bound.

For an entry with numerator $a\equiv r\ne0$ the residue weight is exactly $`(Hm)_r-H_{rr}`$. Since each $`(Hy_*)_r=\theta_r/2>0`$, with probability tending to 1 all these weights exceed $d^2/4$ simultaneously, enough to offset any term with $a(a-d)<0$. By (14) and $`t^4m=y_*+O_{\Pr}(t)`$,
```math
B^{-3}\sum_{r>0}U_r(z)\{(Hm)_r-H_{rr}\}
=t C(z/t)+O_{\Pr}(t^2).
```
The remaining term $-da$ affects the entire curve by at most $dT/B^3=O_{\Pr}(B^{-1}\log B)$. Thus allocating the residue loss cancels exactly one of the two arctangent corrections in (13). Since $t^2=o(B^{-1/2})$, this proves (5).

**Checking the standard deviation.** Deducing an asymptotic equivalent for the variance from (5) also requires uniform integrability. When $y=t^4m$ lies in a fixed small neighborhood of $`y_*`$, follow [Section 3.3 of the relative error estimate](relative-error-bounds.md) and use $\vartheta_r=\pi^2/(4d^2 y_r^2)$ in place of $\theta_r$. For any nonnegative function $F$ of one block, first apply the local upper bound $C\Delta_t$ for an arbitrary target in the other block. Multiplying back by the counting weight and dividing by the total number of solutions bounds the contribution of this stratum to the expectation by
```math
C t^{3(d-1)}e^{-c\|u\|^2}\mathbb E_{\vartheta} F.
```
We need no lower bound on the probability of hitting a target far from the center. The new parameters still lie in a compact subinterval of the positive half-line. Center each block at its own new mean. The suprema of the centered sum-of-squares process and of $(U_r(z)-\mathbb E_{\vartheta}U_r(z))/B$ both have uniformly bounded fourth moments. For the latter use $\sum_q(t^2+t^6q^2)^{-4}=O(t^{-10})$ and the variance sum $O(B^2)$. The fourth-moment maximal inequality applies blockwise to both.

In the deterministic parts of (13) and (14), we have $`\vartheta-\theta=O(t\|u\|)`$ and $`y-y_*=tu`$. Returning to the centering in (5) therefore adds at most $`O(\sqrt B\,t^2\|u\|)`$. The fourth moment of $dT/B^{5/2}$ is also bounded, by [Section 5 of the proof on the number of exceptions](multiplicity-of-the-mode.md). Thus we can sum these bounds over $u$. Outside the neighborhood the proportion is exponentially small, and after removing the principal entries, $T$ and the multiplicities are all $O_d(W+1)$. Hence any fixed polynomial bound suffices. Filling out the sum simply restricts us to an event of probability tending to 1. Thus the supremum on the left of (5) has uniformly bounded fourth moment. In particular, we may pass to second moments.

### 3. The rank at which the cumulative weight reaches the threshold

On any fixed compact interval of $z$ bounded away from zero, integrate the tail of the sum-of-squares process with weight $x^{-2}$. We obtain the joint convergence
```math
\sqrt B\{\mathcal R(Bz)/B-R(z)+\gamma t C_1(z)\}
\Longrightarrow Y(z)=\int_{(z,\infty)}x^{-2}\,dZ(x). \tag{15}
```
Integration against the continuous limit here is defined by integration by parts. Since $x^{-2}$ is bounded and has bounded total variation on this tail, the map from the sum-of-squares process to (15) is a continuous linear operator in the uniform norm. Away from zero, expanding the independent mean in $t$ gives $R(z)-\gamma t C_1(z)+O(t^2+B^{-1})$.

Set $\widehat z=A_{J_\eta}/B$. Uniformity in (5) and strict monotonicity of $I$ imply $\widehat z\to z$ in probability. Each jump of the curve at a single value is $o_{\Pr}(B^{-1/2})$ because the centering functions in (5) and (15) and the limiting processes are continuous. Hence, however many tied entries we take, using either endpoint of the whole jump at the threshold makes a negligible error on the fluctuation scale.

More precisely, (5) first gives $\widehat z-z=O_{\Pr}(t)$. Near $z$ we have $`C(\widehat z/t)=P_*+O_{\Pr}(t)`$ and the quadratic remainder $`O_{\Pr}(t^2)`$ is negligible. Thus
```math
\sqrt B\left(\widehat z-z-\frac{t(P_*+\gamma V(z))}{I'(z)}\right)
\Longrightarrow-\frac{Z(z)}{I'(z)} .
```
Expanding (15) at $\widehat z$ and using $R'(z)/I'(z)=-1/z^2$ gives the limiting variable $Y(z)+Z(z)/z^2$ in (6). Before conditioning on the terminal value, the two integrals are over disjoint intervals. Their variances add to $C_2+V(z)/z^4$ and their sum has covariance $C_1+V(z)/z^2$ with the terminal value. Conditioning on this value gives the variance in (6). All these bounds and expansions hold uniformly for $\epsilon\le\eta\le1-\epsilon$. The corresponding $z$ ranges over a compact subinterval of the positive half-line, $I'$ has a positive lower bound and both processes are asymptotically uniformly equicontinuous. Integration by parts in $Y$ yields the process representation following (6). The assertion on the exceptional numerator sum follows by applying (12) on either side of $B\widehat z$.

## 8. Proof of the normal approximation for arbitrary intermediate ranks

Set $\Xi=\Xi_t(y)$. First consider
```math
X_t=\frac{\mathcal R(y)-m_t(y)}{\sqrt\Xi},\qquad y=y_j.
```
From any subsequence take a further subsequence along which $y/B,y/h$ both have limits in $[0,\infty]$. By (11) and the subsequent tail bounds, in the independent model $\mathbb E_0 X_t=o(1)$ and $`\operatorname{Var}_0 X_t\to1`$. More precisely, the standardized error in the mean is $O(y^{-1/2})$ for $y\le B$ and $O(j^{-1/2})$ for $y>B$. The third absolute centered moment of one term is at most $C(1+f(\beta_a))$ times its variance. Thus the sum of the standardized third absolute moments is
```math
O\left(\frac{1+B^2/y^2}{\sqrt\Xi}\right)=o(1)
```
(For $y>B$, use $\Xi\asymp j$.) Hence $X_t,Y_0,Y_m$ admit a joint normal approximation. It remains to compute the cross-covariances.

**Covariance with the energy.** When $y/B\to z\in(0,\infty)$, Riemann sums give
$`\operatorname{Cov}_0(X_t,Y_0)\to C_1(z)/\sqrt{C_2(z)}`$.
When $y=o(B)$, use $\sum_{a>y}a^2D(\beta_a)\ll B^4/y$ to bound the covariance by $O(\sqrt{y/B})$. When $y/B\to\infty$, the contribution to the variance of $Y_0$ from $a>y$ tends to zero, so the covariance also tends to zero by Cauchy–Schwarz.

**Covariances with the nonzero residue classes.** Component $r$ is
```math
\frac1{B\sqrt\Xi}\sum_{a>y,\ a\equiv r\bmod d}D(\beta_a).
```
If $y/B$ is bounded away from zero, this is at most $O(B^{-1/2})$. When $y=o(B)$, the numerator is at most $C B^4/\max(y,h)^3$ since $\beta_a\gg(a^2+h^2)/B^2$ in this residue class. Thus the covariance tends to zero when $y/h$ tends to either zero or infinity. If $y/h\to w\in(0,\infty)$, put $a=h x$. Then $h\beta_a\to x^2+\theta_r$. Dividing the numerator by $h^3=B^2$ gives a limit of $L_r(w)$, and $\Xi/B^2\to\sum_{i=0}^{d-1}L_i(w)$. Thus the covariance tends to $c_r$.

The conditional rule of Section 5 now gives three cases. When both cross-covariances vanish in the limit, the standard normal law persists. When the covariance with the energy has a nonzero limit, conditioning on zero deviation gives (8). When the covariances with the residue counts have a nonzero limit, the limiting law given $u$ is
```math
N\!\left(c^{\mathsf T}V_m^{-1}(u-\mu),\ 1-c^{\mathsf T}V_m^{-1}c\right).
```
Averaging over the normal limit of $u$ then gives (9). All these variances are strictly positive. In (8) the energy still has positive variance from $x<z$, and in (9) the zero residue class still contributes independent positive variance.

Finally, invert the count to obtain the rank. For $y\le B$ we have $s_j\asymp\sqrt y$, and for $y>B$ we have $s_j\asymp B/((y/B)\sqrt j)$. Hence $s_j\to\infty$ and $s_j=o(y)$. Set $y'=y+x s_j$ with $x$ fixed. Then
```math
\Xi_t(y')/\Xi\to1,\qquad
m_t(y')=j-x\sqrt\Xi+o(\sqrt\Xi).
```
Indeed, on this interval the logarithmic derivatives of $\rho_t$ and $\Xi_t$ are both $O(1/y+y/B^2)$ in absolute value, and this bound times $s_j$ tends to zero. Repeating the conditional calculation at $y'$ leaves all limiting covariances unchanged. The identity
$`\{A_j\le y'\}=\{\mathcal R(y')\le j-1\}`$ together with $\Xi\to\infty$ gives (7)–(9).

## 9. Predicting the weighted median from the exceptional numerator sum

Consider first the integral branch. If the exceptional numerator sum $T$ of the sampled solution is known, use
```math
\widehat Q=B\sqrt{-\log(1-e^{-T/B^2})}
```
to predict the cutoff at which the cumulative sum of exceptional numerators in ascending order reaches half its total. Then
```math
\boxed{\quad\frac{Q_{1/2}-\widehat Q}{\sqrt{\widehat Q}}\Longrightarrow N(0,1).\quad} \tag{16}
```
Given only the target, the entry at the cutoff fluctuates on the scale $\sqrt B$. Given also the value of $T$ for the sampled solution, the prediction error fluctuates on the smaller scale $B^{1/4}$. This is **the distribution of the prediction error for a random solution**. We make no claim of uniformity after conditioning separately on each integer $T$.

More generally, for $0<q<1$ let $\widehat Q_q$ be the unique positive root of
```math
M_t(y):=\int_y^\infty a\rho_t(a)\,da
=-\frac{B^2}{2d\lambda}\sum_{r=0}^{d-1}\log(1-e^{-b_r(y)})=(1-q)T.
```
Write $`q_*=2/(d+2)`$. For $`q<q_*`$ take $\kappa=1/d$, and for $`q>q_*`$ take $`\kappa=1`$. Then
```math
\frac{Q_q-\widehat Q_q}{\sqrt{\widehat Q_q/\kappa}}
\Longrightarrow N(0,1). \tag{17}
```
When $`d=1`$ we may also take $`\kappa=1`$ at $`q=q_*`$. For any finite collection of distinct such $q$, the limiting normal variables are mutually independent and independent of $G$ and the bridge in (5). Thus the same $G$ determines the leading shifts of the quantiles in Section 2. Once we subtract these shifts, the smaller prediction errors can fluctuate independently.

**Proof and transition point.** Let $Y=t^{-s}$, where $s$ is the unique point at which the limiting curve in (2) takes the value $q$. By the deterministic expansions in (4) and (12),
```math
(Q_q/Y,\widehat Q_q/Y)\Rightarrow(U,U),\qquad
\lim_{t\to0}\{\Phi_t(YU)-q(d+2)L\}=q c_0-(1-q)G.
```
The last equation defines the random variable $U>0$. As a function of $U$ the left-hand side is $\log(U/d)$, $\log(U/d)+\frac12\sum_{r>0}\log(1+U^2/\theta_r)$ or $d\log U+c_0$ in the three cases $`q<q_*,q=q_*,q>q_*`$, respectively. Each function is strictly increasing and maps onto the real line. The expansions for fixed $U$ are uniform on compact subintervals of the positive half-line and hence can be inverted.

On compact subintervals of the positive $z$-axis consider the process
```math
D_{t,q}(z)=\frac{\sqrt Y}{B^2}
\left\{\sum_{a>Yz} a n_a-M_t(Yz)\right\}.
```
The error in the independent mean is $O(Y^{-1/2})$, by the proof of (12). Put
```math
g_r(x)=\lim_{t\to0}\frac1{x^2+(h/Y)^2\theta_r},\qquad
\bar g(x)=\frac1d\sum_{r=0}^{d-1}g_r(x)
```
(Here $g_0(x)=x^{-2}$.) In the independent model a Riemann sum with $a=Yx$ gives the limiting covariance
```math
K_q(z,z')=\frac1d\sum_{r=0}^{d-1}\int_{\max(z,z')}^\infty x^2 g_r(x)^2\,dx .
```
The tail is bounded by $C/x^2$. For $k=3,4$ the sum of the individual absolute centered moments of order $k$ after rescaling is at most $C Y^{k/2}\sum_{a>Yz}a^{-k}=O(Y^{1-k/2})$. As in Section 7, use the third moments for normal approximation and a fourth-moment maximal inequality for tightness.

The covariances with $Y_0$ and with the sum-of-squares process are both $O(\sqrt{Y/B}(1+\log(B/Y)))$. This follows by summing $a^3D(\beta_a)\ll B^4/a$ for $a\le B$ and using a Gaussian tail bound thereafter. For two distinct quantiles, label their scales so that $Y_1=o(Y_2)$. The covariance of the two processes is $O(\sqrt{Y_1/Y_2})$. The covariance with component $r$ of $Y_m$ is
```math
\frac{\sqrt Y}{B^3}\sum_{a>Yz,\ a\equiv r\bmod d}aD(\beta_a)
=O\left(\frac{B\sqrt Y}{\max(Y,h)^2}\right).
```
Only for $Y=h$ can this fail to tend to zero, in which case the limit is
$`c_r(z)=d^{-1}\int_z^\infty x(x^2+\theta_r)^{-2}\,dx=1/(2d(z^2+\theta_r))`$.
These processes omit all fixed small numerators, so we may retain the independent variable $G$ jointly as in Section 7.

Apply the conditional rule of Section 5. When $Y\ne h$ the limiting process $D_q$ is centered Gaussian with covariance $K_q(z,z')=\kappa/\max(z,z')$. When $Y=h$, condition as in (9) and then integrate over $u$. The process $D_q$ is Gaussian with mean and covariance given respectively by
```math
\begin{aligned}
&c(z)^{\mathsf T}V_m^{-1}(R_m^{-1}b-\mu),\\[0pt]
&K_q(z,z')+c(z)^{\mathsf T}
(V_m^{-1}R_m^{-1}V_m^{-1}-V_m^{-1})c(z').
\end{aligned}
```
All these processes are mutually independent and independent of $G,Z$.

We have $Y^2\rho_t(Yz)/B^2\to\bar g(z)$ uniformly on compact subintervals of the positive half-line, and $M_t'(y)=-y\rho_t(y)$. Moreover, $Q_q$ is the first threshold above which the sum of exceptional numerators is at most $(1-q)T$. Thus
```math
\frac{Q_q-\widehat Q_q}{\sqrt Y}\ \Longrightarrow
\ \frac{D_q(U)}{U\bar g(U)}. \tag{18}
```
More explicitly, divide both quantiles by $Y$ and first restrict them to a common compact subinterval of the positive half-line. The largest jump of the process tends to zero in probability, so $`\sqrt Y\{M_t(\widehat Q_q)-M_t(Q_q)\}/B^2=D_{t,q}(Q_q/Y)+o_{\Pr}(1)`$. Apply the mean value theorem and asymptotic equicontinuity of the process, then remove the compact restriction to obtain (18).

When $`q\ne q_*`$ or $`d=1`$, we have $`\bar g(U)=\kappa/U^2`$. Conditional on $`U`$ the limit in (18) is $`N(0,U/\kappa)`$. With $`\sqrt{\widehat Q_q/\kappa}`$ as the new scale the conditional law is independent of $`U`$, giving (17) and the stated independence. For $`d>1,\ q=q_*`$ we retain (18). This includes the weighted median for $d=2$.

**Joint prediction of the number of entries required.** Let $J^T_q$ be the smallest number of numerators needed in descending order to attain a sum of at least $(1-q)T$. Throughout the range of (17),
```math
\boxed{\quad
\left(\frac{Q_q-\widehat Q_q}{\sqrt{\widehat Q_q/\kappa}},
\frac{\widehat Q_q^{3/2}}{B^2\sqrt\kappa}
\{J^T_q-m_t(\widehat Q_q)\}\right)
\Longrightarrow N\!\left(0,
\begin{pmatrix}1&-1/2\\-1/2&1/3\end{pmatrix}\right).
\quad} \tag{19}
```
Underestimating the cutoff tends to go together with overestimating the number of entries required. The two limiting errors have correlation $-\sqrt3/2$.

To prove this, integrate the tail sum of numerators by parts. This gives the exact identity
```math
\frac{Y^{3/2}}{B^2}\{\mathcal R(Yz)-m_t(Yz)\}
=\frac{D_{t,q}(z)}z-\int_z^\infty D_{t,q}(x)\,\frac{dx}{x^2}.
```
We may pass to the process limit here. Indeed, the maximal inequality used for (12) gives $\sup_{x\ge b}|D_{t,q}(x)|=O_{\Pr}(b^{-1/2})$, allowing the tail integral to be truncated. Put $z=Q_q/Y$ and expand $m_t(Q_q)$ at $\widehat Q_q$. Since $m_t'=-\rho_t$, the change from (18) exactly cancels the limit $D_q(U)/U$ of the first term. Ties affect at most one jump, negligible after rescaling. Thus
```math
\frac{Y^{3/2}}{B^2}\{J^T_q-m_t(\widehat Q_q)\}
\Longrightarrow-\int_U^\infty D_q(x)\,\frac{dx}{x^2}.
```
In the setting of (17), conditional on $U$, the process $D_q(1/s)$ has the law of $\sqrt\kappa$ times a standard Brownian motion. The two limits in (19) thus have the joint law of the terminal value of standard Brownian motion on $[0,1]$ and the negative of the integral of its path. The identities $`\int_0^1 s\,ds=1/2`$ and $`\int_0^1\int_0^1\min(s,r)\,ds\,dr=1/3`$ give the covariance matrix.

## 10. Short numerical checks

The first code block recomputes the constants for $\eta=1/2$ by composite Simpson quadrature. It then uses integer dynamic programming to count solutions in the opening example. Only the integral branch occurs at this target. After deleting the ones, every exceptional numerator sum is at most $2\ell=100000$, so every partition into triangular numbers can be completed to the required numerator sum. If $P[s]$ counts partitions of $s$ into triangular numbers and $b_a=\binom a2$, then the total number of occurrences of numerator $a$ is $\sum_{k\ge1}P[\ell-kb_a]$, taking out-of-range terms as zero. Let $X$ be the total contribution to the deficit from entries above the threshold and put $g_j=\sum_{a>\mathrm{cut},\ b_a\mid j} b_a$. Mark each occurrence of such a numerator by $e^{s b_a}$. Differentiating the generating function twice with respect to $s$ and evaluating at zero gives
```math
P[\ell]\,\mathbb E X^2
=\sum_{j\ge1} jg_j P[\ell-j]+\sum_{i,j\ge1}g_i g_j P[\ell-i-j].
```
This allows us to compute the standard deviation of the share of the deficit contributed above a fixed threshold directly, without sampling. The code uses only the Python standard library.

~~~python
from math import expm1, sqrt, log, isqrt
def fun(x):
    if x==0: return [1,1,0,0,0]
    f=1/expm1(x*x); D=f*(1+f)
    return [x*x*f,x**4*D,f,x*x*D,D]
def I(i,a,b,n=12000):
    h=(b-a)/n
    return h/3*sum((1 if j in (0,n) else 2 if j%2==0 else 4)*fun(a+j*h)[i] for j in range(n+1))
K,V=I(0,0,10),I(1,0,10)
l,r=0.,2.
for _ in range(50):
    z=(l+r)/2
    if I(0,0,z)<K/2:l=z
    else:r=z
F=I(1,0,z);R,C,D=(I(i,z,10) for i in (2,3,4))
print(K,V,z,R,-.5*log(-expm1(-z*z)),sqrt(D+F/z**4-(C+F/z**2)**2/V))
n=50000; B=(2*n/K)**(1/3); cut=int(z*B)
P=[1]+[0]*n
for a in range(2,isqrt(2*n)+2):
    h=a*(a-1)//2
    for j in range(h,n+1):P[j]+=P[j-h]
g={}; s=r=0
for a in range(cut+1,isqrt(2*n)+2):
    h=a*(a-1)//2
    for j in range(h,n+1,h):
        g[j]=g.get(j,0)+h
        r+=P[n-j]; s+=j*h*P[n-j]
u=sum(w*P[n-j] for j,w in g.items())
s+=sum(w*v*P[n-i-j] for i,w in g.items() for j,v in g.items() if i+j<=n)
print(cut, r/P[n], u/(P[n]*n),sqrt(s/P[n]-(u/P[n])**2)/n,sqrt(F*(1-F/V)/B)/K)
~~~

The program should print two lines. The first gives $K,v,z,R(z)$, the coefficient of the exceptional numerator sum and $\sigma$ in (6), in that order. The second is approximately

~~~text
27  29.021896  0.515110  0.081468  0.081879
~~~

Here 27 is the largest integer below the cutoff, so the code starts accumulating at 28. The remaining four entries give the mean count, the mean share of the deficit, the exact standard deviation of that share and its approximation from (5). This example checks only a fixed threshold and gives no uniform finite-sample error bound.

**The convergence rate for the weighted median needs a separate check.** In the same integral example, the standardized prediction error in (16) has mean about $0.64$ and standard deviation about $0.74$ in 16,000 simulations. Both still differ appreciably from the limiting values $0,1$. The finite example for (5) therefore gives no reason to expect equal accuracy for every approximation. The following simulation continues the preceding code and requires NumPy. Draw independent geometric multiplicities for $a\ge3$ and let $u$ be the remaining deficit. If $u<0$, discard the draw. Otherwise add $u$ copies of 2 and accept with probability $e^{-2u/B^2}$. The unnormalized probability of each multiset meeting the deficit condition exactly contains the same factor $e^{-2\ell/B^2}$, so all retained multisets are equally likely.

~~~python
import numpy as np
rng=np.random.default_rng(198704)
a=np.arange(3,isqrt(2*n)+2)
h=a*(a-1)//2
p=-np.expm1(-2*h/B**2)
out=[]
while len(out)<16000:
    m=rng.geometric(p,(1500,len(p)))-1
    u=n-m@h
    ok=(u>=0)&(rng.random(len(u))<=np.exp(-2*np.maximum(0,u)/B**2))
    t=np.column_stack([2*u[ok],m[ok]*a]).cumsum(axis=1)
    q=2+(2*t>=t[:, -1:]).argmax(axis=1)
    q0=B*np.sqrt(-np.log(-np.expm1(-t[:,-1]/B**2)))
    out.extend((q-q0)/np.sqrt(q0))
print(np.mean(out[:16000]),np.std(out[:16000]))
~~~

[Largest coordinate](../../06-random-sampling/largest-coordinate-of-a-random-optimizer.md) · [Distinct values and frequencies](distinct-values-in-random-optimizers.md) · [Number of exceptions and exceptional numerator sum](multiplicity-of-the-mode.md) · [Relative lattice counts](relative-error-bounds.md)
