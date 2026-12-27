# Distributions of the principal multiplicity and exception count in a random exact optimizer

The [number of distinct values](distinct-values-in-random-optimizers.md) counts each positive value once. Here we count entries with multiplicity and distinguish removing the specified principal value from removing a most frequent value. For instance, in $(2,2,2,1,1)$ on the integer lattice, removing the specified principal value 1 leaves three entries, while removing the most frequent value 2 leaves two. We prove that in the limit below the two counts agree with probability tending to 1.

First fix a target $M$ and a lattice $x_i=a_i/\sqrt d$ with positive integer $a_i$ and $1\le d\le7$. Prescribe the numerator sum $p$ and objective $\sum_{i<j}\lfloor a_i a_j/d\rfloor=M$. Sample uniformly among the admissible multisets of positive entries, ignoring permutations and zeros. For $d=4$ take even $p$ and count only solutions containing an odd numerator. Section 2 combines lattices at the same minimum sum.

**Almost every entry equals $\sqrt d$.** With multiplicity the remaining entries number about $W^{2/3}$, but substantial fluctuations persist even after division by this scale. Together they displace about $W^{2/3}\log W$ principal entries. This shortfall and the shortfall in the total number of entries differ only by the exception count, yet they have different centered limiting laws.

## 1. Joint limit of three counts

Let $N$ count principal entries $\sqrt d$ in the sampled solution, $R$ the other positive entries, $L=N+R$ all positive entries and $T$ the **sum of the numerators** of all exceptions. Here $N$ is a multiplicity, distinct from the exact optimizer count $N(M)$. The exceptions sum to $T/\sqrt d$, which divided by the principal value gives $T/d$. We always have
```math
p/d-N=T/d,\qquad p/d-L=T/d-R.
```
Suppose $W=p(p-d)-2dM\to\infty$ and $W\le2p$. Use the constants from the [relative error estimate for counts](relative-error-bounds.md)
```math
A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad
t=\left(\frac A{2W}\right)^{1/9},\qquad
s=d^2t^6,\qquad
c=(d+2)\log(1/t)-\log d-\frac12\sum_{r=1}^{d-1}\log\theta_r.
```
Here $H_{ru}=ru\bmod d$, $c_d=\pi^2/(4d^2)$, $`y_*`$ uniquely minimizes $`y^{\mathsf T}Hy+c_d\sum_r1/y_r`$ in the positive orthant and $`\theta_r=c_d/y_{*,r}^2`$. For $d=1$ the sum is empty and $c=3\log(1/t)$.

Take independent unit-rate exponentials $\xi_1,\xi_2,\ldots$ and let $\gamma_{\mathrm{E}}$ be Euler's constant. Then
```math
\boxed{\left(sR,\ s(p/d-N)-c,\ s(p/d-L)-c\right)
\ \Longrightarrow\ (X,G,G-X),} \tag{1}
```

```math
X=\sum_{k\ge1}\frac{\xi_k}{k(k+1)},\qquad
G=\gamma_{\mathrm{E}}+\sum_{k\ge1}\frac{\xi_k-1}{k}.
```
Both series converge almost surely and in mean square. The second quantity in (1) is exactly $`d\,t^6T-c`$. All mixed moments of fixed orders converge as well. The limiting variables are independent of the Gaussian limit for nonzero residue multiplicities from Section 3 of the [relative error estimate](relative-error-bounds.md).

| Limiting variable | Distribution function | Mean | Variance |
|---|---|---:|---:|
| $X$ | $\sum_{k\ge0}(-1)^k(2k+1)e^{-k(k+1)x}$ for $x>0$, zero otherwise | $1$ | $\pi^2/3-3$ |
| $G$ | $\exp(-e^{-x})$ | $\gamma_{\mathrm{E}}$ | $\pi^2/6$ |
| $G-X$ | $(1+e^{-x})\exp(-e^{-x})$ | $\gamma_{\mathrm{E}}-1$ | $\pi^2/6-1$ |

In particular,
```math
\mathbb ER=\frac{1+o(1)}s,\qquad
\mathbb EN=\frac pd-\frac{c+\gamma_{\mathrm{E}}+o(1)}s,\qquad
\mathbb EL=\frac pd-\frac{c+\gamma_{\mathrm{E}}-1+o(1)}s .
```
We have $\operatorname{Cov}(G,G-X)=1$. The two marginal laws coincide with the centered limits of the largest and second-largest among many independent exponential observations. Their joint law here must use the same sequence $\xi_k$ as in (1). For instance, the limiting difference $X$ of the two shortfalls has variance only about $0.290$.

A more detailed description is available. Let $n_a$ be the multiplicity of numerator $a$. After removing numerator $d$ the entire sequence $`(s n_a)_{a\ne d}`$ converges in distribution in $`\ell^1`$. The limit equals $`\xi_k/[k(k+1)]`$ at $`a=(k+1)d`$ and zero elsewhere. Thus the value $`2\sqrt d`$ alone accounts for half the **expected number** of exceptions. The observed fraction converges to the random variable $`\xi_1/(2X)`$. Since $`p\ge W/2`$ we have $`R=o_{\mathbb P}(p)`$ and $N/(p/d)\to1$ in probability, so $\sqrt d$ is the unique mode with probability tending to 1.

## 2. Sampling among all exact optimizers at a fixed target

Let $g(M)$ be the minimum sum and $F(t)$ the maximum, under $T(x)\le t$, of $\Phi(x)$. Along zero-offset plateaus suppose $\ell=F(g(M))-M\to\infty$. Fix the target before sampling uniformly among all exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Pooling all exact optimizers for $1\le M\le X$ instead weights targets by their counts. See [power sums and sampling](pooled-counts-and-limit-laws.md).

- For nonintegral minimum sum $p/\sqrt d$ with $d=2,3,5,6,7$, apply the preceding results directly. For $d=2$ the two possible additional solutions have vanishing probability. By Section 2 of the [pointwise estimate](../../03-growth-and-records/pointwise-bounds.md), $W=2d\ell+O_d(1)$, which can be replaced by $2d\ell$ in the limit.
- For integral minimum sum $k$ there are two branches. The integral branch uses $(d,p,W)=(1,k,2\ell)$ with principal value 1. The half-integral branch with a nonintegral entry uses $(4,2k,8\ell-4k)$ with principal value 2. Their selection probabilities are $\mathcal B_d(W)/(\mathcal B_1(2\ell)+\mathcal B_4(8\ell-4k))+o(1)$, where $\mathcal B_d$ is defined in (1) of the [relative error estimate](relative-error-bounds.md) and taken as zero for nonpositive arguments. Ignore the second branch if its $W$ stays bounded. When both probabilities are substantial, $L/k$ concentrates near 1 and $1/2$. Using the appropriate $s,c,p/d$ for the selected branch gives the same limit in (1).

For bounded deficits or other plateau types use the exact classification. The limits above apply only to zero-offset plateaus with deficit tending to infinity.

## 3. Using independent variables after fixing the objective

First sample uniformly from the $B_{d,j}(W)$ multisets without numerator $d$ in the [relative error estimate](relative-error-bounds.md), with $j=p\bmod d$. For now omit the restriction $T\le p$. We use the local estimates of Section 3 there and Section 1 of the [successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md), detailing the steps needed for additional statistics.

Write $a=r+dq$ with $0\le r<d$. For $r=0$ take $q\ge2$ and otherwise $q\ge0$. Denote multiplicities by $n_{r,q}$. For $r>0$ write $U_r=\sum_q n_{r,q}$ and put
```math
e_{r,q}=d\binom q2+rq,\qquad S=\sum e_{r,q}n_{r,q},\qquad
E(m)=\frac{W-m^{\mathsf T}Hm+\sum_r(r(d-r)+H_{rr})m_r}{2d}.
```
Take $`\lambda=1-4(y_*^{\mathsf T}Hy_*)t/(3A)`$, $`h=d\sqrt\lambda\,t^3`$ and $\theta_0=0$. Initially take independent multiplicities with geometric laws starting at zero and ratios $e^{-\beta_{r,q}}$, where
```math
\beta_{r,q}=2d\lambda t^6e_{r,q}+t^2\theta_r
=h^2 q(q-1+2r/d)+t^2\theta_r.
```
Given $S=E(m),U=m$, all multiplicity sequences on this stratum have equal probability. Here $m$ satisfies the corresponding congruence, with an odd numerator also required when $d=4$.

Write $`u=t^3(m-t^{-4}y_*)`$ and $D_t=t^{15/2+3(d-1)}$. For $u$ in any fixed bounded set the conditioning event has probability of order $D_t$, by (7) of the [relative error estimate](relative-error-bounds.md). The next two results hold uniformly for such $u$.

**Fixing finitely many zero-residue multiplicities.** Set aside $n_{0,2},\ldots,n_{0,K+1}$. The remaining variables still satisfy the same local estimate. The removed variables contribute $O_K(t^{3/2})$ in mean-square norm to $t^{15/2}S$ and nothing to $U$. Also the indices $q$ needed in both frequency estimates (8) and (9) of the successive ratio proof tend to infinity. For bounded $s n_{0,q}$ of the reserved variables, the probability that the rest hit the shifted target divided by the original hit probability is uniformly $1+o(1)$. For arbitrary shifts this ratio is $O(1)$ since the absolute Fourier integral is $O(D_t)$. Truncating large values and then removing the truncation gives under the conditional law
```math
(s n_{0,k+1})_{1\le k\le K}\ \Longrightarrow
\ \left(\frac{\xi_k}{k(k+1)}\right)_{1\le k\le K}. \tag{2}
```

**Controlling sums of many variables.** Split the indices into two blocks, each alone giving the hit probability bound $O(D_t)$ at any target. In the first take residue 1 for $J\le q\le2J$ (residue 0 when $d=1$) and all nonzero residues for $K_0\le q\le2K_0$, where $J=\lfloor t^{-3}\rfloor$ and $K_0=\lfloor t^{-2}\rfloor$. The complementary second block contains the corresponding intervals with all endpoints multiplied by 3. Apply (8) and (9) of the successive ratio proof separately to the two blocks. Changes of constants do not affect the result.

If a nonnegative variable $Y$ depends only on one block, fix that block and let the other hit the remaining target. This gives
```math
\mathbb E[Y\,\mathbf1_{\{S=E(m),\,U=m\}}]\le C D_t\,\mathbb E Y . \tag{3}
```
Thus expectation bounds for nonnegative sums and second moment bounds for centered linear sums transfer from the independent model to the conditional one up to a bounded factor. For the latter, split the sum into blocks, center each by its independent mean and use $(a+b)^2\le2a^2+2b^2$. This avoids division directly by a very small hit probability.

## 4. Which terms contribute fluctuations and which only shift the center?

Compute expectations and variances in the independent model first. Write
```math
R_r=\sum_q n_{r,q},\qquad Z_r=\sum_q(q+r/d)n_{r,q},
\qquad R=\sum_r R_r,\quad T/d=\sum_r Z_r .
```

### 1. Numerators divisible by $d$

By $1/(e^x-1)\le1/x$ and $e^x/(e^x-1)^2\le1/x^2$,
```math
s\sum_{k>K}\mathbb E n_{0,k+1}\ll\sum_{k>K}\frac1{k(k+1)},\qquad
s^2\sum_{k>K}(k+1)^2\operatorname{Var} n_{0,k+1}
\ll\sum_{k>K}\frac1{k^2}.
```
Applying (2) and (3) and letting $K\to\infty$ gives the conditional joint limit
```math
(sR_0,\ s(Z_0-\mathbb E Z_0))\ \Longrightarrow\ (X,G-\gamma_{\mathrm{E}}).
```

For the mean numerator sum put $f(v)=v/(e^v-1)$ with $f(0)=1$. Then
```math
s\mathbb E Z_0=\lambda^{-1}\sum_{k\ge1}\frac{f(h^2 k(k+1))}{k}
=3\log(1/t)-\log d+\gamma_{\mathrm{E}}+o(1). \tag{4}
```
To prove the latter equality, replace $k(k+1)$ by $k^2$ first. The difference in the first $K$ terms tends to zero. Monotonicity of $f$ and telescoping bound the remaining difference by $1/K$. Subtracting the harmonic sum $\sum_{k\le1/h}1/k$ leaves a Riemann sum tending to
```math
\int_0^\infty\frac{f(x^2)-\mathbf1_{x\le1}}x\,dx
=\frac12\lim_{\epsilon\downarrow0}
\left[-\log(1-e^{-\epsilon})+\log\epsilon\right]=0.
```
The integrand is $O(x)$ at zero and decays exponentially in the tail. Finally $\lambda=1+O(t)$ gives (4).

### 2. Each remaining residue

Fix $r>0$ and set $\eta=t^2\theta_r$. Since $\beta_{r,q}\gg t^2+t^6 q^2$,
```math
s\mathbb E R_r=O(t^2),\qquad
s^2\operatorname{Var}Z_r\ll t^{12}\sum_{q\ge0}
\frac{(q+1)^2}{(t^2+t^6q^2)^2}=O(t^2).
```
The mean of $Z_r$ must nevertheless be retained. Direct integral comparison gives
```math
\begin{aligned}
s\mathbb E Z_r
&=\lambda^{-1}\int_0^\infty\frac{x\,dx}{e^{x^2+\eta}-1}
+O(h^2/\eta+h/\sqrt\eta)\\[0pt]
&=-\frac1{2\lambda}\log(1-e^{-\eta})+o(1)
=\log(1/t)-\tfrac12\log\theta_r+o(1). \tag{5}
\end{aligned}
```
Specifically, for $q\ge1$ bound $q(q-1+2r/d)$ between $(q-1)^2$ and $(q+1)^2$. Shifting one step changes the numerator and endpoints at a cost of at most a constant times $h^2\sum_{q\ge0}(\eta+h^2q^2)^{-1}$. The remaining rectangle rule error is at most the step $h$ times the total variation of the integrand, which increases then decreases with peak $O(1/\sqrt\eta)$.

Equation (3) transfers the two small error estimates to the conditional law. Adding (4) and (5) gives exactly $s\mathbb E(T/d)=c+\gamma_{\mathrm{E}}+o(1)$. Combining with the joint limit for residue zero gives $`(sR,d\,t^6T-c)\Rightarrow(X,G)`$, and the tails of the multiplicity sequence are uniformly negligible in $\ell^1$ norm. This holds uniformly for bounded $u$ and is independent of $u$. The integrable bound from Section 3 of the [relative error estimate](relative-error-bounds.md) removes the restriction on $u$ and proves independence from the Gaussian limit of $u$.

## 5. Completing the sum and checking laws and moments

**Critical range for the sum constraint.** Let $j=p\bmod d$. Among the [multisets after removal of principal entries](relative-error-bounds.md) counted by $B_{d,j}(W)$ we can restore principal entries precisely when $T\le p$, with unique completion. Thus writing $G_d(p,M)$ for the count at prescribed numerator sum and objective, we have
```math
\boxed{\frac{G_d(p,M)}{B_{d,j}(W)}
=\exp\!\left(-e^{-x}\right)+o(1),\qquad x=d\,t^6 p-c .} \tag{6}
```
Here we need only $W\to\infty$ with the appropriate residue condition. The error is an **absolute error** uniform over all critical locations, since the limiting distribution function is continuous and $j$ has finitely many choices. If $x\to x_0\in\mathbb R$ the retained solutions have limiting law (1) conditional on $G\le x_0$. For $W\le2p$ we have $x\gg t^{-3}$, so (6) tends to 1. After completion $N=(p-T)/d$ and $L=N+R$ give (1).

**Distribution functions.** Take $n$ independent unit-rate exponential observations. By memorylessness the spacings of the ordered observations starting from zero are independent exponentials of successive rates $n,n-1,\ldots,1$. Thus $\sum_{k=1}^n\xi_k/k$ has the law of the maximum and $\sum_{k=1}^{n-1}\xi_k/(k+1)$ that of the second largest. Subtracting $\log n$ from each gives limits $G$ and $G-X$ respectively. The latter uses
```math
G-X=\gamma_{\mathrm{E}}-1+\sum_{k\ge1}\frac{\xi_k-1}{k+1}.
```
Counting samples in which zero or at most one observation exceeds $\log n+x$ gives the two distribution functions in the table. These comparisons identify only the marginal laws.

For $X_n=\sum_{k=1}^n\xi_k/[k(k+1)]$ expand the Laplace transform $\prod_{k=1}^n k(k+1)/(z+k(k+1))$ into partial fractions. The coefficients at the simple poles give
```math
\Pr(X_n>x)=\sum_{k=1}^n(-1)^{k-1}(2k+1)
\frac{n!(n+1)!}{(n-k)!(n+k+1)!}\,e^{-k(k+1)x}.
```
The factorial ratio is at most 1 and tends to 1 for fixed $k$. Passing to the limit termwise for $x>0$ gives the first row of the table. The independent series give moments of all orders, for example
```math
\operatorname{Cov}(G,G-X)=\sum_{k\ge1}\frac1{k(k+1)}=1,\qquad
\operatorname{Var}X=\sum_{k\ge1}\frac1{k^2(k+1)^2}=\frac{\pi^2}3-3.
```
For a direct calculation of the joint transform take $a+b=1+z,\ ab=z+w$. For $z,w$ near zero,
```math
\mathbb E e^{-zG-wX}=\Gamma(1+a)\Gamma(1+b).
```
Indeed, the product truncated at $n$ is $e^{z(\sum_{k=1}^n1/k-\gamma_{\mathrm{E}})}\prod_{k=1}^n k(k+1)/[(k+a)(k+b)]$. Express the finite product using gamma functions and take the limit. The product converges uniformly near zero and remains bounded when the parameters are doubled.

**Justifying moment convergence.** We supply the step beyond weak convergence. First restrict $y=t^4m$ to a fixed small neighborhood of $`y_*`$. As in Section 3, step 3 of the [relative error estimate](relative-error-bounds.md), use $\vartheta_r=c_d/y_r^2$ in place of $\theta_r$. The parameters stay in compact positive intervals, so (3) holds uniformly. The independent means of $sR$ and $sT/d-c$ are uniformly bounded. Using $\vartheta_r$ in (5) causes only a bounded shift.

For either quantity the individual weights are $w_{r,q}=s$ or $s(q+r/d)$. Here $\beta_{r,q}$ uses the new marking parameters. By the estimates of Section 4,
```math
\sup_{r,q} w_{r,q}/\beta_{r,q}=O(1),\qquad
\sum_{r,q}(w_{r,q}/\beta_{r,q})^2=O(1).
```
In either block consider the log moment generating function of the centered weighted sum at a small parameter $\delta$. Its first derivative vanishes at zero and its second derivative is
```math
\sum_{\text{in the block}} w_{r,q}^2
\frac{\exp(\beta_{r,q}-\delta w_{r,q})}
{(\exp(\beta_{r,q}-\delta w_{r,q})-1)^2}
\le 4\sum_{r,q}(w_{r,q}/\beta_{r,q})^2.
```
Thus each centered block has uniformly bounded absolute moments of every fixed order. Apply (3) to these moments and restore the counting weight $Z\exp(\sigma E(m)+\eta\cdot m)$ for fixed $m$, where $\sigma=2d\lambda t^6,\ \eta_r=t^2\vartheta_r$. Dividing by $B_{d,j}(W)$ as before, each $m$ contributes at most $`C t^{3(d-1)}e^{-c_1\|u\|^2}`$, a summable bound. Outside the neighborhood the multiset proportion is $O(e^{-c_2/t})$ and $R\le T=O_d(W+1)$ by Section 1 of the successive ratio proof. Thus every fixed absolute moment is uniformly bounded over all multisets, giving mixed moment convergence. For $W\le2p$, arbitrarily high moments and $x\gg t^{-3}$ even give discarded probability $O_B(t^B)$ for any positive $B$.

## 6. Local probabilities for prescribed numbers of entries

Weak convergence in (1) alone does not control the probability of an exact count of entries. We prove a separate local estimate on a fixed lattice with $W\to\infty$ and $W\le2p$. Write $f_{X,G}$ for the joint density of $(X,G)$ and $f_X,f_G,f_{G-X}$ for the corresponding marginal densities, taking continuous versions. Put
```math
g_n=s(p/d-n)-c,\qquad h_l=s(p/d-l)-c.
```
Uniformly for all integers $r,n,l$,
```math
\begin{aligned}
\Pr(R=r,N=n)&=s^2 f_{X,G}(sr,g_n)+o(s^2),\\[0pt]
\Pr(R=r)&=s f_X(sr)+o(s),\\[0pt]
\Pr(N=n)&=s\exp(-g_n-e^{-g_n})+o(s),\\[0pt]
\Pr(L=l)&=s\exp(-2h_l-e^{-h_l})+o(s).
\end{aligned} \tag{7}
```
These are absolute errors. Since $L=N+R$, the first line also covers the joint point probability of specified $N,L$. The two univariate densities have unique peaks at $0,-\log2$ respectively and vanish at infinity. Hence any modes of the principal count and total count satisfy respectively
```math
\boxed{\quad n_{\text{mode}}=\frac pd-\frac{c+o(1)}s,\qquad
l_{\text{mode}}=\frac pd-\frac{c-\log2+o(1)}s.\quad}
```
Their peak probabilities are asymptotic to $s/e$ and $4s/e^2$ respectively. This applies to sampling on one lattice. For a mixture of two branches multiply by the respective weights before adding.

### Ruling out additional periods after introducing two frequencies

Put $Q=\sum qn_{r,q}$ and $R_0=\sum_{q\ge2}n_{0,q}$. Once $U=m$ is fixed, $T/d=Q+\sum(r/d)m_r$ and $R=R_0+\sum m_r$. Thus we need augment $(S,U)$ only by the integer variables $(Q,R_0)$, or by one of $R_0,Q,Q-R_0$ separately. Let the frequencies of $(S,U,Q,R_0)$ be $(\omega,z,x,v)$ in order, all in $[-\pi,\pi]$. A single geometric factor has phase
```math
\omega e_{r,q}+xq+\begin{cases}v,&r=0,\\z_r,&r>0.\end{cases}
```
Write $[a]$ for the distance from $a$ to $2\pi\mathbb Z$. Bound the modulus of the characteristic function on three disjoint groups of indices.

**The first group controls $\omega$.** On $J\le q\le2J$ take residue 0 and, if $d>1$, residue 1 as well. Let $\delta^2$ be the sum of squared modular distances of these phases divided by $J$. The product has modulus at most $\exp(-c_1 J\delta^2)$. The second differences in (8) of the successive ratio proof cancel the added linear term, still giving
```math
[d b^2\omega]\le C\delta \qquad (1\le b\le J/4).
```
For sufficiently small $\delta$ write $d\omega=2\pi a+\epsilon$ with $|\epsilon|\le C\delta$. At the first value where $b^2|\epsilon|$ exceeds $C\delta$ it is at most $4C\delta<\pi$, a contradiction. Thus $|\epsilon|\ll\delta/J^2$. Adjacent differences for residue 0 give $[x]\ll\delta$ since some $q$ satisfies $[dq\omega+x]\ll\delta$. Similarly residue 1 gives $[x+\omega]\ll\delta$, hence $a=0$. When $d=1$, $|\omega|\le\pi$ directly gives $a=0$. Thus this group has modulus at most
```math
\exp\{-c_2\min(J,J^5\omega^2)\}.
```
In particular the integral over $|\omega|>t^6$ is smaller than every power.

**The second group controls $x,v$.** For $|\omega|\le t^6$ choose a fixed number $b_0\ge4$ of disjoint pairs of adjacent small integers $q,q+1$, all at residue 0, starting at $q=2$. Write $a_q=\omega e_{0,q}+xq+v$ for the phase. The corresponding factor has modulus $O_{b_0}((1+[a_q]/s)^{-1})$. Taking adjacent differences and substituting back gives
```math
|x|+|v|\le C_{b_0}([a_q]+[a_{q+1}]+|\omega|).
```
At least one factor in each pair is subject to this bound, so the product over this group is at most
```math
C'_{b_0}(1+(|x|+|v|)/s)^{-b_0}.
```
For a single additional integer variable take $(x,v)=(0,v),(x,0),(x,-x)$ respectively. The same bound applies.

**The third group controls $z$.** For each $r>0$ use the factors with $K_0\le q\le2K_0$. Their moduli are at most
```math
\exp\{-c_3\min(1,[z_r+\omega e_{r,q}+xq]^2/t^4)\}.
```
Integrate first in $z_r$. Use Hölder's inequality with all exponents equal to the number $K_0+1$ of factors in this group. The shifts in the factors can then be removed separately, yielding the bound
```math
\int_{-\pi}^{\pi}\exp\{-c_3(K_0+1)\min(1,z^2/t^4)\}\,dz=O(t^3).
```
Thus for $b=1$ or $2$ additional integer variables the total absolute integral is $O(D_t s^b)$. Under the scaling $\omega=t^{15/2}\alpha$ and $(x,v)=s(\beta,\nu)$ the first two group estimates make the contribution from those frequencies outside a large box arbitrarily small. Inside a fixed box the shifts in the third group are $O(t^{7/2}+t^4)=o(t^3)$. Scaling further by $z=t^3w$ makes the contribution from $w$ outside a large box arbitrarily small as well.

### Inversion and summation

In the independent model,
```math
\bigl(t^{15/2}(S-\mathbb E S),\,t^3(U-\mathbb E U),\,sQ-c,\,sR_0\bigr)
```
converges to the centered Gaussian vector corresponding to (7) of the [relative error estimate](relative-error-bounds.md) together with an independent $(G,X)$. Indeed, first fix finitely many $n_{0,q}$. Their contribution to the former vector vanishes and the remaining terms are independent of them. Remove the truncation using the tail estimates in Section 4. Both $s(T/d-Q)$ and $s(R-R_0)$ have expectations $O(t^2)$.

The three integral estimates upgrade pointwise convergence of the centered characteristic functions to scaled $L^1$ convergence, extending by zero outside the domain. Thus the limit has a continuous density, and Fourier inversion gives error $o(D_ts^b)$ uniformly in the target lattice point. For bounded $u$ divide by the original local probability to obtain the conditional point probability at fixed $m$, with leading term $s^b$ times the corresponding limiting density. Here $s\sum m_r=O(t^2)$. Restoring the two deterministic shifts changes the density by only $o(1)$ since an integrable characteristic function gives a uniformly continuous density.

Sum over bounded $u$ with the original counting weights. In the small neighborhood of Section 5, using $\vartheta_r=c_d/y_r^2$ preserves uniformity of all three integral bounds. Thus each $m$ contributes at most $`C s^b t^{3(d-1)}e^{-c_4\|u\|^2}`$ to the point probability. The total probability outside the neighborhood is exponentially small, so removing the bound on $u$ retains error $o(s^b)$. Finally the high moment bounds in Section 5 show that for $W\le2p$ removing $T>p$ also costs only $o(s^2)$. This proves (7).

[Examples](../../06-random-sampling/extremal-and-random-optimizers.md) · [Counting all exact optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) · [Growth of the count](../../03-growth-and-records/pointwise-bounds.md)
