# Number of distinct positive values in a random exact optimizer

Fix a target $M$ and choose uniformly among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. Consider only targets with $N(M)>0$. Write $D$ for the number of distinct positive values in the chosen solution. For example, $(2,2,2,1,1)$ has five entries but $D=2$. Here $D$ is a random variable, whereas the [minimum number of distinct values](../../04-structure/minimum-number-of-distinct-values.md) $D(M)$ is the minimum of $D$ over all exact optimizers.

**Within one lattice branch, as $W\to\infty$ the number of distinct values is about $`0.844037\,W^{1/3}`$ with standard deviation about $`0.373518\,W^{1/6}`$.** Choose uniformly among the distinct positive values of this solution. The probability that it occurs only once tends to $1-1/\sqrt2$ and the probability of at least four occurrences tends to $1/2$. If both branches have substantial weight on an integral plateau, the combined distribution has two separated peaks, as shown in Section 5.

## 1. Determining the distribution parameters from the target

Let $F(t)$ be the maximum, subject to $T(x)\le t$, of $\Phi(x)$ and $\ell=F(g(M))-M$ the distance from the target to the right endpoint of its plateau. We consider zero-offset plateaus from the [pointwise estimate](../../03-growth-and-records/pointwise-bounds.md) and take $\ell\to\infty$. Even a large target at the right endpoint has $\ell=0$ and lies outside this regime. On a given lattice $x_i=a_i/\sqrt d$ represent each entry by its positive integer numerator $a_i$. Suppose $\sum a_i=p$ and write
```math
W=p(p-d)-2dM,\qquad B=\frac{\sqrt\pi}{2},\quad A=B\zeta(3/2),\qquad t=(A/(2W))^{1/9}.
```

| Branch | $d$ | $p$ | $W$ |
|---|---:|---:|---:|
| Usual lattice for nonintegral minimum sum $p/\sqrt d$ | $2,3,5,6,7$ | $p$ | $2d\ell+O_d(1)$ |
| Integral minimum sum $k$, integral entries | 1 | $k$ | $2\ell$ |
| Integral minimum sum $k$, half-integral with a nonintegral entry | 4 | $2k$ | $8\ell-4k$ |

First sample uniformly within one branch in the table with $W\to\infty$ on that branch. More generally we need only $1\le d\le7$, $W\to\infty$ and $W\le2p$. For $d=4$ require $p$ even and at least one odd numerator. Put $H_{rs}=rs\bmod d$ for $1\le r,s<d$. Use the constants from the [relative error estimate for counts](relative-error-bounds.md)
```math
y_*=\arg\min_{y>0}\left(y^{\mathsf T}Hy+\frac{\pi^2}{4d^2}\sum_r\frac1{y_r}\right),\quad
P_{*,d}=y_*^{\mathsf T}Hy_*,\quad \gamma=-\frac{4P_{*,d}}{3A}.
```
For $d=1$ take $`P_{*,1}=0`$. Define
```math
m_D=B t^{-3}(1-\gamma t/2),\qquad
v=B(1-1/\sqrt2)-\frac{B^2}{3A}=0.1464892555\ldots .
```
Then
```math
\boxed{\quad\mathbb E D=m_D+o(t^{-3/2}),\qquad
\operatorname{Var}D\sim v t^{-3},\qquad
\frac{D-m_D}{\sqrt v\,t^{-3/2}}\Longrightarrow N(0,1).\quad} \tag{1}
```
For $d>1$ the second term of the mean has order $W^{2/9}$, larger than the standard deviation and essential to the normal approximation. More precisely, uniformly over integers $j$,
```math
\Pr(D=j)=\frac{t^{3/2}}{\sqrt{2\pi v}}
\exp\!\left[-\frac{t^3(j-m_D)^2}{2v}\right]+o(t^{3/2}). \tag{2}
```

## 2. Positive values and their frequencies

Let $D_h(z)$ count distinct numerators occurring at least $h$ times with $t^3 a\le z$, for positive integer $h$. Write $D_h=D_h(\infty)$, so $D=D_1$. Then
```math
\boxed{\quad t^3D_h(z)\ \xrightarrow{\Pr}\ \int_0^z e^{-h x^2}\,dx.\quad} \tag{3}
```
The absolute error tends to zero uniformly over all $h\ge1$ and $0\le z\le\infty$ simultaneously. Thus for fixed $h$ the fraction $D_h/D$ of frequent positive values tends to $1/\sqrt h$, and the fraction occurring exactly $h$ times tends to $1/\sqrt h-1/\sqrt{h+1}$. For a uniformly chosen distinct positive value in the sampled solution, the scaled numerator $x=t^3a$ has limiting density $e^{-x^2}/B$. Given $x>0$, the limiting conditional law of its frequency is
```math
\Pr(\text{frequency}=h\mid x)=(1-e^{-x^2})\,e^{-(h-1)x^2}.
```
For instance, sampling uniformly among distinct positive values of $(2,2,2,1,1)$ gives 2 with probability $1/2$. Sampling uniformly among its five entries gives probability $3/5$. The latter favors more frequent values, as in the [multiplicity distribution of exceptional entries](multiplicity-of-the-mode.md).

We also have a finite-dimensional joint central limit theorem. For finitely many fixed $i=(h_i,z_i)$ define
```math
B_i=\int_0^{z_i} e^{-h_i x^2}\,dx,\qquad C_i=\int_0^{z_i}h_i x^2 e^{-h_i x^2}\,dx,\qquad
X_i=t^{3/2}\{D_{h_i}(z_i)-t^{-3}(B_i-\gamma t C_i)\}.
```
The vector $X$ converges to a centered Gaussian vector, with convergence of mixed moments of every order. The covariance is
```math
\Sigma_{ij}=\int_0^{\min(z_i,z_j)}
\left(e^{-\max(h_i,h_j)x^2}-e^{-(h_i+h_j)x^2}\right)dx
-\frac4{3A} C_i C_j . \tag{4}
```
The final term corrects for fixing the sum of floored pairwise products. Substituting $h_i=1,z_i=\infty$ gives $B_i=B,C_i=B/2$ and hence (1).

## 3. Why fixing the objective reduces variance

We use the multiplicity estimates in Section 3 of the [relative error estimate for counts](relative-error-bounds.md) and the Fourier bounds (8) and (9) in Section 1 of the [successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md). First remove all copies of numerator $d$ and restore them at the end.

### 1. Marks under independent geometric laws

Write $a=r+dq$ with $0\le r<d$. For $r=0$ take $q\ge2$ and otherwise $q\ge0$. Let
```math
e_{r,q}=d\binom q2+rq,\quad \lambda=1+\gamma t,\quad \theta=2Hy_*,\quad\theta_0=0,\qquad
\alpha_{r,q}=\exp(-2d\lambda t^6 e_{r,q}-t^2\theta_r).
```
Temporarily take the multiplicities $`n_{r,q}`$ independent with $`\Pr_0(n_{r,q}\ge h)=\alpha_{r,q}^h`$. Write
```math
S=\sum e_{r,q}n_{r,q},\qquad U_r=\sum_qn_{r,q}\quad(1\le r \lt d).
```
Fix residue multiplicities $`m`$ satisfying $`\sum r m_r\equiv p\bmod d`$. For $`d=4`$ also require $`m_1+m_3>0`$. By the identity for the objective, conditioning on
```math
U=m,\qquad S=E(m)=\frac{W-m^{\mathsf T}Hm+\sum_r(r(d-r)+H_{rr})m_r}{2d}
\tag{5}
```
gives exactly the uniform law on multisets with numerator $`d`$ removed and no restriction yet on the remaining sum. Indeed, their geometric probabilities agree under this condition. Put $`m=t^{-4}y_*+t^{-3}u`$. We know that uniformly for bounded $u$,
```math
t^{15/2}(E(m)-\mathbb E_0 S)=o(1),\qquad t^3(m-\mathbb E_0 U)=u-\mu+o(1).
```
After centering, $(t^{15/2}S,t^3U)$ tends to a Gaussian vector with covariance $\operatorname{diag}(v_0,V)$, where $v_0=3A/(16d^2)$, $`V_{rr}=y_{*,r}/(2\theta_r)`$, $V$ is diagonal, and $\mu$ is defined in the relative error estimate above.

Write $D_i^\circ$ for the corresponding count of distinct values after removing numerator $d$ and use the same substitution in $X_i^\circ$. The identity
```math
2d e_{r,q}=a^2-da+r(d-r)
```
gives
```math
\mathbb E_0 D_i^\circ=\sum_{t^3a\le z_i}\alpha_{r,q}^{h_i}
=t^{-3}(B_i-\gamma t C_i)+O(t^{-1}).
```
Indeed, summing by residue class with equal spacing, shifting by a fixed number of cells and moving the integral endpoints each cost only $O(1)$. The factor $e^{-h_i t^2\theta_r}$ and the remainder after expanding $\lambda$ to first order both contribute $O(t^{-1})$. Similarly by Riemann sums $`t^3\operatorname{Cov}_0(D_i^\circ,D_j^\circ)`$ tends to the integral in (4). For a single geometric variable,
```math
\operatorname{Cov}_0(\mathbf1_{n\ge h},n)=h\alpha^h
```
follows directly from memorylessness. Hence
```math
\operatorname{Cov}_0(X_i^\circ,t^{15/2}S)\to C_i/(2d),\qquad
\operatorname{Cov}_0(X_i^\circ,t^3U_r)=O(t^{3/2})\to0 .
```
The scaled third absolute central moments of the original vector sum to $`O(t)`$. The additional marks contribute only $`O(t^{9/2}\sum\alpha_{r,q})=O(t^{3/2})`$. Applying the third moment estimate to any fixed linear combination gives joint asymptotic normality.

### 2. Conditioning on the exact integer target

Joint weak convergence alone cannot establish the conditional limit under (5). Insert $e^{\xi\cdot X^\circ}$ into Fourier inversion for any fixed real vector $\xi$. Under the independent law the individual marks are bounded. After centering, each log moment generating function is at most $O_\xi(t^3\alpha_{r,q})$, so $\mathbb E_0 e^{\xi\cdot X^\circ}=O_\xi(1)$, also for $2\xi$.

Reweighting by this factor and normalizing preserves independence. Each new probability divided by the old one lies between $e^{-C_\xi t^{3/2}}$ and $e^{C_\xi t^{3/2}}$. For a single characteristic function $\phi$ use the identity
```math
1-|\phi(w)|^2=\sum_{n,n'}p_np_{n'}\bigl(1-\cos((n-n')w)\bigr).
```
Thus the left side after reweighting retains at least a fixed positive fraction of its original value. For the original geometric distribution the left side is
$2\alpha(1-\cos w)/((1-\alpha)^2+2\alpha(1-\cos w))$. On the two ranges $q\asymp t^{-3}$ and $q\asymp t^{-2}$ we retain the lower bounds of orders $[w]^2$ and $\min(1,[w]^2/t^4)$ respectively from the original proof, using the latter only for nonzero residues. Here $[w]$ is distance to $2\pi\mathbb Z$. Thus the integral estimates of the original (8) and (9) still apply. Write
```math
\Delta_t=t^{15/2+3(d-1)} .
```
Under normalized reweighting every lattice point has probability $O_\xi(\Delta_t)$. After changing frequencies to $s=t^{15/2}x,\ z=t^3w$, the integral of the absolute value outside a sufficiently large fixed box divided by $\Delta_t$ can be made arbitrarily small.

Inside the box joint Gaussian convergence and the preceding doubled exponential moment bound give pointwise convergence. Inverting and dividing by the unweighted probability of (5) amounts to conditioning the limiting Gaussian vector on energy deviation 0 and residue deviation $u-\mu$. The latter is asymptotically independent of the marks. The energy term reduces the covariance by
```math
\frac{C_i C_j}{4d^2 v_0}=\frac4{3A}C_i C_j .
```
Thus for bounded $u$ the conditional moment generating function tends uniformly to $\exp(\xi^{\mathsf T}\Sigma\xi/2)$. Uniformity follows since the target phase in the inversion has modulus 1 and the denominator divided by $\Delta_t$ has a positive lower bound on compact sets.

### 3. Summing over residue multiplicities and completing the numerator sum

In a fixed small neighborhood of $`y_*`$ for $y=t^4m$, the relative error proof replaces $\theta_r$ by $\theta_r(y)=\pi^2/(4d^2y_r^2)$ and bounds the proportion of all multisets at a single $m$ by
$`C t^{3(d-1)}e^{-c\|u\|^2}`$. The preceding integral upper bound after exponential weighting remains uniform in these parameters. The expansion of the independent mean retains the same $O(t^{-1})$ remainder. Thus replacing the multiset count on this stratum by the sum of $e^{\xi\cdot X^\circ}$ changes only the constant in the upper bound.

Outside the fixed neighborhood the fixed gap above the minimum in Section 1, step 2 of the successive ratio proof bounds the unweighted fraction by $O(e^{-c/t^2})$. Specifically, after truncating small components and ruling out large ones, the objective on the remaining compact set exceeds the minimum by a positive constant. This absorbs both the $O(t^{-1})$ logarithmic error and polynomially many choices of $m$. Also $E(m)=O_d(W+1)$, and the total energy of distinct numerators taken in increasing order is at least $c_d(D_1^\circ)^3-O_d(1)$. Thus $D_1^\circ=O_d(t^{-3})$. The exponential weight is at most $e^{O_\xi(t^{-3/2})}$ and the contribution remains negligible. Summing over $u$ gives the same limiting moment generating function.

Write $T=\sum a n_{r,q}$. The exponential moment bound in Section 4 of the relative error proof holds uniformly in the parameters of this neighborhood, so in the independent model $T\ge p$ has probability at most $e^{-c t^{-3}}$. Use this bound instead of $O(\Delta_t)$ on each stratum and combine with the estimate outside the neighborhood. The overall proportion with $T\ge p$ is smaller than every fixed positive power of $t$ even after exponential weighting. All remaining multisets can be completed uniquely with $(p-T)/d$ copies of numerator $d$. Each distinct-value count changes by at most 1 and $D$ increases by exactly 1. This proves (4) and convergence of all moments.

The pointwise statement of (3) follows. For fixed $h$ divide the range of the continuous limiting integral into finitely many equal parts and use monotonicity of $D_h(z)$ to get uniformity in $z$. Then take a sufficiently large fixed $H$. For every $h\ge H$ the left side is bounded by $t^3D_H$ and the right by $B/\sqrt H$, giving simultaneous uniformity in $h,z$.

## 4. Why individual integer probabilities admit estimates

To prove (2) consider only $D_1^\circ$ and introduce frequency $\tau\in[-\pi,\pi]$. The individual phase becomes $nw+\tau\mathbf1_{n\ge1}$, where $w=se_{r,q}+z_r$ and $z_0=0$. On the energy range $q\asymp t^{-3}$, each of $n=0,1,2$ has probability bounded below by a fixed positive constant. Using the phase differences for $(0,1)$ and $(1,2)$ gives for a single term
```math
1-|\phi(w,\tau)|^2\ \gg\ [w+\tau]^2+[w]^2\ \gg\ [w]^2+\tau^2.
```
On the range $q\asymp t^{-2}$ for nonzero residues retain only terms with $n,n'\ge1$. The two marks cancel. By memorylessness the resulting lower bound is exactly the unmarked $1-|\phi(w,0)|^2$ multiplied by $\alpha^2$, with $\alpha\to1$. Thus the original Fourier tail bound acquires an additional factor $e^{-c t^{-3}\tau^2}$.

This gives the joint lattice probability bound $O(\Delta_t t^{3/2})$ at every target for the three groups of variables. Substituting $\tau=t^{3/2}b$ gives convergence of the scaled characteristic functions in $L^1$ to the Gaussian characteristic function. The target phase in inversion has modulus 1, so the error is uniform over all integer counts. For bounded $u$ divide by the unmarked local probability to get conditional (2). For the remaining $u$ the joint lattice estimate adds a factor $t^{3/2}$ to the integrable bound of the preceding section, enough for summation. Restoring numerator $d$ shifts by exactly one except on an event smaller in probability than every power. The change in the Gaussian density over one step is $o(1)$. This proves (2).

## 5. When the distribution has two peaks on an integral plateau

By the classification in Section 2 of the [pointwise estimate](../../03-growth-and-records/pointwise-bounds.md), on a nonintegral plateau with zero offset only $d=2$ can give two additional solutions. Their numbers of distinct values are uniformly bounded and their share decays exponentially as $W$ grows. Equations (1) and (2) still apply to the full set of solutions. For numerator profiles treat these exceptions separately.

For integral minimum sum $k$ write $W_1=2\ell$ and $W_4=8\ell-4k$, using subscript $d$ on branch $d$ to identify its $t_d,m_{D,d}$. Choose a branch in proportion to its count and then apply its distribution. When both branch parameters $W$ tend to infinity the share of half-integral solutions with a nonintegral entry is
```math
\rho=\frac{\mathcal B_4(W_4)}{\mathcal B_1(W_1)+\mathcal B_4(W_4)}+o(1),
```
where $\mathcal B_d$ is from (1) of the [relative error estimate](relative-error-bounds.md). If $W_4$ stays bounded above, this branch has bounded count and is negligible. When $\rho\to0$ or $1$, standardizing by the dominant branch's center and scale still gives a Gaussian weak limit. The mixture variance also involves the difference of branch means. Weak convergence alone does not justify dropping this term.

If $\rho\to\rho_0\in(0,1)$ then $t_4/t_1\to1$. The difference of the log counts stays bounded, so $`L_4=3P_{*,4}`$ yields
```math
\frac{3A}{2}(t_4^{-3}-t_1^{-3})
=3P_{*,4}t_4^{-2}+O(t_4^{-1}).
```
Hence
```math
m_{D,4}-m_{D,1}=\delta\,t_4^{-2}+O(t_4^{-1}),\qquad
\delta=\frac{8BP_{*,4}}{3A}=0.962708\ldots .
```
The separation has order $t_4^{-2}$, exceeding the standard deviation scale $t_4^{-3/2}$ of each branch. This gives two results on different scales.

- On the scale showing both branches, $t_4^2(D-m_{D,1})$ tends to the law taking values $0,\delta$ with respective probabilities $1-\rho_0,\rho_0$. The total variance is asymptotic to $\rho_0(1-\rho_0)\delta^2t_4^{-4}$.
- On the scale of each peak, multiply the two point probabilities from (2) by $1-\rho,\rho$ respectively and add, with error $o(t_4^{3/2})$ uniform in all integers. Probabilities near the midpoint of the centers are $o(t_4^{3/2})$, while those at the nearest integers to each center are $\asymp t_4^{3/2}$. Thus there are two distinct peak regions. Comparing the number of distinct values to the midpoint alone identifies the branch with probability tending to 1.

All these proportions occur along actual targets. Section 4 of the [pointwise estimate](../../03-growth-and-records/pointwise-bounds.md) gives infinitely many $k$ whose plateau deficits reach at least $\ell=\lfloor3k/4\rfloor$. At $\ell=\lfloor3k/5\rfloor$ and $\lfloor3k/4\rfloor$ the leading terms make the log ratio $\log(G_4/G_1)$ tend respectively to negative and positive infinity. Equations (10) and (11) of the [successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md) bound every intermediate step in this log ratio uniformly by $O(k^{-2/3})$. Take the target at the first crossing of $\log(\rho_0/(1-\rho_0))$.

## 6. At what frequency does the lattice become visible?

For growing $h$ equation (3) gives an absolute error. To resolve the high-frequency part we need a new scale. Suppose $h\to\infty$ and $h=o(t^{-6})$ and put
```math
L=t^{-3}/\sqrt h,\qquad \beta=h t^2,\qquad \theta_0=0,\quad \theta_r=(2Hy_*)_r\ (r>0).
```
Then $`L\to\infty`$. Let $`D_{h,r}^*(z)`$ count distinct values occurring at least $h$ times whose numerator modulo $d$ equals $r$ and satisfies $a\le Lz$. On a single branch,
```math
\frac{D_{h,r}^*(z)}L-\frac{e^{-\beta\theta_r}}d\int_0^z e^{-x^2}\,dx
\ \xrightarrow{\Pr}\ 0,\qquad
\boxed{\quad D_h\sim_{\Pr}\frac{BL}d\sum_{r=0}^{d-1}e^{-\beta\theta_r}.\quad} \tag{6}
```
The first formula is uniform over $z\in[0,\infty]$. The second means that the ratio tends to 1 in probability. For threshold $h$ much smaller than $t^{-2}$ each residue has share about $1/d$. At scale $t^{-2}$ the weights are proportional to $e^{-\beta\theta_r}$. Far above $t^{-2}$ the fraction of positive values with numerator divisible by $d$ tends to 1. This concerns proportions only. Other residues may still occur.

### Gaussian limit for the number of frequent values

Take any subsequence with $\beta\to\beta_0\in[0,\infty]$. Write $s_r=e^{-\beta_0\theta_r}$ with $s_0=1$, setting all remaining $s_r=0$ when $\beta_0=\infty$. Put
```math
m_h=\frac{BL}{d\sqrt\lambda}\sum_{r=0}^{d-1}e^{-\beta\theta_r},\quad
v_h^*=\frac B d\sum_{r=0}^{d-1}\left(s_r-\frac{s_r^2}{\sqrt2}\right),\quad
\nu_r=\frac B d\,\beta_0^{3/4}s_r\quad (1\le r \lt d),
```
For $\beta_0=\infty$ take $\nu=0$. Also use the constants from the [relative error estimate](relative-error-bounds.md)
```math
J=\int_0^\infty\left(\frac1{x^2}-\frac1{e^{x^2}-1}\right)dx,\quad
\mu=-\frac{\gamma}2 y_*-\frac Jd\mathbf1,\quad
R=V^{-1}+2H,\quad b=V^{-1}\mu-\gamma\theta .
```
Then
```math
\frac{D_h-m_h}{\sqrt L}\ \Longrightarrow
\ N\!\left(
\nu^{\mathsf T}V^{-1}(R^{-1}b-\mu),
\ v_h^*-\nu^{\mathsf T}V^{-1}\nu+
\nu^{\mathsf T}V^{-1}R^{-1}V^{-1}\nu
\right). \tag{7}
```
Moments converge too. Only for $0<\beta_0<\infty$ can residue multiplicity fluctuations change this Gaussian limit. The center $m_h$ must use the actual $\beta$ rather than its limit.

**Proof.** Start again in the independent model of Section 3. Since
```math
\alpha_{r,q}^h=e^{-\beta\theta_r}
\exp\!\left[-\lambda\{a^2-da+r(d-r)\}/L^2\right],
```
the sum on each residue class equals $e^{-\beta\theta_r}(L/d)\int_0^z e^{-\lambda x^2}dx+O(1)$ uniformly in $z$. The same reasoning applies on replacing $\alpha^h$ by $\alpha^{2h}$. Thus the independent mean after deleting the completion terms is $m_h+O(1)$ and the variance divided by $L$ tends to $`v_h^*`$.

Let $Y=(D_h^\circ-m_h)/\sqrt L$. By the covariance identity of Section 3,
```math
\begin{aligned}
\operatorname{Cov}_0(Y,t^{15/2}S)
&=\frac{ht^{15/2}}{\sqrt L}\sum e_{r,q}\alpha_{r,q}^h
=O(ht^{15/2}L^{5/2})=O(h^{-1/4}),\\[0pt]
\operatorname{Cov}_0(Y,t^3 U_r)
&=\frac{ht^3}{\sqrt L}\sum_q\alpha_{r,q}^h
=\beta^{3/4}e^{-\beta\theta_r}
\left(\frac{B}{d\sqrt\lambda}+O(L^{-1})\right)\to\nu_r .
\end{aligned}
```
The additional marks have third absolute central moments summing to $O(L^{-3/2}\sum\alpha^h)=O(L^{-1/2})$. Joint normal approximation therefore still holds. In the exponential weighting proof in Section 3, step 2, change the individual mark scale to $1/\sqrt L$ and use $\sum\alpha^h=O(L)$. Under (5), given bounded $u$, the limiting mean is $\nu^{\mathsf T}V^{-1}(u-\mu)$ and the variance $`v_h^*-\nu^{\mathsf T}V^{-1}\nu`$. This variance retains at least the contribution $B(1-1/\sqrt2)/d>0$ of residue zero, since that part is independent of $U$ and its covariance with the standardized energy tends to zero.

After changing the residue marking parameters to $\theta(y)$, in a fixed small neighborhood of $`y_*`$ the mean value theorem bounds the change of the independent mean from $m_h$ divided by $\sqrt L$ by
```math
O\!\left(L^{-1/2}+\sqrt L\,\beta e^{-c\beta}t\|u\|\right)
=O(1+\|u\|).
```
This multiplies the original integrable bound by only $`e^{O(1+\|u\|)}`$. Outside the neighborhood, counting the energy used by each numerator occurring at least $h$ times gives $D_h^\circ=O(1+(W/h)^{1/3})$. Thus $|Y|=O(t^{-3/2}h^{-1/12}+1)$, and the tail bound of Section 3 still applies. By the relative error proof $u$ under the multiset law converges to $N(R^{-1}b,R^{-1})$. Averaging the conditional normal law above over this limit gives (7). Completion changes the statistic by only $O(1/\sqrt L)$.

Restricting the marks to one residue and the cutoff $a\le Lz$, the same moment generating function bound gives fluctuations $O_{\Pr}(\sqrt L)$ about the independent mean. Divide by $L$ and use monotonicity in $z$ to obtain (6). Every sequence of $\beta$ has a convergent subsequence in the extended range, so (6) requires no limit for $\beta$.

[Examples](../../06-random-sampling/extremal-and-random-optimizers.md) · [Counting all exact optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) · [Growth of the count](../../03-growth-and-records/pointwise-bounds.md)
