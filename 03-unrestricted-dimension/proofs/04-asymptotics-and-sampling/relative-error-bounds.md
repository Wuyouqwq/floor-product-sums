# From pointwise logarithmic estimates to an asymptotic equivalent with explicit constant

The [pointwise three-term estimate](../../03-growth-and-records/pointwise-bounds.md) bounds the logarithmic error by $O(\log W)$, leaving a possible polynomial factor in the count. We now determine the power and constant so that the estimate divided by the true count tends to 1. Section 1 gives the constants and Sections 2 and 3 prove the equivalent. For the count at a given target or the record height up to a given cutoff see Section 4.

**Removing the principal entries.** On the lattice $x_i=a_i/\sqrt d$ a vector of sum $p/\sqrt d$ has numerator sum $p$. Each decrease of 1 in the target increases $W=p(p-d)-2dM$ by $2d$. Expansion gives the expression below for $W$, invariant under adding or removing principal entries $\sqrt d$. We may therefore remove every numerator $d$ and retain only the residue $j=p\bmod d$ of the sum.

Let $1\le d\le7$ and $0\le j<d$. In the notation of the [successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md), $B_{d,j}(W)$ counts multisets of positive integers excluding numerator $d$ and satisfying
```math
\sum_i a_i\equiv j\pmod d,\qquad
\sum_i a_i(a_i-d)+2\sum_{i \lt i'}(a_i a_{i'}\bmod d)=W.
```
For $d=4$ take only $j=0,2$ and require at least one odd numerator.

**Theorem.** As the parameter tends to infinity along $W\equiv j(j-d)\pmod{2d}$, put
```math
A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad
t=\left(\frac{A}{2W}\right)^{1/9},\qquad
f_d(W)=\frac{3A}{2}t^{-3}-L_dt^{-2}+D_dt^{-1}.
```
Then
```math
\boxed{\displaystyle
B_{d,j}(W)\sim \mathcal B_d(W):=\mathcal C_d\,t^{29/2-d}\exp(f_d(W)).} \tag{1}
```
**All residues on the same lattice share a single constant.** Equivalently,
```math
\log B_{d,j}(W)=f_d(W)-\frac{29-2d}{18}\log(2W/A)+\log\mathcal C_d+o(1).
```

| $d$ | $L_d$ | $D_d$ | $\mathcal C_d$ |
|---:|---:|---:|---:|
| 1 | 0 | 0 | 0.096369433 |
| 2 | 1.369476 | 0.814413 | 0.211133031 |
| 3 | 2.300576 | 1.681400 | 0.189633406 |
| 4 | 2.829324 | 2.263003 | 0.145927540 |
| 5 | 3.478252 | 3.138352 | 0.037448250 |
| 6 | 3.661047 | 3.355788 | 0.023648087 |
| 7 | 4.266005 | 4.367329 | 0.004201886 |

The table is for checking only. Use the exact definitions below for the coefficients in the exponent, since rounding errors grow with $W$. In particular, for $d=1$ the number of partitions into triangular numbers satisfies
```math
B_{1,0}(2n)\sim\frac{\zeta(3/2)}{8\pi\sqrt6}\, n^{-3/2}
\exp\left(3(A/2)^{2/3}(2n)^{1/3}\right).
```

**Completing the numerator sum.** For prescribed numerator sum $p$ and objective $\sum_{i<i'}\lfloor a_i a_{i'}/d\rfloor=M$ allow numerator $d$ and denote the lattice count by $G_d(p,M)$. Keep the restriction for $d=4$. If the numerator sum after removal of principal entries is $T$, then for $T\le p$ we add exactly $(p-T)/d$ principal entries, whereas for $T>p$ completion is impossible. Thus $G_d(p,M)$ counts exactly the multisets in $B_{d,j}(W)$ passing this test. When $W\to\infty$ and $W\le2p$ the proportion failing tends to zero, so $G_d(p,M)\sim\mathcal B_d(W)$. For the effect of a tighter sum constraint see (6) in the [critical range for the sum constraint](multiplicity-of-the-mode.md).

## 1. Computing the constants

The vectors below are indexed by $1\le r<d$. Define
```math
J=\int_0^\infty\left(\frac1{x^2}-\frac1{e^{x^2}-1}\right)dx,\qquad
c_d=\frac{\pi^2}{4d^2},\qquad H_{rs}=rs\bmod d,\qquad P(y)=y^{\mathsf T}Hy .
```
Let $`y_*`$ be the unique minimizer of $P(y)+c_d\sum 1/y_r$ in the positive orthant. By [Section 1 of the pointwise theorem](../../03-growth-and-records/pointwise-bounds.md) one may start from any positive vector and repeatedly update all components simultaneously by $y_r\gets\sqrt{c_d/(2Hy)_r}$. Write
```math
P_*=P(y_*),\qquad \theta=2Hy_*,\qquad
\gamma=-\frac{4P_*}{3A},\qquad Q=\frac Jd\sum_r\theta_r,\qquad
L_d=3P_*,\quad D_d=Q-\frac{2P_*^2}{3A}.
```
Further set
```math
\begin{gathered}
v_0=\frac{3A}{16d^2},\qquad
V=\operatorname{diag}\left(\frac{y_{*,r}}{2\theta_r}\right),\qquad
R=V^{-1}+2H,\\[0pt]
\mu=-\frac\gamma2y_*-\frac Jd\mathbf1,\qquad
b=V^{-1}\mu-\gamma\theta,\qquad
s_0=-\frac{5A}{16}\gamma^3-\frac{3P_*}{2}\gamma^2-\frac\gamma2 Q .
\end{gathered}
```
The matrix $R$ is exactly the Hessian at the minimizer. The Hessian is positive definite in logarithmic coordinates and remains so at the stationary point upon returning to the original coordinates. The final constant is
```math
\boxed{\displaystyle
\mathcal C_d=
\frac{d\exp\!\left(s_0-\frac12\mu^{\mathsf T}V^{-1}\mu+\frac12 b^{\mathsf T}R^{-1}b\right)}
{(2\pi)^{3/2}\sqrt{v_0\,(\prod_r\theta_r)\det V\det R}}.} \tag{2}
```
For $d=1$ take empty sums and quadratic forms to be zero and empty products and determinants of order zero to be 1.

## 2. The constant term of the generating function

Write $a=r+dq$. For $r=0$ take $q\ge2$ and for $r>0$ take $q\ge0$. Denote the corresponding multiplicities by $n_{r,q}$ and the total multiplicity of each nonzero residue by $m_r$. Put
```math
e_{r,q}=d\binom q2+rq,\quad a'_r=r(d-r)+H_{rr},\quad
E(m)=\frac{W-P(m)+a'\cdot m}{2d}.
```
By [equation (2) of the successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md), for fixed admissible $m$ it suffices to impose $\sum e_{r,q} n_{r,q}=E(m)$. First take
```math
\sigma=2d\lambda t^6,\quad \eta_r=t^2\vartheta_r,\quad
\eta_0=\vartheta_0=0,\qquad h=d\sqrt\lambda\,t^3,
```
where $\lambda$ and the remaining $\vartheta_r$ lie in fixed compact subintervals of the positive half-line. Write
```math
Z=\prod_{r,q}(1-e^{-\sigma e_{r,q}-\eta_r})^{-1},\quad
g(v)=-\log(1-e^{-v}),\qquad
I(v)=\int_0^\infty g(x^2+v)\,dx.
```
Then uniformly,
```math
\begin{aligned}
\log Z={}&\frac{1}{h}\sum_{r=0}^{d-1}I(\eta_r)
+(7-d)\log t+\log\frac{d^2\lambda}{2\pi}\\[0pt]
&\hspace{1cm}-\sum_{r=1}^{d-1}(1-r/d)\log\vartheta_r+o(1). \tag{3}
\end{aligned}
```

**Nonzero residues.** Put $\alpha=r/d-1/2$, so $\sigma e_{r,q}=h^2((q+\alpha)^2-\alpha^2)$. Omitting $-h^2\alpha^2$ has total effect $O(h^2 t^{-4})=O(t^2)$, using $-g'(v)=1/(e^v-1)$ to estimate the total multiplicity of this residue. Applying the trapezoidal rule to $x\mapsto g(x^2+\eta_r)$ gives
```math
\sum_{q\ge0}g(h^2(q+\alpha)^2+\eta_r)
=\frac{I(\eta_r)}h+(1/2-\alpha)g(\eta_r)+o(1).
```
The derivative has total variation $O(\eta_r^{-1/2})$, giving summation error $O(h/\sqrt{\eta_r})$ and an additional $O(h^2/\eta_r)$ from moving the integration endpoint. Substitute $g(\eta_r)=-2\log t-\log\vartheta_r+o(1)$.

**Zero residue.** First write $S(h)=\sum_{n\ge1}g(h^2 n^2)$. Subtract $-2\mathbf1_{0<x\le1}\log x$ from $g(x^2)$. The remainder vanishes at the origin and its derivative has piecewise bounded variation, so the trapezoidal sum has error only $O(h)$. For the subtracted part take $N=\lfloor1/h\rfloor$ and use Stirling's formula to get
```math
-2N\log h-2\log N!=2/h+\log h-\log(2\pi)+o(1).
```
Thus $S(h)=A/h+\log h-\log(2\pi)+o(1)$. Summing instead at half-integers gives
```math
\sum_{q\ge2}g(h^2(q-1/2)^2)
=S(h/2)-S(h)-g(h^2/4)=A/h+2\log h-\log8+o(1).
```
On replacing $(q-1/2)^2$ by $q(q-1)$ again, each increment lies between zero and $\log((q-1/2)^2/(q(q-1)))$ and tends to this upper bound. By the Wallis product the total increment tends to $\log(4/\pi)$. Thus residue zero contributes $A/h+2\log h-\log(2\pi)+o(1)$. Combining the terms gives (3).

## 3. Fixing the parameters before summing over multiplicities

From now on use the same parameters
```math
\lambda=1+\gamma t,\qquad \vartheta=\theta,\qquad
m=t^{-4}y_*+t^{-3}u .
```
Initially restrict $u$ to a fixed bounded region. Take independent $n_{r,q}$ with geometric laws starting at zero and ratios $e^{-\sigma e_{r,q}-\eta_r}$. Write $S=\sum e_{r,q}n_{r,q}$ and $U_r=\sum_q n_{r,q}$, where $U$ records only nonzero residues. For fixed $m$ the number of admissible multisets is exactly
```math
Z\exp(\sigma E(m)+\eta\cdot m)\Pr(S=E(m),U=m). \tag{4}
```

### 1. The exponential factor

By the integral expansion $I(v)=A-\pi\sqrt v+Jv+O(v^2)$ from [equation (7) of the pointwise theorem](../../03-growth-and-records/pointwise-bounds.md), the first term of (3) plus $\sigma E(m)+\eta\cdot m$ is
```math
\begin{aligned}
&A(\lambda/2+\lambda^{-1/2})t^{-3}\\[0pt]
&\quad-\left[\lambda P(y_*+tu)+4P_*\lambda^{-1/2}
-\theta\cdot(y_*+tu)\right]t^{-2}
+Q\lambda^{-1/2}t^{-1}+o(1).
\end{aligned}
```
Here $`\frac\pi d\sum\sqrt{\theta_r}=4P_*`$, and the $`a'\cdot m`$ term of $`E(m)`$ contributes only $`O(t^2)`$ to the exponent. Using $`2Hy_*=\theta`$ and $`\theta\cdot y_*=2P_*`$ and expanding $\lambda^{-1/2}$ through degree three gives
```math
\log Z+\sigma E(m)+\eta\cdot m
=f_d(W)+(7-d)\log t+
\log\frac{d^2}{2\pi\sqrt{\prod\theta_r}}
+s_0-P(u)-\gamma\theta\cdot u+o(1). \tag{5}
```
In (3) we may replace the coefficients of $\log\theta_r$ by $-1/2$, since simultaneous residue reversal preserves the objective and uniqueness implies $\theta_r=\theta_{d-r}$.

### 2. The local probability factor

Integral comparison gives
```math
\begin{aligned}
\mathbb E U&=t^{-4}y_*+t^{-3}\mu+O_d(t^{-2}),\\[0pt]
\mathbb E S&=\frac{A}{4d}t^{-9}-\frac{P_*}{2d}t^{-8}+O_d(t^{-7})
=E(m)+O_d(t^{-7}).
\end{aligned} \tag{6}
```
The first line uses $\mathbb E U_r=-I'(\eta_r)/h+O_d(t^{-2})$ and $-I'(v)=\pi/(2\sqrt v)-J+O(v)$. The second uses [equation (5) of the successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md) and $`\gamma=-4P_* /(3A)`$. In particular, the standardized energy deviation tends to zero and the standardized multiplicity deviation is $u-\mu+o(1)$.

After centering, the covariance matrix of $(t^{15/2}S,t^3 U)$ tends to $\operatorname{diag}(v_0,V)$. Indeed, write $D(x)=e^x/(e^x-1)^2$. Integrating with variable $h q$ for $S$ and $t^2q$ for $U_r$ gives
```math
\begin{aligned}
t^{15}\operatorname{Var} S&\longrightarrow
\frac1{4d^2}\int_0^\infty x^4 D(x^2)\,dx
=\frac{3A}{16d^2},\\[0pt]
t^6\operatorname{Var} U_r&\longrightarrow
\int_0^\infty\frac{dx}{(\theta_r+d^2x^2)^2}
=\frac{y_{*,r}}{2\theta_r}.
\end{aligned}
```
The first summand is bounded at the origin and decays exponentially at infinity. The second is dominated by $O_d((1+x^2)^{-2})$. Distinct residues are independent, and $\operatorname{Cov}(S,U_r)=O_d(t^{-10})$ since $e_{r,q}D(\sigma e_{r,q}+\eta_r)\ll_d t^{-6}/(t^2+t^6q^2)$. The scaled cross terms tend to zero.

Thus uniformly for bounded $u$,
```math
\Pr(S=E(m),U=m)
=\frac{t^{15/2+3(d-1)}}{(2\pi)^{d/2}\sqrt{v_0\det V}}
\left(\exp\!\left(-\frac12(u-\mu)^{\mathsf T}V^{-1}(u-\mu)\right)+o(1)\right). \tag{7}
```
The Fourier estimates from the [local lemma of the successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md) apply directly. Specifically, (8), (9) and the third moment bound there hold uniformly for $\lambda,\vartheta_r$ with $r>0$ in fixed compact subintervals of the positive half-line, without integral means. At frequencies $s=t^{15/2}x,\ z=t^3w$ the centered characteristic function converges pointwise to the Gaussian characteristic function above. The absolute integral outside a sufficiently large fixed box after scaling can be made arbitrarily small, so convergence holds in $L^1$. Retaining the difference between target and mean in Fourier inversion and substituting (6) gives (7). The same absolute integral gives the probability bound $O_d(t^{15/2+3(d-1)})$ at any target.

### 3. Tail bounds and residue density

By [equation (4) of the successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md) we need only consider $y=t^4m$ in a fixed small neighborhood of $`y_*`$. To obtain an integrable bound, temporarily use marking parameters $\vartheta_r=c_d/y_r^2$, keeping $\lambda$ unchanged. Equation (3) remains uniform. Let $F(y)=P(y)+c_d\sum 1/y_r$. In this neighborhood
```math
\log Z+\sigma E(m)+\eta\cdot m
\le f_d(W)+(7-d)\log t
-\frac{F(y)-F(y_*)}{t^2}+O_d(1+\|y-y_*\|/t).
```
Indeed, the term of order $t^{-2}$ has coefficient $-F(y)$, and the coefficient of $t^{-1}$ is smooth with value $D_d$ at $`y_*`$. Positive definiteness of $R$ bounds the last two terms together by $`C-c\|u\|^2`$. Applying the probability bound after (7) and dividing (4) by $e^{f_d(W)}t^{7-d+15/2+3(d-1)}$ gives the integrable bound $`C'e^{-c\|u\|^2}`$ independent of $t$.

Return to the original parameters, multiply (5) and (7), and sum. The mesh for $u$ is $t^3$, with $\sum r m_r\equiv j\pmod d$. Since residue 1 has coefficient 1, the congruence retains a density $1/d$ of lattice points. For $d=1$ the density is 1. Summation therefore supplies a factor $t^{-3(d-1)}/d$ and the integral
```math
\int_{\mathbb R^{d-1}}\exp\left(
-P(u)-\gamma\theta\cdot u-\tfrac12(u-\mu)^{\mathsf T}V^{-1}(u-\mu)\right)du
=\frac{(2\pi)^{(d-1)/2}}{\sqrt{\det R}}
\exp\left(-\tfrac12\mu^{\mathsf T}V^{-1}\mu+\tfrac12 b^{\mathsf T}R^{-1}b\right).
```
The residue determines only the lattice translate, leaving the leading factor unchanged. Combining gives (1) and (2). The same calculation shows that for a uniformly sampled multiset, $`t^3(m-t^{-4}y_*)`$ converges in distribution to a Gaussian vector with mean $R^{-1}b$ and covariance $R^{-1}$.

## 4. Completing the sum, pointwise counts and global records

**Completing the sum.** Let $T=\sum_{r,q}(r+dq)n_{r,q}$. Whenever $T\le p$ we can complete uniquely with copies of numerator $d$. In the region of bounded $u$, take a small constant $c>0$. The geometric distribution gives
```math
\log\mathbb E e^{c\sigma T}\ll_d
\sigma\sum_{r,q}\frac{r+dq}{\exp((\sigma e_{r,q}+\eta_r)/2)-1}
=O_d(\log(1/t)).
```
since $c\sigma(r+dq)\le(\sigma e_{r,q}+\eta_r)/2$. Treat terms with $q=0$ separately. A harmonic sum bounds the rest for $q\le t^{-3}$, and a Gaussian tail integral thereafter. If $W\le2p$ then $\sigma p\gg t^{-3}$, so $\Pr(T>p)$ is smaller than the local probability in (7) by every polynomial factor. The integrable bound of Section 3 controls the remaining $u$ and yields $G_d(p,M)\sim\mathcal B_d(W)$. The same proof needs only $p/(W^{2/3}\log W)\to\infty$.

**Pointwise counts.** Let $g(M)$ be the minimum sum and $F(t)$ the maximum, under $T(x)\le t$, of $\Phi(x)$. Let $N(M)$ count exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$ up to permutation and insertion or deletion of zeros. Put $\ell=F(g(M))-M$ and take $\ell\to\infty$ along zero-offset plateaus. By [Section 2 of the pointwise theorem](../../03-growth-and-records/pointwise-bounds.md),
```math
\begin{aligned}
g(M)=p/\sqrt d,\ d=2,3,5,6,7&\quad\Longrightarrow\quad N(M)\sim\mathcal B_d(2d\ell),\\[0pt]
g(M)=k\in\mathbb Z&\quad\Longrightarrow\quad
N(M)\sim\mathcal B_1(2\ell)+\mathcal B_4(8\ell-4k).
\end{aligned}
```
Set $\mathcal B_d(w)=0$ for $w\le0$. Bounded shifts of the argument preserve the equivalent for a branch tending to infinity. If the other stays bounded, its relative contribution is negligible. When the counts on an integral plateau are comparable, add them.

For instance, at target [8,934](../../../reader.html#score/8934) the minimum sum is 135, $\ell=111$ and the two branches use $W_1=222$ and $W_4=348$. The exact count is $`13\,782+26\,483=40\,265`$. This small example checks the parameters. The equivalent gives no relative error bound at these two finite arguments.

**Global records.** Put $\mathcal N(X)=\max_{1\le M\le X}N(M)$ and $K=16-8\sqrt2$. Then
```math
\boxed{\displaystyle
\mathcal N(X)\sim\mathcal C_4
\left(\frac A{2K\sqrt X}\right)^{7/6}\exp(f_4(K\sqrt X)).}
```
Thus the first three terms of $\log\mathcal N(X)$ are followed by $-\frac7{12}\log X$ and a constant term $\log(\mathcal C_4(A/(2K))^{7/6})$, with the quantity inside the logarithm approximately $0.028552580$.

We use the [short-interval lemma for the maximum](../../03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md) and Schmidt's subspace theorem as in its proof. Put $Y=\sqrt{2X}$ and take interval length $Y^{3/5}$ and fractional-part window $Y^{-3/8}$. The length times the window width to the power $3/2$ is $Y^{3/80}\to\infty$, so a suitable integral plateau still exists. Its left endpoint has $W_4=K\sqrt X+O(Y^{5/8})$, while a uniform upper bound over all plateaus is $K\sqrt X+O(1)$. Since $(\log\mathcal B_4)'(w)=O(w^{-2/3})$ and this derivative is eventually positive, the logarithms at the two bounds differ by only $o(1)$. All other lattices have strictly smaller leading logarithmic terms, proving the result. We give no effective threshold here.
