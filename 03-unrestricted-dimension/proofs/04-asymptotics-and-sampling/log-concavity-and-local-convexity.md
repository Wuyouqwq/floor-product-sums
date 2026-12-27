# Log-concavity of counts on a plateau and a log-convex interval after adding the branches

On one plateau of $g$ let $a,b,c$ count exact optimizers at three successive targets in decreasing steps of 1. Count only vectors satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. For three positive terms, $b/a>c/b$ means strict log-concavity and $b/a<c/b$ strict log-convexity. Both can occur even when $a<b<c$.

**On each lattice the counts are eventually strictly log-concave.** More strongly, Jensen polynomials of every fixed degree converge after rescaling to Hermite polynomials. On an integral plateau the exact optimizer count is the sum of the integral count and the count of half-integral solutions with a nonintegral entry. When these counts are close, the total becomes strictly log-convex for many consecutive steps. Equation (6) in Section 3 shows that the squared difference of the growth factors drives this behavior. It occurs on infinitely many integral plateaus.

We build on the [conditional Fourier proof for successive ratios](../../03-growth-and-records/adjacent-ratios-and-records.md) and the [pointwise three-term estimate](../../03-growth-and-records/pointwise-bounds.md). The first two sections treat the seven lattices and the last examines the effect of addition. Throughout we increase the deficit, decreasing the target by 1 at each step.

For the targets at which the growth factor rises or falls most, see [peaks and troughs of the growth curve](sign-changes-on-integer-plateaus.md). That analysis extends both count sequences before checking which turning points lie on actual plateaus.

## 1. Curvature and polynomial limits on one lattice

Take $1\le d\le7$ and $0\le j<d$. Let $B_{d,j}(W)$ count multisets of positive integer numerators with all copies of $d$ removed, whose sum modulo $d$ is $j$ and which satisfy
```math
W=\sum_i a_i(a_i-d)+2\sum_{i \lt k}(a_ia_k\bmod d).
```
For $d=4$ take only $j=0,2$ and require at least one odd numerator. Let $W\equiv j(j-d)\pmod{2d}$ tend to infinity and write $B_i=B_{d,j}(W+2di)$. Take
```math
A=\frac{\sqrt\pi}2\zeta(3/2),\quad
t=(A/(2W))^{1/9},\quad P_*=L_d/3,\quad
\sigma_0=2dt^6\left(1-\frac{4P_*}{3A}t\right),\quad
\delta=\frac{4d}{\sqrt{3A}}\,t^{15/2},
```
where $L_d$ is defined by (3) of the pointwise three-term estimate. Then
```math
\boxed{\displaystyle
\log\frac{B_1^2}{B_0B_2}\sim\delta^2=\frac{16d^2}{3A}t^{15}>0.
} \tag{1}
```
For any fixed $n\ge1$ put $J_n(X)=\sum_{i=0}^n\binom ni B_iX^i$. We have the coefficientwise limit
```math
\boxed{\displaystyle
\frac{J_n(e^{-\sigma_0}(\delta x-1))}{B_0\delta^n}
\longrightarrow \operatorname{He}_n(x)=\mathbb E(x+iZ)^n,\qquad Z\sim\mathcal N(0,1).
} \tag{2}
```
On the right $i$ denotes the imaginary unit. We use the probabilists' Hermite polynomials, beginning with $1,x,x^2-1,x^3-3x$. The recurrence $`\operatorname{He}_{n+1}=x\operatorname{He}_n-n\operatorname{He}_{n-1}`$ shows inductively that their zeros are simple and real, interlacing in consecutive degrees. Hence for every fixed degree the original polynomials eventually have distinct real zeros, all negative.

Put $b_i=e^{-i\sigma_0}B_i/B_0$, with $i$ now an integer index. The equivalent higher-difference statement is
```math
\delta^{-r}\Delta^r b_0\longrightarrow
\begin{cases}
(-1)^{r/2}(r-1)!!,&r\text{ even},\\[0pt]
0,&r\text{ odd},
\end{cases}\qquad \Delta b_i=b_{i+1}-b_i . \tag{3}
```
Thus for each fixed $r\ge1$ we have $\Delta^r B_0/B_0=\sigma_0^r(1+o(t^{3/2}))$. In particular, every fixed-order difference of the original sequence is eventually strictly positive. All these statements tolerate relative errors smaller than every fixed inverse power in finitely many neighboring terms.

## 2. Two refinements of the conditional Fourier estimates

### Matching the tilts for different multiplicities within the frequency scale

We use (2)–(9) of the successive ratio proof. Write $a=r+dq$, denote the nonzero residue multiplicities by $m_r$ and set
```math
H_{rs}=rs\bmod d,\quad P(y)=y^{\mathsf T}Hy,\quad
c_d=\pi^2/(4d^2),\quad y=t^4m,\quad
G(y)=P(y)+c_d\sum_{r\ne0}y_r^{-1}.
```
Let $`y^*`$ be the unique minimizer of $G$, with $`P(y^*)=P_*`$. For $d=1$ these vectors are empty. We need retain only
```math
\|y-y^*\|\le t\log(1/t). \tag{4}
```
For each of $B_0,\ldots,B_n$ with fixed degree, the number of multisets outside the window divided by $B_0$ is $O(e^{-c\log^2(1/t)})$.

Indeed, the original proof first restricted the range to $`\|y-y^*\|\le D\sqrt t`$ at a cost of $e^{-c/t}$ outside it. In this wider window take $\lambda=1+\gamma t$, $`\gamma=-4P_*/(3A)`$ and $\theta_r=c_d/y_r^2$ in the generating function upper bound. Expand the integral one term further to $I(v)=A-\pi\sqrt v+Jv+O(v^2)$, where $J$ is the integral constant in the pointwise estimate. For fixed $m$ the logarithm of the multiset count is at most
```math
\frac{3A}{2}t^{-3}-G(y)t^{-2}+R(y)t^{-1}+O(\log(1/t)),
\qquad
R(y)=\frac{3A\gamma^2}8-\gamma P(y)
+\frac{\pi\gamma}{2d}\sum_r\sqrt{\theta_r}+\frac Jd\sum_r\theta_r.
```
This expands $\log Z+\sigma E+\eta\cdot m$. Shifting a fixed number of lattice steps adds only $O(t^6)$. At $`y^*`$ the first three terms agree exactly with $f_d(W)$ in the pointwise theorem. Since $G$ has positive definite quadratic growth and $R$ is smooth, the upper bound relative to $f_d(W)$ is
```math
-c\|y-y^*\|^2/t^2+C\|y-y^*\|/t+O(\log(1/t)).
```
Using $\log B_0=f_d(W)+O(\log W)$ from (4) of the pointwise theorem and allowing for polynomially many multiplicity vectors gives the assertion in (4).

Fix $m$ in the window. Under the geometric laws match the means of the energy $V$ and multiplicities $U$ to $E,m$ respectively. The identity preceding (6) in the original proof gives
```math
\frac{3A}{4}\frac{\lambda_m-1}{t}
=P(y)-c_d\sum_{r\ne0}1/y_r+O(t).
```
The leading term on the right at $`y^*`$ is $`-P_*`$. Thus the exact tilt satisfies uniformly
```math
\sigma_m=2dt^6\lambda_m=\sigma_0+O(t^8\log(1/t))=\sigma_0+o(\delta). \tag{5}
```

### Retaining Gaussian moments in the inversion integral

Let $\tau=t^{15/2}$ and $v=3A/(16d^2)$, so $\delta=\tau/\sqrt v$. Write $\varphi_m(s,z)$ for the characteristic function of $(V-E,U-m)$. Under $s=\tau u,\ z=t^3 w$ we have uniformly
```math
\varphi_m(\tau u,t^3 w)\ \longrightarrow
\ \exp\left(-\tfrac12 v u^2-\tfrac12\sum_{r\ne0}v_r w_r^2\right)
\quad\text{on every fixed box},
```
where $`v_r=\pi/(4d(\theta_r^*)^{3/2})`$ and $`\theta_r^*=c_d/(y_r^*)^2`$. The original proof controls the third-order remainder. We need only compute second moments. Put $e_{r,q}=d\binom q2+rq$. With $x=dt^3q$ for energy and $x=dt^2q$ for multiplicity, Riemann sums for geometric variances give
```math
\begin{aligned}
t^{15}\operatorname{Var} V
&\to\frac1{4d^2}\int_0^\infty\frac{x^4e^{x^2}}{(e^{x^2}-1)^2}\,dx
=\frac{3A}{16d^2},\\[0pt]
t^6\operatorname{Var} U_r
&\to\frac1d\int_0^\infty\frac{dx}{(x^2+\theta_r^*)^2}=v_r .
\end{aligned}
```
The first identity uses integration by parts. Both summands are uniformly bounded near zero, with tails controlled respectively by exponential decay and $O(x^{-4})$. Distinct $U_r$ are independent and
```math
t^{21/2}\lvert\operatorname{Cov}(V,U_r)\rvert
\ll t^{21/2}\sum_{q\ge0}\frac{q^2}{(t^2+t^6q^2)^2}=O(t^{1/2}).
```
Thus energy and multiplicities separate in the limit. Equations (8) and (9) of the original proof also give uniformly small tails outside a large box after scaling, even with any fixed power of $1+|u|$ inserted. Indeed, the region with $|s|\ge t^6$ or some $|w_r|\ge t^{-1}$ contributes exponentially little. The rest has a Gaussian bound.

Invert directly. In the integral for fixed $m$, advancing $k$ levels amounts to multiplying by $e^{k(\sigma_m-\mathrm i s)}$, still using level-zero probabilities and parameters. For these multiplicities the left side of (2) is therefore exactly a ratio of integrals weighted by $\varphi_m(s,z)$, with the numerator acquiring the factor
```math
\left(\frac{1+(\delta x-1)e^{\sigma_m-\sigma_0-\mathrm i s}}{\delta}\right)^n.
```
By (5) this converges coefficientwise to $`(x+\mathrm i\sqrt v\,u)^n`$, with each coefficient bounded by $C_n(1+|u|)^n$. The scaled denominator tends to a positive Gaussian integral. Division gives precisely (2). The limit is uniform in $m$ in the window, so average with weights given by the level-zero multiset counts in each group. The error outside the window tends to zero even after division by $\delta^n$.

Taking $n=r$ and $x=0$ gives (3). Binomial expansion using $B_i/B_0=e^{i\sigma_0}b_i$ gives the difference formula for the original sequence. Finally $b_1-1=o(\delta)$ and $b_2-2b_1+1=-\delta^2+o(\delta^2)$ imply $b_1^2-b_2\sim\delta^2$, which is (1).

## 3. A full interval of strict log-convexity after adding the branches

Suppose the minimum sum is an integer $k$. Put $\ell=\binom k2-M$ and write the count as $S_\ell=X_\ell+Y_\ell$, where $X_\ell$ counts integral solutions and $Y_\ell$ half-integral solutions with a nonintegral entry. Section 2 of the successive ratio proof gives parameters $d=1,W=2\ell$ for the former and $d=4,W=8\ell-4k,j=2k\bmod4$ for the latter. The remaining sum constraint on the integral branch has exponentially small relative effect. We study the sum of both count formulas throughout $3k/5\le\ell\le3k/4$. On a shorter actual plateau, keep only triples of targets lying in the relevant segment.

Index the terms $\ell,\ell+1,\ell+2$ by the initial deficit $\ell$. In the notation of [peaks and troughs](sign-changes-on-integer-plateaus.md) the middle term corresponds to $h=\ell+1$. Put
```math
r_X=\frac{X_{\ell+1}}{X_\ell},\qquad
D_X=r_X^2-\frac{X_{\ell+2}}{X_\ell},
\qquad R=\frac{Y_\ell}{X_\ell},\qquad w=\frac1{1+R},
```
and similarly for $Y,S$. Direct expansion gives
```math
D_S=wD_X+(1-w)D_Y-w(1-w)(r_Y-r_X)^2. \tag{6}
```
The condition $D_S<0$ means exactly that the triple is strictly log-convex. The final negative term can outweigh the positive curvatures of both branches.

**Sizes of the two counts near the crossing.** Throughout this interval $R$ increases strictly. By (1) and (3), $r_Y-r_X\asymp k^{-2/3}$ since $W_Y/W_X$ lies in $[2/3,4/3]$ and the step sizes have ratio 4. The pointwise three-term estimate makes $R$ exponentially small at the left endpoint and $R$ exponentially large at the right. Whenever $|\log R|=O(\log k)$ it gives $\ell=2k/3+O(k^{8/9})$, by comparing the two leading terms in $W^{1/3}$ and bounding the next by $O(k^{2/9})$.

Put $u=(3A/(8k))^{1/9}$. When $|\log R|=O(\log k)$, both branches have $t$ equal to $u(1+O(u))$. Substitution in (6) gives
```math
D_S=
\left[\frac{16}{3A}\bigl(w+16(1-w)\bigr)+o(1)\right]u^{15}
-\bigl[36+o(1)\bigr]w(1-w)u^{12}. \tag{7}
```
In particular, if the ratio of the branch counts has a finite positive limit, the total is strictly log-convex.

**Length of the strictly log-convex interval.** On $[3k/5,3k/4]$, obtained by extending both count formulas, for sufficiently large $k$ there is exactly one consecutive run of strictly log-convex triples. The values of $R$ for the first and last triples satisfy respectively
```math
R_-\sim\frac4{27A}u^3,\qquad
R_+\sim\frac{27A}{64}u^{-3}.
```
Outside the interval there is strict log-concavity except for at most one equality at each end. The total number of strictly log-convex triples is
```math
\boxed{\displaystyle
u^{-6}\left(\log(1/u)+\frac16\log\frac{729 A^2}{256}+o(1)\right).
} \tag{8}
```

To prove connectedness we must exclude repeated sign changes near the boundaries. Write $g=r_Y-r_X$. The sign of $D_S$ is the sign of
```math
Q-1,\qquad Q=\frac{D_X(1+1/R)+D_Y(1+R)}{g^2}.
```
Throughout the interval $D_X,D_Y\asymp u^{15}$ and $g\asymp u^6$, so sign changes are possible only in the two windows $R\asymp u^3$ and $R\asymp u^{-3}$. There is strict log-convexity between them and strict log-concavity on the outer sides. Within the windows
```math
R(\ell+1)/R(\ell)=1+6u^6(1+O(u)).
```
On each branch we also have $D(\ell+1)/D(\ell)=1+o(u^6)$. Indeed, use the tilt of (3) at the same left endpoint and write $b_1=1+a,\ \Delta^2 b_0=b,\ \Delta^3 b_0=c$. Then $a=o(\delta),\ b\sim-\delta^2,\ c=o(\delta^3)$ and
```math
b_2^2-b_1b_3=(a^2-b)+ab+b^2-(1+a)c.
```
Hence the ratio of consecutive values of $D$ is $(b_2^2-b_1b_3)/(b_1^2(a^2-b))=1+o(\delta)$. Also $r(\ell+1)-r(\ell)=-D(\ell)/r(\ell)$, so the relative change in $g$ is $O(u^9)$. Substituting into $Q$ gives successive ratios $1-6u^6+o(u^6)$ in the left window and $1+6u^6+o(u^6)$ in the right. This proves there is just one entrance and one exit. Setting $Q=1+o(1)$ gives the two boundary equivalents. Dividing $\log(R_+/R_-)$ by the step increment $6u^6(1+O(u))$ gives (8), since $u\log(1/u)\to0$.

**Polynomials on actual plateaus.** The [last section of the pointwise three-term estimate](../../03-growth-and-records/pointwise-bounds.md) shows that on infinitely many integral plateaus $g(M)=k$ the deficit reaches $3k/4$, so the full log-convex interval occurs. At the first index where the counts change order, $w\to1/2$. More generally, for $w\to w_0\in(0,1)$ let $\sigma_X$ denote the integral branch parameter $\sigma_0$ and put $\eta=6u^6$. The Jensen polynomials of the total satisfy
```math
\frac{\sum_{i=0}^n\binom ni S_{\ell+i}\bigl(e^{-\sigma_X}(\eta x-1)\bigr)^i}
{S_\ell\eta^n}
\longrightarrow w_0 x^n+(1-w_0)(x-1)^n.
```
Indeed both branches have $\delta$ of order $o(\eta)$, while $\sigma_Y-\sigma_X\sim\eta$. Applying separate affine changes of variables to (2) leaves only the leading terms. For $n=2$ the discriminant on the right is $-4w_0(1-w_0)<0$, showing directly that the total no longer shares the real-rootedness of each branch.
