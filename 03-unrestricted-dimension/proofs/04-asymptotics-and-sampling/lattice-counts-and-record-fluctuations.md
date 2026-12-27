# Asymptotic expansions for lattice counts and fluctuations of records

On a fixed lattice the first relative correction to the count depends only on the lattice parameter $d$. Maximizing the count for $M\le X$ also requires knowing which integral plateau brings the counting parameter closest to its upper bound. Equation (8) in Part I, Section 4 writes the two corrections to the logarithm of the peak as $`c_{1,4}t_*`$ and $`-t_*^6\Delta(X)`$. The latter fluctuates with the location of the plateau.

Sections 2 and 3 of Part I reduce the relative error on a single lattice to $O(t^2)$, enough to estimate record heights. To compare nearly equal terms, Part II uses the same local Gaussian kernel and estimates outside the integration region, refining the generating function expansion and lattice sum to any required fixed order. Sections and equations are numbered independently in the two parts.

**Common notation.** On the lattice $a/\sqrt d$ remove every principal entry $\sqrt d$, that is, every numerator $d$. Fix $1\le d\le7$ and $0\le j<d$. Let $B_{d,j}(W)$ count multisets $(a_i)$ of positive integer numerators after this removal that satisfy
```math
 \sum_i a_i\equiv j\pmod d,\qquad
 W=\sum_i a_i(a_i-d)+2\sum_{i \lt k}(a_i a_k\bmod d)
```
For $d=4$ use only $j=0,2$ and require at least one odd numerator. For $d=1$ the residue vector is empty and $B_{1,0}(2h)$ is precisely the number of partitions into triangular numbers $1,3,6,\ldots$.

We follow the notation of the [local lemma for successive ratios](../../03-growth-and-records/adjacent-ratios-and-records.md). Given numerator sum $p$ and target $M$, take $j=p\bmod d$ and $W=p(p-d)-2dM$. If we also require completion by principal entries to give numerator sum exactly $p$ and $\Phi(x)=M$, write $G_d(p,M)$ for the resulting lattice count.

Let $`A=\sqrt\pi\,\zeta(3/2)/2`$ and use $L_d,D_d,\mathcal C_d$ from [Section 1 of the asymptotic equivalent with explicit constant](relative-error-bounds.md) to write the leading term
```math
t=t(W)=\left(\frac{A}{2W}\right)^{1/9},\qquad
\mathcal B_d(W)=\mathcal C_d\,t^{29/2-d}
\exp\left(\frac{3A}{2}t^{-3}-L_dt^{-2}+D_dt^{-1}\right).
```

## Part one the next term in lattice counts and record fluctuations

As the parameter tends to infinity through the admissible class $W\equiv j(j-d)\pmod{2d}$,
```math
\boxed{\displaystyle
B_{d,j}(W)=\mathcal B_d(W)\left(1+c_{1,d}t+O_d(t^2)\right).} \tag{1}
```
The same estimate holds for the completed count $G_d(p,M)$ when $W\to\infty$ and $W\le2p$.

| $d$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $c_{1,d}$ | 0 | $-0.267915926$ | $-0.008473389$ | $0.516100888$ | $0.668937373$ | $1.158681539$ | $1.948357758$ |

All residues share the same correction. The terms of orders $t^{1/2}$ and $t^{3/2}$ in the count itself vanish by parity in the energy frequency integral. The decimal values serve to check (3). Use the exact values for computation. For higher differences see (1) in Part II, Section 1.

### 1. Computing the coefficient with finite-dimensional matrices

Use $`y_*,P,H,P_*,\theta,\gamma,Q,J,V,R,\mu,b`$ from [Section 1 of the estimate with explicit constant](relative-error-bounds.md). Put
```math
\kappa=3A/4,\qquad J_2=-A/(8\pi),\qquad \beta_r=1-r/d \quad(1\le r \lt d).
```
Below $a$ is a scalar and $u,z$ are column vectors. Dot products and transposes of complex vectors involve no conjugation. Define
```math
\begin{aligned}
\Gamma(a,z,u)={}&-\frac{5A}{16}a^3-\frac{3P_*}{2}a^2-\frac Q2a
-P(u)-a\theta\cdot u\\[0pt]
&+\frac12 z^{\mathsf T}Vz+
\left(u+\frac a2y_*+\frac Jd\mathbf1\right)\cdot z,\\[2mm]
T(a,z,u)={}&\frac{35A}{128}a^4+\frac{5P_*}{4}a^3
-\frac{3a^2}{8}y_*\cdot z-\frac a4 z^{\mathsf T}Vz
-\frac{\pi}{16d}\sum_r\frac{z_r^3}{\theta_r^{5/2}}-aP(u)\\[0pt]
&+\frac{3Q}{8}a^2-\frac{Ja}{2d}\sum_r z_r
+a-\sum_r\frac{\beta_r z_r}{\theta_r}
+\frac{J_2}{d}\sum_r\theta_r^2 .
\end{aligned} \tag{2}
```
Take independent real Gaussian vectors
```math
u\sim N(R^{-1}b,R^{-1}),\qquad v\sim N(0,V^{-1}),\qquad
z=-V^{-1}(u-\mu)+iv .
```
Then
```math
\boxed{\displaystyle
c_{1,d}=\mathbb E\left[
T-\frac{\Gamma_{aa}+\Gamma_a^2}{2\kappa}
\right]_{a=\gamma}.} \tag{3}
```
Hold $`z,u`$ fixed in the partial derivatives. This expression is real because $`v`$ and $`-v`$ have the same distribution. Only moments through degree three are needed. Specifically, put $`\bar u=R^{-1}b,\ \bar z=-V^{-1}(\bar u-\mu)`$. The bilinear second central moments are
```math
\Sigma_{uu}=R^{-1},\quad
\Sigma_{uz}=-R^{-1}V^{-1},\quad
\Sigma_{zz}=V^{-1}R^{-1}V^{-1}-V^{-1}.
```
For degree three we need only $\mathbb E z_r^3=\bar z_r^3+3\bar z_r(\Sigma_{zz})_{rr}$. Thus (3) requires neither sampling nor high-dimensional numerical integration.

### 2. Remainder of the generating function for complex parameters

Put $e_{r,q}=d\binom q2+rq$, with $q\ge2$ for $r=0$ and $q\ge0$ for $1\le r<d$. Write
```math
\sigma=2d\lambda t^6,\qquad \eta_r=t^2\vartheta_r,\qquad
\eta_0=\vartheta_0=0,\qquad h=d\sqrt\lambda\,t^3,\qquad
Z=\prod_{r,q}(1-e^{-\sigma e_{r,q}-\eta_r})^{-1}.
```
Let $\lambda,\vartheta_r$ for $r>0$ lie in fixed small complex neighborhoods of $1,\theta_r$ respectively. Take the branches of square roots and logarithms continued from the positive real axis. Compute $\log Z$ by summing the logarithms of the factors. Then uniformly,
```math
\begin{aligned}
\log Z={}&\frac{A}{\sqrt\lambda}t^{-3}
-\frac{\pi}{d\sqrt\lambda}t^{-2}\sum_r\sqrt{\vartheta_r}
+\frac{J}{d\sqrt\lambda}t^{-1}\sum_r\vartheta_r\\[0pt]
&+(7-d)\log t+\log\frac{d^2\lambda}{2\pi}
-\sum_r\beta_r\log\vartheta_r
+\frac{J_2}{d\sqrt\lambda}t\sum_r\vartheta_r^2+O_d(t^2).
\end{aligned} \tag{4}
```

We now sharpen the errors in [Section 2 of the estimate with explicit constant](relative-error-bounds.md). Put $g(w)=-\log(1-e^{-w})$ and $`I(v)=\int_0^\infty g(x^2+v)\,dx`$. For $r>0$ write $\alpha=r/d-1/2$. Replacing $\sigma e_{r,q}$ by $h^2(q+\alpha)^2$ gives total error $O_d(t^6)\sum_{q\ge0}O_d((t^2+t^6q^2)^{-1})=O_d(t^2)$. Trapezoidal summation in the real variable $x$ gives
```math
\sum_{q\ge0}g(h^2(q+\alpha)^2+\eta_r)
= I(\eta_r)/h+\beta_r g(\eta_r)+O_d(t^2).
```
In the integral, expand $g$ in exponentials and integrate termwise. The integral of the absolute second derivative of $x\mapsto g(h^2x^2+\eta_r)$ is $O_d(|h|/\sqrt{|\eta_r|})=O_d(t^2)$ by direct integration using $|g^{(j)}(w)|\ll_j |w|^{-j}$ for $j=1,2$ in a fixed sector of the right half-plane. Moving the endpoint costs an additional $O_d(|h|^2/|\eta_r|)$. Also $g(\eta_r)=-\log\eta_r+O_d(t^2)$.

Put $p(w)=1/w-1/(e^w-1)$. From
```math
I'(v)=-\frac{\pi}{2\sqrt v}+\int_0^\infty p(x^2+v)\,dx
```
we obtain $I(v)=A-\pi\sqrt v+Jv+J_2v^2+O(|v|^3)$. The singularity of $p$ at zero is removable and its second derivative is $O(|w|^{-3})$ at infinity, so the integral remainder is uniform. Integration by parts and the partial fraction expansion of the hyperbolic cotangent give
```math
J_2=\frac12\int_0^\infty p'(x^2)\,dx
=\frac14\int_0^\infty\frac{p(x^2)-1/2}{x^2}\,dx
=-\frac12\sum_{n\ge1}\int_0^\infty\frac{dx}{x^4+4\pi^2 n^2}
=-\frac A{8\pi}.
```
For the expansion used here one may take the Fourier series of $x\mapsto e^{wx}/(e^w-1)$ on $[0,1]$ and use the mean of the one-sided limits at the endpoints.

For residue zero we still obtain $A/h+2\log h-\log(2\pi)+O_d(t^3)$. Specifically, write $h=\omega t^3$. Subtract $-2\mathbf1_{0<x\le1}\log x$ from $g(\omega^2x^2)$. The remainder has value $-2\log\omega$ at zero and its derivative has uniformly bounded variation piecewise. Sum with step $t^3$ and use Stirling's formula for the subtracted part to obtain
```math
\sum_{n\ge1}g(h^2n^2)=A/h+\log h-\log(2\pi)+O_d(t^3).
```
Halve the step, subtract, then remove the first half-integer point to get $\sum_{q\ge2}g(h^2(q-1/2)^2)=A/h+2\log h-\log8+O_d(t^3)$. Restoring $q(q-1)$ gives a total increment $\log(4/\pi)+O_d(t^3)$. Indeed, relative to the corresponding Wallis product terms the error for each $q\le |h|^{-1}$ is $O_d(|h|^2)$ since the derivative of $g(w)+\log w$ is bounded. For the remaining terms it is $O_d(q^{-2})$. Combining all residues proves (4).

### 3. Odd powers in the local integral

Fix the nonzero residue multiplicities $m$ and put
```math
y=t^4m=y_*+tu,\qquad
E=\frac{W-P(m)+a'\cdot m}{2d},\qquad a'_r=r(d-r)+H_{rr}.
```
Admissible $m$ satisfy $\sum r m_r\equiv j\pmod d$, so $E$ is an integer. For fixed $m$ the count equals
```math
\frac1{(2\pi)^d}\int_{[-\pi,\pi]^d}
\exp\big(\log Z+\sigma E+\eta\cdot m\big)\,
d(\operatorname{Im}\sigma)\,d(\operatorname{Im}\eta).
```
Here $\eta$ records only nonzero residues. We may choose a positive real part separately for each $m$. Set
```math
\begin{aligned}
&\lambda=1+t a,\quad a=\gamma+i\sqrt t\,x,\qquad
\vartheta=\theta+t z,\quad z=-V^{-1}(u-\mu)+iv .
\end{aligned} \tag{5}
```
The integration variables $x,v$ are a real scalar and a real vector, and the Jacobian is $`2d\,t^{15/2+3(d-1)}`$. First work in $`\|u\|,|x|,\|v\|\le L=\log(1/t)`$. All real parts then lie in the required range.

#### Local expansion

Put $F_0=f_d(W)+(7-d)\log t+\log(d^2/(2\pi\sqrt{\prod_r\theta_r}))$. Add (4), (5) and
```math
\sigma E+\eta\cdot m
=\frac{A\lambda}{2}t^{-3}
+(-\lambda P(y)+\vartheta\cdot y)t^{-2}
+\lambda t^2 a'\cdot y
```
initially treating $a,z,u$ as independent variables. The coefficient of $t^{-1}$ is
```math
3Aa^2/8+P_*a+Q=D_d+\frac{\kappa}{2}(a-\gamma)^2.
```
The polynomials giving the constant term and the coefficient of $t$ are precisely those in (2). Thus substituting $`a=\gamma+i\sqrt t\,x`$ gives
```math
\log Z+\sigma E+\eta\cdot m
=F_0-\frac{\kappa x^2}{2}+\Gamma(a,z,u)+tT(a,z,u)+O_d(t^2 D^N), \tag{6}
```
where $`D=1+|x|+\|u\|+\|v\|`$ and $N$ denotes a fixed constant that may increase below. The expansion of $\sum\beta_r\log\theta_r=\frac12\sum\log\theta_r$ uses residue reversal symmetry. The remainder follows from finite Taylor expansions of the analytic functions in (4).

Let $\bar u=R^{-1}b$. The choice of real parts gives
```math
\Gamma(\gamma,z,u)=s_0-\frac12\mu^{\mathsf T}V^{-1}\mu
+\frac12 b^{\mathsf T}R^{-1}b
-\frac12(u-\bar u)^{\mathsf T}R(u-\bar u)-\frac12 v^{\mathsf T}Vv .
```
Here $`s_0=-5A\gamma^3/16-3P_*\gamma^2/2-\gamma Q/2`$. Thus all three directions $u,v,x$ have positive definite Gaussian kernels.

Exponentiate (6) and factor out $\exp(F_0-\kappa x^2/2+\Gamma(\gamma,z,u))$. The average of the remaining factor at $x,-x$ is
```math
1+t\left(T-\frac{x^2}{2}(\Gamma_{aa}+\Gamma_a^2)\right)_{a=\gamma}
+O_d(t^2D^N). \tag{7}
```
Indeed, the coefficients of $\sqrt t$ and $t^{3/2}$ are odd in $x$. In the quadratic term $-\Gamma_a^2 x^2/2$ comes from exponentiating the linear term $`i\sqrt t\,x\Gamma_a`$. Since $`\sqrt t\,D^N=o(1)`$ inside the box, the remainder is uniform. The Gaussian kernel has moments of every order, so direct integration of $D^N$ preserves relative error $O_d(t^2)$.

#### Errors outside the box and in lattice summation

All estimates below are relative to $\mathcal B_d(W)$.

1. By [equation (4) of the successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md), the proportion of multisets with $y$ outside a fixed small neighborhood of $`y_*`$ is $O_d(e^{-c/t})$. Within this neighborhood, [Section 3 of the equivalent with explicit constant](relative-error-bounds.md) uses real marking parameters chosen separately for each multiplicity vector $m$ to give the bound $`C t^{3(d-1)}e^{-c\|u\|^2}`$. Thus discarding $`\|u\|>L`$ costs $O_d(e^{-c'L^2})$.
2. For retained $m$, setting $x=v=0$ in (5) gives from (6) a real weight bounded by $`\exp(F_0+C-c\|u\|^2)`$. Dividing the complex integrand by this weight gives exactly the modulus of the corresponding geometric characteristic function upon taking absolute values. The real parameters of (5) lie in fixed compact subintervals of the positive half-line, so [equations (8) and (9) of the successive ratio theorem](../../03-growth-and-records/adjacent-ratios-and-records.md) apply uniformly. For $|x|>L$ or $`\|v\|>L`$ the modulus is at most $e^{-c L^2}$. The scaled volume and number of multiplicity choices grow at most as fixed powers of $t^{-1}$, so the total effect is smaller than every fixed power of $t$.
3. Extending (7) together with the Gaussian kernel to the entire space likewise gives negligible tails. The lattice for $u$ is a translate of an index-$`d`$ sublattice with mesh $t^3$. For a Gaussian times a fixed polynomial, the sum times the cell volume $d t^{3(d-1)}$ differs from the integral by $O_d(t^3)$. Estimate each fundamental parallelepiped using the gradient and diameter. The supremum of the gradient on each cell is still controlled by an integrable Gaussian times a polynomial. For $d=1$ there is no multiplicity sum.

The leading integral gives exactly the constant in [equation (2) of the estimate with explicit constant](relative-error-bounds.md), since $\kappa=4d^2v_0$ and both the Jacobian and residue density retain their factors. After division by the leading integral, $x,u,v$ are independent, $x$ is centered normal with variance $1/\kappa$ and the other two have the laws in (3). Substitution in (7) gives (1).

For $G_d(p,M)$ we must also exclude multisets whose numerator sum exceeds $p$. The [exponential tail bound for completing the sum](relative-error-bounds.md) holds uniformly on $`\|u\|\le L`$. The real parameters remain in fixed positive compact intervals, so the excluded part has probability at most $\exp(-c t^6p+O_d(\log(1/t)))$ under the corresponding independent geometric laws. Multiplying by the real weight above and summing gives an error much smaller than the remainder in (1) for $W\le2p$. The same conclusion holds for $p/(W^{2/3}\log W)\to\infty$.

### 4. Fluctuations of the global maximum due to integral plateaus

Use the notation of the [three-term maximum proof](../../03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md). Put
```math
Y=\sqrt{2X},\qquad W_*=4(\sqrt8-2)Y,\qquad t_*=t(W_*),\qquad
\mathcal N(X)=\max_{1\le M\le X}N(M).
```
Here $N(M)$ counts exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. For integer $k\ge2$ write $M_k=F(k^-)+1$ for the left endpoint of the corresponding plateau, where $F(k^-)$ is the maximum, under $T(x)<k$, of $\Phi(x)$. Thus $M_k$ is $m_k$ in the [proof of record locations](../../03-growth-and-records/frequency-of-records.md). Define
```math
\mathcal K_X=\{k\in\mathbb Z_{>0}: M_k\le X,\ g(M_k)=k\},\qquad
\Delta(X)=W_*-\max_{k\in\mathcal K_X}4(k^2-2M_k-2k).
```
The expression $k^2-2M_k-2k$ in parentheses is the parameter $L_k$ of this plateau. Thus $\Delta(X)$ compares the continuous upper parameter $`W_*`$ with the largest $W_4=4L_k$ attainable for $M\le X$. Keep the exact boundary $M_k\le X$ since $k$ may slightly exceed $Y$. Then
```math
\boxed{\displaystyle
\log\mathcal N(X)=\log\mathcal B_4(W_*)
+c_{1,4}t_*-t_*^6\Delta(X)+O(t_*^2).} \tag{8}
```
Since $`t_*^2\asymp Y^{-2/9}=o(Y^{-1/6})`$, equation (8) separates the contribution of a minimum sum error of order $Y^{1/2}$ to the logarithm of the peak. We do not claim fluctuations this large at every $X$.

To prove this, the [record location theorem](../../03-growth-and-records/adjacent-ratios-and-records.md) restricts all sufficiently late records to $M_k$. Each candidate has $W_4=4(k^2-2M_k-2k)$ at most $`W_*+O(1)`$. In the [short-interval lemma](../../03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md) Schmidt's subspace theorem also allows $`\rho=6/5`$. When the product of the three linear forms is below $`|n|^{-1/5}`$, the height raised to $`-1/6`$ provides an upper bound. Take interval length $`Y^{5/9}`$ and window width $`Y^{-4/9}`$. The former times the latter to the power $`6/5`$ equals $`Y^{1/45}\to\infty`$. Hence
```math
-O(1)\le\Delta(X)\le O(Y^{5/9})=O(t_*^{-5}).
```
We need retain only the half-integral branches with $`W_4\ge W_*/2`$. Other terms are strictly smaller already in the leading logarithmic term. Equation (1) gives uniform logarithmic error $`O(t_*^2)`$ on this range, and
```math
\psi(w)=\log\mathcal B_4(w)+c_{1,4}t(w),\qquad
\psi'(w)=t(w)^6+O(t(w)^7),\qquad \psi''(w)=O(t(w)^{15}).
```
Thus $\psi$ eventually increases, allowing us to maximize $W_4$ before adding the uniform error. Expanding $`\psi(W_*-\Delta)`$ incurs additional error $`O(t_*^7|\Delta|+t_*^{15}\Delta^2)=O(t_*^2)`$ and gives (8).

To isolate the effect of each radical on the fluctuations, write
```math
\varepsilon_k=\max_{j\in\{2,3,5,6,7\}}\frac{2}{\sqrt j}
\left(\sqrt{2j}-j/2-\{k\sqrt j\}\right).
```
By the [error bound of 3 for simple vectors](../../01-minimum-sum/minimum-sum-formula.md),
```math
\Delta(X)=\min_{k\in\mathcal K_X}
\left(4(\sqrt8-2)(Y-k)+4k\varepsilon_k\right)+O(1).
```
The bounded error above affects (8) by only $`O(t_*^6)`$.

The [record spacing proof](../../03-growth-and-records/frequency-of-records.md) explains how to compare candidates using $(L_k,k)$. The [number and spacing distribution of records](record-frequency-and-spacing.md) further studies $\Delta(X)/(4\sqrt Y)$ and distinguishes distributions sampled over records from those sampled over integer cutoffs.

## Part two expansions of lattice counts to arbitrary order

Both [determining which counts occur exactly twice](../03-inverse-counts/counts-that-occur-twice.md) and [locating turns in growth factors](sign-changes-on-integer-plateaus.md) require comparing nearly equal counts. Subtraction of two asymptotic equivalents may leave errors larger than the difference. We use the real parts chosen in Part I, Section 3 and control the errors in the generating function, coefficient integral and lattice sum separately.

### 1. Statement and scope

Let $W\equiv j(j-d)\pmod{2d}$ tend to infinity. Take
```math
 A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad t=(A/(2W))^{1/9},\qquad
 C=3(A/2)^{2/3}.
```
Here $R$ denotes the expansion order, distinct from the matrix $R$ in Part I, Section 1. **For each fixed integer $R\ge0$** we have
```math
 \begin{aligned}
 \log B_{d,j}(W)
  ={}&C W^{1/3}-L_d(2W/A)^{2/9}+D_d(2W/A)^{1/9}\\[0pt]
     &+(29/2-d)\log t+\log\mathcal C_d
       +\sum_{\nu=1}^{R}b_{\nu,d} t^\nu +O_{d,R}(t^{R+1}).
 \end{aligned} \tag{1}
```
All coefficients are independent of $j$. Taking logarithms in Part I, (1) gives $b_{1,d}=c_{1,d}$. We have $L_1=D_1=0$, and for $d>1$ we have $L_d>0$. In particular, for any fixed $B>0$ the logarithm of the count is a finite sum of explicit powers, logarithms and constants with error $O_{d,B}(W^{-B})$. We fix the desired precision before taking $W\to\infty$. Convergence of an infinite series is unnecessary.

**Comparing neighboring terms.** Fix $r$ and finitely many admissible shifts. Expand to the same precision at each shift and take the difference of order $r$. The absolute remainder increases by at most a factor $2^r$. Estimate the difference by differentiating only the explicit finite sum, leaving the remainder undifferentiated. Since the coefficients are independent of the residue, the method still works when the shifts change $j$, provided each term satisfies its own congruence.

### 2. Expanding the complex generating function to arbitrary order

Use the parameters from Part I, Section 2
```math
 \sigma=2d\lambda t^6,\qquad \eta_r=t^2\vartheta_r\quad(1\le r \lt d),\qquad
 \eta_0=0,\qquad h=d\sqrt\lambda\,t^3 .
```
Let $e_{r,q}=d\binom q2+rq$ and $g(v)=-\log(1-e^{-v})$. Since we have removed numerator $d$, the zero residue starts at $q=2$ and nonzero residues at $q=0$. Thus
```math
 \log Z=\sum_{r,q}g(\sigma e_{r,q}+\eta_r).
```
Take $\lambda$ and each $\vartheta_r$ in fixed small complex neighborhoods of $1$ and the positive numbers $\theta_r$ of Part I respectively. Continue all square roots and logarithms from the positive real axis. We show that the remainder in Part I, (4) admits an expansion in integer powers to every fixed order, with analytic coefficients in these parameter neighborhoods and uniform remainder.

**Nonzero residues.** Write $\alpha=r/d-1/2$ and $v=t^2\vartheta_r-h^2\alpha^2$. The original sum is exactly $\sum_{q\ge0}g(h^2(q+\alpha)^2+v)$. Apply Euler–Maclaurin summation to $F(x)=g(h^2(x+\alpha)^2+v)$. For any even $m\ge2$ the absolute integral remainder is
```math
 O_m\left(\int_0^\infty |F^{(m)}(x)|\,dx\right)
 =O_{d,m}\big(t^{2m-2}\big).
```
Indeed, $\Re(h^2(x+\alpha)^2+v)\gg t^2+t^6x^2$. In a fixed sector of the right half-plane $|g^{(k)}(w)|\ll_k |w|^{-k}$ holds for $k\ge1$. The chain rule bounds the integrand by $O_m(t^{2m}(1+t^2x)^{-m})$. Since $g(w)+\log w$ is analytic at zero, the endpoint value and all endpoint derivatives have expansions to arbitrary order.

The main integral equals
```math
 h^{-1}I(v)-\int_0^\alpha g(h^2x^2+v)\,dx,\qquad
 I(v)=\int_0^\infty g(x^2+v)\,dx .
```
For the first term change variables first for positive real parameters, then continue analytically. Expand the short integral termwise as well. Finally,
```math
 I'(v)=-\frac{\pi}{2\sqrt v}+\int_0^\infty
 \left(\frac1{x^2+v}-\frac1{e^{x^2+v}-1}\right)dx .
```
The difference in the integrand has a removable singularity at $x^2+v=0$ and is uniformly dominated in a small complex disk of $v$ by $O((1+x^2)^{-1})$. Hence this part is analytic in $v$, and $I(v)-A+\pi\sqrt v$ is analytic and vanishes at zero. Substitution gives only integer powers. Only the $-\log w$ terms at the endpoint and in the short integral give $\log t$ without a positive power as multiplier.

**Zero residue.** Put
```math
 Z_0^*(h)=\sum_{q\ge2}g(h^2q(q-1)),\qquad
 \psi(w)=w/(e^w-1).
```
Differentiating first with respect to $`\log h`$ gives
```math
 h (Z_0^*)'(h)=-2\sum_{q\ge2}\psi(h^2 q(q-1)).
```
The function $\psi$ is analytic at zero. Apply Euler–Maclaurin with step $1$ to the right side. The integral of the absolute derivative of order $m$ is $O_m(|h|^{m-1})$, by direct differentiation for bounded $|h|q$ and Gaussian decay in the sector elsewhere. Apart from a constant factor the main integral is
```math
 h^{-1}\left(\int_0^\infty\psi(x^2-h^2/4)\,dx
             -\int_0^{3h/2}\psi(x^2-h^2/4)\,dx\right).
```
Both terms are analytic near $h=0$, again by continuation from the real axis. Together with the endpoint derivatives this gives an arbitrary-order expansion of $`h(Z_0^*)'(h)`$ beginning at $`h^{-1}`$. Integrate along rays. The constant term yields a logarithm, the others integer powers. Starting at sufficiently high order leaves any prescribed accuracy after integration. The integration constant is determined by the uniform formula from Part I, Section 2
```math
 Z_0^*(h)=A/h+2\log h-\log(2\pi)+O(|h|)
```
This also handles the entire generating function for $d=1$.

### 3. Retaining arbitrary order through coefficient extraction

Follow Part I, Section 3 and choose the complex parameters as in its equation (5). Write the multiplicity vector as $`t^4m=y_*+tu`$, with real energy frequency $x$ and real vector of multiplicity frequencies $v$. Put
```math
 \lambda=1+t(\gamma+i\sqrt t\,x),\qquad
 \vartheta=\theta+t\big(-V^{-1}(u-\mu)+iv\big).
```
For fixed $m$ the exponent is $\log Z+\sigma E(m)+\eta\cdot m$, where
```math
 E(m)=\frac{W-m^{\mathsf T}Hm+a'\cdot m}{2d},
 \quad H_{rs}=rs\bmod d,\quad a'_r=r(d-r)+H_{rr}.
```
Take $L=\log(1/t)$. By items 1 and 2 under “Errors outside the box and in lattice summation” in Part I, Section 3, the relative error outside the box is $O(t^D)$ for every fixed $D>0$. Thus it suffices to expand on $`\|u\|,|x|,\|v\|\le L`$. For $d=4$ all odd-numerator multiplicities by residue are positive in the central window, so excluding all-even multisets has no effect inside the box. For $d=1$ the variables $u,v$ both have dimension zero and only the energy integral remains.

Substitute the expansion of Section 2 of this part into the exponent. As verified in Part I, (6), after removing the main factor the constant term is the logarithm of a positive definite Gaussian kernel in $x,u-\bar u,v$, with $x$ centered at zero. The remaining terms expand in positive integer powers of $\sqrt t$ with polynomial coefficients in $x,u,v$. Expanding through degree $2R+1$ and exponentiating leaves a remainder bounded by
```math
 C_R\,t^{R+1}(1+|x|+\|u\|+\|v\|)^{M_R}
```
times the original Gaussian kernel. Since $`\sqrt t\,(1+3L)^m=o(1)`$ throughout the box for every fixed $m$, both exponentiation and the preceding parameter Taylor expansions have this uniform remainder. Odd powers of $\sqrt t$ have coefficients odd in $x$ and integrate to zero.

The gradient estimate in Part I, Section 3 gives lattice summation error $O_d(t^3)$. For $R\ge3$ this is insufficient for (1) of this part. We need smoothness of the Gaussian kernel.

Extend both integrals and lattice sums termwise to the whole space. Gaussian times polynomial tails are smaller than every fixed power. The residue condition $\sum r m_r\equiv j\bmod d$ selects only a translate of a fixed sublattice with scaled mesh $t^3$ and fundamental volume $dt^{3(d-1)}$. For a Gaussian times a polynomial, the sum times this volume differs from the integral by less than any fixed power. Indeed, periodize on the fundamental cell and expand in a Fourier series. The sum of absolute contributions of nonzero dual frequencies is $O(e^{-c/t^6})$, independent of the translate. In dimension zero evaluate directly. Thus every coefficient is independent of $j$.

The leading integral and normalization still give $\mathcal B_d(W)$ from the [equivalent with explicit constant](relative-error-bounds.md). The result is $\mathcal B_d(W)$ times $1+\sum_{\nu=1}^R c_{\nu,d}t^\nu+O(t^{R+1})$. Taking logarithms gives (1) of this part.
