# Winning rates and average losses in the joint limit

Just below an integer normalized budget, the probability that the $\sqrt2$ row wins **rises from $`59.5552\%`$ to $`67.1544\%`$** before falling to zero. The peak occurs at $ck\approx0.739548$. With the fractional budget averaged uniformly, all five nonintegral rows lose share from the start.

## A finite formula

Use the [joint-limit theorem, Section 3](joint-limit.md#3-which-main-values-can-win) with normalized budget $S=k+u$, $ck\to\lambda$ and $`u\in[0,1]`$. The value $u=1$ always means a limit from below. The six competing linear losses are $u$ and five independent uniforms $Y_d$ on $`[L_d,R_d]`$, where
```math
D=(2,3,5,6,7),\quad s_d=\sqrt d,\quad
\beta_d=(1-1/d)/2,\quad L_d=(s_d-1)/2+\beta_d\lambda,\quad R_d=L_d+1/s_d .
```
A row wins if its loss is smallest. The integer row means zero linear gain above $C(k)=k(k-1)/2$. Bounded gains and different optimizing vectors may occur within that row.

Both lists of endpoints increase with $d$. Put $v=\min(u,R_2)$ and $`Q_e(x)=\min(1,\max(0,1-s_e(x-L_e)))`$. Define the finite sum
```math
J_{a,b}(f)=\frac{(b-a)_+}{840}
\sum_{i=0}^6 w_i f\big(a+i(b-a)/6\big),\qquad
w=(41,216,27,272,27,216,41).
```
For $j=0,1,2$ put
```math
M_{dj}(\lambda,u)=
\frac{s_d}{j!}\sum_{m\in D,\ m\ge d}
J_{L_m,\min(v,L_{m^+})}
\left(x\mapsto (u-x)^j\prod_{e\ne d}Q_e(x)\right),
\tag{1}
```
where $m^+$ is the next index and $L_{7^+}=+\infty$. The zeroth power is always 1. Then

| Quantity | Exact value |
|---|---|
| Probability of row $d$ | $`\pi_d(\lambda,u)=M_{d0}(\lambda,u)`$ |
| Probability of the integer row | $`\prod_e Q_e(u)`$ |
| Mean of $(\widehat F_c(S)-C(k))/k$ in the limit | $`\sum_d M_{d1}(\lambda,u)`$ |
| Row probability averaged over $u$ | $`\bar \pi_d(\lambda)=M_{d1}(\lambda,1)`$ |
| Mean linear gain averaged over $u$ | $`g(\lambda)=\sum_d M_{d2}(\lambda,1)`$ |

Indeed, conditional on $Y_d=x$, the other rows exceed $x$ with probability $`\prod_{e\ne d}Q_e(x)`$. Each active interval in (1) has a polynomial integrand of degree at most 6. The weights integrate all monomials through degree 7 exactly, as checked by $`\sum_i w_i(i/6)^h=840/(h+1)`$ for $0\le h\le7$. Averaging over $`x<u<1`$ changes $(u-x)^j/j!$ to $(1-x)^{j+1}/(j+1)!$. The endpoint formula is continuous and polynomial on each piece, of total degree at most $5+j$ in $(\lambda,u)$.

## Disappearance and the exceptional peak

Define $`\lambda_d=(3-s_d)/(1-1/d)`$ and
```math
A_d(\lambda)=s_d\prod_{e\lt d} Q_e(L_d).
```
At $(\lambda,u)=(\lambda_d,1)$ all factors are positive, since $`R_2(\lambda_d)>1`$. More generally, near any point $u=L_d\le1$ the lower endpoint $L_d$ lies strictly below $R_2$. For $`\Delta=(u-L_d)_+`$, the first active interval of (1) gives
```math
M_{dj}(\lambda,u)=A_d(\lambda)\frac{\Delta^{j+1}}{(j+1)!}
+O(\Delta^{j+2}).
\tag{2}
```
Thus at the last possible offset, the winning rate dies linearly, its offset average quadratically and its contribution to mean gain cubically. For the last survivor $d=2$ these leading terms are exact throughout $`\lambda_3\le\lambda\le\lambda_2`$, with $`\Delta=\beta_2(\lambda_2-\lambda)`$ at $u=1$. The integer row first has positive probability at $u=1$ for $`\lambda>6-4\sqrt2`$, when $R_2$ crosses 1. Its onset is also linear.

**Shape of the winning rates.** For every fixed $u$, each $\pi_d$ for $`d>2`$ is strictly decreasing while positive. All $\bar \pi_d$ are strictly decreasing while positive. To see this, write $`Y_d=L_d+U_d/s_d`$ with $U$ uniform on the unit cube. The winning region is cut out by affine inequalities in $(U,\lambda)$, also allowing $u$ as a sixth coordinate for the average. By Brunn–Minkowski, the fifth root of its volume, or the sixth root for the average, is concave on its positive interval. The following initial derivatives suffice.

| $d$ | $2$ | $3$ | $5$ | $6$ | $7$ |
|---|---:|---:|---:|---:|---:|
| $`\partial_\lambda \pi_d(0,1)`$ | $0.14283$ | $-0.06576$ | $-0.05365$ | $-0.01997$ | $-0.00345$ |
| $\bar\pi'_d(0)$ | $-0.09845$ | $-0.14360$ | $-0.03643$ | $-0.00883$ | $-0.00086$ |

For $`d>2`$ and $`u>L_d(0)`$, the initial derivative at $u$ is at most that at 1. Differentiating the conditional formula gives the same lower-end contribution, a nonnegative integrand on a shorter interval, and no upper-end contribution since $`Q_2(R_2)=0`$. To reproduce the derivative signs directly, use $f=M_{dj}(\cdot,1)$, $j=0,1$, $n=5+j$. The first polynomial piece lasts past $6/20$, so
```math
f'(0)=\sum_{i=1}^n(-1)^{i+1}\binom ni
\frac{f(i/20)-f(0)}{i/20}.
```
Substitution of (1) with each root enclosed between consecutive multiples of $10^{-14}$ gives the displayed values within $10^{-5}$.

For row 2 put $`Z=\min_{e>2}Y_e`$ and let $I$ be its minimizing index. Since $`Z>L_2`$ almost surely,
```math
\pi_2=s_2\,\mathbb E\big[(\min(u,R_2,Z)-L_2)_+\big].
```
When $`u>R_2`$, its derivative is $`s_2\mathbb E[(\beta_I-\beta_2)\mathbf1_{Z<R_2}]>0`$. When $`L_2<u<R_2`$, the derivative divided by $s_2$ is
```math
\mathbb E[\beta_I\mathbf1_{Z\lt u}]-\beta_2 .
\tag{3}
```
This decreases with $\lambda$ because the slope of a minimum of lines is nonincreasing and $Z$ increases. The decrease is strict until $L_3$ reaches $u$, since the event that row 3 crosses $u$ while all larger rows stay above it has positive probability on each such parameter interval.

At $\lambda=0$ the zero of (3) as a function of $u$ is $0.72974847\ldots$, obtained by (1) restricted to $`D\setminus\{2\}`$ and replacing $R_2$ by $R_3$. At this offset the initial derivative vanishes. Above it $\pi_2$ has a unique interior maximum. At or below it $\pi_2$ decreases while positive. For $u=1$ the peak lies in $`(\lambda_6,\lambda_5)`$. Writing $`h_i=1-L_i`$, the exact peak parameter is the unique root there of
```math
-\beta_2+s_3\beta_3 h_3+s_5 \beta_5 h_5+
s_3s_5\left((\beta_5-\beta_3)h_5^2/2-\beta_5 h_3 h_5\right)=0 .
```
This follows by differentiating $`\pi_2/s_2=h_2-s_3h_3^2/2-s_5h_5^2/2+s_3s_5(h_3h_5^2/2-h_5^3/6)`$. Substitution brackets the root between $0.7395479362$ and $0.7395479363$. The peak rate is approximately $0.6715438681$.

## Continuous budgets up to $A/c$

Let $`A>0`$ be fixed, $t$ uniform on $(0,A/c)$, and $c\downarrow0$. Write $S=t/\sqrt{1-c}$, $k=\lfloor S\rfloor$ and $X_d=dt/\sqrt{d-c}$. Then $ct$ is uniform on $(0,A)$ independently of the limiting phases $`\{S\}`$ and $`\{X_d\}`$. Indeed on any fixed subinterval of the $ct$ range, the linear flow with frequencies $(1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7)$ is equidistributed by rational independence. The change $`X_d-s_d S=-s_d\beta_d ct+o(1)`$ translates the torus continuously in $ct$, preserving conditional uniformity. The shrinking transition intervals have vanishing measure.

Split $`[0,A]`$ at the interior points among $`6-4\sqrt2,\lambda_7,\lambda_6,\lambda_5,\lambda_3,\lambda_2`$. At $u=1$ only the crossing of $R_2$ through 1 and the exits of the $L_d$ through 1 can change the polynomial pieces. For the resulting consecutive intervals $(a,b)$ define
```math
W_d(A)=\sum_{(a,b)}J_{a,b}\big(M_{d1}(\cdot,1)\big),\qquad
G_d(A)=\sum_{(a,b)}J_{a,b}\big(M_{d2}(\cdot,1)\big).
```
The degree bound makes these exact finite sums. The limiting share of row $d$ is $W_d(A)/A$ and the integer share is $`1-\sum_d W_d(A)/A`$. With $C(x)=x(x-1)/2$ on real arguments, the limiting mean losses are
```math
\mathbb E\frac{C(S)-F_c(t)}S\ \longrightarrow\,
\frac12-\frac{\sum_d G_d(A)}A,\qquad
\mathbb E\frac{C(t)-F_c(t)}t\ \longrightarrow\,
\frac12-\frac{\sum_d G_d(A)}A-\frac A4 .
```
The first identity uses $(C(S)-C(k))/S=u+O(1/S)$ with $`u=\{S\}`$. The change of units subtracts $ct/2+o(1)$ uniformly away from bounded budgets. Both normalized losses are bounded for fixed $A$ by $C(k)\le F_c(t)\le S^2/2$, so bounded budgets have no effect.

Each $`W_d,G_d`$ is constant for $A\ge\lambda_d$. Write $`W_d^*,G_d^*`$ for those constants. For $`\lambda_3\le A\le\lambda_2`$, integrating (2) gives the exact final approach
```math
W_2^*-W_2(A)=\frac{\sqrt2}{96}(\lambda_2-A)^3,\qquad
G_2^*-G_2(A)=\frac{\sqrt2}{1536}(\lambda_2-A)^4 .
```
The first two probability columns give the unshifted comparison.

| $d$ | $\pi_d(0,1)$ | $\bar \pi_d(0)$ | $`A_d(\lambda_d)`$ | $`W_d^*`$ | $`G_d^*`$ |
|---|---:|---:|---:|---:|---:|
| 2 | .595552234 | .332677448 | 1.414213562 | .418361185 | .086699391 |
| 3 | .340356339 | .159799042 | .954552704 | .107734428 | .019131275 |
| 5 | .052466048 | .016210690 | .219209799 | .005035680 | .000587199 |
| 6 | .010795996 | .002490548 | .057391741 | .000509867 | .000044668 |
| 7 | .000829382 | .000128348 | .003554019 | .000014464 | .000000876 |

In particular for $A\ge6-2\sqrt2$ the total nonintegral share is approximately $0.531655623686/A$ and the mean linear gain is approximately $0.106463408589/A$. As $A\downarrow0$ the integer share tends to $0.4886939241235\ldots$ and the normalized mean loss tends to $0.3572653123807\ldots$. An independent check is $`g'(\lambda)=-\sum \beta_d\bar \pi_d(\lambda)`$, obtained by differentiating the winning line almost surely, hence $`\sum \beta_d W_d^*=g(0)=0.142734687619\ldots`$.
