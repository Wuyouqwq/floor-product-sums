# Arithmetic fluctuations in the loss from rounding

[Higher products](README.md) · [Deductions and rigidity](deductions.md) · [Chinese proof index](zh/guide.md)

Subtract a fixed $`a\gt0`$ from each pair product before rounding down, and discard negative scores. With any finite number of nonnegative coordinates allowed, write

```math
\begin{aligned}
F_a^-(t)&=\max_{\sum_i x_i=t}\sum_{i\lt j}\max\{0,\lfloor x_ix_j-a\rfloor\},\\
t&=N\sqrt{2aN},\qquad
E_N(a)=\frac a2 N(N-1)(2N-1)-F_a^-(t).
\end{aligned}
```

The parameter $`N`$ is real unless we specify integer rows. The actual length of a list is $`n`$. The loss $`E_N(a)`$ is measured from a smooth reference value, so its fractional part matters. We use $`\{x\}=x-\lfloor x\rfloor`$ for the directed remainder and $`\|x\|`$ for distance to the nearest integer.

The scale depends on what is sampled. With integer $`N`$ and a uniformly sampled deduction, the typical loss is $`N^{14/23}`$. Fix a positive rational deduction and sample the total $`t`$ on a long real interval, and the typical scale becomes $`N^{2/3}`$. Even on this second scale, a random displacement of order $`1/N`$ in $`N`$ can produce a different limiting experiment.

## 1. Two integer approximations for a random deduction

Fix a nondegenerate compact interval $`I\subset(0,\infty)`$. Take $`a`$ uniformly in $`I`$ and let the integer $`N`$ tend to infinity. Put $`P=N^{1/46}`$ and $`U=P^{28}=N^{14/23}`$. For some $`C_I`$ and all sufficiently large $`N`$, [the parameter estimates, §1](zh/proofs/irrational.md) give

```math
\begin{aligned}
\Pr(E_N\le U/L)&\ll_I L^{-23/12}
&& (1\le L\le P),\\
\Pr(E_N\gt C_I LU)&\ll_I L^{-23/12}
 +\frac{\log P}{P^{14}\sqrt L}
&& (1\le L\le P^{18}).
\end{aligned}
```

In particular $`\mathbb E E_N\asymp_I U`$. For Lebesgue almost every fixed $`a\gt0`$, there is a set of positive integers of natural density one along which $`E_N=N^{14/23+o(1)}`$.

### Why the scale has denominator 23

Merge pairs scoring zero and remove zeros until all remaining pairs score positively. This preserves optimality because the score function is superadditive. For such a list set $`V=\sum_i(x_i-t/n)^2`$ and $`R=\sum_{i\lt j}\{x_ix_j-a\}`$. Expanding the square of the sum gives its exact loss

```math
a(n-N)^2\left(\frac Nn+\frac12\right)
-\frac a2(n-N)+\frac V2+R .
```

For integer $`N`$ the first two terms together are nonnegative. A budget $`W=o(N)`$, $`W\ge1`$, therefore confines the length to $`N+O_I(\sqrt W)`$. More is true. With $`Z=\sqrt{2aN}`$, the [four-point argument, §2, equation (3)](zh/proofs/irrational.md) gives a positive integer $`d`$, $`z=\sqrt{d+a}`$ and $`y_i=x_i-z`$ satisfying

```math
\begin{aligned}
|z^2-Z^2|&\ll_I\sqrt W,&
\sum_i y_i^2+\sum_{i\lt j}\|y_i y_j\|&\ll_I W,\\
\|tz-na\|&\le\sum_i\|zy_i\|& &\ll_I W/N .
\end{aligned}
```

Thus most coordinates sit near one product threshold. To see what happens when the total cannot be filled with copies of $`z`$, use the scales

```math
\begin{gathered}
W=LP^{28},\quad D=\sqrt W,\quad H=L^{5/12}P^4,\quad K=L^{7/12}P,\\
\epsilon=W/N,\qquad \delta=WK/(H^2\sqrt N),\\
W=HK\sqrt N,\qquad DH\epsilon=K^2\delta=L^{23/12}.
\end{gathered}
```

First take $`P^{-1}\le L\le1`$. If $`|t-nz|\lt H\sqrt N`$, partition $`I`$ into intervals of length comparable to $`1/N`$. On each there are $`O_I(D)`$ choices of $`d`$ and then $`O_I(H)`$ choices of $`n`$. For a fixed pair the derivative of $`\sqrt{2N^3a(d+a)}-na`$ is comparable to $`N^2`$. Its distance to an integer is $`O_I(\epsilon)`$ on a fraction $`O_I(\epsilon)`$ of the interval. The union bound costs $`O_I(DH\epsilon)`$.

Otherwise $`\sum_i|y_i|\ge H\sqrt N`$. The [second approximation, §3, equations (5)–(6)](zh/proofs/irrational.md) forces

```math
1\le s\ll_I K^2,\qquad \|Z\sqrt s\|\ll_I\delta
```

for some integer $`s`$. Here is the divisibility step behind that conclusion. Write $`b_i=|y_i|`$. The terms below $`1/4`$ have sum $`O_I(\sqrt W)`$ by the pair bound, and those above $`CK`$ have sum at most $`O_I(W/(CK))`$. A dyadic block $`[Y,2Y)`$ therefore contains $`m\gg_I H\sqrt N/\sqrt{KY}`$ entries. Put $`\Delta=W/m^2`$. Then $`\Delta\ll_I\delta Y/\sqrt N`$ and $`\Delta Y^2\ll_I P^{-22}`$.

Averaging the pair errors gives two reference entries $`1,2`$ and at least half the block for which the three products $`b_1b_2,b_1b_i,b_2b_i`$ are within $`O_I(\Delta)`$ of positive integers $`k_{12},k_{1i},k_{2i}`$. Consequently

```math
b_i b_j=\frac{k_{1i}k_{2j}}{k_{12}}+O_I(\Delta)
```

even for $`i=j`$. If every diagonal numerator failed divisibility by $`k_{12}`$, assign each index a prime witnessing the failure. Two indices assigned the same prime must fail divisibility in at least one cross product, by adding the two valuation inequalities. That pair costs $`\gg_I Y^{-2}`$. There are only $`O_I(\log N)`$ primes available, so the total cost contradicts $`\Delta Y^2\ll_I P^{-22}`$. Thus some $`b_i^2=s+O_I(\Delta)`$. The bound on $`\|zy_i\|`$ and $`|z-Z|\ll_I D/\sqrt N`$ give the asserted approximation. Its probability is $`O_I(K^2\delta)`$ by differentiating $`Z\sqrt s`$ in $`a`$ and summing over $`s`$.

These two ways of spending a small budget have the same probability bound. Replacing $`L`$ by its reciprocal gives the first tail inequality.

### Turning the approximations into a list

For $`1\le L\le P^{18}`$, the [two second moment estimates, §§5–6](zh/proofs/irrational.md) give, outside the exceptional probability in the upper tail,

```math
\begin{gathered}
|z^2-Z^2|\ll_I D,\quad H\le t/z-n\le4H,\quad
0\le\{tz-na\}\lt\epsilon/10,\\
s\asymp_I K^2,\qquad 0\le c-z\sqrt s\ll_I\delta
\end{gathered}
```

with positive integers $`d,n,s,c`$. The second estimate works simultaneously for all admissible $`d`$, so adding the exceptional probabilities suffices.

Write $`tz-nz^2=jc+b`$ with $`j`$ integral and $`0\le b\lt c`$. Start with $`n`$ copies of $`z`$, add $`c/z`$ to $`j`$ of them and $`b/z`$ to one more. This fills the total exactly. There are $`j\asymp_I H\sqrt N/K`$ full increments. Their squared deviations cost $`O_I(jK^2)=O_I(W)`$. Pairs between an unchanged entry and a full increment have zero remainder. The last entry costs at most $`O_I(N\epsilon+j)`$. Between full increments the remainder is at most $`c^2/z^2-s\ll_I K\delta/\sqrt N`$, giving a total $`O_I(W)`$. The direction of the last approximation is essential here. Approaching an integer from below could charge nearly one point per pair.

At $`L=1`$ this construction uses about $`P^{26}=N^{13/23}`$ increments of size $`P`$. The [structural theorem, §10](zh/proofs/irrational.md) also finds such a group in every merged optimizer, with comparison constants chosen for any prescribed high probability.

Finally, a single adjusted entry gives $`E_N\ll_I N=UP^{18}`$ uniformly. Integrating the upper tail and using the lower tail at a large constant proves the mean estimate. Taking $`L=(\log N)^2`$, the expected exceptional fractions on $`[2^j,2^{j+1})`$ are summable in $`j`$. For almost every deduction these fractions tend to zero, proving the density-one assertion.

## 2. Finer terms and the small-loss tail

Keep the random deduction of §1. The following finite search resolves two terms below $`P^{28}`$. For integers $`1\le d,n,s\le N^2`$ put

```math
\begin{gathered}
z=\sqrt{d+a},\quad X=z^2-Z^2,\quad h=t/z-n,\quad
\theta_s=\lceil Z\sqrt s\rceil-Z\sqrt s,\quad c=\lceil z\sqrt s\rceil,\\
\mathcal E_0=\frac{3X^2}{32a}+N\{tz-na\}
 +Z\left(\frac{|h|\sqrt s}{2}+\frac{h^2\theta_s}{\sqrt s}\right).
\end{gathered}
```

Factor $`s=bk^2`$ with $`b`$ squarefree and keep only $`\gcd(c,k)=1`$. Let $`M_0`$ be the least retained cost and $`\mathcal C`$ the retained triples within $`P^{27}`$ of it. For these triples set

```math
Q=\frac{|\lfloor tz-nz^2\rfloor|}{c},\quad
\xi=\{sQ\},\qquad
\rho(c,k)=\max_{1\le j\lt k}
\frac{(j/k)(1-j/k)}{\lceil cj/k\rceil-cj/k},
\quad \rho(c,1)=0 .
```

The [three-term formula, §§1 and 4–7](zh/proofs/secondary.md) is

```math
E_N=\min_{\mathcal C}\left(\mathcal E_0+Q\xi-\frac{c\xi}{2}\rho(c,k)\right)
+O_{\mathbb P}(P^{22}).
```

Here $`O_{\mathbb P}`$ denotes boundedness in probability after division by the indicated scale. The first correction costs $`O_{\mathbb P}(P^{26})`$ because rounding a row of the second group leaves a common remainder. A smaller group with a fraction $`j/k`$ of the main displacement can save $`O_{\mathbb P}(P^{24})`$. The saving vanishes when $`k=1`$. With probability tending to one $`\mathcal C`$ contains exactly one triple. Several lists can still induce that triple.

**Why the lower tail has exponent $`23/10`$.** Every subsequential weak limit of $`E_N/P^{28}`$ has an absolutely continuous distribution function $`F`$ on the positive half-line, with $`F(0)=0`$ and

```math
F(y)\asymp_I y^{23/10}\quad(y\downarrow0),
\qquad 1-F(y)\ll_I y^{-23/10}\quad(y\ge1).
```

Uniqueness of the limiting law is open in these estimates. The exponent refines the finite-sample bound of §1. First pass to a weak limit, then shrink the loss window.

To derive it, scale the primary coordinates as $`(x,h',v)=(X/P^{14},h/P^4,P^{18}\{tz-na\})`$ and the secondary coordinates as $`(u,w)=(\sqrt s/P,P^2\theta_s)`$. The limiting cost is

```math
Ax^2+v+B\left(\frac{|h'|u}{2}+\frac{(h')^2w}{u}\right),
\qquad A=\frac3{32a},\quad B=\sqrt{2a}.
```

The [conditional factorial moment identities, §§2–4, equations (4)–(5)](zh/proofs/parameter_law.md) give the first two Poisson moments for the primary points conditional on $`a`$ and the entire secondary configuration, with unit intensity. The secondary points conditional on $`a`$ have the first two Poisson moments with intensity $`2u\,du\,dw/\zeta(3)`$.

For a remaining budget $`r`$ inside the parentheses and $`l=|h'|\gt0`$, the mean number of usable secondary points is

```math
\frac2{\zeta(3)l^2}\int_0^{2r/l}u^2(r-lu/2)\,du
=\frac{4r^4}{3\zeta(3)l^5}=\lambda .
```

The probability of at least one is between $`\lambda/(1+\lambda)`$ and $`\min(1,\lambda)`$. Integrating in $`l`$ gives an expected usable length comparable to $`r^{4/5}`$, with second moment $`O(r^{8/5})`$ by integrating the tail against $`2l`$. Thus the random volume available to primary points has mean of order $`y^{1/2+4/5+1}=y^{23/10}`$, and second moment of order at most $`y^{46/10}`$ by Cauchy–Schwarz. Conditional inclusion and exclusion to two terms now gives the claimed lower-tail order. Counting all secondary hits separately would instead integrate a divergent $`l^{-5}`$.

See [§§5–6, equations (9)–(16)](zh/proofs/parameter_law.md) for the right tail, explicit two-sided constants and the next correction. In particular, conditional on $`E_N\le yP^{28}`$, the law of $`(E_N-M_0)/Q_*`$ approaches uniform measure on $`[0,1]`$ in the successive limits $`N\to\infty`$, $`y\downarrow0`$. Here $`Q_*`$ belongs to the first minimizing triple in lexicographic order, and the ratio may be assigned arbitrarily if $`Q_*=0`$.

## 3. Bounds for an individually specified deduction

Fix irrational $`a\gt0`$. Its irrationality exponent $`\mu`$ is the supremum of $`\nu`$ for which $`|a-p/q|\lt q^{-\nu}`$ holds for infinitely many reduced fractions. Each row below means that, for every fixed $`\eta\gt0`$,

```math
N^{\sigma_- -\eta}\lt E_N(a)\le N^{\sigma_+ +\eta}
```

on a set of integers of natural density one. All applicable bounds may be combined.

| Hypothesis | $`\sigma_-`$ | $`\sigma_+`$ |
| --- | --- | --- |
| Any irrational $`a`$ | $`1/2`$ | $`5/7`$ |
| $`\mu\le14/3`$ | $`1/2`$ | $`2/3`$ |
| $`\mu\lt4`$ | $`\min(14/23,(\mu+9)/(7\mu-2))`$ | $`2/3`$ |
| $`\mu\le3`$ | $`14/23`$ | $`21/32`$ |
| $`\mu\le41/16`$ | $`14/23`$ | $`7/11`$ |

The last row includes every quadratic irrational. The [general lower bound, §§1–5](zh/proofs/exponent_bounds.md) uses no restriction on $`\mu`$. The [Diophantine estimates, §§5–11](zh/proofs/diophantine.md) give the finer bounds. The lower exponent $`14/23`$ holds through $`\mu=47/15`$.

The [uniform estimate with exponent $`8/11`$](zh/proofs/universal.md) combines translations of the product threshold and row residues in one quadratic sum. [Differencing in two directions, §§3–6](zh/proofs/tangent.md) retains the spacing between thresholds and improves the result to

```math
\sup_{a\in I}\frac1X\#\{1\le N\le X:E_N(a)\gt N^{5/7+\eta}\}
\le X^{-\min(\eta/12,\,1/420000)+o(1)} .
```

Here rationals are included. One value of $`a`$ is used throughout each count. If $`a`$ may change on every row, [§14, equation (31)](zh/proofs/exponent_bounds.md) gives $`\sup_{a\in I}E_N(a)\le N^{6/7+o(1)}`$ even for real $`N`$.

## 4. A fixed rational deduction and a random real total

From here on fix a reduced positive fraction $`a=p/q`$. The [one-dimensional reduction](zh/rigidity.md) attaches to every positive integer $`d`$ the point

```math
u_d=\frac{qd+p-2pN}{N^{1/3}},\qquad
v_d=\frac{N^{1/3}}q\{qt\sqrt{d+a}\},\qquad
\gamma=\frac3{32pq}.
```

Put $`M=N^{2/3}\min_d(\gamma u_d^2+v_d)`$. Uniformly for large real $`N`$,

```math
E_N=M+O_a\left(\sqrt N+M^{3/2}/\sqrt N\right).
```

The bound $`M\ll_a N^{3/4}`$ proved in §6 makes the error $`O_a(N^{5/8})`$, smaller than the scale of the minimum studied here.

Take **$`t`$ uniform on $`[T,2T]`$** and $`H=(T^2/(2a))^{1/9}`$. Thus $`N=(t^2/(2a))^{1/3}\asymp_a T^{2/3}`$. For fixed $`y\gt0`$, let $`X_y`$ count points in

```math
B_y=\{(u,v):v\ge0,\ \gamma u^2+v\le y\},\qquad
\lambda=|B_y|=\int_{\mathbb R}(y-\gamma u^2)_+\,du
=\frac{4y^{3/2}}{3\sqrt\gamma}.
```

Write $`(X)_j=X(X-1)\cdots(X-j+1)`$. The [continuous sampling theorem, §§1 and 3–8](zh/proofs/real_metric.md) yields

```math
\mathbb E(X_y)_j\longrightarrow\lambda^j\quad(1\le j\le3),
\qquad
\mathbb E(X_y)_4\sim\frac23 C_a y^3\log H .
```

The constant is given by equation (21) there, with $`C_{1/2}=448\zeta(2)/(3\zeta(3))`$. In the range $`K/\sqrt H\to\infty`$, $`K/H^{2/3}\to0`$, the probability of $`X_y\ge K`$ is asymptotic to $`C_a y^3 K^{-4}`$.

Even away from the origin there is a fourth moment discrepancy. For a fixed nondegenerate compact interval $`J`$ avoiding zero and $`X`$ counting points in $`J\times[b,b+y]`$, $`b\ge0`$, the [window theorem, §§1 and 5–7](zh/proofs/window.md) gives

```math
\lim_{T\to\infty}\mathbb E(X)_4
=(|J|y)^4+C_a y^3\int_J\frac{dx}{|x|}.
```

Rare events of probability comparable to $`H^{-2}`$ produce about $`\sqrt H`$ points near a single horizontal location. On magnification they trace a parabola. The reciprocal weight explains the logarithmic divergence as the window approaches zero, although the fixed-window theorem alone cannot be applied to shrinking windows.

### Why every weak limit has the Poisson fourth moment

Extend the points vertically by replacing the fractional part by $`qt\sqrt{d+a}-k`$ for all $`k\in\mathbb Z`$. This leaves every fixed bounded upper window unchanged for large $`T`$. The [fourth moment theorem, §§2–4](zh/proofs/fourth.md) gives tightness, the separated-window fourth moment estimate and invariance of each weak limit under the shears

```math
(x,v)\mapsto(x,v+b_0+b_1x+n\Lambda x^2+b_3x^3),
\qquad \Lambda=\frac3{4p},\quad n\in\mathbb Z,\quad b_0,b_1,b_3\in\mathbb R.
```

The first three factorial moments pass to the limit by the uniform count tail $`O(K^{-4})`$. In particular there are almost surely no two points with equal horizontal coordinate. The separated-window estimate and lower semicontinuity imply that the fourth factorial moment measure $`\mu_4`$ of a limit satisfies $`\mu_4\le\mathrm{Leb}^{\otimes4}`$.

Suppose the difference charges a compact set with coordinates bounded by $`C`$ and horizontal separations bounded below. Simultaneously shear the four points. The matrix taking the four coefficients to the four vertical shifts is a Vandermonde matrix with one column scaled by $`\Lambda`$, so its inverse is uniformly bounded there. Taking coefficients on a sufficiently coarse integer grid gives disjoint copies. A box $`B=[-C,C]\times[-L,L]`$ accommodates $`\gg L^4`$ copies in $`B^4`$, all of equal positive deficit by invariance.

Yet for the limiting count $`X`$ in $`B`$, writing $`b=|B|`$, the first three moments and $`\mathbb E X^4\ge(\mathbb E X^2)^2`$ give

```math
b^4-\mathbb E(X)_4
\le b^4+6b^3+7b^2+b-(b^2+b)^2=O(L^3).
```

This contradiction proves equality. The original fourth moments fail uniform integrability. The argument leaves open whether the entire limiting process is Poisson.

For $`F_T(y)=\Pr(E_N/N^{2/3}\le y)`$, the event of interest is a nonempty $`B_y`$, up to a vanishing change in $`y`$. Its boundary has zero limiting intensity. Applying four and three terms of inclusion and exclusion to each limit gives

```math
\lambda-\lambda^2/2+\lambda^3/6-\lambda^4/24
\le\liminf F_T(y)\le\limsup F_T(y)
\le\lambda-\lambda^2/2+\lambda^3/6 .
```

Also $`\limsup(1-F_T(y))\le(1+\lambda+\lambda^2/2)^{-1}`$. Indeed the polynomial $`R(X)=1+\lambda-X+((X)_2-2\lambda X+\lambda^2)/2`$ satisfies $`\mathbb E R(X)^2=R(0)`$ in the limit, so the zero count has probability at most $`1/R(0)`$. See [§5 of the fourth moment proof](zh/proofs/fourth.md). A bound uniform for large $`T`$ and all $`y\ge1`$ is $`1-F_T(y)\ll_a y^{-3}`$ by [the two-interval estimate, §11](zh/proofs/real_metric.md).

## 5. Randomizing a single turn of the phase

A different sampling rule does yield a Poisson limit. Let $`m\to\infty`$ through integers and now put $`H=m^{1/3}`$. Choose $`\theta_0\in[0,1]`$ rational of reduced denominator $`D`$ and $`\sigma\in\mathbb R`$, both allowed to vary with $`m`$. Set

```math
N=m+\theta_0+\frac{4\sigma}{3H}+\frac{U}{3pm},
\qquad U\sim\mathrm{Unif}[0,1],\qquad
B=D(1+|\sigma|).
```

Assume $`B\to\infty`$ and $`\log B=o(\log m)`$. The [one-turn theorem, §§1–5](zh/proofs/local_poisson.md) gives independent Poisson limits of the corresponding areas for counts in any finite collection of disjoint bounded rectangles in the upper half-plane, using $`H`$ in place of $`N^{1/3}`$ in both coordinates.

To see where the randomness enters, write $`s=qd+p-2pm`$, $`x=s/H`$, $`\theta_*=\theta_0+4\sigma/(3H)`$ and $`w=\{3pm\theta_*+3p\theta_*^2/4+U\}`$. On bounded horizontal intervals,

```math
\begin{aligned}
qt\sqrt{d+a}\equiv{}&
w+\frac{ms}2-\frac{s^2}{16p}+\frac{3\theta_0s}4
+\sigma x+\frac{x^3}{64p^2}\\
&-\frac{3\theta_0 x^2}{32pH}
+O\left(\frac{1+|\sigma|}{H^2}\right)\pmod1 .
\end{aligned}
```

Group $`s`$ by residue modulo $`\operatorname{lcm}(q,16p,4D)`$. Each group tests a cubic against shifted integer levels. Away from derivatives of magnitude below $`\epsilon`$, each root contributes at most one point in a bounded window, with probability $`O_\epsilon(1/B)`$. The [oscillatory estimate, §3, equation (9)](zh/proofs/local_poisson.md) permits joint averaging of fixed numbers of roots, using at most two branches per level. Three roots of one cubic have sum zero, so treating all branches as independent would fail. Instead merge simultaneous hits at a common level. There are $`O(B)`$ levels and the probability of a double hit at each is $`O_\epsilon(B^{-2})`$. The merged counts have all the required mixed factorial moments by the area sum in equation (13). The discarded derivative range costs $`O(\sqrt\epsilon+1/H)`$ in expected count. This proves convergence in law after the cuts are removed.

For any measurably chosen optimizer, merge zero-score pairs and discard zeros to get length $`n`$. With $`V`$ uniform on $`[-1,1]`$ independent of $`Y`$,

```math
\left(\frac{E_N}{N^{2/3}},\frac{n-N}{H}\right)
\Rightarrow\left(Y,-\frac{\sqrt{Y/\gamma}}{4p}V\right),
\qquad \Pr(Y\gt y)=e^{-4y^{3/2}/(3\sqrt\gamma)}\quad(y\ge0).
```

Indeed the minimum exceeds $`y`$ exactly when the region of area $`\lambda(y)`$ is empty in the limit. In horizontal coordinate and cost the minimizing point has density $`\mathbf1_{\gamma x^2\le y}e^{-\lambda(y)}`$. Its horizontal coordinate is therefore uniform conditional on the cost. The length formula follows from $`n-N=-(qd+p-2pN)/(4p)+O_a((1+\max(E_N,0))/\sqrt N)`$ and the almost sure gap to the next minimum.

### Shorter arcs can retain an extra sequence of points

For bounded $`\sigma`$, $`D\to\infty`$ and $`\log D=o(\log H)`$, choose $`w=w_0+hV`$ modulo one with $`V`$ now uniform on $`[0,1]`$, $`0\lt h\le1`$ and $`\log(1/h)=o(\log H)`$. Solve for $`U\in[0,1)`$ in the definition of $`w`$. If $`D^{3/2}h\to\infty`$, the Poisson law holds at every choice of center. Near a stationary point a shorter arc can retain additional points.

For instance take $`a=1/2`$, even $`m`$, $`D\equiv1\pmod{48}`$, $`\theta_0=1/D`$ and $`\sigma=0`$. Put $`\ell=1/16-3/(4D)`$ and $`P(y)=\exp(-32y^{3/2}/(3\sqrt3))`$. The [short-arc theorem and example, §§1, 3 and 6](zh/proofs/zoom.md) give the following limits for $`E_N/N^{2/3}`$.

| Sampled phase | Limiting law |
| --- | --- |
| $`\ell+V/D`$ | Survival function $`P(y)`$ for $`y\ge0`$ |
| $`\ell+D^{-3/2}+V/D^2`$ | Survival function $`P(y)((3/4-y)_++(9/4-y)_+)/3`$ for $`y\ge0`$ |
| $`\ell+V/D^2`$ | Convergence in probability to zero |

The middle factor is the probability of an empty interval for an independently shifted sequence with alternating gaps $`3/4`$ and $`9/4`$. Moving the same narrow arc by $`D^{-3/2}`$ changes the answer.

## 6. Worst real rows

For fixed reduced $`a=p/q\gt0`$, [the uniform bounds, §§1–5](zh/proofs/uniform.md) state that for all sufficiently large $`Z`$,

```math
Z^{2/3}(\log Z)^{1/3}\ll_a
\sup_{Z\le N\le2Z} E_N(a)\ll_a Z^{3/4}.
```

Here is the upper bound, including the one-sided rounding step. Set $`X=N^{1/3}`$, choose $`d_0`$ with $`|qd_0+p-2pN|\le q/2`$ and take $`d=d_0+16pj`$. For $`|j|\le3X`$ the quadratic term in the Taylor expansion has integral coefficient, so

```math
qt\sqrt{d+a}\equiv\beta+\alpha j+64pq^3j^3/X^3+O_a(X^{-1})\pmod1 .
```

Choose coprime $`b,l`$ with $`1\le l\le X^{3/4}`$ and $`|l\alpha-b|\le2X^{-3/4}`$. Put $`h=X/l^{1/3}`$ and $`G(u)=(\alpha-b/l)u+64pq^3u^3/X^3`$. Since $`G(2h)-2G(h)=384pq^3/l`$ and $`G`$ is odd, its image on $`[-2h,2h]`$ contains $`[-1/l,1/l]`$. First choose a residue $`j_0\bmod l`$ so that $`\beta+bj_0/l`$ lies within $`1/(2l)`$ of an integer plus $`\tau`$. Use $`G(u)`$ to make up this signed difference. Rounding $`u`$ to the nearest $`j\equiv j_0\bmod l`$ costs at most

```math
O_a(X^{-3/4}+lh^2/X^3)=O_a(X^{-3/4}).
```

Taking $`\tau`$ twice a bound for both errors makes the fractional part nonnegative and $`O_a(X^{-3/4})`$ without wrapping past zero. Hence $`M\ll_a X^2+X^{9/4}\ll_a N^{3/4}`$ as used in §4.

The lower bound can already occur just to the right of an integer. Uniformly for $`1\le L\le c_a(\log Z)^{1/3}`$ with some $`c_a\gt0`$,

```math
\sup_{\substack{Z\le N\le2Z\\L/3\le N^{1/3}\{N\}\le L}}E_N(a)
\asymp_a LZ^{2/3}.
```

When $`L\to\infty`$ and $`L^3=o(\log Z)`$, the supremum of $`E_N(a)/(LN^{2/3})`$ on this same set tends to a constant computable from finitely many residue classes. It equals $`9/4`$ for a half-unit deduction. See [the local bounds and gap formula, §§6–7](zh/proofs/uniform.md). Thus the typical real-row normalization need not bound the worst rows, even for the simplest even denominator.
