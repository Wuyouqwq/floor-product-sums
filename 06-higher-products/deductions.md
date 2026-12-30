# What does half a point per pair cost?

[Higher products](README.md) · [Thresholds and deductions in Chinese](zh/shift.md) · [Positive shifts](../05-shifted-products/results.md)

Divide a total $`t\gt0`$ among any finite number of nonnegative real coordinates. A pair earns one point at product $`1+a`$, two at $`2+a`$, and so on. For a fixed deduction $`a\gt0`$ the score and its maximum are

```math
f_a(u)=\max(0,\lfloor u-a\rfloor),\qquad
F_a^-(t)=\max_{\substack{n\ge1,\ x_i\ge0\\ \sum_i x_i=t}}
\sum_{1\le i\lt j\le n}f_a(x_ix_j).
```

Clipping at zero matters for small products. With $`a=1/2`$, a product below $`1/2`$ scores zero even though the raw floor is $`-1`$. A pair of ones also scores zero. The first point requires a product of at least $`3/2`$. This reverses the incentive to use many ones in the unshifted problem.

How many coordinates should carry the mass? For $`n`$ nearly equal coordinates with all pairs scoring, the loss from $`t^2/2`$ includes about $`t^2/(2n)`$ from excluding self-pairs and $`an(n-1)/2`$ from the deduction. Balancing them suggests $`n\sim(t^2/(2a))^{1/3}`$. The challenge is to control the fractional parts of all the products at once. Even an extra quarter point per pair would change the leading constant.

For $`a=1/2`$ the balance predicts $`N`$ coordinates at $`t=N^{3/2}`$. For **integer** $`N`$ the error after this approximation has a striking range. The set of subsequential limits of

```math
\frac{N(N-1)(2N-1)/4-F^-_{1/2}(N^{3/2})}{N^{2/3}}
```

is exactly $`[C,4C]`$, where $`C=3\cdot4^{2/3}/64`$. We will see why gaps of lengths two and six between certain odd integers determine the factor four.

## 1. Picking two coordinates by mass

Let $`f`$ be a nondecreasing, nonnegative integer-valued score with $`f(0)=0`$ and $`f(u)\le u`$. Define $`F_f(t)`$ by replacing $`f_a`$ above with $`f`$. A maximum exists since the attainable scores form a nonempty subset of the integers in $`[0,t^2/2]`$.

For a given vector let $`D=t^2/2-\sum_{i\lt j}f(x_ix_j)`$. Draw indices $`I,J`$ independently with probabilities $`x_i/t`$ and write $`X=x_I`$, $`Y=x_J`$. Set

```math
h(u)=1-f(u)/u,\qquad
\ell_t(u)=\frac{\sqrt u}{2}+\frac t2 h(u),\qquad
L_t=\inf_{u\gt0}\ell_t(u).
```

The expected value of $`(X+Y)/4`$ is $`\sum_i x_i^2/(2t)`$. On distinct indices add $`t h(XY)/2`$ to charge for each pair's loss. Completing a square gives

```math
\frac Dt=\mathbb E\left[
\mathbf1_{\{I=J\}}\frac X2+
\mathbf1_{\{I\ne J\}}\left(\ell_t(XY)
+\frac{(\sqrt X-\sqrt Y)^2}{4}\right)\right].
```

Zero coordinates have zero sampling probability. Keeping the diagonal term separate gives

```math
D\ge tL_t+\frac1t\sum_i x_i^2(x_i/2-L_t)
\ge tL_t-\frac12(L_t)_+^2,
\qquad v_+=\max(v,0).
\tag{1}
```

The last step minimizes $`x(x/2-L_t)`$ over $`x\ge0`$. The identity and (1) also hold for scores above the product whenever $`L_t`$ is finite.

### A scale theorem

Suppose $`\inf_{0\lt u\le B}h(u)\gt0`$ for every finite $`B\gt0`$ and $`\liminf_{u\to\infty}u^\gamma h(u)=a`$ with $`a,\gamma\gt0`$. Assume also that for every large real scale $`v`$ one can choose $`u=u(v)`$ with $`u/v\to1`$ and $`u^\gamma h(u)\to a`$ as $`v\to\infty`$. Then

```math
s=(2\gamma at)^{1/(2\gamma+1)},\qquad
\frac{t^2}{2}-F_f(t)\sim\frac{2\gamma+1}{4\gamma}\,ts.
```

For every sequence attaining this loss asymptotically and every fixed $`\epsilon\gt0`$,

```math
\frac1t\sum_{|x_i/s-1|\gt\epsilon} x_i\longrightarrow0.
```

This counts mass. There can still be many tiny coordinates.

**Proof.** A good product near $`s^2`$ gives $`L_t=O(s)`$. Whenever $`\ell_t(u)=O(s)`$, the bounded-interval assumption forces $`u\to\infty`$. The two terms of $`\ell_t`$ then bound $`w=\sqrt u/s`$ above and away from zero. On this range,

```math
\frac{\ell_t(u)}s\ge\frac w2+\frac{1-o(1)}{4\gamma w^{2\gamma}}.
```

The limiting function has its unique minimum at $`w=1`$, and good products attain that minimum asymptotically. Apply (1) and use $`s^2=o(ts)`$.

For the matching construction, monotonicity gives $`f(u)/u\to1`$ by comparison with a good product near $`(1-\eta)u`$ for each fixed $`\eta\in(0,1)`$, then letting $`\eta\downarrow0`$. Thus $`\sup_{0\le w\le U}(w-f(w))=o(U)`$. Choose a good $`u\sim s^2`$, put $`z=\sqrt u`$, and take $`m=\lfloor t/z\rfloor`$ copies of $`z`$ with remainder $`b=t-mz`$. The loss is

```math
\frac{mz^2+b^2}{2}+\binom m2 u h(u)+m(bz-f(bz))
=\frac{ts}{2}+\frac{ts}{4\gamma}+o(ts).
```

For a vector attaining the asymptotic bound, $`\Pr(I=J)\le2D/t^2=o(1)`$. The expected excess above $`L_t`$ on distinct indices, including the square in the identity, is $`o(s)`$ by (1). Uniqueness of the minimum gives $`\sqrt{XY}/s\to1`$ in probability and the square gives $`(\sqrt X-\sqrt Y)/\sqrt s\to0`$. Hence $`X/s\to1`$ in probability, as asserted.

**Example.** Award the $`k`$th point at $`b_k=k+a k^\theta`$ for $`0\lt a\lt1`$ and $`\theta\lt1`$. The thresholds increase strictly, their successive ratios tend to one, and $`u^{1-\theta}h(u)`$ increases between thresholds. At $`b_k`$ its value is $`a(k/b_k)^\theta\to a`$. Taking $`\gamma=1-\theta`$ gives coordinate scales of orders $`t^{1/5}`$, $`t^{1/3}`$ and $`t^{1/2}`$ for deductions $`a/k`$, $`a`$ and $`a\sqrt k`$ respectively. The constant deduction works for every $`a\gt0`$. See the [general scale proof](zh/scale.md).

## 2. When the deduction shrinks with the total

For fixed real $`\lambda`$ and $`t\gt|\lambda|`$, use $`\max(0,\lfloor u-\lambda/t\rfloor)`$, denote the optimum by $`G_\lambda(t)`$ and put $`D_\lambda(t)=t^2/2-G_\lambda(t)`$. Even for negative $`\lambda`$ the score is bounded by $`u/(1-|\lambda|/t)`$, so the maximum exists.

```math
\liminf_{t\to\infty}\frac{D_\lambda(t)}t
=\min_{d\in\mathbb Z_{\ge1}}\left(\frac{\sqrt d}{2}+\frac{\lambda}{2d}\right).
\tag{2}
```

The winning label changes from $`d`$ to $`d+1`$ at $`\lambda_d=d(d+1)/(\sqrt d+\sqrt{d+1})`$. Thus ones first give way to coordinates near $`\sqrt2`$ at $`2(\sqrt2-1)`$.

**Proof.** On each positive score plateau $`\ell_t`$ increases from its value

```math
\frac{\sqrt{d+\lambda/t}}2+\frac{\lambda}{2(d+\lambda/t)}
```

at the left endpoint. The zero plateau has infimum $`t/2`$. Only bounded labels can minimize, so (1) gives the lower bound. For any winning $`d`$ solve $`z_n^3-dz_n=\lambda/n`$ near $`\sqrt d`$. At $`t_n=nz_n`$, $`n`$ copies of $`z_n`$ score $`d\binom n2`$, giving equality in the limit. Adjacent lines in (2) cross at the stated strictly increasing values of $`\lambda_d`$.

Even at a tie, a sequence attaining (2) must place asymptotically all its mass near one winning size per vector. Indeed the diagonal expectation is bounded since $`L_t=O_\lambda(1)`$, so $`\sum_i x_i^3=O_\lambda(t^2)`$ and Cauchy–Schwarz gives $`\Pr(I=J)=o(1)`$. The two nonnegative excesses on distinct indices tend to zero in probability. The product approaches a winning label and the square roots of the two coordinates approach each other. If two disjoint neighborhoods carried limiting masses $`p_1,p_2\gt0`$, independent draws would land in different neighborhoods with probability tending to $`2p_1p_2`$, a contradiction. See [the critical scale](zh/critical.md).

### A typical total can behave differently

For $`\lambda\gt0`$ there is a formula with bounded error for **every** large real $`t`$. For squarefree $`s\ge1`$ let $`y_k=k\sqrt s`$ and let $`p_k`$ be finitely supported mass proportions summing to one. Define

```math
\begin{aligned}
A_p&=\sum_k p_k\frac{\lambda}{2y_k^2},\\
P_s(\theta)&=\inf_p\sum_k p_k
\left(\frac{y_k}{2}+A_p+\frac{\{k(\theta-\sqrt s A_p)\}}{y_k}\right),\\
D_\lambda(t)&=t\min_{\sqrt s\le3+\lambda}P_s(\sqrt s\,t)+O_\lambda(1).
\end{aligned}
\tag{3}
```

Here $`\{v\}=v-\lfloor v\rfloor`$. The [critical law, §§1–5](zh/proofs/critical_law.md) proves (3). At fixed $`A_p`$ the costs form a strictly convex polygonal line against $`k^{-2}`$, so two adjacent indices suffice. In the global minimum one can restrict the smaller index to $`k\sqrt s\le3+\lambda`$. Between successive changes of a floor, the mixture cost is affine in the proportion. It suffices to test the endpoints and the floor changes. The continuity argument in §2 uses a vanishing mass at one larger size to approach each floor from the right. Each resulting $`P_s`$ is continuous, piecewise affine and periodic. The lower bound in §5 moves all the floor arguments together to control rounding near a jump.

If $`t`$ is uniform on $`[T,2T]`$ and $`T\to\infty`$, the phases tend jointly to independent uniform variables $`U_s`$ on $`[0,1]`$. Indeed distinct squarefree roots are rationally linearly independent, and the average of every nonconstant Fourier mode tends to zero by integration. Thus the limiting variable is $`\min_s P_s(U_s)`$.

Exactly fourteen positive parameters give this law an atom. The [classification, §§6–11](zh/proofs/critical_law.md) includes a finite computer-assisted verification. The first is $`\lambda=4/3`$. Within $`s=1`$, sizes one and two both cost $`7/6`$ before fractional parts. Mixing them makes $`A_p`$ range over $`[1/6,2/3]`$, so throughout that half-period one can set $`A_p=\theta`$ and cancel both remainders. Only $`s=2,3`$ can undercut the plateau. Their winning intervals have lengths $`\ell_s=s(7/6-\sqrt s/2-2/(3s))/(\sqrt s-1/s)`$ by §7. Independence gives mass $`(1-\ell_2)(1-\ell_3)/2\approx0.301054`$ at $`7/6`$ in the limit.

## 3. Fixed deductions and a one-sided rounding problem

Fix $`a\gt0`$ and return to $`F_a^-(t)`$. For now $`N`$ is **real**. Define

```math
N=(t^2/(2a))^{1/3},\qquad
B(n)=\frac{t^2}{2n}+\frac{an(n-1)}2,\qquad
A=\frac{t^2}2-B(N)=\frac a2 N(N-1)(2N-1),\qquad
E=A-F_a^-(t).
```

For every fixed $`a\gt0`$ we have the following three-term expansion as $`t\to\infty`$

```math
F_a^-(t)=\frac{t^2}2-\frac34(2a)^{1/3}t^{4/3}
+\frac a2\left(\frac{t^2}{2a}\right)^{1/3}+o_a(t^{2/3}).
\tag{4}
```

Equivalently $`E=o_a(N)`$. The distinction between $`E`$ and the full loss $`t^2/2-F_a^-(t)`$ will matter.

### Accounting for every point

If a pair scores zero, merge its two coordinates. The score cannot decrease since $`f_a(u+v)\ge f_a(u)+f_a(v)`$, by monotonicity if either score vanishes and by the floor inequality otherwise. Thus an optimum can be chosen with all pairs scoring. This also proves that the *maximum* agrees with the unclipped negative floor when the length is free. Individual vectors can have different scores under the two rules.

After merging and deleting zeros write $`n`$ for the length, $`\mu=t/n`$, $`V=\sum_i(x_i-\mu)^2`$, $`r_{ij}=\{x_ix_j-a\}`$ and $`R=\sum_{i\lt j}r_{ij}`$. Expansion gives

```math
\begin{aligned}
E&=B(n)-B(N)+V/2+R,\\
B(n)-B(N)&=a(n-N)^2(N/n+1/2)-a(n-N)/2.
\end{aligned}
\tag{5}
```

The second line is at least $`a(n-N)^2/4-a/4`$, and is nonnegative for integer $`N`$. In particular $`A`$ is an upper bound for the optimum on integer $`N`$. For real $`N`$ we have $`E\ge-a/4`$.

### Constructing a vector with few rounding losses

Choose $`z=\sqrt{d+a}\asymp\sqrt N`$ with positive integer $`d`$ and an integer $`n\le t/z`$ within bounded distance of $`t/z`$. Set

```math
u=tz-nz^2,\qquad c=\lceil z\rceil,\qquad
j=\lfloor u/c\rfloor,\qquad b=u-jc,\qquad
\delta=\{u\}=\{tz-na\}.
```

Start with $`n`$ copies of $`z`$, increase $`j`$ of them by $`c/z`$, and increase one more by $`b/z`$. This spends exactly $`t`$. Only $`O(\sqrt N)`$ coordinates change by $`O(1)`$, giving $`V=O(\sqrt N)`$. The $`j`$ equal increments cost nothing against unchanged coordinates and have mutual remainders $`c^2/z^2-1=O(N^{-1/2})`$. The last increment costs $`\delta`$ against each unchanged coordinate and less than one per pair against the $`j`$ modified copies. Applying the accounting identity to this feasible vector gives

```math
E\le B(n)-B(N)+n\delta+O(\sqrt N).
\tag{6}
```

For irrational $`a`$, choose $`d`$ nearest $`2aN-a`$. Then $`t/z=N+O_a(1)`$. For any fixed $`\epsilon\gt0`$, finitely many successive backward choices of $`n`$ from $`\lfloor t/z\rfloor`$ suffice to make $`\delta\lt\epsilon`$, uniformly in the starting phase. Indeed some positive multiple of $`a`$ lies within $`\epsilon`$ of an integer at a nonzero distance. Repeating that step until it covers the circle gives the required mesh. Apply (6), let $`N`$ grow, then let $`\epsilon`$ decrease to zero. This proves (4) for irrational $`a`$.

### Rational deductions

Let $`a=p/q`$ in lowest terms, with $`p,q`$ positive integers. For $`d\ge1`$ integral set $`r=qd+p-2pN`$, $`z_d=\sqrt{d+a}`$ and define

```math
M=\min_d\left(\frac{3r^2}{32pq}+\frac Nq\{qt z_d\}\right).
```

The estimates we need are

```math
M=O_a(N^{3/4}),\qquad
E=M+O_a\left(\sqrt N+\frac{M^{3/2}}{\sqrt N}\right).
\tag{7}
```

The fractional part measures how far the phase has traveled **past** an integer. Replacing it by distance to the nearest integer would allow an almost complete point of loss on each of many edges.

Among $`q`$ consecutive choices of $`n`$ in (6) one gives $`\delta=\{qt z_d\}/q`$. When $`r=o(\sqrt N)`$ we have $`t/z_d=N-r/(4p)+O_a(r^2/N)`$. Thus (6) bounds $`E`$ above by the displayed cost for this $`d`$ plus $`O_a(\sqrt N)`$. To find a suitable $`d`$, expand

```math
qt z_d=2pN^2+\frac{Nr}2-\frac{r^2}{16p}
+\frac{r^3}{64p^2N}+O_a(r^4/N^2).
\tag{8}
```

Here is the [uniform approximation argument, §2](zh/proofs/uniform.md). Put $`X=N^{1/3}`$ and take $`d=d_0+16pj`$, starting with $`|r_0|\le q/2`$. For $`|j|\le3X`$ the quadratic coefficient is integral. Modulo one, (8) becomes

```math
\beta+\alpha j+\lambda j^3/X^3+O_a(X^{-1}),\qquad \lambda=64pq^3.
```

By pigeonholing multiples of $`\alpha`$, take coprime $`b,l`$ with $`1\le l\le X^{3/4}`$ and $`|l\alpha-b|\le2X^{-3/4}`$. Set $`h=X/l^{1/3}\ge l`$ and $`G(u)=(\alpha-b/l)u+\lambda u^3/X^3`$. Since $`G`$ is odd and $`G(2h)-2G(h)=6\lambda/l`$, its range on $`[-2h,2h]`$ contains $`[-1/l,1/l]`$.

Aim at a small positive phase $`\tau`$. Choose $`j_0\bmod l`$ so that $`\beta+bj_0/l`$ misses $`\tau`$ modulo one by at most $`1/(2l)`$. Use $`G(u)`$ to cancel the signed miss, then round $`u`$ to the nearest $`j\equiv j_0\pmod l`$. This changes $`G`$ by $`O_a(X^{-3/4}+lh^2/X^3)=O_a(X^{-3/4})`$. Choosing $`\tau`$ twice a bound for all errors ensures $`0\le\{qt z_d\}\ll_a X^{-3/4}`$. Hence $`M\ll_a X^2+N X^{-3/4}\ll_a N^{3/4}`$. A minimizer has $`r=O_a(N^{3/8})`$, so $`E\le M+O_a(\sqrt N)`$. This finishes (4).

### Why every good vector pays the one-sided cost

Write $`W=1+\max(E,0)=o(N)`$. By (5), $`n=N+O_a(\sqrt W)`$ and $`V+R=O_a(W)`$. The [rigidity lemma, §5](zh/rigidity.md) gives a positive integer $`d`$, a center $`z=\sqrt{d+a}`$ and a set $`C`$ of $`m=n-O_a(\sqrt{NW})`$ coordinates such that

```math
\begin{gathered}
f_a(x_i x_j)=d\quad(i,j\in C,\ i\ne j),\qquad
\sum_{j\in C}|z(x_j-z)|=O_a(W/N),\\
|t-nz|=O_a(W),\qquad
R\ge m\{tz-na\}-O_a(W/N).
\end{gathered}
\tag{9}
```

The proof uses four distinct indices. Delete points with $`|x_i-\mu|\gt1/10`$ and both endpoints of edges with $`r_{ij}\gt1/100`$. This deletes $`O_a(W)`$ points. On the remaining set $`I`$,

```math
(x_i-x_j)(x_k-x_l)=r_{ik}-r_{il}-r_{jk}+r_{jl},
```

because the two sides differ by an integer and each has magnitude at most $`0.04`$. With $`S=\sum_{i,j\in I}|x_i-x_j|`$, summing absolute values gives $`S^2=O_a(N^2W+NS)`$. The second term covers repeated indices. Hence some $`c_0`$ in the retained sample satisfies $`\sum_I|x_i-c_0|=O_a(\sqrt W)`$. Keep points within $`\eta/\sqrt N`$ of $`c_0`$ for sufficiently small fixed $`\eta`$. Their products vary by less than $`1/2`$, with remainders at most $`1/100`$, so all scores agree.

Put $`u_i=z(x_i-z)`$, $`U=\sum_C u_j`$ and $`Q=\sum_C u_j^2`$. At most one $`u_j`$ in $`C`$ is negative, and its magnitude is bounded by every other $`u_j`$, since all products in $`C`$ are at least $`z^2`$. Thus $`\sum_C|u_j|=O(U)`$ and $`Q=O_a(U)`$ since $`u_j=O_a(1)`$ there. The internal remainders sum to

```math
R_{CC}=(m-1)U+(U^2-Q)/(2z^2).
```

This forces $`U=O_a(W/N)`$. Averaging over $`C`$ gives $`|c_0-z|=O_a(\sqrt W/N)`$. On the deleted set outside $`I`$, Cauchy–Schwarz and $`V=O_a(W)`$ give total deviation $`O_a(W)`$ from $`\mu`$. Together these bounds yield $`\sum_i|x_i-z|=O_a(W)`$.

Finally $`r_{ij}=\{u_i+(x_i/z)u_j\}`$ for $`j\in C`$ distinct from $`i`$. Since $`x_i/z=O_a(1)`$, choosing a small remainder shows that $`u_i`$ differs from its nearest integer by $`v_i=O_a(W/N)`$. For each $`i`$ we can also choose $`j`$ with $`|u_j|=O_a(U/N)`$ and $`r_{ij}\le1/2`$, by averaging and discarding $`O_a(W)`$ edges. Then $`v_i+(x_i/z)u_j`$ is small and must be nonnegative. In particular $`v_i\ge-O_a(U/N)`$. On $`C`$ we have $`v_i=u_i`$, whence

```math
L=\sum_i v_i\ge U(1-O_a((n-m)/N))\ge0,\qquad
L\ge\{L\}=\{tz-na\}.
```

Sum $`r_{ij}\ge v_i+(x_i/z)u_j`$ over $`j\in C`$ and $`i\ne j`$, subtracting $`R_{CC}`$ to remove double counting. This gives $`R\ge mL+(t/z-m-1)U-(U^2+Q)/(2z^2)`$. Since $`t/z\ge m`$, (9) follows.

For rational $`a`$, (9) gives $`r=O_a(\sqrt W)`$ and $`n=N-r/(4p)+O_a(W/\sqrt N)`$ by expanding $`t/z`$. Also $`\{qtz\}/q\le\{tz-na\}=O_a(W/N)`$. Substitution into (5) gives

```math
M\le E+O_a(\sqrt W+W^{3/2}/\sqrt N).
```

Using $`E\le M+O_a(\sqrt N)`$ proves (7). For errors smaller than $`\sqrt N`$, (9) retains information lost in (7).

## 4. Integer values of the balancing parameter

Now take **positive integers** $`N\to\infty`$, so $`t=N\sqrt{2aN}`$, and write $`E_N=E`$. For fixed reduced $`a=p/q\gt0`$ there are three cases.

| Condition | Error $`E_N`$ |
| --- | --- |
| Even $`q`$ | $`\Theta_a(N^{2/3})`$ |
| Odd $`q`$ and $`q\nmid3(2N-1)^2`$ | $`\Theta_a(\sqrt N)`$ |
| Odd $`q`$ and $`q\mid3(2N-1)^2`$ | Eventually $`J(k)=a k(k+1)(2k+1)/2`$ |

In the last row $`0\le k\lt q`$ is the unique solution of $`4k\equiv1-2N\pmod q`$. Each estimate applies along the integers meeting its own condition. Here is the [arithmetic argument](zh/arithmetic.md).

**Even denominator.** Both $`p`$ and $`r`$ are odd. In (8) the quadratic truncation differs from an integer by at least $`1/(16p)`$, since $`8pNr-r^2`$ is odd. If $`E_N=o(N^{2/3})`$ along a subsequence, (9) gives $`r=o(N^{1/3})`$ and $`\{qtz\}=o(1)`$. The cubic correction then vanishes, a contradiction.

For the upper bound start with a bounded positive $`r\equiv p(1-2N)\pmod q`$ and advance by $`16pq`$. The quadratic truncation stays fixed modulo one. By $`r\asymp_a N^{1/3}`$ the cubic correction can exceed two, while consecutive changes of the correction including the remainder are $`O_a(N^{-1/3})`$. Take the first crossing above an integer. Then $`\{qtz\}=O_a(N^{-1/3})`$, giving $`M=O_a(N^{2/3})`$ and the required upper bound by (7).

**Odd denominator.** Choose $`1\le r\le16pq`$ congruent to zero modulo $`16p`$ and to $`p(1-2N)`$ modulo $`q`$. The moduli are coprime. The quadratic truncation is integral and the cubic term positive, so $`\{qtz\}=O_a(1/N)`$. This proves $`E_N=O_a(\sqrt N)`$.

Suppose now $`E_N=o(\sqrt N)`$ on a subsequence and put $`K=N-n`$. By (9), $`r=o(N^{1/4})`$ and $`K=r/(4p)+o(1)`$. Integrality forces $`r=4pK`$, hence $`4K\equiv1-2N\pmod q`$ and $`z^2=2a(N+2K)`$. Expansion yields

```math
tz-nz^2=3aK^2+aK^3/N+O_a(K^4/N^2).
\tag{10}
```

Its fractional part is $`O_a(W/N)`$ by (9). The leading term has denominator dividing $`q`$ and all other terms vanish. Thus $`q\mid3K^2`$, equivalently $`q\mid3(2N-1)^2`$. This proves the square-root lower bound whenever divisibility fails.

**Bounded error.** When divisibility holds, set $`K=k`$, $`n=N-k`$, $`z=\sqrt{2a(N+2k)}`$ and $`d=z^2-a`$. Both $`d`$ and $`3ak^2`$ are integers. Use $`n-1`$ copies of $`z`$ and a last coordinate $`t-(n-1)z`$. By (10) the last coordinate scores $`d+3ak^2`$ against each copy for large $`N`$, also exactly when $`k=0`$. Subtraction gives

```math
A-\left(d\binom n2+(n-1)3ak^2\right)=J(k).
```

Thus $`E_N`$ is bounded. Apply (10) to a merged optimum. Its $`K`$ is bounded and congruent to $`k`$ modulo $`q`$. Negative $`K`$ would approach an integer from below, contradicting (9). Hence $`K\ge k`$. Equations (9) and (10) give $`R\ge aK^3-o(1)`$, so (5) gives $`E_N\ge J(K)-o(1)\ge J(k)-o(1)`$. The difference $`E_N-J(k)`$ is an integer because both subtract integer scores from the same $`A`$. Equality follows for sufficiently large $`N`$.

### A third of a point

For $`a=1/3`$ every integer qualifies for the last row. The [explicit certificate, §6](zh/proofs/bounded.md) establishes the following for **all $`N\ge1000`$**.

| $`N\bmod3`$ | $`k`$ | $`E_N`$ |
| --- | --- | --- |
| 0 | 1 | 1 |
| 1 | 2 | 5 |
| 2 | 0 | 0 |

At $`N=1000`$ take $`997`$ copies of $`z=\sqrt{2008/3}`$ and one remainder. The ordinary score is $`669`$. Squaring verifies $`4\lt tz-998z^2\lt5`$, so each pair with the remainder scores $`673`$. The maximum is

```math
669\binom{998}{2}+4\cdot997=332\,833\,495=A-5.
```

The construction proves attainability. The certificate also proves optimality and counts six distinct weighted graphs up to relabeling after isolated vertices are removed. Write the edge weights as $`669+b_i+b_j`$. Five graphs use the five partitions of four as positive labels, padded with zeros. The sixth uses five ones and a single $`-1`$, again padded with zeros.

## 5. Half a point and two real roots

For $`a=1/2`$ we have $`r=2d+1-2N`$. By (7) and the even-denominator argument,

```math
E_N=\min_{\substack{r\ \mathrm{odd}\\r\ge3-2N}}
\left[\frac{3r^2}{64}+\frac N2\left\{2N^2\sqrt{1+\frac r{2N}}\right\}\right]+O(\sqrt N).
\tag{11}
```

Write the phase as $`2N^2+P_N(r)+g_N(r)`$, where $`P_N(r)=Nr/2-r^2/16`$. Odd squares are $`1`$ or $`9`$ modulo $`16`$, giving two classes.

| $`N`$ | $`P_N\equiv-1/16\pmod1`$ | $`P_N\equiv7/16\pmod1`$ |
| --- | --- | --- |
| Even | $`r\equiv\pm1\pmod8`$ | $`r\equiv\pm3\pmod8`$ |
| Odd | $`r\equiv\pm3\pmod8`$ | $`r\equiv\pm1\pmod8`$ |

The remainder $`g_N`$ is strictly increasing because $`(1+u)^{-1/2}`$ lies above its tangent at zero away from zero. Let $`\rho_+,\rho_-`$ solve $`g_N(\rho_+)=1/16`$ and $`g_N(\rho_-)=-7/16`$. For large $`N`$,

```math
\rho_+=(4N)^{1/3}+O(N^{-1/3}),\qquad
\rho_-=-(28N)^{1/3}+O(N^{-1/3}).
```

From each **exact** root walk right to the first allowed integer in its column. Call the distances $`D_+,D_-`$. Both lie in $`[0,6)`$ since gaps alternate between two and six. Using approximate roots to round an individual value can skip a valid integer.

Put $`C=3\cdot4^{2/3}/64`$, $`Y_N=E_N/(CN^{2/3})`$ and $`b=7^{2/3}`$. Then

```math
Y_N=\min\left(1+\frac{D_+}2,\ b\left(1+\frac{D_-}2\right)\right)+O(N^{-1/6}).
\tag{12}
```

**Proof.** Near either root, $`g_N'(r)=3r^2/(64N)+O(|r|^3/N^2)`$. At a bounded distance $`D\ge0`$ to the right of the matching root $`\rho`$, the expression inside the minimum in (11) is $`3\rho^2(1+D/2)/64+O(N^{1/3})`$. The first positive-root candidate thus costs at most $`(4+o(1))CN^{2/3}`$. The quadratic cost alone confines any minimizer to $`|r|\le(32N)^{1/3}(1+o(1))`$, so $`|g_N(r)|\le1/2+o(1)`$. Within this range the required fractional part $`O(N^{-1/3})`$ forces approach to one of the two stated levels from above or exact equality. The derivative there is of order $`N^{-1/3}`$, so the distance is bounded. In each column the leading cost increases with distance. Including the error from (11) proves (12).

### Sampling integer values of $`N`$

Choose $`N`$ uniformly from $`1,\ldots,K`$ and let $`K\to\infty`$. For every real $`x`$,

```math
\Pr(Y_N\gt x)\longrightarrow H(2(x-1))H(2(x/b-1)),\qquad
H(s)=
\begin{cases}
1,&s\lt0,\\
((2-s)_++(6-s)_+)/8,&s\ge0.
\end{cases}
```

Indeed on either parity class $`(\rho_+/8,\rho_-/8)`$ is uniformly distributed modulo one. The cube-root approximations differ by $`o(1)`$, and every nonzero integer Fourier mode of those approximations has phase $`\alpha N^{1/3}`$ with $`\alpha\ne0`$ since $`\sqrt[3]7`$ is irrational. Summation on a parity class differs from the corresponding integral by $`O_\alpha(K^{1/3})`$ by integrating the absolute derivative. The integral is $`O_\alpha(K^{2/3})`$ by substituting $`v=N^{1/3}`$ and integrating by parts. The normalized sums vanish.

Thus the two distances are asymptotically independent. On a circle of circumference eight, the portions of the two gaps more than $`s\ge0`$ from the next marker have lengths $`(2-s)_+`$ and $`(6-s)_+`$. This proves the tail formula. For example the limiting proportions above two and three are $`1/2`$ and $`1/4`$. Every open subinterval of $`[1,4]`$ has positive limiting probability, and (12) excludes even sparse limits outside that interval. This proves the opening claim. See the [two-root proof](zh/half.md) and the [general even-denominator law, §§1–5](zh/proofs/even_law.md).

## 6. What changes when we change the sample?

The results below depend on which quantity we sample and which parameters we hold fixed. [Irrational shifts and sampling](arithmetic.md) develops the continuous and irrational cases in detail.

**A fixed residue class.** For $`a=1/5`$, let $`N`$ run uniformly through the positive integers up to $`K`$ in one fixed class $`0,1,2`$ or $`4`$ modulo five, with $`K\to\infty`$. The [odd-denominator law, §§1 and 6–10](zh/proofs/odd_square.md) gives the same limiting distribution of $`E_N/\sqrt{2N/5}`$ in all four classes. Its support is $`[2,4]`$, with an atom at four. The sets of all subsequential limits are larger. They are $`[1,4]`$ in classes $`0,1`$ and $`[3/2,4]`$ in classes $`2,4`$. The extra limits come from exceptional near-integer values of $`\sqrt{2N/5}`$ of density zero. Class $`3`$ has $`E_N=0`$ identically.

**A continuous total.** Fix any reduced positive rational $`a=p/q`$ and sample $`t`$ uniformly on $`[T,2T]`$. Now $`N=(t^2/(2a))^{1/3}`$ is real. As $`T\to\infty`$, $`E/N^{2/3}`$ is bounded above and away from zero in probability. The [continuous sampling estimates, §§1–3 and 11](zh/proofs/real_metric.md) count candidate points

```math
\left(\frac{qd+p-2pN}{N^{1/3}},
\frac{N^{1/3}}q\{qt\sqrt{d+a}\}\right).
```

A cost of at most $`y`$ in $`M/N^{2/3}`$ means a point lies on or below $`v=y-3u^2/(32pq)`$ in the upper half-plane. The first three factorial moments of the count there tend to those of a Poisson variable with mean equal to the area. The fourth grows logarithmically for fixed $`y\gt0`$. This leaves weak convergence to a Poisson process open for this sample.

For a different sample take integers $`m\to\infty`$, $`U`$ uniform on $`[0,1]`$ and $`N=m+4\log(m)/(3m^{1/3})+U/(3pm)`$. The [short-interval theorem, §1](zh/proofs/local_poisson.md) gives a Poisson limit with unit intensity. The empty-region probability yields

```math
\Pr(E/N^{2/3}\gt y)\longrightarrow
\exp\left(-\frac{4y^{3/2}}{3\sqrt{3/(32pq)}}\right)
\qquad(y\ge0).
```

Worst cases differ again. The [uniform bounds, §§2–5](zh/proofs/uniform.md) show that $`\sup_{Z\le N\le2Z} E\gg_a Z^{2/3}(\log Z)^{1/3}`$ over real $`N`$, even for $`a=1/2`$.

**A random deduction.** Fix an integer $`N`$ and choose $`a`$ uniformly on a nondegenerate compact interval $`I\subset(0,\infty)`$, with $`t=N\sqrt{2aN}`$. As $`N\to\infty`$, $`\mathbb E E_N(a)\asymp_I N^{14/23}`$. The [two approximation estimates, §§1–8](zh/proofs/irrational.md) also give, for Lebesgue-almost every **fixed** $`a\gt0`$, a set of positive integers of natural density one on which $`E_N(a)=N^{14/23+o(1)}`$.

Why this exponent? With loss budget $`W`$, roughly $`\sqrt W`$ main thresholds and $`H`$ choices of length must together find a fractional part of size $`W/N`$. Correcting a mass discrepancy of order $`H\sqrt N`$ with individual deviations of order $`K`$ costs order $`HK\sqrt N`$ in variance. The secondary group must also make its mutual products land close to thresholds. These estimates suggest the balance

```math
\sqrt W\,H\,W/N=1,\qquad HK\sqrt N=W,\qquad
K^2\,WK/(H^2\sqrt N)=1.
```

It predicts $`K=N^{1/46}`$, $`H=N^{2/23}`$ and $`W=N^{14/23}`$. The [inverse estimate in §3 and the second-moment arguments in §§5–7](zh/proofs/irrational.md) justify the prediction. Under uniform sampling of $`a`$, for each fixed $`\epsilon\gt0`$ and all large $`N`$, with probability at least $`1-\epsilon`$ every merged optimum has a secondary group of order $`N^{13/23}`$ at distance of order $`N^{1/46}`$ from its main center. Constants can depend on $`I,\epsilon`$ as in §10. The [parameter distribution bounds, §1](zh/proofs/parameter_law.md) give left-tail order $`y^{23/10}`$ as $`y\downarrow0`$ for every weak subsequential limit of $`E_N(a)/N^{14/23}`$. Uniqueness of the limiting law remains open.

**A specified irrational deduction.** For each fixed irrational $`a\gt0`$, sample integers $`2\le N\le X`$ uniformly. Every weak subsequential limit of $`\log(1+E_N(a))/\log N`$ is supported in $`[1/2,5/7]`$ by the [lower bound (1)](zh/proofs/exponent_bounds.md) and [upper bound (1)](zh/proofs/tangent.md). For quadratic irrationals the [Diophantine estimates, §§1 and 10–11](zh/proofs/diophantine.md) narrow this interval to $`[14/23,7/11]`$. A single exponent need not describe every fixed irrational. On a dense $`G_\delta`$ set of measure zero [constructed in §§11–12](zh/proofs/even_law.md), each parameter admits, for every $`\theta\in[1/2,2/3]`$, a sequence of sample bounds $`X_j\to\infty`$ along which the observed exponent converges in probability to $`\theta`$.
