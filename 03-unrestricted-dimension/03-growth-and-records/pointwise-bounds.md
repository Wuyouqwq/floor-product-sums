# Pointwise estimates for the number of exact optimizers on a plateau

Within a plateau of $g$, targets closer to the right endpoint tend to have fewer exact optimizers. For instance, on the plateau with $g(M)=135$, the right endpoint $M=9{,}045$ has only one exact optimizer, whereas [M = 8,934](../../reader.html#score/8934), 111 units to its left, has 40,265. To estimate **the count at a given target**, we need both the size of $M$ and its distance from the right endpoint.

Let $x$ be a finite vector of nonnegative reals. Write $T(x)=\sum_i x_i$ for its coordinate sum and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$ for the sum of its floored pairwise products. Let $g(M)$ be the minimum sum subject to $\Phi(x)\ge M$, and $F(t)$ the maximum, under $T(x)=t$, of $\Phi(x)$. The count $N(M)$ of exact optimizers includes only solutions satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. We consider only plateaus with zero offset, so $g(M)=p/\sqrt d$ with $p$ a positive integer and $d=1,2,3,5,6,7$. All logarithms are natural.

## 1. Pointwise estimates

Write the distance from the target to the right endpoint of its plateau as
```math
\ell=F(g(M))-M .
```
This distance is always nonnegative. [Exact counts on a plateau](../02-counts-and-inverse-questions/recurring-counts.md) often use the baseline $H_d(p)$ and write $h=H_d(p)-M$. For example, the plateau with minimum sum $24\sqrt5$ has baseline 1,380 and right endpoint 1,381. Thus $M=1{,}379$ gives $h=1$ and $\ell=2$.

The following asymptotics hold along any sequence of such targets with $\ell\to\infty$, even if we always choose the left endpoint. Write
```math
A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad C=3(A/2)^{2/3},\qquad
f_d(W)=CW^{1/3}-L_d(2W/A)^{2/9}+D_d(2W/A)^{1/9}\quad(W\ge0).
```

**Nonintegral minimum sum.** For $d=2,3,5,6,7$,
```math
\boxed{\log N(M)=f_d(2d\ell)+O_d(\log(\ell+2)).} \tag{1}
```
For example, when $d=2$ and the target is at distance $\ell$ from the right endpoint, the first three terms of the logarithm of the count are approximately
$`5.250189\,\ell^{1/3}-1.803945\,\ell^{2/9}+0.934715\,\ell^{1/9}`$.

**Integral minimum sum.** If $g(M)=k$, then $\ell=\binom k2-M$ and
```math
\boxed{\log N(M)=
\max\{f_1(2\ell),\, f_4((8\ell-4k)_+)\}
+O(\log(\ell+2)).} \tag{2}
```
Here $x_+=\max(x,0)$. The first branch counts integral solutions and the second counts half-integral solutions with at least one nonintegral entry. For sufficiently large $k$ on a sufficiently long plateau, the second branch first appears at $\ell=\lfloor k/2\rfloor$ and can overtake the first only around $2k/3$. Section 4 locates this transition more precisely.

**Why take the maximum?** The two classes are disjoint, so we add their counts. For example, the 40,265 solutions above comprise 13,782 integral solutions and 26,483 half-integral solutions with a nonintegral entry. Only when estimating the logarithm may we replace the total by the larger count, with error at most $\log 2$ in the logarithm. Here $W_1=2\ell=222$ and $W_4=8\ell-4k=348$ are the two arguments in (2).

| $d$ | $L_d$ | $D_d$ |
|---:|---:|---:|
| 1 | 0 | 0 |
| 2 | 1.369476 | 0.814413 |
| 3 | 2.300576 | 1.681400 |
| 4 | 2.829324 | 2.263003 |
| 5 | 3.478252 | 3.138352 |
| 6 | 3.661047 | 3.355788 |
| 7 | 4.266005 | 4.367329 |

If $\ell$ stays bounded, the counts on these plateaus stay bounded as well. Use the [exact recurrence](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) in this case. Positive offsets and minimum sums involving mixed radicals have a separate classification. In particular, the logarithm is undefined when $N(M)=0$. The three-term expansion for the logarithm also lacks the precision to compare adjacent counts directly. Use the [ratio of successive terms](adjacent-ratios-and-records.md) to compare growth rates. For relative error tending to zero, use the [asymptotic equivalent with explicit constant](../proofs/04-asymptotics-and-sampling/relative-error-bounds.md), still adding the two branches when the minimum sum is integral.

### Exact definitions of the constants

Let
```math
J=\int_0^\infty\left(\frac1{x^2}-\frac1{e^{x^2}-1}\right)dx,\qquad
c_d=\frac{\pi^2}{4d^2},\qquad H_{rs}=rs\bmod d\quad(1\le r,s \lt d).
```
Write $P(y)=y^{\mathsf T}Hy$. For $d>1$ let $`y^*`$ minimize the expression below in the positive orthant, and set $`P_*=P(y^*)`$ and $`\theta_r^*=c_d/(y_r^*)^2`$. Define
```math
L_d=\min_{y_r>0}\left(P(y)+c_d\sum_r\frac1{y_r}\right)=3P_*,
\qquad
D_d=\frac Jd\sum_r\theta_r^*-\frac{2P_*^2}{3A}. \tag{3}
```
For $d=1$ use the empty vector and set all sums and $`P_*`$ to zero.

In the coordinates $y_r=e^{v_r}$ the objective is strictly convex, since the matrix entries are nonnegative and the reciprocal terms are strictly convex. On any sublevel set at a finite level, the $y_r$ stay away from zero. Each row has a positive entry, so the $y_r$ are also bounded above. Thus the minimizer exists and is unique. Taking the dot product of the stationarity condition $`2Hy^*=\theta^*`$ with $`y^*`$ gives $`L_d=3P_*`$. Symmetry under simultaneous reversal of the residues gives $`y_r^*=y_{d-r}^*`$, so
```math
(y_r^*)^2 d\sum_{s:\,d\nmid rs}y_s^*=c_d .
```
For prime $d$ the components are equal, giving $L_d=\frac32(\pi^2/4)^{2/3}(d-1)^{4/3}/d$. The constant for $d=4$ agrees with the [second term for the maximal count](three-term-asymptotic-for-the-log-maximum.md). For the two composite moduli, one can iterate by dividing the right side above by $d\sum y_s$ and taking a square root, summing only over $d\nmid rs$. In logarithmic coordinates this is a contraction with factor $1/2$ in the maximum norm.

## 2. Reduction to an equality constraint on a fixed lattice

Given positive integers $p,M$, let $G_d(p,M)$ count multisets $(a_i)$ of positive integer numerators satisfying
```math
\sum_i a_i=p,\qquad \sum_{i \lt j}\lfloor a_i a_j/d\rfloor=M.
```
When $d=4$, require $p$ to be even and at least one numerator to be odd to avoid double counting integral solutions. Write
```math
W=p(p-d)-2dM .
```

**Lattice theorem.** For fixed $1\le d\le7$, whenever $W\to\infty$ and $W\le2p$,
```math
\log G_d(p,M)=f_d(W)+O_d(\log W). \tag{4}
```
In particular, every admissible integer target with sufficiently large $W$ is attained exactly. We do not require $p/\sqrt d$ to be the global minimum sum.

**How does this imply (1) and (2)?** Write $H_d(dn+j)=d\binom n2+nj$ with $0\le j<d$. If $g(M)=p/\sqrt d$ then $M>H_d(p-1)$, hence $W<2p$. By the [uniform formula for the minimum sum](../01-minimum-sum/minimum-sum-formula.md) and the [classification of all optimizers on a plateau](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md), when $M\ge381$ and the minimum sum is nonintegral with zero offset, $F(g(M))=H_d(p)+K_0$ with $0\le K_0\le2$. Thus $W=2d\ell-2dK_0-j(d-j)$ and $N(M)=G_d(p,M)$, except that for $d=2$ there may be [two additional solutions](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md). These bounded corrections do not affect (1).

For $g(M)=k$ the same classification gives $N(M)=G_1(k,M)+G_4(2k,M)$, with $W$ equal to $2\ell$ and $8\ell-4k$ on the two branches. The vector of $(k-1)$ ones satisfies $\Phi(x)=\binom{k-1}2$, so $\ell\le k-2$ and both branches satisfy $W\le2p$. We also prove below that when $W$ is bounded above, $G_d$ stays bounded and vanishes if $W$ is too small. Taking logarithms on the two branches and applying the $\log2$ bound from Section 1 gives (2).

## 3. Proof of the lattice theorem

We expand the pairwise residues, bound the contribution of large numerators to $W$ from below by a sum of squares, and use a generating function to bound the count from above. For the lower bound, a generating function first supplies many vectors whose objective slightly exceeds $M$. We then insert small numerators and merge some entries to obtain $\Phi(x)$ exactly equal to $M$. Provided the number of preimages of each final solution grows at most polynomially, the logarithmic loss stays within $O_d(\log W)$.

### 1. Expansion by numerator residue

If a multiset has numerator sum $p$ and its vector has objective $\Phi$, then
```math
W_{\mathrm{act}}=p(p-d)-2d\Phi
=\sum_i a_i(a_i-d)+2\sum_{i \lt j}(a_i a_j\bmod d). \tag{5}
```
For the large numerators $a_i>d$ alone, record the multiplicities $m=(m_r)$ of the nonzero residues. We have
```math
W_{\mathrm{act}}\ge\sum_{a_i>d}(a_i-d)^2+P(m)-O_d(1). \tag{6}
```
Indeed, the cross terms for the large numerators give $P(m)-\sum H_{rr}m_r$, and the extra $d\sum_{a_i>d}(a_i-d)$ from shifting covers the diagonal correction. For $1\le a<d$, if $d\nmid a^2$, then $n$ occurrences contribute at least $n(n-1)-a(d-a)n$. The only exception is $d=4,a=2$. Here at least two numerators are odd. The cross terms of each 2 with these two entries contribute at least 8, more than enough to offset its own negative term $-4$. No cross term is used twice.

This also shows that for $\Phi(x)=M$ the multiplicities of the small numerators and the vector $m$ admit only $(2+W_+)^{O_d(1)}$ choices. The sum determines the multiplicity of $d$ uniquely. Thus a bound on $W$ bounds the count. We henceforth take $W$ sufficiently large.

### 2. Generating function and upper bound

Take
```math
t=(A/(2W))^{1/9},\qquad
\lambda=1+\gamma t,\qquad \gamma=-\frac{4P_*}{3A},
\qquad \sigma=\lambda t^6,\qquad v_r=t^2\theta_r,\quad\theta_0=0.
```
For uniformly bounded nonnegative $\theta_r$ we have
```math
\begin{aligned}
\log Z
&=\log\prod_{a\ge1}(1-e^{-\sigma a^2-v_{a\bmod d}})^{-1}\\[0pt]
&=\frac{A}{\sqrt\lambda}t^{-3}
-\frac{\pi}{d\sqrt\lambda}\sum_r\sqrt{\theta_r}\,t^{-2}
+\frac{J}{d\sqrt\lambda}\sum_r\theta_r\,t^{-1}
+O_d(\log(1/t)). \tag{7}
\end{aligned}
```
The same holds if the product is restricted to $a>2d$. Integral comparison by residue class gives $I(v_r)/(d\sqrt\sigma)+O_d(\log(1/t))$ for each class. The logarithmic singularity at $v=0$ controls the error in the first cell. Here
```math
I(v)=\int_0^\infty-\log(1-e^{-x^2-v})\,dx
=A-\pi\sqrt v+Jv+O(v^2).
```
Termwise integration gives $I(0)=A$. Put $h(z)=1/z-1/(e^z-1)$, so $`-I'(v)=\pi/(2\sqrt v)-\int h(x^2+v)\,dx`$. Since $h'$ is bounded near zero and is $O(z^{-2})$ at infinity, the latter integral is $J+O(v)$.

Fix $m$ and write $y=t^4m$. Subtract $d$ from each large numerator as in (6). Counting by the generating function bounds the logarithm of the number of such solutions by
```math
\begin{aligned}
&A(\lambda/2+\lambda^{-1/2})t^{-3}\\[0pt]
&\quad-\left[\lambda P(y)+\frac{\pi}{d\sqrt\lambda}\sum\sqrt{\theta_r}
-\theta\cdot y\right]t^{-2}
+\frac{J}{d\sqrt\lambda}\sum\theta_r\,t^{-1}+O_d(\log(1/t)). \tag{8}
\end{aligned}
```
Here we used $W=A/(2t^9)$. For $\lambda=1$, choosing $\theta_r=c_d/y_r^2$ makes the expression in brackets the objective in (3).

To keep the marking parameters bounded, cap $\theta_r$ at a sufficiently large constant $B$, using $B$ directly when $y_r=0$. If the cap applies, this coordinate contributes at least $(2/\sqrt\lambda-1)\sqrt{c_d B}>L_d+1$ and all other contributions are nonnegative. Otherwise bounded sublevel sets allow us to work in a fixed small neighborhood of the minimizer, with a fixed positive gap outside. In this neighborhood the objective at $\lambda=1$ exceeds the minimum by at least a constant times $`\|y-y^*\|^2`$, since in logarithmic coordinates the reciprocal terms have positive definite Hessian. The remaining variation with $y$ is at most $`O_d(t^{-1}\|y-y^*\|)`$, so completing the square increases the bound by at most $O_d(1)$. Thus we may evaluate (8) directly at $`y^*,\theta^*`$. For $d=1$ we omit this optimization.

Using $`\theta^*\cdot y^*=2P_*`$ and $`\frac{\pi}{d}\sum\sqrt{\theta_r^*}=4P_*`$, we expand (8) to obtain
```math
\frac{3A}{2}t^{-3}-3P_*t^{-2}
+\left(\frac{3A}{8}\gamma^2+P_*\gamma+\frac Jd\sum\theta_r^*\right)t^{-1}
+O_d(\log(1/t)).
```
Our choice of $\gamma$ minimizes the expression in parentheses, giving $D_d$. This proves the upper bound in (4).

### 3. Confining the sum of squares to a short interval

Use only $a>2d$. Take independent multiplicities $n_a$, put $r=a\bmod d$ and choose $`\theta=\theta^*`$, with distribution
```math
\Pr(n_a=j)=(1-e^{-\sigma a^2-v_r})e^{-j(\sigma a^2+v_r)},\qquad j\ge0.
```
Write $Q=\sum a^2 n_a$ and again let $m$ denote the multiplicities of nonzero residues. Retain the multiplicity vector whenever both conditions below hold, with $B_0$ a large fixed constant.
```math
\begin{aligned}
m&=t^{-4}y^*+O_d(t^{-3}),\\[0pt]
W-P(m)-3B_0 t^{-6}\ \le\ &Q\ \le W-P(m)-B_0 t^{-6}. \tag{9}
\end{aligned}
```
We show that the retention probability is at least a constant times $t^{3/2}$. The width $t^{-6}$ keeps the error in $\sigma Q$ of constant order.

The geometric distribution and integral comparison give
```math
\begin{aligned}
\mathbb E Q
&=\frac{1}{2d\sigma^{3/2}}\sum_{r=0}^{d-1} I(v_r)+O_d(\sigma^{-1})
=W-P_*t^{-8}+O_d(t^{-7}),\\[0pt]
\mathbb E m_r
&=\frac{\pi}{2d\sqrt{\sigma v_r}}+O_d(\sigma^{-1/2}+v_r^{-1})
=y_r^* t^{-4}+O_d(t^{-3})\quad (r\ne0),\\[0pt]
\operatorname{Var}(Q)&=O_d(t^{-15}),\qquad
\operatorname{Var}(m_r)=O_d(t^{-6}).
\end{aligned}
```
The first line uses $`\int_0^\infty x^2/(e^{x^2+v}-1)\,dx=I(v)/2`$. The integrand is bounded and unimodal, so the integral comparison error is uniform. Substituting $\gamma$ gives coefficient $`-3A\gamma/4-2P_*=-P_*`$ for the $t^{-8}$ term. The last two bounds use $\sum a^4e^{\sigma a^2}/(e^{\sigma a^2}-1)^2$ and $\sum(\sigma a^2+v_r)^{-2}$ respectively.

Set aside all multiples of $d$ in $t^{-3}\le a\le2t^{-3}$. Denote their contribution to $Q$ by $Q_0$ and the rest by $Q'$. These multiples do not affect $m$. Choose the other multiplicities first. By Chebyshev's inequality, with probability at least $1/2$ they satisfy the first line of (9) and $Q'-\mathbb E Q'=O_d(t^{-15/2})$. Then $`P(m)=P_*t^{-8}+O_d(t^{-7})`$. Thus the center of the interval that $Q_0$ must hit lies within $O_d(t^{-15/2})$ of its mean.

**Short-interval lemma.** Among the $n\asymp_d t^{-3}$ terms set aside, $a^2\asymp t^{-6}$ and the geometric ratios lie in a fixed compact subinterval of $(0,1)$. Hence $Q_0$ has standard deviation $\nu\asymp_d t^{-6}\sqrt n\asymp_d t^{-15/2}$. Put $Z_0=(Q_0-\mathbb E Q_0)/\nu$. For centers in any fixed bounded interval and a sufficiently large constant $b$, uniformly,
```math
\Pr(|Z_0-z|\le b/\sqrt n)\gg n^{-1/2}.
```

To prove this, write $\varphi_n$ for the characteristic function of $Z_0$. Each standardized summand has third absolute central moment $O(n^{-3/2})$. Thus for fixed $u$, expanding and multiplying the factors gives $\varphi_n(u)\to e^{-u^2/2}$. Also, for $\lvert u\rvert\le c_0\sqrt n$ we have $|\varphi_n(u)|\le e^{-c_1u^2}$, where $c_0,c_1>0$. Indeed, the modulus of the characteristic function of a geometric law with ratio $q$ at frequency $w=ua^2/\nu$ is
```math
\left(1+\frac{2q(1-\cos w)}{(1-q)^2}\right)^{-1/2},
```
and here $|w|\le1$ and $|w|\asymp |u|/\sqrt n$.

Take $h(x)=(1-x^2)(\sin(Bx)/(Bx))^4\le\mathbf1_{|x|\le1}$. The sum of four independent uniforms on $[-B,B]$ has a compactly supported twice continuously differentiable density $f$. Integration by parts gives
$`h(x)=\int e^{iux}H(u)\,du`$, where $H=f+f''$ is supported on $[-4B,4B]$. By scaling, a sufficiently large fixed $B$ gives $H(0)>0$. Put $\delta=b/\sqrt n$ and take $4B/b<c_0$. Then
```math
\delta^{-1}\mathbb E h((Z_0-z)/\delta)
=\int H(\delta u)e^{-iuz}\varphi_n(u)\,du
\longrightarrow H(0)\sqrt{2\pi}\,e^{-z^2/2}.
```
The Gaussian bound above gives convergence in $L^1$ after removal of the phase, hence uniformity for bounded $z$. This proves the lemma. For sufficiently large $B_0$, the interval in (9) accommodates the width required by the lemma, proving the lower bound for the retention probability.

### 4. Adjusting the sum of floored products to the exact target

The negative log probability of each retained vector is
```math
\log Z_{a>2d}+\sigma Q+v\cdot m .
```
By (9), writing $`y=t^4m=y^*+O_d(t)`$ gives the main expression of (8) with error $`O_d(\log(1/t))`$. The marking parameters are fixed at $`\theta^*`$. The gradient of the bracket with respect to $y$ at $`y^*`$ equals $`(\lambda-1)\theta^*=O_d(t)`$. Replacing $y$ by $`y^*`$ therefore changes the result by only $O_d(1)$. Hence there are at least $\exp(f_d(W)-O_d(\log W))$ retained vectors.

We now adjust each retained vector to have numerator sum exactly $p$ and objective exactly $M$. The original numerator sum is at most $Q/(2d+1)\le2p/(2d+1)$. Add between $d-1$ and $2d-2$ ones so that the sum modulo $d$ equals $p\bmod d$, and fill the rest with copies of $d$. We can add at least a constant times $p$ such copies. By (5) and (9),
```math
W_{\mathrm{act}}\le Q+P(m)+O_d(1+\sum m_r) \lt W .
```
Indeed, the added copies of $d$ contribute nothing to (5). Since the original numerators all exceed $2d$, we also have $W_{\mathrm{act}}\ge-O_d(1)$. Thus the current objective exceeds $M$ by a nonnegative integer $R=(W-W_{\mathrm{act}})/(2d)$ with $R=O_d(W)$.

1. Take $R\bmod d$ pairs of numerators $1,d$ and merge each pair into $d+1$. Each step reduces $\Phi$ by 1.
2. We must still reduce $\Phi$ by $dB$. Take the largest $j$ with $\binom j2\le B$ and combine $j$ copies of $d$ into $jd$. Then merge $B-\binom j2<j$ pairs of $d$ into $2d$ each. Skip this step if $B=0$.

Each merger preserves the total contribution of pairings with all other entries, since at most one numerator involved is not a multiple of $d$. Only $O_d(\sqrt W+1)$ copies of $d$ are needed, fewer than we added. For $d=4$ we started with many odd numerators, so the vector remains in the required branch. Among numerators exceeding $2d$, only one new term $jd$ can appear. Given $j$ we can recover the original vector. Each final solution therefore has at most $O_d(\sqrt W+1)$ preimages. This proves the lower bound in (4).

## 4. When do the two counts change order?

**Onset.** When $d=4$, if there are $h\ge2$ odd numerators, their individual and mutual contributions to (5) total at least $-3h+h(h-1)\ge-4$. All remaining numerators together with their cross terms contribute a nonnegative amount, so $8\ell-4k\ge-4$, or $\ell\ge\lfloor k/2\rfloor$.

Conversely, put $R=\ell-\lfloor k/2\rfloor\ge0$. For even $k$ start with four ones. For odd $k$ start with two ones, except when $k$ is odd and $R\bmod4=3$, in which case use two threes. Fill the sum to $2k$ with fours. This gives exactly $\ell=\lfloor k/2\rfloor$. Merge $R\bmod4$ ones each with a 4. If we started with two threes, merge just one pair $3,4$. Adjust the remaining difference in $\Phi$ using triangular numbers as in Section 3, step 4. On the plateau $\ell\le k-2$, so for sufficiently large $k$ there are enough fours to meet the requirement of $O(\sqrt k)$.

**Crossover of the counts.** Write
```math
B=L_4(2/A)^{2/9},\qquad E=D_4(2/A)^{1/9},\qquad r=4/3,
```
```math
\tau=\frac{B r^{8/9}}{2C}\approx0.534686,\qquad
\xi=\frac{46\tau^2}{9r}-\frac{E r^{7/9}}{2C}\approx0.674910 .
```
Among targets with $g(M)=k$ the two branches can change order only in the range
```math
\boxed{\displaystyle
\ell=\frac{2k}{3}+\tau k^{8/9}+\xi k^{7/9}+O(k^{2/3}\log k).}
```
More precisely, take the interval with this center and half-width a sufficiently large constant times $k^{2/3}\log k$. Outside it, integral solutions predominate on the side of smaller $\ell$, and half-integral solutions with a nonintegral entry on the other side. Some plateaus do not reach the crossover. The [successive ratios](adjacent-ratios-and-records.md) further show that for a sufficiently large integral minimum sum $k$ the order changes at most once. The [frequency of near ties](../../04-computations/proportions-on-integer-plateaus.md) refines the location error to $O(k^{4/9})$ and gives the curve of proportions near this point.

Put $x=\ell-2k/3$. The two arguments are $rk+2x,rk+8x$ respectively. For $x=O(k^{8/9})$, Taylor expansion of the second branch minus the first gives
```math
2C(rk)^{-2/3}x-B(rk)^{2/9}
-\frac{20C}{3}(rk)^{-5/3}x^2-\frac{16B}{9}(rk)^{-7/9}x
+E(rk)^{1/9}+O(\log k).
```
Canceling the two terms $k^{2/9}, k^{1/9}$ successively yields the stated formula. For $x=o(k)$ the derivative of the difference of the main expressions is $(2C+o(1))(rk)^{-2/3}$, so the logarithmic error induces only $O(k^{2/3}\log k)$ error in location. If $|x|$ reaches a fixed positive fraction of $k$, compare leading terms directly.

Infinitely many plateaus with integral minimum sum do contain this range. For example, require the fractional parts of $k\sqrt j$ for $j=2,3,5,6,7$ all to exceed $0.9$. Such $k$ have positive density. Indeed, 1 and these five square roots are linearly independent over the rationals. Every nonzero integral frequency thus gives a bounded geometric sum, so the equidistribution criterion applies. Write $F(k^-)$ for the maximum, under $T(x)<k$, of $\Phi(x)$. The [error bound of 3 for baseline vectors](../01-minimum-sum/minimum-sum-formula.md) gives $2F(k^-)\le k^2-2.6k+O(1)$, since the linear loss coefficient is 3 for the integral baseline and at least $\sqrt j+1.8/\sqrt j>2.6$ for each of the other five. Hence for sufficiently large $k$ this plateau contains every nonnegative integer index $\ell\le3k/4$.


[Exact recurrence](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) · [Typical values at a random target](../../04-computations/limiting-distribution-of-counts.md)
