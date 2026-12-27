# How large is the largest coordinate of a random exact optimizer?

Fix a target $M$ and consider all exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Up to permutation and insertion or deletion of zeros there are $N(M)$ solutions. Sample one uniformly and let $R$ be its largest coordinate, with $R_{\max}$ the maximum of this statistic over all solutions. Both are undefined when $N(M)=0$. Write $F(t)$ for the maximum, subject to $T(x)\le t$, of $\Phi(x)$, and $\ell=F(g(M))-M$ for the distance from $M$ to the right endpoint of its plateau. All logarithms are natural.

**The largest coordinate has three different scales on the same set of solutions.** As $\ell\to\infty$ its [minimum is uniformly bounded by a constant](../04-structure/smallest-possible-largest-coordinate.md). In a random solution it typically has order $\ell^{1/3}\sqrt{\log\ell}$. Over all solutions it can reach $\sqrt{2\ell}+O(1)$. Along record-setting targets the proportion of half-integral solutions with a nonintegral entry tends to 1, yet for sufficiently large targets in this sequence only integral solutions attain $R_{\max}$.

## Four targets on one plateau

Take $k=1{,}000{,}000$, so $F(k)=499{,}999{,}500{,}000$. The [minimum sum program](../../lab/math_ai/theory/prices.py) verifies $g(M)=k$ for each of the four targets in the table. We use the first value where the cumulative proportion reaches one half as the median.

| Distance $\ell$ from right endpoint | Smallest possible largest coordinate | Median largest coordinate of a random solution | Median estimated by (1) | $R_{\max}$ over all solutions |
|---:|---:|---:|---:|---:|
| 100 | 2 | 7 | 5.90 | 14 |
| 1,000 | 2 | 17 | 15.66 | 45 |
| 10,000 | 2 | 41 | 39.51 | 141 |
| 50,000 | 2 | 76 | 73.92 | 316 |

In the last row, for example, $M=499{,}999{,}450{,}000$. A vector of 50,000 twos and 900,000 ones has largest coordinate only 2. In a uniform sample the largest coordinate is at least 76 with probability at least one half. To maximize it, merge 316 ones into a single 316, reducing $\Phi$ by $\binom{316}2=49{,}770$. Then form 230 twos and leave the remaining ones unchanged. Merging 317 ones instead would already reduce $\Phi$ by 50,086, exceeding $\ell$.

**Recomputation.** Here $2\ell<k-1$, so all solutions are integral and the entries remaining after deletion of the ones sum to at most $2\ell$. Initialize an array with $P[0]=1$ and all other entries zero. For $a=2,3,\ldots$ in order, set $h=\binom a2$ and update $P[s]\gets P[s]+P[s-h]$ in increasing order of $s=h,\ldots,50000$. After each round $P[\ell]$ counts precisely the solutions whose largest coordinate is at most $a$. Save the four counts after each round and compare with the final counts. For each target the last $a$ that increases the count is $R_{\max}$.

## Results for different sampling schemes

| Question | Result |
|---|---|
| Sample one solution at a fixed target | Sections 1 and 2 derive the distribution on one lattice. Section 3 combines the classes according to their counts. For integral $g(M)$ there can be two typical values. |
| Consider all solutions at a fixed target | Section 4 gives the maximum and the probability of a large entry. Section 7 determines the typical excess over a threshold. |
| Sample only at record targets | Section 5 gives the typical value and maximum. The end of Section 7 determines how high a threshold makes almost all qualifying solutions integral. |
| Sample a target and then one of its solutions | Section 6 gives the joint limit of the two draws. For pooled solutions see [the two sampling schemes](sampling-targets-or-optimizers.md). |
| Estimate the mean and standard deviation | Section 8 explains why rare large entries do not alter the first two moment estimates. |

## 1. Limiting distribution of the largest coordinate on a fixed lattice

Write each positive entry as $a/\sqrt d$ with $a$ a positive integer. The numerators sum to $p$ and satisfy $\Phi(x)=\sum_{i<j}\lfloor a_i a_j/d\rfloor=M$. Take $1\le d\le7$. For $d=4$ require $p$ even and at least one numerator odd. Put
```math
W=p(p-d)-2dM,\qquad
A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad
B=(2W/A)^{1/3},\qquad
L=\log B-\tfrac12\log\log B-\log 2 .
```

**Theorem.** Sample uniformly among all solutions on this lattice. Whenever $W\to\infty$ and $W\le2p$,
```math
\boxed{\displaystyle
\Pr\left(\frac{dR^2}{B^2}-L\le x\right)\longrightarrow
\exp(-e^{-x}) .} \tag{1}
```
This is the standard Gumbel distribution. On the left $dR^2$ is the square of the largest numerator. For the median set the right side equal to $1/2$, giving $x=-\log\log2$. More generally, for fixed $0<q<1$ the quantile of order $q$ is
```math
\frac{B}{\sqrt d}\sqrt{L-\log(-\log q)+o(1)} .
```
In particular, $R/(B\sqrt{\log B}/\sqrt d)$ tends to 1 in probability. Both the $\tfrac12\log\log B$ and $\log2$ terms in the centering constant $L$ are essential to the limit in (1).

More generally, map each positive entry to a point $a^2/B^2-L$ marked by its numerator residue modulo $d$. Choose finitely many disjoint interval–residue pairs, with finite lower endpoints and upper endpoints possibly $+\infty$. Their point counts converge jointly to independent Poisson variables. For each residue the limiting mean on $(x,y]$ is
```math
\frac{e^{-x}-e^{-y}}{d}.
```
Thus we can study several of the largest entries jointly. For example, after the same squaring and centering, the limiting distribution function of the entry of rank $j$ in decreasing order at $x$ is $e^{-e^{-x}}\sum_{i=0}^{j-1}e^{-ix}/i!$. With probability tending to 1 the largest coordinate occurs only once, and its numerator residue is asymptotically uniform.

## 2. Proof that large entries retain the Poisson limit under $\Phi=M$

### Removing the numerator used to complete the sum

After removing all copies of $d$, we require only that the remaining sum be congruent modulo $d$ to $p$ and that
```math
\sum_i a_i(a_i-d)+2\sum_{i \lt j}(a_i a_j\bmod d)=W .
```
If the remaining numerator sum is at most $p$, the completion is unique. By [Section 4 of the counting theorem with explicit constant](../proofs/04-asymptotics-and-sampling/relative-error-bounds.md) the proportion of multisets with sum exceeding $p$ is $o(1)$. The restored numerators $d$ do not enter any fixed upper interval above. Thus we first prove the result for multisets without $d$ and with the sum restriction relaxed.

Write $a=r+dq$ with $0\le r<d$. For $r=0$ take $q\ge2$, and for all other residues $q\ge0$. Denote multiplicities by $n_a$ and put
```math
e_a=d\binom q2+rq,\quad
S=\sum_a e_a n_a,\qquad U_r=\sum_{a\equiv r\bmod d}n_a\quad(1\le r \lt d).
```
Stratify by the nonzero residue multiplicities $U=m$. By (2) in [Section 1 of the successive ratio proof](../03-growth-and-records/adjacent-ratios-and-records.md), for fixed admissible $m$ the condition $\Phi=M$ is equivalent to $S=E(m)$. Write $Z=(S,U)$ and $z_0=(E(m),m)$.

Put $t=B^{-1/3}$. We use (4)–(9) of that proof and the subsequent inversion lower bound directly. Apart from a proportion $O_d(e^{-c/t})$ of the multisets, on each stratum we can take independent $n_a$ with geometric distributions starting at zero and ratios
```math
\alpha_a=\exp(-2d\lambda t^6 e_a-t^2\theta_r),\qquad
\lambda=1+O_d(t),\quad\theta_0=0,\quad \theta_r\asymp_d1\quad(r>0)
```
chosen so that $\mathbb E Z=z_0$. Conditional on $Z=z_0$ all solutions have equal probability, giving exactly the desired uniform sampling on that stratum. Write $D_t=t^{15/2+3(d-1)}$. We have
```math
\Pr(Z=z_0)\gg_d D_t. \tag{2}
```
The estimates below are uniform over retained strata. When $d=1$ there is no $U$.

### Separating the region of large entries

For fixed real $x$ let $`\mathcal T=\{a:a^2/B^2>L+x\}`$. The probability that numerator $a$ occurs at least once is $\alpha_a$. Since $2de_a=a^2-da+r(d-r)$, for $a\le2B\sqrt{\log B}$ we have
```math
\alpha_a=e^{-a^2/B^2}(1+o(1)).
```
The sum above this range is $o(1)$, as follows for example from the bound $e^{-a^2/(2B^2)}$. Set $v=\sqrt{L+x}$ and apply integral comparison to the decreasing function on each residue class to obtain
```math
\sum_{\substack{a\in\mathcal T\\a\equiv r\bmod d}}\alpha_a
=\frac Bd\int_v^\infty e^{-u^2}\,du+o(1)
=\frac{B e^{-v^2}}{2dv}(1+o(1))\ \longrightarrow\ \frac{e^{-x}}d . \tag{3}
```
The first step has lattice error $O(e^{-v^2})$ and the second uses integration by parts. Also $\max_{\mathcal T}\alpha_a=o(1)$, so the sum of the probabilities of two or more occurrences is at most $\sum_{\mathcal T}\alpha_a^2=o(1)$. In the independent model the indicators of occurrence are independent Bernoulli variables. Multiplying their probability generating functions and passing to the limit yields the stated Poisson laws.

### Restoring $\Phi=M$ and the multiplicity constraints

Write $Z=Z_0+Z_1$, with $Z_1$ restricted to $\mathcal T$ and $Z_0$ taking the rest. Crucially the two Fourier estimates cited above used only factors with $q$ in $[J,2J]$ and $[t^{-2},2t^{-2}]$, where $J=\lfloor t^{-3}\rfloor$. These numerators are all $O_d(B)$ and hence remain in $Z_0$.

Let $\varphi_0(s,z)$ be the characteristic function of $Z_0$. By (8) and (9) cited above, on $[-\pi,\pi]^d$
```math
\int |\varphi_0|\ll_d D_t,\qquad
\int (|s|t^{-15/2}+\|z\|t^{-3})|\varphi_0|\ll_d D_t .
```
Thus $h(v)=\Pr(Z_0=v)$ satisfies $h(v)\ll_d D_t$, and for an integer shift $w=(w_S,w_U)$,
```math
|h(v+w)-h(v)|\ll_d D_t(t^{15/2}|w_S|+t^3\|w_U\|).
```
This uses $|e^{iu}-1|\le |u|$ in Fourier inversion. The integral comparison from (3) gives $\mathbb E S_1=O_d(B^2\log B)$ and $`\mathbb E\|U_1\|=O_d(1)`$, where subscript 1 denotes the large entries alone. Let $Z_1'$ be an independent copy. Then
```math
\begin{aligned}
\mathbb E|h(z_0-Z_1)-\Pr(Z=z_0)|
&\le \mathbb E|h(z_0-Z_1)-h(z_0-Z_1')|\\[0pt]
&\ll_d D_t(t^{3/2}\log B+t^3)=o(D_t).
\end{aligned}
```
For the joint multiplicities of all large entries, conditioning on $\Phi=M$ and the multiplicity constraints gives density ratio $h(z_0-Z_1)/\Pr(Z=z_0)$ relative to the original law. By (2) its mean absolute deviation from 1 tends to zero. Thus the conclusions of the independent model for large entries hold under uniform sampling on each stratum as well. Weighting the strata by their counts and restoring the numerator sum restriction proves the Poisson limit. The event of no point above $x$ gives (1).

## 3. From one lattice to all exact optimizers

Consider a sequence of targets with $N(M)>0$ and $\ell\to\infty$. The [reduction to branches](../03-growth-and-records/pointwise-bounds.md) establishes $W\le2p$ on every branch.

**Nonintegral minimum sum with zero offset.** For $g(M)=p/\sqrt d$ with $d=2,3,5,6,7$ apply (1) directly. One may replace $W$ there by $2d\ell$. They differ by only $O_d(1)$, changing the centering by $o(1)$. When $d=2$ there are occasionally [two additional solutions outside the lattice](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md). Their largest coordinates are bounded and their share decays exponentially.

**Integral $g(M)$.** When $g(M)=k$, first select a branch from the table in proportion to its count and then use (1). For [target 8,934](../../reader.html#score/8934), for instance, the selection probabilities are $13{,}782/40{,}265$ and $26{,}483/40{,}265$ respectively. Equation (1) describes the limit as $\ell$ grows.

| Solution type | $d$ | $p$ | $W$ |
|---|---:|---:|---:|
| Integral | 1 | $k$ | $W_1=2\ell$ |
| Half-integral with a nonintegral entry | 4 | $2k$ | $W_4=8\ell-4k$ |

For branches with $W_i\to\infty$ write $B_i=(2W_i/A)^{1/3}$ and $L_i=\log B_i-\frac12\log\log B_i-\log2$. Here $L_i$ serves only to center the largest coordinate. Replacing the actual counts by their [asymptotic equivalents](../proofs/04-asymptotics-and-sampling/relative-error-bounds.md) $\mathcal B_i$, with $\mathcal B_i(w)=0$ for $w\le0$, gives the integral branch weight
```math
w=\frac{\mathcal B_1(W_1)}{\mathcal B_1(W_1)+\mathcal B_4(W_4)}+o(1).
```
If $W_4$ is bounded above, the second count stays bounded and can be ignored in the limit. Otherwise, along subsequences with $W_4\to\infty$ put $G(x)=\exp(-e^{-x})$. Uniformly for all $z\ge0$,
```math
\Pr(R\le z)=wG(z^2/B_1^2-L_1)+(1-w)G(4z^2/B_4^2-L_4)+o(1).
\tag{4}
```
Uniformity follows from continuity of the limiting distribution function.

**Two typical largest coordinates can coexist at one target.** If $w\to w_0\in(0,1)$, the leading terms of the log counts force $W_4/W_1\to1$, equivalently $\ell/k\to2/3$. Thus $R/(B_1\sqrt{\log B_1})$ converges in distribution to a law taking 1 with probability $w_0$ and $1/2$ with probability $1-w_0$. Every $w_0$ can occur as a limiting weight. By the [proof of the crossover interval](../proofs/04-asymptotics-and-sampling/log-concavity-and-local-convexity.md), infinitely many integers $k$ have a plateau $g(M)=k$ on which the range of $\ell$ covers $[3k/5,3k/4]$. Across this interval the ratio of the second count to the first goes from tending to zero to tending to infinity, while the quotient of successive ratios tends uniformly to 1. Take the first crossing of $(1-w_0)/w_0$.

## 4. How large can a coordinate be among all exact optimizers?

First find the largest attainable numerator $`a_*`$ on a single lattice, then compare the lattices. The result is
```math
a_*=\sqrt W+O_d(1),\qquad
\boxed{\displaystyle R_{\max}=\sqrt{2\ell}+O(1)\quad\text{over all exact optimizers}.} \tag{5}
```

**Upper bound.** For each numerator $b$ below $d$ occurring $n$ times, its individual terms and equal-value pairings contribute $nb(b-d)+n(n-1)(b^2\bmod d)$, bounded below by a constant. The only exception is $d=4,b=2$, where pairing each 2 with an odd numerator offsets its negative term. All other cross terms are nonnegative, so
```math
\sum_{a_i>d}a_i(a_i-d)\le W+C_d . \tag{6}
```
This gives $`a_*\le\sqrt W+O_d(1)`$.

**Lower bound.** First choose a multiple $a$ of $d$ in $[\sqrt W-2d,\sqrt W-d]$ as a numerator. Its product with every other numerator has zero residue. The remaining parameters are
```math
p'=p-a,\qquad M'=M-a(p-a)/d,\qquad W'=W-a(a-d).
```
We have $W'\asymp_d\sqrt W\to\infty$ and $W'\le2p'$. For $d=4$, $p'$ remains even. By the [lattice counting theorem](../03-growth-and-records/pointwise-bounds.md) the remaining problem has a solution, still with an odd numerator on the $d=4$ branch. Restoring $a$ proves the lower bound.

For nonintegral minimum sums with zero offset, substitute $W=2d\ell+O_d(1)$ to get (5). For integral $g(M)=k$ the half-integral branch has upper bound $\sqrt{(2\ell-k)_+}+O(1)$, while $\ell\le k-2$. For sufficiently large $\ell$ the integral branch must attain the maximum, with exact formula
```math
\boxed{\displaystyle R_{\max}=\left\lfloor\frac{1+\sqrt{1+8\ell}}2\right\rfloor
\quad(g(M)=k,\ \ell\ \text{sufficiently large}).} \tag{7}
```
Write $a$ for the right side, the largest integer satisfying $\binom a2\le\ell$. The remaining deficit is $h=\ell-\binom a2<a$. Take a single $a$ and $h$ twos and complete with ones, since eventually $a+2h<3a\le k$.

### How rare are entries near the upper bound?

On one lattice, for each fixed $0<u<1$,
```math
\boxed{\displaystyle
\log\Pr\left(R\ge u\sqrt{W/d}\right)
=C W^{1/3}\left((1-u^2)^{1/3}-1+o(1)\right),
\qquad C=3(A/2)^{2/3}.} \tag{8}
```
First estimate the number of qualifying solutions. Remove the largest numerator. By (6), subtracting $d$ from every remaining numerator greater than $d$ leaves a sum of squares at most $(1-u^2)W+O_d(\sqrt W)$. The multiplicities of numerators below $d$ admit at most polynomially many combinations, as shown [after (2) of the successive ratio proof](../03-growth-and-records/adjacent-ratios-and-records.md). There are also only $O_d(\sqrt W)$ choices for the largest numerator. Finally $p$ determines the multiplicity of $d$ uniquely. The number of unordered sequences of positive integers with sum of squares at most $H$ is at most $\exp(CH^{1/3})$, by minimizing $\exp(sH)\prod_{n\ge1}(1-e^{-sn^2})^{-1}\le\exp(sH+A/\sqrt s)$.

Conversely, choose the smallest multiple $a$ of $d$ at least $u\sqrt W$ and insert one copy of $a$ as in the lower bound above. The remaining parameter satisfies $W'=(1-u^2)W+O_d(\sqrt W)$ and still $W'\le2p'$. Distinct solutions of the remainder stay distinct after restoring the numerator, so the lattice counting theorem gives the same leading logarithmic term. Subtracting the logarithm of the total count gives (8).

## 5. Targets with record counts

Among $1\le M\le X$ choose a target $M_X$ maximizing $N(M)$. Write
```math
Y=\sqrt{2X},\quad c=\sqrt2-\tfrac12,\quad K=16-8\sqrt2,\qquad
B_*=(2K\sqrt X/A)^{1/3},\quad L_*=\log B_*-\tfrac12\log\log B_*-\log2 .
```
Then at $M_X$,
```math
\boxed{\displaystyle
\frac{4R^2}{B_*^2}-L_*\ \xrightarrow{\ \mathrm{d}\ }\ \mathrm{Gumbel},
\qquad
\frac{R}{X^{1/6}\sqrt{\log X}}\ \xrightarrow{\ \mathrm{p}\ }
\frac{(2K/A)^{1/3}}{2\sqrt6}=0.325327\ldots .} \tag{9}
```
On the other hand,
```math
\boxed{\displaystyle
R_{\max}(M_X)\sim\max_{\substack{M\le X\\N(M)>0}}R_{\max}(M)
\sim\sqrt{4-\sqrt2}\,X^{1/4}=1.608038\ldots\,X^{1/4}.} \tag{10}
```

By [Sections 1 and 2 of the record spacing theorem](../03-growth-and-records/frequency-of-records.md), for sufficiently large $X$ the target $M_X$ is unique, its minimum sum $g(M_X)$ is an integer $k=Y+O_\epsilon(Y^{1/2+\epsilon})$, and
```math
W_4=K\sqrt X+O_\epsilon(Y^{1/2+\epsilon}),\qquad
\ell=cY+O_\epsilon(Y^{1/2+\epsilon}).
```
Here we used $L_k=2\ell-k$ from that article. The share of integral solutions decays exponentially. Take $0<\epsilon<1/2$. When replacing $W_4$ by $K\sqrt X$, the relative error still tends to zero after multiplication by $\log X$, so (1) gives (9). Equation (7) gives the lower bound in (10). For any zero-offset case $T=g(M)=p/\sqrt d$ with $d\ne4$, [Section 1 of the maximum proof](../03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md) gives
```math
2\ell=(p(p-d)-2dM)/d+O(1)\le(\sqrt8-\sqrt d)T+O(1),\qquad T\le Y+O(1).
```
The largest coefficient occurs at $d=1$. For positive offsets all entries are bounded by the [table of equality cases at right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md). Equation (5) now gives the global upper bound.

## 6. Uniform sampling of a target followed by a uniform solution

Choose $M$ uniformly among the targets in $1,\ldots,X$ with $N(M)>0$ and then sample uniformly among its exact optimizers. Thus targets with many and few solutions have equal selection probabilities.

Following the [joint distribution of the minimum sum error](../../01-bounds/error-distribution.md) take $`S=\{1,2,3,5,6,7\}`$ and let $U_d$ be six independent uniforms on $[0,1]$. Write
```math
a_d=(\sqrt d-1)/2,\quad Y_d=a_d+U_d/\sqrt d,\quad
V=\min_{d\in S}Y_d,\quad D=\operatorname*{argmin}_{d\in S}Y_d .
```
Ties have probability zero. Further set
```math
J=\begin{cases}
4,& D=1,\ V>2/3,\\[0pt]
D,&\text{otherwise},
\end{cases}
\qquad a_4=1/2,\qquad C_0=\frac{(4\sqrt2/A)^{1/3}}{\sqrt6}.
```
The two scales then have joint limit
```math
\boxed{\displaystyle
\left(\frac{R}{M^{1/6}\sqrt{\log M}},
\ \frac{R_{\max}(M)}{M^{1/4}}\right)
\ \xrightarrow{\ \mathrm{d}\ }
\left(C_0 J^{-1/6}(V-a_J)^{1/3},
\ \sqrt{2\sqrt2(V-a_D)}\right).} \tag{11}
```
We omit $M=1$. The first coordinate uses the lattice of the sampled solution, the second always the lattice of its minimum sum $g(M)$.

Indeed, $V_M=g(M)-(1+\sqrt{1+8M})/2$ and the lattice index of the minimum sum converge jointly to $(V,D)$. Only $O(\sqrt X)$ targets have positive offset or $N(M)=0$. For an admissible lattice $j$,
```math
W_j=2j\,g(M)(V_M-a_j)-jV_M(V_M+1).
```
When $g(M)$ is integral and $V_M$ lies outside a fixed neighborhood of $2/3$, comparing $V_M$ with $4V_M-2$ determines the dominant branch by the leading terms of the log counts. Remove small neighborhoods of $V=a_D$ and $V=2/3$. Elsewhere $W_j$ on the dominant branch has order $\sqrt M$. Equations (1) and (5), with $\log B/\log M\to1/6$, give (11). The removed proportion tends to zero with the neighborhood widths. More precisely, standardizing as in (1) on the actual sampled lattice with its $W_j$ gives a limiting Gumbel variable independent of $(V,D)$. This follows since (1) holds along every sequence with $W_j\to\infty$.

### Which targets have the largest typical maximum coordinate?

Fix $0<q<1$ and let $Q_q(M)$ denote the quantile of $R$ of order $q$. Then
```math
\boxed{\displaystyle
\max_{\substack{M\le X\\N(M)>0}}Q_q(M)
\sim C_0(2/3)^{1/3}X^{1/6}\sqrt{\log X}
=0.480351\ldots\,X^{1/6}\sqrt{\log X}.} \tag{12}
```
This constant strictly exceeds the record constant in (9). On a plateau with integral $g(M)=k$, choosing $\ell=\lfloor2k/3\rfloor$ approaches this constant while the proportion of integral solutions still tends to 1.

For the upper bound, pass from any subsequence of targets to a further subsequence with fixed minimum sum type and convergent $V_M$. Section 5 gives $V_M\le c+o(1)$. On every branch $d\ge2$, after removing $C_0$ from the first coordinate the cube of the coefficient is at most $(c-a_d)/\sqrt d\le1/2$. This includes $d=4$. If the limit of $V_M$ exceeds $2/3$, the integral share tends to zero. Otherwise its cubed coefficient is at most $2/3$. This also controls the mixture at the crossover. If $W_j=o(\sqrt M)$ the coefficient vanishes, by (1) or, for bounded $W_j$, by (6). Thus no larger coefficient occurs.

For the lower bound use the minimum sum $k$ of the record target in Section 5. Its plateau extends to $\ell=cY+o(Y)$, so choose $\ell=\lfloor2k/3\rfloor$ instead. Then $W_4\le W_1$, and the [second term of the log count](../03-growth-and-records/pointwise-bounds.md) for the half-integral branch is strictly smaller than for the integral branch. The integral share therefore tends to 1. If the new target exceeds $X$, start with the record minimum sum at cutoff $X-2\sqrt{2X}$. An increase of at most $k-2$ within the plateau then stays in range. Now $M\sim X$ and (1) gives the desired lower bound.

## 7. Precise probabilities for rare large entries

We can strengthen (8) to a formula with vanishing relative error. Denote the [asymptotic equivalent with explicit constant in (1)](../proofs/04-asymptotics-and-sampling/relative-error-bounds.md) by $\mathcal B_d(w)$ and put $B(w)=(2w/A)^{1/3}$. Given a real threshold $z>0$, let
```math
b=\sqrt d\,z,\qquad w=W-b^2.
```
Whenever $b/\sqrt W$ stays in a fixed compact subinterval of $(0,1)$, the single-branch count satisfies
```math
\boxed{\displaystyle
\#\{R\ge z\}\sim \frac{B(w)^2}{2b}\,\mathcal B_d(w).} \tag{13}
```
Dividing by $\mathcal B_d(W)$ gives the probability. Among solutions satisfying $R\ge z$ the excess over the threshold satisfies
```math
\Pr\left(\left.\frac{2dz}{B(w)^2}(R-z)>x\ \right|\ R\ge z\right)
\longrightarrow e^{-x}\qquad(x\ge0).
```
This follows by taking the ratio of (13) at two thresholds. A shift of one lattice unit does not affect the limit.

**Proof.** Fix a numerator $a\ge b$ and write $r$ for its residue. Replace one copy of $a$ by $r$, deleting it if $r=0$. This preserves the pairwise residues, so
```math
p'=p-a+r,\qquad W'=W-a(a-d)+r(r-d)=W-2de_a.
```
Since $p'\equiv p\pmod d$ we have integral $M'=(p'(p'-d)-W')/(2d)$ and $W'\le2p'$. The odd-numerator condition for $d=4$ is unchanged. For $r>0$ the inverse operation requires at least one numerator $r$.

As $W'\to\infty$ the fraction missing $r$ is $o(1)$. In the model on each stratum from Section 2, the event $n_r=0$ has independent probability $1-\alpha_r=O_d(t^2)$, where $t=(A/(2W'))^{1/9}$. Removing this factor preserves both Fourier control intervals, so the local probability of any target is still $O_d(D_t)$. Dividing by the lower bound in (2) gives conditional probability $O_d(t^2)$ within the stratum. The discarded strata and the numerator sum truncation affect the result by only $o(1)$. Thus the number of solutions containing $a$ is $(1+o(1))\mathcal B_d(W')$.

Set $H=B(w)^2/(2b)\asymp W^{1/6}$. The explicit formula for the asymptotic equivalent gives
```math
(\log\mathcal B_d)'(s)=B(s)^{-2}(1+O_d(s^{-1/9})).
```
For $0\le a-b\le TH$ with $T$ a fixed cutoff,
```math
W'=w-2b(a-b)+O_{d,T}(\sqrt W),\qquad
\frac{\mathcal B_d(W')}{\mathcal B_d(w)}
=\exp\bigl(-(a-b)/H+o(1)\bigr).
```
The errors are uniform because $w\asymp W$ and $\sqrt W=o(B(w)^2)$. Summing over these integers $a$ and dividing by $H\mathcal B_d(w)$ gives a limit of $`\int_0^T e^{-v}\,dv`$. For $a-b>TH$ and $W'\ge w/2$ the same derivative lower bound gives a normalized upper bound of $O(e^{-cT})$. If $W'<w/2$, the lattice counting theorem and the count bound for bounded $W'$ show that all $O_d(\sqrt W)$ choices together are negligible.

Finally, if two entries reach the threshold, remove both as in the upper bound for (8). The remaining sum of squares is at most $`(W-2b^2)_++O_d(\sqrt W)`$. Even including possible overcounting, the number of such solutions is exponentially smaller than $H\mathcal B_d(w)$. Letting $T\to\infty$ proves (13).

### At record targets, what threshold makes the integral share tend to 1?

At $M_X$ from Section 5 retain only solutions with $R\ge u\sqrt{2\ell}$ for fixed $0<u<1$. Among the retained solutions the integral share satisfies
```math
\boxed{\displaystyle
\Pr(\text{all entries integral}\mid R\ge u\sqrt{2\ell})
\longrightarrow
\begin{cases}
0,&u \lt u_*,\\[0pt]
1,&u\ge u_*,
\end{cases}
\qquad
u_*=\sqrt{1-\frac{2}{3c}}=0.520361\ldots .} \tag{14}
```
Indeed, the two remaining parameters in (13) are $w_1=2\ell(1-u^2)$ and $w_4=8\ell(1-u^2)-4k$. Since $\ell\sim ck$, their leading terms agree exactly at $`u=u_*`$. If one leading term is strictly larger, that branch has exponentially more solutions. If the leading linear term of $w_4$ is nonpositive, the sum-of-squares argument for the upper bound in (8) gives at most $\exp(o(k^{1/3}))$ half-integral solutions directly. At the critical value the error bound in Section 5 yields $w_4-w_1=O_\epsilon(k^{1/2+\epsilon})$. Taking $\epsilon<1/6$ makes the leading log terms differ by only $o(1)$, and the negative term of order $k^{2/9}$ makes the half-integral share tend to zero. This determines the equality case.

## 8. Mean and standard deviation

The single-branch theorem also gives moment convergence. Write $\gamma_{\mathrm{E}}$ for Euler's constant. Then
```math
\mathbb E R=\frac{B}{\sqrt d}
\left(\sqrt L+\frac{\gamma_{\mathrm{E}}+o(1)}{2\sqrt L}\right),
\qquad
\operatorname{sd}(R)\sim\frac{\pi B}{2\sqrt{6dL}}. \tag{15}
```
Both formulas hold at the record targets of (9) with $`d=4,B_*,L_*`$.

**Why do very rare large entries leave the mean unchanged asymptotically?** Write $Z_R=dR^2/B^2-L$. First work in any retained stratum of Section 2 without the numerator sum restriction. For $x\ge0$,
```math
\Pr(Z_R>x)\ll_d e^{-x/2},\qquad
\Pr(Z_R<-x)\ll_d \exp(-c_d e^x).
```
For the right tail use memorylessness of the geometric law. Conditioning on $n_a\ge1$ amounts to adding one numerator $a$. By the lower bound in (2) and the local probability upper bound at arbitrary targets, the conditional probability of $n_a\ge1$ is at most $C_d\alpha_a$. By $\alpha_a\ll_d\exp(-(1-O_d(t))a^2/B^2)$ and a Gaussian tail integral, the ratios above $B\sqrt{L+x}$ sum to $O_d(e^{-x/2})$, using $tL\to0$.

For the left tail with $0\le x<L$ use threshold $Bv$, where $v=\max(3d,\sqrt{L-x})$. If $Z_R<-x$, none of the entries above this threshold occurs. Removing these factors preserves the Fourier control intervals, so the conditional probability is at most a constant times the independent probability. The latter is at most $\exp(-\sum_{a>Bv}\alpha_a)$. Restricting to $Bv<a\le B(v+1/v)$ already gives a sum of at least $c_d B e^{-v^2}/v\gg_d e^x$. For $x\ge L$ the left tail is empty.

By (6) the discarded strata have $|Z_R|=O_d(B+\log B)$ and weight $O_d(e^{-c/t})$, so their contribution to every fixed moment tends to zero. Restoring the numerator sum restriction conditions further on an event of probability tending to 1, preserving uniform integrability at every order. Finally,
```math
2\sqrt L(\sqrt d\,R/B-\sqrt L)
=Z_R\frac{2\sqrt L}{\sqrt d\,R/B+\sqrt L}.
```
The factor on the right is at most 2 and tends to 1 in probability. Thus the left side also converges to the standard Gumbel law in distribution and in all moments. Its moment generating function is $\Gamma(1-s)$, its mean $\gamma_{\mathrm{E}}$ and its variance $\pi^2/6$, giving (15). At record targets the exponentially small weight of the other branch does not change the moments, and substituting $`B_*,L_*`$ introduces an error below the fluctuation scale.

[Optimal versus random choice](extremal-and-random-optimizers.md) · [Counting all exact optimizers](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) · [Counts at random targets](../../04-computations/limiting-distribution-of-counts.md) · [Record spacing](../03-growth-and-records/frequency-of-records.md)
