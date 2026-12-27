# The maximum number of exact optimizers and a three-term expansion of its logarithm

Among $1\le M\le10{,}000$ the largest count occurs at [M = 8,934](../../reader.html#score/8934), with 40,265 exact optimizers. Raising the target cutoff to $X$ gives leading term approximately $`5.53475\,X^{1/6}`$ for the **natural logarithm** of the maximal count. For sufficiently large $X$ every maximizing target has integral minimum sum. Half-integral solutions with at least one nonintegral entry then determine the growth rate.

Section 4 of [Computing the exact optimizer count from the minimum sum](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) gives an independent proof of the leading term. We use [pointwise estimates](pointwise-bounds.md) to obtain two more terms. Section 1 compares the seven lattices and explains why the half-integral solutions determine the leading term. Section 2 finds an integer $k$ such that the count on the plateau $g(M)=k$ approaches the upper bound. For the target setting the record see [uniqueness and record spacing](frequency-of-records.md).

We use the notation of the [pointwise estimate](pointwise-bounds.md). Here $g(M)$ is the minimum sum subject to $\Phi(x)\ge M$, and $N(M)$ counts only exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. Let
```math
\mathcal N(X)=\max_{1\le M\le X}N(M),\qquad
Y=\sqrt{2X},\qquad K=16-8\sqrt2,\qquad W_*=K\sqrt X=4(\sqrt8-2)Y .
```
Use natural logarithms. Write $`A=\sqrt\pi\,\zeta(3/2)/2`$ and $C=3(A/2)^{2/3}$, and take $L_4,D_4$ from (3) of the pointwise estimate. Then
```math
\boxed{
\begin{aligned}
\log\mathcal N(X)
&= f_4(W_*)+O(\log X)\\[0pt]
&= CK^{1/3}X^{1/6}
-L_4(2K/A)^{2/9}X^{1/9}
+D_4(2K/A)^{1/9}X^{1/18}
+O(\log X).
\end{aligned}}
```
The first three coefficients are approximately $5.5347503431,-3.8604111167,2.6433858296$.

**Estimating the count itself.** An error of $O(\log X)$ in the logarithm still allows a polynomial factor in the count. Section 4 of the [relative error estimate](../proofs/04-asymptotics-and-sampling/relative-error-bounds.md) gives the sharper formula
```math
\mathcal N(X)\sim
\mathcal C_4\left(\frac{A}{2K\sqrt X}\right)^{7/6}\exp(f_4(W_*)),
\qquad \mathcal C_4\approx0.145927540.
```
Here $\sim$ means that the ratio tends to 1. Taking logarithms shows that the three terms are followed by $-\tfrac7{12}\log X$ and a constant term. The subsequent [correction and arithmetic fluctuations](../proofs/04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations) depend on the largest $W_4$ attainable among targets $M\le X$ for which $g(M)$ is integral.

The three-term expansion uses [Schmidt's subspace theorem](https://pub.math.leidenuniv.nl/~evertsejh/dio12-7.pdf#page=2), Theorem 7.1 in Evertse's lecture notes. With only elementary algebraic number estimates the same proof below gives the first two terms with error $O(X^{1/15})$. The subspace theorem serves only to find a suitable integer $k$ near $Y$. We give no effective threshold for the three-term formula.

## 1. An upper bound for the maximal count and conditions for approaching it

Write $H_d(dn+j)=d\binom n2+nj$ with $0\le j<d$. For $M\le X$ put $T=g(M)$. A vector of ones gives $T\le Y+O(1)$. By the [classification on a plateau](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) and the [table of equality cases](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md), apart from a bounded number of exceptional solutions it suffices to count on the seven lattices of the pointwise estimate. On each lattice $`p=\sqrt d\,T`$ is integral, and $d=4$ counts only solutions with integral minimum sum and an odd numerator. Taking $q/\sqrt2<T$ with $q=\lceil\sqrt2T\rceil-1$ gives $M>H_2(q)\ge q(q-2)/4$. Thus for sufficiently large $T$,
```math
W_d=p(p-d)-2dM=d(T^2-2M-\sqrt d\,T)
\le d(\sqrt8-\sqrt d)T\le 2p .
```
The expression $d(\sqrt8-\sqrt d)$ on $1,\ldots,7$ attains its maximum only at 4. By (4) of the pointwise estimate, every other lattice has a strictly smaller leading coefficient in the logarithm, and for $d=4$ we have $`W_4\le W_*+O(1)`$. Each $f_d$ is eventually increasing, and the count stays bounded if $W_d$ is bounded above. This proves the upper bound.

In this bound $d=4$ corresponds to denominator $\sqrt4=2$. For integral minimum sums, $d=1$ counts integral solutions and $d=4$ counts half-integral solutions with a nonintegral entry. Their upper bounds for $W_d$ have different linear coefficients. We now show that the bound for $d=4$ can be approached.

**Approaching the bound.** Consider the left endpoint of the plateau with integral minimum sum $k$. We need $k$ close to $Y$ while controlling the objectives of all types of baseline vectors of sum strictly less than $k$ to make the left endpoint as small as possible. Given $B=o(Y)$ and $h=o(1)$, it suffices to find an integer
```math
Y-B\le k\le Y,\qquad
\{k\sqrt2\}>1-h,\qquad
\{k\sqrt j\}>a_j=\sqrt{2j}-j/2\quad(j=3,5,6,7). \tag{1}
```
Let $F(k^-)$ be the maximum, under $T(x)<k$, of $\Phi(x)$. Since [the baseline vectors come within 3 of the maximum](../01-minimum-sum/minimum-sum-formula.md), we need only compare $j=1,2,3,5,6,7$. Write $`r_j=\{k\sqrt j\}`$, taking the left limit 1 for $r_1$. Twice the corresponding baseline is
```math
2H_j(k\sqrt j-r_j)=k^2-(\sqrt j+2r_j/\sqrt j)k+O(1).
```
Thus $2F(k^-)\le k^2-(\sqrt8-O(h))k+O(1)$. Taking $M_k=F(k^-)+1$ gives $M_k\le\binom k2\le X$ and $g(M_k)=k$. Substituting $M_k$ yields
```math
W_4=4(k^2-2M_k-2k)=W_*+O(B+Yh+1).
```
By the half-integral branch of the pointwise estimate and $`f_4'(w)=O(w^{-2/3})`$,
```math
\log\mathcal N(X)\ge f_4(W_*)-O\big((B+Yh)Y^{-2/3}+\log X\big). \tag{2}
```

## 2. Finding an admissible integer in a short interval

Take $e=5$ or $7$. Fix $\beta=b_3\sqrt3+b_6\sqrt6+b_e\sqrt e$ with integral coefficients. Let $m$ be the nearest integer to $n\sqrt2+\beta$. Write $`\|\cdot\|`$ for distance to the nearest integer. Except for $n=0,\beta=0$,
```math
\|n\sqrt2+\beta\|\gg_\beta(1+|n|)^{-\rho}. \tag{3}
```
Two exponents are available.

- **The subspace theorem gives $\rho=3/2$.** Evaluate the three linearly independent linear forms $\sqrt2 x-y+\beta z,\ x,\ z$ with algebraic coefficients at $(n,m,1)$. If the left side is less than $|n|^{-3/2}$, the absolute product of the three values is less than $|n|^{-1/2}$. The height is $\max(|n|,|m|,1)=O_\beta(|n|)$, so for large $|n|$ the height raised to $-1/3$ bounds the product from above. Schmidt's subspace theorem confines these integer points to finitely many proper rational subspaces. If a rational plane $an+bm+c=0$ contained infinitely many of them, dividing by $n$ and passing to the limit would give $a+b\sqrt2=0$, hence $a=b=c=0$, a contradiction. Rational linear independence of distinct squarefree radicals absorbs the finitely many exceptions into the constant.
- **An elementary argument gives $\rho=4$.** Change the signs of $\sqrt2,\sqrt3,\sqrt e$ independently, with the sign of $\sqrt6$ determined by the first two. The product of the eight conjugates of $n\sqrt2+\beta-m$ is a nonzero integer. The three other values preserving the sign of $\sqrt2$ are $O_\beta(1)$, and the four reversing it are $O_\beta(1+|n|)$, which proves the bound.

**Spacing of frequencies.** For $|n|\le R$ the phases $n\sqrt2+\beta$ are separated modulo 1 by at least a constant times $R^{-1}$, since $`\|a\sqrt2\|\gg1/|a|`$. Thus we need (3) only for the term closest to an integer. Order the rest by distance. For $R\ge2$ we have
```math
\sum_{|n|\le R}'\|n\sqrt2+\beta\|^{-1}
\ll_\beta R^\rho+R\log R\ll_\beta R^\rho ,
```
The prime omits $n=0,\beta=0$. Scale a fixed nonnegative smooth function into $(1-h,1)$ and extend periodically to obtain $w_h$ with integral $h$. Six integrations by parts give $|\widehat w_h(n)|\ll h(1+h|n|)^{-6}$. Expand in a Fourier series and sum geometrically. Applying the preceding bound first with $R=1/h$ and then doubling $R$ successively gives
```math
\sum_{Y-B\le k\le Y}w_h(k\sqrt2)e^{2\pi i k\beta}
=\mathbf1_{\beta=0}(B+O(1))h+O_\beta(h^{1-\rho}). \tag{4}
```

Only finitely many fixed $\beta$ are needed. On the unit circle choose nonnegative continuous functions $u_j$ supported in $(a_j,1)$ with positive integral, for $j=3,6$. Also take continuous $0\le v_e\le1$ equal to 1 on $[0,a_e]$ with $\int v_5+\int v_7<1$, possible since $a_5+a_7<1$. Then
```math
u_3(x_3)u_6(x_6)(1-v_5(x_5)-v_7(x_7))
```
has positive integral and can be positive only when all four conditions hold. Split the parenthesis as $(1/2-v_5)+(1/2-v_7)$. Approximate separately and uniformly by trigonometric polynomials and subtract a bound for the error. This gives a trigonometric polynomial minorant whose integral remains positive. Each frequency involves only $3,6,e$, so substituting $x_j=k\sqrt j$ allows termwise application of (4).

The main term of the weighted sum is a positive constant times $Bh$, with error $O(h^{1-\rho})$. Thus there is a $k$ satisfying (1) whenever $Bh^\rho$ exceeds a sufficiently large fixed constant.

- Take $\rho=3/2$, $B=Y^{2/3}$ and $h=Y^{-1/3}$. Then $Bh^\rho=Y^{1/6}\to\infty$ and (2) gives all three terms with error $O(\log X)$.
- Take $\rho=4$, $B=C_0Y^{4/5}$ and $h=Y^{-1/5}$ with $C_0$ fixed and sufficiently large. The error in (2) is $O(Y^{2/15})=O(X^{1/15})$, enough to retain the first two terms.

Both arguments show that for sufficiently large $X$ every target attaining $\mathcal N(X)$ satisfies $g(M)\in\mathbb Z$, since nonintegral minimum sums give a strictly smaller leading coefficient in the logarithm.
