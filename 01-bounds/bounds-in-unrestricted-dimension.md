# Bounds on the sum of floored pairwise products and the minimum sum in unrestricted dimension

Fix a sum $t\ge0$ and consider all finite nonnegative vectors $x$ satisfying $T(x)=\sum_i x_i=t$. Denote the maximum of the sum of floored pairwise products $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$ by $F(t)$. Relaxing the constraint to $T(x)\le t$ admits vectors of smaller sum but leaves the maximum unchanged, since adding the difference to any entry cannot decrease $\Phi$.

When $0\le t<2$, every pairwise product is less than 1, so $F(t)=0$. When $t\ge2$, we have $\Phi(x)\le t(t-1)/2$. Equality in this real upper bound holds precisely when $t$ is an integer and all positive entries are 1.

Conversely, for a positive integer target $M$, let $g(M)$ be the minimum sum subject to $\Phi(x)\ge M$. By $F(t)\ge M\iff g(M)\le t$, the preceding bound can be restated as an estimate for $g(M)$.

Consider $M=31$. The [merging lemma](../00-problem-and-methods.md) gives an upper bound on the sum of floored pairwise products, which yields $g(31)\ge(1+\sqrt{249})/2\approx8.390$ on inversion. Nine ones give $\Phi=36$, so $g(31)\le9$. Taking $x=(10,10,10,6,4)/\sqrt{20}$ gives $\Phi(x)=31$ and lowers the upper bound on the minimum sum to $4\sqrt5\approx8.944$. Proving $g(31)=4\sqrt5$ still requires [excluding feasible vectors of smaller sum](../03-unrestricted-dimension/01-minimum-sum/targets-31-to-36.md).

Two constructions below give estimates valid for all positive integers $M$. Three companion articles address dimension constraints and errors.

| Question | Results and proofs |
|---|---|
| With at most $n$ entries, when is the continuous lower bound attained? | [Bounds in fixed dimension](upper-bounds-and-equality.md) characterize equality using equal coordinates and the loss from flooring, then improve the lower bound by grouping. |
| How far is a typical $g(M)$ from the lower bound? | [The error distribution](error-distribution.md) considers sampling by target and by integer value of the minimum sum, and compares the upper bound from six elementary vector families with $g(M)$. |
| How quickly do finite-range proportions converge? | [Frequency errors](frequencies-and-counting-errors.md) estimates the remainders for counts by plateau (distinct minimum sum) and by target. |

## Bounds for all positive integer targets

Set $L(M)=(1+\sqrt{1+8M})/2$. For all positive integers $M$,

```math
L(M)\le g(M)\le\lceil L(M)\rceil,\qquad
0\le g(M)-L(M)<\sqrt2-\tfrac12.
```

For the first upper bound one can construct an integer vector satisfying both $T=\lceil L(M)\rceil$ and $\Phi=M$. The second upper bound requires only $\Phi\ge M$. Under the constraints $\Phi=M$ and $\Phi\ge M$, the infimum of $T$ is the same, though the first [need not attain it](../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md).

## The triangular-number lower bound and equality

**Lower bound.** Write $T=T(x)$. Given a vector with $\Phi(x)\ge M\ge1$, apply the merging lemma repeatedly until every pair of positive entries has product at least 1. The number $r$ of positive entries now satisfies $2\le r\le T$. Merging preserves $T$ and cannot decrease $\Phi$. In what follows, $\Phi$ denotes the sum of floored pairwise products after merging. Since the sum of squares is at least $T^2/r$,

```math
M\le\Phi\le\tfrac12(T^2-\textstyle\sum_i x_i^2)
\le\frac{r-1}{2r}T^2\le \frac{T(T-1)}2 .
```

Solving this quadratic inequality gives the lower bound. Taking $\lceil L(M)\rceil$ ones gives the first upper bound.

**Equality.** Equality throughout requires $r=T$ and every positive entry equal to 1. Thus only positive triangular numbers $M=\binom k2$ attain the lower bound. If the last merge combined two positive entries into a 1, splitting it back would reduce its contribution with each of the other $k-1$ ones from 1 to 0. The original vector could not satisfy $\Phi\ge M$. Hence up to permutation and zeros the unique optimizer consists of $k$ ones, and $g(M+1)>g(M)$.

## Constructing an integer vector under the equality constraint

Take an integer $k\ge2$ and suppose $\binom{k-1}2<M\le\binom k2$. Starting with $k$ ones, combining two into a 2 decreases $\Phi$ by 1, while combining three into a 3 decreases $\Phi$ by 3. Write $\binom k2-M=3u+v$ with $v=0,1,2$. Take $u$ threes and $v$ twos, then add ones to reach the sum $k$. This is always possible because $3u+2v\le k-2+v\le k$. For an integer vector $\Phi=\binom k2-\sum_i\binom{x_i}2$, hence $\Phi=M$. Whether $g(M)=k$ holds requires a separate proof.

For example, when $k=7$, seven ones give $\Phi=21$. Selecting one or two disjoint pairs of ones and merging each into a 2 gives $\Phi=20$ or $19$, respectively. The [lower bounds for the first 30 targets](../03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md) show that $g(19)=g(20)=g(21)=7$, so all three vectors are exact optimizers for their respective targets.

## A strict upper bound on the error

Choose a positive integer $m$ such that $m(m-1)<M\le m(m+1)$.

- If $M\le m^2$, take $m$ copies of $\sqrt2$ and one $1/\sqrt2$. Then $\Phi=m^2$ and $T=(2m+1)/\sqrt2$.
- If $M>m^2$, take $m+1$ copies of $\sqrt2$. Then $\Phi=m(m+1)$ and $T=(m+1)\sqrt2$.

On each interval $T$ is fixed and $L(M)$ increases, so $T-L(M)$ is largest at the left endpoint. Substituting $m(m-1)+1$ and $m^2+1$ for the two intervals, respectively, we need only check the following inequalities to bound the difference strictly by $\sqrt2-1/2$.

```math
2(2m-1)^2<8m^2-8m+9,\qquad 8m^2<8m^2+9.
```

Thus for every $M$ we have $g(M)-L(M)<\sqrt2-1/2$. To prove the constant best possible we must still find a sequence of targets along which the error approaches it.

## Mean and supremum of the error

Choose $M$ uniformly from $1,\ldots,X$. As $X\to\infty$, the mean of $g(M)-L(M)$ approaches approximately **0.357265**, and the proportion for which $g(M)$ is an integer approaches approximately **48.87%**. For each $\epsilon>0$, a positive proportion of targets have error greater than $\sqrt2-1/2-\epsilon$. Thus the error can approach its upper bound arbitrarily closely without attaining it. See [The error distribution of the minimum sum](error-distribution.md).

**The errors at fixed sum and at fixed target differ.** Given $T=t$, for each $`d\in\{1,2,3,5,6,7\}`$ take as many copies of $\sqrt d$ as possible and use the remainder as one entry. The [unified formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) shows that the largest $\Phi$ among these six families differs from $F(t)$ by at most 3. Conversely, given $M$, denote the smallest sum in the six families subject to $\Phi\ge M$ by $U_0(M)$. Then

```math
0\le U_0(M)-g(M)<\sqrt2-\sqrt5/2\approx0.29618.
```

This constant is also the supremum. [Section 5 of the error distribution article](error-distribution.md) gives a sequence of targets for which the difference tends to this constant.

For $M=\binom k2-d$, if $4d\le k$, it suffices to compare integer vectors with vectors consisting of copies of $\sqrt2$ and at most one $1/\sqrt2$. See [Two types of minimum sum near triangular numbers](../03-unrestricted-dimension/01-minimum-sum/near-triangular-numbers.md).

[The problem and basic methods](../00-problem-and-methods.md) · [The first target affected by a dimension constraint](../02-fixed-dimension/when-dimension-matters.md) · [The minimum sum table through one trillion and corrections to candidate values](../04-computations/corrections-through-one-trillion.md)
