# From real optimizers to integer partitions

**Theorem.** For any target $M\ge381$ use the [unified formula](../../01-minimum-sum/minimum-sum-formula.md) to determine $T=g(M)$ and $S=F(T)$. Here $g(M)$ is the minimum sum subject to $\Phi(x)\ge M$, and $F(T)$ is the maximum of $\Phi(x)$ subject to $T(x)\le T$. The table covers all vectors satisfying $T(x)=T$ and $\Phi(x)\ge M$, including those before merging. To compute the number $N(M)$ of exact optimizers, it suffices to enumerate integer partitions on the corresponding lattice and retain the vectors with $\Phi(x)=M$.

| Form of the minimum sum | All possible coordinates |
|---|---|
| Positive offset | Only the vectors in the [table of equality cases at plateau right endpoints](classification-at-right-endpoints.md) occur. If the plateau contains two targets, the optimizer is unique and $\Phi(x)=S$ |
| Integer $T$ | Every entry is an integer multiple of $1/2$ |
| $T=p/\sqrt2$ with integer $p$ | Every entry is an integer multiple of $1/\sqrt8$. Only at the boundary described below do two optimizers lie outside the lattice of spacing $1/\sqrt2$ |
| $T=p/\sqrt d$ with $d=3,5,6,7$ and integer $p$ | Every entry is an integer multiple of $1/\sqrt d$ |

A positive offset means $\delta>0$ in the unified formula, with main entry 2 expressed in the units for $d=1$. For the third row the [fine-lattice equality lemma](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) gives the precise condition. Given $T=g(M)=p/\sqrt2$, we need add two optimizers to the coarse-lattice count only when $p=4n$ and $M=4n^2-4n+4$. Counting directly on the finer lattice already includes both.

The [interval verification over the reals](real-interval-proof-through-381.md) separately covers $1\le M\le380$. Among the zero-offset cases in that range, only two optimizers at $M=17$ and one at $M=31$ lie outside their respective lattices in the table. We give them at the end.

## Why optimizers away from plateau right endpoints require a separate argument

The [global proof](52-families-and-endpoint-optimizers.md) has classified the vectors maximizing $\Phi(x)$ subject to $T(x)\le T$. Here we require only $M\le\Phi=\Phi(x)\le S$. For example, $444\le M\le465$ gives $g(M)=31$. A vector of 31 ones yields $\Phi=465$, while an exact optimizer for $M=444$ satisfies $\Phi=444<465$. The strict comparison available here is

```math
\Phi\ge M>F(T^-),
```

where $F(T^-)$ is the maximum of $\Phi(x)$ subject to $T(x)<T$. Every vector satisfying the displayed condition with coordinate sum $T$ is optimal and hence admits [weights on tight edges](../../../00-problem-and-methods.md).

For a positive offset, the preceding row with the same numerator gives a strictly smaller sum. By the [table of increments](../../01-minimum-sum/minimum-sum-formula.md), only a combination of six copies of $\sqrt5$ and some copies of $\sqrt2$ can yield a plateau containing two targets. The [existence criterion](../../01-minimum-sum/when-exact-optimizers-do-not-exist.md) already proves uniqueness of the optimizer in that case. In all other cases $M=S$, so the table of equality cases at plateau right endpoints applies directly.

## Lower bounds on sums of fractional parts for an optimizer outside the lattice

Suppose henceforth that $T$ corresponds to zero offset and that an optimizer lies outside the corresponding lattice in the table. Put

```math
B_j=\sum_i\lfloor\sqrt j x_i\rfloor,\quad E_j=\sqrt j T-B_j,\qquad
(\rho_1,\ldots,\rho_7)=(0.915,1,0.95,0.829,2/3,7/15,1/4).
```

We have $E_j>0$ for every $1\le j\le8$. Otherwise each $`\sqrt j\,x_i`$ would be an integer and so would $T\sqrt j$. Writing $T=p/\sqrt d$, we see that $\sqrt{j/d}$ would be rational, so $j,d$ would have the same squarefree part. Among these indices, only the pairs $1,4$ and $2,8$ share a square class. The table already uses the finer lattice in each pair, contradicting the choice of an optimizer outside it.

Suppose $E_j<\rho_j$ for some index, with the additional condition that $B_4$ be odd when $j=4$. The [minimum-offset theorems for the individual main entries](52-families-and-endpoint-optimizers.md) then give a construction $y$ in the table satisfying $T(y)\le T$ and $\Phi(y)\ge\Phi$. Since $g(M)=T$ we must have $T(y)=T$. The global proof rules out obtaining the same $T$ from another square class or a row with positive offset. Obtaining $T$ with the same unit and zero offset contradicts $0<E_j<1$. Here we use main entry 2 for positive increments at $j=1$ and subsume odd numerators at $j=4$ under positive offsets. All comparisons take place in the range $T>28$, so the required numbers of main entries are nonnegative.

We must still exclude $E_4<0.829$ with even $B_4$. In that case $`0<\{T\}=E_4/2`$, so $\lfloor T\rfloor$ ones have sum strictly less than $T$. Thus $2\Phi\ge 2\binom{\lfloor T\rfloor}2$, contradicting the corresponding inequality in [Section 3 of the global proof](52-families-and-endpoint-optimizers.md). This establishes $E_j\ge\rho_j$ for $1\le j\le7$.

## The boundary case when $`\sqrt2\,T`$ is an integer

Retain the notation $G_R=RT-T^2+2\Phi$ from the global proof. Its equation (2) gives $G_{\sqrt8}\le15.1$. Here we must take

```math
u=\sqrt2\, T-(\lceil\sqrt2\,T\rceil-1)\in(0,1].
```

The number $`\lceil\sqrt2\,T\rceil-1`$ is the largest integer $p$ satisfying $p/\sqrt2<T$. When $`\sqrt2\,T`$ is an integer we must use $u=1$. Using the ordinary fractional part would include vectors of sum equal to $T$ in the comparison. Applying the basic construction with the strictly smaller numerator still gives $G_{\sqrt8}\ge\sqrt2(1-u)T+u+u^2/2\ge1.5$. In both cases below first assume $T\ge31$, which implies $u>0.65$.

- If $u<1$, then $E_2\ge1+u$ and $E_8\ge 2u-1>0.3$. Hence $\sqrt j+2E_j/\sqrt j>3$ for both $j=2,8$.
- If $u=1$, then $T=q/\sqrt2$ with $q\ge44$. The [integer boundary lemma](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) rules out $E_2=1$. That lemma uses only constructions of sum strictly less than $T$ and the local estimate for main entry $\sqrt2$. It is independent of the lattice conclusion here. Since $E_2,E_8$ are both positive integers, we have $E_2\ge2,\ E_8\ge1$, giving the same conclusion.

Thus (3) and (4) of the global proof remain valid, ruling out $`T\ge30\,000`$. For $`63<T<30\,000`$, interpret the intervals bisected by the original program as left-open, right-closed intervals $(l,u']$. Even when $T$ lies exactly at a bisection point, we can always retain the branch with $T$ as its **right** endpoint. Hence $l<T$ and necessarily $F_{52}(l)<M\le\Phi$. The original program used only the weaker inequality $\Phi\ge F_{52}(l)$, so its equality checks apply directly. Include $T=63$ in the smaller range below.

## Four plateaus to check and the reverse splits

For $28<T\le63$, enumerate the values of $T$ directly for the six zero-offset families and use a strictly smaller $x/P$ for comparison. Enclose $T$ using integer square root bounds. In this range $p\le 63\sqrt7<200$.

To reproduce the calculation, copy the second program in Section 5 of the [global proof](52-families-and-endpoint-optimizers.md). Insert the following fragment before the line beginning with `assert check(28,41,1)`, then run the entire program. The fragment uses the original definitions of `rows`, `floor52`, `upper` and related quantities.

~~~python
same=[]
for j in [1,2,3,5,6,7]:
    for b in range(1,200):
        n,r=divmod(b,j)
        score=j*n*(n-1)//2+n*r+rows[j][r][0][1]
        if score<381:continue
        x=(b*P-100)*P//(L[j]+1)
        y=b*P*P//L[j]+1
        if x>=63*P or floor52(x)>=score:continue
        if floor52(x)+1<=upper(x,y):
            same.append((j,b,score,floor52(x)+1,upper(x,y)))
print(same) 
assert same==[(1,31,465,444,444),(2,48,552,535,535),
              (3,50,392,382,383),(3,71,805,787,789)]
~~~

The five numbers in each row are the unit parameter, integer numerator, plateau right endpoint and the lower and upper bounds on the possible value of $\Phi$ for an optimizer outside the lattice. For example, $(1,31,465,444,444)$ means that for $T=31$ only $\Phi=444$ still needs a separate check. The smallest values to check on the four plateaus are 444, 535, 382 and 787, respectively. The [pivot verification and rational reverse splitting procedure](five-critical-values.md) lists all optimizers starting from these four targets. Even allowing $\Phi$ to decrease during splitting yields no optimizer outside the lattice.

## Exceptions at small targets and exact counts

For the zero-offset cases with $1\le M\le380$, checking each optimizer's squared coordinates gives only the following three exceptions.

| Target $M$ | Minimum sum $g(M)$ | Optimizers outside the corresponding lattice |
|---:|---:|---|
| 17 | $4\sqrt3$ | $(9,4,4,4,3)/\sqrt{12}$ and $(6,4,4,4,3,3)/\sqrt{12}$ |
| 31 | $4\sqrt5$ | $(8,8,5,5,5,5,4)/\sqrt{20}$ |

Thus among these small targets only $M=17,31$ require adding 2 and 1, respectively, to the counts on the corresponding lattices. For positive offsets consult the [table of individual results](../../../04-computations/exact-results-through-381.md) directly. On a general lattice the recurrence need track only the sum of the integer numerators, their sum of squares and the loss from remainders. See the [counting formula for exact optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md).
