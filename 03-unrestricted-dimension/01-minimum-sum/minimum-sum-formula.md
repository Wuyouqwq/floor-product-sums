# A uniform formula for the minimum sum $g(M)$ in unrestricted dimension

**For any positive integer target $M$, computing the minimum sum $g(M)$ requires comparing at most 53 candidates.** We solve one quadratic inequality for each of 52 families of vectors and include one fixed vector whose objective is 213. We need no advance bounds on the number or values of the entries.

Allow $x$ to have any finite number of nonnegative real entries and write

```math
T(x)=\sum_i x_i,\qquad \Phi(x)=\sum_{i \lt j}\lfloor x_ix_j\rfloor,\qquad
g(M)=\min_{\Phi(x)\ge M}T(x),\quad F(t)=\max_{T(x)\le t}\Phi(x).
```

Every vector in the tables satisfying $\Phi(x)\ge M$ gives an upper bound on $g(M)$. We must still show that the smallest candidate is a **lower bound**. For every feasible vector the tables contain a feasible vector of no greater sum. We explain at the end how to cover all real vectors.

[Query by target](../../reader.html#score/381) · [Implementation](../../lab/math_ai/theory/prices.py) · [Proof of minimality](../proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md) · [When no exact optimizer exists](when-exact-optimizers-do-not-exist.md) · [Counting exact optimizers](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md)

## Three examples with different structures

| Target $M$ | Minimum sum $g(M)$ | Optimizing vectors and their properties |
|---:|---|---|
| 213 | $224/\sqrt{105}$ | Seven copies of $15/\sqrt{105}$, four of $21/\sqrt{105}$, and one of $35/\sqrt{105}$. The optimizer is unique. |
| 381 | $15\sqrt2+17/\sqrt5$ | Fifteen copies of $\sqrt2$, three of $\sqrt5$, and one of $2/\sqrt5$. This is the first target requiring two square classes. |
| 58,324 | $233\sqrt2+6\sqrt5$ | The unique optimizer satisfies $`\Phi(x)=58\,325`$. With the equality constraint $`\Phi(x)=58\,324`$ the infimum is unattained. |

For every target, $e(M)=\inf_{\Phi(x)=M}T(x)=g(M)$. The last row illustrates the distinction between an infimum and a minimum. For every $\varepsilon>0$ there exists a vector satisfying $`\Phi(x)=58\,324`$ and $`T(x)<g(58\,324)+\varepsilon`$, but no such vector has $`T(x)=g(58\,324)`$. For a construction see [the criterion for nonexistence of exact optimizers](when-exact-optimizers-do-not-exist.md).

## One candidate per family

Let $a^{[n]}$ denote $n$ copies of $a$. Fix a main term $a$ and a vector of remaining entries $y=(y_1,\ldots,y_h)$. Vary only the multiplicity $n$ of the main term. Write

```math
A=\lfloor a^2\rfloor,\quad B=\sum_i\lfloor a y_i\rfloor,\quad
C=\Phi(y),\quad V=\sum_i y_i .
```

Counting pairs of main terms, pairs between the two groups, and pairs within the remaining entries separately gives the objective and the sum

```math
S(n)=A\binom n2+Bn+C,\qquad T(n)=an+V.
```

For $S(n)\ge M$, take $n=0$ if $C\ge M$. Otherwise take

```math
n=\left\lceil
\frac{A-2B+\sqrt{(2B-A)^2+8A(M-C)}}{2A}
\right\rceil .
```

Since $S(n+1)-S(n)=An+B\ge0$ and $T(n)$ is strictly increasing, this $n$ minimizes the sum among feasible vectors in the family. Compare $T(n)$ across families, adding $224/\sqrt{105}$ if $M\le213$. The minimum of these values is $g(M)$. Omitting the fixed vector changes the answer only for $M=213$.

Conversely, given a bound $t$ on the sum, substitute $n=\lfloor(t-V)/a\rfloor$ in each family. If $n<0$, that family has no feasible vector. If $t\ge224/\sqrt{105}$, include 213 as a candidate objective. The maximum of the candidate objectives and 0 is $F(t)$.

For example, let $M=381$. Take $a=\sqrt2$ with remaining entries $(\sqrt5,\sqrt5,\sqrt5,2/\sqrt5)$. Pairing one main term with the remaining entries contributes $3\cdot3+1=10$, and pairs among the latter contribute $3\cdot5+3\cdot2=21$. Thus $S(n)=n^2+9n+21$. For $n=14$ we get $S(14)=343$, and for $n=15$ we get $S(15)=381$. Among the other 51 families, the feasible vector of least sum has $T=50/\sqrt3$ and $\Phi=392$, still with $T>15\sqrt2+17/\sqrt5$.

## The 52 families of candidate vectors

Each family in the first table has a common denominator. **Divide the numerators of both the main term and all remaining entries in a row by $\sqrt d$.** “None” means that only the main term occurs. Bracketed superscripts are multiplicities. Each choice of remaining entries defines one family, with any nonnegative integer multiplicity for the main term.

| $d$ | Main numerator | Remaining numerators | Families |
|---:|---:|---|---:|
| 1 | 1 | None | 1 |
| 2 | 2 | None, $(1)$ | 2 |
| 3 | 3 | None, $(1)$, $(2)$ | 3 |
| 5 | 5 | $(1),(2),(3),(4),(3,2)$ | 5 |
| 6 | 6 | $(3,2),(4,3),(3,3,2),(4,3,2),(4,3,3),(4,3,3,2)$ | 6 |
| 7 | 7 | $(3,3),(4,4),(3,3,3),(4,4,2),(5,3,3),(4,4,4),(4,4,4,2)$ | 7 |
| 12 | 6 | $(4^{[h]},3)$, $h=1,2,3$ | 3 |
| 36 | 12 | $(9^{[h]},4)$ for $h=2,4$, and $(9^{[h]},8)$ for $h=3,5$ | 4 |
| 80 | 20 | $(16^{[h]},5)$ for $h=2,3,4,5$, and $(16^{[h]},10)$ for $h=2,4,5$ | 7 |
| 150 | 30 | $(25^{[h]},12)$, $h=3,4,5,6,7$ | 5 |

The second table gives actual values, with $u=\sqrt2,\ v=\sqrt5$. These nine families have sums involving distinct radicals.

| Main term | Remaining entries | Families |
|---|---|---:|
| $u$ | $(v^{[3]},2/v),(v^{[4]},2/v),(v^{[5]}),(v^{[6]})$ | 4 |
| $v$ | $(u^{[3]}),(u^{[3]},2/v),(u^{[4]}),(u^{[4]},2/v)$ | 4 |
| $\sqrt3$ | $(2,3,3,6)/\sqrt6$ | 1 |

This gives $43+9=52$ families. The special vector $(15^{[7]},21^{[4]},35)/\sqrt{105}$ has no additional main terms. The three cross-group products are 3, 5, and 7, so the objective is

```math
2\binom72+4\binom42+3\cdot7\cdot4+5\cdot7+7\cdot4=213.
```

An earlier search also gave a vector with $\Phi=213$ and sum $6\sqrt2+6\sqrt5$, but [the vector with common denominator √105 has smaller sum](../proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md).

**These representatives determine $g(M)$ without listing all optimizers.** For example, nine copies of $\sqrt5$ and one of $4/\sqrt5$ give objective 216, and their sum is also minimal for $M=214,215$. Counting only exact optimizers with $T(x)=g(M)$ and $\Phi(x)=M$ gives 11, 11, and 6 for $M=214,215,216$, respectively. See the [exact counting formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md).

## Expressing the candidates in terms of the reference function $H_d$

Start with $n$ copies of $\sqrt d$ and one entry $r/\sqrt d$, where $0\le r<d$. Put $p=dn+r$. Their sum and objective are respectively

```math
\frac p{\sqrt d},\qquad H_d(p)=d\binom n2+nr .
```

For a general vector let $`t_i=\sqrt d\,x_i`$ and write $p=\sum_i\lfloor t_i\rfloor$ and $`\delta=\sum_i\{t_i\}`$. Appending one $\sqrt d$ increases $p$ by $d$, and increases both $\Phi$ and $H_d$ by the old value of $p$. Thus $K=\Phi-H_d(p)$ remains unchanged. For each family it suffices to compute the offset $\delta$ and increment $K$ for the remaining entries and write

```math
\boxed{T=(p+\delta)/\sqrt d,\qquad S=H_d(p)+K.}
```

In the next table $d$ is determined by the main term $\sqrt d$. For instance, the main term with denominator $\sqrt{80}$ in the first table is $20/\sqrt{80}=\sqrt5$, so take $d=5$. For the four families with main term 2 we first use $d=4$, giving an odd sum $2p+1$ of the integer parts. Since $H_4(2p+1)=H_1(p)$ and the total is $(2p+1+\delta_4)/2=p+(1+\delta_4)/2$, we can assign each family to the row for the corresponding parity under $d=1$.

Write $K_0$ for $K$ at zero offset. Each pair $(\delta,K)$ in the last column means that when the sum exceeds $p/\sqrt d$ by $\delta/\sqrt d$, the **total** increment of $\Phi$ over $H_d(p)$ is $K$. Put $z=\sqrt{10}$. For $d=1$ the rows distinguish the parity of $p$. Otherwise they distinguish $p\bmod d$.

| $d$ | Residue $r$ | $K_0$ | Positive offsets and corresponding $K$ |
|---:|---|---:|---|
| 1 | 0, 1 | 0 | $(2/3,1),(5/6,2)$ |
| 2 | 0 | 0 | $(17z/5-10,1),(6z-18,3)$ |
| 2 | 1 | 0 | $(5z-15,1),(22z/5-13,2)$ |
| 3 | 0 | 0 | $(1/2,1),(7\sqrt2-9,2)$ |
| 3 | 1, 2 | 0 | $(1/2,1)$ |
| 5 | 0 | 1 | $(1/2,2)$ |
| 5 | 1 | 0 | $(1/4,1),(3z-9,2)$ |
| 5 | 2 | 0 | $(1/4,1),(1/2,2),(4z-12,3)$ |
| 5 | 3 | 0 | $(1/4,1),(1/2,2)$ |
| 5 | 4 | 0 | $(1/4,1),(3z-9,2),(4z-12,3)$ |
| 6 | 0 | 2 | None |
| 6 | 1 to 5 | 1 | $(2/5,2)$ |
| 7 | 0 | 2 | None |
| 7 | 1 to 6 | 1 | None |

This table applies when $T>28$, since the sum of the remaining entries in each family is then at most $T$. For $T\le28$ use the first two tables directly, requiring a nonnegative multiplicity for the main term. **We must still compare different rows.** Increasing $M$ by 1 can change the row that yields the minimum sum.

For example, with $p=484,d=2$ the reference value is $`H_2(484)=58\,322`$. The two positive offsets give $`\Phi=58\,323`$ and $`\Phi=58\,325`$ respectively. Proving that the intervening target [has no exact optimizer](when-exact-optimizers-do-not-exist.md) requires excluding feasible vectors of smaller sum from the other rows, and all other real vectors of equal sum with $`\Phi=58\,324`$.

## Error from using only the six reference families

Define $F_0(t)=\max_d H_d(\lfloor t\sqrt d\rfloor)$, where $d=1,2,3,5,6,7$. For all $t\ge0$,

```math
\boxed{0\le F(t)-F_0(t)\le3.}
```

Under the same bound on the sum, the objective $\Phi$ of any representative exceeds that of the corresponding reference vector by at most 3. Since $K$ for each choice of remaining entries is independent of the multiplicity of the main term, this comparison also holds for small sums. At the sum of the special vector for 213, the largest reference objective is 210, so the bound 3 is attained. Finally use the monotonicity of $F_0$ in $t$.

For the inverse problem let $U_0(M)$ be the minimum sum among vectors in the six reference families satisfying $\Phi\ge M$. For every target we have $U_0(M)-g(M)<\sqrt2-\sqrt5/2\approx0.29618$. The difference can approach its upper bound arbitrarily closely. See [the distribution of the minimum-sum error](../../01-bounds/error-distribution.md).

## Why finitely many candidates suffice for arbitrary real vectors

Suppose all feasible vectors in the tables have sum strictly greater than $g(M)$. Put $T=g(M)$. Among vectors of sum at most $T$ choose $x$ maximizing $\Phi$. Its sum is necessarily $T$ by minimality of $g(M)$. We can thus compare it with the tabulated families and use the [tight edge weights of optimizers](../../00-problem-and-methods.md). We rule out a counterexample in two ranges.

1. **$M\le381$.** The [real interval proof](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) checks one plateau at a time. First merge pairs whose product is less than 1 to bound the number of entries. Then enclose each squared coordinate in an interval and use integer inequalities to eliminate entire boxes or determine the coordinates in equality cases. Counting also requires reversing the merges. There are 91 plateaus. The only addition to the 52 families is needed at $M=213$.
2. **$M\ge381$.** Now $T>28$. Compute $`E_j=\sum_i\{\sqrt j\,x_i\}`$ for the same vector. When some $E_j$ is sufficiently small, the analyses for main terms [1 or 2](../proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md), [the square root of 2](../proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md), [the square root of 3](../proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md), [the square root of 5](../proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md), and [the square root of 6 or 7](../proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md) give the minimum offset needed for increment $K$. For main term 2 we must also distinguish the parity of the numerator. Whenever these conditions hold, the tables already provide a feasible vector of no greater sum.

For the remaining cases use the identity

```math
T^2-2\Phi(x)=\sum_i x_i^2+2\sum_{i \lt k}\{x_ix_k\}.
```

The [global proof](../proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md) uses tight edge weights to bound the loss on the right, exclude $`T\ge30\,000`$, and then enclose and bisect the remaining intervals of $T$ using rational arithmetic. Only nine targets remain, namely 381, 382, 383, 444, 535, 786, 787, 788, and 789. The candidate minimum is the same for 382 and 383, and likewise for 787 through 789. By monotonicity we need lower bounds only at the left endpoints. Finally check [M = 381](../proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md) and [the other five targets](../proofs/01-minimum-sum-and-all-optimizers/five-critical-values.md).

This determines $g(M)$. To enumerate all exact optimizers we must also study equality [at right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) and [within plateaus](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md). At a right endpoint there are at most six exact optimizers. Elsewhere on a plateau the count has no uniform upper bound.

## Reproducing the minimum sum and checking the lower bound

Run the following line in PowerShell at the project root. Expect the minimum sums in the three opening examples. The last two targets in the command belong to one plateau. If the results differ, record the target and the first error message.

~~~powershell
python -B -X utf8 lab/math_ai/theory/prices.py 213 381 58324 58325 --count
~~~

The [query program](../../lab/math_ai/theory/prices.py) computes multiplicities with integer square roots and expresses each sum as a rational linear combination of square roots of squarefree integers. Identical coefficients mean equal sums. Otherwise it refines rational intervals until they separate. The function `query` returns the plateau and a representative at its right endpoint, while `witness` also finds an exact optimizer.

**The lower bound has a computer-assisted proof.** Short programs in the analyses of the main terms and in the global proof check finite enumerations, interval bounds, and constants. With no arguments the [real verification program](../../lab/math_ai/theory/verify_unrestricted.py) checks $M\le381$. With `--critical` it checks the other five targets. See [the reproduction instructions](../../lab/README.md) for environment and commands. None of these checks requires the historical tables.

[Problem and basic methods](../../00-problem-and-methods.md) · [Conjectures and progress](../../conjectures-and-results.md) · [Minimum sums up to one trillion and corrections to the candidate table](../../04-computations/corrections-through-one-trillion.md)
