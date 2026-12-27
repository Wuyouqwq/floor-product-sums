# When does a target have no exact optimizer?

**The first positive integer target with $N(M)=0$ is 58,324.** Under $T(x)\le233\sqrt2+6\sqrt5$, the sum $\Phi(x)$ of floored pairwise products attains every integer from 0 through 58,323 and also 58,325, missing only 58,324. We allow any finite number of nonnegative real entries.

[Query M = 58,324](../../reader.html#score/58324) · [Second missing value 4,340,974](../../reader.html#score/4340974) · [Minimum-sum formula](minimum-sum-formula.md)

## A criterion for missing values under a bound on the sum

Let $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. Write $`R(t)=\{\Phi(x):T(x)\le t\}`$ and $F(t)=\max R(t)$. An integer in $[0,F(t)]$ that does not belong to $R(t)$ is a **missing value under the bound $t$**. For any $t\ge0$, **at most one value is missing, and it can only be $F(t)-1$.**

Take $s$ copies of $\sqrt2$ and six of $\sqrt5$. The sum, objective, and potential missing value are respectively

```math
U_s=s\sqrt2+6\sqrt5,\qquad
S_s=2\binom s2+3\cdot6s+5\binom62=s^2+17s+75,\qquad
M_s=S_s-1.
```

There is a missing value in the range of $R(t)$ if and only if both conditions below hold.

1. $t=U_s$, where $s$ is an integer at least 233.
2. All five lattice parameters $d=1,3,5,6,7$ satisfy $H_d(p_d)+K_d<M_s$. Write $`p_d=\lfloor\sqrt d\,U_s\rfloor=dn+r`$, $0\le r<d$, and $H_d(p_d)=d\binom n2+nr$. For $d=3,7$ with $r\ne0$ set $K_d=1$. In all other cases set $K_d=2$.

These five comparisons test whether any other lattice or its offset constructions provide a vector of sum strictly below $U_s$ with $\Phi\ge M_s$. For $s=233$, in the order above, we obtain

| $d$ | $p_d$ | $r$ | $K_d$ | $H_d(p_d)+K_d$ |
|---:|---:|---:|---:|---:|
| 1 | 342 | 0 | 2 | 58,313 |
| 3 | 593 | 2 | 1 | 58,313 |
| 5 | 766 | 1 | 2 | 58,295 |
| 6 | 839 | 5 | 2 | 58,243 |
| 7 | 907 | 4 | 1 | 58,309 |

All five values are below 58,324. Hence $`g(58\,324)=g(58\,325)=U_{233}`$, where $g(M)=\min_{\Phi(x)\ge M}T(x)$. Counting only exact optimizers with $T(x)=g(M)$ and $\Phi(x)=M$ gives $`N(58\,324)=0`$ and $`N(58\,325)=1`$. The increment $K_d$ in the criterion tests whether we can reach $M_s$. It need not be the largest increment available under this bound on the sum.

Among $1\le M\le10^{12}$, **exactly 1,565 targets satisfy $N(M)=0$**. The first three correspond to $s=233,2075,2273$, giving 58,324, 4,340,974, and 5,205,244 respectively. By the [frequency theorem](../../04-computations/plateau-and-mixed-radical-frequencies.md) the number of such targets in $[1,X]$ is asymptotic to $0.00153948848\ldots\sqrt X$, so there are infinitely many.

Even when the vector with six copies of $\sqrt5$ gives $g(S_s)=U_s$, there may be no missing value for $R(U_s)$. In the [first counterexample](singleton-plateaus-with-six-root-5-entries.md) the value of $S_s$ has 33 digits.

## Attaining $`\Phi=58\,324`$ by slightly increasing the bound on the sum

In the original vector decrease two copies of $\sqrt2$ by $\varepsilon$ each, increase the remaining 231 copies of $\sqrt2$ by $2\varepsilon$ each, and leave the six copies of $\sqrt5$ unchanged. Take $0<\varepsilon<1/100$. The product of the two decreased entries drops from 2 to a number between 1 and 2. The product of a decreased and an increased entry is

```math
(\sqrt2-\varepsilon)(\sqrt2+2\varepsilon)=2+\sqrt2\,\varepsilon-2\varepsilon^2\in(2,3).
```

The product of two increased entries lies in $(2,3)$, and each product of an adjusted entry with $\sqrt5$ lies in $(3,4)$. Thus the floor drops by 1 for exactly one pair, giving $`\Phi=58\,324`$. The increase in the sum is only $(2\cdot231-2)\varepsilon=460\varepsilon$, which can be arbitrarily small.

## A target $M$ can be missing only at $t=g(M)$

Suppose $t>g(M)$. Take an optimizer with $\Phi(x)\ge M$ and slightly increase each positive coordinate to $y_i$, keeping the sum below $t$. Starting at zero and following the ray $\lambda y$ up to $\lambda=1$, a pairwise product reaches a positive integer $m$ at $\lambda^2=m/(y_i y_j)$. To keep distinct pairs from crossing integers simultaneously, it suffices to avoid

```math
m y_k y_l=n y_i y_j,\qquad \{i,j\}\ne\{k,l\},\quad 1\le m,n\le t^2 .
```

These are finitely many nontrivial polynomial equations. The union of their zero sets cannot cover the open box in which we may vary the positive coordinates. With $y$ so chosen, $\Phi$ increases by 1 at each jump and ends at a value at least $M$, hence must attain $M$ along the way. For target 0 take the zero vector.

Thus the infimum of the sum under $\Phi(x)=M$ is always $e(M)=g(M)$. If $N(M)>0$, the values of $t$ for which $M\in R(t)$ form the interval $[g(M),\infty)$. If $N(M)=0$, that interval is $(g(M),\infty)$. The perturbation also works in fixed dimension whenever some vector satisfies $\Phi\ge M$.

## Which optimizers can give rise to a missing value?

Let $t=g(M)$. For $M\le381$ the [proof for arbitrary real vectors](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) supplies an exact optimizer directly. For larger targets choose a feasible representative of minimum sum from the [offset table of the uniform formula](minimum-sum-formula.md) and write $t=(p+\delta)/\sqrt d$. Its objective is $H_d(p)+K$. If $\Phi>M$ there are three cases.

**Positive offset.** The preceding candidate for the same numerator has strictly smaller sum, hence objective below $M$. Only the last positive offset for $d=2$ and an even numerator can increase the increment by more than 1. There the increment jumps from $+1$ to $+3$, with target $M$ corresponding to the intervening $+2$. Writing $p=2s+18$ gives $H_2(p)=(s+9)(s+8)$, and the potential missing value is exactly $M_s$.

**Zero offset with $H_d(p)<M$.** We need only treat $d=6,7$ with $p$ a multiple of $d$ and $M=H_d(p)+1$. On this lattice substitute numerators $3,d-3$ for one numerator $d$. **All other numerators equal $d$**, with no other remaining entries. The combined contribution from pairs with the other entries stays fixed and the new pair contributes exactly $\lfloor3(d-3)/d\rfloor=1$.

**Zero offset with $M\le H_d(p)$.** Reducing the numerator by one strictly reduces the sum, so $M>H_d(p-1)$. For $d=1$ write $\binom p2-M=3q+r$ with $0\le r\le2$. Take $q$ copies of 3, $r$ copies of 2, and enough 1s to complete the sum. Since $3q+r\le p-2$, the required entries fit by $3q+2r\le p$.

For the other lattices write $p=dn+j$ and $H_d(p)-M=dq+r$ with $0\le j,r<d$ and $dq+r\le n-1$. Merge $q$ pairs of numerators $d$ into one $2d$ per pair, reducing $\Phi$ by exactly $dq$. If $r>0$, at least two copies of $d$ remain. Replace these and the residue $j$ by three nonnegative integer numerators of sum $2d+j$ so that the internal contribution decreases by $r$. The only external numerators are $d,2d$, so cross contributions are unchanged.

The following short program checks this last finite step. Further constructions also bound the largest coordinate and number of distinct positive values. See [the structure of exact optimizers](../04-structure/positive-coordinate-values.md).

~~~python
for d in (2,3,5,6,7):
    for j in range(d):
        p=2*d+j
        losses=set()
        for a in range(p+1):
            for b in range(p-a+1):
                c=p-a-b
                losses.add(d+2*j-a*b//d-b*c//d-c*a//d)
        assert set(range(d))<=losses
~~~

## Why six copies of $\sqrt5$ can give a missing value

If some vector has $T<U_s$ and $\Phi\ge M_s$, the preceding perturbation attains $\Phi=M_s$ with sum at most $U_s$. We prove the converse. **If no such vector exists, the unique solution of $T\le U_s$ and $\Phi\ge M_s$ satisfies $\Phi=S_s$.**

First consider $s<233$. For $s=0$ take 13 copies of 1. For $1\le s<233$, $U_s^2$ is irrational, so every reference-lattice candidate of sum at most $U_s$ satisfies $T<U_s$. The integer program below shows that the reference lattices can fail to suffice only for $s=6$. In this case take eight copies of 2, three of $3/2$, and one of $4/3$. Then $T=131/6<U_6$ and $\Phi=212$.

Suppose $s\ge233$ and no feasible vector has strictly smaller sum. Any vector with $T\le U_s$ and $\Phi\ge M_s$ must satisfy $T=g(M_s)=U_s$, hence the [tight edge weight condition](../../00-problem-and-methods.md). We know only $\Phi\ge M_s$ and cannot assume $\Phi=F(T)$. Following the [global proof](../proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md), put $`B_j=\sum_i\lfloor\sqrt j\,x_i\rfloor`$ and $`E_j=\sqrt j\,T-B_j`$, and let $\rho_j$ denote the threshold in equation (1) there. Then
```math
G_{\sqrt8}=\sqrt8\,T-T^2+2\Phi\ge\sqrt8\,U_s-U_s^2+2M_s
=(38-12\sqrt{10})s+12\sqrt{10}-32>15.1.
```
At $s=174$ the last inequality reads $65649>20760\sqrt{10}$, and thereafter its left side increases.

If all $E_j\ge\rho_j$ hold, equation (2) of the global proof gives an immediate contradiction. If only $j=4$ falls below its threshold and $B_4$ is even, the integer-sum comparison of Section 3 there still applies. Indeed, $\lfloor T\rfloor<U_s$, so the integer vector has objective strictly below $M_s$. Hence some parameter must admit the minimum-offset table.

If that parameter differs from 2, the table gives a vector of sum at most $T$ and objective at least $M_s$. A strictly smaller sum contradicts the hypothesis. Equality with $U_s$ is also impossible. Square roots of distinct squarefree integers are linearly independent over the rationals, and among the other parameters only $d=5$ uses both $\sqrt2,\sqrt5$, with coefficient at most 4 for $\sqrt2$. Thus $E_2<1$ is necessary.

Put $`p=2s+18=\lfloor\sqrt2\,U_s\rfloor`$, so $M_s=H_2(p)+2$. If $B_2\le p-1$, even an increment of 3 leaves
```math
\Phi\le H_2(p-1)+3 \lt M_s.
```
Hence $B_2=p$ and $E_2=6\sqrt{10}-18$. By the [equality cases for main term √2](../proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md), the only way to obtain an increment of at least 2 here uses six copies of $\sqrt5$ and $s$ copies of $\sqrt2$, with actual increment 3. Thus $F(U_s)=S_s$ and $M_s$ is unattainable. Now take $s+4$ copies of $\sqrt2$, three of $\sqrt5$, and one of $2/\sqrt5$ to attain $\Phi=S_s-2$ with strictly smaller sum. The earlier perturbation then attains every smaller nonnegative integer.

## Why five integer comparisons suffice

Comparing the 52 families directly decides whether some vector has $T<U_s$ and $\Phi\ge M_s$. We reduce this step to the five comparisons at the start.

Write
```math
a=\frac{6\sqrt{10}-17}{\sqrt2},
\qquad c=164-51\sqrt{10}.
```

We have the exact identity
```math
M=S_s-1=\frac{U_s^2}{2}-aU_s+c.
```

For each lattice parameter $d$ put
```math
\eta=\{\sqrt d\,U_s\},\quad
p=\lfloor\sqrt d\,U_s\rfloor,\quad r=p\bmod d,
\quad \theta_d=a\sqrt d-d/2.
```
Then
```math
H_d(p)-M
=
\frac{U_s}{\sqrt d}(\theta_d-\eta)
+\frac{\eta+\eta^2/d+r(d-r)/d}{2}-c.
\tag{4}
```

Fix $s\ge233$, $d$, and the residue $r$. The right side decreases strictly in $\eta\in[0,1]$. The table gives $x_d$ as a uniform upper bound, over all residues, on the offset needed for increment $K_d$. For example, for $d=3$ and $r=0$ the offset for increment 2 is $7\sqrt2-9<9/10$.

| $d$ | Choice of $x_d$ | Uniform lower bound in (4) at $s=233,\eta=x_d$ |
|---:|---:|---:|
| 1 | $5/6$ | $19.3905$ |
| 3 | $9/10$ | $1.2739$ |
| 5 | $1/2$ | $16.0527$ |
| 6 | $2/5$ | $0.0780$ |
| 7 | $0$ | $22.2128$ |

The lower bounds omit the nonnegative residue term and increase with $s$. Thus $H_d(p)<M$ implies $\eta>x_d$, or equivalently $(p+x_d)/\sqrt d<U_s$. The sum needed for increment $K_d$ is therefore strictly below $U_s$.

We must separately check the residues admitting an increment of 3 when $d=5$. This requires
```math
\eta\ge4(\sqrt{10}-3)>0.649.
```
Substituting $\eta=0.649$ in (4), even with the largest residue term included, gives at $s=233$
```math
H_5(p)-M<-6.1.
```
Larger $s$ only decreases the difference further, so the increment 3 cannot affect the decision.
If $H_d(p)\ge M_s$, the reference vector on this lattice already has $T<U_s$ since $U_s^2$ is irrational. Smaller numerators allow increments of at most 3, while $H_d(p)-H_d(p-1)=\lfloor(p-1)/d\rfloor>3$. For $d=2$ the preceding candidate gives only $\Phi=M_s-1$. Thus the five comparisons are equivalent to the absence of a vector with $T<U_s$ and $\Phi\ge M_s$.

## Recalculation with integers and rationals

First bracket the square roots by rationals spaced $10^{-12}$ apart to check the five lower bounds and the upper bound for $d=5$. Then check small $s$, the first missing value, and the total number of missing values for $M\le10^{12}$. The function `column` uses $dU_s^2=d(180+2s^2)+\sqrt{1440d^2s^2}$. Flooring the inner square root first leaves the integer part of the outer square root unchanged.

~~~python
from fractions import Fraction as Q
from math import isqrt

P = 10**12
def lo(d):
    return Q(isqrt(d*P*P), P)

def hi(d):
    return lo(d) + Q(1,P)

U = 233*lo(2)+6*lo(5)
for d,x,bound in [(1,Q(5,6),193905), (3,Q(9,10),12739),
                  (5,Q(1,2),160527), (6,Q(2,5),780), (7,Q(0),222128)]:
    b = (6*lo(10)-17)/hi(2) - (d+2*x)/(2*lo(d))
    assert b > 0 and b*U+(x+x*x/d)/2-164+51*lo(10) > Q(bound,10000)
x = Q(649,1000)
b = (6*hi(10)-17)/lo(2) - (5+2*x)/(2*hi(5))
assert b < 0 and b*U+(x+x*x/5)/2-164+51*hi(10)+Q(3,5) < -Q(61,10)

def column(s, d):
    p = isqrt(d*(180+2*s*s) + isqrt(1440*d*d*s*s))
    n, r = divmod(p, d)
    return d*n*(n-1)//2+n*r, 1+int(d not in (3,7) or r == 0)

def missing(s):
    return s >= 233 and all(sum(column(s,d)) < s*s+17*s+74
                            for d in (1,3,5,6,7))

assert [s for s in range(234)
        if max(column(s,d)[0] for d in (1,2,3,5,6,7)) < s*s+17*s+74] == [6,233]
w = 8*[12]+3*[9]+[8]
assert sum(x*y//36 for i,x in enumerate(w) for y in w[:i]) == 212
assert sum(w) == 131 and (131**2-36*252)**2 < 10*(36*72)**2
assert 65649**2 > 10*20760**2
gaps = [s for s in range(233,10**6) if s*s+17*s+74 <= 10**12 and missing(s)]
assert len(gaps) == 1565 and gaps[:3] == [233,2075,2273]
print(len(gaps), [s*s+17*s+74 for s in gaps[:3]])
~~~

The expected output is `1565 [58324, 4340974, 5205244]`. The total covers only the specified range, whereas the preceding classification applies to all nonnegative bounds on the sum.

## Why vectors from different lattices must be compared

Take $s=14$. If we restrict integer partitions to each of the two groups separately, the largest attainable value below 509 is 507. Yet twelve copies of $\sqrt5$ and two of $\sqrt{10}$ give $\Phi=330+10+24\cdot7=508$ with smaller sum. It suffices to check $6\sqrt5+2\sqrt{10}<14\sqrt2$, which follows by squaring. We can even keep the two original radicals. Twelve copies of $\sqrt5$ and two of $9\sqrt2/4$ still give $\Phi=330+10+24\cdot7=508$ and a smaller sum since $6\sqrt{10}<19$. This changes both group sums and refines the unit in the second group. Failure to attain an integer on a fixed lattice does not establish a missing value for $R(t)$.

Next take $`r=18\,949`$ copies of $\sqrt5$ and four of $\sqrt2$. An early search omitted numerator 10. Including $(20^{[r-2]},16^{[5]},10)/\sqrt{80}$ attained the target $`897\,841\,529`$ one below the original objective with smaller sum, changing the candidate minimum sums for 89 targets in $M\le10^9$.

These counterexamples show how restricting the check to a fixed lattice or repartitioning only a few coordinates can give a false conclusion. We retain the earlier [differences for two groups of integer partitions](../../lab/math_ai/theory/a6_fixed_cost_gap.py) and [local refinement experiments](../../lab/math_ai/certificates/a6_simultaneous_l4_exact_closure.py) for historical reference. The uniform formula covers arbitrary real vectors.

[Uniform minimum-sum formula](minimum-sum-formula.md) · [Exact counting formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) · [Number of exact optimizers for a given target](../02-counts-and-inverse-questions/counting-exact-optimizers.md) · [Project home](../../README.md)
