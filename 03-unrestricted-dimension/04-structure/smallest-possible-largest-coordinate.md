# How small can the largest coordinate of an exact optimizer be?

For a positive integer target $M$, let $b(M)$ be the minimum of the largest coordinate over all exact optimizers. That is, impose $T(x)=g(M)$ and $\Phi(x)=M$, then minimize $\max_i x_i$. If $N(M)=0$, we leave $b(M)$ undefined. For instance, at $`M=58\,324`$ every optimizer satisfies $`\Phi(x)=58\,325`$.

**The maximum of $b(M)$ is $35/\sqrt{105}=\sqrt{35/3}$, attained only at $M=213$.** Excluding that point, the maximum is $\sqrt7$, first attained at target $`193\,162`$. On the ten targets from $`193\,162`$ to $`193\,171`$, $g$ is constant and each target satisfies $b(M)=\sqrt7$. Even if we exclude all plateau right endpoints, the sharp upper bound is still $\sqrt7$.

**There are exactly twelve possible values of $b(M)$.** The tables give the first occurrence of each.

| $b(M)$ | $1$ | $\sqrt2$ | $2$ | $\sqrt3$ | $4/\sqrt6$ | $3/\sqrt2$ |
|---|---:|---:|---:|---:|---:|---:|
| First $M$ | 1 | 2 | 5 | 7 | 8 | 11 |

| $b(M)$ | $8/\sqrt{20}$ | $\sqrt6$ | $4/\sqrt3$ | $\sqrt5$ | $35/\sqrt{105}$ | $\sqrt7$ |
|---|---:|---:|---:|---:|---:|---:|
| First $M$ | 31 | 38 | 83 | 157 | 213 | 193,162 |

## Determining $b(M)$

First compute $g(M)$ by the [unified formula](../01-minimum-sum/minimum-sum-formula.md). If [there is no exact optimizer](../01-minimum-sum/when-exact-optimizers-do-not-exist.md), then $b(M)$ is undefined. For the remaining targets apply the following tests in order.

1. **Four special targets.** For $M=8,17,31,213$ the values of $b(M)$ are $4/\sqrt6,\sqrt3,8/\sqrt{20},35/\sqrt{105}$, respectively.
2. **Positive offset.** Among the 52 families of representatives in the unified formula, choose a vector satisfying $\Phi(x)=M$ and $T(x)=g(M)$. Its largest coordinate equals $b(M)$. Equivalently, consult the positive-offset table below.
3. **Integer $g(M)=k$.** If $M=\binom k2$, then $b(M)=1$. Otherwise $b(M)=2$.
4. **Other zero-offset cases $g(M)=p/\sqrt d$.** Write $p=dn+r$ with $0\le r<d$ and set
   $`\displaystyle H_d(p)=d\binom n2+nr,\qquad h=H_d(p)-M.`$
   For $d=5,6,7$ we have $b(M)=\sqrt d$. For $d=2,3$ use the table below.

| Lattice parameter | Necessary and sufficient condition for $b(M)=\sqrt d$. Otherwise $b(M)=(d+1)/\sqrt d$ |
|---|---|
| $d=2$ | There exists $0\le m\le p$ with $m\equiv p\pmod2$ and $h=H_2(m)$ |
| $d=3$ | There exists $0\le m\le p$ with $m\equiv p\pmod3$ and $h=H_3(m)-\binom c2$, where $0\le 2c\le m$ |

Here $m,c$ are integers. For $d=2$ with even numerator, we need only check whether $h$ is a product of consecutive nonnegative integers. With odd numerator, test whether it is a square. For $d=3$ it suffices to try $m\le 6+\sqrt{36+24h}$, by subtracting the bounds $H_3(m)\ge m(m-3)/6$ and $\binom c2\le m^2/8$.

The next table covers positive offsets. In the last row the main entry is $\sqrt3$, but the remaining entries include $\sqrt6$, so the largest coordinate exceeds the main entry.

| Type of representative in the unified formula | $b(M)$ |
|---|---:|
| Denominator $\sqrt{36}$ | $2$ |
| Denominator $\sqrt{12}$ | $\sqrt3$ |
| Denominator $\sqrt{80}$ | $\sqrt5$ |
| Denominator $\sqrt{150}$ | $\sqrt6$ |
| Mixture of $\sqrt2,\sqrt5$ | $\sqrt5$ |
| Mixture of $\sqrt3,\sqrt6$ | $\sqrt6$ |

## Classification results used in the proof

We use the [minimum sum formula](../01-minimum-sum/minimum-sum-formula.md), [all optimizers at plateau right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md), [lattice reduction in plateau interiors](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) and the [classification for two special lattices](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md). For $M\ge381$ only the right endpoint of a positive-offset plateau can admit an exact optimizer. Each mixed-radical row in the table of equality cases at right endpoints gives a unique optimizer. Even when a single-radical row allows other optimizers, only the remainder entries differ. Here $g(M)>28$, and the entries other than the main entries sum to less than 28 in every equality case, so every optimizer still contains the main entry.

For $M\le380$ the lower bounds follow directly from [all real solutions](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md). A target-by-target check is given at the end. For the four special targets we may take the following vectors in order.

```math
(4,3,3,2)/\sqrt6,\qquad
(6,4,4,4,3,3)/\sqrt{12},\qquad
(8,8,5,5,5,5,4)/\sqrt{20},\qquad
(15^{[7]},21^{[4]},35)/\sqrt{105}.
```

The last vector is the unique exact optimizer at $M=213$. The two vectors for $M=17,31$ lie outside the usual lattices.

We also use a necessary condition repeatedly. In an optimizer, each positive entry has a positive integer product with another entry. Otherwise we could decrease it slightly while preserving $\Phi$, contradicting the minimality of $T$.

## When $g(M)$ is an integer, the largest coordinate can be at most 2

Let $h=\binom k2-M$. A vector of $k-1$ ones gives $\Phi=\binom{k-1}2$. Since $g(M)=k$, it follows that $0\le h\le k-2$.

- If $2h\le k$, take $h$ copies of 2 and $k-2h$ of 1.
- If $2h>k$, take $k-h-1$ copies of 2, $2h-k+1$ of 1 and two of $1/2$.

In the second case merge the two copies of $1/2$ into a single 1. The contribution from pairing them with each remaining 1 increases by 1, while that from pairing them with each 2 is unchanged. After the merger all entries are integers and $\binom k2-\Phi=k-h-1$, so before it the deficit was $(k-h-1)+(2h-k+1)=h$.

Conversely, if the largest coordinate is less than 2, lattice reduction leaves only $1/2,1,3/2$ as possible positive values. Neither $1/2$ nor $3/2$ has an integral product with any of these three values. Thus all positive entries must be 1.

## Constructing optimizers on the $1/\sqrt d$ lattice by deficit $h$

Write each entry as a numerator divided by $\sqrt d$, where $`d\in\{2,3,5,6,7\}`$. The standard vector of total numerator $p-1$ satisfies $T=(p-1)/\sqrt d<g(M)$, so

```math
M>H_d(p-1),\qquad h\le \lfloor(p-1)/d\rfloor-1\le n-1.
```

The case $h<0$ is possible only for $d=5,6,7$. If $M$ is a plateau right endpoint, take the representative from the unified formula. Every other target satisfying $M>H_d(p)$ has $d=6$ or $7$, with $r=0$ and $h=-1$. Split one numerator $d$ into $3$ and $d-3$. The two new entries contribute 1 together, and their total contribution in pairs with the remaining numerators $d$ is unchanged.

Now suppose $h\ge0$. Choose any $m\equiv p\pmod d$ with $0\le m\le p$. Keep $(p-m)/d$ copies of numerator $d$ and express the remaining $m$ as any sum of positive integers. If the new entries contribute $u$ among themselves, the deficit $H_d(p)-\Phi(x)$ for the entire vector is exactly

```math
H_d(m)-u. \tag{1}
```

Indeed, each retained numerator $d$ contributes a total of $m$ in pairs with the new numerators.

### For $d=2,3$ we need no numerator greater than $d+1$

First ask whether every numerator can be at most $d$. After removing all numerators $d$, for $d=2$ only numerator 1 remains, so $u=0$. For $d=3$ only 1 and 2 remain and only a pair of twos contributes 1. If there are $c$ twos, then $u=\binom c2$. Substitution in (1) gives precisely the two necessary and sufficient conditions in the opening table.

When the condition fails, choose $m=da+r$ such that

```math
H_d(m)\le h \lt H_d(m+d)=H_d(m)+m,
\qquad v=h-H_d(m).
```

Start with $m$ copies of numerator 1. At each step merge one of them with a retained $d$ to form $d+1$. Their total contribution in pairs with the remaining $1,d,d+1$ is unchanged. Only their mutual pair disappears, decreasing $\Phi$ by exactly 1. After $v$ steps the numerators are as follows.

```math
1^{[m-v]},\qquad (d+1)^{[v]},\qquad d^{[n-a-v]} .
```

Here $v<m$ and $H_d(m)\ge a-1$, so $a+v\le h+1\le n$ and all multiplicities are nonnegative.

For the lower bound, suppose $d=2,3$ and all numerators are smaller than $d$. No product of two numerators is divisible by the prime $d$, contradicting the necessary integral product condition for each positive entry. For $d=2$ we must also consider two exceptional optimizers on the $1/\sqrt8$ lattice. By the [classification for this lattice](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), when $M\ge381$ we have $p>20$ and both optimizers contain $8/\sqrt8$, which exceeds $3/\sqrt2$.

### For $d=5,6,7$ only numerators $1$ through $d$ are needed

For $h=0$ use the standard vector. Otherwise take the least nonnegative integer $m$ satisfying $m\equiv p\pmod d$ and $H_d(m)\ge h$. Since $H_d(p)\ge h$, we have $m\le p$. Put

```math
u=H_d(m)-h,\qquad 0\le u \lt m-d.
```

The last strict inequality follows from $H_d(m-d)<h$. We need only construct positive numerators below $d$ with sum at most $u+d$ and internal contribution exactly $u$. Adding copies of numerator 1 to bring the sum to $m$ leaves the internal contribution unchanged.

| $d$ | $u$ | Numerators, with multiplicities in square brackets |
|---|---|---|
| Any | 0 | Empty |
| 5, 6 | Odd | $3,3,2^{[(u-1)/2]}$ |
| 5 | Positive even | $3,4,2^{[(u-2)/2]}$ |
| 6, 7 | Positive even | $4,4,2^{[(u-2)/2]}$ |
| 7 | 1 | $3,3$ |
| 7 | Odd and at least 3 | $5,5,2^{[(u-3)/2]}$ |

Each row is readily checked. Pairs of twos contribute zero. In each row allowing repeated twos, each additional 2 increases the internal contribution by exactly 2. Finally append $(p-m)/d$ copies of numerator $d$. If we also require at most four distinct positive values, $d=5$ needs separate treatment. See [joint optimization of the number of distinct positive values and the largest coordinate](simultaneous-constraints.md).

**Why can the largest coordinate never be less than $\sqrt d$?** For primes $5,7$ apply the integral product condition again. If $d=6$ and all numerators are below 6, a product is integral only when numerator 3 is paired with 2 or 4. Let $P$ be the sum of the numerators equal to 3 and $Q$ the sum of the others. Scale the two groups by $e^t,e^{-t}$, respectively. Integer products stay unchanged. For sufficiently small $|t|$ the floors of all other products also stay unchanged. Thus $Pe^t+Qe^{-t}$ is minimized at $t=0$, giving $P=Q=p/2$. There are therefore $p/6$ copies of numerator 3, and each pair of corresponding entries has a product with fractional part $1/2$. Hence

```math
\frac p6\left(\frac p6-1\right)\frac12
\le T^2-2M
<\frac{8p}{6}.
```

On the right take $T=p/\sqrt6$ and use $M>H_6(p-1)\ge(p-1)(p-7)/12$. The inequality implies $p<102$. Moreover, there are at least $p/8$ even numerators and the product of any two corresponding entries has fractional part at least $1/3$. Including the sum of the squares of the entries gives

```math
T^2-2M\ge
\frac{5p}{12}+\frac12\frac p6\left(\frac p6-1\right)
+\frac13\frac p8\left(\frac p8-1\right).
```

The right side uses the respective lower bounds $3P/6,2Q/6$ for the sums of squares of the entries with odd and even numerators. Combining with the preceding strict upper bound gives $p<55$. But $M\ge381$ implies $p^2\ge12M$, hence $p>67$, a contradiction.

## Why does $b(M)$ first attain $\sqrt7$ at $`M=193\,162`$?

At $T=p/\sqrt7$ the largest $\Phi$ among zero-offset representatives is $H_7(p)+1+[7\mid p]$. For each $8\le p<1648$ the program below finds a standard vector with strictly smaller sum and $\Phi$ at least as large. For $p\le7$ this upper bound is at most 2, already covered by the classification of small targets.

At $p=1648$ compare all standard vectors satisfying $T<1648/\sqrt7$. In the order $d=1,2,3,5,6,7$, the maxima of $\Phi$ are

```math
193131,\quad193160,\quad193142,\quad193071,\quad193040,\quad192935.
```

Except for $d=2$, even increasing $\Phi$ by 3 through a positive offset cannot reach $`193\,162`$. For $d=2$ the total numerator 880 is even. The remainder $1648\sqrt{2/7}-880$ lies strictly between the positive offsets $17\sqrt{10}/5-10$ and $6\sqrt{10}-18$, so $\Phi$ increases by at most 1. Thus for $T<1648/\sqrt7$ the maximum of $\Phi$ is $`193\,161`$. At $T=1648/\sqrt7$ we attain $H_7(1648)+1=193171$, which determines the entire plateau.

~~~python
from math import isqrt

def H(d,p):
    n,r=divmod(p,d)
    return d*n*(n-1)//2+n*r

def cheaper(p,d):
    return H(d,isqrt((p*p*d-1)//7))

for p in range(8,1648):
    assert H(7,p)+1+(p%7==0) <= max(cheaper(p,d) for d in (1,2,3,5,6))
print([cheaper(1648,d) for d in (1,2,3,5,6,7)])
~~~

## Constructing an exact optimizer directly

The `--minmax` option of the [minimum sum program](../../lab/math_ai/theory/prices.py) constructs a vector in the order described above. Each triple $(j,d,n)$ denotes $n$ copies of $j/\sqrt d$. Run the following command from the project root to check four examples at once.

~~~powershell
python -B -X utf8 lab/math_ai/theory/prices.py 31 213 58324 193162 --minmax
~~~

For $1\le M\le381$ we compare the criterion above against every exact optimizer for each target, covering 1,454 optimizers in all. We compare squared largest coordinates to avoid floating-point errors.

~~~python
import sys
sys.path.insert(0,'lab/math_ai/theory')
from fractions import Fraction
from prices import peak_witness
import verify_unrestricted as V
cnt=0
agg={}
for R in V.prove():
    for q in R["solutions"]:
        if 'q' in q:
            z=max(map(Fraction,q['q']))**2/R['d']
        else:
            z=max(Fraction(i*i,j)for i,j in q['parts'])
        m=q['score']
        agg[m]=min(z,agg.get(m,z))
        cnt+=1
for m,z in agg.items():
    assert z==max(Fraction(j*j,d) for j,d,n in peak_witness(m)),(m,z,peak_witness(m))
print(len(agg),cnt)
~~~

[Structure of optimizers](positive-coordinate-values.md) · [Unified minimum sum formula](../01-minimum-sum/minimum-sum-formula.md)
