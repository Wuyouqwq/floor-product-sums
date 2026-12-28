# The gap from a triangular partition number to the next attainable count is at most 12

The [Pell conditions](when-five-is-not-enough.md) restrict the indices where the next attainable count could be more than five steps away. Even if we skip the count $P(h)+5$, [eighteen steps suffice](neighbors-of-a-standard-pair.md).

Let $N(M)$ count the exact optimizers with $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. Write $`\mathcal A=\{N(M):M\ge1\}`$ and let $P(h)$ count unordered partitions of $h$ into any number of parts from $1,3,6,10,\ldots$, with $P(0)=1$. By the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md) each $P(h)$ occurs at infinitely many targets. Define the distance from $P(h)$ to the next larger attainable count by
```math
g_+(h)=\min\{a\ge1:P(h)+a\in\mathcal A\}.
```

**Theorem 1. The upward gap.** For every integer $h\ge0$,
```math
\boxed{\mathcal A\cap\{P(h)+a:a\in\{2,3,5,8,12\}\}\ne\varnothing.}
```
Thus $g_+(h)\le12$. For $h\ge6$, checking just six candidate integers against the minimum sums for their respective targets guarantees that at least one of five candidate offsets works. **The nearest larger attainable count need not come from these five offsets.** For example, $P(6)=4$ and the target [68](../../../reader.html#score/68) has five exact optimizers, so $g_+(6)=1$. Section 4 shows that 12 is already optimal for constructions on integer plateaus with the deficit $h$ fixed. The best uniform upper bound on $g_+$ when all targets are allowed remains unknown.

**Theorem 2. Typical gaps on both sides.** For any fixed $\epsilon>0$, apart from at most $O_\epsilon(H^{7/9+\epsilon})$ exceptions among $1\le h\le H$, both of the following hold.

1. The $\lfloor P(h)e^{-(\log h)^2}\rfloor$ consecutive integers immediately preceding $P(h)$ all lie outside $\mathcal A$. This length tends to infinity.
2. The value of $g_+(h)$ is 2, 3 or 5. Among $1\le h\le H$, the number of occurrences of each case equals the corresponding proportion in the table times $H$, with error $O_\epsilon(H^{7/9+\epsilon})$ in each case.

| $g_+(h)$ | Approximate proportion |
|---:|---:|
| 2 | 0.4498542217 |
| 3 | 0.2278778426 |
| 5 | 0.3222679356 |

The [sparsity of attainable counts](sparsity-of-attainable-counts.md#part-one-basic-estimates-and-two-sampling-schemes) already guarantees arbitrarily long runs of missing values. Theorem 2 locates such gaps. For almost every $h$ there is a long gap just below $P(h)$, whereas the nearest larger attainable value is at most 5 away. The [examples with counts 97, 1,059 and 1,722](../../02-counts-and-inverse-questions/two-targets-with-97-exact-optimizers.md) illustrate the difference between the two sides.

## 1. Six candidate integers

For $h\ge6$ take $k=2h+z$ and choose a target lying $h$ below the triangular number $\binom k2$, that is,
```math
M_z=\binom{k}{2}-h,\qquad 2M_z=k^2-2k+z.
```
Retain only candidates with $k\ge12$ and $g(M_z)=k$. By the [count correction on integer plateaus](counts-that-occur-twice.md) we then have $N(M_z)=P(h)+Q(-z)$.

| $z$ | 1 | $-1$ | 0 | $-2$ | $-4$ | $-5$ |
|---:|---:|---:|---:|---:|---:|---:|
| $Q(-z)$ | 2 | 3 | 5 | 5 | 8 | 12 |

Both $z=0,-2$ give correction 5, which explains [how the same deficit can give the same count twice](counts-that-occur-twice.md). The correction for $z=-3$ is 11 and is unnecessary for the upper bound. We prove below that at least one of the six candidates satisfies $g(M_z)=k$. For $h<6$ we use directly the fact that every integer from 1 through 53 is an attainable count.

## 2. Testing candidate minimum sums with two square roots

First suppose $h\ge1510$, so all the values of $k$ above exceed 3000. The vector of $k$ ones satisfies $\Phi(x)\ge M_z$. We need only exclude vectors satisfying both $T(x)<k$ and $\Phi(x)\ge M_z$. For $e=2,3$ write
```math
 a_e=\sqrt e-e/2,\qquad x_e=\{2h\sqrt e\},\qquad
 y_e=\{k\sqrt e\}=\{x_e+z\sqrt e\}.
```
Take $\eta=1/200$. A sufficient condition is
```math
 y_e>a_e+\eta\quad(e=2,3). \tag{1}
```
where for $z=1$ we may relax the condition at $e=2$ to $y_2>a_2$.

**Proof.** For a vector of class $e$ with sum less than $k$, put $p=\lfloor k\sqrt e\rfloor$ and $j=p\bmod e$. By the [error bound of 3 for simple vectors](../../01-minimum-sum/minimum-sum-formula.md), or directly by the increment table there, its objective is at most $H_e(p)+3$. Here
```math
2H_e(p)=k^2-k\left(\sqrt e+\frac{2y_e}{\sqrt e}\right)
  +y_e+y_e^2/e+j(e-j)/e .
```
Thus when $e=2,3$ satisfy (1) we have $2H_e(p)+6<k^2-2k-5$. Indeed, the extra deduction after the quadratic term is at least $2k\eta/\sqrt3>17$, and the constant term plus 6 is less than 9. For $e=5,6,7$ the term $\sqrt e-2$ alone suffices. In the integer class the numerator is at most $k-1$ and the objective at most $\binom{k-1}2+3$, still below the target. The exceptional case $M=213$ lies outside the range under consideration.

It remains to justify the separate relaxation. If $a_2<y_2\le a_2+\eta$, every positive offset in the class with denominator √2 at numerator $p$ makes the sum at least $k$. At numerator $p$ the maximum objective under the sum restriction is $H_2(p)$. At any smaller numerator even adding 3 to the reference value gives an upper bound less than $H_2(p)$. Let $t=k-1,\ u=p-1=\lfloor t\sqrt2\rfloor$. Then
```math
2H_2(p)=\lfloor u^2/2\rfloor \lt t^2,\qquad
2M_z=t^2-1+z. \tag{2}
```
For $z=1$ we have $H_2(p)<M_z$, so the relaxed condition still suffices.

## 3. Partitioning the ranges of two fractional parts

Write six digits in the order of the table in Section 1. A 1 in position $i$ means that the $i$-th choice of $z$ passes the test for this row. As $x_e$ increases from 0 to 1, the digits can change only at
```math
\{-z\sqrt e\},\quad\{a_e+\eta_{e,z}-z\sqrt e\}
```
where $\eta_{2,1}=0$ and all other margins equal $\eta$. Splitting at these endpoints in increasing order gives the following strings in succession.

~~~text
Square root of 2
110001 110000 110010 110110 100110 101110
101111 001111 001101 001001 011001
Square root of 3
110101 110111 111111 011111 011011 111011
111010 111110 101110 101111 101101 111101
~~~

The rational bounds $1.41421356<\sqrt2<1.41421357$ and $1.73205080<\sqrt3<1.73205081$ suffice to order the endpoints. Each endpoint is an integer multiple of a square root plus a rational number, so coincident endpoints can be merged directly. The actual $x_e$ cannot be an endpoint because $2h+z$ and $2h+z-1$ are both positive.

Choose any one string from each row. **Some position always has a 1 in both strings.** A shorter check uses only the first four digits. The only pairs without a common 1 are
```math
(1001,0110),\qquad(0010,1101).
```
In the first pair both fifth digits are 1, and in the second pair both sixth digits are 1. For the small range $6\le h<1510$ use the code in Section 6 directly. This proves Theorem 1.

## 4. First examples where all four initial candidates fail

In this section fix $h$ and consider only integer plateaus. When none of the first four candidates satisfies $g(M_z)=k$, the positive offset cannot be 2, 3 or 5. Only the two pairs above are then possible.

- In the first pair $x_2$ lies in $(a_2,a_2+\eta)$, and $z=0$ has passed the test for √3. Only the class with denominator √2 in (2) can still give $g(M_z)<k$.
- In the second pair $x_2$ lies in $(2a_2,2a_2+\eta)$, and $z=-1$ has passed the test for √3. Again only (2) can still give $g(M_z)<k$.

Put $D=2t^2-u^2$. The condition for $g(M_z)<k$ is now $\lceil D/2\rceil\le1-z$. In the first pair only $D=1,2$ are possible. In the second pair $t=2h-2$ is even and $1\le D\le4$, leaving only 4 modulo 8.

All solutions of these three equations with nonnegative $u$ and positive $t$ are obtained by starting respectively from $(1,1),(0,1),(2,2)$ and iterating
```math
 (u,t)\longmapsto(3u+4t,2u+3t).
```
One reverse step gives $(3u-4t,3t-2u)$, whose second coordinate is positive. If $3u\ge4t$ then the second coordinate decreases. If $3u<4t$ then $2t^2<9D$, and direct substitution leaves only the three starting points.

Thus it suffices to check three exponentially growing sequences term by term. Up to $10^{26}$ each sequence has only 30 candidates above $1510$. The table gives the first examples obtained by testing positive offsets in increasing order when all four initial candidates fail.

| First $h$ | Offset 8 | Offset 11 | Offset 12 |
|---:|:---:|:---:|:---:|
| 1,311,738,122 | No | Yes | Yes |
| 2,584,123,765,442 | Yes | No | No |
| 15,646,814,150,613,670,132,332,870 | No | No | Yes |

In the first row, when $z=-1$ we have $`u=3\,710\,155\,682,\ t=2\,623\,476\,242`$ and exactly $2t^2-u^2=4$. The lattice with denominator √2 then contains a vector with sum strictly less than $k$ and objective still equal to $M_z$. The first row also shows that the smallest feasible offset can be 11 while 12 remains available among the five offsets of Section 1.

In the last row 12 is the smallest positive offset obtainable **on integer plateaus at the fixed deficit $h$**. For $L<-1$ we have $Q(L)=0$, and all positive offsets for $-1\le L\le5$ have been checked. By the [complete description of increases and decreases in the correction](../02-counts-on-a-plateau/the-only-repeated-correction.md), $Q(L)\ge Q(6)=17$ when $L\ge6$. Other deficits or noninteger plateaus may still yield closer counts, so this does not establish $g_+(h)=12$ in the last row.

## 5. Distribution of the gap to the next attainable count

By (1) of the [simultaneous exclusion theorem](counts-that-occur-twice.md), except for the stated number of indices $h$, throughout $0<|a|\le P(h)e^{-(\log h)^2}$ every occurrence of $P(h)+a$ must come from the integer plateau construction in Section 1, allowing arbitrary $L=-z\ge-1$. All corrections are positive, so no negative offset is attainable. Positive corrections at most 5 come only from the first four candidates.

For the limiting proportions we can remove the margin $\eta$ in Section 2. Outside critical strips of width $O(1/h)$, passing both tests is equivalent to $g(M_z)=k$. By the [rectangle count in Section 4 of the same proof](counts-that-occur-twice.md), the count in any fixed rectangle equals its area times $H$ plus $O(H^{3/4}\log(2H))$. The total contribution of the critical strips lies within this error as well.

For ease of verification we give the **exact breakpoints** for the two coordinates. Let $a=a_2,\ b=a_3$. The digits are ordered by $z=1,-1,0,-2$.

| Coordinate | Ordered breakpoints including both endpoints | Successive strings |
|---|---|---|
| $x_2$ | $0,3a-1,a,1-a,2a,1$ | 1100, 1101, 1011, 0011, 0110 |
| $x_3$ | $0,b,1/2-b,2b,1/2,3b,1/2+b,1/2+2b,1$ | 1101, 1111, 0111, 0110, 1110, 1111, 1011, 1111 |

Choose an interval from each row, multiply their lengths, and classify the product by the **first common 1**. The first position corresponds to adding 2, the second to adding 3, and the third and fourth to adding 5. Every pair of strings from the two rows has a common 1.

Alternatively reuse the [area where both candidates are minimum sums](counts-that-occur-twice.md). Write $p=(1-a)(1-b)$ and $\rho=a(1-2b)$. The first two candidates $2h+1,2h-1$ each pass the test on a region of area $p$. Like $2h,2h-2$ in that proof, they differ by 2. Only a fixed translation in both fractional coordinates is involved, so the area where both pass remains $\rho$. Thus
```math
\Pr(g_+=2)\to p,\qquad
\Pr(g_+=3)\to p-\rho,\qquad
\Pr(g_+=5)\to 1-2p+\rho ,
```
Here $h$ is chosen uniformly from $1,\ldots,H$. The third area represents failure of both initial candidates. By the table above at least one of the last two candidates then passes. Combining this with the bound on exceptions proves Theorem 2. This area also happens to equal the limiting proportion for which $P(h)+5$ cannot occur, although the two events are mutually exclusive. For instance, at $h=71$ we have $g_+(71)=5$ and the count [1,727](../../../reader.html#inverse/1727) occurs twice.

## 6. Verifying the first examples

Run the following in the [lab](../../../lab/README.md) directory. We need only compute the minimum sum $g(M)$, without evaluating the enormous $P(h)$ or storing a long table.

~~~python
from math_ai.theory.prices import query,grid

def good(h,z):
    k=2*h+z
    return k>=12 and grid(query(k*(k-1)//2-h)[2])==(1,k)

first=(1,-1,0,-2)
for h in range(6,1510):
    assert any(good(h,z) for z in first)
records={}
for D,u,t,z in [(1,1,1,0),(2,0,1,0),(4,2,2,-1)]:
    n=0
    while True:
        h=(t+1-z)//2
        if h>10**26:break
        assert 2*t*t-u*u==D and 2*h+z==t+1
        if h>=1510:
            n+=1
            if not any(good(h,s) for s in first):
                flags=tuple(int(good(h,s)) for s in (-4,-3,-5))
                records[flags]=min(h,records.get(flags,h))
        u,t=3*u+4*t,2*u+3*t
    assert n==30
print(sorted(records.items(),key=lambda p:p[1]))
assert records=={(0,1,1):1311738122,(1,0,0):2584123765442,
                 (0,0,1):15646814150613670132332870}
~~~
