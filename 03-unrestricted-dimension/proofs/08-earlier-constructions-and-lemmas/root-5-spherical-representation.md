# Spherical representations and effective lower bounds for three entries on the lattice with denominator √5

We use the notation of [Minimizing exceptions with at most four distinct positive values](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md). Let $E_j(s)$ count unordered triples of integer numerators, all at least 3 and prime to 5, with repetitions allowed. Their sum has residue $j$ modulo 5 and their loss is $s$.

For an integer $h\ge0$ put $s_j=h+[j=2\text{ or }3]$. Two spheres whose squared radii differ by 8 yield simultaneous estimates for the five counts $E_j(s_j)$. We obtain two results.

1. **An explicit lower bound for the combined count holds for every $h$.** Write $U=40h+11$. Then
   $`\displaystyle \sum_{j=0}^4 E_j(s_j)\ge \max\left(2,\frac{U^{55/112}}{432000(1+\log(U+8))^3}\right).`$
   All logarithms here are natural.
2. **The asymptotic result for each count can be made effective.** There exists a computable constant $K$ such that simultaneously for every $j$,
   $`\displaystyle E_j(s_j)\ge \frac{U^{55/112}}{2\cdot10^9(1+\log(U+8))^3} -K(U+8)^{53/112}.\tag{1}`$
   This gives a computable threshold, avoiding the unknown exceptional field in Siegel's lower bound. We have not evaluated the individual constants in the cusp form estimates.

**How do the two bounds apply?** The first estimates the sum over all five columns. The second guarantees a solution in each column only for sufficiently large arguments. For instance, at $h=0$ the only sorted positive odd triples on the two spheres in the table below are $(1,1,3)$ and $(1,3,3)$. They fall in the columns for residues 0 and 1, respectively, so $E_4(0)=0$.

With arbitrary positive numerators we can take $(4,5,5)$ directly for residue 4 and deficit 0. In this usual three-entry problem, [residues 1 and 4](../07-three-and-four-term-constructions/root-5-residues-1-and-4.md) and [residues 2 and 3](../07-three-and-four-term-constructions/root-5-residues-2-and-3.md) have been settled for every nonnegative deficit. Coverage of every deficit for [residue 0](../07-three-and-four-term-constructions/root-5-residue-0-three-term-test.md) remains open.

To check only the two-square rotation used in the [three-entry construction for four denominators](../05-values-and-exceptions/three-exceptional-values-and-denominator-7.md), read the first two paragraphs of “A lower bound for usable points on the two spheres” below. Termination of the rotation is independent of the subsequent class number estimates.

## Residue table

Put $t_i=2b_i-5$. For solutions to $\sum t_i^2=N$ take the three positive roots and sort $t_i\bmod5$. Consider only solutions with all three residues nonzero.

| $N$ | $j=0$ | $j=1$ | $j=2$ | $j=3$ | $j=4$ |
|---|---|---|---|---|---|
| $U$ | 113, 244 | 124 | 112 | 344 | 134 |
| $U+8$ | 122, 334 | 133 | 234 | 123 | 224 |
| Actual loss | $h$ | $h$ | $h+1$ | $h+1$ | $h$ |

Both numbers are 3 modulo 8, so all three roots are odd and $b_i=(t_i+5)/2$ are positive integers. Thus $b_i\ge3$. In the individual asymptotic estimates we may further require $b_i>5$.

Put $r_i=3t_i\bmod5$ and $j=\sum r_i\bmod5$. The loss $s$ of the numerators $b_i$ satisfies
```math
N=40s+75-4j(5-j)-8\sum_{i \lt k}(r_i r_k\bmod 5).
```
Substitution gives the table. Conversely, for $N\bmod5=1,4$ the triples without a zero residue must be permutations of $(\pm1,\pm1,\pm2)$ or $(\pm2,\pm2,\pm1)$, respectively. The table lists them all.

## A lower bound for usable points on the two spheres

Let $R(N)$ count all ordered signed three-square representations and let $B(N)$ count those with no coordinate divisible by 5. Every other representation has exactly two coordinates $y,z$ divisible by 5. Let $y$ be the one with smaller index. While both are divisible by 5, repeat the following operation.
```math
(y,z)\longmapsto ((3y-4z)/5,(4y+3z)/5).
```
The operation preserves integrality and the sum of squares. In the Gaussian integers it multiplies $y+iz$ by $(2+i)/(2-i)$, consuming one Gaussian prime factor $2-i$ at each step. Both coordinates are odd, so $y+iz\ne0$. Thus there are at most $\log_5 N$ steps. On exit $5\mid y^2+z^2$, so neither coordinate is divisible by 5.

The final point, chosen pair of coordinates and number of steps determine the starting point by reversal. Hence
```math
R(N)\le(1+3\lfloor\log_5N\rfloor)B(N)\le2(1+\log N)B(N).\tag{2}
```
Legendre's three-square theorem ensures that both spheres are nonempty. Taking absolute values and sorting converts the $B(N)$ points into unordered positive triples, each arising from at most 48 points. The spheres are disjoint, so there are at least two triples in all. **Any of the five columns is allowed here. Consult the table again after taking absolute values.**

**Suppose only that the loss must equal $h$, allowing any of the four nonzero residues.** Take instead $N=40h+35$. The three-square theorem still applies. If all coordinates are divisible by 5, rotate the first two as above until they are no longer both divisible by 5. Since the sum of squares vanishes modulo 5, the sorted residues after taking positive roots must be among 034, 013, 024 and 012. Substitution in the loss formula gives $j=1,2,3,4$, respectively, with loss exactly $h$ in each case. This gives an elementary construction for at least one nonzero residue at each $h$. One numerator here is divisible by 5. If it equals 5, simply delete it. This construction is excluded from $E_j$.

## At least one of the two class number bounds is effective

Write $N=Df^2$ with $D$ squarefree. Then $D\equiv3\bmod8$ and $-D$ is the fundamental discriminant of an imaginary quadratic field. By [Gauss's three-square formula](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_30) and Dirichlet's class number formula, the number of primitive representations of $n\equiv3\bmod8$ is
```math
R^*(n)=\frac{24}{\pi}\sqrt n\,L(1,\chi_{-n}),
\qquad \chi_{-n}(\cdot)=\left(\frac{-n}{\cdot}\right).
```
This includes $n=3$, for which direct substitution gives 8. Expanding $`R(N)=\sum_{e\mid f}R^*(De^2)`$ gives
```math
R(N)\ge \frac{24}{\pi}\sqrt N\,L(1,\chi_{-D}).
```
since the additional factor for $p^a\parallel f$ is
```math
p^{-a}+(1-\chi_{-D}(p)/p)(1+p^{-1}+\cdots+p^{1-a})\ge1.
```

The numbers $U,U+8$ are coprime and neither is a square, so their imaginary quadratic fields are distinct. Take $\epsilon=1/112$ in [Louboutin 2007, Theorem 1](https://www.impan.pl/shop/en/publication/transaction/download/product/86863#page=2). There is at most one exceptional field, so at least one sphere satisfies
```math
L(1,\chi_{-D})\ge\frac{D^{-1/112}}{276\cdot112(\log D)^2}.
```
Combining (2) with $24/(2\pi\cdot276\cdot112)>1/9000$ gives the following bound on that sphere.
```math
B(N)\ \ge\ \frac{N^{55/112}}{9000(1+\log N)^3}.\tag{3}
```
Dividing by 48 proves the combined lower bound stated at the outset.

## Ensuring positive signs

Choose a sphere satisfying (3). Fix a column and take an ordered residue vector $\nu$ from the table. Each of the $B(N)$ signed points can be permuted and have its signs changed to realize this fixed residue vector. Thus the count of signed points satisfying $t\equiv\nu\bmod5$ obeys $R_\nu(N)\ge B(N)/48$. We now treat positivity separately, without taking absolute values of roots with prescribed residues.

Put
```math
u=\frac{t_1+t_2+t_3}{\sqrt{3N}},\qquad
P(u)=\left(u-\frac9{11}\right)\left(\frac{1+u}2\right)^{10}.
```
If any coordinate is nonpositive, then $u\le\sqrt{2/3}<9/11$. Thus $P$ minorizes the indicator of the positive octant. Its spherical average is exactly
```math
\frac12\int_{-1}^1P(u)\,du=\frac1{726}.
```
Expand $P$ in Legendre polynomials as $P=\sum_{\ell=0}^{11}a_\ell L_\ell$. Here $a_0=1/726$, and the remaining terms require only finitely many fixed spherical harmonic sums.

For $1\le\ell\le11$ we have
```math
\left|\sum_{\substack{|t|^2=N\\t\equiv\nu\bmod5}}L_\ell(u)\right|
\le K_\ell N^{53/112}.\tag{4}
```
We explain the source of the constants. Take $q(x)=25|x|^2$ with shift $\nu/5$ and level 100. The theta series weighted by the corresponding homogeneous harmonic polynomial of degree $\ell$ is a cusp form on $\Gamma_1(100)$ of weight $3/2+\ell$. See the [proof of Lemma 3 by Duke and Schulze-Pillot](https://www.math.ucla.edu/~wdduke/preprints/lattice2.pdf#page=4). With weight $|t|^\ell L_\ell(u)$ its coefficient of index $N$ is the sum inside the absolute value on the left of (4) multiplied by $N^{\ell/2}$.

Decompose by characters modulo 100 and apply [Waibel, Theorem 1 and Section 3](https://arxiv.org/pdf/1706.09320#page=2). In that theorem take $k=3+2\ell\ge5$. Since $N$ is coprime to the level, the square part at the bad primes is $v=1$. Bounding the squarefree part by $N$ gives a sum of squared coefficients over an orthonormal basis at most a constant times $N^{k/2-1+3/7+1/56}$. Apply Cauchy–Schwarz, take the square root and divide by $N^{\ell/2}$. The resulting exponent is $13/28+1/112=53/112$.

The required coefficient bounds can be tracked effectively. For weights at least $5/2$, Waibel uses the Petersson formula, finite exponential sum estimates, prime counting and Deligne's bound. Elementary bounds for the divisor function and logarithms suffice for the losses in the exponents. We can also bound the norms of the fixed theta series directly. Form a vector of theta series for all cosets of $5\mathbb Z^3$ in the dual lattice $\frac1{10}\mathbb Z^3$. The modular transformation matrices are unitary. Translation gives diagonal phases, and Poisson summation gives the normalized finite Fourier transform for inversion. In the standard fundamental domain $y\ge\sqrt3/2$, so after multiplication by $y^{(3/2+\ell)/2}$ the norm is bounded above by
```math
\sum_{0\ne t\in\frac1{10}\mathbb Z^3} y^{(3/2+\ell)/2}|t|^\ell e^{-2\pi y|t|^2}
```
as claimed. Factor out $e^{-\pi y|t|^2}$. The remaining factor is at most $10^{3/2}\max_{v\ge0}v^{3/2+\ell}e^{-\pi v^2}$. Both the remaining Gaussian sum and the area of the fundamental domain have direct numerical upper bounds. Thus we need only cusp form estimates of fixed degrees, avoiding approximation constants for the boundary of a spherical cap.

Finally substitute (4) into $P$. There are at least $B(N)/(48\cdot726)-\sum_{\ell=1}^{11}|a_\ell|K_\ell N^{53/112}$ positive points. Divide by 6 to discard ordering and use (3) to obtain (1). To require all $b_i>5$, observe that for sufficiently large $N$, positivity $P(u)>0$ already forces each $t_i/\sqrt N\ge9\sqrt3/11-\sqrt2>0$. For the finitely many smaller $N$ we can enlarge $K$.

## Reproduction

The Python program below checks the residue table and spherical average entry by entry and tests the rotation on small integers. Leave assertions enabled. After the residue classifications for both spheres the final line should read `OK`. The Gaussian integer factorization above guarantees termination of the rotation for every admissible input.

~~~python
from itertools import combinations_with_replacement as C
from collections import defaultdict
from fractions import Fraction as F
from math import comb, gcd, isqrt

labels = defaultdict(list)
for t in C(range(1, 5), 3):
    a = sum(x*x for x in t) % 5
    if a not in (1, 4):
        continue
    r = [3*x % 5 for x in t]
    j = sum(r) % 5
    c = 75 - 4*j*(5-j) - 8*sum(x*y % 5 for i,x in enumerate(r) for y in r[:i])
    n = 11 if a == 1 else 19
    assert c == n - 40*(j in (2, 3))
    labels[n, j].append("".join(map(str,t)))
for n in (11, 19):
    print(n, [labels[n, j] for j in range(5)])
    assert all(labels[n, j] for j in range(5))
assert sum(F(comb(10,i), 2**10)*(F(1,i+2) if i%2 else -F(9,11*(i+1)))
           for i in range(11)) == F(1,726)
for j,t in enumerate(((0,3,4),(0,1,3),(0,2,4),(0,1,2)),1):
    r = [3*x % 5 for x in t]
    assert sum(r)%5 == j
    assert 75 - 4*j*(5-j) - 8*sum(x*y % 5 for i,x in enumerate(r) for y in r[:i]) == 35

def rotate(y,z):
    k = 0
    while y%5==0 and z%5==0:
        y,z = (3*y-4*z)//5, (4*y+3*z)//5
        k += 1
    return y,z,k

for y in range(-301,302,2):
    for z in range(-301,302,2):
        if y%5 or z%5:
            continue
        Y,Z,k = rotate(y,z)
        assert Y*Y+Z*Z == y*y+z*z
        assert Y%5 and Z%5 and 5**k <= y*y+z*z
print("OK")
~~~

[Tradeoffs among the three measures](../../04-structure/simultaneous-constraints.md) · [Minimizing exceptions with at most four distinct positive values](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) · [Four-entry constructions for all denominators](deviations-from-equal-splitting.md)
