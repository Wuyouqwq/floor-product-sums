# Counting exact optimizers with at most three distinct positive values and determining the typical order

Among vectors whose sum of floored pairwise products satisfies $\Phi(x)\ge M$, let $g(M)$ be the minimum coordinate sum $T(x)$. An exact optimizer attains this minimum and has objective value exactly $M$. Up to permutations and zeros, there are $N(M)$ exact optimizers, of which $K_3(M)$ have at most three distinct positive values. There are two possible reasons for $K_3=0$. Either no exact optimizer exists, or every exact optimizer has at least four distinct positive values. If $K_3>0$, remove all occurrences of a most frequent positive value from each qualifying optimizer and let $R_3(M)$ be the minimum number of remaining positive entries.

**A target chosen uniformly from the first $X$ targets has about $0.18197949\sqrt X$ qualifying optimizers on average.** Congruence conditions divide the targets into three classes with different typical growth rates.

| Class | Minimum number of distinct numerators not divisible by the lattice parameter required by the congruences | Limiting proportion of all targets | Typical order of the count | Pointwise estimates for sufficiently large deficit $h$ |
|:---:|:---|---:|---:|:---|
| A | 0, including integer plateaus | 59.033896% | $X^{1/2}$ | $K_3\asymp h$ |
| B | 1 | 28.767953% | $X^{3/8}$ | $K_3\asymp h^{3/4}$ |
| C | 2 | 12.198151% | $X^{1/4}$ | $\sqrt h\ll K_3\ll_\epsilon h^{7/11+\epsilon}$ |

**Typical order** refers to uniform sampling over targets. For every $\delta>0$ and all sufficiently large $X$, at least a proportion $1-\delta$ of each class has counts between two positive constant multiples of the stated order. These constants may depend on $\delta$. Since Class A accounts for more than half the targets, **the median has order $\sqrt X$**. Counting only optimizers with exactly three distinct positive values changes neither the typical orders nor the leading term of the mean.

**Pointwise estimates** use the deficit $h$ as parameter and apply to every target with sufficiently large deficit. In Class C the [square-root lower bound](three-values-square-root-lower-bound.md) holds for every such target, while the [pointwise upper bound](two-nonmultiple-numerators.md) still has a larger exponent. Section 4 gives an elementary alternative proving only the typical lower bound.

For example, [M = 2712,2713,2714](../../../reader.html#score/2713) all have minimum sum $106/\sqrt2$. The deficits are $44,43,42$, respectively, and the classes are A, C, A. The count $K_3$ falls from 56 to 1 and then rises to 68, while the corresponding values of $R_3$ are $2,14,1$.

[Record counts and the next target](three-values-records-and-neighboring-counts.md) · [Changes of class at neighboring targets](../../05-few-distinct-values/ratios-at-adjacent-targets.md) · [Complete list of cases with one optimizer](../../05-few-distinct-values/one-optimizer-with-at-most-three-values.md) · [Proofs of the pointwise estimates and the median](three-values-estimates-and-limit-laws.md) · [Counting targets with few optimizers](fixed-restricted-counts.md)

## 1. Determining the class by congruences

Using the [minimum sum formula](../../01-minimum-sum/minimum-sum-formula.md), write
```math
T=g(M)=p/\sqrt d,\quad d\in\mathcal D=\{1,2,3,5,6,7\},\qquad
p=dn+j,\quad 0\le j \lt d,
```
```math
H_d(p)=d\binom n2+nj,\qquad h=H_d(p)-M.
```
We classify only targets on the standard lattices with $h\ge0$. Integer plateaus belong to Class A. On the other lattices put $s=h\bmod d$. Assign $(j,s)=(0,0)$ to Class A and use the following table to identify Class B among the remaining cases. All unlisted cases belong to Class C. For an entry $b/\sqrt d$, we distinguish numerators $b$ not divisible by $d$. The classification uses the minimum number of distinct such numerators required by the congruences. An individual optimizer may use more.

| $d$ | Criterion for Class B | Numbers of cells in A, B, C |
|---:|:---|:---:|
| 2, 3, 5, 7 | $j\ne0$ | $1,\ d(d-1),\ d-1$ |
| 6 | Any $s$ for $j=1,5$. Even $s$ for $j=2,4$. For $j=0,3$ take $`s\in\{0,2,3,5\}`$, excluding Class A | $1,25,10$ |

**Reading the table on a single plateau.** Each increase of 1 in the target leaves $j$ fixed and decreases $s$ by 1 modulo $d$. For instance, if $d=6,\ j=0$, six consecutive targets starting from $s=0$ have residues $0,5,4,3,2,1$ and classes A, B, C, B, B, C. Recompute $p,d$ when crossing a plateau endpoint.

On the same standard lattice plateau, targets with nonnegative deficits separated by $210=\operatorname{lcm}(2,3,5,6,7)$ must belong to the same class. This least common period guarantees equality of classes only. The counts can vary. See [ratios at targets 210 apart](../../05-few-distinct-values/ratios-at-adjacent-targets.md).

**Why do these two residues suffice?** By the [plateau bound on the remaining numerator sum](../../02-counts-and-inverse-questions/recurring-counts.md) and the [proof for the square root of 2](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), if $d>1$ and the minimum sum is sufficiently large, every optimizer on the lattice contains the main numerator $d$. Once the other numerators are fixed, copies of $d$ fill the remaining sum. Indeed, for $d>2$ the other numerators sum to at most $dh+d(d-1)$. The construction on the square-root-of-2 lattice with coordinate sum strictly below $g(M)$ gives $dh\le(\sqrt{2d}-d/2)p+O(1)$, with the coefficient in parentheses strictly below 1. For $d=2$ the original proof already bounds the remaining numerator sum strictly below $p$.

At most two other distinct numerators remain. Put $T_b=\binom b2$. Each added multiple $d\ell$ with $\ell\ge2$ increases the deficit by $dT_\ell$. If all numerators are multiples of the lattice parameter, necessarily $j=s=0$. If in addition we use $u$ copies of a numerator $b$ not divisible by the lattice parameter, put
```math
q_b=b^2\bmod d,\qquad L_b=b(b-d)-q_b,\qquad
F_b(u)=q_bu^2+L_bu,\qquad Q=2dh-j(d-j).
```
Here $q_b\ge1$ since $d$ is squarefree. With $w$ copies of $d\ell$ the conditions are
```math
ub\equiv j\pmod d,\qquad F_b(u)+2d^2T_\ell w=Q.
\tag{1}
```
Class B requires a numerator with $d\nmid b$ and a positive multiplicity $u$ such that $ub\equiv j\bmod d$ and $F_b(u)\equiv Q\bmod 2d^2$, excluding Class A. Running $b,u$ independently over residues modulo $2d^2$ verifies the table. Section 3 shows that for sufficiently large $h$ every qualifying cell yields many optimizers.

With two numerators $b,c$ not divisible by the lattice parameter, of multiplicities $u,v$, the conditions are
```math
bu+cv\equiv j\pmod d,\qquad
F_b(u)+2(bc\bmod d)uv+F_c(v)=Q .
\tag{2}
```
Both equations follow by expanding the deficit identity in the bound on the remaining numerator sum.

## 2. From one plateau to proportions over all targets

Put
```math
a_d=\frac{\sqrt d-1}{2},\qquad c_*=\sqrt2-\frac12,\qquad
\rho_d(z)=\sqrt d\prod_{e\in\mathcal D\setminus\{d\}}
[1-\sqrt e\,(a_d+z-a_e)]_0^1,\quad 0\le z\le c_*-a_d .
```
The brackets truncate to $[0,1]$. By the [distribution of the minimum sum error](../../../01-bounds/error-distribution.md), the limiting proportion on lattice $d$ with $h/T$ in the infinitesimal interval $dz$ is $`\rho_d(z)\,dz`$. This follows from $g(M)-L(M)=a_d+h/T+O(1/T)$, where $L(M)=(1+\sqrt{1+8M})/2$.

We may simultaneously prescribe the residues of $p,h$ modulo any fixed integer. They are independent and uniform. Indeed, along any arithmetic progression of $p$ the fractional parts for the other five lattices remain jointly uniform, so the linear main term determining the plateau length is unchanged. On each plateau $h$ takes consecutive integer values, and subdivision into residue classes costs only a bounded number of endpoints. We may also restrict $M/X$ to any fixed subinterval by subtracting counts at its endpoints. Thus $M/X$ is an independent uniform variable in the limit.

Write $`J_d(0)=\int\rho_d(z)\,dz`$. Each cell has proportion $J_d(0)/d^2$. Summing over the numbers of cells in Section 1 gives the opening percentages. In each class we can make both $h,T$ comparable to $\sqrt X$ after removing an arbitrarily small proportion of targets.

Positive offsets in the [classification of real optimizers](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) occur at only $O(\sqrt X)$ targets, each with bounded count. By the [lattice count](../../02-counts-and-inverse-questions/recurring-counts.md) negative deficits also have bounded counts. The few optimizers off the square-root-of-2 lattice add just two at a time and occur at only $O(\sqrt X)$ targets. None of these cases affect the conclusions.

## 3. Three growth rates

### Class A. Varying the multiplicities of two multiples of the lattice parameter

For a nonintegral minimum sum, use $u$ copies of $2d$ and $v$ copies of $3d$ with $u+3v=h/d$. This gives $\gg h$ positive integer solutions. For an integer minimum sum $k$ use $u$ copies of 2 and $v$ copies of 3 and fill the rest with ones. The conditions are $u+3v=h$ and $2u+3v<k$, giving $\min(h,k-h)/3+O(1)$ optimizers. Since $`h\le c_*k+O(1)`$ and $`c_*<1`$ this again gives a linear lower bound. The mean in Section 5 gives the corresponding typical upper bound.

### Class B. One nonmultiple and one multiple of the lattice parameter

In any Class B cell choose a qualifying residue pair $b,u\bmod 2d^2$. Take representatives in
```math
1\le b\le \eta h^{1/4},\qquad 1\le u\le\eta h^{1/2}
```
with those residues. For sufficiently small $\eta>0$ we have $F_b(u)<Q$. Taking $\ell=2$ in (1) determines a unique positive integer $w$. Distinct $(b,u)$ give distinct optimizers, so every sufficiently large $h$ gives $\gg h^{3/4}$ optimizers.

### Average upper bounds for Classes B and C

On one plateau sum the counts for $0\le h\le Y$, taking $Y\ge2$. For a numerator not divisible by the lattice parameter,
```math
F_b(u)\ge \tfrac12u^2+\tfrac12b^2u-O(1).
```
The cross terms in (1) and (2) are nonnegative. Hence the number of choices of one such numerator together with its multiplicity is at most
```math
\sum_{u\ll\sqrt Y} O\bigl(\sqrt{Y/u}\bigr)=O(Y^{3/4}).
```
For a multiple of the lattice parameter together with its positive multiplicity there are $O(\sum_{\ell\ge2}Y/T_\ell)=O(Y)$ choices. Each combination specifies at most one target, so on a plateau the total counts in Classes B and C are at most $O(Y^{7/4})$ and $O(Y^{3/2})$, respectively. Take $Y\asymp\sqrt X$ and multiply by the number $O(\sqrt X)$ of plateaus. Markov's inequality gives both typical upper bounds in the table.

Integer plateaus may also admit half-integer optimizers with nonintegral entries. By the [loss formula for half-integers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) these optimizers must contain 2 when the minimum sum is sufficiently large. Take any nonintegral half-integer $b/2$ occurring $u$ times. Since
```math
T^2-2M=\sum x_i^2+2\sum_{i \lt j}\{x_i x_j\}=O(T),
```
and the fractional part of $(b/2)^2$ is $1/4$, we have $u^2+b^2u\ll T$. There are only $O(T^{3/4})$ choices for this value and its multiplicity. The sum of squares allows at most $O(T)$ choices for the other value and its multiplicity. Thus such optimizers contribute at most $O(T^{7/4})$ per plateau and do not affect the leading term of the overall mean.

## 4. A lower bound for Class C using two numerators not divisible by the lattice parameter

We prove a more general result. Fix $d>1$ and $j$. On every such lattice we can use two numerators congruent to 1 modulo $d$. Given $\delta>0$, for sufficiently large $Y$ this construction alone gives $\gg_\delta\sqrt Y$ optimizers for all but at most $\delta Y$ deficits in $Y\le h<2Y$. Intersect the exceptional set with the actual range of deficits on the plateau. The whole interval need not occur on a single plateau.

### Reducing each numerator pair to a quadratic congruence

Put $P(a)=a+d\binom a2$. Choose two numerators $1+da,1+db$ with $0\le a<b$. Use $m=du+j$ copies in total, including $v$ copies of the larger one. Start with $m$ numerators equal to 1 and increase each to its prescribed value. The resulting deficit is
```math
h=\Phi_a(u)+vD,\qquad
\Phi_a(u)=d\binom u2+ju+(du+j)P(a),\qquad D=P(b)-P(a).
\tag{3}
```
Require $1\le v<m$. For a fixed pair of numerators let $N_{a,b}(h)$ count the solutions of (3).

Choose a small constant $\eta>0$ and take $L=\lfloor\eta Y^{1/4}\rfloor$. Let $L\le l,t<2L$ with $l$ odd and put
```math
a=t-(l-1)/2,\qquad b=t+(l+1)/2,\qquad D=l(dt+1).
```
Then $a,b=O(L)$ and $D\asymp L^2$, and distinct $(l,t)$ give distinct numerator pairs. Fix a further constant $z$ greater than $2d$ and keep only pairs for which $D$ has no prime factor at most $z$. This is a condition modulo a fixed integer. By the Chinese remainder theorem the number of retained pairs satisfies $n\sim c_z L^2$, where $c_z>0$.

Since $D$ is odd, $\Phi_a$ modulo $D$ has period $D$. Put
```math
\rho_{a,b}(h)=\#\{u\bmod D:\Phi_a(u)\equiv h\pmod D\}.
```
Each root gives at most one optimizer, since
```math
\Phi_a(u+D)-\Phi_b(u)=dD\bigl(P(a)+(D-1)/2\bigr)>0.
```
For consecutive values of $u$ in the same residue class, the intervals of deficits covered are disjoint. Hence $N_{a,b}\le\rho_{a,b}$.

All averages below are over integers $Y\le h<2Y$. There is one root on average over each complete period, so $\mathbb E\rho_{a,b}=1+O(D/Y)$. The mean number of actual optimizers is also close to 1. Restrict to
```math
Y\le d\binom u2+ju\le 2Y-1-C L^2\sqrt Y
```
as a condition on $u$. For a sufficiently large constant $C$, all choices $1\le v<m$ yield deficits in the desired interval. Since $d\binom u2+ju$ increases by exactly $m$ when $u$ increases by 1, summing $m-1$ over these $u$ gives at least $Y-O(L^2\sqrt Y+\sqrt Y)$. Hence
```math
0\le\mathbb E(\rho_{a,b}-N_{a,b})\ll\eta^2+Y^{-1/2}.
\tag{4}
```

### Joint coverage by many numerator pairs

For two numerator pairs write $D,D'$ for the moduli and $\rho,\rho'$ for the root counts. Put $g=\gcd(D,D')$. Over a common period the mean of $\rho\rho'$ is at most $\tau(g)$, where $\tau$ counts divisors. Indeed, two roots can give the same deficit precisely when their quadratic polynomials agree modulo $g$. Modulo $g$, the element $2d$ is invertible and the leading coefficients agree. Completing the square and applying an invertible linear substitution reduces the condition to $xy\equiv C\bmod g$. The number of solution pairs is at most
```math
\sum_{x\bmod g}\gcd(x,g)\le g\tau(g).
```
Each solution pair modulo $g$ has $(D/g)(D'/g)$ lifts, each corresponding to one deficit modulo $\operatorname{lcm}(D,D')$. Dividing by the common period gives the claimed bound. Over the actual deficit interval, nonnegativity yields
```math
\mathbb E(\rho\rho')\le (1+O(\eta^4))\tau(g),
```
since the common period is at most $DD'\ll L^4$.

Let $r_k$ be the fraction of retained pairs with $k\mid D$. The average of $\tau(g)$ over all ordered pairs of pairs is exactly $\sum_{k\ge1}r_k^2$. Here $r_1=1$, and $r_k=0$ for $2\le k\le z$. For fixed $k>z$ we have
```math
\limsup_{L\to\infty} r_k\le \tau(k)/k .
```
Indeed, if $k$ has a small prime factor the proportion is zero. Otherwise distribute the factors $k=k_1k_2$ between $l$ and $dt+1$. The proportion for each assignment tends to $1/k$ by independence from the earlier small-prime conditions. Uniformly in $k$ we also have $r_k\ll_z\tau(k)/k$. Only $k_1,k_2$ individually bounded by $O(L)$ contribute, and each assignment yields at most $O(L^2/k)$ pairs in the interval. Since $\sum_k\tau(k)^2/k^2<\infty$, truncating first and then passing to the limit gives
```math
\limsup_{L\to\infty}\sum_k r_k^2\le 1+\sum_{k>z}\tau(k)^2/k^2 .
```

Thus $\overline\rho=n^{-1}\sum\rho_{a,b}$ has mean tending to 1, and the limit superior of its variance can be made arbitrarily small by taking $z$ large and then $\eta$ small. Chebyshev's inequality makes the proportion with $\overline\rho<3/4$ less than $\delta/2$. By (4) and Markov's inequality, the proportion with mean loss exceeding $1/4$ can then be made less than $\delta/2$. Each remaining deficit has at least $n/2\gg_\delta\sqrt Y$ optimizers. Both special numerators and their multiplicities are recoverable from the optimizer, so there is no double counting.

Split $h$ into dyadic intervals. Summing their exceptional counts gives at most $O(\delta H)+O_\delta(1)$ exceptions for $1\le h\le H$. Take $H=O(\sqrt X)$ on each plateau and sum over all plateaus. The exceptional proportion can be made arbitrarily small. Combining this with Section 2 proves the typical lower bound for Class C.

## 5. The leading term of the mean count

Write $S_b=b(b-2)$ and put
```math
A=\sum_{2\le b \lt c}\frac1{T_b T_c}=8-4\zeta(2),\qquad
B=\sum_{3\le b \lt c}\frac1{S_b S_c}=\frac58-\frac{\zeta(2)}4 .
```
Both identities follow by subtracting the sum of squared reciprocals from the square of the reciprocal sum and dividing by 2. The reciprocal sums are 2 and $3/4$, respectively.

**Theorem.** With $\rho_d$ as in Section 2, integrating over the respective supports gives
```math
\frac1X\sum_{M\le X}K_3(M)\sim C\sqrt X ,
```
```math
\boxed{\displaystyle
C=\frac{2\sqrt2}{3}\left(
 A\sum_{d\in\mathcal D}\frac1{d^3}\int z\rho_d(z)\,dz
 -\left(\frac34-B\right)\int (2z-1)_+\rho_1(z)\,dz
\right)\approx0.18197948855.}
\tag{5}
```
Here $x_+=\max(x,0)$. The second term corrects for the later portion of an integer plateau.

**Nonintegral plateaus.** By Section 3, optimizers with any numerator not divisible by the lattice parameter number at most $O(T^{7/4})$ per plateau. Thus it suffices to count optimizers using only multiples of the lattice parameter when $j=0,\ d\mid h$. Besides numerator $d$ use $u$ copies of $db$ and $v$ copies of $dc$ with $2\le b<c$. Then
```math
T_bu+T_cv=h/d .
```
Fix $b,c$, denote the right-hand side by $x$ and put $g=\gcd(T_b,T_c)$. The number of positive integer solutions is
```math
\mathbf1_{g\mid x}\frac{xg}{T_bT_c}+O(1).
```
Indeed, for compatible congruences $u$ runs through an arithmetic progression with step $T_c/g$. The proportion in the given $(j,s)$ cell is $1/d^2$. Within that cell, $x$ is uniform modulo $g$. After dividing the count by $T$, the mean contribution from this numerator pair is $z/(d^3 T_bT_c)$, where $z=h/T$.

**For an integer minimum sum $k$, count in two ranges.** Section 3 already bounds the half-integer optimizers with nonintegral entries. Integer optimizers must contain 1 or 2, since if every positive entry were at least 3 we would have $h\ge k$. First count optimizers with exactly three distinct positive values.

- Suppose 1 occurs and the other values are $3\le b<c$. Again $T_bu+T_cv=h$. Since $bu+cv\le h<k$, we can always add a positive number of ones. Averaging over congruences, the contribution after division by $k$ is $(A-1)z$.
- Use $1,2,c$ with $c\ge3$. Let $u$ be the multiplicity of 2 and $v$ that of $c$. Then $u+T_cv=h$ and $2u+cv<k$. Put $L=2h-k$. Positive multiplicities require precisely $L/S_c<v<h/T_c$ and $v>0$. Since $h<k$, the interval has length $h/T_c-L_+/S_c$. Summing over $c$ and dividing by $k$ gives $z-\tfrac34(2z-1)_+$.
- If 1 is absent, take the two values other than 2 to be $3\le b<c$. Now $S_bu+S_cv=L$. When $L>0$, we have $bu+cv\le L<k$ and $bu+cv\equiv L\equiv k\bmod2$, so filling the rest with 2s is automatic. By joint uniformity of $k,h$, the variable $L$ is uniform modulo every fixed integer. The contribution is $B(2z-1)_+$.

**Why can the numerators range without a cutoff in the sum?** For the finite sum truncated at $b,c\le R$ each rounding error above is $O(1)$. On each plateau, counting choices of both multiplicities directly bounds the total involving $c>R$ by
```math
O\left(T^2\sum_{b\ge2}\frac1{b^2}\sum_{c>R}\frac1{c^2}\right)=O(T^2/R).
```
Here we used $T_b\gg b^2$ and, for $b\ge3$, $S_b\gg b^2$. Optimizers with at most two distinct positive values and only multiples of the lattice parameter contribute $O(T)$ per plateau and also have no effect. Sum over plateaus and then let $R$ tend to infinity. The tail makes no contribution to the leading coefficient. Finally, by $T=\sqrt{2M}+O(1)$ and the independence in Section 2, $T/\sqrt X$ contributes the mean factor $`\int_0^1\sqrt{2x}\,dx=2\sqrt2/3`$, proving (5).

In summary, for $M$ chosen uniformly from $1,\ldots,X$, the limiting distribution of $\log(1+K_3(M))/\log X$ has exactly three atoms, with locations and masses given in the opening table. On integer plateaus, the values $1,2,3$ alone already give a number of choices linear in the deficit, enough to produce an overall mean of order $\sqrt X$.

### Reproducing the percentages and the mean

Split each integral between $a_d$ and $`c_*`$ at all $a_e$ and at $1/2$. The integrands have degree at most 6 on each piece, so four-point Gaussian quadrature suffices. The following Python code verifies both the numbers of residue cells in the three classes and the integral constants.

~~~python
from math import sqrt,pi
from itertools import product
D=(1,2,3,5,6,7)
a=lambda d:(sqrt(d)-1)/2
C=sqrt(2)-.5
A=8-4*pi*pi/6
B=5/8-pi*pi/24
P=[0.0]*3
mean=0.0
for d in D:
    E=set()
    m=2*d*d
    for b in range(1,m):
        if b%d==0:continue
        q=b*b%d
        for u in range(m):
            j=b*u%d
            h=(q*u*u+(b*(b-d)-q)*u+j*(d-j))//(2*d)
            E.add((j,h%d))
    E.discard((0,0))
    nums=(1,len(E),d*d-1-len(E))
    print(d,nums)
    pts=sorted({a(e) for e in D if e>=d}|{C,max(a(d),.5)})
    for x,y in zip(pts,pts[1:]):
        for i,j in product([-1,1],repeat=2):
            r=i*sqrt((15+2*j*sqrt(30))/35)
            w=(18-j*sqrt(30))/36
            t=(x+y+(y-x)*r)/2
            den=sqrt(d)
            for e in D:
                if e!=d:den*=max(0,min(1,1-sqrt(e)*(t-a(e))))
            mass=w*(y-x)/2*den
            for k in range(3):P[k]+=mass*nums[k]/(d*d)
            mean+=mass*(A*(t-a(d))/d**3-(.75-B)*max(0,2*t-1)*(d==1))
print(P,mean*2*sqrt(2)/3)
~~~

## 6. Computing the count at a given target

The [counting program](../../../lab/math_ai/theory/three_counts.py) uses three observations. Add `--three` when specifying targets. For example, from the project root run

~~~powershell
python -B -X utf8 lab/math_ai/theory/prices.py 2712 2713 2714 --three
~~~

The outputs are 56, 1 and 68, respectively. The running time depends mainly on the deficit. We explain why the count is exhaustive and free of duplicates.

**First count optimizers using only multiples of the lattice parameter.** On nonintegral plateaus with $j=0$ and $d\mid h$, count partitions of $h/d$ into triangular numbers, using at most two distinct positive triangular numbers. For an integer minimum sum $k$, separate two cases.

- If 1 occurs, partition $h$ into triangular numbers. The other entries must sum to strictly less than $k$ to leave room for at least one 1.
- If 1 is absent, 2 must occur. Otherwise every positive entry $b\ge3$ would give $h=\sum T_b\ge\sum b=k$, contradicting $M>\binom{k-1}2$. Count partitions of $L=2h-k$ into $S_b=b(b-2)$ with $b\ge3$ instead.

Count the empty partition of zero once. For two fixed part sizes $x<y$ solve $xu+yv=t$, cancel the greatest common divisor and count the terms of the resulting arithmetic progression in the allowed interval. An extra restriction arises only when we need to add ones and the smaller numerator is 2. With $c$ the larger numerator, $2u+cv<k$ gives $v>(2h-k)/S_c$.

**Next count optimizers with a numerator not divisible by the lattice parameter.** For $d>1$ fix a numerator $b$ and its multiplicity $v$ with $q_b=b^2\bmod d\ne0$. Put $z=Q-F_b(v)$. Suppose $vb\equiv j\bmod d$ and $z/(2d^2)$ is a nonnegative integer. If the latter is zero we need no further numerator. If it is positive, each positive triangular number dividing it gives one optimizer. This handles the case of just one distinct nonmultiple.

If there is a second numerator $c$ with $q_c\ne0$, write $u$ for its multiplicity and require $v>u$ or $v=u,b<c$ to count each optimizer once. By (2) of Section 1, $u$ must divide $z$. When $z=0$ try every $1\le u\le v$. Otherwise use only divisors of $|z|$. Fix $s=c\bmod d$ and require $us\equiv j-vb\bmod d$. It remains to solve
```math
 c(c-d)=z/u-(u-1)(s^2\bmod d)-2v(bs\bmod d).
```
Take all positive integer roots and check the residues, ordering and $b\ne c$. With $a=1+\lfloor d^2/4\rfloor$ we have $F_c(u)\ge u(u-a)\ge-\lfloor a^2/4\rfloor$. Hence $F_b(v)\le Q+\lfloor a^2/4\rfloor$, and $F_b(v)\ge v(b(b-d)+v-1)$ gives the finite ranges for $v,b$ in the program.

**Integer plateaus also require the half-integer optimizers with nonintegral entries.** Change the denominator to $\sqrt4$, giving main numerator 4, numerator sum $2k$ and $Q=4L$. There must be at least one odd numerator $b$. For two odd numerators or one odd numerator and a multiple of 4, proceed as above. If the other numerator is $c=4l+2$, then $v$ must be positive and even, and
```math
 z=4u(4l^2+v-1)>0 .
```
Try the positive divisors $u$ of $z/4$ and check the square and residue conditions. Here the two numerators have distinct roles, so do not impose $u\le v$.

### Optimizers with three residual values and no main numerator

- For $d=2$, [the main numerator 2 must occur](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md). When $p\ge20$, $4\mid p$ and $M=H_2(p-1)+3$, add two optimizers off the lattice, each with at most two distinct positive values.
- For $d=3,5,6,7$, the [bound on the remaining numerator sum](../../02-counts-and-inverse-questions/recurring-counts.md) already gives $W\le p$ after the main numerator is removed. If equality holds, use $W\le dh+d(d-1)$ and $`M>p^2/(2d)-\sqrt{2/d}\,p+7/4`$ from that proof to obtain
```math
 (1+d/2-\sqrt{2d})p \lt d(d-1)-7d/4+d^2/8 .
```
All four denominators give $p<48$ and hence $M< p^2/(2d)\le47^2/6<381$. Checking [all optimizers for the first 381 targets](../../../04-computations/exact-results-through-381.md) individually shows that only $M=8$ requires an additional optimizer using three residual values. At $M=17,31$ there are also two and one optimizers off the lattice, respectively, all satisfying the restriction.
- For an integer minimum sum $k\ge12$, after removing all 2s from a half-integer optimizer with nonintegral entries, the **sum of the remaining entries** is at most $L+6<(2\sqrt2-2)k+4$. Hence 2 must occur when $k\ge24$. The smaller cases also fall within the first 381 targets. For $12\le k<24$ no extra optimizer with three residual values is needed, and for $k<12$ all exact optimizers satisfy the restriction.
- For positive offsets consult the [table of equality cases at plateau right endpoints](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) directly. Count zero when there is no exact optimizer. Mixed-radical optimizers with main entry $\sqrt3$ have four distinct positive values. Count all other exact optimizers at right endpoints. The exceptional target $M=213$ has just one.

At every build the [handbook generator](../../../lab/docs/build_reader.py) independently filters the 1,454 optimizers for the first 381 targets by the number of distinct positive values and compares the result target by target with the method above.
