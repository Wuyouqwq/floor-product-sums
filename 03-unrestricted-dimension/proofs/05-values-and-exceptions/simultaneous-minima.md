# Counting targets that attain both the fewest distinct positive values and the fewest exceptions

Consider only targets $M$ admitting an exact optimizer, a vector satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Ignore permutations and zeros. Let $D(M)$ be the minimum number of distinct positive values among the exact optimizers. Remove all occurrences of a mode from each optimizer and let $E(M)$ be the minimum number of remaining entries. Let $S(X)$ count targets in $1\le M\le X$ for which a single optimizer attains both minima. Write $S_e(X)$ for the count among these with $E(M)=e$.

**Theorem.** There are constants $`C_2^*,C_3^*`$ such that
```math
 S_e(X)\sim C_e^*\frac X{\sqrt{\log X}}\quad(e=2,3),\qquad
 S(X)\sim (C_2^*+C_3^*)\frac X{\sqrt{\log X}} .
```

| Case | Strict lower bound for the leading coefficient | Strict upper bound |
|---|---:|---:|
| Minimum of 2 exceptions | 1.36583 | 1.36620 |
| Minimum of 3 exceptions | 1.59434 | 1.59465 |
| Total | 2.96018 | 2.96084 |

Target [39](../../../reader.html#score/39) admits an exact optimizer with exactly two distinct positive values, but all such optimizers have at least three exceptions. Reducing the number of exceptions to 2 requires exactly three distinct positive values. Such a target does not contribute to $S(X)$. In the [terminology of minimal points](tradeoffs-between-values-and-exceptions.md), $S(X)$ is precisely the count $N_1(X)$ of targets with a single minimal point.

### Comparing two conditional proportions

Let $\mathcal F_C$ be the set of targets admitting an exact optimizer with at most three distinct positive values and at most $C$ exceptions. Its cardinality in $1\le M\le X$ is the quantity $F_C(X)$ in [Coverage with at most three distinct positive values](three-values-coverage-increments.md). In each set below sample uniformly from targets at most $X$ and then let $X\to\infty$.

| Set of targets sampled | Limiting proportion attaining both minima |
|---|---:|
| $\mathcal F_2$, at most two exceptions | 47.302% to 47.316% |
| $\mathcal F_3\setminus \mathcal F_2$, a minimum of three exceptions under the restriction on distinct values | 47.322% to 47.332% |
| $\mathcal F_3$, both sets combined | 47.313% to 47.324% |

**Both of the first two percentages round to 47.3% at one decimal place, yet the second is strictly larger.** The denominators have leading coefficients $A_2$ and $A_3-A_2$, respectively, and the numerators have coefficients $`C_2^*,C_3^*`$, respectively. For the combined set the denominator has coefficient $A_3\approx6.256552$. If we sample uniformly among all integers $1\le M\le X$, the theorem shows that the probability of attaining both minima tends to zero.

## 1. Exact formulas

We use the plateau length integrals from the [count for two exceptions](minimum-two-exceptions.md). Write $`\mathcal D=\{2,3,5,6,7\}`$, $`\mathcal D^+=\{1\}\cup\mathcal D`$ and $a_d=(\sqrt d-1)/2,\ c=\sqrt2-1/2$, and put
```math
 J_d(x)=\sqrt d\int_{\max(x,a_d)}^c
 \prod_{e\in\mathcal D^+\setminus\{d\}}[1-\sqrt e(z-a_e)]_0^1\,dz.
```
The brackets denote truncation to $[0,1]$. Set the integral to zero when the lower limit is at least the upper limit. Abbreviate $J_d=J_d(0)$ and $`J_*=J_1(1/2)`$. Also put
```math
 \mathcal P_1=\{p\text{ prime}:p\equiv3\bmod4\},\qquad
 \mathcal P_2=\{p\text{ prime}:p\bmod8\in\{5,7\}\},\qquad
 \mathcal P_0=\varnothing .
```
For $t=1,2$ the leading constants for the quadratic forms $x^2+t y^2$ are given by
```math
 K_1^2=\tfrac12\prod_{p\in\mathcal P_1}(1-p^{-2})^{-1},\qquad
 K_2^2=\tfrac1{\sqrt2}\prod_{p\in\mathcal P_2}(1-p^{-2})^{-1}.
```
These are two special cases of [formula (3) for coverage with at most three distinct positive values](three-values-coverage-increments.md). Here $L(1,\chi_{-4})=\pi/4$ and $`L(1,\chi_{-8})=\int_0^1(1+x^2)/(1+x^4)\,dx=\pi/(2\sqrt2)`$.

We need just seven probabilities of avoiding divisibility. For $t=0,1,2$ take independent prime exponents $Z_p$ with
```math
 \Pr_t(Z_p\ge a)=p^{-a}
 \begin{cases}
  1+1/p,&p\in\mathcal P_t,\\[0pt]
  1,&p\notin\mathcal P_t
 \end{cases}
 \qquad(a\ge1).
 \tag{1}
```
We say that $q$ divides this random number when $Z_p\ge v_p(q)$ for every prime. Define
```math
\begin{aligned}
 U_t&=\Pr_t\left(\text{there is no }b\ge3\text{ for which }\binom b2\text{ divides the number}\right),\\[0pt]
 V_t&=\Pr_t\left(\text{there is no odd }b\ge3\text{ for which }b(b-2)\text{ divides the number}\right).
\end{aligned}
```
Define $V'_2$ by modifying only the law of $Z_5$ in $V_2$, setting it to 1 with probability $1/25$ and to 0 otherwise, still independently of the other primes. Note that $V_t$ uses only odd $b$. The probability for ordinary integers of avoiding all the moduli $b(b-2)$ is $7V_0/8$, since every modulus for even $b\ge4$ is divisible by 8 and $b=4$ already gives 8.

| $d$ | $g_{d,1}$ | $g_{d,2}$ |
|---:|---:|---:|
|2|$5/4$|$1$|
|3|$112/27$|$40/9$|
|5|$136/25$|$1296/125$|
|6|$247/54$|$85/18$|
|7|$2976/343$|$4544/343$|

Using the rational numbers $g_{d,t}$ in the table, we obtain
```math
\boxed{\begin{aligned}
 C_2^*&=\sqrt2 K_1\left[\sum_{d\in\mathcal D}J_d g_{d,1}
       +J_*\left(\tfrac74 U_1V_0+\tfrac{31}{10}U_0V_1\right)\right],\\[0pt]
 C_3^*&=\sqrt2 K_2\left[\sum_{d\in\mathcal D}J_d g_{d,2}
       +J_*\left(\tfrac74 U_2V_0+U_0(V_2+\tfrac12 V'_2)\right)\right].
\end{aligned}}\tag{2}
```
Together the two columns for noninteger plateaus contribute approximately $2.78617$. The remaining contribution comes from the large-deficit part of integer plateaus.

## 2. When to exclude targets admitting optimizers with at most two distinct positive values

The set $\mathcal F_2$ consists exactly of targets with $E\le2$, since two exceptions and a mode give at most three distinct positive values. Thus every target in $\mathcal F_3\setminus\mathcal F_2$ has $E=3$. In either set, if $D=3$ the optimizer attaining the minimum number of exceptions above also attains the minimum number of distinct positive values. If $D\le2$, we must check whether $E$ can be attained with that smaller number of distinct values.

By the [classification by number of distinct positive values](../../04-structure/minimum-number-of-distinct-values.md) and the [coverage result for three exceptions](../../04-structure/simultaneous-constraints.md), there are only $O(\sqrt X)$ targets up to $X$ with $D>3$ or $E>3$. Requiring a single optimizer with at most two distinct positive values and at most three exceptions gives only $O(X^{3/4})$ targets in all, by the estimate for one exceptional value in [Section 1 of the coverage count with at most three distinct positive values](three-values-coverage-increments.md). This includes $E\le1$. Thus for the leading term we need only take $\mathcal F_2$ and $\mathcal F_3\setminus \mathcal F_2$ and remove all targets with $D\le2$ from each.

Write $\sqrt d$ for the main value and $p/\sqrt d$ for the minimum sum, with $p=dn+j$ and $h=d\binom n2+nj-M$. Use the grouping from the coverage count with at most three distinct positive values. The two exceptional values have multiplicities $1,t$, where $t=1$ corresponds to $\mathcal F_2$ and $t=2$ to the newly covered cases with three exceptions. If the numerator residues are $r,s\bmod d$, then
```math
\begin{aligned}
 &r+ts\equiv j\pmod d,\quad
 T_0=(1+t)d^2-4j(d-j)-8\{t(rs\bmod d)+(t-1)(s^2\bmod d)\},\\[0pt]
 &m=8dh+T_0=x^2+t y^2,\qquad
 (x,y)\equiv(2r-d,2s-d)\pmod{2d}.
\end{aligned}\tag{3}
```
First take the union of the rows for each $(d,j,T_0,t)$. Intersections between different shifts, different $t$ or the two main values on integer plateaus are all $o(X/\sqrt{\log X})$ and remain so under further restrictions.

We repeatedly use the local measure formula in [Section 3 of the coverage count with at most three distinct positive values](three-values-coverage-increments.md). To impose any fixed congruence condition on the deficit in a group, simply write it as a congruence on $m$ and add it to the corresponding local sets. We may enlarge the fixed modulus in (6) of that proof directly. At a newly introduced odd prime all values are allowed in the split case. In the inert case the exponent of the prime in $m$ must be even, a condition of density $p/(p+1)$. Thus the proportion satisfying the new restriction is its local conditional probability under these conditions. The exceptional sets for direction and integral representation were already of lower order and remain so for subsets. We treat only fixed moduli at first and remove the truncation in Section 5.

## 3. Exclusions on noninteger plateaus

By the [criterion and count for at most two distinct positive values](../../04-structure/minimum-number-of-distinct-values.md), for $d\in\mathcal D$, apart from $O(X^{7/8})$ targets, we need only remove those with $j=0$ and $d\mid h$. Thus for groups with $j=0$ impose the extra condition
```math
 m\equiv T_0\pmod{8d^2}.
```

The table gives the local multiplier for each group. Each list of $T_0$ values is paired in order with the corresponding multipliers. Sum the multipliers in one cell and multiply by $2/d^2$ to obtain the weight to subtract from the [original table in Section 2 of the coverage count with at most three distinct positive values](three-values-coverage-increments.md). This factor is $16d$ times the reciprocal of the modulus $8d^2$ times the proportion $1/d$ of the residue class $j=0$.

|$d$|$T_0$ for $t=1$|Multiplier|$T_0$ for $t=2$|Multiplier|
|---:|---|---|---|---|
|2|$8,0$|$1,1/2$|$12,4$|$1,1$|
|3|$18,2$|$1,4/3$|$27,3$|$1,1$|
|5|$50,18,42$|$1,1,1$|$75,11,19$|$1,6/5,6/5$|
|6|$72,32,56,48$|$1,2/3,0,0$|$108,84,12,36$|$1,0,1,1$|
|7|$98,50,74,58$|$1,8/7,8/7,8/7$|$147,83,59,19$|$1,8/7,8/7,8/7$|

The following rules allow a hand calculation. Every $d$ in the table is squarefree. Use $r\equiv-ts\bmod d$ to enumerate $s$. Rows giving the same $T_0$ have identical conditions in the following tests.

- For an odd prime $\ell\mid d$, if $\ell\nmid s$ one partial derivative is a unit, so the entire residue class lifts. The multiplier is $1+1/\ell$ in the inert case and 1 in the split case. If $\ell\mid s$, both coordinates are divisible by $\ell$. We then need $\ell^2\mid T_0$ or the multiplier is zero. If this holds, dividing out $\ell^2$ removes all coordinate restrictions. The inert density cancels the local correction exactly and the multiplier is 1.
- For odd $d$ both coordinates are odd and $m\equiv1+t\bmod8$. Setting $y=1$ gives a representation at 2. For even $d$ divide (3) by 4. The parities of $x/2,y/2$ are $r-1,s-1\bmod2$, respectively, and $m/4\equiv T_0/4\bmod8$. If a coordinate is odd, check modulo 8 with these parities. In every admissible case in the table we can fix the second coordinate at 0 or 1 and lift the first by an odd square root. If both coordinates are even we necessarily have $t=1$ and require $16\mid T_0$. After division by 16 the right-hand side varies uniformly in a fixed parity class. The proportion representable at 2 as a sum of two squares is $1/2$, since the odd part must be $1\bmod4$.

Subtracting these weights gives the $g_{d,t}$ of Section 1.

## 4. The two main values on integer plateaus

Write $k$ for the integer minimum sum, take $h=\binom k2-M$ relative to main value 1 and put $L=2h-k$. If $L\le0$, at most two distinct positive values suffice. Thus for both main values we need only the integral $`J_*`$ for the large-deficit part of the plateau. When $L>0$ first omit targets admitting an optimizer with at most two distinct positive values and a nonintegral half-integer entry. This removes $O(X^{7/8})$ targets in all. For the remaining targets the criterion for an exact optimizer with at most two distinct positive values reduces to
```math
 \binom b2\mid h\quad\text{or}\quad b(b-2)\mid L\qquad(b\ge3).
 \tag{4}
```

Fix any modulus for the truncated tests. For main value 1 the representation condition depends only on $h$, and given the residue of $h$ the residue of $L$ is uniform. For main value 2 it depends only on $L$, and given the residue of $L$ the residue of $h$ is uniform. More precisely, in the first case group plateaus by $k\bmod q$ and use $L=2h-k$. In the second first fix the parity of $k$, then group plateaus by $k\bmod2q$ and use $h=(k+L)/2$. In both cases the residue classes of the minimum sum share the total length of the large-deficit parts equally, by applying the joint equidistribution proof in [Section 5 of the count for two exceptions](minimum-two-exceptions.md) along fixed arithmetic progressions. On each plateau subtract the counts for the quadratic form with congruences at the two endpoints of the interval. Both endpoints are $O(\sqrt X)$. Control the lower-order error uniformly for sufficiently large endpoints. Small endpoints give only a bounded error per plateau. Converting to $\sqrt{\log X}$ as in the original proof gives the same factor $\sqrt2$ in (2).

### 1. Main value 1

Here $m=8h+1+t$ and the condition at 2 holds automatically. If $p\in\mathcal P_t$, then $p\nmid1+t$. When $p^a\mid h$, the number $m$ is already a unit, so it passes the inert test automatically. Relative to the total local density $p/(p+1)$, the divisibility probability gains precisely the factor $1+1/p$, as in (1). Thus the proportions avoiding the two sides of (4) are $U_t$ and $7V_0/8$, respectively. The original weight of 2 leaves $\tfrac74U_tV_0$.

### 2. Main value 2

Now $d=4$. Write $\delta=k\bmod2$. The deficit in (3) becomes $h_4=h-\lfloor k/2\rfloor$, so
```math
 j=2\delta,\qquad m=32h_4+T_0=16L+A,\qquad A=T_0+16\delta .
```
Enumerating $r+ts\equiv j\bmod4$ gives the table below. After combining the two parity classes, the original weight of each group equals 2 times the measure of its allowed set at 2. Indeed, $16d=64$, the change from $m=16L+A$ to $L$ divides by 16, and averaging over the parity of $k$ divides by another 2.

|$t$|$A$|Condition on $L$ at 2|Original weight|Proportion also avoiding $8\mid L$|
|---:|---:|---|---:|---:|
|1|32|The odd part of $L+2$ is $1\bmod4$|1|$3/4$|
|1|8|$L$ even|1|$3/4$|
|1|24|$L$ odd|1|1|
|2|48|The odd part of $L+3$ is $1,3\bmod8$|1|$3/4$|
|2|8|$L\equiv0\bmod4$|$1/2$|$1/2$|
|2|40|$L\equiv3\bmod4$|$1/2$|1|

For $A=16(1+t)$ take the rows where $x,y$ are both multiples of 4. Dividing by 16 gives $L+1+t=X^2+tY^2$, with the two parity classes distinguished exactly by the parity of $L$ and no further restrictions on the coordinates. The odd part of a sum of two squares must be $1\bmod4$, and the odd part of $X^2+2Y^2$ must be $1,3\bmod8$. Necessity follows from parity and reduction modulo 8. For sufficiency first represent the admissible odd integers. For sums of two squares take $Y=0$ or $2$, and for the latter form take $Y=0$ or $1$, making the required value of $X^2$ congruent to $1\bmod8$. Then multiply by elements of norm 2 to restore the powers of 2. In both rows $8\mid L$ automatically satisfies the respective condition. In the other two rows for $t=1$ both coordinates are odd after division by 2, so the resulting right-hand side $4L+A/4$ must be $2\bmod8$. Conversely, fix one coordinate at $\pm1$ and choose the sign of the other odd square root to select its class modulo 4. In the other two rows for $t=2$ we have $x=4X,\ y=2Y$ with $Y$ odd and $X$ even and odd for $A=8,40$, respectively. Thus
```math
 2L+A/8=2X^2+Y^2.
```
Checking modulo 8 gives the conditions in the table. Conversely, take $X=0,1$ respectively and then an odd square root.

At odd inert primes not dividing $A$, still use (1) for the divisibility probabilities of $L$. There are just two exceptions, 3 for $t=1,A=24$ and 5 for $t=2,A=40$. Both satisfy $p\parallel A$. Conditional on $p\mid L$, the quotient $m/p$ is uniform and the probability that $v_p(m)$ is even is $1/(p+1)$. Under $p^2\mid L$ we have $v_p(m)=1$. Thus after conditioning on admissibility,
```math
 \Pr(p\mid L)=1/p^2,\qquad \Pr(p^2\mid L)=0 .
```
For 3, since $b=3$ already forbids $3\mid L$, replace the corresponding factor of $V_1$ from $5/9$ by $8/9$, giving $8V_1/5$. For 5 we obtain exactly $V'_2$. Thus the first three rows sum to $(3/4+3/4+8/5)V_1=31V_1/10$ and the last three to $(3/4+1/4)V_2+V'_2/2$. Multiplying by $U_0$ for the other variable $h$ gives the second contribution in (2).


## 5. Restoring the infinitely many divisibility tests

In (4) test only $3\le b\le B$, with $B\ge4$. For fixed $B$ Section 4 already gives the corresponding leading term. We must show that targets slipping through these tests remain negligible on the scale $X/\sqrt{\log X}$. Estimating divisibility alone would lose a factor of $\sqrt{\log X}$, so we retain the quadratic form condition as well.

Take $Y$ to be a sufficiently large constant times $\sqrt X$ so that $1\le k,h,L\le Y$. Each group requires
```math
 m=\alpha y+\beta,\qquad
 v_p(m)\text{ even}\quad(p\in\mathcal P_t),
```
where $y=h$ or $L$ and $\alpha,\beta$ are fixed positive integers. There are only $O(Y/\sqrt{\log Y})$ values of $y$ satisfying this condition, by the total-count bound for inert prime exponents in [Section 3 of the coverage count with at most three distinct positive values](three-values-coverage-increments.md).

Let $q$ denote an omitted modulus $\binom b2$ or $b(b-2)$. We need only consider $q\le Y$. If $q$ must divide the other variable in $h,L$, then for fixed $y$ each positive multiple taken by that other variable determines at most one integer $k$. This gives $O(Y^2/(q\sqrt{\log Y}))$ targets. If $q\mid y$ and $q>\sqrt Y$ use the crude bound $Y^2/q$. This requires $b\gg Y^{1/4}$, so all these large moduli contribute $O(Y^{7/4})$ in total.

It remains to handle $q\mid y,\ q\le\sqrt Y$. Write $y=qr$ with $1\le r\le R=Y/q$. For
```math
 p\in\mathcal P_t,\qquad p\le R^{1/16},\qquad p\nmid\alpha q,
```
there are exactly $p-1$ residues modulo $p^2$ for which $p$ divides $\alpha qr+\beta$ to exponent exactly one. Forbid these residues and write $\eta_p=(p-1)/p^2$ for their proportion. By the [short sieve in Section 3 of the count for two exceptions](minimum-two-exceptions.md) the number of surviving $r$ satisfies
```math
 \#\{r\text{ surviving the sieve}\}\ll R\left(\sum_{d\le R^{1/4}}
      \prod_{p\mid d}\frac{\eta_p}{1-\eta_p}\right)^{-1},
```
where $d$ runs through squarefree products of the indicated primes, including 1. The short sieve uses only the proportions of the forbidden sets, so the implied constant is independent of $q$.

Removing the bound on $d$ makes the sum in parentheses equal to $\prod_p(1-\eta_p)^{-1}$. After normalization the expected value of $\log d$ is $\sum_p\eta_p\log p\le(\log R)/16+O(1)$, so restoring the bound retains at least half the weight. Before excluding $p\mid\alpha q$ the product is $\asymp\sqrt{\log R}$ by the prime number theorem for fixed modulus 4 or 8 and partial summation. Excluding those primes costs at most the factor
```math
 \prod_{p\mid\alpha q}(1-1/p)^{-1}
 \ll_\alpha\prod_{p\mid q}(1+1/p)
 \le\sum_{d\mid q}1/d\le1+\log q .
```
The first inequality uses $\prod_p(1-p^{-2})^{-1}<\infty$. Since $R\ge\sqrt Y$, multiplying by at most $Y$ plateaus gives a total of
```math
 \ll\frac{Y^2(1+\log q)}{q\sqrt{\log Y}} .
```

Both types of moduli are comparable to $b^2$. Summing gives the following bound for the total number of missed targets,
```math
 \ll \frac X{\sqrt{\log X}}\,\frac{1+\log B}{B}+X^{7/8}.
 \tag{5}
```
First letting $X\to\infty$ and then $B\to\infty$ proves (2). In the probability model (1), including the variant $V'_2$, every divisibility event also has probability at most $(1+\log q)/q$. For computing the constants we give a sharper tail bound below.

## 6. Recomputing the bounds

The following program takes $B=400,\ N=300000,\ Q=10^{18}$. It uses rational numbers for all final comparisons and converts to floating point only to print decimals.

1. For $b\le B$ first remove prohibited moduli that are multiples of others. Choose a remaining prime $p$ and let $M$ be its highest exponent among the moduli. Branch on $\min(Z_p,M)=i$. Discard moduli requiring a higher exponent than $i$ and cancel all factors of $p$ from the others. If 1 occurs among the prohibited moduli no integer is admissible. If the list is empty every integer is admissible. The branch probabilities have common denominator $p^{M+1}$. After each weighted average round down to a multiple of $1/Q$. Each step along a path eliminates a prime at most $B$. Thus the errors accumulate through weighted averaging over the levels to at most $B/Q$.
2. For $B<b\le N$, if $q_b$ is already a multiple of a prohibited modulus with $b\le20$, make no further deduction. All remaining moduli are coprime to 3, and the divisibility probabilities at 2 have their ordinary values. Write $c_b=b-1$ or $b-2$ for the two families of moduli, respectively, and put $f(n)=n\prod_{p\mid n,\ p\ge5}(1+1/p)$. Each divisibility probability is at most $f(b)f(c_b)/(q_b b c_b)$. Round each bound up to a multiple of $1/Q$ before summing. For $b>N$ use
   $`\displaystyle \sum_{b>N}\frac{1+2\log b}{b^2}\le\frac{3+2\log N}{N}.`$
   Multiply by $2(1+1/N)$ and $1+2/(N-1)$, respectively, and use $\log N<13$ to obtain the bounds $59/N$ and $30/N$. In all, the maximum deduction for each member of the $U$ family is $0.001507$, and for each member of the $V$ family it is $0.000510$.
3. First truncate the product for $K_t$ at $p\le N$. Each downward rounding error is amplified by a factor at most $\prod_{n\ge2}(1-n^{-2})^{-1}=2$, so the error in the finite product is at most $2N/Q$. All subsequent factors together have product at most $(N+1)/N$. Round square roots down to multiples of $1/Q$ using integer square roots, adding $1/Q$ when needed for an upper bound.
4. Approximate the radicals in the plateau length integrals from below in the same way, then integrate the piecewise polynomials exactly. In the code $d=4$ stands for $`J_*`$. Each endpoint of an integral moves by at most $1/Q$ under the approximation. On $[0,1]$ each truncated factor changes by at most $3/Q$, so a product of at most five factors changes by at most $15/Q$. Including the outside coefficient, the absolute error in each integral is less than $100/Q$.

In the order $U_0,U_1,U_2$ and $V_0,V_1,V_2,V'_2$, the finitely truncated probabilities to nine decimal places are approximately
```math
 (0.556526334,\ 0.459990720,\ 0.538998747),\qquad
 (0.637320823,\ 0.528302795,\ 0.629547192,\ 0.652672903).
```
These values have yet to be adjusted for the tails. The program first prints the interval endpoints for $`C_2^*,C_3^*`$ and their sum. It then uses the weight table for coverage with at most three distinct positive values to compute the three proportions below.

~~~python
from functools import lru_cache
from math import isqrt
from fractions import Fraction as F
Q=10**18
U=((0,0),(1,0),(2,0))
V=U+((2,5),)
def inert(t,p):
    return t==1 and p%4==3 or t==2 and p%8 in (5,7)
def f(b,Uflag):
    return b*(b-1)//2 if Uflag else b*(b-2)
def shrink(s):
    a=[]
    for t in sorted(set(s)):
        if all(t%b for b in a):a.append(t)
    return tuple(a)
def weights(B,laws):
    @lru_cache(None)
    def calc(s):
        if not s:return (Q,)*len(laws)
        if s[0]==1:return (0,)*len(laws)
        p=next((v for v in (2,3,5,7,11,13,17,19,23,29,31,37,41) if any(t%v==0 for t in s)),0)
        if not p:p=next((v for v in range(2,isqrt(s[0])+1) if s[0]%v==0),s[0])
        a=[]
        for t in s:
            e=0
            while not t%p:e+=1;t//=p
            a.append((e,t))
        M=max(a)[0]
        children=[calc(shrink(t for e,t in a if e<=i))for i in range(M+1)]
        P=p**(M+1)
        ret=[]
        for i,(t,r)in enumerate(laws):
            b=[P]
            for e in range(1,M+1):
                num=(int(e==1) if p==r else p+inert(t,p))
                b.append(num*p**(M-e))
            b.append(0)
            ret.append(sum((b[j]-b[j+1])*w[i]for j,w in enumerate(children))//P)
        return tuple(ret)
    ans=calc(shrink(f(b,laws==U)for b in range(3,B+1,1 if laws==U else 2)))
    calc.cache_clear()
    return [F(x,Q)for x in ans]

B=400
N=300000
prime=bytearray([1])*(N+1)
for p in range(2,isqrt(N)+1):
    if prime[p]:prime[p*p::p]=bytes((N-p*p)//p+1)
primes=[p for p in range(2,N+1)if prime[p]]
num=list(range(N+1))
for p in primes:
    if p<5:continue
    for j in range(p,N+1,p):num[j]=num[j]//p*(p+1)
def penalty(tri):
    skip=shrink(f(i,tri)for i in range(3,21,1 if tri else 2))
    cost=0
    for b in range(B+1,N+1):
        if not tri and b%2==0:continue
        q=f(b,tri)
        if any(q%v==0 for v in skip):continue
        c=b-1 if tri else b-2
        cost+=Q*num[b]*num[c]//(q*b*c)+1
    return F(cost,Q)+F(59 if tri else 30,N)
def root(x):
    y=F(x)
    return F(isqrt(y.numerator*Q*Q//y.denominator),Q)
s={d:root(d) for d in range(1,8)}
def K(t):
    P=Q
    for p in primes:
        if inert(t,p):P=P*p*p//(p*p-1)
    a=F(P,Q)
    b=F(P+2*N,Q)*F(N+1,N)
    if t==1:a,b=a/2,b/2
    else:a,b=a/(s[2]+F(1,Q)),b/s[2]
    return root(a),root(b)+F(1,Q)
D=(2,3,5,6,7)
def J(d):
    a={e:(s[e]-1)/2 for e in range(1,8)}
    c=s[2]-F(1,2)
    g=d if d!=4 else 1
    cuts=sorted({a[d],c}|{a[e]for e in D if a[e]>a[d]})
    tot=F()
    for l,r in zip(cuts,cuts[1:]):
        P=[F(1)]
        for e in (1,)+D:
            if e==g or a[e]>l:continue
            u=1+s[e]*(a[e]-l)
            assert 0<=1+s[e]*(a[e]-r)<=u<=1
            P=[x*u-y*s[e]for x,y in zip(P+[0],[0]+P)]
        tot+=sum(x*(r-l)**(i+1)/(i+1)for i,x in enumerate(P))
    return s[g]*tot
W={2:(F(5,4),1),3:(F(112,27),F(40,9)),5:(F(136,25),F(1296,125)),
   6:(F(247,54),F(85,18)),7:(F(2976,343),F(4544,343))}
def bounds(laws):
    v=weights(B,laws)
    delta=penalty(laws==U)
    print([round(float(x),9)for x in v],float(delta))
    return [x-delta for x in v],[x+F(B,Q) for x in v]
u,v=bounds(U),bounds(V)
K1,K2=K(1),K(2)
def constants(i):
    u0,u1,u2=u[i];v0,v1,v2,z=v[i]
    J0=lambda d:J(d)+(2*i-1)*F(100,Q)
    r=s[2]+F(i,Q)
    A=sum(J0(d)*W[d][0]for d in D)+J0(4)*(F(7,4)*u1*v0+F(31,10)*u0*v1)
    B2=sum(J0(d)*W[d][1]for d in D)+J0(4)*(F(7,4)*u2*v0+u0*(v2+z/2))
    return r*K1[i]*A,r*K2[i]*B2
low=constants(0)
high=constants(1)
for a,b in zip(low+(sum(low),),high+(sum(high),)):
    print(float(a),float(b))
assert F(136583,100000)<low[0]<high[0]<F(136620,100000)
assert F(159434,100000)<low[1]<high[1]<F(159465,100000)
assert F(296018,100000)<sum(low)<sum(high)<F(296084,100000)

# Proportions attaining both minima in the two sets separately and then in their union.
Y={1:(2,2),2:(2,2),3:(F(14,3),F(44,9)),4:(3,2),
   5:(F(142,25),F(266,25)),6:(F(14,3),F(44,9)),7:(F(62,7),F(94,7))}
def rates(i):
    J0=lambda d:J(d)+(2*i-1)*F(100,Q)
    r=s[2]+F(i,Q)
    return tuple(r*K[i]*sum(J0(d)*Y[d][j] for d in Y) for j,K in enumerate((K1,K2)))
a,b=rates(0),rates(1)
for x,y,m,n in zip(low+(sum(low),),high+(sum(high),),a+(sum(a),),b+(sum(b),)):
    print(float(m),float(n),float(x/n),float(y/m))
assert F(47302,100000)<low[0]/b[0]<high[0]/a[0]<F(47316,100000)
assert F(47322,100000)<low[1]/b[1]<high[1]/a[1]<F(47332,100000)
assert F(47313,100000)<sum(low)/sum(b)<sum(high)/sum(a)<F(47324,100000)
~~~
