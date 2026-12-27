# Counting exact optimizers from the minimum sum $g(M)$

Allow $x$ to have any finite number of nonnegative real coordinates and disregard permutations and zeros. Put $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. First use the [unified formula](../01-minimum-sum/minimum-sum-formula.md) to find the minimum sum $T=g(M)$ subject to $\Phi(x)\ge M$. Then count the exact optimizers, those with $T(x)=g(M)$ and $\Phi(x)=M$. Thus

```math
N(M)=\#\{x:T(x)=T,\ \Phi(x)=M\}.
```

Let $F(T^-)$ and $F(T)$ be the maxima of $\Phi(x)$ under $T(x)<T$ and $T(x)\le T$, respectively. For $M>0$, the targets $m$ satisfying $g(m)=T$ form precisely the plateau $F(T^-)+1,\ldots,F(T)$. Thus **the number of optimizers subject to $\Phi(x)\ge M$ is $\sum_{m=M}^{F(T)}N(m)$**. For example, 214 through 216 form a plateau. We have $N(214)=11$, whereas $\Phi\ge214$ admits $11+11+6=28$ optimizers. If [no exact optimizer exists](../01-minimum-sum/when-exact-optimizers-do-not-exist.md), then $N(M)=0$, but there is still one optimizer for the inequality constraint. For $M=0$ there is only the empty vector.

## Choosing the counting method by the form of the minimum sum

The first row below covers small targets, and the remaining rows apply for $M\ge381$. A lattice means that every coordinate is an integral multiple of the indicated unit. A positive offset means that the minimum sum $(p+\delta)/\sqrt d$ in the [unified formula](../01-minimum-sum/minimum-sum-formula.md) has $\delta>0$.

| Case | How to count exact optimizers |
|---|---|
| $1\le M\le380$ | Consult the [table by target](../../04-computations/exact-results-through-381.md). If counting on the zero-offset lattice, add two solutions for $M=17$ and one for $M=31$. |
| Mixed radicals | One solution for $M=F(T)$ and no exact optimizer for $M<F(T)$ |
| Other positive offsets | The plateau is a singleton. Use the [table of equality cases at right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md). |
| Integer $k$ | On the $1/2$ lattice count integral solutions and those with nonintegral entries separately. |
| $q/\sqrt2$ with integral $q$ | Use the $1/\sqrt2$ lattice. Add two solutions precisely when $q=4n\ge20$ and $M=4n^2-4n+4$. |
| Other zero offsets $p/\sqrt d$ | For $d=3,5,6,7$ and integral $p$, use the recurrence on the $1/\sqrt d$ lattice. |

For a right endpoint alone the [table of equality cases](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) suffices. Other solutions on a plateau can arise by splitting, which can decrease $\Phi$. The table does not exhaust these possibilities. [From real solutions to integer partitions](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) uses $\Phi(x)\ge M>F(T^-)$ to rule out further real solutions. Its proof invokes Lemma 1 below, which depends only on the known minimum sum and local estimates for the main coordinate value $\sqrt2$.

### Hand calculation for $M=17$ with two solutions on the lattice and two off it

We have $g(17)=g(18)=4\sqrt3$. First write $x_i=b_i/\sqrt3$, so $\sum b_i=12$. By the identity in Section 3, $\Phi=17$ is equivalent to

```math
\sum_i b_i(b_i-3)+2\sum_{i \lt j}(b_i b_j\bmod3)=6.
```

Let $a,b$ count the numerators congruent to 1 and 2 modulo 3, respectively, and put $m=a+b$. Lowering all numerators to the smallest positive representatives $1,2,3$ of their residue classes reduces the left-hand side to $m(m-3)+2ab$. Increasing a numerator $u$ by 3 adds $6u$ to the left-hand side. Also $a+2b\equiv0\pmod3$. For $m\ge5$ the initial value already exceeds 6. For $m=4$ only $a=b=2$ is possible, again giving more than 6. The remaining possibilities for $(a,b)$ are $(0,0),(1,1),(3,0),(0,3)$, all with initial value zero. We must raise exactly one 1 to 4, leaving only $(1,1)$ or $(3,0)$. Completing the sum with 3s gives

```math
(4,3,3,2)/\sqrt3,\qquad (4,3,3,1,1)/\sqrt3.
```

The [verification over real vectors for small targets](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) gives exactly two further solutions off the lattice,

```math
(9,4,4,4,3)/\sqrt{12},\qquad (6,4,4,4,3,3)/\sqrt{12}.
```

Thus $N(17)=4$. The hand calculation proves that only the first two solutions lie on the lattice, and we can check $\Phi$ directly for the last two. Excluding any other real vectors requires interval verification and reversing the merges.

### Reproducing the calculation

Paste the following line into PowerShell in the project root. The first four targets should give counts of 4, 2, 6 and 0, respectively. The last target illustrates the two additional solutions discussed below. If results differ, record the target and the first error message.

~~~powershell
python -B -X utf8 lab/math_ai/theory/prices.py 17 31 216 58324 2699452 --count
~~~

In the [counting program](../../lab/math_ai/theory/counts.py), `count` branches according to the form of the minimum sum. For an integral minimum sum, `triangular` and `half_part` count the two types of solution, respectively. The function `sqrt2_count` counts only solutions on the coarse lattice, and `stable` handles the other four units. They use generating functions to accelerate the partition counts in Section 3. Running time depends mainly on the distance from the target to the right endpoint of its plateau. Omit `--count` to obtain just the minimum sum and one representative vector.

Section 1 proves when two solutions must be added to the count on the $\sqrt2$ lattice. Section 2 simplifies the counting conditions for minimum sums that are integers or rational multiples of $\sqrt2$. Section 3 gives the general recurrence and an independent enumeration over real vectors. Section 4 concerns only the growth of record counts and can be read independently.

## 1. The two solutions off the coarse lattice when $g(M)=q/\sqrt2$

Let $q\ge19$ be an integer and $T=q/\sqrt2=g(M)$. Since $`\sqrt2\,T=q`$ and $`\sqrt8\,T=2q`$, the quantities $E_2,E_8$ below are nonnegative integers. The condition $E_2=0$ characterizes the coarse lattice, and $E_8=0$ the fine lattice. Every optimizer satisfies $\Phi\ge M$. Write
```math
t_i=\sqrt2 x_i,\qquad E_j=\sum_i\{\sqrt j\,x_i\},\qquad
H_2(p)=\lfloor(p-1)^2/4\rfloor .
```

The [construction with main coordinate value √2](../proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md) gives a vector of strictly smaller sum at numerator $q-1$. When that numerator is odd, $\Phi$ can exceed the reference value by 2, and when it is even, by 3. Hence
```math
\Phi-H_2(q-1)\ \ge\ M-H_2(q-1)\ \ge
\ \begin{cases}3,&q\text{ even},\\4,&q\text{ odd}.\end{cases} \tag{1}
```

### Lemma 1. The case $E_2=1$ is impossible

Put $b_i=\lfloor t_i\rfloor$, $e_i=t_i-b_i$, $B=\sum b_i=q-1$ and $\Delta=\Phi-H_2(B)$. In applying the [reduction and program for main coordinate value √2](../proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md) we must handle the boundary value 1 separately.

For a merge with $t_i t_j<2$ require $e_i+e_j<1$ first, to preserve $B$. We may still delete an entry with even integer part if deletion does not decrease $\Delta$. If deletion gives $E_2<1$, the parity bounds in the original theorem already contradict (1). Otherwise each step preserves the parity of $B$ and the equality $E_2=1$.

If two entries with product less than 2 remain at the end, their fractional parts sum to exactly 1 and all other entries are integers. One of the two must have integer part 0, since $(1+u)(2-u)>2$ for $0<u<1$. Its product with each remaining integer is at least 2, so all these integers are at least 3. If $n$ of them equal 3, expanding $\Phi$ and retaining only the remainders from pairs of 3s gives
```math
4\Delta\le 1+\sum_i b_i(4-b_i)-n(n-1)
\le 1+4+3n-n(n-1)\le9.
```
This contradicts (1).

In the remaining case all pairwise products are at least 2. The original multiplicity bounds and interval algorithm still apply, as we now verify.

- For each class $h=2,4$ in (1) of the original proof, take the least fractional part $u$. If $u=0$, the respective increments are 0 and $\sum_i\lfloor2e_i\rfloor\le2$, both insufficient, so $u>0$. After replacing $1>E$ by $1\ge E$ in that proof, the expansion still discards a strictly positive term $(n_h-a)u$, so the final upper bounds for $2n_2,6n_4$ remain strict.
- Inequality (2) there remains strict because $\sum e_i^2>0$ and $2\sum_{i<j}e_i e_j<1$. For a pair in the same class the product increases by at most $b_i+1/4$. If $b_i>b_j$, the increase is still strictly less than $b_i$, since equality would require $e_j=1$. Thus the original integer bounds for pair contributions remain unchanged.
- In `branch` in the [original program](../proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md), replace the line containing `spare` by `spare = D-sum(l)` to allow the fractional parts to sum to exactly 1. Change the final loop header to `for k in (3,4):` and retain the original indentation throughout. The two runs should give the following results.

| Required $\Delta\ge k$ | Multiplicity vectors | Interval combinations checked | Integer parts still possible |
|---:|---:|---:|---|
| 3 | 705 | 37,330 | Six 3s |
| 4 | 315 | 13,405 | None |

For even $q$, $B$ is odd, whereas six 3s have even sum. For odd $q$ we need $\Delta\ge4$. Both rows are impossible. This excludes $E_2=1$ without any rationality assumption on the coordinates.

### Lemma 2. All solutions on the $1/\sqrt8$ lattice but off the $1/\sqrt2$ lattice

Suppose $E_8=0$ and $E_2>0$, and write $x_i=a_i/\sqrt8$. Then the $a_i$ are positive integers, $\sum a_i=2q$, and the number $o$ of odd numerators is positive and even. Put $\varepsilon=q\bmod2$. An exact expansion gives
```math
\begin{aligned}
C&=\sum_i a_i(8-a_i)-2\sum_{i \lt j}(a_i a_j\bmod8)\\[0pt]
&=16\Phi-4q^2+16q\\[0pt]
&=16(\Phi-H_2(q-1))+16-4\varepsilon .
\end{aligned}
```
By (1), for even $q$ we have $C\ge64$ and for odd $q$ we have $C\ge76$.

The individual term for each odd numerator is at most 15, and every pair of odd numerators gives a remainder of at least 1, for a combined upper bound of $o(16-o)$. Even numerators greater than 8 have negative individual terms, and 8 does not affect $C$. Each 4 contributes 16 individually and $-8o$ in cross terms with the odd numerators, for a nonpositive net contribution. Let $l$ count the 2s and 6s. Pairs among them have remainder 4 and pairs with odd numerators have remainder at least 2, so their additional contribution is at most $4l(4-l-o)$.

If $o=2$, the total is at most $28+4$. If $o\ge4$, it is at most 64, with equality forcing $o=8$ and all odd numerators equal to 3 or 5. We cannot mix the two since $3\cdot5\bmod8=7$. Every even numerator must be 8.

Thus necessarily $q=4n$ and $M=\Phi=H_2(q-1)+3=4n^2-4n+4$. Given $g(M)=q/\sqrt2$, the two solutions are precisely
```math
\boxed{\quad(3^{[8]},8^{[n-3]})/\sqrt8,\qquad
(5^{[8]},8^{[n-5]})/\sqrt8.\quad}
```
Bracketed superscripts denote multiplicities. Conversely, direct substitution verifies both vectors. This argument classifies the original vectors directly, without merging and then reversing the merges.

**For $q\ge110$ these two lattices contain all solutions.** Use (2) of the [tight-edge estimate](../proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md) with reference value 3. Every coordinate is a rational multiple of $\sqrt2$, since the sum involves just this square class, as explained in Section 3. If neither lattice applies, Lemma 1 gives $E_2\ge2$, and we have $E_8\ge1$, both integers. The tight-edge estimate uses the condition $3\sqrt j-j\le2E_j$ only when the mass of the first type satisfies $r_j>0$. Among $1\le j\le8$, only 2 and 8 can occur and both satisfy the condition. Hence $3T-T^2+2\Phi\le15.1+31(3-\sqrt8)<21$. But (1) makes the left-hand side at least $(3-\sqrt8)T+8>21$, a contradiction.

For $19\le q<110$ we still need the [classification on a plateau](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) or the [real-vector verification for M ≤ 381](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) to exclude solutions outside the fine lattice. Smaller $q$ are also covered by the small-target verification.

For example, take $q=3288$ and $`M=2\,699\,452`$. Among vectors of sum strictly less than $q/\sqrt2$, the row with main coordinate value $\sqrt2$ has maximum objective $`2\,699\,451`$. The largest value among the other five reference vectors is $`2\,699\,433`$, still below $M$ even after adding 3. The minimum-sum formula for the 52 classes of vectors gives $g(M)=1644\sqrt2$. Thus counting only the $1/\sqrt2$ lattice misses two solutions.

## 2. For an integral minimum sum the half-integral count depends on a single loss parameter

Suppose $k=g(M)$ is an integer. First count the integral solutions. Merging $j$ of the $k$ ones into one entry $j$ loses only the internal contribution $\binom j2$ from those $j$ positions. Writing $c_j$ for the multiplicity of $j\ge2$, we count solutions of

```math
\sum_{j\ge2}\binom j2 c_j=\binom k2-M,\qquad \sum_{j\ge2}j c_j\le k.
```

Fill the remainder with ones. The second condition is essential. We now count solutions in which all $2x_i$ are integers but at least one coordinate is nonintegral. Put
```math
L=k(k-2)-2M.
```
Use the following three unordered multisets, with all parameters integral.

- The nonintegral entries are $n+1/2$ with $n\ge0$, numbering $2v\ge2$ in total. Of the values of $n$, the numbers of even and odd ones are $r,s$, respectively.
- The odd integers are $2a+1$ with $a\ge0$, numbering $u$ in total.
- The positive even integers other than 2 are $2b$ with $b\ge2$.

Fill all unlisted positions with 2s. The required condition is exactly
```math
\boxed{\quad
L=v(v-2)+rs+(2v-1)u
+\sum n(n-1)+4\sum a^2+4\sum b(b-1).\quad} \tag{2}
```
This follows by grouping $2x_i$ by residue modulo 4 and expanding $k^2-2M$. For two nonintegral half-integers the fractional part of the product is $1/4$ when their values of $n$ have the same parity and $3/4$ otherwise. For an odd integer paired with a nonintegral entry it is $1/2$, and for all other pairs it is zero.

Let $W$ be the sum of the listed entries. From $n+1/2\le n(n-1)+3/2$, $2a+1\le4a^2+2v-1$ and $2b\le4b(b-1)$ we obtain
```math
W\le L+v(5-v)\le L+6,\qquad W\equiv v+s+u\equiv L\equiv k\pmod2.
```
The $\sqrt2$ reference vector of sum strictly less than $k$ gives $M>H_2(\lceil\sqrt2k\rceil-1)>k^2/2-\sqrt2k$. Since $M,H_2$ are integers, $L<(2\sqrt2-2)k-2$. For $k\ge12$ we have $W<k+2$, and parity yields $W\le k$. Thus **no further check of the remaining sum is needed, and the count depends only on $L$**. For smaller $k$ simply impose $W\le k$ as well.

The right-hand side of (2) is at least $-1$, so $\Phi$ for these vectors is at most $H_4(2k)=\lfloor(k-1)^2/2\rfloor$. For odd $k\ge3$ two solutions attain this value, with either two copies of $1/2$ or two copies of $3/2$ as their nonintegral part. For even $k\ge6$ there are five solutions. They use the pair $1/2,3/2$, two copies of $1/2$ or $3/2$ together with one 1, or four copies of $1/2$ or $3/2$. Fill the rest of each solution with 2s.

For example, take $k=12,M=60$. Integral solutions require a partition of $66-60=6$ into triangular numbers. The partitions $6$, $3+3$, $3+1+1+1$ and six ones can all be completed to the required sum, giving four solutions. Also $60=H_4(24)$, so five solutions have nonintegral entries. Hence $N(60)=9$.

### The remaining sum needs no check on the $1/\sqrt2$ lattice either

Let $g(M)=q/\sqrt2$ and consider only solutions $x_i=b_i/\sqrt2$ with positive integers $b_i$. Write $\ell=H_2(q)-M$, let $o$ count the odd numerators, and put $\varepsilon=q\bmod 2$. Then
```math
\ell=H_2(o)+\sum_i H_2(b_i),\qquad
4\ell=\sum_i b_i(b_i-2)+o(o-1)+\varepsilon .
```
Enumerate $o\equiv q\bmod2$ and the multiplicities of all $b_i\ge3$. Require the sum of the multiplicities of odd numerators to be at most $o$, then add 1s to reach exactly $o$ odd numerators. The sum of the numerators other than 2 satisfies
```math
W\le 2\ell+\frac{3o-o(o-1)-\varepsilon}{2}\le2\ell+2.
```
Indeed, for $b\ne2$ we have $2b\le b(b-2)+3[b\text{ odd}]$. Also $M>H_2(q-1)$, so $2\ell+2\le2\lfloor(q-1)/2\rfloor<q$ and we can always complete the sum with 2s. This extends the partition formula near triangular numbers to the entire $\sqrt2$ lattice. Lemma 2 specifies when to add two further solutions.

The following verification requires only integer inputs satisfying $M>H_2(q-1)$. The array's count of odd numerators already includes the 1s, so column zero starts at 1 in every row.

~~~python
from math import isqrt

def sqrt2_grid_count(q, M):
    def H(j):
        return (j-1)**2//4
    L = H(q)-M
    if L < 0:
        return 0
    B = 2*isqrt(L)+3
    # First allow any number of 1s. The odd count in row o includes them.
    D = [[1]+[0]*L for _ in range(B+1)]
    for j in range(3,B+1):
        v = H(j)
        for o in range(j%2,B+1):
            for h in range(v,L+1):
                D[o][h] += D[o-j%2][h-v]
    return sum(D[o][L-H(o)] for o in range(q%2,B+1,2) if H(o)<=L)

print(sqrt2_grid_count(3288,2699452))
~~~

The program finds $`744\,980\,657\,110\,283\,812`$ solutions on the lattice. By Lemma 2 and the exclusion argument following it, we must add exactly two solutions. Thus
```math
N(2\,699\,452)=744\,980\,657\,110\,283\,814 .
```

## 3. Counting for arbitrary targets

We give a recurrence for any fixed lattice, followed by a finite enumeration independent of the lattice classification. Either method can check small examples on its own. For $d=3,5,6,7$, [Counts recurring on different plateaus](recurring-counts.md) shows that once all numerators equal to $d$ are deleted, the sum of the remaining numerators automatically satisfies the upper bound. Hence one need only track the residue of the numerator sum and the difference between the reference value and the target.

### An integer recurrence on a fixed lattice

Write $x_i=b_i/\sqrt d$ with positive integers $b_i$ and put $p=T\sqrt d$. If $p$ is nonintegral, this lattice has no solutions. Put $D=p^2-2dM$. Expansion gives
```math
\sum b_i=p,\qquad \sum b_i^2+2\sum_{i \lt j}(b_i b_j\bmod d)=D .
```
If $D<0$ there is no solution. Otherwise the only possible numerators are $1\le b\le\lfloor\sqrt D\rfloor$. The following recurrence allows repeated numerators and parameters that are not squarefree, such as $d=4,8$.

Let $`Z=\{a:0\le a<d,\ d\mid a^2\}`$. The product of any two members of $Z$ is divisible by $d$, as is clear from the prime exponents. Process the candidate numerators in order, putting those with residues outside $Z$ first. The state $(u,V,(n_a)_{a\notin Z})$ records the numerator sum, the current value of the second expression above and the multiplicities of the residues we need to retain. Initially the all-zero state has count 1 and all other counts are zero.

When processing numerator $b$, update in place in increasing order of $u$. Add the count of each state to that of
```math
u'=u+b,\quad V'=V+b^2+2\sum_{a\notin Z}n_a(ab\bmod d),
\quad n'_a=n_a+[a=b\bmod d].
```
Skip the update if $u'>p$ or $V'>D$. Retain the original state. Increasing order allows repeated use of the same numerator. Multiplicities in $Z$ need not be stored since all subsequent numerators pair with them without remainder losses. Finally sum the counts of the states with $u=p,V=D$. Each multiset has a unique insertion order and is counted exactly once.

We have $V\ge n_a^2$ for $a\notin Z$. For $d\le9$ at most six multiplicities must be stored, and the next section gives $`D<d\sqrt8\,T`$. A direct array implementation therefore needs at most $O(T^5)$ integer states and $O(T^{11/2})$ integer additions. One may store only the states actually reached. Counts from different lattices cannot simply be added. For example, the $1/\sqrt8$ lattice contains the $1/\sqrt2$ lattice. Count once on the fine lattice, or add only the two solutions of Lemma 2 to the coarse count.

### Finite enumeration without assuming a lattice

For $M=0$ the empty vector is the unique solution. Suppose $M>0$. By the [basic methods](../../00-problem-and-methods.md), every optimizer admits nonnegative tight-edge weights $\lambda_{ij}$ whose sum at each vertex is $x_i$ and whose positive edges satisfy $x_ix_j\in\mathbb Z_{>0}$. Put $D_0=T^2-2M$. The number $n$ of positive entries and the tight-edge labels admit simple bounds,
```math
n=\sum_{i \lt j}\lambda_{ij}(1/x_i+1/x_j)
\le\sum_{i \lt j}\lambda_{ij}(x_i+x_j)=\sum_i x_i^2\le D_0,
\qquad x_ix_j\le D_0/2. \tag{3}
```
Thus $n=O(\sqrt M)$ and there is no need to enumerate up to $2M$ entries. Each connected component of the positive edges lies in a single square class. If $T=\sum_s T_s$ is the decomposition by distinct squarefree radicals, the coordinates in class $s$ must sum to $T_s$. Each is at most $T_s/2$, since the incident weight at any vertex is at most the total edge weight in its component. Thus the class has at most $T_s^2/2$ entries and its labels are at most $T_s^2/4$.

Enumerate the component partitions in each class. For each component we need only a tree with positive integer labels or such a tree with one additional edge creating an odd cycle. Starting at a root value $z$ and propagating along the tree gives alternating coordinates $a_i z,b_i/z$ with positive rational coefficients. If the original component is bipartite, the two sides have equal sums of incident weights, so $z^2=\sum b_i/\sum a_i$. Otherwise take an odd cycle and attach the remaining vertices by trees. The cycle determines $z^2$. Finally filter by the class sums and the actual objective, and deduplicate the sorted coordinate vectors. Even if a labeled graph admits no corresponding positive weights, any vector with $T(x)=T$ and $\Phi(x)=M$ is a genuine solution. For computation store the coordinate squares as rationals and determine each floor by comparing integer squares.

Even for small targets this enumeration requires no precomputed minimum-sum table. If $T$ is unknown, use the integer construction to take $`U=\min\{k:\binom k2\ge M\}`$, replace $D_0$ in (3) by $U^2-2M$ and omit the preliminary filter on square-class sums. After enumeration find the least sum among vectors satisfying $\Phi\ge M$, then filter by $\Phi=M$. Compare sums of radicals for equality by their squarefree coefficients and distinguish unequal sums by successively refining rational intervals.

## 4. Why half-integral solutions determine the leading term of the logarithm of the record count

Write $`N_*(X)=\max_{1\le M\le X}N(M)`$ and use natural logarithms throughout. The following asymptotic formula requires neither the classification into 52 families nor the boundary calculations in the first two sections.
```math
\boxed{\displaystyle
\log N_*(X)\sim 3\bigl[\pi\zeta(3/2)^2(1-1/\sqrt2)\bigr]^{1/3}X^{1/6}
\ \approx\ 5.53475034\,X^{1/6}.} \tag{4}
```
We prove the leading term without using the full minimum-sum formula. For further results see [Three terms for the logarithm of the maximum count](../03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md), [The first three terms of the pointwise estimate](../03-growth-and-records/pointwise-bounds.md) and [Counts for random targets](../../04-computations/limiting-distribution-of-counts.md).

### A coarse reduction independent of numerical tables

Fix $T=g(M)$ and any exact optimizer. Put
```math
\rho_j=\sqrt j\,T-\lceil\sqrt j\,T\rceil+1\in(0,1],\quad
R=\min_{1\le j\le7}\left(\sqrt j+\frac{2\rho_j}{\sqrt j}\right)\le\sqrt8,
\qquad E_j=\sum_i\{\sqrt j\,x_i\}.
```
The reference vectors with numerator sum $`\lceil\sqrt j\,T\rceil-1`$ all satisfy $T(x)<T$. Expanding their sums of floored pairwise products gives
```math
D_0=T^2-2M \lt RT\le\sqrt8\,T. \tag{5}
```
If $E_j=0$ for some $1\le j\le7$, the optimizer lies on the corresponding lattice. Otherwise for every $j=1,\ldots,7$ we have $E_j\ge\rho_j$, since both quantities are congruent to $`\sqrt j\,T`$ modulo 1. We show that this branch contributes at most a polynomial of fixed degree in $T$ to $N(M)$.

Only tight-edge weights are needed below. To obtain a bound for $\Phi$ as well, temporarily allow $R$ to be any number satisfying $0<R\le\sqrt8$ and $R\sqrt j-j\le2E_j\ (1\le j\le7)$, and put $G=RT-D_0$. Write
```math
c(x)=\lfloor x^2\rfloor/x,\qquad K(x,y)=\{xy\}/(xy).
```
Including the diagonal gives the exact identity
```math
D_0=\sum_i x_i c(x_i)+\sum_{i,k}x_i x_k K(x_i,x_k).
```
Call a tight edge type P if the squares of both endpoints are integers, and type B otherwise. Write the sums of incident weights of the two types at each vertex as $p_i,b_i$, so $p_i+b_i=x_i$. Split the linear terms of $G$ accordingly. Assign the B–B part of the quadratic terms to $G_B$ and the rest to $G_P$. Thus
```math
G_B=\sum_i b_i(R-c(x_i))-\sum_{i,k}b_i b_k K(x_i,x_k),
\qquad G_P=G-G_B .
```

**Type B.** Put $N_B=\sum_i b_i/x_i$. For each type B edge with endpoints $a\le b$ and label $m=ab$ write $w=\lambda/m$. Its linear contribution to $G_B+N_B/2$ is $2w\beta$, where
```math
\beta=mR-m\frac{c(a)+c(b)}2+\frac{a+b}4 .
```
We have $c(x)\ge x-1$ and $c(x)\ge x-1/x$. The first gives $\beta<4$ for $m=1$ and the second gives $\beta\le m\sqrt8-(m-3/2)\sqrt m$ for $m\ge2$. The latter bound is negative for $m\ge11$ and is less than 7 at each of $2,\ldots,10$.

Group the type B edges with $m\le10$ by $(m,\lfloor a^2\rfloor)$. Since $a^2<m$ there are at most $1+\cdots+10=55$ groups. **For any two edges $(a,b),(u,v)$ in the same group, at least one of $au,bv$ is nonintegral.** Indeed, $au$ lies between $a^2,u^2$, which have the same integer part. If $au$ is integral, both must equal that integer, and then $bv=b^2$ is nonintegral. From $(au)(bv)=m^2$ we obtain
```math
m^2\bigl(K(a,u)+K(b,v)\bigr)\ge m^2-\lfloor au\rfloor\lfloor bv\rfloor\ge1.
```
This also applies to an edge paired with itself, since the diagonal is included. For a group with $Z=\sum w$, the internal quadratic loss is at least $Z^2$ and the linear contribution is at most $14Z$. Dropping all other losses gives $G_B+N_B/2\le55\cdot49$.

**Type P.** Put $r_j=\sum_{x_i=\sqrt j}p_i/\sqrt j$ and $`E_j^B=\sum_i(b_i/x_i)\{\sqrt j\,x_i\}`$. Direct expansion gives
```math
G_P=\sum_{j\ge1} r_j(R\sqrt j-j-2E_j^B)
-\sum_{j,k\ge1}r_jr_k\{\sqrt{jk}\}.
```
For $j\ge9$ the linear coefficient is less than $-1/2$, and for $j=8$ it is nonpositive. Group $1,\ldots,7$ by squarefree part, assigning each group mass equal to the sum of its $r_j$. Write $n$ for the total mass and $v$ for the mass outside a largest group. Every linear coefficient is at most 2. Cross losses in both directions between the largest group and all other terms fully offset that group's linear contribution, since products within the group are integral and $R\sqrt j-j-2E_j^B\le2(E_j-E_j^B)$. Thus
```math
G_P+\frac12\sum_{j\ge9}r_j\le2v.
```
On the other hand, between distinct groups among the first seven terms we have $`\{\sqrt{jk}\}\ge1/14`$, so the same left-hand side is also at most $2n-nv/14$. Use the first bound for $v\le28$ and the second for $v>28$ to obtain a uniform upper bound of 56.

Combining the estimates yields
```math
G+\frac12\left(N_B+\sum_{j\ge9}r_j\right)\le2751. \tag{6}
```
Return to the case outside the lattices in (5), where $G>0$. Each coordinate outside $`\{\sqrt1,\ldots,\sqrt8\}`$ contributes exactly 1 to the parentheses, so there are fewer than 5502 such coordinates. We choose the constant only to establish the order of growth. Encode these boundedly many exceptions by the trees or odd cycles of Section 3. If an exceptional component attaches to a known radical, one additional edge to that radical fixes its scale. By (3) all labels are at most $O(T)$, and each of the eight radicals has multiplicity at most $T$. The number of encodings is therefore polynomial.

This coarse estimate also applies to the original problem. For any upper bound $t$ on the sum, choose a vector of least sum among those with $\Phi(x)=F(t)$ and call its sum $T$. Define $R$ using the ordinary fractional parts $`\{\sqrt j\,T\}`$ in place of $\rho_j$. Then (6) applies unconditionally. Let $F_0$ be the maximum objective among the seven reference vectors. Since $2F_0(T)\ge T^2-RT$ and $F_0$ is nondecreasing, we obtain
```math
F(t)\le F_0(t)+2751/2. \tag{7}
```
The seventh case is $d=4$. Since $H_4(2k)\le H_4(2k+1)=H_1(k)$, including it does not affect the maximum. We deliberately use a coarse bound to keep this section independent of the [sharp error bound of 3](../01-minimum-sum/minimum-sum-formula.md). The lower-bound construction needs only a bounded error here.

### The leading term of the logarithm of the square-partition count

Let $P(Y)$ count the nonnegative integer multiplicity sequences satisfying $\sum_{m\ge1}m^2c_m\le Y$. Put
```math
I=\int_0^\infty-\log(1-e^{-x^2})\,dx
=\frac{\sqrt\pi}2\zeta(3/2),\qquad A=3(I/2)^{2/3}.
```
The integral is evaluated by integrating the logarithmic series term by term. We prove $\log P(Y)\sim A Y^{1/3}$ and show that its leading coefficient can be approached arbitrarily closely by restricting $m$ to an interval between two fixed multiples of $Y^{1/3}$.

Take $\lambda=(I/(2Y))^{2/3}$. The generating function and an integral bound for a decreasing function give
```math
\log P(Y)\le\lambda Y+\sum_{m\ge1}-\log(1-e^{-\lambda m^2})
\le\lambda Y+I/\sqrt\lambda=A Y^{1/3}.
```
For the lower bound restrict to $\alpha\le m\sqrt\lambda\le\beta$, with $0<\alpha<\beta<\infty$. Take the $c_m$ independently, assigning value $j\ge0$ probability $(1-e^{-\lambda m^2})e^{-j\lambda m^2}$. Put $S=\sum m^2c_m$ and $Z=\prod(1-e^{-\lambda m^2})^{-1}$. Riemann sums give
```math
\sqrt\lambda\log Z\longrightarrow\int_\alpha^\beta-\log(1-e^{-x^2})\,dx,\qquad
\lambda^{3/2}\mathbb E S\longrightarrow\int_\alpha^\beta\frac{x^2}{e^{x^2}-1}\,dx.
```
Over the full interval the second integral is $I/2$ by integration by parts. Taking $\alpha$ sufficiently small and $\beta$ sufficiently large places the limit of $\mathbb E S/Y$ in $(1-\epsilon,1)$. The geometric distributions have uniformly bounded variances, so $\operatorname{Var}S=O(\lambda^{-5/2})=o(Y^2)$. Thus $(1-2\epsilon)Y\le S\le Y$ has probability tending to 1, and each multiplicity sequence in this event has probability at most $Z^{-1}e^{-\lambda(1-2\epsilon)Y}$. Letting $\epsilon$ tend to zero while expanding the integration interval to the full range gives the desired lower bound.

### Comparing the lattices

On the $1/\sqrt d$ lattice write $x_i=b_i/\sqrt d$. For $d=4$ count only solutions with nonintegral coordinates, assigning integral solutions to $d=1$. By (5),
```math
\sum_i b_i(b_i-d)+2\sum_{i \lt j}(b_i b_j\bmod d)
=d(D_0-\sqrt d\,T) \lt d(\sqrt8-\sqrt d)T.
```
For squarefree $d$ every $1\le b<d$ satisfies $b^2\bmod d>0$. By the sum of nonnegative terms in Section 3 it occurs at most $O(\sqrt T)$ times. For $d=4$ this also holds for 1 and 3. The numerator 2 can occur many times, but there is at least one odd numerator, and its cross term with each 2 already offsets $2(2-4)=-4$. Consequently
```math
\sum_{b_i>d}(b_i-d)^2\le d(\sqrt8-\sqrt d)T+O(\sqrt T).
```
The multiplicities of small numerators admit only polynomially many choices. Shifting the large numerators gives a partition into squares. Comparing $d=1,\ldots,7$ shows that $d(\sqrt8-\sqrt d)$ has maximum $C=4(\sqrt8-2)$, attained only for $d=4$. Also $T\le\sqrt{2X}+O(1)$. Together with the polynomial bound outside the lattices, this gives
```math
\limsup_{X\to\infty}\frac{\log N_*(X)}{X^{1/6}}\le A(C\sqrt2)^{1/3}.
```

### A half-integral construction attaining the same coefficient

Fix a small $\epsilon>0$. Choose an integer $k$ in $[(1-\epsilon)\sqrt{2X},\sqrt{2X}]$ for which all five fractional parts $`\{k\sqrt j\}`$ with $j=2,3,5,6,7$ exceed $1-\epsilon$. This is possible for all sufficiently large $X$, since these radicals together with 1 are linearly independent over the rationals and the five fractional parts are jointly equidistributed along the integers. The left limit of the maximum for the reference vectors and (7) give
```math
2F(k^-)\le k^2-(\sqrt8-2\epsilon)k+O(1).
```
Take $Y=(C-12\epsilon)k$ and any partition into squares $\sum m^2c_m\le Y$ from the truncated interval above. For each part indexed by $m$ insert an entry $m/2$. There are only $O(k^{1/3})$ such entries, with total $O(k^{2/3})$. Add at most one of $1/2,1,3/2$ to make the remaining sum an even integer, then complete the sum to $k$ with 2s. The large numerators uniquely recover the original partition. Every product involving a 2 is integral, so
```math
k^2-2\Phi\le 2k+Y/4+O(k^{2/3})
=(\sqrt8-3\epsilon)k+O(k^{2/3}).
```
Thus each construction satisfies $\Phi(x)>F(k^-)$, making it an exact optimizer for the target $M=\Phi(x)$, with $M\le X$. Grouping by $M$ costs at most a factor of $O(X)$ in the count, negligible in the leading logarithmic term. First let $X$ tend to infinity and then let $\epsilon$ and the truncation error tend to zero. The lower limit is at least $A(C\sqrt2)^{1/3}$. Simplification gives (4).


[Query M = 2,699,452](../../reader.html#score/2699452) · [Minimum sums near triangular numbers and two types of optimizers](../01-minimum-sum/near-triangular-numbers.md) · [An example of exact counting](counting-exact-optimizers.md)
