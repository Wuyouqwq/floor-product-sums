# Attaining the minimum number of exceptions with at most four distinct positive values

Let $T(x)$ be the sum of the coordinates, $\Phi(x)$ the sum of the floored pairwise products and $g(M)$ the minimum sum among vectors satisfying $\Phi(x)\ge M$. Given a target $M$, consider finite nonnegative vectors $x$ satisfying $T(x)=g(M)$ and $\Phi(x)=M$, the exact optimizers. Remove the zeros and then all occurrences of a mode. Call the remaining positive entries exceptions. If there are several modes, the choice does not affect the number of exceptions.

**Theorem.** For every positive integer target $M$ admitting an exact optimizer, let $E(M)$ be the minimum number of exceptions over all exact optimizers. There is always **a single** exact optimizer satisfying both conditions,

```math
\boxed{\text{At most four distinct positive values and exactly }E(M)\text{ exceptions.}}
```

Write $R_i(M)$ for the minimum number of exceptions with at most $i$ distinct positive values. The theorem gives the pointwise equality $R_4(M)=E(M)$. Together with $E(M)\le8$ it guarantees at most four distinct positive values and at most eight exceptions uniformly. Both caps are sharp. Every exact optimizer for target [38](../../../reader.html#score/38) has at least four distinct positive values, and target [1,984,658,083](minimum-eight-exceptions.md) has no exact optimizer with at most 7 exceptions. If we also require the largest coordinate to be at most $\sqrt{35/3}$, the three caps need not be simultaneously attainable. Target [1,003](../../04-structure/simultaneous-constraints.md) is the first counterexample to these three fixed caps.

For example, target [499,999,450,000](../../../reader.html#score/499999450000) has minimum sum one million. We can use 900,000 ones and 50,000 twos. We can also use 999,453 ones and one each of 161, 185 and 201. The second vector has exactly four distinct positive values and only three entries remain after removing the ones. Both vectors have objective 50,000 below that of one million ones, since
```math
\binom{161}2+\binom{185}2+\binom{201}2=50\,000.
```
Three exceptions are already minimal. Write $k=10^6$ for the minimum sum and $`h=50\,000`$ for the deficit. By the [deficit formula for integer plateaus](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), $2h-k<-1$ rules out half-integer optimizers with noninteger entries. The entries other than 1 sum to at most $`2h=100\,000`$, so 1 must be a mode. If at most two entries sufficed, padding with a 1 of zero loss as needed would give $`\binom a2+\binom b2=50\,000`$, hence
```math
 (a+b-1)^2+(a-b)^2=200\,001.
```
The right-hand side is divisible by 3 but not by 9. If the two squares on the left sum to zero modulo 3, both are divisible by 9.

## Why only a minimum of 4 exceptions needs a separate proof

1. If $E(M)\le3$, at most three exceptions together with a mode give at most four distinct positive values. Every optimizer attaining the minimum number of exceptions meets the cap on distinct values.
2. If $E(M)=4$, the four exceptions could all be distinct, giving five positive values including the mode. For each residue class of a zero-offset plateau the table below establishes a construction with at most four exceptional entries and at most three distinct exceptional values. Since fewer than four entries are impossible, the construction necessarily attains the minimum of four. For negative deficits see Section 1.
3. If the minimum sum corresponds to a positive-offset plateau, Section 3 of the [positive-offset classification](minimum-eight-exceptions.md) gives an optimizer attaining the minimum number of exceptions in each row. There are at most three distinct positive values besides the main value, and $E(M)\le8$. The table below shows that zero-offset plateaus require at most four exceptions. For small targets we can select directly from [all optimizers for the first 381 targets](../../../04-computations/exact-results-through-381.md) and [check them individually after removing permutations and zeros](../../04-structure/fewest-values-at-minimum-exceptions.md).

Four is a uniform cap on the number of distinct positive values. Requiring this number also to attain its own minimum for a given target leads to the [counterexample at target 39](../../04-structure/fewest-values-at-minimum-exceptions.md).

## Constructions for zero-offset plateaus

Determine the minimum sum by the [uniform formula](../../01-minimum-sum/minimum-sum-formula.md). If it has the form $p/\sqrt d$ write $p=dn+j$. The baseline vector consists of $n$ copies of $\sqrt d$ and one $j/\sqrt d$. Denote its objective minus the target by $h$. The construction must control both the **number of distinct exceptional values** and the **number of exceptional entries**. Four different exceptions and the main value would give five distinct positive values. To avoid this, we allow repeated exceptional values and use at most three distinct ones.

The table gives proofs covering the full range $h\ge0$. The number of exceptions in each row is the upper bound guaranteed by the construction. The actual number is often smaller. For negative deficits, positive offsets and exceptional minimum sums see Section 1.

| $d$ | Total numerator residue $j$ | Exception cap | Proof |
|---:|---|---:|---|
| 1 | 0 | 3 | Triangular partitions and checks on small integer plateaus, Sections 1 and 5 |
| 2 | 0, 1 | 3 | Three squares, Section 2 |
| 3 | All | 4 | [Complementary conditions modulo 11](../07-three-and-four-term-constructions/root-3-four-term-construction.md) |
| 5 | 0 | 4 | [Four entries](../07-three-and-four-term-constructions/root-5-residue-0-four-terms.md) and [explicit conditions for three entries](../07-three-and-four-term-constructions/root-5-residue-0-three-term-test.md) |
| 5 | 1, 4 | **3** | [Simultaneous construction for both classes](../07-three-and-four-term-constructions/root-5-residues-1-and-4.md) |
| 5 | 2, 3 | **3** | [Termwise complementarity of the two residues](../07-three-and-four-term-constructions/root-5-residues-2-and-3.md) |
| 6 | 0, 3 | 4 | [Complementary conditions modulo 19](../07-three-and-four-term-constructions/root-6-residues-0-and-3.md) |
| 6 | 1, 5 | 4 | [Four-entry construction for residues 1 and 5](../07-three-and-four-term-constructions/root-6-residues-1-and-5.md) |
| 6 | 2, 4 | 4 | [Four-entry construction for residues 2 and 4](../07-three-and-four-term-constructions/root-6-residues-2-and-4.md) |
| 7 | 0 | 4 | [Residue zero for denominator 7](../07-three-and-four-term-constructions/root-7-residue-0.md) |
| 7 | 1, 6 | 4 | [Full coverage with four entries and 411 classes modulo 495 with three](../07-three-and-four-term-constructions/root-7-residues-1-and-6.md#part-two-adding-192-classes-with-three-terms) |
| 7 | 2, 5 | 4 | [Full coverage with four entries and 275 classes modulo 495 with three](../07-three-and-four-term-constructions/root-7-residues-2-and-5.md#part-three-full-coverage-with-four-terms-and-275-classes-with-three) |
| 7 | 3, 4 | 4 | [Interchanging the order of two transformations](../07-three-and-four-term-constructions/root-7-residues-3-and-4.md) |

**How can a finite computation prove a statement for infinitely many integers?** Consider the last two rows for square root 7. Completing the squares in three distinct numerators reduces the problem to a representation by three squares or three weighted squares. A sum of squares alone is insufficient. The positive roots must have prescribed residues. Suppose a given $h$ always fails. Applying any admissible length-preserving transformation to a representation must then give another failing representation. Record residues and directions and successively eliminate cases that cannot keep failing. When two transformations commute, the two paths must also agree at their endpoints. Only cycles that can be tracked remain. A cycle forces the integer vector onto a rotation axis, and after dividing out common factors each axis leaves a single possible sum of squares. For example, the proof for residues 3 and 4 needs only five additional sets of sieve graphs beyond the original eight rows and direct substitution for 17 deficits, the largest being 29,605. This step assumes no search cutoff.

Each article explains why no counterexample can escape, what the finite program does and how to reproduce the computation from scratch. The computer-assisted part depends only on the types of formulas involved and does not grow with the target. [Program entry points](../../../lab/README.md)

**Which classes have a complete answer for reducing four entries to three?** Among $d=3,5,6,7$, the four classes $d=5,\ j\ne0$ already cover every $h\ge0$, and both pairs of complementary residues admit paired solutions. For the other classes we have results at both ends of the range. Section 3 checks $0\le h\le10^6$ individually, and Section 4 proves that sufficiently large $h$ always have $h^{1/2+o(1)}$ three-entry solutions. Thus among targets up to $X$ at most $O(\sqrt X)$ fail to admit an exact optimizer with at most four distinct positive values and at most three exceptional entries.

[A uniform threshold for large deficits and progress by residue class](../07-three-and-four-term-constructions/effective-three-term-threshold.md) gives a computable common threshold $H$, yet to be evaluated as a specific integer. The open cases can lie only in the part of $10^6<h<H$ still uncovered by the sufficient conditions for each class. [A construction common to four denominators](three-exceptional-values-and-denominator-7.md) gives additional direct criteria. If we relax the cap on distinct positive values we can also require [four nearly equal exceptions](../08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md).

## 1. From deficits to exceptional numerators

Use the [uniform formula for the minimum sum](../../01-minimum-sum/minimum-sum-formula.md) and the [optimizer count on plateaus](../../02-counts-and-inverse-questions/recurring-counts.md). For a zero-offset plateau write

```math
p=dn+j,\quad 0\le j \lt d,\qquad
H_d(p)=d\binom n2+nj,\qquad h=H_d(p)-M.
```

To bound both the number of distinct positive values and the number of exceptions by four, it suffices to find at most four nonnegative integer numerators $b_i$ with at most three distinct positive values, satisfying

```math
W=\sum_i b_i\equiv j\pmod d,\qquad
h=H_d(W)-\sum_{i \lt k}\left\lfloor b_i b_k/d\right\rfloor .\tag{1}
```

Zero means the entry is omitted, and numerator $d$ may be moved into the main entries. When $p/\sqrt d$ is indeed the minimum sum and $d>1$, the [slack theorem for plateaus](../../02-counts-and-inverse-questions/recurring-counts.md) and the [slack proof for square root 2](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) show that after discarding $0,d$ the numerator sum is at most $p$. We treat slack on integer plateaus separately below. Complete the sum with copies of numerator $d$ and divide through by $\sqrt d$. If the main value is not a mode, the actual number of exceptions is even smaller than the number of numerators listed.

**Negative $h$.** The case $h=-1$ occurs only for $d=5,j=0$ or the residue classes of $d=6,7$. The program in Section 3 gives three-entry solutions. The case $h=-2$ occurs only for $d=6,7$ with $j=0$. We may take $(4,3,3,2)$ and $(4,4,4,2)$, respectively. Both constructions use only four entries and at most three distinct exceptional values. With the first numerator list, targets [8 and 38](minimum-eight-exceptions.md) require zero and two additional copies of 6, respectively. Removing a mode leaves two and four entries, respectively.

**Integer plateaus.** By [Gauss's triangular number theorem](https://math.berkeley.edu/~avizeff/additive/talk_3.pdf#page=6), write the deficit $h$ as a sum of at most three positive triangular numbers. Each $\binom m2$ corresponds to merging $m$ ones into $m$, giving at most three exceptions. For $p\ge28$ the total sum suffices, as shown in [Classification of optimizers](../../04-structure/positive-coordinate-values.md). When $p<28$ we have $h\le p-2$ and may check directly on the actual plateaus. The program at the end uses the largest deficit actually allowed on each plateau.

**Positive offsets.** In each row of the [table of minimum numbers of exceptions](minimum-eight-exceptions.md) choose the option with the fewest remaining entries. When bisection is optional, leave the entry intact. Besides the main value there are at most eight entries taking at most three distinct values. If a positive-offset plateau contains a target without an exact optimizer, omit it by definition. Among small targets only 213 needs a special case outside the table. Take seven copies of 15, four of 21 and one of 35, all divided by $\sqrt{105}$. Removing the seven most frequent entries leaves five.

## 2. Three entries suffice for every deficit when $d=2$

Take $j=0,1$. Write $4h+1+j$ as a sum of three integer squares, possible by Legendre's three-square theorem. Set

```math
4h+1+j=t_1^2+t_2^2+t_3^2,\qquad b_i=1+|t_i|.
```

Reduction modulo 4 shows that exactly $1+j$ of the $t_i$ are odd. Thus the number of odd numerators is $o=2-j$ and the total numerator sum modulo 2 is $j$. By the [lattice loss formula for square root 2](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md),

```math
H_2(o)+\sum_i H_2(b_i)
=0+\sum_i\lfloor t_i^2/4\rfloor=h .
```

Here taking absolute values preserves the only residue information needed, namely parity. For other denominators we cannot simply change signs this way.

## 3. The stronger three-entry requirement and coverage through one million

If $b_i=r_i+dk_i$ with $0\le r_i<d$ and $k_i\ge0$, then (1) is equivalent to

```math
h=h_0(r)+\sum_i \left(r_i k_i+d\binom{k_i}{2}\right),\qquad
h_0(r)=H_d\left(\sum r_i\right)-\sum_{i \lt k}\lfloor r_i r_k/d\rfloor .
\tag{2}
```

The increments from the three entries are independent. We can enumerate the residue triples one by one. Use bit $h+2$ of an integer to record whether the given loss is attainable. To add two attainable sets, shift one set by each element of the other and take the union. The program below directly tests every value in $-2\le h\le10^6$.

~~~python
from itertools import combinations_with_replacement as C
from math import isqrt
def verify(d,H):
    pair={}
    S=[0]*d
    mask=(1<<(H+3))-1
    def T(n):return n*(n-1)//2
    K=3+isqrt((2*H+4)//d)
    def V(r):
        return sorted([r*k+d*T(k) for k in range(K) if r*k+d*T(k)<=H+2])
    V=[V(r)for r in range(d)]
    bits=[sum(1<<t for t in set(L))for L in V]
    def B(x,y):
        if (x,y) not in pair:
            c=0
            for k in V[x]:
                c|=bits[y]<<k
            pair[x,y]=c&mask
        return pair[x,y]
    for a,b,c in C(range(d),3):
        p=a+b+c
        n,j=divmod(p,d)
        h=d*T(n)+n*j-(a*b//d+a*c//d+b*c//d)
        t=B(a,b)
        for k in V[c]:
            S[j]|=t<<(h+2+k)
        S[j]&=mask
    for j,row in enumerate(S):
        target=(1 if d>=6 or (d==5 and j==0) else 2)
        assert row==(mask>>target)<<target,(d,j,(mask^row).bit_length()-3)
    print(d,H,'ok',flush=True)
for d in [3,5,6,7]:verify(d,10**6)
~~~

All four denominators give output `ok`. The program also verifies that for $d=6,7$ the case $j=0,h=-2$ really cannot be represented using just three exceptional lattice numerators. All increments are nonnegative and $h_0\ge-2$, so no increment greater than $10^6+2$ can be used. The enumeration bound comes from $d\binom{k_i}2\le10^6+2$.

**Why this covers every target up to one trillion.** For $M\le10^{12}$ a sufficiently large number of ones gives $T\le\lceil\sqrt{2M}\rceil+1<1.5\cdot10^6$. For $d=3,5,6,7$ take $u=\lfloor\sqrt2 T\rfloor$. The units belong to different square classes, so $u/\sqrt2$ is strictly less than $T$ and hence $M>H_2(u)>T^2/2-\sqrt2 T$. Thus

```math
h<(\sqrt2-\sqrt d/2)T+\frac{j(d-j)}{2d}
\le(\sqrt2-\sqrt3/2)T+7/8<10^6 .
```

Even when the minimum sum greatly exceeds this bound, the same verification applies whenever the deficit remains in the proved range.

## 4. Why three exceptions always suffice for large deficits

Restricting (1) to three numerators gives the following three-square problem with congruence conditions. Fix residues $r_i$ with $\sum r_i\equiv j\pmod d$. Set $t_i=2b_i-d$. Then

```math
\begin{aligned}
\sum_i t_i^2 &= N=8dh+C,\\[0pt]
C&=3d^2-4j(d-j)-8\sum_{i \lt k}(r_ir_k\bmod d),\\[0pt]
t_i&\equiv 2r_i-d\pmod{2d}.
\end{aligned}\tag{3}
```

We need the $t_i$ to be **simultaneously positive**. Take a fixed small spherical cap $\Omega$ lying entirely in the positive octant, for example the points on the unit sphere at Euclidean distance less than $1/10$ from $(1,1,1)/\sqrt3$. We count directly inside this cap.

### Two results from analytic number theory

1. **Distribution of directions with prescribed residues.** Take a fixed modulus $a$ and a fixed residue vector $\nu$. Let $R_\nu(N)$ count all ordered integer solutions of $\sum t_i^2=N,\ t\equiv\nu\pmod a$, and let $R_{\nu,\Omega}(N)$ impose the additional condition $t/\sqrt N\in\Omega$. When $N$ has bounded valuations at all primes dividing $2a$, [Duke and Schulze-Pillot, 1990, Theorem 1, original publication p. 53](https://www.math.ucla.edu/~wdduke/preprints/lattice2.pdf#page=5) give some $\delta>0$ such that
   $`\displaystyle R_{\nu,\Omega}(N)=\mu(\Omega)R_\nu(N)+ O_{\epsilon,a,\Omega}\left(R_\nu(N)N^{-\delta}+N^{1/2-\delta+\epsilon}\right). \tag{4}`$
   Page 50 of the original article defines the congruence count and Lemma 3 on page 52 specifies the admissible $N$. Substitute the quadratic form $q(x)=a^2\sum x_i^2$ and shift $\nu/a$. The lattice points are exactly $x=t/a$. The level is $4a^2$, the shift lies in the dual lattice and $q(\nu/a)$ is integral. Our valuation condition is stronger than the one required there. Here $\mu$ is the fraction of the sphere covered by the cap.
2. **Counting solutions in all directions.** For the lattice coset $a\mathbb Z^3+\nu$ use the decomposition in [Kane and Kim, Theorem 1.2 and the ensuing asymptotic discussion on pp. 3–4](https://arxiv.org/pdf/2211.03987#page=2). Under local representability and bounded valuations at the bad primes, the Eisenstein term is at least a constant times $N^{1/2-\epsilon}$. The cusp term orthogonal to unary theta series has a power saving. The unary theta terms that must be excluded separately are supported on finitely many $u\mathbb Z^2$. Here $u$ is squarefree and every prime divisor divides $2a$. This last assertion is precisely the conclusion of the [first paragraph of the proof of Theorem 5.6, p. 22](https://arxiv.org/pdf/2211.03987#page=22), taking the original lattice to be the standard three-square lattice, whose level has no odd prime factors. The Eisenstein lower bound also follows directly from [Duke and Schulze-Pillot, Lemma 5(i), p. 55](https://www.math.ucla.edu/~wdduke/preprints/lattice2.pdf#page=7). We use this square-class exclusion only for nontrivial cosets with $\gcd(N,2a)=1$.

Below we can always choose one or several fixed cosets whose combined count in all directions is at least a constant times $N^{1/2-\epsilon}$. Choose $0<2\epsilon<\delta$ and sum (4) over those cosets. The same lower bound holds in the spherical cap. This step guarantees positivity.

### Odd denominators $d=3,5,7$

Take $a=2d$. For $j\ne0$ choose residues $(j,0,0)$ and for $j=0$ choose $(1,d-1,0)$. By (3),

```math
N\equiv3\pmod8,\qquad
N\equiv\begin{cases}4j^2\pmod d&j\ne0,\\8\pmod d&j=0.\end{cases}
```

Thus $N$ is coprime to $2a$ and $N$ is not a square. In the second result above, $N=u v^2$ would force $u=1$, already excluded. The coset really does have the stated modulus since the $\nu_i=2r_i-d$ are all odd and are not all divisible by $d$.

Local representability is also easy to check. At 2 take two copies of 1 first. Then $N-2\equiv1\pmod8$ has an odd square root. At $d$ the prescribed residues already satisfy the equation modulo $d$, with at least one nonzero partial derivative, so they lift successively. At the other odd primes there are no residue restrictions. Every residue is a sum of two squares, so fixing the third coordinate at 1 yields a nonsingular solution that lifts. Thus this coset has $\gg_\epsilon N^{1/2-\epsilon}$ points in the spherical cap.

### Denominator $d=6$

Now use $t_i=b_i-3$ with modulus $a=6$ and right-hand side $N=12h+c$, where $c=C/4$. Each row has two possible residue triples. Given residues $r$ of $b$, the required residues of $t$ are $r-(3,3,3)$.

| $j$ | $c$ | First choice of $r$ | Second choice of $r$ |
|---:|---:|---|---|
| 0 | 17 | $(0,1,5)$ | $(1,2,3)$ |
| 1 | 14 | $(0,2,5)$ | $(2,2,3)$ |
| 2 | 13 | $(0,3,5)$ | $(2,3,3)$ |
| 3 | 14 | $(0,1,2)$ | $(2,3,4)$ |
| 4 | 13 | $(0,1,3)$ | $(3,3,4)$ |
| 5 | 14 | $(0,1,4)$ | $(3,4,4)$ |

In every row $N$ is coprime to 3 and $N$ is 1 or 2 modulo 4, so its valuation at 2 is at most 1. We first estimate the total number of representations by three squares without congruence conditions, then estimate how many the two columns of residue triples retain together.

**The lower bound for all representations by three squares requires no square-class exclusions.** For $N\equiv1,2\pmod4$ the standard three-square lattice has a primitive representation at every prime. At 2 the possible residues modulo 8 are $1,2,5,6$. Start with the first two coordinates $(0,0),(1,0),(2,0),(1,2)$, respectively, leaving $1\bmod8$. At odd primes proceed as above. The genus of the standard three-square lattice consists of one class. Indeed, apply Minkowski's convex body theorem successively to integral lattices of determinant 1 in dimensions three and two to find a nonzero vector of squared norm below 2, then split off the unit vector orthogonally. Thus the genus-average lower bound in [Duke and Schulze-Pillot, Lemma 5(i), p. 55](https://www.math.ucla.edu/~wdduke/preprints/lattice2.pdf#page=7) is exactly a lower bound for all three-square representations. If using the genus average with level markings in that article, the different markings leave the representation count unchanged when the shift is zero.

The table is designed so that every ordered three-square representation can be brought into one of the two residue triples of its row by permuting coordinates and changing signs. It suffices to enumerate triples of residues modulo 6, since a square modulo 12 is determined by its base modulo 6. There are at most 48 signed permutations, so the two triples together retain at least $1/48$ of the total number of representations **in all directions**. Then apply (4) separately to restrict to the positive spherical cap.

These sign changes serve only to compare the counts in all directions. **We never directly replace a negative root of a prescribed residue by its positive counterpart.** Every point ultimately used to construct numerators has both the prescribed residues and positive signs.

~~~python
from itertools import product
rows=[
    (17,(0,1,5),(1,2,3)),
    (14,(0,2,5),(2,2,3)),
    (13,(0,3,5),(2,3,3)),
    (14,(0,1,2),(2,3,4)),
    (13,(0,1,3),(3,3,4)),
    (14,(0,1,4),(3,4,4))]
def orbit(v):
    return sorted(min(x%6,(-x)%6) for x in v)
for j,(c,a,b) in enumerate(rows):
    for r in (a,b):
        assert sum(r)%6==j
        assert c==27-j*(6-j)-2*sum(x*y%6 for i,x in enumerate(r) for y in r[:i])
    good=[orbit(x-3 for x in r) for r in (a,b)]
    assert all(orbit(t) in good for t in product(range(6),repeat=3)
               if (sum(x*x for x in t)-c)%12==0)
print('d=6 ok')
~~~

### Returning to the original problem

Each point in the cap gives three positive numerators, all strictly greater than $d$ for sufficiently large deficits. The number of unordered solutions obtained is $h^{1/2+o(1)}$. Forgetting the order costs at most a factor of 6. For the upper bound fix the first coordinate and use the bound of four times the divisor function for the number of two-square representations. Since there are only finitely many denominators and residues, a common threshold for large deficits exists.

**How can this argument be connected to the first million deficits?** The [uniform effective threshold](../07-three-and-four-term-constructions/effective-three-term-threshold.md) guarantees that beyond a certain $H$ computable in principle there are at least $10^{-38} h^{31/64}$ representations by distinct positive numerators. For [residue 0 with square root 6](../07-three-and-four-term-constructions/root-6-residue-0-explicit-threshold.md) the constants have been evaluated individually. The result holds for every $h\ge10^{250}$ and for odd deficits starting at $10^{169}$. In addition, [small-modulus criteria](../07-three-and-four-term-constructions/root-6-three-term-congruences.md) directly cover at least $`99.99554\%,99.99702\%,99.98218\%`$ of the deficits for $(6,0),(6,3),(3,0)$, respectively. These coverage rates are natural densities and cannot replace a proof for each remaining integer.

In the range $M\le X$ the uniform formula for the minimum sum gives only $O(\sqrt X)$ plateaus. Each zero-offset plateau has only a bounded number of $h$ below the threshold above. Each positive-offset plateau covers at most two targets. Summing gives the $O(\sqrt X)$ conclusion at the outset.

## 5. Checking small integer plateaus

We use the [formula for computing the minimum sum](../../01-minimum-sum/minimum-sum-formula.md). Decompose $h$ into at most three triangular numbers so that the corresponding merged entries sum to at most the total $p$. Run the following code in the [lab](../../../lab/README.md) directory.

~~~python
from math_ai.theory.prices import query, grid, H
from itertools import combinations_with_replacement
for p in range(2,28):
    top=H(1,p)
    lo,hi,cost,_=query(top)
    assert grid(cost)==(1,p) and hi==top
    can={sum(x*(x-1)//2 for x in t)
         for t in combinations_with_replacement(range(p+1),3)
         if sum(t)<=p}
    assert set(range(top-lo+1))<=can,(p,top-lo,can)
print("d=1 ok")
~~~
