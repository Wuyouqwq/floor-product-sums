# Congruence criteria for three terms in residues 0 and 3 on the square-root-of-6 lattice

The table gives **lower bounds for the natural density of nonnegative integer deficits satisfying the criteria below**. The tests involve only small moduli and a three-square condition. They do not require $h$ to be sufficiently large. A deficit that fails the criteria may still admit a three-term solution.

| Denominator $d$ | Residue $j$ of the numerator sum | Coverage at least |
|---:|---:|---:|
| 6 | 0 | $`99.99554\%`$ |
| 6 | 3 | $`99.99702\%`$ |
| 3 | 0 | $`99.98218\%`$ |

Here $W=b_1+b_2+b_3=dn+j$ and we require
```math
d\binom n2+nj-\sum_{i \lt k}\lfloor b_i b_k/d\rfloor=h.
```

The [proof with explicit thresholds](root-6-residue-0-explicit-threshold.md) also gives sufficient conditions in terms of the size of the deficit. For $(6,0)$ all deficits $h\ge10^{250}$ admit solutions, and all odd deficits from $10^{169}$ onward do as well. For $(6,3)$ and $(3,0)$ combined there is at most one exception in the range $h\ge10^{169}$.

## 1. Conditions for applying the criteria

Fix the list of primes
```math
\mathcal P=\{5,7,11,13,17,19,23,29,31,37,41,43,61\}.
```
Write $S(N)$ if for some $p\in\mathcal P$ the number $-N$ is a nonzero square modulo $p$. In each row below, any one condition in the right column guarantees a solution with three numerators.

| $(d,j)$ | Sufficient conditions on the deficit $h$ |
|---|---|
| $(6,0)$ | $`h\bmod6\in\{0,2,5\}`$, or $S(12h+17)$, or $h$ odd and $S(12h+23)$ |
| $(6,3)$ | $3\mid h$, or $S(12h+14)$, or $3h-1>0$ representable as a sum of three squares and $S(3h-1)$ |
| $(3,0)$ | $3\mid h$ or $S(24h+11)$ |

To test the three-square condition in the second row, divide $3h-1$ by all factors of $4$ and check that the remainder after reduction modulo $8$ is different from $7$.

For example, at $h=100$ the first condition for $(6,0)$ fails, but $12h+17=1217$ and its negative has residue $1$ modulo $7$. Thus the second condition gives a three-term solution.

## 2. The common three-square problem

Suppose $N\equiv2\pmod3$ and $`N\bmod8\in\{1,2,3,5,6\}`$. In every three-square representation exactly two roots are nonzero modulo $3$. Let F be the condition that their absolute values have different residues modulo $3$.

**Theorem.** Among the integers satisfying $S(N)$, the values of $N$ admitting no representation with F are precisely
```math
\mathcal E=\{2,11,17,38,59,98,227,323,353,443,473,
542,947,1043,5273\}.\tag{1}
```

We first deduce Section 1 from this theorem. For $d=6$ use three nonnegative roots $t_i$ to form $b_i=3+t_i$. The following table concatenates the sorted residues $t_i\bmod6$. Each row can be checked by direct substitution.

| $j$ | $\sum t_i^2$ | $t_i\bmod6$ |
|---:|---|---|
| 0 | $12h+17$ | 012, 045, 234 |
| 0 | $12h+23$, $h$ odd | 135 |
| 0 | $12h+21$ | 003 |
| 0 | $12h+27$ | 333 |
| 3 | $12h+14$ | 015, 123, 345 |
| 3 | $12h-4$ | 024 |
| 3 | $12h+18$ | 033 |

Three constructions in the table need no test of $S$. For $h=3k+2$ multiply the three roots of $4k+5$ by $3$. For $h=6k$ multiply those of $8k+3$ by $3$. For $j=3,h=3k$ multiply those of $4k+2$ by $3$. For the other rows involving $12h+17,12h+23,12h+14$, condition F suffices, with the parities determined modulo $4$ or $8$. Substituting the exceptions in (1) into these three expressions leaves just $13$ pairs $(j,h)$. The program checks the original equation directly. The largest $h$ is $438$.

For the row $12h-4$ write $3h-1=4^a N$ with $4\nmid N$. Then $S(N)$ is equivalent to $S(3h-1)$. When F holds, multiplying the roots by $2^{a+1}$ gives $024$. If $N\in\mathcal E$, then
```math
12h+14=4^{a+1}N+18.
```
The right-hand side must satisfy $S$. It suffices to enumerate $N\in\mathcal E$ and $0\le a<13860$, because the least common multiple of the multiplicative orders of $4$ modulo the primes used is $13860$. We can therefore return to the row for $12h+14$. The prime $61$ was included specifically to complete this step.

For $d=3,j=0$ take positive odd roots $t_i$ of $24h+11$. Under F we may use $b_i=(t_i+3)/2$. Check the seven small exceptions from (1) directly. For the construction when $3\mid h$ see Section 1 of the [three-term construction on the square-root-of-3 lattice](root-3-square-factor-criterion.md).

## 3. Why paths of bounded length suffice

We now prove the theorem. By [Gauss's formula for primitive three-square representations](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/SPE-Chap1.pdf#page=17), such an $N$ has a primitive triple of roots, meaning that the greatest common divisor of the three coordinates is $1$. Suppose no triple satisfies F. Any rational length-preserving transformation giving integer roots must still fail.

Fix a prime $p$ witnessing $S(N)$. We use transformations of denominators $3$ and $p$ together. Those of denominator $3$ continue in both directions, while those of denominator $p$ transport an entire path to another path. For each segment we record only the two initial lines modulo $p$ and a short word over $0,1,2$.

### 1. Moves of denominator 3

Use the following four line representatives.
```math
e_0=(1,-1,-1),\quad e_1=(1,-1,1),\quad
e_2=(1,1,1),\quad e_3=(1,1,-1).
```
For the current vector of roots $x$, the condition $e_i\cdot x\equiv0\pmod3$ is necessary and sufficient for the reflection
```math
D_i x/3,\qquad D_i=3I-2e_i e_i^{\mathsf T}
```
to give integer roots. There are exactly two such lines at every point. Use distinct lines for the incoming and outgoing directions. Since a reflection is its own inverse, advancing in one direction determines the next step uniquely if immediate backtracking is forbidden.

At each point use a signed permutation to put the incoming and outgoing directions in the form $e_0,e_1$. This is always possible since, after suitable overall sign changes, the two vectors differ in just one position. Thus $x$ modulo $3$ is $(1,1,0)$ or its negative. Failure of F implies that $x_1,x_2$ have the same sign.

After advancing along $e_1$ the new outgoing direction may be $e_0,e_2,e_3$. Restore our convention for incoming and outgoing directions by using, respectively,
```math
G_0(x,y,z)=(y,x,z),\quad
G_1(x,y,z)=(z,-x,y),\quad
G_2(x,y,z)=(y,z,x)
```
as the normalizing maps. The letter $i$ denotes the move $T_i/3$ with $T_i=G_iD_1$.

This convention also lets us prepend a step to any normalized point. Indeed, first go back along $e_0$. The other available direction there is one of $e_1,e_2,e_3$, precisely the lines spanned by $G_0 e_0,G_1 e_0,G_2 e_0$ respectively. Applying the corresponding $G_i^{-1}$ restores a valid preceding point. Every actual normalized path therefore extends in both directions.

### 2. Moves of denominator $p$

Modulo $p$ identify nonzero vectors up to nonzero scalar multiples to form lines. We are interested in the lines of squared norm zero. There are $p+1$ of them. Through any one projective point of the conic, each nontangent line has a unique second intersection with the conic, while the tangent gives only the original point. The program also produces all $p+1$ distinct representatives explicitly.

There are exactly two such lines in $x^\perp$. Choose an orthogonal basis for the orthogonal complement of $x$ with squared norms $u,v$. Then $Nuv$ is a nonzero square. Since $-N$ is a nonzero square, so is $-u/v$, and $uX^2+vY^2=0$ gives two distinct lines. Use their unordered pair $a$ as the current label. After the letter $i$ the label becomes $T_i a$. We need only apply the matrix to both lines since $T_i$ is invertible modulo $p$ and preserves orthogonality.

For each line $e$ the program chooses an integer matrix $H_e$ satisfying
```math
H_e H_e^{\mathsf T}=p^2I,\qquad
\operatorname{row}(H_e\bmod p)=e,
```
and preserving each of the lines $e_0,e_1$ modulo $3$. It generates these matrices from rotations of integral quaternions of norm $p$ followed by left multiplication by signed permutations, verifying the stated conditions individually. The rank modulo $p$ is $1$ because the rows are mutually orthogonal and isotropic and a nondegenerate three-dimensional space has no totally isotropic plane. Thus $H_e x/p$ is integral exactly when $e\in a$. The first two transformed entries are still units with equal residues modulo $3$. They too must have the same sign. Conversely, the transformed label must contain the column space of $H_e$ modulo $p$ because the inverse transformation is $H_e^{\mathsf T}/p$.

### 3. Transporting and clipping a whole segment

An initial label $a$ and a word $w$ determine all labels along the path. At each point require the first two entries to have the same sign. Require this also after one step in either local direction modulo $p$. These are all conditions that pairs of linear forms on the initial direction have like signs.

It suffices to start from the two octants where the first and second coordinates are positive, since simultaneous negation preserves the tests. Represent each octant by three coordinate rays. For a pair of forms required to agree in sign retain the parts where both are positive and where both are negative. Clip the polygons by half-planes. If $f$ has strictly opposite signs at adjacent vertices $v,w$, the new intersection ray is
```math
|f(w)|v+|f(v)|w.
```
Divide out the greatest common divisor of the three coordinates. The program stores every surviving polygon for a path in the coordinate system of its endpoint. To extend by one step, simply multiply the polygons by the corresponding $T_i$ and test the new point. All entries tested are units modulo $3$, hence nonzero. Every finite segment of an actual failing path therefore permits a small perturbation. Discarding intersections with empty interior loses no case.

We also need to transport the entire segment to a neighboring path. First take one step $H_e/p$ along $e\in a$ and put $H=H_e$. For every letter $i$ encountered, the program seeks a choice among $j=0,1,2$ for which
```math
H'=T_j H T_i^{\mathsf T}/9
```
is integral and preserves the two lines $e_0,e_1$ separately modulo $3$. The program checks that exactly one such $j$ exists for every combination used. Since $H'T_i=T_jH$, the two orders yield the same actual vector. The next point of the new path is integral because it comes from a normalized point by $T_j/3$. Its incoming and outgoing directions are still normalized, since it is also the next point of the original path transformed by $H'/p$. Continuing with $H'$ gives the transported word $w'$.

Every surviving candidate $(a,w)$ must therefore satisfy these necessary conditions.

1. The shorter path obtained by removing the last letter must also be the suffix of some candidate of the original length. The shorter path obtained by removing the first letter and updating the label must likewise be the prefix of some candidate.
2. For each $e$ in $a$ there must be a candidate with the transported word $w'$ whose initial label contains the column space of $H_e$ modulo $p$.

Delete a candidate if a required match is missing and repeat until stable. Only existence is required. We even omit the intersection test between the transported directions and the target polygons, so no genuine counterexample is deleted. When increasing the length, extend only candidates for which both shorter segments survived.

## 4. Only rotation axes remain to be checked

Regard a candidate of length $k$ as a directed edge from its initial segment of length $k-1$ to its final segment of length $k-1$. Once iterative deletion stabilizes, every vertex has indegree and outdegree at least one. At each final level in the table the number of edges equals the number of vertices, so the remaining graph is a disjoint union of directed cycles.

| $p$ | Final level $k$ | Largest initial count at any level | Final edges | Distinct axis norms | Largest axis norm |
|---:|---:|---:|---:|---:|---:|
| 5 | 2 | 12 | 8 | 2 | 59 |
| 7 | 7 | 1422 | 332 | 13 | 100187 |
| 11 | 4 | 183 | 69 | 6 | 1394 |
| 13 | 3 | 210 | 60 | 5 | 1043 |
| 17 | 7 | 374 | 151 | 10 | 15683 |
| 19 | 8 | 1865 | 351 | 15 | 165842 |
| 23 | 6 | 1312 | 178 | 10 | 236645 |
| 29 | 11 | 11485 | 652 | 24 | 2923373 |
| 31 | 6 | 1392 | 250 | 12 | 178742 |
| 37 | 5 | 1763 | 174 | 10 | 103667 |
| 41 | 11 | 33985 | 933 | 32 | 13311314 |
| 43 | 13 | 16649 | 811 | 28 | 26437643 |
| 61 | 5 | 4716 | 240 | 12 | 10049 |

Take the first letter of each edge word around a cycle and multiply the $T_i$ in order of action to get an integer matrix $A$. Let the cycle length be $r$. The program checks that $\operatorname{tr} A$ is not divisible by $3$. Thus the orthogonal matrix $A/3^r$ has rational nonintegral trace and cannot have finite order. Otherwise its trace would be a sum of roots of unity and hence an algebraic integer. Actual roots traversing the cycle remain in a finite set of integer points on a sphere, so they must be periodic. They must therefore lie on the real eigenaxis, since otherwise the nonreal eigenvalues on its orthogonal complement would be roots of unity. Take the vector
```math
(A_{32}-A_{23}, A_{13}-A_{31}, A_{21}-A_{12})
```
and divide out the common factor of its coordinates to get a primitive integer vector on the axis. Every denominator is coprime to $N$, so primitivity is preserved and $N$ must equal one of the axis norms.

Check the congruence conditions for each axis norm. Then enumerate the positive roots $x\equiv1,y\equiv2\pmod3$ with $x^2+y^2\le N$ and test whether the remainder is the square of a multiple of $3$. Combining all primes gives exactly (1), also verifying that none of those fifteen integers has a representation with F.

## 5. Densities and reproduction

Let $\mathbf b_p(t)$ indicate that $-t$ is not a nonzero square modulo $p$. By the Chinese remainder theorem we obtain the proportions
```math
D=\prod_{p\in\mathcal P}\frac{p+1}{2p},
\quad
E_0=\prod_{p\in\mathcal P}\frac1p\sum_{t\bmod p}\mathbf b_p(t)\mathbf b_p(t+6),
\quad
E_3=\prod_{p\in\mathcal P}\frac1p\sum_{t\bmod p}\mathbf b_p(t)\mathbf b_p(4t+18).
```
Here $D$ is the failure probability for a single test, and the two $E$ give the proportions for which both corresponding tests fail.

- For $(6,0)$ the uncovered proportion is $D/6+E_0/3$. In class $4\bmod6$ only one expression is tested, while in classes $1,3\bmod6$ both are available.
- For $(6,3)$ the uncovered proportion is $D/9+5E_3/9$. First remove $3\mid h$. The proportion for which $3h-1$ is not a sum of three squares is $\sum_{a\ge0}1/(8\cdot4^a)=1/6$. It is determined by powers of $2$ independently of the conditions at the odd primes. Truncating in $a$ leaves a tail of density tending to zero. For the remaining $5/6$ both tests are available, and $12h+14=4(3h-1)+18$.
- For $(3,0)$ the uncovered proportion is $2D/3$.

Run the [verification program d6tripleF.py](../../../lab/native/joint/d6tripleF.py) directly with Python 3.9 or later and assertions enabled. It generates the matrices from quaternions, reconstructs the directed graphs and axes, and verifies (1), the substitutions for the deficits, the periods and the exact fractions. It uses only integers and rational numbers until converting the percentages to decimals for display.
