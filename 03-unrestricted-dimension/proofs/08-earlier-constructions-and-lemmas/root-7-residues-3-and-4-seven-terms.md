# Seven entries and reordering two steps for residues 3 and 4 on the lattice with denominator √7

The [four-entry proof](../07-three-and-four-term-constructions/root-7-residues-3-and-4.md) retains the first eight rows of Section 2 below and their verification, replacing only the constructions for $h$ congruent to 10 or 13 modulo 15. Those eight rows use ordinary sums of three squares with multiplicities $111$ or $112$. Section 4 proves that two successive transformations can be reordered. The [four-entry proof for residues 1 and 6](../07-three-and-four-term-constructions/root-7-residues-1-and-6.md#part-one-full-coverage-with-four-terms-and-219-classes-with-three) also uses that section.

**Proposition.** Let $j=3$ or $4$. For every nonnegative integer $h$ there are at most seven positive integer numerators $b_a$ taking at most three distinct values and satisfying
```math
W=\sum b_a=7m+j,\qquad
7\binom m2+mj-\sum_{a \lt b}\left\lfloor b_a b_b/7\right\rfloor=h.
```
The numerator 7 may be deleted. Both residues share the same finite verification.

We use the primitive representations and direction clipping from [the proof for residue 0 on the lattice with denominator √7](root-7-residue-0-seven-terms.md). We also use the fact that two transformations with coprime denominators can be reordered. Requiring both paths to reach the same region of directions lets us handle sparser target sets than checking each edge separately.

## 1. Positive roots and constants

A three-digit string $t$ denotes a multiplicity vector, for instance $112$ denotes $(1,1,2)$. Convert three odd integers $u_i$ into numerators $(7+|u_i|)/2$ and expand according to the multiplicities. Put $Q_t(u)=\sum t_i u_i^2$. If the numerator sum is congruent to $j$ modulo 7, completing the squares gives
```math
Q_t(u)=56h+c,\qquad
c=49\sum t_i-48-8\sum_{a \lt b}(r_a r_b\bmod7),
```
where $r_a$ are the least nonnegative residues of the numerators modulo 7. Since $4j(7-j)=48$, the constant term is the same for both residues.

Set $\lambda=1$ for $j=3$ and $\lambda=-1$ for $j=4$. The program records $\lambda x\bmod7$ as $r$ and always retains the actual direction of $x$. For $u=Ax$, multiply the residues $\lambda |u_i|\bmod7$ by 4 and expand with multiplicities. Check that their sum is 3 modulo 7 and the formula above gives the specified $c$. Negating all residues preserves the pairwise products, so a single verification covers both cases. We must retain all eight octants here.

## 2. Row selection and starting points

Suppose $h\ge5$. The first three multiplicity patterns start from an ordinary sum of three squares $x^2+y^2+z^2=n$, and the last starts directly from $Q_{133}=n$. In every row $n=(56h+c)/a$. The final column gives the state count after sieving and before specifying forward directions.

| $h\bmod45$ | $t$ | $c$ | $a$ | Final states |
|---|---:|---:|---:|---:|
| 1, 4, 16, 19, 31, 34 | 111 | 75 | 1 | 308 |
| 2, 5, 17, 20, 32, 35 | 111 | 19 | 1 | 1054 |
| 8, 14, 23, 29, 38, 44 | 112 | $-36$ | 2 | 2265 |
| 3, 9, 18, 24, 33, 39 | 112 | 124 | 2 | 608 |
| 6, 12, 21, 27, 36, 42 | 112 | $-44$ | 2 | 829 |
| 7, 22, 37 | 112 | $-4$ | 2 | 1700 |
| 0, 15, 30 | 112 | 52 | 2 | 3482 |
| 11, 26, 41 | 112 | 132 | 2 | 3229 |
| 13, 40 | 123 | $-194$ | 6 | 521 |
| 25 | 123 | 214 | 6 | 827 |
| 10, 28 | 123 | 46 | 6 | 5145 |
| 43 | 133 | $-137$ | 1 | 1273 |

For the first three multiplicity patterns, $n$ is a positive integer and
```math
n\equiv2\pmod3,\qquad n\bmod5\in\{1,4\},\qquad n\bmod7\in\{3,5,6\}.
```
Each row also satisfies the corresponding parity conditions below. [Legendre's three-square theorem](https://math.berkeley.edu/~avizeff/additive/talk_1.pdf#page=6) gives a representation, and the [lemma on obtaining primitive representations](root-6-residues-2-and-4-eight-terms.md) allows us to remove any common factor of the three coordinates. The lemma requires only $4\nmid n$, since restoring the common factor involves only odd primes. Finally, permute the coordinates as needed.

- In rows of type $111$ we have $n\equiv3\pmod8$, so all three roots are odd. Put $u=(x,y,z)$.
- In rows of type $112$ we have $n\equiv2\pmod4$. Take $x$ even and $y,z$ odd. Put $u=(x+y,y-x,z)$, optionally interchanging $y,z$ first.
- In rows of type $123$ we have $n\equiv1\pmod4$. Take $x$ odd and $y,z$ even. Put
  $`\displaystyle u=(x-2y-z,\ x+y-z,\ x+z).`$
  We may first apply arbitrary sign changes and permutations to $y,z$, giving eight choices in all.

Each of these rows gives three odd roots with $Q_t(u)=an$. The final row of type $133$ satisfies $n\equiv7\pmod8$ and $`n\bmod9\in\{1,3,7\}`$, with the same conditions modulo 5 and 7 as above. [Section 2 of the proof for residue 0](root-7-residue-0-seven-terms.md) gives a primitive representation with all roots odd. Put $u=(x,y,z)$.

## 3. States and directions of a counterexample

If a row fails for a given $n$, every primitive representation of the same norm meeting the initial conditions must fail. Set $p_0=3$ for ordinary sums of three squares and $p_0=2$ for type $133$. Record the vector $r$ modulo 7 and two projective vectors modulo $D=p_0^k$ and $F=5^l$. Normalize the first unit coordinate of each projective record to 1. Arbitrary sign changes are allowed. Rows of type $111$ also allow arbitrary permutations, and other rows allow only interchanging the last two entries. Transform the three records simultaneously to the lexicographically least state and apply the same transformation to the real direction.

For $p=p_0,5,7$ every matrix $B$ in the code satisfies $B^{\mathsf T}JB=p^2J$, where $J$ is the diagonal matrix of the initial quadratic form. Use $Bx/p$ only if $Bx$ is divisible by $p$ and the output has the required parity. These transformations preserve primitivity. For an odd denominator the norm is a unit at the corresponding prime, and the matrix is invertible at all other primes. For denominator 2 the output has all coordinates odd. At each prime it must be possible to proceed in two directions.

The program uses the update rule and clipping method of [Section 4 of the proof for residue 0](root-7-residue-0-seven-terms.md). Let $v$ be the record modulo $p^k$ and $w$ any nonzero column of $B$ modulo $p$. The vectors
```math
Bv/p+i p^{k-1}w\bmod p^k,\qquad 0\le i \lt p
```
include all allowed successors. At other moduli apply $B/p$ directly. If several signed permutations attain the minimum record, list all such legal permutations.

At each state start with eight octants. For finite paths of transformations at $p_0$ and 5 allowed by the available precision, subtract the real directions yielding the desired output one path at a time. Record the remaining regions as convex polygons bounded by integer rays. Retain regions with nonempty interior. For a transformation to connect two regions, each inward normal of the transformed first region and of the second region must be positive on at least one vertex of the other. Some coordinates of the actual integer starting vector may be zero, but all outputs tested for success are odd. For any finite number of sign tests and deletions, a sufficiently small perturbation of the initial real direction avoids all clipping planes and their preimages while preserving every output sign and all arithmetic records. Thus removing boundaries cannot discard an actual counterexample.

## 4. Commuting squares

Write $G$ for the group of allowed signed permutations. For two distinct denominators $p,q$ the program first uses the matrix lists to verify
```math
A_q H B_p=H' B'_p A'_q,\qquad H,H'\in G. \tag{1}
```
Here $A_q,B_p,H$ on the left are arbitrary, and the factors on the right are sought in the same lists. The denominator-2 list includes both signs for each pair of coordinates.

If the left side gives an actual two-step integer path, the first step $A'_q x/q$ on the right is also integral. Indeed, $B'_p$ is invertible modulo $q$ and applying the right side to $x$ gives a vector divisible by $pq$. Integrality at the second step follows directly from the identity. If denominator 2 comes first, the first output has all coordinates odd because the final output does and the subsequent odd-denominator transformation is invertible modulo 2 and fixes the all-ones vector modulo 2. If denominator 2 comes second, oddness of the final output suffices directly. The lists for ordinary sums of three squares preserve the required parity pattern. Any intermediate normalizing signed permutation can be absorbed into the next step matrix and the final normalizing permutation, as the matrix lists also verify directly.

Thus if a real direction region $X$ reaches $Y$ along $p$ and a move from $Y$ in any direction of denominator $q\ne p$ reaches $Z$, it must also be possible to start at $X$, take $q$ first and then $p$, and reach the very same $Z$. Retaining every minimizing permutation lets the two paths choose a common endpoint. The program repeatedly deletes regions and edges using the following necessary conditions.

1. Each region must have a surviving successor in every required direction.
2. For an edge $X\to Y$ of denominator $p$, enumerate the surviving regions reachable from $X$ via $q$ followed by $p$. For every direction at $Y$ of denominator $q$, at least one surviving successor must belong to this set. Otherwise delete the edge.

The last row added, $123,c=46$, needs a stronger version of condition 2. The other rows use only the two conditions above. With the same endpoint normalization in (1), the full numerator matrices along the two paths agree, and the two-step image of $X$ must be able to meet $Z$. For each $Z$ the program records the matrices of the reordered paths. A unique recorded matrix must agree with the original product. If the recorded matrix is not unique, the program relaxes the check to the direction intersection condition for the two steps alone. Previously verified intersections may be reused during iteration provided the corresponding path survives and the matrix condition still holds.

We use the stronger test only at the three levels $(D,F)=(9,25),(27,25),(81,25)$. The surviving state counts are $5821,5398,5422$, respectively. At the first level there were $71013$ candidate states before reordering, illustrating the effect of the two-step direction condition in this row. At higher precision we use only the two basic conditions, which remain necessary.

## 5. Cycle verification and direct constructions

Among the ordinary three-square rows, the two rows of type $112$ with $c=52,132$ and the row of type $123$ with $c=46$ start with $(D,F)=(3,5),(9,5),(9,25)$. Then multiply $D$ repeatedly by 3 up to 243 for the first two rows and 729 for the third. In the other ordinary three-square rows start at $(3,5)$ and triple the first modulus successively up to $(729,5)$. The $133$ row starts with $(4,5),(8,5),(8,25)$, then doubles $D$ successively up to 128. Use only the basic sieve at the first two levels and check commuting squares at every subsequent level. Each lift only requires appending one digit to each of the two free projective coordinates and checking adjacency after dropping one level.

Finally, in the $p_0$ directions, perform the directed cycle verification from [Section 5 of the proof for residue 0](root-7-residue-0-seven-terms.md). Each state has two forward directions. After a step, take the direction other than the return direction. For ordinary sums of three squares one can use $3I-2aa^{\mathsf T}$ with $a=(1,\pm1,\pm1)$ and $a\cdot x\equiv0\pmod3$. The program checks that each directed state has just one possible surviving successor. For a cycle of length $s$ write the cycle matrix as $B/p_0^s$. The program checks that $\operatorname{tr}B$ is not divisible by $p_0$, so the cycle isometry has infinite order. Since there are only finitely many integer vectors of the same norm, the only possible directions lie on the real eigenaxis. The program computes each axis in integer arithmetic, propagates it back through all predecessors and checks every edge. By primitivity each axis contributes just one candidate norm.

Recover $h$ from the candidate norms using the row selection conditions, then add $0\le h<5$. This leaves 81 deficits for direct verification. For each of $j=3,4$ the program finds at most three nonnegative numerators and checks the original formula with floors directly. Simply delete zero numerators. For the largest case, $h=18775$, the two sets of numerators are $(5,83,510)$ and $(1,89,509)$, respectively.

## Reproducing the computation

Run the command in `lab/native/joint`. The two programs share [cones.hpp](../../../lab/native/joint/cones.hpp) and [direction.hpp](../../../lab/native/joint/direction.hpp).

[Ordinary sums of three squares](../../../lab/native/joint/d734close.cpp) · [Weighted sums of three squares](../../../lab/native/joint/d734weight.cpp) · [Combined verification](../../../lab/native/joint/d734verify.py)

Use Python 3.9 or later and a g++ compiler supporting C++17 and signed 128-bit integers. Keep assertions enabled. The following command rebuilds all 12 groups of graphs in Section 2, including the first eight rows used directly in the four-entry proof.

~~~powershell
python -B -X utf8 .\d734verify.py
~~~

The program compiles the C++17 source files in a temporary directory. Clipping uses integers and range-checked 128-bit intermediate values. In the stronger test the code first checks that coordinates and normal components have absolute value below $10^9$, then computes dot products of absolute value below $3\cdot10^{18}$ using signed 64-bit integers. Cycles and final substitutions use Python's arbitrary-precision integers. Each of the 12 groups should print `fails 0` once, and the last line should be `18775 (5, 83, 510) (1, 89, 509)`.
