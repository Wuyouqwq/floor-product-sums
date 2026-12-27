# Four terms for residue 0 on the square-root-of-7 lattice

**Theorem.** For every integer $h\ge0$ there are at most four positive integer numerators $b_i$, taking at most three distinct values, such that
```math
W=\sum_i b_i\equiv0\pmod7,\qquad
7\binom{W/7}{2}-\sum_{i \lt k}\left\lfloor b_ib_k/7\right\rfloor=h.
```
Deleting any occurrence of 7 leaves the residue and deficit unchanged. The resulting list may be empty. For $h=-1,-2$ we can also take $(3,4)$ and $(4,4,4,2)$, respectively. If the parameters give the minimum sum for some target, the [plateau slack theorem](../../02-counts-and-inverse-questions/recurring-counts.md) specifies how to complete the vector with copies of the main term.

The proof uses only the multiplicity patterns $111$ and $112$. Eight sieves confine the lattice points that could yield counterexamples to finitely many axes. A final check covers 36 nonnegative deficits, the largest of which is 777.

## 1. Five targets for ordinary sums of three squares

Take $e=1$ or $2$ and use multiplicities $(1,1,e)$. For positive odd integers $t_1,t_2,t_3$ take the numerators $(7+t_i)/2$ with these multiplicities. Write $r_a$ for their residues after expansion, using the least nonnegative representatives of $4t_i\bmod7$. If $\sum r_a\equiv0\bmod7$, expanding the original expression gives
```math
56h=t_1^2+t_2^2+e\,t_3^2-c,\qquad
c=49(2+e)-8\sum_{a \lt b}(r_a r_b\bmod7).
```

Put $N=(56h+c)/e$. Each pair $(c,f)$ in the table specifies a norm and a multiplier modulo 7. For $e=1$ we have $N\equiv3\bmod8$, and for $e=2$ we have $N\equiv2\bmod4$. By the [reduction to primitive three-square representations](root-3-four-term-construction.md) we may choose an integral representation $|x|^2=N$ that is primitive, meaning that the three coordinates have no common divisor greater than 1.

Write the absolute values of the three coordinates in some order as $(A,B,C)$. The targets in the table specify $(fA,fB,fC)\bmod7$ up to simultaneous negation. A sign $\pm$ in the table may be chosen independently.

| Target | $e$ | $(c,f)$ | Residues |
|---|---:|---|---|
| A | 1 | $(19,2)$ | $(1,1,-2)$ |
| B | 1 | $(99,1),(123,3)$ | $(0,2,-2)$ |
| Z | 1 | $(91,1)$ | $(1,2,4)$ |
| C | 2 | $(52,2),(76,3),(124,1)$ | $(1,\pm2,-1)$ |
| E | 2 | $(68,1),(108,2),(132,3)$ | $(3,\pm3,-3)$ |

- For $e=1$ all three roots are odd. Take $(t_1,t_2,t_3)=(A,B,C)$.
- For $e=2$ exactly one root is even. Require in addition that $C$ be odd and $A>B$, and take $(t_1,t_2,t_3)=(A+B,A-B,C)$. Both the sum and the difference are positive and odd, and the weighted sum of squares is $2N$. Changing the independent sign in the residue condition merely interchanges the residues of the first two roots.

Multiply each row's residues by $f^{-1}$, compute $t_i$ by the appropriate formula, then multiply by 4 and expand according to the multiplicities. The numerators sum to zero modulo 7 and the constant is precisely $c$. For example, for $(76,3)$ in row C take $(1,2,-1)$. This gives $(A,B,C)\equiv(5,3,2)$ and hence $t\equiv(1,2,2)$. The numerator residues are $(4,1,1,1)$, and the six pairwise product residues sum to 15, so $196-8\cdot15=76$. The accompanying program checks every row for both overall signs.

## 2. Eight sieves covering every deficit

Call a prime $p$ split if $-N$ is a nonzero square modulo $p$. At such a prime one can continue indefinitely using the two available reflections. We also use two kinds of one-step reflections to test directions.

| Group | Target and admissible $c$ | Split primes | Additional condition |
|---|---|---|---|
| A | All of A | 3, 5, 7 | None |
| C | All of C | 3, 5, 7 | None |
| E | All of E | 3, 5, 7 | None |
| B | All of B | 3, 5 | $-N\bmod11$ is a square, possibly zero |
| E11 | E, 68 | 3, 7, 11 | None |
| Z | All of Z | 3, 5 | $7\mid N$ |
| RA | A, 19 | 5, 7, 11 | $3\mid N$ |
| RC | C, 76 | 5, 7, 11 | $3\mid N$ |

Coverage depends only on $h\bmod165$ since the norm modulo 7 is independent of $h$. One can check it in the following order.

1. For $h\bmod15$ equal to $0,3,6,9,12$ use C, for 2 use A, for $4,5,10,11,14$ use E, and for 8 use Z.
2. For residue 1 or 13, group B with $c=123$ covers $`h\bmod11\in\{0,4,5,6,8,9\}`$. Group E11 covers $`\{1,2,3,7,10\}`$.
3. For residue 7, group B with $c=99$ covers $`h\bmod11\in\{0,2,6,7,8,10\}`$. Group E11 again covers $`\{1,2,3,7,10\}`$. The remaining residues $4,5,9$ are covered by $`\{4,5\}`$ from RC and $`\{5,9\}`$ from RA.

**Giving priority to three terms.** The order above merely identifies an available row. We may first try the four groups A, Z, B and RA with $e=1$. To take the union under the full conditions of the table, it suffices to work modulo 15 and modulo 11 separately.

| $h\bmod15$ | $h\bmod11$ | Available three-term groups | Classes modulo 165 |
|---|---|---|---:|
| 2, 5, 8 | Any | A covers 2 and 5, Z covers 5 and 8 | 33 |
| 1, 13 | 0, 4, 5, 6, 8, 9 | B, $c=123$ | 12 |
| 7, 10 | 0, 2, 5, 6, 7, 8, 9, 10 | B with $c=99$ or RA | 16 |

For example, in the last row B gives the residues $0,2,6,7,8,10$ modulo 11 and RA gives $0,2,5,9,10$, for a union of 8 classes. The three rows account for $33+12+16=61$ classes. The separate check in Section 5 also finds three-term solutions for all the deficits tested there. For the remaining classes one can try the [positive-root construction for residue 1 modulo 7](../05-values-and-exceptions/three-exceptional-values-and-denominator-7.md).

## 3. Reflections and finite labels

For each prime the table gives the normal vectors $a$ and the associated integer matrices $D$.

| $p$ | $a$ | $D$ |
|---|---|---|
| 3 | $(1,\pm1,\pm1)$ | $pI-2aa^\mathsf T$ |
| 5 | Cyclic permutations of $(0,1,\pm2)$ | $pI-2aa^\mathsf T$ |
| 7 | $(1,\pm2,\pm3),(1,\pm3,\pm2)$ | $pI-aa^\mathsf T$ |
| 11 | Permutations of $(1,1,3)$ with all relative signs | $pI-2aa^\mathsf T$ |

Each $D/p$ is an orthogonal reflection. Modulo 2 it preserves coordinate parities or interchanges two positions. Direct enumeration shows that the vectors $a$ modulo $p$ in each row represent all isotropic lines. The reflected vector is integral exactly when $a\cdot x\equiv0\bmod p$. When $p$ splits, the determinant of the binary form on $x^\perp\bmod p$ has square class $1/N$, so there are exactly two isotropic lines. Both moves preserve primitivity, by $p\nmid N$ at $p$ and by invertibility of the matrix at every other prime.

Use a unit multiple of $x$ as the modular label. At a split prime we can normalize its squared norm to a prescribed lift of $-1\bmod p$, taking $2,4,6,10$ modulo $3^\alpha,5^\beta,7^\gamma,11$, respectively. Since $p$ is odd, each unit square root lifts uniquely one digit at a time. The multiplier at 7 can always be taken to be $\pm f\bmod7$. Omit unused moduli. There are three special cases.

- For B take $fx$ modulo 7, of norm 1. Also choose an isotropic line $l$ modulo 11 perpendicular to $x$. The conditions guarantee its existence. If $11\mid N$, primitivity allows us to take the line spanned by $x\bmod11$. Under moves of denominator 3 or 5 the line transforms by $D$. At each state we may also try one reflection of denominator 11 with the normal corresponding to $l$.
- For Z the vector modulo 7 is nonzero and isotropic. All three coordinates are nonzero and their squares must be $1,2,4$ in some order. If the absolute coordinates are all quadratic residues they give $124$, and if all are nonresidues they give $356$, exactly the overall negative. We need only keep the projective line modulo 7, since every nonzero multiple gives the same outcome for the test.
- For RA and RC the vector modulo 3 is nonzero and isotropic. The only admissible normal line is the line spanned by the vector itself, so one additional reflection of denominator 3 is available.

The two kinds of extra reflections need only give integral vectors of the same norm. We need no primitivity assumption on their images, even if $9\mid N$ or $121\mid N$. Moves at split primes always continue from primitive vectors.

For $e=2$ also record the position of the unique even root. Apply signed permutations simultaneously to all labels and the actual vector. For each coordinate take centered representatives in the order 7, 3, 5, 11, make the first nonzero entry positive, and sort by the four entries and the even-root flag. The auxiliary labels allow independent overall signs, and for Z any projective multiplier modulo 7 is allowed. Choose the lexicographically least representative in a fixed order, recording the signed permutation matrix $G$ used. The code absorbs the overall negative sign modulo 7 into $G$ and the overall signs of the other auxiliary labels, so for Z only the three multipliers $1,2,3$ need be tried.

Under a reflection of denominator $p$, labels modulo other prime powers $q$ transform by $p^{-1}D\bmod q$. For a line label we may omit $p^{-1}$. The label $u$ at the prime's own modulus $p^k$ determines its image $Du/p\bmod p^{k-1}$. To restore the original precision, observe that
```math
D(u+p^kz)/p=Du/p+p^{k-1}Dz
```
and that $D\bmod p$ has rank one. Thus we need only enumerate the $p$ possible highest digits along its image line. Reduce each candidate to its representative. The actual transformation is $GD/p$. To increase the precision of a modulus, use the norm congruence to enumerate $p^2$ lifts. Pick a unit coordinate. Once the new digits of the other two coordinates have been chosen, a linear equation determines its new digit uniquely. Keep a lift only if both moves at the corresponding prime can lead to surviving states of the preceding level after dropping one digit.

## 4. Sieving real directions and retaining modular states

At each state start with one octant from each of the four antipodal pairs. Record polygons of directions where the construction might fail, allowing an overall reversal. Try paths in the following order, allowing zero steps in each segment. Write $m=3^\alpha$, $n=5^\beta$ and $g=7^\gamma$, with $\beta=0$ when there is no label at 5.

1. If there is a label at 11, we may begin with one step of denominator 11. For B use the recorded line, and for other groups try both split moves.
2. Next try at most $\alpha$ steps of denominator 3, then at most $\beta$ of denominator 5 and at most $\gamma-1$ of denominator 7. For RA and RC we have $\alpha=1$ and only one extra move of denominator 3. At each prime try every choice that avoids immediate backtracking.

Keep the last digit modulo 7 to test the positive-root conditions at every step. Suppose the current vector is a positive multiple of $Tx$. The current label modulo 7 gives the residue corresponding to each row $T_i$. Negate the row if necessary so that a positive dot product with the adjusted row gives the desired residue. The program successively removes all regions where the construction succeeds.

- For A, if two residues have absolute value 1 the third must have absolute value 2. Orient the rows to give $1,1,-2$ and remove the intersection of the three positive half-spaces and its antipode.
- For B, if two residues have absolute value 2 the third must be zero. Only the first two need to be oriented, to give $2,-2$. For Z orient the three rows using quadratic residuosity. In each case remove the corresponding intersection of positive half-spaces and its antipode.
- For C and E try each admissible assignment of positions to $A,B,C$, excluding those where $C$ is even. Orient the rows corresponding to $A,C$ to give $1,-1$ or $3,-3$ and denote the resulting rows by $U,W$. Call the remaining row $V$. Test $(U+V)x>0,(U-V)x>0,Wx>0$ and the simultaneous reversals of all three inequalities. This checks $A>B$ and the desired residues of the two positive roots at once.

When removing an intersection of three half-spaces, subdivide according to the first failed inequality. If adjacent vertex rays $a,b$ have dot products $s,t$ of opposite signs with the cutting normal, the new vertex ray is along $|t|a+|s|b$, reduced to a primitive integer vector. Keep only pieces with nonempty interior. This cannot discard a genuine counterexample on a boundary. For $e=1$ all coordinates whose signs are tested are odd. For $e=2$ we test the odd root $C$ and the sum and difference of an odd and an even coordinate, again all nonzero. For any finite number of steps the actual signs are constant on an open neighborhood. With the modular labels fixed we may perturb the real direction within that neighborhood to avoid the finitely many initial octant boundaries, cutting lines and their preimages. This also covers a zero even root.

For each piece then consider both moves at every split prime. Require at least one possible surviving successor piece for each move. For a move $T/p$, check that each inward edge normal of the source piece, transformed by $T$, has strictly positive dot product somewhere on the target piece. Check the reverse direction using $T^\mathsf T$ as well. An overall sign change on the target is allowed, with the same sign in both checks. This is only a necessary condition for intersection with nonempty interior, so the relaxation loses no counterexamples. Delete a piece if any move lacks a candidate, iterate to stability, then forget the subdivision and retain only modular states with surviving pieces. Each round depends on finitely many steps, so the preceding perturbation argument applies to the entire iteration.

## 5. The final graphs and the finite check

Starting with one digit at each prime, each entry in the lifting order multiplies the corresponding modulus by that prime. For the final graph discard all directional constraints and enumerate one-step candidates between surviving states as in Section 3. For the prime $p$ specified in the table, **at every state of the final graph of each group, each of the two moves of denominator $p$ has a unique target state and transition matrix**.

| Group | Lifting order | $p$ | States in the final graph | Distinct axis norms | Largest axis norm |
|---|---|---:|---:|---:|---:|
| A | 7, 3, 5, 3 | 3 | 582 | 34 | 41849 |
| C | 7, 3, 5, 3 | 3 | 1143 | 38 | 66611 |
| E | 7, 3, 5, 3 | 3 | 355 | 18 | 21209 |
| B | 3, 5, 3 | 3 | 107 | 9 | 1691 |
| E11 | 7, 3, 3 | 3 | 1395 | 43 | 163754 |
| Z | 3, 5, 3 | 3 | 63 | 7 | 5579 |
| RA | 7, 5 | 5 | 847 | 42 | 55446 |
| RC | 7, 5 | 5 | 1116 | 36 | 57441 |

Suppose a given deficit has no solution. Every primitive representation associated with it must survive these sieves. Follow moves of denominator $p$, starting with a fixed first edge. If the previous numerator matrix was $J$, take the first edge $K$ satisfying $KJ\not\equiv0\bmod p$. The program checks at every state that this can continue. The state and the previous matrix range over finite sets, so the path eventually cycles, forcing the actual vector to undergo the same matrix product repeatedly.

Let the cycle length be $s$ and the product of the integer matrices be $F$. For every starting state the program checks $\operatorname{tr}F\not\equiv0\bmod p$. Thus $Q=F/p^s$ is rational orthogonal with rational nonintegral trace. If it had finite order its trace would be a sum of roots of unity and hence an algebraic integer, a contradiction. Therefore $Q$ has a real eigenaxis and a conjugate pair of eigenvalues that are not roots of unity. Iterating the cycle keeps the actual vector among the lattice points of a fixed sphere. It must repeat, so it lies on the real eigenaxis.

Take the axis vector
```math
(F_{32}-F_{23},F_{13}-F_{31},F_{21}-F_{12})
```
and divide out the common factor. By primitivity the resulting squared norm is $N$. Substitute back into $h=(eN-c)/56$, retaining only nonnegative integers allowed by the group conditions. Combining all groups leaves just
```math
\begin{gathered}
0,1,2,3,5,6,10,11,12,13,16,18,19,20,28,29,37,47,\\[0pt]
60,84,97,98,102,106,111,112,133,142,216,220,241,282,300,331,640,777 .
\end{gathered}
```

All 36 deficits admit solutions with three numerators. Enumerate residues $r_i\in[0,6]$ whose sum is divisible by 7. Replacing each $r_i$ by $r_i+7a_i$ increases the deficit by
```math
\sum_{i=1}^3\left(r_i a_i+7\binom{a_i}{2}\right).
```
For a remaining deficit $t\ge0$ enumerate $0\le a_i\le\lfloor\sqrt{2t/7}\rfloor+2$, match the sum of the first two terms against the third, and verify each solution in the original formula. Zero numerators may be deleted. This eliminates every candidate counterexample and proves the theorem.

## 6. Reproducing the computation

Use [d70four.cpp](../../../lab/native/joint/d70four.cpp) and [d70four.py](../../../lab/native/joint/d70four.py) in the project's `lab/native/joint` directory. Use g++ with signed 128-bit integer support and the standard library of Python 3.9 or later. Keep assertions enabled.

The shared header [cones.hpp](../../../lab/native/joint/cones.hpp) is in the same directory. Run the following commands there.

~~~powershell
python -B -X utf8 d70four.py
~~~

The program compiles a temporary single-threaded executable and reconstructs all eight final graphs from the first level, with no precomputed files. Python verifies the residue targets, coverage of all 165 classes, uniqueness of the specified moves, orthogonality of the transition matrices, the cycle trace for every starting state and the direct solutions. The last line should read

~~~text
OK 36 777
~~~

If the output differs, keep the first assertion failure and the last group output preceding it to locate the problem. The row lengths of the matrix products in the sign tests are at most $D=11\cdot27\cdot25=7425$, and the sum and difference normals have length at most $\sqrt2D$. Each primitive vertex comes from the cross product of two original boundary normals and has length at most $2D^2$. Compatibility dot products have absolute value at most $11(\sqrt2D)^3$, within signed 64-bit range. The clipping step uses signed 128-bit integers for temporary rays and cross products. Python uses arbitrary-precision integers for cycle products.
