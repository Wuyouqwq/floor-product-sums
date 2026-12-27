# Six entries and bidirectional reflections for residue 0 on the lattice with denominator √5

The [four-entry construction](../07-three-and-four-term-constructions/root-5-residue-0-four-terms.md) retains type 111 from the first two rows in Section 1 and changes the row selection only for $h\equiv2\bmod3$. The [known conditions for a three-entry construction](../07-three-and-four-term-constructions/root-5-residue-0-three-term-test.md) also use the type 111 sieving graph. Section 2 gives the bidirectional reflections, Section 3 checks real directions and adjacent states, and Section 4 extracts a finite set of candidate norms from cycles.

The earlier construction sought at most eight positive integer numerators taking at most three distinct values and satisfying
```math
W=\sum b_i\equiv0\pmod5,\qquad
5\binom{W/5}{2}-\sum_{i \lt k}\left\lfloor b_i b_k/5\right\rfloor=h .
```

**Six-entry bound.** For every integer $h\ge0$ the relation above can be realized with at most six numerators taking at most three distinct values. No lower threshold on $h$ is needed. If the parameters correspond to the minimum sum for some target, remove numerators equal to 5 and fill with main entries as in the [plateau remainder theorem](../../02-counts-and-inverse-questions/recurring-counts.md).

The key is to record information modulo high powers of 3 and 5 simultaneously. Each representation has two neighbors at each prime. If all representations fail the target conditions, each of the four transformations must admit a feasible successor state. After the finite check the denominator-5 moves are fully determined, confining counterexamples to finitely many axes that can be checked directly.

## 1. Two conditions on positive roots

First suppose $h>5$. Choose $N$ from the table and seek an integer vector satisfying $|x|^2=N$. The first three rows share the type 111 sieving graph and the last uses type 114. The graph names indicate the sieving conditions. The number of numerators used depends on the multiplicity column. For example, the third row uses the type 111 graph with two copies of each of the three numerators. Write $u_i=|x_i|$. The target column gives the three digits obtained by sorting $fu_i\bmod5$.

| Condition on $h$ | $N$ | $f$ | Target | Multiplicities |
|---|---:|---:|---|---|
| $h\equiv0\bmod3$ | $40h+11$ | 1 | 113 or 244 | 1, 1, 1 |
| $h\equiv1\bmod3$ | $40h+19$ | 2 | 113 or 244 | 1, 1, 1 |
| $h\equiv5\bmod6$ | $20h-89$ | 1 | 113 or 244 | 2, 2, 2 |
| $h\equiv2\bmod6$ | $40h-114$ | 1 | 112 or 344, with the even root congruent to 1 or 4 modulo 5 | 1, 1, 4 |

Every row has $N\equiv2\bmod3$ and $f^2N\equiv1\bmod5$. The first three have $N\equiv3\bmod8$ and the last has $N\equiv6\bmod8$. By the [three-square theorem and reduction to a primitive representation](root-6-residues-2-and-4-eight-terms.md) we may start from a primitive vector. Here $4\nmid N$ and $3\nmid N$, so the proof of primitivity in Section 3 of that article applies unchanged.

- For type 111 all three coordinates are odd. Take $b_i=(5+u_i)/2$ with repetitions as in the table. Multiplying by 2 in the second row only normalizes residues. Before multiplication the positive roots have residues 122 or 334.
- For type 114 two roots are odd and one is divisible by 2 exactly once. Put the even root third and take $b_1=(5+u_1)/2$, $b_2=(5+u_2)/2$ and four copies of $b_3=(5+u_3/2)/2$. The residues of $2b_i-5$ modulo 5 at the three positions are then 123 or 342, allowing interchange of the first two positions.

In each row multiply $2b_i-5$ by 3 modulo 5 to obtain the numerator residues $r_i$. Expanding according to multiplicity gives total numerator zero modulo 5 in every case. Substitution into
```math
40h=\sum_i(2b_i-5)^2-25\,\#\{i\}+8\sum_{i \lt k}(r_i r_k\bmod5)
```
verifies the constants in the table. The program also checks $0\le h\le5$ directly using the original deficit formula.

## 2. Bidirectional reflections and two residue vectors

Fix $p=3$ or $5$. For $|a|^2=p$ take the matrix $B=pI-2aa^{\mathsf T}$. Then $B^2=p^2 I$ and $B/p$ is a reflection preserving the parity of every coordinate.

- For $p=3$ take the four choices $a=(1,\pm1,\pm1)$.
- For $p=5$ take $(0,1,\pm2)$ and their cyclic permutations, giving six choices.

Each list gives all isotropic lines modulo $p$. Since $-N$ is a nonzero square at both primes, each representation admits exactly two reflections at each prime. Indeed, the determinant square class of the binary form on $x^\perp\bmod p$ is $1/N$, so it has two isotropic lines. Membership of $a$ in one of these lines is equivalent to $p\mid Bx$. The reflected vector remains primitive since $p\nmid N$ and the matrix is invertible at all other primes.

Put $m=3^\alpha,\ n=5^\beta$. Choose units $\lambda,\mu$ so that
```math
u=\lambda x\bmod m,\quad |u|^2\equiv2\bmod m,\qquad
v=\mu x\bmod n,\quad |v|^2\equiv1\bmod n.
```
Unit square roots modulo 3 and 5 lift one digit at a time. At each prime there are two choices differing by sign. We have $\mu\bmod5=\pm f$ and both targets allow simultaneous negation. For type 114 also record the position of the unique even root.

The program chooses one representative of $(u,v)$ under simultaneous coordinate permutations, simultaneous sign changes in corresponding coordinates and global negation of $u$. These operations also generate global negation of $v$. Specifically, try both overall signs of $u$. For each coordinate first make the centered representative of $v_i$ nonnegative. If it is zero, make $u_i$ nonnegative. Sort by $(v_i,u_i,[i\text{ is the even root position}])$ and take the lexicographically smaller of the two results. Denote the normalizing signed permutation by $G$. Transform the actual vector to $Gx$ and move the even root position accordingly.

To raise the state by one level, retain all new digits satisfying the norm congruence. There are $p^2$ choices each time. At least one coordinate is a unit. Once the other two digits are fixed, the linear equation for the digit in that coordinate has a unique solution.

## 3. Simultaneous compatibility of real directions and adjacent states

**First step.** At each state try up to $\alpha$ reflections with denominator 3 followed by up to $\beta-1$ with denominator 5. Begin in either direction at each prime and avoid immediate backtracking thereafter. For $B$ with denominator 3, $u$ becomes $Bu/3\bmod(m/3)$ and $v$ becomes $3^{-1}Bv\bmod n$. The rule for denominator 5 is analogous. Since we need $v\bmod5$ at the end, take only $\beta-1$ steps.

Check the positive-root conditions at every intermediate result. If all three coordinates are nonzero modulo 5, their absolute residues must be $1,1,2$. Take the dot product of each row of the product of reflection matrices with the initial direction. Its sign determines how taking the absolute value of the integer coordinate changes the residue. Use target 113 for type 111 and target 112 for type 114, requiring in the latter case that the even root have absolute residue 1. For each possible target exclude two antipodal regions of successful directions, each defined by three strict homogeneous linear inequalities. The program cuts these regions successively from four octants representing the antipodal pairs. Specifically, if adjacent vertex rays $a,b$ have dot products $s,t$ of opposite signs with a boundary normal, introduce a primitive ray in direction $|t|a+|s|b$. When removing the intersection of three inequalities, successively keep the pieces defined by the first failed inequality. All operations use integers.

**Second step.** The two available lines at each prime give four required moves. For each move the possible directions of the old and new states must intersect after transformation. If $p=3$, the new state is already determined modulo $m/3,n$. To restore modulus $m$, observe from
```math
B(u+mz)/3=Bu/3+(m/3)Bz
```
that the last digit can change only along the column space of $B\bmod3$. Thus there are just three candidates. Similarly denominator 5 gives only five candidates. Normalize each candidate as above. The actual transformation is $GB/p$. On lifting a level the program first checks the two moves for the prime whose exponent is increased. The state after each move, reduced by one digit, must occur at the preceding level.

For each direction polygon check whether every one of these four moves can connect it to a retained polygon. If any move has no candidate, delete the piece. Iterate to stability. The program uses boundary normals for a necessary test. If the target polygon lies across a boundary, the interiors do not intersect. We must allow global negation of the target since only one hemisphere is kept. Retaining a few disjoint pieces merely relaxes the conditions. Before proceeding to the next level record only whether at least one piece of each state survives.

These tests consider only direction regions with nonempty interior. Neither $3,6\bmod8$ can be a sum of two squares, so every actual candidate vector has all three coordinates nonzero and all sign tests are strict. For any finite number of sieving rounds fix the modular labels in the actual transformation tree. All signs remain unchanged in some open neighborhood. Within it we can avoid the finitely many cutting edges and their inverse images. Thus lower-dimensional boundaries cannot cause a genuine counterexample to be deleted.

## 4. Final graphs and axes of rotation

Start with $(m,n)=(3,5)$ and raise the exponent of just one prime at each step. Initial selection includes the move requirements when lifting from the previous level. Final selection includes direction clipping and compatibility of all moves. The lift order in the last two levels differs between the two types.

| Type 111 $m,n$ | Initial | Final | Type 114 $m,n$ | Initial | Final |
|---|---:|---:|---|---:|---:|
| 3, 5 | 6 | 6 | 3, 5 | 15 | 15 |
| 9, 5 | 39 | 39 | 9, 5 | 111 | 111 |
| 9, 25 | 867 | 849 | 9, 25 | 2571 | 2564 |
| 27, 25 | 7315 | 6472 | 27, 25 | 22719 | 22041 |
| 27, 125 | 123636 | 40679 | 27, 125 | 513708 | 298308 |
| 81, 125 | 155877 | 1435 | 81, 125 | 1617060 | 966990 |
| 81, 625 | 1510 | 1200 | 243, 125 | 3690265 | 3842 |
| 243, 625 | 1206 | 1152 | 243, 625 | 3897 | 3395 |

Finally discard all direction restrictions and connect states by modular information alone. Both final graphs have the following key property. **For each state, each of its two denominator-5 moves has exactly one surviving candidate with a unique transition matrix.** The denominator-3 moves are no longer needed.

Apply transformations with denominator 5 successively, starting in either direction and avoiding immediate backtracking. Write $A$ for the integer matrix just used and $B$ for the next, choosing a step with $BA\bmod5\ne0$. Both matrices have rank one modulo 5. The image line of the previous step is exactly the isotropic line that would reverse it. Distinct isotropic lines are not perpendicular, so the choice is possible. There are only finitely many states and possible previous matrices. Choosing in a fixed order must lead to a cycle.

Let $l$ be the cycle length and $F$ the product of its integer matrices. Then $Q=F/5^l$ is orthogonal. The program checks $\operatorname{tr}F\not\equiv0\bmod5$ for every starting point. Thus $Q$ has a nonintegral rational trace and cannot have finite order. Otherwise its trace, a sum of roots of unity, would be an algebraic integer, and a rational algebraic integer is an integer. Consequently $Q$ has one real eigenaxis and a conjugate pair of eigenvalues that are not roots of unity. The actual vector repeats this cycle while remaining an integer point on the same sphere, so it must recur. At the start of the cycle it must therefore lie on the real eigenaxis. A direction for this axis is
```math
(F_{32}-F_{23},F_{13}-F_{31},F_{21}-F_{12}).
```
Divide out the common factor of the coordinates. Since the actual representation is primitive, the resulting axis vector has squared norm $N$.

- Type 111 gives 74 candidate norms, the largest $`26\,729\,891`$. Substitution into the first three rows of the opening table, together with $0\le h\le5$, leaves 57 values of $h$ to check, the largest $`1\,336\,499`$.
- Type 114 gives 134 candidate norms, the largest $`325\,943\,894`$. Substitution into the last row of the opening table requires only the additional checks $14,20,26,134,1490,5186,6704,195362$.

All 65 deficits can be realized directly with at most three numerators. In three positions enumerate the residues $r_i\in[0,4]$ whose sum is divisible by 5, writing $b_i=r_i+5a_i$. By the original formula the deficit equals that of the residue triple plus
```math
\sum_i\left(r_i a_i+5\binom{a_i}{2}\right).
```
If the remaining required difference is $t\ge0$, it suffices to enumerate each $a_i$ up to $\lfloor\sqrt{2t/5}\rfloor+2$. Use the sum of the first two terms to look up the third and verify the result with the original formula. Zero numerators can be deleted directly. Removing a numerator equal to 5 also preserves both the deficit and the residue. This eliminates every candidate counterexample and proves the theorem.

## 5. Independent reproduction

Run the following commands in `lab/native/joint` with assertions enabled. Use Python 3.9 or later and g++ with support for C++17, OpenMP and signed 128-bit integers. The [verification program](../../../lab/native/joint/d5verify.py) in that directory calls the [integer sieve](../../../lab/native/joint/d5proof.cpp) and [direction clipping functions](../../../lab/native/joint/cones.hpp). For the type 111 graph alone append `111` to the command. Only the first summary below should appear.

~~~powershell
python -B -X utf8 d5verify.py
~~~

The program temporarily compiles the sieve shared by both models, then rebuilds both final graphs from the first level. It requires neither old graphs nor the previous checks up to a million. Each row of a final graph begins with the state index. For each of the two directions at 3 followed by the two at 5, it lists all candidate destination indices and the nine entries of $GB$. Python reads each row, checks uniqueness, traces all starting points and verifies cycle traces, axis norms and constructions in the original formula. On success the two summary lines begin with the following numbers in order.

~~~text
111 1152 74 26729891
114 3395 134 325943894
~~~

The integer ranges for the direction sieve admit a priori bounds. Each matrix row used for sign tests has length at most $D=3^5\cdot5^3=30375$. Each polygon vertex is the primitive vector obtained by reducing the cross product of two original boundary normals. Its length is at most $D^2<2^{30}$. Edge clipping uses signed 128-bit integers for temporary linear combinations, reducing before storage. Even with the factor 5 from one reflection, the compatibility dot products are at most $5D^3$ in absolute value. Cycle products use Python's arbitrary-precision integers.
