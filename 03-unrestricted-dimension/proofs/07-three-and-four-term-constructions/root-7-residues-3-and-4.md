# Four terms for residues 3 and 4 on the square-root-of-7 lattice

**Theorem.** For every $`j\in\{3,4\}`$ and every integer $h\ge0$ there are at most four positive integer numerators $b_i$, taking at most three distinct values, such that
```math
\sum b_i=7m+j,\qquad
7\binom m2+mj-\sum_{i \lt k}\lfloor b_i b_k/7\rfloor=h .
```
Deleting a numerator 7 leaves the residue and the deficit unchanged. Zero numerators introduced temporarily during enumeration may also be deleted. For $h=-1$ the two residues also admit $(2,4,4)$ and $(3,3,5)$, respectively.

The first eight rows of the [earlier seven-term proof](../08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md) already use only multiplicities $111$ or $112$. To lower the bound to four terms we need only handle the cases where $h$ is 10 or 13 modulo 15. Section 2 splits residue 10 according to the exponent of $5$, and Section 3 splits residue 13 according to the residue modulo 11.

## 1. The positive-root condition

Let $`e\in\{1,2\}`$. For three positive odd integers $t_1,t_2,t_3$ take the numerators $(7+t_i)/2$ with multiplicities $1,1,e$. Put $\delta=1$ for $j=3$ and $\delta=-1$ for $j=4$. Expand the least nonnegative representatives of $4\delta t_i\bmod7$ with the same multiplicities to obtain $r_a$. As in [Section 1 of the original proof](../08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md) it suffices to have
```math
\sum r_a\equiv3\bmod7,\qquad
t_1^2+t_2^2+e\,t_3^2=56h+c,\qquad
c=49(2+e)-48-8\sum_{a \lt b}(r_ar_b\bmod7).
```
Both residues use the same congruences since $4j(7-j)=48$ and simultaneous negation preserves all products. For the actual directions we must treat the eight octants separately.

In each row below first put $N=(56h+c)/e$. For $e=1$ we have $N\equiv3\bmod8$, and for $e=2$ we have $N\equiv2\bmod4$. There exists a primitive integer three-square representation $|x|^2=N$ by [Gauss's primitive three-square theorem](https://www.ias.edu/sites/default/files/video/jean.pdf#page=2) or the [lemma on primitive representations](root-3-four-term-construction.md). In the first case all three roots are odd. Take $t_i=|x_i|$. In the second case exactly one root is even. Put one odd root last and take
```math
t=(|x_1+x_2|,\ |x_1-x_2|,\ |x_3|).
```
Again all three roots are positive and odd, and the weighted sum of squares is $2N$.

For $h\ge5$ the following rows are the first eight rows of [Section 2 of the original proof](../08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md), whose finite verification also applies here.

| $h\bmod15$ | $e$ | $c$ |
|---|---:|---:|
| 1, 4 | 1 | 75 |
| 2, 5 | 1 | 19 |
| 8, 14 | 2 | $-36$ |
| 3, 9 | 2 | 124 |
| 6, 12 | 2 | $-44$ |
| 7 | 2 | $-4$ |
| 0 | 2 | 52 |
| 11 | 2 | 132 |

For $0\le h\le4$ take the following numerators for the two residues.

| $h$ | $j=3$ | $j=4$ |
|---:|---|---|
| 0 | 3 | 4 |
| 1 | 2, 8 | 3, 8 |
| 2 | 1, 9 | 2, 9 |
| 3 | 10 | 1, 10 |
| 4 | 6, 11 | 11 |

## 2. Two cases for $h\equiv10\bmod15$

Put $e=1,c=75$, so $N=56h+75\equiv2\bmod3$, $5\mid N$ and $N\equiv5\bmod7$. The target $\delta t\bmod7$ is a permutation of $015$ or $222$. Use the ordinary three-square matrix tables and signed permutations of the [commuting-square sieve](../08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md) with a modified treatment of directions modulo 5.

**First case, $5\parallel N$.** Start with a primitive vector $x$ of norm $N$. Record $\delta x$ modulo 7 and the projective vectors modulo $3^\alpha$ and modulo 5. The label at 5 is an isotropic line represented by a nonzero vector. It is the only isotropic line in $x^\perp\bmod5$, so there is just one required move of denominator 5. The result is still primitive, since otherwise its norm would be divisible by 25. Denominators 3 and 7 each admit two moves because $-N$ is a nonzero square at both primes.

**Second case, $25\mid N$.** Start instead with a primitive vector $x$ of norm $N/25$. Now $N/25\equiv3\bmod8$ and the primes 3 and 7 still split. Record $5\delta x$ modulo 7 and the projective vector modulo $3^\alpha$, omitting the label modulo 5. First try $5x$, then try $Bx$ for each of the six numerator matrices of denominator 5 satisfying $B^\mathsf TB=25I$. All these vectors are integral with odd coordinates and norm $N$. The six extra tests are used only for directional clipping. The graph requires continuation only for moves of denominator 3 or 7.

For both cases the directional check first follows paths of denominator 3 for zero to $\alpha$ steps without immediate backtracking, then tries zero or one step of denominator 5. In the first case the current label determines the available move of denominator 5. In the second case any transformation of denominator 5 may be applied to five times the current vector. At every step check $\delta t\bmod7$ using the actual signs in the eight octants.

### Testing both diagonals when interchanging steps

The [program](../../../lab/native/joint/d734diamond.cpp) lists every signed permutation attaining the same minimal state. If an actual integer representation realizes an edge, the inverse transformation is valid as well. Thus require a reverse edge with numerator matrix equal to the transpose of the original one. Two moves at distinct primes can be interchanged. See [Section 4 of the original proof](../08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md) for the matrix identity and divisibility. The argument still applies when only one move remains modulo 5. After interchanging the steps, divisibility must hold for the step of denominator 5, so it can only use that move.

Specifically, suppose an edge at the prime $p$ leads from the source region $X$ to $Y$. For every required direction from $Y$ at a different prime $q$ there must be a final region $Z$ and another intermediate region $U$ satisfying
```math
X\xrightarrow{p}Y\xrightarrow{q}Z,\qquad X\xrightarrow{q}U\xrightarrow{p}Z .
```
The two paths must have the same integer matrix product. The regions $X,Z$ must be directionally compatible under that transformation, and $Y,U$ must also be compatible under the transformation that first returns to $X$ and then moves to $U$. Test compatibility by the necessary condition of strictly positive dot products between inward boundary normals and vertices of the other region. Actual integer paths satisfy the conditions on both diagonals. Delete edges that fail them, then delete any region missing a required direction. Repeat to stability.

Both cases start at $\alpha=1$ and increase one level at a time to 7. Apply the interchange conditions above at each level with $\alpha\ge3$. Finally check uniqueness at each step and the cycle axes along both directions of denominator 3. The first case has 1788 states and 86 candidate axis norms, the largest being 4105205. The second has 8 states and 4 candidate axis norms, the largest being 131. In the second case multiply the axis norm by 25 to obtain $N$. Substituting into the respective divisibility conditions and checking $h\bmod15$ leaves in the first case
```math
10,\ 40,\ 220,\ 505,\ 1180,\ 2680,\ 29605,
```
and no candidate deficits in the second.

## 3. Three cases for $h\equiv13\bmod15$

Choose any row in which $h$ satisfies the second column. A prime again splits if $-N$ is a nonzero square there. The target digits represent $\delta t\bmod7$. For $e=1$ they may be permuted arbitrarily, and for $e=2$ only the first two may be interchanged.

| $(e,c)$ | $h\bmod11$ | Split primes | Target | $f$ |
|---|---|---|---|---:|
| $(1,3)$ | 3, 4, 5, 7, 10 | 3, 5, 7, 11 | 166 | 3 |
| $(1,75)$ | 1, 4, 8, 9, 10 | 3, 7, 11 | 015, 222 | 2 |
| $(2,124)$ | 0, 1, 2, 6, 9 | 5, 7, 11 | 022, 150 | 1 |

The three rows together cover all residues modulo 11. In the last row $3\mid N$ as well. Thus for a primitive representation the nonzero vector modulo 3 gives a unique extra reflection. This move is used only to test directions, so even if the reflected vector loses primitivity when $9\mid N$, the argument is unaffected.

**How many classes admit three terms?** The rows with $e=1$ in the earlier table in Section 1 cover $`h\bmod15\in\{1,2,4,5\}`$, and both cases of Section 2 together cover $h\equiv10\bmod15$. For $h\equiv13\bmod15$ the first two rows here also cover $`h\bmod11\in\{1,3,4,5,7,8,9,10\}`$. This gives $5\cdot11+8=63$ classes modulo 165. The small deficits and those needing individual verification after the cycle check also require at most three terms. See Sections 1 and 4 and the [direct check of the earlier table](../08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md).

### Recording all split primes simultaneously

Use the reflection table from [Section 3 of the four-term construction for residue 0](root-7-residue-0.md) with integer matrix $D$ and denominator $p$. Each label modulo $3^\alpha,5^\beta,7^\gamma,11$ is a unit multiple of the actual vector $x$. At split primes normalize the corresponding squared norms to $2,4,6,10$, respectively. Omit the label modulo 5 in the second row. In the third row keep only one digit at 3, a nonzero isotropic label.

Here the multiplier at 7 is **prescribed to be $\delta f\bmod7$**. The table gives $f^2N\equiv6\bmod7$, so this multiplier lifts uniquely one digit at a time. At the other three primes allow independent overall signs. The label at 7 can only undergo the same signed permutation as the actual vector. For $e=2$ also record the position of the unique even root.

Reflect using each of the two available isotropic lines at a split prime. If the label there is $u\bmod p^k$, then $Du/p$ is determined modulo $p^{k-1}$. To restore the last digit try just $p$ candidates along the image line of $D\bmod p$. Transport the other labels simultaneously by $p^{-1}D$ and apply the signed permutation $G$ normalizing the state to all of them. The actual transition matrix is $GD/p$. Since $p\nmid N$ the split moves preserve primitivity.

### Keeping all eight actual octants

At each state try zero or one step of denominator 11, then at most $\alpha$ steps of denominator 3, $\beta$ of denominator 5 and $\gamma-1$ of denominator 7, in order. At each split prime include both initial directions and avoid immediate backtracking. In the third row there is only one extra move of denominator 3. In the second row take $\beta=0$.

At the end of each path at least one digit remains at 7. Use $f^{-1}$ to remove the normalization factor and compute the residues of the three linear forms as in Section 1. The program enumerates all eight real sign patterns, checks $c$ and the sum of residues by the original formula, and removes the intersection of the three open homogeneous half-spaces for each successful pattern. Roots of residue zero require no sign test. All three output roots are odd, so for finitely many sieve steps we can perturb the real direction slightly to avoid all cutting planes and their preimages without changing whether the construction succeeds.

Use the polygon sieve of [Section 4 of the four-term construction for residue 0](root-7-residue-0.md), here allowing intersection only with the same orientation. Require compatible successors for each region in both directions at every split prime. Iterate to stability. Start with one digit at each modulus. At each one-digit lift enumerate only the $p^2$ lifts satisfying the norm congruence of the label. Both moves at the prime being lifted must be able to reach surviving states on reduction to the previous level.

| $c$ | Primes lifted in order | Final graph states | Cycle prime $p$ | Axis norms | Largest axis norm |
|---:|---|---:|---:|---:|---:|
| 3 | 3, 3, 3 | 1341 | 3 | 63 | 39371 |
| 75 | 7, 3, 3 | 818 | 3 | 59 | 58043 |
| 124 | 7, 5 | 1241 | 5 | 47 | 223926 |

The first row has just one target, and the sieve uses four split primes simultaneously. When lifting the modulus from 3 to 9 the program selects 62496 states initially and retains 1417 after the directional sieve. After two further lifts, each of the eight split moves at each of the 1341 final states has a unique successor and matrix.

## 4. Cycle axes and direct solutions

In each graph follow both directions at the specified prime without immediate backtracking after a step. Section 2 uses the [directed-state check in the original program](../../../lab/native/joint/d734verify.py) and Section 3 uses the [new program](../../../lab/native/joint/d734four.py). The latter also checks $T^\mathsf TT=p^2I$ for the matrices used. For consecutive edges with integer matrices $J,K$ it takes the first available edge satisfying $KJ\not\equiv0\bmod p$. In the final graphs uniqueness in both directions used has been verified at every state.

The state and the previous matrix range over finite sets, so the path eventually cycles. For every starting point, if the cycle has length $s$ and integer matrix product $F$, the program checks $\operatorname{tr}F\not\equiv0\bmod p$. Thus the orthogonal matrix $F/p^s$ has rational nonintegral trace and infinite order. Repeated traversal keeps the actual vector among the lattice points of a fixed sphere, so it must repeat and can only lie on the real eigenaxis. A primitive axis vector gives the squared norm of the primitive representation. See [Section 5 of the four-term construction for residue 0](root-7-residue-0.md) for the full argument.

Substituting $h=(eN-c)/56$ and checking the corresponding congruences gives, for the three rows of Section 3 respectively,
```math
\{73,223,703\},\qquad \{103,163,208\},\qquad \{13,28,88,163,178\}.
```
Adding the seven deficits from Section 2 and removing duplicates leaves 17 values. For each deficit and each residue the program finds a solution with three numerators and checks it in the original floor formula. For the largest deficit $29605$ the two solutions are $(5,23,647)$ and $(13,68,644)$, respectively. This completes the proof for both residues.

## 5. Reproducing the computation

The computation for the five additional cases has two parts.

- [d734four.py](../../../lab/native/joint/d734four.py) and [d734four.cpp](../../../lab/native/joint/d734four.cpp) handle the three sieves modulo 11 and the overall verification.
- [d734diamond.cpp](../../../lab/native/joint/d734diamond.cpp) and [d734verify.py](../../../lab/native/joint/d734verify.py) handle the two commuting-square checks for denominator 5, cycle verification and direct solutions.

Run the commands in [lab/native/joint](../../../lab/native/joint) with [cones.hpp](../../../lab/native/joint/cones.hpp) and [direction.hpp](../../../lab/native/joint/direction.hpp) in the same directory. Use g++ with signed 128-bit integer support and the standard library of Python 3.9 or later. Keep assertions enabled.

~~~powershell
python -B -X utf8 d734four.py
~~~

The program compiles in a temporary directory, rebuilds the five additional graphs from the first level on a single thread, and checks all deficit residues modulo 825, the cycle axes and direct solutions for the 17 deficits. The last line should read

~~~text
OK 17 29605
~~~

The graphs of the first eight rows of the earlier proof can be reconstructed separately using the [reproduction instructions in the original proof](../08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md). The new program only checks the range of those eight rows and needs no earlier graph files.

Before converting directional vertices and normals to compressed integers, the commuting-square program asserts that components have absolute value less than $10^9$ and dot products have absolute value less than $3\cdot10^{18}$. For the three sieves modulo 11, row lengths of the sign-test matrices are at most $11\cdot3\cdot25\cdot7=5775$ before taking sums and differences and increase by a factor of at most $\sqrt2$ afterwards. Each vertex ray is obtained by reducing the cross product of two original boundary normals, so its length is bounded by the square of the preceding bound for the normal length. Compatibility dot products fit in signed 64-bit integers. Edge clipping and cross products use 128-bit intermediate values, and cycle products use Python's arbitrary-precision integers.
