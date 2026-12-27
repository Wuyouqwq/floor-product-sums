# From six entries to four by sieving for residues 2 and 3 on the lattice with denominator √5

The [three-entry theorem](../07-three-and-four-term-constructions/root-5-residues-2-and-3.md) now covers every nonnegative deficit $h$ for $j=2,3$. The smallest deficit requiring exactly three numerators in both columns is $6$. The earlier six-entry and four-entry proofs here show how changing multiplicities shortens the numerator list. We also call the deficit $h$ the height.

**To check the four-entry proof**, start with the row selection table in Part III, Section 1. For the old labels consult Part I, Sections 1 and 3. The entries “Supplement 28” and “Supplement 52” also require Part II. The new graphs A and B appear in Part III, Sections 2 and 3. The program in Part I, Section 4 also recomputes both supplementary rows. Each part has its own numbering. Unqualified section references are to the current part.

## Part I. Six-entry bound and direction sieve

**Theorem.** For every $`j\in\{2,3\}`$ and integer $h\ge0$, there exist at most six positive integer numerators taking at most three distinct values and satisfying
```math
\sum_i b_i=5n+j,\qquad
5\binom n2+nj-\sum_{i \lt k}\left\lfloor b_i b_k/5\right\rfloor=h.
```

The two columns share one set of tests. We first construct numerators using three-square representations and then restrict potentially failing norms to finite tables. Substitution into the corresponding conditions leaves just 74 distinct heights to check separately, the largest being 3766.

### 1. Construction and residue coverage

Take three positive odd integers $t_i$. For each, take $m_i$ copies of $(5+t_i)/2$ as numerators. The residues of the numerators modulo 5 are $3t_i\bmod5$. After expanding by multiplicity denote them by $r_1,\dots,r_s$. If $\sum r_i\equiv j\bmod5$, multiplying the original equation by 40 and expanding shows that it suffices to have
```math
\sum_{i=1}^3m_i t_i^2=40h+c,\qquad
c=25s-24-8\sum_{i \lt k}(r_i r_k\bmod5).
```
The table gives parameters for $j=3$. The last column lists the residues of the three $t_i$, with positions of equal multiplicity interchangeable. For $j=2$ negate both $f$ and the last column. This changes the residue of the numerator sum modulo 5 to 2 and preserves all product residues.

| Test | Three-square norm $N$ | $f$ | $m$ | $c$ | $t_i\bmod5$ |
|:---:|---:|---:|:---:|---:|:---:|
| 124 A | $40h-21$ | 2 | 111 | $-21$ | 123 |
| 124 B | $20h-69$ | $-1$ | 222 | $-138$ | 134 |
| 28 | $20h+14$ | 2 | 211 | 28 | 104 |
| 52 | $20h+26$ | 1 | 211 | 52 | 202 |
| 68 | $20h-34$ | 1 | 211 | $-68$ | 113 |
| 112 | $40h-29$ | $-1$ | 111 | $-29$ | 344 |
| 131 | $40h-131$ | $-2$ | 221 | $-131$ | 342 |
| 74 | $40h-74$ | 1 | 411 | $-74$ | 212 |
| Supplement 28 | $20h-14$ | $-1$ | 211 | $-28$ | 421 |
| Supplement 52 | $20h-26$ | $-2$ | 211 | $-52$ | 243 |

Select rows by the following conditions. Parentheses list the primes used to build the graph in the order also used for lifting below.

- For $h\equiv2\bmod3$ take 124 A, and for $h\equiv4\bmod6$ take 124 B. Both use $(3,5)$.
- For $h\equiv0\bmod3$ consider $h\bmod7$. For residues 1 and 4 take 28, for 0, 2 and 6 take 52, and for 3 and 5 take 68. All use $(3,5,7)$.
- All remaining cases have $h\equiv1\bmod6$. If $`h\bmod11\in\{2,4,5,6,10\}`$ take 112 with $(3,5,11)$. If $`h\bmod7\in\{0,4,5\}`$ one can also take 112 with $(3,5,7)$. If $`h\bmod7\in\{2,3\}`$ take 131 with $(3,5,7)$.
- For the remaining cases use the table below, building all graphs with $(7,5,11)$. For 74 and the two supplementary rows also record information modulo 3.

| $h\bmod7$ | $h\bmod11=0$ | 1 | 3 | 7 | 8 | 9 |
|---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1 | Supplement 28 | 124 A | 28 | 124 A | 124 A | 28 |
| 6 | Supplement 52 | 52 | 74 | 74 | 52 | 52 |

The two cells “Supplement 28” and “Supplement 52” for residue 0 modulo 11 use the proof in Part II, moving the root of multiplicity 2 to the first position. They correspond to $c=-28,-52$ and must be distinguished from $c=28,52$ in this section. We discuss the other rows first and recompute both supplements during verification.

Apart from the two supplementary rows, each row satisfies $N>0,\ 3\nmid N,\ f^2N\equiv1\bmod5$ in its range of application. Multiplicities 111 and 222 have $N\equiv3\bmod8$, 211 has $`N\bmod8\in\{2,6\}`$, 221 has $N\equiv5\bmod8$ and 411 has $N\equiv6\bmod8$. Legendre's three-square theorem gives an integral representation $|x|^2=N$ and we can arrange for the roots to have greatest common divisor 1. For the proof of primitivity see [Section 3 for denominator 6](root-6-residues-2-and-4-eight-terms.md). Below $A,B,C$ always denote a permutation of the **absolute values** of the three coordinates. All sign tests act on the actual roots. Only the residue conditions use the multiplier $f$.

- Tests 124 and 112 take the absolute values directly as $t_i$. Sorting the three residues $f|x_i|\bmod5$ must give the test label.
- Tests 28, 52 and 68 require odd $C$ and $A>B$. Take $t=(C,A+B,A-B)$. Then $A,B$ have opposite parity and the weighted sum of squares equals $2N$. The three tests require $(fA,fB,fC)\bmod5$ to equal $(-1,\pm1,2)$, $(1,\pm1,2)$ and $(2,\pm1,1)$, respectively.
- Test 131 requires odd $C$, even $A>B$ and $(fA,fB,fC)\equiv(1,\pm2,1)\bmod5$. Take $t=((A+B)/2,(A-B)/2,C)$. Since $N\equiv5\bmod8$, the even roots have residues 0 and 2 modulo 4, so both half-sums and half-differences here are odd. The weighted sum of squares equals $N$.
- In test 74 take the unique even root as $C$ and require $(fC,fA,fB)\equiv(-1,1,2)\bmod5$. Put $t=(C/2,A,B)$. From $N\equiv6\bmod8$ we get $C\equiv2\bmod4$, so all three entries are odd and the weighted sum of squares equals $N$.

Substitution gives each row of the opening table. Success depends only on normalized positive-root residues, size comparisons and parity conditions, so both values of $j$ can use the same final graph.

### 2. Direction sieve with residue labels

Follow the [proof for residue 0 with denominator 5](root-5-residue-0-six-terms.md). Write the primes used to build a graph as $(P,5,q)$, omitting $q$ in the two-prime case. In each row one checks that for every graph prime $p$, the number $-N$ is a nonzero square modulo $p$.

For any signed primitive representation $x$ record
```math
u=\lambda x\bmod P^\alpha,\qquad v=\mu x\bmod5^\beta,\qquad w=\nu x\bmod q,
```
Choose units to normalize the three squared norms to $P-1,1,q-1$, respectively, fixing $\mu\equiv f\bmod5$. Unit square roots lift one digit at a time. When $q$ is absent omit $w$. The vectors $u,w$ can be negated globally and independently. The signs of $v$ must agree with the actual direction, so the program retains all eight octants. Apply permutations and sign changes simultaneously to all labels and the actual vector. Also record the unique even position for 211 and 411 or the unique odd position for 221.

For $p=3,5,7,11$ take signed permutations of $(1,1,1),(1,2,0),(1,2,3),(3,1,1)$, respectively. Removing duplicates by isotropic line modulo $p$ gives $p+1$ representatives $a$ in each case. Use the reflection matrix
```math
D=pI-\frac{2p}{a\cdot a}aa^{\mathsf T}.
```
If $a\cdot x\equiv0\bmod p$, then $Dx/p$ is an integral representation of the same length. Exactly two directions are available because $x^\perp$ is a split nondegenerate binary form modulo $p$. Primitivity is preserved at each step since $p\nmid N$ and the transformation is invertible at every other prime. For 7 we have $a\cdot a=14$, and modulo 2 the matrix $D$ interchanges the two odd positions in $a$. Move the parity mark accordingly. All other matrices reduce to the identity modulo 2.

At each state first take zero or one reflection with denominator $q$, then up to $\alpha$ with denominator $P$ and finally up to $\beta-1$ with denominator 5. Choose either initial direction on each segment and avoid immediate backtracking thereafter. At each reflection the label for its own prime loses one digit through division by $p$. Update the remaining labels by modular inverses. Thus $v\bmod5$ is known at every point.

**Extra condition for 74.** Here $N\equiv2\bmod3$. Also record $\ell=\pm x\bmod3$, consisting of one zero and two entries $\pm1$ up to global negation. Graph moves send this to $\pm D\ell\bmod3$. Before the short paths above we may insert a reflection with denominator 3. Of the choices $a=(1,\pm1,\pm1)$ exactly two satisfy $a\cdot\ell\equiv0\bmod3$. Check both directions and the case with no inserted reflection. This denominator-3 step only removes success regions. The final graph still uses just 7, 5 and 11.

If all three coordinates of the current $v\bmod5$ are nonzero, two are congruent to $\pm1$ and one to $\pm2$. Orient the three current root forms to have normalized residues $1,1,2$ and denote them by $X,Y,Z$. The success conditions in Section 1 become unions of the following strict linear conditions.

- Test 124 requires opposite signs for $X,Y$ and $Z>0$. Test 112 requires all three forms positive.
- Both 28 and 52 require $Z$ to correspond to an odd root and satisfy $Z>0$. Test 28 further requires $X+Y<0$, and 52 requires $X+Y>0$. These specify that the entry of larger absolute value among $X,Y$ is negative or positive, respectively.
- Test 68 requires one of $X,Y$ to correspond to an odd root and be positive, with the other smaller in absolute value than $Z$.
- Test 131 requires one of $X,Y$ to correspond to an odd root and be positive, with the other greater than $|Z|$.
- Test 74 requires the unique even root to correspond to one of $X,Y$. That form must be strictly negative and the other two strictly positive.

Successively cut the success regions from the direction polygon in each octant. A zero root has zero residue modulo 5, so no sign test is made there. The roots compared in 28, 52 and 68 have opposite parity. In 131 their residues modulo 4 differ. Equality cannot occur in an actual comparison.

At each lifting step retain all $p^2$ digit extensions satisfying the norm congruence. First check that the two moves for this prime can return to the preceding level. For moves at the same level each move from a given state has at most $p$ destinations. Indeed the lost digit can be restored only along the one-dimensional column space of $D\bmod p$ and all other primes' labels are fully determined. Renormalize the destination by a signed permutation $G$, so the actual vector undergoes $GD/p$. For each polygon require the image under every required move to intersect a surviving destination polygon with matching orientation. The program tests a necessary condition for interior intersection using the boundary normals of both polygons, eliminating failures until stable.

Every sign test for a genuine counterexample is strict. Fix the labels encountered in any finite number of rounds. All signs are unchanged in an open neighborhood of the actual direction. Avoiding the finitely many cutting edges and their inverse images simultaneously in this neighborhood gives a tree of directions compatible at every round. Thus even when the actual point lies on a cutting edge, testing only interior intersections cannot remove a genuine counterexample.

### 3. Cycle axes and back-substitution

After sieving retain only states with at least one surviving direction region. Temporarily drop all direction constraints and enumerate same-level transitions again. In each final graph below, every required move at every state has exactly one destination and one transition matrix.

Fix a graph prime $p$. Start in either direction. If the preceding integer matrix is $A$, take the next step $B$ satisfying $BA\not\equiv0\bmod p$ to avoid immediate backtracking. There are finitely many combinations of state and previous matrix, so a cycle is inevitable. Let $l$ denote its length and $F$ the product of integer matrices in order of action. The program checks $\operatorname{tr}F\not\equiv0\bmod p$ for every cycle. Thus $F/p^l$ is orthogonal with nonintegral rational trace and cannot have finite order. Its conjugate eigenvalues are not roots of unity, so finite orbits must lie on its real eigenaxis.

The orbit of an actual representation consists of integer points of the same norm. It is finite and preserves primitivity. Hence $N$ equals the squared norm of a primitive integer vector on the real eigenaxis. Take
```math
(F_{32}-F_{23},F_{13}-F_{31},F_{21}-F_{12})
```
and divide by the greatest common divisor of the coordinates to obtain this vector. See the [cycle proof for residue 0](root-5-residue-0-six-terms.md). In verification, extracting the axis norms separately for each prime of the same final graph gives identical sets.

The graph primes determine the lifting order in the next table. The initial 1 means that every modulus starts at the first power. Each subsequent digit multiplies the corresponding modulus by that prime once more.

- For $(3,5)$ use 13535353, ending at $243,625$.
- For $(3,5,7)$ and $(3,5,11)$ use 135353. The first two final moduli are $81,125$.
- For $(7,5,11)$ use 1557. The first two final moduli are $49,125$.

| Test | Graph primes | Final states | Axis norm count | Largest axis norm | Heights to check |
|:---:|:---:|---:|---:|---:|---:|
| 124 A and B | 3, 5 | 939 | 81 | 728921 | 16, 18 |
| 28 | 3, 5, 7 | 330 | 24 | 10421 | 3 |
| 52 | 3, 5, 7 | 512 | 31 | 11861 | 7 |
| 68 | 3, 5, 7 | 1010 | 45 | 250661 | 5 |
| 112 | 3, 5, 11 | 1389 | 83 | 118421 | 9 |
| 112 | 3, 5, 7 | 1445 | 77 | 3036806 | 7 |
| 131 | 3, 5, 7 | 4546 | 149 | 2776889 | 4 |
| 124 A | 7, 5, 11 | 420 | 48 | 42286 | 1 |
| 28 | 7, 5, 11 | 2237 | 103 | 4210729 | 0 |
| 52 | 7, 5, 11 | 2790 | 130 | 146214 | 5 |
| 74 | 7, 5, 11 | 5066 | 122 | 75389 | 1 |
| Supplement 28 | 7, 5, 11 | 1538 | 50 | 45366 | 1 |
| Supplement 52 | 7, 5, 11 | 1470 | 54 | 126726 | 0 |

In each row substitute all axis norms into the formula for $N$ and the congruence conditions. Combining and deduplicating gives 74 heights, the largest 3766. For each height and both values of $j$ enumerate three residues $r_i\in[0,4]$ and put $b_i=r_i+5a_i>0$. Relative to the residue triple, the deficit increases by
```math
\sum_i\left(r_i a_i+5\binom{a_i}{2}\right).
```
For a remaining difference $t\ge0$ it suffices to enumerate each $a_i$ up to $\lfloor\sqrt{2t/5}\rfloor+2$. Using the first two terms to determine the third gives three positive numerators in every case. Substituting them into the original equation verifies every solution. Thus no counterexample exists and the theorem follows.

### 4. Full reproduction

Run all reproduction commands in this article from `lab/native/joint`. Use Python 3.9 or later and g++ with support for C++17 and signed 128-bit integers. Leave assertions enabled. Parts I and II also require OpenMP.

The [back-substitution script](../../../lab/native/joint/d523axis.py) compiles the [two-prime program](../../../lab/native/joint/d5proof.cpp), [three-prime program](../../../lab/native/joint/d523proof.cpp), [program for test 74](../../../lab/native/joint/d523f.cpp) and [program for the two supplementary rows](../../../lab/native/joint/d5four.cpp). They share [cones.hpp](../../../lab/native/joint/cones.hpp).

~~~powershell
python -B -X utf8 d523axis.py
~~~

The script first checks the construction constants, prime conditions and complete coverage modulo $6\cdot7\cdot11=462$. It then compiles the programs in sequence in a temporary directory and rebuilds all final graphs from the first level without old data. Each summary line gives the file prefix, final state count, number of axis norms, maximum axis norm, number of heights to check and largest such height, in that order. On success the final line reads

~~~text
OK 462 74 3766
~~~

We can bound the numerical ranges a priori. In the two-prime program the boundary normals have length at most $3^5\cdot5^3=30375$. In the three-prime program the matrix rows have length at most $81\cdot25\cdot11=22275$ and the normals are at most sums or differences of two orthogonal rows, so their lengths do not exceed $\sqrt2\cdot22275$. For test 74 the boundary normals have length at most $D=3\cdot11\cdot49\cdot25=40425$. A primitive vertex is a reduced cross product of two normals and has length at most $D^2=1634180625<2^{31}$. Compatibility dot products have absolute value at most $11D^3$, so 64-bit integers suffice. Use signed 128-bit integers for intermediate products and cross products in clipping. For bounds on the two supplementary rows see the four-prime argument in Part II. Cycle matrices use Python's arbitrary-precision integers.

## Part II. Four-prime supplement with one extra reflection

Part I uses this part only in two cells with $h\equiv1\bmod6$. Part III will use the wider range in the following table. The four primes play different roles. The primes 7, 5 and 11 supply moves in the final graph. We use 3 just once for an additional reflection in the success test. Thus even $9\mid N$ requires no separate branch.

### 1. Two sets of admissible heights

**Supplementary result.** For $j=2,3$ and $h\ge0$, if the three congruence conditions in either row of the table hold simultaneously, at most four positive integer numerators taking at most three distinct values satisfy the equation in Part I.

| Label $k$ in this part | $h$ modulo 3 | $h$ modulo 7 | $h$ modulo 11 | $N$ | Multiplier $f$ for $j=2$ | $(fA,fB,fC)$ modulo 5 |
|---|---|---|---|---|---:|---|
| 28 | 1 | 1, 2, 4 | 0, 1, 3, 6, 10 | $20h-14$ | 1 | $(1,\pm2,1)$ |
| 52 | 1 | 3, 4, 6 | 0, 4, 5, 6, 8 | $20h-26$ | 2 | $(3,\pm1,1)$ |

Here $k$ denotes “Supplement $k$” in Part I. The actual constant is $-k$. This table gives $j=2$ first, reversing the convention of the row selection table in Part I. For $j=3$ negate the multiplier $f$, keeping the same normalized target. Both rows satisfy $N>0$, $N\equiv2\bmod4$, $3\mid N$ and $f^2N\equiv1\bmod5$. The columns modulo 7 and 11 list exactly the cases in which $-N$ is a nonzero square.

By [Gauss's primitive three-square theorem](https://www.ias.edu/sites/default/files/video/jean.pdf#page=2) take a primitive integral representation of $|x|^2=N$. Exactly one coordinate is even. Write $A,B,C$ for a permutation of the absolute coordinates. If $C$ is odd, $A>B$ and the last column holds, take
```math
(t_1,t_2,t_3)=(A+B,A-B,C).
```
Use multiplicities $1,1,2$ in that order. The three numbers are positive and odd with weighted sum of squares $2N=40h-k$. For $j=2$ the two rows give $t_i\bmod5$ equal to 341 and 123, respectively, allowing an interchange of the first two positions. For $j=3$ negate all residues. Take $b_i=(5+t_i)/2$ and set $r_i=b_i\bmod5$. Substitution of $r_i\equiv3t_i\bmod5$ verifies
```math
\sum r_i\equiv j\bmod5,\qquad
25\cdot4-4j(5-j)-8\sum_{i \lt l}(r_i r_l\bmod5)=-k.
```
Expanding the original equation shows that this gives precisely the required deficit.

### 2. Three split primes and an extra reflection

Put $m=7^\alpha,\ n=5^\beta$. Use the signed permutations, direction clipping and neighbor compatibility sieve from the [full-column proof for residue 0](root-5-residue-0-six-terms.md). Here we record simultaneously
```math
 u=\lambda x\bmod m,\quad v=\mu x\bmod n,\quad w=\nu x\bmod11,\quad \ell=\pm x\bmod3 ,
```
with the first three squared norms normalized to $6,1,10$, respectively, and $\mu\equiv f\bmod5$ fixed. Record also the unique even coordinate position. The overall signs of $u,w,\ell$ can be chosen independently. Apply the same signed permutation to every label and the actual vector at each step. Start the actual directions in all eight octants and retain only intersections of matching orientation.

For reflections with denominator 5 see Section 2 of the [proof for residue 0](root-5-residue-0-six-terms.md), and for denominator 11 see Part I, Section 4 of the [sieve for residues 1 and 4](root-5-residues-1-and-4-from-eight-to-four.md). For denominator 7 use $a=(1,\pm2,\pm3)$ and $(1,\pm3,\pm2)$. These eight choices represent all isotropic lines modulo 7. Since $|a|^2=14$, the reflection matrix is $(7I-aa^{\mathsf T})/7$. Modulo 2 it interchanges the positions of the two odd components of $a$. The program updates the even-coordinate label accordingly. The other two denominators preserve every position modulo 2.

Every primitive representation admits two reflections at each of 7, 5 and 11. Denote one by $D/p$. For $\ell$ take $D\ell\bmod3$ up to overall sign, since $p^{-1}\equiv\pm1\bmod3$. Update the other labels as in the references above. At the prime in use one digit is lost, giving $p$ candidates for its replacement along the column space of $D\bmod p$. At the other primes update directly by modular inverses.

**Additional condition modulo 3.** Since $3\mid N$ and $x$ is primitive, none of the coordinates is divisible by 3. Thus $\ell$ can be taken with all coordinates equal to $\pm1$. Overall negation has no effect on the following expression. Set
```math
H=3I-2\ell\ell^{\mathsf T}.
```
Since $\ell^{\mathsf T}x\equiv0\bmod3$, the vector $Hx/3$ is integral with the same norm. Coordinate parities are unchanged, and the original state determines the other three labels used in the sign test completely.

For each initial direction start separately from $x$ and $Hx/3$. Check zero or one reflection with denominator 11 followed by paths of at most $\alpha$ steps with denominator 7 and at most $\beta-1$ steps with denominator 5. In each case allow either initial direction and avoid immediate backtracking. If any intermediate point meets the conditions in Section 1, the required numerators have been constructed. Success does not require primitivity at that point. The six required graph moves still use only 7, 5 and 11, all preserving primitivity. This uses the information from $Hx/3$ while retaining the justification for determining $N$ from primitive axes in the final graph.

In each positive-root test, if $v$ has no zero coordinate modulo 5, its absolute residues must be $1,1,2$. Give the row normals the required signs. For each permutation satisfying the last column remove the region in which
```math
(R_A+R_B)\cdot x>0,\quad (R_A-R_B)\cdot x>0,\quad R_C\cdot x>0
```
hold simultaneously, skipping permutations with even $C$. Since $A,B$ have opposite parity and all coordinates are nonzero modulo 5 at each test, all sign tests for a genuine counterexample are strict. The finite-round perturbation argument still handles clipping boundaries.

### 3. Verification data

The other two moduli remain 11 and 3 at every level in the table.

| $m,n$ | 28 initial | 28 final | 52 initial | 52 final |
|---|---:|---:|---:|---:|
| 7, 5 | 13896 | 13896 | 13896 | 13895 |
| 7, 25 | 346680 | 1574 | 346605 | 1470 |
| 7, 125 | 1602 | 1538 | 1506 | 1470 |
| 49, 125 | 1538 | 1538 | 1470 | 1470 |

In both final graphs each of the six moves has a unique candidate. Following [Section 4 of the full-column proof for residue 0](root-5-residue-0-six-terms.md), take denominator-5 paths without immediate backtracking, check each cycle trace and compute the primitive axes. Group 28 has 50 candidate norms with maximum $45366$ and group 52 has 54 with maximum $126726$. Substitution into $N=20h-k/2$ with $h\equiv1\bmod3$ leaves only the following heights.

- Group 28 gives $1,22,25,43,58,67,121,253,529,835,2269$.
- Group 52 gives $4,94,115,118,3580,3616,4444$.

For all 18 heights above and both columns a direct search in the original equation found constructions with at most three numerators. This proves the four-entry bound under the two sets of conditions in Section 1.

### 4. Reproduction

To verify the supplement alone or check the wider back-substitution list in Section 3, run [d5four.py](../../../lab/native/joint/d5four.py) separately. It uses [d5four.cpp](../../../lab/native/joint/d5four.cpp), [cones.hpp](../../../lab/native/joint/cones.hpp) and [d5verify.py](../../../lab/native/joint/d5verify.py). Part I, Section 4 already rebuilds both graphs but substitutes back only under the conditions actually selected for the six-entry construction.

~~~powershell
python -B -X utf8 d5four.py
~~~

The program compiles the executable in a temporary directory, rebuilds the final graphs from the first level and checks the original equation without requiring old graphs. On success the two summary lines begin with the following numbers, respectively.

~~~text
28 1538 50 45366
52 1470 54 126726
~~~

Sign-test matrix rows have length at most $D=3\cdot11\cdot49\cdot25=40425$, boundary normals at most $\sqrt2D$ and primitive vertex rays at most $2D^2$. Clipping uses 64-bit integers, with 128-bit integers for intermediate cross products and weighted combinations. Before writing the compatibility graph the program asserts that every stored vertex component has absolute value below $2^{30}$. Cycle products use Python's arbitrary-precision integers.

## Part III. Selecting multiplicities reduces the bound to four entries

**Four-entry bound.** For $j=2,3$ and every $h\ge0$ the equation in Part I can always be realized with at most four positive integer numerators taking at most three distinct values. Keep the rows already using only three or four entries and replace tests 124 B, 131 and 74.

### 1. Which constructions to retain

Keep the labels of Part I, Section 1 but retain only multiplicities $111,211$. Select the row for each $h$ as follows.

- For $h\equiv2\pmod3$ use 124 A.
- For $h\equiv0\pmod3$ retain the original table. According to $h$ modulo 7 use 28 for $1,4$, 52 for $0,2,6$ and 68 for $3,5$.
- For $h\equiv1\pmod3$ use 112 with $(3,5,7)$ if the residue modulo 7 is in $0,4,5$. Use 112 with $(3,5,11)$ if the residue modulo 11 is in $2,4,5,6,10$. The remaining choices are listed below.

| $h$ modulo 7 | Residue 0 modulo 11 | Residue 1 | Residue 3 | Residue 7 | Residue 8 | Residue 9 |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1 or 2 | Supplement 28 | 124 A | 28 | 124 A | 124 A | 28 |
| 3 | A | A | A | A | A | A |
| 6 | Supplement 52 | 52 | B | B | 52 | 52 |

Every old label in this table uses graph primes $(7,5,11)$, with Supplements 28 and 52 taken from Part II. The standalone labels A and B denote the two new tests in Section 2, distinct from the old labels 124 A and 124 B.

We have relaxed $h\equiv1\pmod6$ to $h\equiv1\pmod3$ and extended the row for $h$ congruent to 1 modulo 7 to include residue 2. Two facts justify these changes.

1. The old 112 and 124 A both used three-square norms $N\equiv3\pmod8$. Rows with multiplicities $211$ used only the parity information $N\equiv2\pmod4$. The old graphs required only that $-N$ be a nonzero square at the relevant primes, and the two supplementary rows required $3\mid N$. All these conditions still hold in the extended range.
2. The previous bounds on the axis norms remain valid. For the extended tests 112, 124 A, 28, 52, Supplement 28 and Supplement 52, the maximum axis norms are at most $3036806,42286,4210729,146214,45366,126726$, respectively. Thus every additional finite candidate satisfies $h\le210535$. The reproduction program covers this range directly with three numerators.

### 2. Recording just one additional line

Use the primitive three-square representation $x$, signed permutations, direction polygons and cycle-axis argument from Part I, Sections 2 and 3. The two new graphs use only two primes for transitions. Choose an additional prime $q\equiv3\pmod4$, requiring only that $-N$ be a square modulo $q$, possibly zero. Record a line
```math
L\subset x^\perp\bmod q,\qquad a\cdot a=0\bmod q\quad (a\in L).
```
If $q\mid N$ take $L=\langle x\bmod q\rangle$. If $q\nmid N$ there are two choices, either of which works. Only $q+1$ labels need to be distinguished.

Choose $a\in L$ as in the six-entry proof and put $H=qI-2qaa^{\mathsf T}/|a|^2$. Since $a\cdot x\equiv0\pmod q$, the vector $Hx/q$ is also an integral representation of the same norm. We may use it to test success without requiring primitivity. Start each short-path check once from $x$ and once from $Hx/q$. Every reflection $D/p$ in the final graph satisfies $p\ne q$, so $L$ becomes $DL\bmod q$ without loss of precision. Apply signed permutations to $L$ as well. Each new graph thus has just four required moves.

#### A. $N=40h-29$

Here $N\equiv3\pmod8$, $-N$ splits at 3 and 5, and $7\mid N$. Use type 112 from Part I with $q=7$ as the extra prime. Lift the labels at 3 and 5 to $3^\alpha,5^\beta$, respectively. From each starting point check paths of at most $\min(\alpha,5)$ steps with denominator 3 followed by at most $\min(\beta-1,1)$ steps with denominator 5, avoiding immediate backtracking on each segment. Success means that sorting $f|x_i|\bmod5$ gives 112, with $f=-1$ for $j=3$ and $f=1$ for $j=2$.

To save memory we may pair each label with its image under the denominator-7 reflection during sieving. This reflection is invertible on the labels at 3 and 5 and preserves the line modulo 7. Here we extend the counterexample hypothesis to every integral representation of the same norm with any admissible line. Even if the reflected vector vanishes modulo 7, the original line is still perpendicular to it and remains usable. The program checks that the normalized labels are mutual partners. Retain only the lexicographically smaller of each pair. If a transition reaches the larger one, reflect once more with denominator 7 and renormalize. Restore the paired labels after each round. The final cycle test still uses only the original moves at 3 and 5.

#### B. $N=20h-30$

Here $N>0$, $N\equiv2\pmod4$ and $5\mid N$, and $-N$ is a nonzero square at 3 and 7. Deficits congruent to 3 modulo 11 give $-N\equiv3\pmod{11}$, while those congruent to 7 give $11\mid N$. Both use $q=11$.

Take $f=1$ for $j=3$ and $f=-1$ for $j=2$. Primitivity ensures that the sorted absolute residues of the coordinates of $fx\bmod5$ are $0,1,2$. Let $A,B,C$ be a permutation of the absolute coordinates. Whenever
```math
A>B,\quad C\ \text{is odd},\qquad
(fA,fB,fC)\equiv(2,0,1)\ \text{or}\ (1,0,2)\pmod5,
```
take $t=(C,A+B,A-B)$ with multiplicities $211$. The three entries are positive and odd since $A,B$ have opposite parity. Their weighted sum of squares is $2N=40h-60$. For $j=3$ the residues of $t$ are 122 and 211, respectively. Take $b=(5+t)/2$. The expanded numerator residues are $3311$ or $1133$, summing to 3 modulo 5. The product residues sum to $4+1+4\cdot3=17$, giving the constant $100-24-8\cdot17=-60$ and exactly the required deficit. For $j=2$ negate all residues, preserving the products.

Record normalized labels modulo $3^\alpha$ and modulo 7, together with $fx\bmod5$, the unique even root position and $L$. Use a signed permutation to put the label modulo 5 in the form $(0,1,2)$. An isotropic line modulo 11 has no zero coordinate. Normalize its first coordinate to 1 and use the sign of the coordinate with residue 0 modulo 5 to put the second coordinate in $1,\dots,5$. For the other two labels make the first nonzero coordinate a positive centered representative. From each starting point first check zero or one reflection with denominator 7, then paths of at most $\alpha$ steps with denominator 3. For each admissible permutation cut from the direction polygon the intersection of
```math
R_A+R_B>0,\quad R_A-R_B>0,\quad R_C>0
```
where $R_A,R_C$ are oriented by the target residues and $R_B$ may have either orientation. All three sign tests are strict on actual roots, so the interior intersection sieve of the earlier proof still applies.

### 3. Finite verification

The program first cuts success regions from all eight octants of each label. It then applies the same-orientation intersection test for the four required moves to the surviving polygons. Graph A lifts to moduli $729,125$ and graph B to $243,7$. After temporarily dropping the direction conditions, each state has exactly one destination and one transition matrix for each of its four moves.

| Test | Final states | Primitive axis norm count | Largest norm | $h$ to check after row selection in Section 1 |
|:---:|---:|---:|---:|:---|
| A | 4411 | 139 | 6345626 | 31, 52, 157, 514, 1312 |
| B | 1154 | 24 | 2432870 | 121645 |

Restore the original moves of the two graph primes. For either prime $p$ take cycles along paths without immediate backtracking. Let $F$ be the product of integer matrices around a cycle and $k$ its length. The program checks $\operatorname{tr}F\not\equiv0\pmod p$, so the orthogonal matrix $F/p^k$ has nonintegral rational trace and its nonreal eigenvalues are not roots of unity. For a genuine counterexample the orbit of integer points under the rotation or rotoreflection is finite and must lie on the real eigenaxis. All original moves preserve primitivity, so $N$ equals the squared norm of a primitive vector on the axis. The two graph primes independently give identical sets of norms.

All old and new candidates satisfy $0\le h\le210535$. For each $j$ and every triple of residues $`r_i\in\{0,\ldots,4\}`$ write $\sum r_i=5n+j$ and begin with the deficit
```math
h_0=5\binom n2+nj-\sum_{i \lt k}\lfloor r_i r_k/5\rfloor
```
Replacing $r_i$ by the positive numerator $r_i+5a_i$ increases the deficit by exactly
```math
\sum_i \left(r_i a_i+5\binom{a_i}{2}\right).
```
For each entry take the union of all translates of the deficit set by admissible increments. The program stores the set in the bits of an integer, applying left shifts and bitwise OR one entry at a time and truncating above the limit. This covers both columns throughout the range. Thus three numerators realize every candidate directly, proving the theorem.

### 4. Reproduction

In `lab/native/joint` run [d523four.py](../../../lab/native/joint/d523four.py), which uses [d523four.cpp](../../../lab/native/joint/d523four.cpp) and [cones.hpp](../../../lab/native/joint/cones.hpp).

~~~powershell
python -B -X utf8 d523four.py
~~~

The program rebuilds graphs A and B in a single thread, checks that row selection covers all $3\cdot7\cdot11=231$ congruence classes and verifies coverage by three numerators through $h=210535$. It reads no old graph. The bounds on axis norms in the old rows are from Part I, Section 3 and Part II, Section 3. To rebuild the old graphs from scratch run the program in Part I, Section 4. The last three lines here should read

~~~text
A 4411 139 6345626 [31, 52, 157, 514, 1312]
B 1154 24 2432870 [121645]
OK 231 210535
~~~

The sign-test normals have length at most $7\cdot243\cdot5=8505$ in graph A and $\sqrt2\cdot11\cdot7\cdot243<26462$ in graph B. Primitive vertex rays have length at most the square of the bound on the normals, below $2^{30}$. Sign-test dot products and compatibility tests use 64-bit integers. The latter have absolute value at most $35\cdot26462^3$, where the factor 35 accounts for the extra reflection when folding pairs in graph A. Intermediate cross products and weighted combinations in clipping use signed 128-bit integers. Cycle products use Python's arbitrary-precision integers.

### 5. Deficits admitting a direct three-entry construction by this sieve

**Corollary.** Whenever any row of the following table applies, three positive numerators suffice for both $j=2,3$. Removing duplicates modulo 231 leaves 165 classes, or $5/7$ of all deficits. This proportion measures only the coverage guaranteed by the six rows below. The three-entry theorem cited at the start covers the other 66 classes too.

| $h$ modulo 3 | Modulo 7 | Modulo 11 | Norm used |
|:---:|:---|:---|:---|
| 2 | Any | Any | $40h-21$ |
| 1 | 0, 3, 4, 5 | Any | $40h-29$ |
| 1 | Any | 2, 4, 5, 6, 10 | $40h-29$ |
| 1 | 1, 2, 4 | 1, 4, 6, 7, 8 | $40h-21$ |
| 1 | 1, 5, 6 | 0, 1, 2, 6, 9 | $40h+43$ |
| 0 | 1, 2, 4 | 0, 4, 6, 7, 9, 10 | $40h+35$ |

The first four rows use 124 A and 112. The fifth uses graph 011 from Part III of the [four-entry proof for residues 1 and 4 with denominator 5](root-5-residues-1-and-4-from-eight-to-four.md). Here $N=40h+43\equiv3\pmod8$ and $-N$ is a nonzero square at 3, 7 and 11. Take $f=2$ for $j=3$ and its negative for $j=2$, giving normalized norm $f^2N\equiv2$ modulo 5. The positive-root condition 011 gives actual residues 033 or their negatives. The numerator product residues sum to 1, giving precisely the constant $75-24-8=43$. This graph's largest axis norm is 13067 and all finite candidates have been checked directly.

The last row uses graph B. Here $N=40h+35\equiv3\pmod8$, splitting again holds at 3 and 7, and $-N$ is a square modulo 11, possibly zero. All three roots are odd. Mark any coordinate and move the mark according to the even-root rule of graph B. The absolute residues of $A$ and $B$ modulo 5 differ, so the roots cannot be equal and sign tests remain strict. Take $f=-2$ for $j=3$ and its negative for $j=2$. Graph B ensures that the normalized positive-root residues are 012, giving actual positive-root residues 024 or their negatives. **Use the three roots directly.** The numerator product residues sum to 2, giving the constant $75-24-16=35$. All finite candidates from graph B also lie in the directly verified range.

[Current table of constructions](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) · [Sieve for the other pair of residues](root-5-residues-1-and-4-from-eight-to-four.md) · [Checking the proof](../README.md)
