# From eight entries to four by sieving for residues 1 and 4 on the lattice with denominator √5

The [three-entry theorem](../07-three-and-four-term-constructions/root-5-residues-1-and-4.md) now covers every nonnegative deficit $h$ for $j=1,4$. The two columns can even be paired entry by entry so that each pair of numerators sums to a multiple of 5. We give the earlier three-square sieves that reduced the upper bound from eight entries to five and then four. At each stage the numerators take at most three distinct values.

**To check only the four-entry bound**, begin with the row selection table in Part III, Section 1. It uses types 124 and 12 and type 28 modulo 11 from Part I, together with type 52 and type 28 modulo 7 from Part II. The remaining deficits use type 011 in Part III, Sections 2 and 3. Type 69 in Part II is needed only for the five-entry proof. Each part has its own numbering. Unqualified section references are to the current part.

## Part I. The eight-entry bound and two targets for positive roots

**Theorem.** For $j=1,4$ and $h\ge0$ there are at most eight positive integer numerators $b_i$ taking at most three distinct values and satisfying
```math
W=\sum b_i=5n+j,\qquad 5\binom n2+nj-\sum_{i \lt k}\left\lfloor b_i b_k/5\right\rfloor=h .
```
For $h\not\equiv5\bmod6$ the total number can be reduced to six. Below we also call the deficit $h$ the height.

### 1. Two different targets for positive roots

First suppose $h>5$ and $j=1$. Write $t_i=2b_i-5$ and let $r_i$ be the least nonnegative residue of $b_i$ modulo 5. Expanding the deficit formula gives
```math
\sum_i t_i^2=40h+c,\qquad
c=25\,\#\{i\}-4j(5-j)-8\sum_{i \lt k}(r_i r_k\bmod5).
```
Both $W\equiv j\bmod5$ and the constant $c$ can be checked using $r_i\equiv3t_i\bmod5$. The last column gives the actual residues $t_i\bmod5$ before expanding by multiplicity.

| $h$ | Three-square norm $N$ | Multiplier $f$ | Multiplicities | $c$ | Target |
|---|---:|---:|---|---:|---|
| $0\bmod3$ | $40h+11$ | 1 | 1, 1, 1 | 11 | 124 |
| $2\bmod6$ | $20h-101$ | 2 | 2, 2, 2 | $-202$ | 123 |
| $1\bmod3$ | $20h-6$ | 2 | 1, 1, 2 | $-12$ | 044 or 122 |

Every row satisfies $N\equiv2\bmod3,\ f^2N\equiv1\bmod5$. The first two have $N\equiv3\bmod8$ and the last has $N\equiv2\bmod4$. By [Gauss's primitive three-square theorem](https://www.ias.edu/sites/default/files/video/jean.pdf#page=2) take a primitive integral representation $x_1^2+x_2^2+x_3^2=N$.

- In the first two rows all coordinates are odd. Put $t_i=|x_i|$. We need only obtain 124 after sorting $f|x_i|\bmod5$. The program calls this type 124.
- The last row has a unique even coordinate. Let $A,B,C$ be a permutation of the absolute values of the coordinates. Require $C$ to be odd, $A>|B|$ and
```math
(fA,fB,fC)\equiv(4,\pm1,3)\ \text{or}\ (3,\pm1,4)\pmod5 .
```
Put $t_1=A+B,\ t_2=A-B,\ t_3=C$. Since $A,B$ have opposite parity these are three positive odd integers and $t_1^2+t_2^2+2t_3^2=2N$. The first residue pattern gives 044 and the second gives 122, up to interchange of the first two positions. The program calls this type 12.

Finally take $b_i=(5+t_i)/2$ and repeat according to the table. For $j=4$ change the multipliers in all three rows to $-f$, retaining the same normalized targets. This negates all actual residues in the table, changing the residue of $W$ to 4 and preserving $c$. Convert all positive roots by the same formulas as above.

### 2. Differences from the zero residue case

Sections 2–4 of the [proof for residue 0](root-5-residue-0-six-terms.md) give the joint sieve modulo $3^\alpha,5^\beta$, the direction test and the cycle-axis argument. Here we specify which sign ceases to be free for residues 1 and 4.

1. Normalize $v=\mu x$ to have norm 1 modulo $5^\beta$ and fix $\mu\equiv f\bmod5$. For $j=4$ fix the residue instead at $-f$. The signed permutation used by the program to choose a representative must act on both $v$ and the actual direction. The multiplier modulo $3^\alpha$ can still change sign independently. Start the actual directions in all eight octants and require intersection in matching orientations when checking compatibility between states.
2. Orient the three rows of the current transformation matrix by their residues so that positive dot products correspond to $1,1,2$, respectively. Any zero residue rules out success. For type 124 remove the two regions in which the coordinates of absolute residue 1 have opposite signs and the coordinate of absolute residue 2 is positive.
3. Type 12 records the even coordinate position. For each of the two residue conditions choose indices for $A,C$, giving four choices in all. Skip choices where the even coordinate serves as $C$. Give the corresponding rows the required signs, denoting them by $R_A,R_C$ and the remaining row by $R_B$. Remove the region where all three normals $R_A+R_B,R_A-R_B,R_C$ give positive dot products. This is equivalent to $A>|B|$ and $C>0$ with admissible residues.
4. In the last row $N$ may be a sum of two squares. Every actual cut has already excluded zero residues modulo 5, and $A,B$ have opposite parity. Hence no genuine counterexample lies exactly on a boundary of the success test. The open-neighborhood perturbation argument still applies for finitely many sieving rounds.

### 3. Verification data

Each row gives the number of states after lifting from the preceding level and filtering for compatibility. Read the order of the last two steps separately in each column.

| Type 124 $m,n$ | Final | Type 12 $m,n$ | Final |
|---|---:|---|---:|
| 3, 5 | 6 | 3, 5 | 15 |
| 9, 5 | 39 | 9, 5 | 111 |
| 9, 25 | 867 | 9, 25 | 2357 |
| 27, 25 | 7130 | 27, 25 | 11407 |
| 27, 125 | 1088 | 27, 125 | 1040 |
| 81, 125 | 1050 | 81, 125 | 922 |
| 81, 625 | 939 | 243, 125 | 922 |
| 243, 625 | 939 | 243, 625 | 922 |

In both final graphs each of the four moves at every state has a unique candidate. For denominators 3 and 5 separately, follow paths without immediate backtracking, check cycle traces and compute primitive axes. The resulting norm sets coincide.

- Type 124 gives 81 candidate norms with maximum $728921$. Substitution into the first two rows leaves only 34 candidate heights with maximum $7292$.
- Type 12 gives 45 candidate norms with maximum $178949$. Substitution into the last row requires only the additional checks $1,13,85,88,145,454$.

For each column enumerate triples for these heights and $0\le h\le5$. In every case we find a direct solution of the original relation. This covers five of the six height classes.

### 4. The remaining class $h\equiv5\bmod6$

Again start with $j=1$. We have checked $h=5$ directly, so assume $h\ge11$. Take $A,B,C$ to be the absolute coordinates of a three-square representation of norm $N$, with $C$ odd and $A>|B|$. As for type 12 expand $t_1=A+B,\ t_2=A-B,\ t_3=C$ according to the multiplicities in the table. Two conditions suffice.

- Type 52 requires $(fA,fB,fC)\equiv(1,\pm2,1)\bmod5$.
- Type 28 requires $(fA,fB,fC)\equiv(2,\pm1,4)\bmod5$.

| Type | Multiplicities | $c$ | $N$ | $f$ | $t_1,t_2,t_3$ modulo 5 | Admissible $h$ modulo 11 |
|---|---|---:|---|---:|---|---|
| 52 | 1, 1, 2 | $-52$ | $20h-26$ | 2 | 243 | 0, 4, 5, 6, 8 |
| 52 | 2, 2, 4 | $-336$ | $10h-84$ | $-1$ | 124 | 2, 5, 7, 8, 9 |
| 28 | 1, 1, 2 | $-28$ | $20h-14$ | 1 | 134 | 0, 1, 3, 6, 10 |
| 28 | 2, 2, 4 | $-384$ | $10h-96$ | 2 | 342 | 1, 4, 6, 7, 8 |

The first two target positions are interchangeable. Every row satisfies $N>0,\ N\equiv2\bmod4,\ N\equiv2\bmod3,\ f^2N\equiv1\bmod5$. Hence a primitive three-square representation exists and has exactly one even coordinate. The first and third rows have $\sum_i t_i^2=2N$ and the other two have $\sum_i t_i^2=4N$, each equal to $40h+c$. The formula in Section 1 verifies $c$ and the residue of the total numerator again. For $j=4$ always replace $f$ by $-f$.

The last column lists all residues for which $-N$ is a nonzero square modulo 11. Together the four rows cover every case modulo 11. Thus we can choose $N$ so that each prime in $3,5,11$ gives two required moves.

#### Using three primes simultaneously

To $u,v$ and the even root position in Section 2 add $w=\nu x\bmod11$ satisfying $|w|^2\equiv10\bmod11$. Equivalently $\nu^2N\equiv-1\bmod11$. We may negate $w$ globally and independently. For the four choices of overall signs of $u,w$ the program applies simultaneous signed permutations to all three vectors, sorting by $(v_i,u_i,w_i,[i\text{ is the even root position}])$. In each coordinate choose the sign making the first nonzero component among the first three positive.

For denominator 11 let $a$ run through all permutations and relative signs of $(1,1,3)$, giving 12 choices up to global sign. Direct inspection shows that they represent all 12 isotropic lines modulo 11. Put $B=11I-2aa^{\mathsf T}$. The reflection result in [Section 2 of the full-column proof](root-5-residue-0-six-terms.md) again gives exactly two available lines at every step.

- For the direction test first take zero or one reflection with denominator 11, then check both directions at 3 and 5 from there in the original order. For type 52 choose the two positions of absolute residue 1 as $A,C$. For type 28 use the position of absolute residue 2 as $A$ and choose a position of absolute residue 1 as $C$, reversing its sign. Both types require odd $C$. Remove success regions using the three linear inequalities of Section 2.
- Neighbor filtering now requires six moves per state. For denominator 3 or 5 update $w$ by $p^{-1}Bw\bmod11$. For denominator 11 update $u,v$ via modular inverses. For $w$ enumerate $Bw/11$ plus each of the 11 vectors in the column space of $B\bmod11$. As before, after choosing a modular representative, apply the transition matrix to the actual direction as well.
- The matrix rows used in sign tests have length at most $11\cdot3^4\cdot5^2=22275$. The normals are longer by at most a factor $\sqrt2$. Treat coordinate parities and strict inequalities as for type 12.

#### Final graphs and finite remainder

Fix the third modulus at 11 and lift the first two as in the table.

| $m,n$ | Type 52 initial | Type 52 final | Type 28 initial | Type 28 final |
|---|---:|---:|---:|---:|
| 3, 5 | 765 | 765 | 765 | 765 |
| 9, 5 | 6741 | 6741 | 6741 | 6741 |
| 9, 25 | 167301 | 1669 | 167301 | 2288 |
| 27, 25 | 1708 | 1642 | 2349 | 2202 |
| 27, 125 | 1644 | 1642 | 2218 | 2190 |
| 81, 125 | 1644 | 1642 | 2190 | 2190 |

In both final graphs each of the six moves at every state has a unique candidate. Follow only the two denominator-5 directions without immediate backtracking, checking cycle traces from every state and computing primitive axes. Type 52 gives 57 candidate norms with maximum $83531$. Type 28 gives 78 with maximum $44921$. Substitution into the four rows gives 32 distinct candidate heights including $5$, with maximum $1703$. A fresh search in the original formula for each height in both columns realizes every case with at most three numerators.

This settles the last class. Every height in either column can be realized with at most eight numerators taking at most three distinct values.

### 5. Reproduction

Run all reproduction commands in this article from `lab/native/joint`. Use Python 3.9 or later and g++ supporting C++17 and signed 128-bit integers. Leave assertions enabled. Parts I and II also require OpenMP.

The [verification entry point](../../../lab/native/joint/d5verify.py) for Part I uses the [two-prime sieve](../../../lab/native/joint/d5proof.cpp), the [sieve modulo 11](../../../lab/native/joint/d5joint.cpp) and the [shared geometry functions](../../../lab/native/joint/cones.hpp). In the command, 124 and 12 refer to Section 3, while 52 and 28 refer to Section 4.

~~~powershell
python -B -X utf8 d5verify.py 124 12 52 28
~~~

The program compiles both sieves in a temporary directory without reading historical results. The summary lines for the four models and the joint check should begin with the following numbers, respectively.

~~~text
124 939 81 728921
12 922 45 178949
52 1642 57 83531
28 2190 78 44921
joint 32 1703
~~~

For type 12 the boundary normals have length at most $\sqrt2 D$, where $D=3^5\cdot5^3=30375$. The rays have length at most $2D^2<2^{31}$. Before storage the program checks each component by assertion against the stricter bound $2^{30}$. All calculations use integers.

## Part II. Adding a line constraint reduces the bound to five entries

**Five-entry bound.** In the same equation as in Part I we reduce the total from at most eight numerators to at most five, still taking at most three distinct values. Together with the [six-entry construction for residue 0](root-5-residue-0-six-terms.md) and Part I of the [six-entry construction for residues 2 and 3](root-5-residues-2-and-3-from-six-to-four.md), this step brought the common bound for all five columns down to six.

### 1. Four sets of conditions for the improvement

For $h\equiv0,1\bmod3$ the first and third rows in Part I, Section 1 already use just three and four numerators, respectively. Assume $h\equiv2\bmod3$ below. The program labels 52, 28 and 69 are the absolute values of three constants in this section. We first give the data for $j=1$. For $j=4$ negate $f$ throughout.

| Label | $N$ | $f$ | $(fA,fB,fC)\bmod5$ | $t_i\bmod5$ | Multiplicities |
|---|---|---:|---|---|---|
| 52 | $20h-26$ | 2 | $(1,\pm2,1)$ | 243 | 1, 1, 2 |
| 28 | $20h-14$ | 1 | $(2,\pm1,4)$ | 134 | 1, 1, 2 |
| 69 | $40h+69$ | 2 | $(1,\pm1,2)$ | 103 | 1, 2, 2 |

In the table $t_i=2b_i-5$ and positions with equal multiplicity can be interchanged. Passing to $j=4$ also negates the actual residues of $t_i$ simultaneously. All three rows satisfy $N>0,\ N\equiv2\bmod3,\ f^2N\equiv1\bmod5$. The first two have $N\equiv2\bmod4$ and the last has $N\equiv5\bmod8$. By [Gauss's primitive three-square theorem](https://www.ias.edu/sites/default/files/video/jean.pdf#page=2) take a primitive representation $N=|x|^2$. Write $A,B,C$ for a permutation of the absolute values of its coordinates.

1. In the first two rows require $C$ odd and $A>B$. Take $(t_1,t_2,t_3)=(A+B,A-B,C)$. Since $A,B$ have opposite parity, the three roots are positive odd integers. Their sum of squares with multiplicities is $2N$.
2. Row 69 has one odd root $C$ and two even roots $A>B$. The latter are 0 and 2 modulo 4 in either order. Take
```math
(t_1,t_2,t_3)=\left(C,\frac{A+B}{2},\frac{A-B}{2}\right).
```
The sum of squares of these three positive odd integers with multiplicities is $N$.

Form numerators $b_i=(5+t_i)/2$ with the residues in the table and put $r_i=b_i\bmod5$. Substituting $r_i\equiv3t_i\bmod5$ gives $\sum r_i\equiv j\bmod5$. In the three rows the values of
```math
\sum_i t_i^2-40h=25\,\#\{i\}-16-8\sum_{i \lt l}(r_i r_l\bmod5)
```
are $-52,-28,69$, respectively, proving the original relation.

To find representations satisfying these conditions, take a third prime $p$ for which $-N$ is a nonzero square modulo $p$. The table gives four choices and the extra condition in the last row.

| $p$ | Label | $h\bmod p$ | Additional requirement |
|---:|---:|---|---|
| 11 | 52 | 0, 4, 5, 6, 8 | None |
| 7 | 52 | 3, 4, 6 | None |
| 7 | 28 | 1, 2, 4 | None |
| 7 | 69 | 0, 4, 5 | $h\bmod11$ belongs to 1, 2, 3, 7, 9, 10 |

These four sets do cover every height. If neither condition for 52 or 28 modulo 7 holds, then $h\bmod7$ must be 0 or 5. If the first row also fails, $h\bmod11$ necessarily belongs to the additional set in the last row. This set consists precisely of the cases where $-N$ is a square modulo 11, **including zero**.

### 2. Strengthening the direction test with a line modulo 11

Use the joint sieve from the [full-column proof](root-5-residue-0-six-terms.md) and Part I. Record the three vectors $u,v,w$ as labels obtained by multiplying the actual vector modulo $3^\alpha,5^\beta,p$ by suitable units, respectively. Normalize their squared norms to $2,1,-1$. Fix the multiplier modulo 5 at $f$ and allow either overall sign at each of the other two primes. Also record the position of the unique even coordinate for types 52 and 28 or of the unique odd coordinate for type 69.

Use the preceding reflections for denominators $3,5,11$. For denominator 7 use $(7I-aa^{\mathsf T})/7$ with $a=(1,\pm2,\pm3)$ or $(1,\pm3,\pm2)$. These eight vectors represent all isotropic lines. Modulo 2 the reflection interchanges the positions of the two odd components of $a$. Update the recorded position accordingly.

The positive-root conditions for types 52 and 28 are unchanged. For type 69, if no coordinate vanishes modulo 5, the absolute residues must be $1,1,2$. Write the corresponding linear forms for sign testing as $T_0,T_1,T_2$, oriented so positive signs correspond to the normalized residues $1,1,2$, respectively, after taking absolute values. The odd coordinate must correspond to $T_2$. Remove the region where
```math
T_2>0,\qquad T_0+T_1>0
```
hold simultaneously. The two even roots differ modulo 4 and hence in absolute value. Thus the sign of $T_0+T_1$ is determined by the sign of the larger even root in absolute value. The smaller one need only have absolute residue 1.

**For type 69 choose an additional line modulo 11.** Primitivity implies that $x\bmod11$ is nonzero.

- If $-N$ is a nonzero square, $x^\perp$ contains two isotropic lines modulo 11. Choose either one.
- If $11\mid N$, take the line spanned by $x$ itself.

This line has a representative $\ell$ of squared norm 11. All permutations and relative signs of $(1,1,3)$ give exactly 12 possibilities up to overall sign. Since $\ell\cdot x\equiv0\bmod11$,
```math
H=11I-2\ell\ell^{\mathsf T},\qquad Hx/11\in\mathbb Z^3,\qquad |Hx/11|^2=N.
```
Thus each direction test can start separately from $x$ and $Hx/11$. From each starting point try zero or one reflection with denominator 7, then check paths in both directions of up to $\alpha$ steps with denominator 3 and up to $\beta-1$ steps with denominator 5. The second starting point is used only to find a successful representation, so $Hx/11$ need not remain primitive.

Neighbor transitions still use only the six moves at $3,5,7$. For a move with matrix $D/q$ update the extra line to the span of $D\ell\bmod11$. Since $D^{\mathsf T}D=q^2I$ and $q$ is prime to 11, the line remains nonzero, isotropic and perpendicular to the updated vector. Then apply the state's signed permutation to it. The program precomputes the ten nonzero multiples of each of the twelve lines to recover the short vector representative. Storing a single line works both in the split case and for $11\mid N$.

### 3. Final graphs and checks in the original equation

For the first three rows lift the moduli $3^\alpha,5^\beta$ in the order $(3,5),(9,5),(9,25),(27,25),(27,125),(81,125)$. For the last row with an extra line stop at $(27,25)$. The four initial counts for type 69 are $3792,34044,848158,3333$ and the counts after sieving are $3792,34011,3299,3301$.

| $p$ | Label | Final states | Candidate axis norms | Largest norm | Recovered $h$ |
|---:|---:|---:|---:|---:|---|
| 11 | 52 | 1642 | 57 | 83531 | 5, 8, 11, 17, 26, 140, 170 |
| 7 | 52 | 798 | 37 | 6011 | 11, 17, 62 |
| 7 | 28 | 971 | 47 | 13214 | 2, 8, 11, 44, 53, 86, 95, 155, 323, 326 |
| 7 | 69 | 3301 | 74 | 95849 | 14, 32, 35, 47, 53, 56 |

In all four final graphs each of the two denominator-3 moves from each state has a unique candidate. By the [primitive rotation-axis argument](root-5-residue-0-six-terms.md) follow only denominator-3 paths without immediate backtracking. Check the cycle matrix trace from each starting point and substitute the axis norms. The last row needs no assumption of uniqueness for the denominator-5 moves. For every height in the table and both $j=1,4$ a direct search in the original equation found a solution with at most three numerators.

### 4. Reproduction from the first level

See Part I, Sections 1 and 3 for the construction when $h\equiv0,1\bmod3$. The command below rebuilds only the four graphs for $h\equiv2\bmod3$. [d5six.py](../../../lab/native/joint/d5six.py) imports cycle and direct verification functions from [d5verify.py](../../../lab/native/joint/d5verify.py) and compiles [d5joint.cpp](../../../lab/native/joint/d5joint.cpp) and [d5six.cpp](../../../lab/native/joint/d5six.cpp), which share [cones.hpp](../../../lab/native/joint/cones.hpp).

~~~powershell
python -B -X utf8 d5six.py
~~~

The program first enumerates $h\bmod231$ to check coverage and constants. It then rebuilds all four final graphs from the smallest moduli and checks uniqueness of the two denominator-3 moves, cycle traces, candidate norms and direct solutions. The summary lines begin with the following numbers in order.

~~~text
11 52 1642 57 83531
7 52 798 37 6011
7 28 971 47 13214
7 69 3301 74 95849
~~~

The row lengths of the sign-test matrices are at most $11\cdot7\cdot27\cdot5=10395$ for type 69 and at most $11\cdot81\cdot25=22275$ in the other three cases. The normals are longer by at most a factor $\sqrt2$, so primitive ray lengths are at most $2\cdot22275^2<2^{30}$. Graph dot products, clipping intermediates and cycle products use 64-bit, 128-bit and arbitrary-precision integers, respectively.

## Part III. Changing the row selection reduces the bound to four entries

**Four-entry bound.** For $j=1,4$ and every $h\ge0$ the equation in Part I can always be realized with at most four positive integer numerators. Only multiplicities $111$ or $112$ are needed, so at most three distinct values occur. Numerators may coincide and copies of numerator 5 may be removed.

### 1. Reducing the remaining deficits to a family of three-square representations

For $h\equiv0,1\bmod3$ retain the first and third rows of Part I, Section 1, with respective multiplicities $111,112$. For deficits in $0\le h\le5$ triples have already been checked in the original equation.

Assume $h\equiv2\bmod3$ below. Write
```math
A=20h-26,\qquad B=20h-14,\qquad N=40h+27.
```
Here $A,B$ are the norms for types 52 and 28 in Part II, Section 1, respectively. Both require only multiplicities $112$. The residue conditions mean that $-A$ or $-B$ is a nonzero square at the corresponding prime.

| Norm | Admissible $h$ modulo 7 | Admissible $h$ modulo 11 |
|---|---|---|
| $A$ | 3, 4, 6 | 0, 4, 5, 6, 8 |
| $B$ | 1, 2, 4 | 0, 1, 3, 6, 10 |

Whenever $h$ appears in a cell, use the corresponding norm and prime. Part II, Section 3 has verified both columns for $A$ and the column modulo 7 for $B$. For the column modulo 11 of $B$ use the type 28 final graph from Part I, Section 4. There we needed only $h\equiv5\bmod6$. Here we must also cover $h\equiv2\bmod6$. Two observations suffice.

- The original test used only $B\equiv2\bmod4$, $B\equiv2\bmod3$, $B\equiv1\bmod5$ and splitting modulo 11. Both parities give exactly one even root, and the program makes no further distinction according to $B\bmod8$.
- All 78 candidate axis norms in this graph are at most $44921$. Thus it suffices to check also $h\equiv2\bmod3$ with $h\le\lfloor(44921+14)/20\rfloor=2246$. For all 749 such deficits the accompanying program has found triples in both columns directly from the original equation.

The table leaves only
```math
h\bmod7\in\{0,5\},\qquad h\bmod11\in\{2,7,9\}.
```
For these cases switch to multiplicities $111$ and norm $N$. Here $N\equiv3\bmod8,\ N\equiv2\bmod3,\ N\equiv2\bmod5$. The splitting residues for $-N$ are $h\equiv0,4,5$ modulo 7 and $h\equiv2,5,7,8,9$ modulo 11. Hence the remaining cases **split simultaneously at 3, 7 and 11**.

### 2. Positive roots with residues 011

By [Gauss's primitive three-square theorem](https://www.ias.edu/sites/default/files/video/jean.pdf#page=2) there is a primitive integral representation $|x|^2=N$ with all three coordinates odd. Use $f=1$ for $j=1$ and $f=-1$ for $j=4$. If sorting $f|x_i|\bmod5$ gives 011, set
```math
b_i=\frac{5+|x_i|}{2}.
```
The numerator residues are 033 or 022, respectively. Their sum modulo 5 equals $j$ and the least nonnegative residues of the three products sum to 4 in both cases. Hence
```math
25\cdot3-4j(5-j)-8\cdot4=27.
```
Expanding the original equation now gives deficit $(N-27)/40=h$.

Here $-N$ is a nonsquare modulo 5. We can still record the target conditions exactly modulo 5, but use the other three primes to move between representations. In the [original sieve](root-5-residue-0-six-terms.md) use instead
```math
u=\lambda x\bmod3^\alpha,\quad
v=fx\bmod5,\quad
w=\mu x\bmod7,\quad
l=\nu x\bmod11.
```
Normalize the squared norms of $u,w,l$ to $2,6,10$, respectively, allowing independent overall signs at all three primes. The squared norm of $v$ is 2 and its signs follow those of the actual vector. Take centered representatives for $(v_i,u_i,w_i,l_i)$ in each coordinate and then use simultaneous signed permutations to choose a common representative. Retain all eight octants of actual directions.

For the reflection matrices with denominators $3,7,11$ use, respectively, $a=(1,\pm1,\pm1)$, either $(1,\pm2,\pm3)$ or $(1,\pm3,\pm2)$, and the permutations and relative signs of $(1,1,3)$. See the [four-prime supplementary proof](root-5-residues-2-and-3-from-six-to-four.md) in Part II. Each denominator gives exactly two required moves. With integer matrix $D$ and denominator $p$, the label $v$ becomes $p^{-1}Dv\bmod5$ without losing a digit. Handle the other three labels as in the original sieve.

From each state try zero or one reflection with denominator 11, then zero or one with denominator 7, followed by a path of at most $\alpha$ steps with denominator 3. Allow either starting direction on this last path and avoid immediate backtracking. If a coordinate of $v$ vanishes along the way, the other two must be $\pm1$. Orient those rows so positive dot products correspond to residue 1 and cut out the intersection of the two positive half-spaces. All actual coordinates are nonzero odd integers, so handle cutting boundaries as in [Section 3 of the proof for residue 0](root-5-residue-0-six-terms.md). Finally check that each of the six moves of a direction polygon has a compatible destination. Iterate to stability.

### 3. Final verification and reproduction

| $3^\alpha$ | Initial states | After compatibility filtering |
|---:|---:|---:|
| 3 | 4680 | 156 |
| 9 | 168 | 158 |
| 27 | 159 | 158 |
| 81 | 158 | 158 |

In each of the 158 final states each of the six moves has a unique candidate. By the [rotation-axis argument](root-5-residue-0-six-terms.md) follow only denominator-3 paths without immediate backtracking. Check cycle by cycle that the trace of the integer matrix product is indivisible by 3. This gives 19 candidate primitive axis norms with maximum $13067$. Substitution into $N=40h+27$ and $h\equiv2\bmod3$ leaves only
```math
h=5,\ 95,\ 161,\ 326.
```
Both columns have solutions with three numerators in the original equation. Thus at most four entries suffice for every deficit.

[d514four.py](../../../lab/native/joint/d514four.py) calls verification functions from [d5verify.py](../../../lab/native/joint/d5verify.py) and compiles [d514four.cpp](../../../lab/native/joint/d514four.cpp) using [cones.hpp](../../../lab/native/joint/cones.hpp). In `lab/native/joint` run

~~~powershell
python -B -X utf8 d514four.py
~~~

The program rebuilds the type 011 graph in a single thread and checks row coverage, cycles and the direct solutions above. It uses the axis norm bounds from Parts I and II without reading old graphs. The final line should read

~~~text
158 19 13067 [5, 95, 161, 326]
~~~

The sign-test matrix rows have length at most $11\cdot7\cdot81=6237$ and the primitive vertex rays have length at most its square. Clipping uses 64-bit integers for dot products and 128-bit integers for intermediate weighted combinations and cross products. Cycle products use Python's arbitrary-precision integers. To verify the reused graphs from scratch also follow Part I, Section 5 and Part II, Section 4.

[Current table of constructions](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) · [Sieve for the other pair of residues](root-5-residues-2-and-3-from-six-to-four.md) · [Checking the proof](../README.md)
