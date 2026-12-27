# Four terms for residues 0 and 3 on the square-root-of-6 lattice

**Theorem.** For any nonnegative integer $h$ and $j=0,3$ we can choose at most four positive integer numerators $b_i$ with at most three distinct values, satisfying
```math
W=\sum b_i=6n+j,\qquad
6\binom n2+nj-\sum_{i \lt k}\lfloor b_i b_k/6\rfloor=h.
```

The table below improves on the [six-term construction](../08-earlier-constructions-and-lemmas/root-6-residues-0-and-3-six-terms.md) by using only multiplicity patterns $111$ and $211$. The first entry may be repeated once and each of the other two occurs once. We replace a pair of roots by their sum and difference. For the last class of deficits a condition modulo 19 selects the sum of three squares.

**For at most three terms**, first consult the [congruence criteria](root-6-three-term-congruences.md) for both columns. For residue 0 there is also an [explicit lower bound for sufficiently large deficits](root-6-residue-0-explicit-threshold.md). The four-term bound holds for every $h\ge0$ in both columns. Whether three terms cover the same range remains open.

## 1. Choosing the four numerators

Use $m=111$ for the three numerators $3+t_1,3+t_2,3+t_3$ and $211$ for the pattern repeating the first numerator once. Each $t_i$ is a nonnegative integer. List the numerators with multiplicities, denoting their residues modulo 6 by $r_i$ and their total number by $s$. Expanding the original formula shows that it suffices to have
```math
\sum r_i\equiv j\pmod6,\qquad
\sum m_i t_i^2=12h+c,\qquad
c=9s-j(6-j)-2\sum_{i \lt k}(r_i r_k\bmod6).
```

Start with a sum of three squares $N$. When $N\equiv2\pmod3$, two of the three nonnegative roots are nonzero modulo 3. Call these the units and denote them by $x,y$. The remaining root $z$ is a multiple of 3. Distinct residues of two roots always refer to their **absolute values** modulo 3. Unless all three roots are odd, mark the one whose parity differs from that of the other two. If all are odd, mark any one. We use three increasingly restrictive tests.

- F requires $x,y$ to have distinct residues.
- A additionally requires the marked root to be a unit. Call this root $x$.
- K further requires $y>z$. In every row using K, the marked root is the unique even root.

Put
```math
M=12h+14,\qquad P=24h-22,\qquad Q=24h-10.
```
In the table, a square means a nonzero quadratic residue. The final column gives $t_i\bmod6$, allowing permutations of positions of equal multiplicity. The IDs identify the computations to reproduce.

| $j$ | Condition on $h$ | $N$ | Test | ID | $m$ | $c$ | $t\bmod6$ |
|:---:|:---|:---|:---:|---:|:---:|---:|:---|
| 0 | 1 or 2 modulo 5 | $12h+17$ | A | 601 | 111 | 17 | 012, 045 |
| 0 | 3 or 4 modulo 5, odd | $12h+23$ | A | 601 | 111 | 23 | 135 |
| 0 | 0 modulo 5, odd | $6h-4$ | K | 603 | 211 | $-8$ | 244, 422 |
| 0 | 0, 3 or 4 modulo 5, even, 2 modulo 3 | $(12h+21)/9$ | Direct | — | 111 | 21 | 003 |
| 0 | 0, 3 or 4 modulo 5, even, not 2 modulo 3 | $6(h+1)$ | Direct | — | 211 | 12 | 113, 202, 404, 535 |
| 3 | 0 or 1 modulo 5 | $M$ | A | 601 | 111 | 14 | 123, 345 |
| 3 | 2 or 4 modulo 5 | $P$ | K | 603 | 211 | $-11$ | 214, 425 |
| 3 | 3 modulo 5, 1, 2 or 4 modulo 7 | $M$ | F | 613 | 111 | 14 | 015, 123, 345 |
| 3 | 3 modulo 5, 0 or 6 modulo 7 | $P$ | K | 605 | 211 | $-11$ | 214, 425 |
| 3 | 3 modulo 5, 3 or 5 modulo 7, $-M$ a square modulo 19 | $M$ | F | 611 | 111 | 14 | 015, 123, 345 |
| 3 | 3 modulo 5, 3 or 5 modulo 7, $19\mid M$ | $M$ | F | 612 | 111 | 14 | 015, 123, 345 |
| 3 | 3 modulo 5, 3 or 5 modulo 7, $-M$ a nonzero nonsquare modulo 19 | $Q$ | K | 619 | 211 | $-5$ | 125, 514 |

**Why the last three rows cover all remaining cases.** They share the conditions $h\equiv3\pmod5$ and $`h\bmod7\in\{3,5\}`$. Thus $5\mid M$ and $-Q$ is a nonzero square modulo 7. Also
```math
Q=2M-38\equiv 2M\pmod{19}.
```
Since 2 is a nonsquare modulo 19, whenever $-M$ is a nonzero nonsquare, $-Q$ is a square. Thus the last row can use moduli 3, 7 and 19 together, and the preceding two can use 3, 5 and 19 together.

**Filling the table after a successful test.** For A and F use $t=(x,y,z)$. For K combine $y,z$. When $j=0$ take
```math
t=(x,y+z,y-z).
```
The weighted sum of squares is $2N$ and the last two entries are even and congruent to $y\bmod3$. When $j=3$ take
```math
t=\left(\frac x2,\frac{y+z}2,\frac{y-z}2\right).
```
The weighted sum of squares is $N/2$. The last two entries have opposite parity and are both congruent to $-y\bmod3$. When $N=P$ we have $N\equiv2\pmod8$, so $x/2$ is even. When $N=Q$ we have $N\equiv6\pmod8$, so $x/2$ is odd. This gives the two different residue patterns in the table. It also explains the requirement $y>z$ in K. Putting the smaller root first and then taking the absolute value would change the residue of the last entry.

## 2. Two even cases that require no sieve

Both rows have $j=0$, even $h$ and $`h\bmod5\in\{0,3,4\}`$. If $h\equiv2\pmod3$ take $N=(12h+21)/9$, which is congruent to 1 or 5 modulo 8. Multiply the three roots by 3 to obtain the offsets. This gives $111$, $c=21$ and residues 003.

If $h\not\equiv2\pmod3$ take $N=6(h+1)$. It is congruent to 2 or 6 modulo 8 and divisible by 3 but not by 9, so all three roots are units modulo 3. Also $`N\bmod5\in\{0,1,4\}`$. Checking the possible square residues $0,1,4$ one by one shows that we can always choose two roots $X,Y$ for which $X^2+Y^2\equiv0\pmod5$.

If the absolute values of all three roots have the same residue modulo 3, first take all three roots positive. Choose $\varepsilon=\pm1$ so that
```math
\left(\frac{3X+4\varepsilon Y}{5},\,\frac{4X-3\varepsilon Y}{5}\right)
```
are both integers. Their squares still sum to $X^2+Y^2$. If $\varepsilon=1$ the first root is positive and congruent to $-Y$ modulo 3. If $\varepsilon=-1$ the second root is positive and congruent to $-X$ modulo 3. Thus after taking absolute values, some pair of roots has distinct residues.

Let $L$ be the largest root, choose $a$ with a different residue, and denote the remaining root by $d$. Take $t=(a,L+d,L-d)$ with multiplicities 211. Of the last two entries, one is a multiple of 3 and the other is congruent to $-L\equiv a$ modulo 3. The three entries have the same parity, giving 113, 202, 404 or 535. The weighted sum of squares is $2N=12h+12$, as required for $c=12$.

## 3. Establishing the three tests in the table

Apart from the two direct constructions, each row has positive $N$ congruent to 1, 2, 3, 5 or 6 modulo 8 and to 2 modulo 3. Legendre's three-square theorem guarantees representations for these rows and the two in the preceding section. In what follows we may use the [primitivity lemma in Section 3 of the six-exception proof](../08-earlier-constructions-and-lemmas/root-6-residues-0-and-3-six-terms.md) to start from a signed representation $\xi$ whose three roots have greatest common divisor 1.

Suppose no integer representation passes the required test. First restrict the residues of the roots at several small primes, then use reflections to change the representation. If all neighboring representations fail, the possible sequences of reflections are constrained. We show that every such path eventually enters a cycle and each cycle allows just one primitive squared norm.

### Choice of moduli

In the following table 3 is the first prime, $q$ the second and $r$ an optional auxiliary prime. The superscript “zero” indicates that the prime divides $N$. At all other primes $-N$ must be a nonzero square. Direct substitution verifies these conditions for the rows selected in Section 1.

| ID | Test | First prime | $q$ | $r$ | Primes in the final graph |
|---:|:---:|:---:|:---:|:---:|:---|
| 601 | A | 3 | 5 | — | 3, 5 |
| 603 | K | 3 | 5 | — | 3, 5 |
| 605 | K | 3 | 7 | $5^{\text{zero}}$ | 3, 7 |
| 611 | F | 3 | $5^{\text{zero}}$ | 19 | 3 |
| 612 | F | 3 | $5^{\text{zero}}$ | $19^{\text{zero}}$ | 3 |
| 613 | F | 3 | $5^{\text{zero}}$ | 7 | 3 |
| 619 | K | 3 | 7 | 19 | 3, 7 |

At a nonzero square, multiply $\xi$ by a unit and reduce modulo $p^\alpha$ so that the label has squared norm $p-1$ modulo $p^\alpha$. This is possible since $-(p-1)$ and $-N$ are nonzero squares modulo $p$. Each lift requires only a linear congruence with invertible coefficient. At 3 choose the multiplier congruent to 1 modulo 3. At entries marked “zero” record only the residue modulo $p$, using the nonzero vector $\xi\bmod p$ directly. Auxiliary primes are also recorded only to the first power. Each state thus has two or three residue vectors. A and K also record the position of the marked root. All vectors may undergo the same signed permutation, and each label away from 3 may also be negated independently as a whole. The program uses centered representatives and normalizes signs and order by these rules.

### Changing representations by reflections

For each prime $p$ used, take the following integer vectors $e$. All sign choices are independent.

| $p$ | $e$ |
|---:|:---|
| 3 | $(1,\pm1,\pm1)$ |
| 5 | The three cyclic permutations of $(0,1,\pm2)$ |
| 7 | $(1,\pm2,\pm3),(1,\pm3,\pm2)$ |
| 19 | The three cyclic permutations of $(1,3,3)$ with signs on the last two coordinates, together with $(2,\pm3,\pm5),(2,\pm5,\pm3)$ |

Direct reduction shows that these representatives give $p+1$ distinct isotropic lines, exhausting the possibilities. One may also check this by fixing the first nonzero coordinate at 1 and enumerating the others. Write $e\cdot e=k p$, where $k=1$ or $2$, and put
```math
D_p(e)=pI-\frac2k ee^{\mathsf T}.
```
If $p\mid e\cdot\xi$, then $D_p(e)\xi/p$ is an integer representation of the same norm. Modulo $p$ the isotropic lines in $\xi^\perp$ give exactly the available directions. If $-N$ is a nonzero square, complete $\xi$ to an orthogonal basis and denote the squared norms of the other two basis vectors by $a,b$. Then $Nab$ is a nonzero square, so $-a/b$ is a nonzero square and $a X^2+bY^2=0$ gives two directions. If $p\mid N$, the vector $\xi$ itself gives one direction. A second would yield two mutually orthogonal isotropic lines spanning a plane contained in its own orthogonal complement, impossible since the complement has dimension one. Reflections of this latter kind are used only for a single test. Every reflection traversed in the final graph satisfies $p\nmid N$ and thus preserves primitivity. Transport the mark by the permutation induced by the integer matrix modulo 2.

At the prime of a reflection used in the final graph, the reflection loses one digit. To maintain the precision, restore the highest digit of the new label along the one-dimensional column space of $D_p(e)\bmod p$, giving $p$ candidates. At all other primes apply the same integer matrix and multiply by the modular inverse of the denominator. When increasing one modulus, the program enumerates the $p^2$ lifts satisfying the norm congruence and requires both reflections at that prime to return to states surviving at the old level. Include in the transition matrix the signed permutation used to restore canonical form each time.

### Removing successful directions

Suppose the current precision is $(3^\alpha,q^\beta)$. First either omit the auxiliary prime or try one step in each available auxiliary direction in turn. Then take at most $\alpha-1$ steps in each direction for denominator 3. From every position visited take at most $\beta$ steps in each available direction for denominator $q$, with no immediate backtracking within a segment. This retains the label modulo 3 at every point tested. If the second prime divides $N$, its precision stays at one digit and each path uses it at most once. Since the segments use distinct primes, even if a single reflection destroys primitivity, the nonzero labels at unused primes remain.

At a point being tested multiply the linear forms of the two units by their labels $1$ or $-1$ modulo 3 and denote the results by $X,Y$. Denote the remaining form by $Z$. Then $X,Y$ have opposite signs exactly when the absolute values of the units have distinct residues. F removes directions with opposite signs. A removes them if the marked root is a unit. For K, if the marked root is a unit, put it in position $X$ and remove directions satisfying the following inequalities for $s=\pm1$.
```math
-sX>0,\qquad sY+Z>0,\qquad sY-Z>0.
```
These are precisely the conditions of distinct residues and $y>z$.

Clip each of the eight octants starting from its triangle of directions. Each remaining convex polygon together with its residue state forms a vertex. Every direction must be able to reach a surviving target vertex. The program uses the edge normals of both polygons to test necessary conditions for interior intersection. Retain all edges satisfying these conditions and iteratively delete vertices missing a move. An actual representation cannot be lost on a clipping boundary. A unit is nonzero and its absolute value cannot equal $z$. Thus in any finite number of rounds the actual point meets strict failure conditions along every path. A slight perturbation of the starting direction avoids the inverse images of all finitely many clipping edges at once.

### Reaching the same point in two steps

In graphs using two primes, testing only single steps leaves many mutually incompatible directions. We show that reflecting once at one prime and then once at the other always leads to the same representation as a suitable pair of steps in reverse order, up to a final signed permutation.

Let $U$ be the two-step integer matrix product with denominator $pq$, taking $p$ first and $q$ second. Then $UU^{\mathsf T}=p^2q^2I$, and $U$ has rank 1 modulo $q$ with an isotropic line as its row space. Take the representative $e$ of that line listed above, set $k=e\cdot e/q$ and write the rows as $r_i=c_i e+q w_i$. Since all row inner products are divisible by $q^2$,
```math
k c_i c_j+c_i(e\cdot w_j)+c_j(e\cdot w_i)\equiv0\pmod q.
```
Choose $c_i\not\equiv0$. First set $j=i$ and then substitute back to get $k c_j+2e\cdot w_j\equiv0$ for every $j$. Thus every entry of $U D_q(e)$ is divisible by $q^2$. Since $U\xi\equiv0\pmod q$, we also have $q\mid e\cdot\xi$, so we can indeed use $q$ first.

Put $A=U D_q(e)/q^2$. Then $AA^{\mathsf T}=p^2I$ and the rank modulo $p$ is still 1. The same row inner product argument gives $A=G D_p(f)$, where $G$ is an integer orthogonal matrix, hence a signed permutation. Thus
```math
U=G D_p(f)D_q(e).
```
Integrality of the final result ensures divisibility for the second reflection. If the state is normalized after the first step by a signed permutation $J$, replace the second integer matrix by $AJ^{-1}$. It still satisfies the conditions just proved for $A$, so it too factors into a signed permutation and one prescribed reflection.

The program includes all signed permutations preserving the canonical state among the candidate transitions. For every surviving first step, each of the two directions at the second prime must admit a next step that agrees in both endpoint and matrix with two steps in reverse order. If a candidate label represents multiple matrices, the program relaxes the test by omitting the matrix comparison. It still requires that the direction polygon after two steps be able to intersect the image of the starting polygon. Check both orders alternately until stable. The factorization above and the finite-round perturbation argument ensure that no genuine orbit of failures is deleted.

### Cycles and the finite table

The order codes below start with both moduli at the first power. The initial 1 indicates the starting level. Subsequent digits 3, 5 and 7 mean multiplying the corresponding modulus by that prime and checking directions and compatibility. The letters x and y also increase the exponent of the first and second modulus respectively by one, but retain only residue states. Repeatedly delete states missing a move without further directional clipping. The auxiliary prime always stays at the first power.

| ID | Order code | Final states | Distinct axis norms | Largest axis norm | Pairs $(j,h)$ to check |
|---:|:---|---:|---:|---:|---:|
| 601 | 135 | 11 | 4 | 59 | 3 |
| 603 | 13533xyxyxx | 1142 | 63 | 1708194326 | 39 |
| 605 | 1337 | 656 | 22 | 172205 | 0 |
| 611 | 1 | 6 | 1 | 59 | 0 |
| 612 | 13 | 108 | 1 | 59 | 0 |
| 613 | 133 | 8 | 2 | 59 | 0 |
| 619 | 13xyxy | 230 | 19 | 7922 | 1 |

Build the final graph using a fixed normalization rule and no further polygon-intersection requirement. Every move at every state has a unique destination and matrix. Fix a prime $p$ and choose either first step. Choose subsequent steps so that the product of adjacent integer matrices is nonzero modulo $p$. The program checks that such a continuation always exists along the path from every state. Taking the first eligible move in a fixed order forces the state and preceding matrix into a cycle. The program checks that the matrix product $F$ for each cycle satisfies $\operatorname{tr}F\not\equiv0\pmod p$. For a cycle of length $d$ the orthogonal matrix $F/p^d$ has rational nonintegral trace. If it had finite order its trace would be a sum of roots of unity and hence a rational algebraic integer, necessarily an integer, a contradiction. An actual representation is an integer point on a fixed sphere, so only finitely many values occur under repeated traversal. It must lie on the real eigenaxis, since neither eigenvalue on the orthogonal complement is a root of unity. Take
```math
(F_{32}-F_{23}, F_{13}-F_{31}, F_{21}-F_{12})
```
and divide out the common factor of the coordinates to obtain a primitive integer vector on the axis. Since the actual representation is primitive, $N$ must equal the squared norm of this vector.

For graphs using two primes the program also checks that both primes give identical sets of axis norms. Substituting the candidate norms into the row conditions of Section 1 leaves 43 pairs $(j,h)$. The only pair for 619 is $(3,33)$. Here $M=410$ and $Q=782$, with $-M\equiv8$ and $-Q\equiv16\pmod{19}$. We may take $(6,12,21)$. The largest deficit to check is $284699055$, with $j=0$, for which $(12,48493,32639)$ works.

All 43 pairs admit three numerators. Write $b_i=r_i+6a_i$ with $0\le r_i<6$. For a fixed residue triple the deficit in the original formula equals the deficit of that triple plus
```math
\sum_i\left(r_i a_i+6\binom{a_i}{2}\right).
```
Tabulate the three terms separately, add entries from the first two short tables and look up the complement in the third. For each witness the program verifies positivity, the total residue and the original formula. This gives a construction for every deficit and proves the theorem.

## 4. Reproducing the computation

Run the [verification script](../../../lab/native/joint/d603four.py) in [lab/native/joint](../../../lab/native/joint) with the [sieve source](../../../lab/native/joint/d603four.cpp) and [cones.hpp](../../../lab/native/joint/cones.hpp) in the same directory. Use g++ with signed 128-bit integer support and Python 3.9 or later. Keep assertions enabled.

~~~powershell
python -B -X utf8 d603four.py
~~~

The script first checks all row conditions and construction constants by $h\bmod7980$. It then rebuilds the seven final graphs from the first level and verifies uniqueness of the moves, the axis norms and all 43 exceptional witnesses. The last line should be `OK 43 284699055`. The computation is single-threaded. The largest level starts with 58963 candidate states. No precomputed graph tables are needed.

In directional clipping the matrix rows have length at most $D=9\cdot49\cdot5=2205$, the edge normals at most $\sqrt2D$ and the primitive vertex rays at most $2D^2$. One or two further integer matrix steps in the compatibility tests increase lengths by a factor of at most 21. Coordinates still fit in signed 32-bit integers and dot products in signed 64-bit integers. Clipping combinations and cross products use 128-bit integers. Cycle products use Python's arbitrary-precision integers.
