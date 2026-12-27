# Three terms for residues 2 and 3 on the square-root-of-5 lattice

**Theorem.** For each $`j\in\{2,3\}`$ and integer $h\ge0$ there exist three positive integers $b_1,b_2,b_3$ and an integer $n\ge0$ such that
```math
\sum b_i=5n+j,\qquad
5\binom n2+nj-\sum_{i \lt k}\left\lfloor b_i b_k/5\right\rfloor=h .
```
The smallest deficit requiring exactly three terms in both columns is $h=6$. Section 7 proves that the set of deficits requiring exactly three terms in both columns has natural density 1. The appendix also proves that for every $h\ge0$ the numerators of the two triples can be paired so that each pair sums to a multiple of 5.

The upper bound involves a finite computation. We classify three-square representations by residues and directions, then repeatedly apply norm-preserving reflections to seek three suitable positive roots. If all reflections fail, the integer point must lie on one of finitely many computable lines. The 28 graphs leave 244 distinct deficits. Direct substitution into the original formula verifies that both columns have solutions in every case.

## 1. Obtaining three numerators from a three-square representation

Select a row of the table below and take $N=40h+c>0$. Every row satisfies $N\equiv3\pmod 8$. By Legendre's three-square theorem and the [primitivity lemma](../08-earlier-constructions-and-lemmas/root-6-residues-2-and-4-eight-terms.md) there is a primitive integer representation $|x|^2=N$, meaning that the three coordinates have greatest common divisor 1. Reduction modulo 8 shows that all three roots are odd.

If sorting $f|x_i|\bmod5$ gives exactly the first column, take $b_i=(5+|x_i|)/2$. The table gives the parameters for $j=3$. For $j=2$ negate both $f$ and the actual residues. The last column allows arbitrary permutations.

| Pattern | $c$ | $f$ | Actual residues of the three positive roots |
|:---:|---:|---:|:---:|
| 001 | 51 | 1 | 001 |
| 012 | 35 | $-2$ | 024 |
| 011 | 43 | 2 | 033 |
| 114 | 3 | 1 | 114 |
| 124 | $-21$ | 2 | 123 |
| 112 | $-29$ | $-1$ | 344 |

Write $r_i=b_i\bmod5$, so $r_i\equiv3|x_i|\pmod 5$. Checking each row gives
```math
\sum r_i\equiv j\pmod5,\qquad c=51-8\sum_{i \lt k}(r_ir_k\bmod5).
```
This condition is sufficient. Indeed, for any $s$ numerators satisfying $\sum b_i=5n+j$, if the deficit in the original formula is $H$, expansion gives
```math
\sum_i(2b_i-5)^2=40H+25s-24-8\sum_{i \lt k}(r_ir_k\bmod5).
\tag{1}
```
Taking $s=3$ yields $H=h$. The construction requires only some integer representation satisfying the first column. The representation found may have a common factor.

## 2. Available directions at each reflection

Each graph specifies several **graph primes** $p$ and at most two **auxiliary primes** $q$. For the former, $-N$ must be a nonzero square modulo $p$. For the latter, $-N$ must be a square modulo $q$, possibly zero. All primes belong to $3,5,7,11,13,17,19$ and are distinct within each graph. Patterns 001, 124 and 112 use 5 as a graph prime. The other three patterns record only residues modulo 5.

Let $\ell$ be one of these odd primes. An isotropic line modulo $\ell$ is spanned by a nonzero vector $a$ satisfying $a\cdot a=0$. For every $\ell$ used, enumerate integer vectors with $|a|^2=\ell$ or $2\ell$ and remove duplicates representing the same line modulo $\ell$. The program verifies the resulting $\ell+1$ representatives for each prime. This list is complete. Indeed, among the $\ell+1$ projective lines through a point of the isotropic conic, one is tangent and each of the others gives one further isotropic point. Put
```math
D_a=\ell I-\frac{2\ell}{|a|^2}aa^{\mathsf T}.
```
If $a\cdot x\equiv0\pmod\ell$, then $D_ax/\ell$ is an integer representation of the same norm. Reflecting twice returns to the starting point.

When $\ell\nmid N$, the plane $x^\perp$ is a nondegenerate binary space whose determinant differs from $N$ by a nonzero square factor. Since $-N$ is a square, the plane contains exactly two isotropic lines. Thus each graph prime has two reflections that must be available. If $\ell=q\mid N$, we can choose $\langle x\bmod q\rangle$ from the primitive representation. When $q\nmid N$, choose either of the two lines.

### Residue labels

For each graph prime $p$ record $u_p=\lambda_p x\bmod p^\alpha$, where $\lambda_p$ is a unit modulo $p^\alpha$.

- For $p\ne5$ normalize $|u_p|^2$ to $p-1\bmod p^\alpha$ and allow simultaneous negation of the coordinates of $u_p$.
- For $p=5$ normalize $|u_p|^2$ to $1\bmod 5^\alpha$ and fix $\lambda_5\equiv f\bmod 5$. If 5 is not a graph prime, record only $fx\bmod5$. In row 012 primitivity makes this vector nonzero and every permitted reflection is invertible modulo 5.

These units exist because a nonzero square root modulo $p$ lifts one digit at a time. At each auxiliary prime $q$ record only the chosen isotropic line $L_q\subset x^\perp\bmod q$. A reflection of denominator $q$ preserves $L_q$ since $a\cdot x$ changes sign under the reflection. Other moves are invertible modulo $q$ and transport $L_q$ directly.

A counterexample would require every integer representation of the same norm to miss the target positive roots. Thus we can continue sieving even if an auxiliary reflection makes the representation zero modulo $q$. In that case simply retain the original line. All subsequent representations still satisfy the counterexample hypothesis. The primitivity argument in the final graph uses only reflections at graph primes.

Apply the same signed permutation to the representation and all its labels. Take nonnegative centered representatives for the three coordinates modulo 5 or its power and sort them. If choices remain, enumerate the remaining signed permutations. For each other graph-prime label take the first nonzero coordinate to have positive centered representative. For each auxiliary line make its first nonzero coordinate 1. Select the lexicographically least label, breaking ties by the first permutation enumerated. This gives the canonical label and the permutation matrix acting on the real direction.

### Transitions and lifts of labels

A reflection of denominator $p$ divides by $p$ using modular inverses at the other primes. At $p$ one digit is lost. If $u$ represents the known label and the true value is $u+p^\alpha z$, then
```math
D_a(u+p^\alpha z)/p=D_au/p+p^{\alpha-1}D_a z .
```
Since $D_a\bmod p$ has rank one, there are at most $p$ candidates at the original precision. It suffices to complete the missing digit along the column space. Normalize each candidate again. If the permutation is $G$, record the integer matrix $GD_a$ on the edge.

Initially all precisions are one digit. Enumerate nonzero labels satisfying the norm conditions and all admissible lines. To increase the precision at $p$, choose the next digits of two coordinates freely, leaving a coordinate nonzero modulo $p$ for the norm condition to determine uniquely. Reject the lift if either reflection of denominator $p$ fails to reach a surviving label at the old precision. Then repeat the directional sieve below. For a genuine counterexample, the old labels of both the original representation and every successor must survive.

## 3. Sieving labels by real directions

Start each canonical label with all eight octants in three-dimensional space. Represent regions of directions by convex polyhedral cones, viewed as polygons on the sphere. The program need only consider the interior of each octant. It proceeds as follows.

**Remove regions that yield the positive roots.** Check a family of short paths starting at the given label, allowing zero steps for each prime. Process the primes in reverse label order. Each segment uses a single prime and avoids immediate backtracking. Use each auxiliary prime at most once. For graph primes the number of steps is at most the precision, reserving the last digit at 5 for the target test. If the product of denominators implied by these bounds is too large, the program repeatedly shortens a longest segment by one step. This only reduces the set of paths checked.

Let $T$ be the integer matrix product along a path. At the endpoint $f x_i\bmod5$ is known. Enumerate permutations of the target residues. For each nonzero coordinate residue check whether it or its negative can match the target. This determines the sign of the dot product of the corresponding row of $T$ with the original direction. At a zero residue require only that the target also be zero. For each successful pattern remove the intersection of the corresponding open half-spaces from the direction region. Clip one half-space at a time, retaining any part that already violates an inequality.

**Check that each move has a destination.** Consider a direction polygon and a required move. If the actual direction reaches a candidate target polygon under this move, then after placing the two polygons in the same coordinate system, every inward normal of either must have positive dot product with at least one vertex ray of the other. The program tests only this necessary condition and may retain extra candidates. For each move store one available destination provisionally. If it is later deleted, seek another. Delete the source polygon whenever some move has no destination. Perform at most 91 rounds and retain labels with remaining polygons.

In the presence of auxiliary primes, the first auxiliary reflection can pair labels by an involution. The program verifies for each pair that the normalized labels map to one another. Process only the lexicographically smaller member. If a transition reaches the larger one, append an auxiliary reflection, transforming the direction as well. Restore paired labels after each sieve round. Recompute all final output edges without this additional auxiliary reflection.

**Boundaries do not affect the result.** Under any admissible reflection used here, an actual integer representation still has three odd coordinates, so all signs needed to test the positive roots are strict. For any finite number of rounds consider all the finite paths used and the inverse images of the clipping planes together. An arbitrarily small perturbation of the initial direction can preserve every actual sign test while avoiding all artificial boundaries along these paths. If a genuine label were deleted, one could make such a perturbation along the dependencies of the finite sequence of deletions. Checking in reverse deletion order, the actual perturbed destinations guarantee compatibility, a contradiction. Only labels pass between lifts, so the perturbation can be chosen afresh each time.

**Preliminary sieve for graph 27.** After one lift first divide directions into $8\cdot6=48$ classes by coordinate signs and the strict ordering of absolute values. Each closure is a signed permutation of the cone $x_1\ge x_2\ge x_3\ge0$. If a polygon meets the interior of a class, each of its three strict order conditions must hold at some vertex. Retain every class satisfying this necessary condition. Use the inward-normal condition above to precompute a compatibility table between classes. Test every required move for at most 80 rounds. Then repeat fine clipping from scratch for the surviving labels.

## 4. Compatibility of the two reflection orders in graph 28

The last graph needs an extra test between two lifts. Its graph primes are $p=7,r=19$, and it also retains two auxiliary lines modulo 3 and 13.

**Commuting-square lemma.** From the same representation choose any admissible line for denominator $p$ and one for denominator $r$. First perform the $p$-reflection, then use the line modulo $r$ transported by the first step for the $r$-reflection. Do the same with the order reversed. The two endpoints differ by a signed permutation and therefore have identical canonical labels.

For the proof we may omit the intermediate normalization by transporting the second reflection back to the original coordinate system. Let $X,Y$ be the integer matrix products for the two paths. Then
```math
XX^{\mathsf T}=YY^{\mathsf T}=(pr)^2I.
```
Modulo $p$ both have rank one with the same row space. When the reflection of denominator $p$ comes first, its row space is the chosen line modulo $p$ and the second step is invertible modulo $p$. Conversely, if the first step is $D/r$, the line for the second is spanned by $Da\bmod p$. The pulled-back row space is spanned by $(Da)^{\mathsf T}D=r^2 a^{\mathsf T}$. The argument modulo $r$ is identical.

Take rows $u,v$, one from each of $X,Y$. If both are nonzero modulo $p$, write $v=\lambda u+pw$ with $p\nmid\lambda$. Since $p^2\mid |u|^2,|v|^2$, expansion gives $p\mid u\cdot w$ and hence $p^2\mid u\cdot v$. If a row vanishes modulo $p$, add another row of the same matrix nonzero modulo $p$, apply the previous argument and subtract. This works because all integral combinations of rows still have squared norm divisible by $p^2$. The same holds for $r$. Consequently
```math
YX^{\mathsf T}/(pr)^2
```
is an integer orthogonal matrix and hence a signed permutation. Both auxiliary primes are coprime to $pr$, so their lines also differ by this same signed permutation. The canonical endpoint labels therefore coincide. This proves the lemma.

Rebuild the edge list among surviving labels. Require each auxiliary reflection also to reach a surviving label. For each candidate edge of denominator $r$ and each required move of denominator $p$, check that some subsequent move of denominator $p$ can reach an endpoint obtained by first taking the given $p$-move and then some $r$-move. If none exists, delete the candidate edge. Repeat with $p,r$ interchanged. Delete the original label if a required move has no edge. For endpoints we require only equality of canonical labels. We do not even insist on the particular second line specified by the lemma, so every edge used by a genuine counterexample survives.

This round reduces $774965$ labels to $5078$. Raising the precision at denominator 7 by one more digit and applying the directional sieve leaves $3382$ labels in the final graph.

## 5. Cycles mixing different primes

At the end of each graph computation discard directional information and the history of edge deletions. Rebuild all graph-prime transitions among surviving labels. For each move, if exactly one candidate completion of the missing digit reaches the final graph, this move uniquely determines the successor label and the integer matrix. Use only such moves below.

Starting at any label, record an additional line modulo $p$ for each prime $p$ used so far. Initially all records are empty. In a fixed order choose the first admissible move with unique successor whose integer matrix $B$ sends none of the recorded lines to zero. Update the lines with $B$. If the denominator $p$ appears for the first time, record the column space of $B\bmod p$. Starting with empty records at every label, the program checks that every state reached admits a move.

Finiteness of the state space forces a cycle. Let $F$ be the integer matrix product and $d$ the denominator product around the cycle. Any prime $p$ occurring in the cycle already has a recorded line at the start, since a record never disappears once created. The rank of $F\bmod p$ is at most one and its action on that line is nonzero, so $\operatorname{tr}F\not\equiv0\bmod p$. The program also checks this directly for the first prime in the cycle.

Thus the orthogonal matrix $F/d$ has rational nonintegral trace. If it had finite order, all its eigenvalues would be roots of unity and its trace would be an algebraic integer, a contradiction. Hence it has a real eigenaxis and acts by a rotation of infinite order on the perpendicular plane. On repeated traversal of the cycle an actual integer point always lies in the finite set of vectors of norm $N$, so it must lie on this real axis. An axis vector is
```math
(F_{32}-F_{23},\,F_{13}-F_{31},\,F_{21}-F_{12}),
```
which we divide by the greatest common divisor of its coordinates to obtain a primitive vector. Every denominator $p$ used along the way is coprime to $N$. A reflection preserves primitivity because only $p$ could become a new common factor and $p\nmid N$. Thus $N$ is exactly the squared norm of this primitive vector.

Collect all such axis norms for each graph. Whenever $N$ gives a nonnegative integer $h=(N-c)/40$ satisfying the applicability conditions for that graph, search separately for three positive integers for each $j=2,3$. Fix the three residues $r_i$ and write $b_i$ as $r_i+5a_i$. By (1) the increase in deficit relative to the three residues themselves is
```math
\sum_i\left(a_i r_i+5\binom{a_i}{2}\right).
```
Tabulate the values of these three univariate functions separately, enumerate the first two terms and look up the remainder in the third. Require $a_i\ge1$ for a zero residue. Check each solution found against the original formula.

## 6. Reproduction checklist

Each row starts with the positive-root pattern. In the middle, positive numbers are graph primes other than 5 and the absolute values of negative numbers are auxiliary primes. The final field gives the computational order. A leading hyphen requests one sieve pass at the initial precision. The digit 0 raises the precision at 5, and 1 and 2 refer respectively to the first and second positive numbers in the middle. An asterisk requests the preliminary sieve on 48 direction classes immediately after the next lift. The letter g inserts the commuting-square test of Section 4.

| Graph | Program arguments | Final graph labels | Distinct axis norms | Largest axis norm | Deficits to check | Largest deficit to check |
|---:|:---|---:|---:|---:|---:|---:|
| 1 | `124 3 -1010101` | 939 | 81 | 728921 | 16 | 3644 |
| 2 | `112 3 -7 -1011101` | 4249 | 135 | 6345626 | 24 | 2905 |
| 3 | `112 3 11 -10101` | 1389 | 83 | 118421 | 14 | 1993 |
| 4 | `012 3 7 -11212` | 387 | 31 | 39268925 | 4 | 93 |
| 5 | `012 3 11 -11111` | 160 | 16 | 467184665 | 5 | 84 |
| 6 | `012 3 13 -11111` | 517 | 35 | 8921675 | 16 | 223041 |
| 7 | `012 3 17 -11111` | 419 | 40 | 1213835 | 11 | 30345 |
| 8 | `012 3 19 -11111` | 690 | 58 | 1103123 | 12 | 21276 |
| 9 | `012 7 11 -3 -112` | 218 | 18 | 1492125 | 6 | 11953 |
| 10 | `011 3 7 13 -111` | 94 | 12 | 3818 | 0 | — |
| 11 | `011 3 7 -11 -1112` | 372 | 22 | 34067 | 2 | 22 |
| 12 | `124 11 -3 -0001` | 1289 | 98 | 9113451 | 15 | 1899 |
| 13 | `124 13 -3 -0001` | 2840 | 181 | 141411219 | 28 | 3535281 |
| 14 | `124 17 -3 -0001` | 1316 | 101 | 60275843499 | 22 | 1506896088 |
| 15 | `124 7 -11 -001` | 1052 | 68 | 945139 | 13 | 23629 |
| 16 | `001 7 11 -3 -001` | 347 | 35 | 25926 | 5 | 96 |
| 17 | `001 11 13 -3 -001` | 468 | 44 | 22866 | 9 | 330 |
| 18 | `001 7 13 -3 -001` | 555 | 42 | 204546 | 7 | 108 |
| 19 | `001 13 17 -3 -001` | 1551 | 88 | 2538771 | 14 | 63468 |
| 20 | `001 13 19 -3 -001` | 1143 | 75 | 241179 | 12 | 767 |
| 21 | `001 17 19 -3 -001` | 1602 | 94 | 327099 | 13 | 4209 |
| 22 | `112 3 -13 -1011101` | 2708 | 101 | 1147211 | 13 | 28681 |
| 23 | `112 11 13 -7 -001` | 3379 | 119 | 884131 | 20 | 22104 |
| 24 | `112 11 13 -17 -001` | 2995 | 108 | 494326 | 23 | 7295 |
| 25 | `112 11 13 -19 -001` | 3357 | 115 | 136419 | 17 | 2807 |
| 26 | `112 11 17 -19 -001` | 5860 | 173 | 2869171 | 38 | 71730 |
| 27 | `114 7 11 13 -*112` | 1301 | 101 | 793558 | 18 | 14259 |
| 28 | `114 7 19 -3 -13 -1g1` | 3382 | 102 | 15670227 | 30 | 388863 |

**Congruence coverage.** Enlarge the modulus successively by $3,7,11,13,17,19$. At each stage extend only the previously uncovered residues to all possible new residues. Then test them using the graphs whose parameter primes have all appeared. The condition modulo 5 depends only on $c$. For each class test $N>0$ at its least nonnegative representative. Once it holds, it holds for all larger deficits in that class. The successive results are

| Modulus | 3 | 21 | 231 | 3003 | 51051 | 969969 |
|---:|---:|---:|---:|---:|---:|---:|
| Uncovered residues | 2 | 7 | 10 | 4 | 5 | 0 |

Omitting graph 28 in the last row leaves precisely $25074,212547,440775,581223,766815\bmod969969$. The last graph need only cover these five classes. The union of all graph lists contains 244 distinct deficits, the largest $1506896088$. Direct checks for both columns find solutions in every case, proving the three-term bound.

**Integer ranges.** Label keys use mixed-radix packing. Let $m_0$ be the modulus at 5 and $m_i$ the other moduli. The program checks $(\lfloor m_0/2\rfloor+1)\prod_{i>0}m_i<2500000$. Each key is smaller than the cube of this quantity and fits in an unsigned 64-bit integer. The bound $D$ on the product of denominators along short paths in the directional sieve is 32000, or 36500 for graph 28. Every inward normal has length at most $D$. Clipping vertices are cross products of two inward edge normals and have length at most $D^2$. The sum of the two dot products used to orient an intersection has absolute value at most $2D^4<2^{63}$. Compatibility checks compose at most one extra auxiliary reflection, so dot products have absolute value at most $19^2D^3<2^{63}$. The cyclically stored inward normals are oriented consistently so that successive cross products give the vertex directions. The program checks this at every vertex. Cycle matrix products use Python's arbitrary-precision integers.

**Running independently.** The [verification program](../../../lab/native/joint/d523three.py) and the [directional sieve](../../../lab/native/joint/d523three.cpp) are in the same directory and share the same base filename. In a terminal with Python 3.9 or later and a C++17-capable g++, change to [lab/native/joint](../../../lab/native/joint) and run any of the following commands.

~~~powershell
python -B -X utf8 d523three.py --coverage
python -B -X utf8 d523three.py 28
python -B -X utf8 d523three.py
~~~

The first checks congruence coverage only, the second recomputes the last graph, and the third recomputes all 28 graphs in order. The single-threaded program compiles the source and generates data for the current graph in a temporary directory. Each output row gives the parameters, final graph label count, number of distinct axis norms, largest axis norm, number of deficits to check and largest such deficit, in that order. The maximum of an empty set is recorded as $-1$. A full run should end with `OK 28 244 1506896088`. If an error occurs, retain the graph number from the last line beginning with `>` and the error message immediately following it.

## 7. Optimality of the three-term bound

Appending a numerator 5 preserves the deficit and residue, as is immediate from (1). Thus it suffices to test whether exactly two terms can work. In either column the product of the two numerator residues modulo 5 can only be $0,1,2$. By (1) at least one of the following three integers must be a sum of two squares.
```math
40h+10,\qquad 40h+18,\qquad 40h+26 .
\tag{2}
```

At $h=6$, each of the last two numbers $258=2\cdot3\cdot43$ and $266=2\cdot7\cdot19$ has a prime congruent to 3 modulo 4 occurring exactly once, so neither is a sum of two squares. The first number $250=5^2+15^2=9^2+13^2$ has only these two representations in absolute values. Both terms $2b_i-5$ are at least $-3$, hence both are positive in these representations. The corresponding numerator pairs are $(5,10)$ and $(7,9)$, with sums congruent to 0 and 1 modulo 5 respectively. Thus both columns require three terms. The table gives two-term solutions for the preceding deficits and three-term solutions here.

| $j$ | $h=0$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 2 | 1,1 | 1,6 | 6,6 | 4,8 | 3,9 | 2,10 | 2,6,9 |
| 3 | 1,2 | 2,6 | 1,7 | 6,7 | 4,9 | 3,10 | 2,8,8 |

For an explicit infinite arithmetic progression take $h\equiv23\pmod {53361}$. Since $`53361=3^2\,7^2\,11^2`$, the three numbers in (2) are divisible exactly once by $3,7,11$ respectively. Thus both columns require three terms.

Finally fix any constant $c$ in (2). For every prime $p$ congruent to 3 modulo 4, if $40h+c$ is a sum of two squares, $p$ cannot divide it exactly once. Thus at least $p-1$ deficit classes modulo $p^2$ are excluded. By the Chinese remainder theorem, for any finite collection of such primes the upper density of attainable deficits is at most
```math
\prod_p\left(1-\frac{p-1}{p^2}\right).
```
This product tends to zero. Here is a short proof. For $s>1$ let $L(s)=1-3^{-s}+5^{-s}-7^{-s}+\cdots$. The alternating series gives $0<L(s)\le1$. Dividing Euler products yields
```math
\frac{(1-2^{-s})\zeta(s)}{L(s)}
=\prod_{p\equiv3\bmod4}\frac{1+p^{-s}}{1-p^{-s}}.
```
As $s\downarrow1$ the left side tends to infinity. Taking logarithms shows that $\sum_{p\equiv3\bmod4}1/p$ diverges. Hence the upper density above is zero. The union for the three constants still has density zero, so a set of deficits of density 1 requires exactly three terms in both columns.

## Appendix. Pairing the numerators of the two columns

**Stronger statement.** For every $h\ge0$ we can simultaneously choose three positive integer numerators in each of columns $j=2$ and $j=3$ and reorder them so that
```math
b_i^{(2)}+b_i^{(3)}\equiv0\pmod5\qquad (i=1,2,3).
```
If all six numerators must satisfy the same lower bound, the complete lists of exceptions are

| Lower bound on numerators | Deficits with no pairing |
|---:|:---|
| 1 | None |
| 2 | $1,4$ |
| 3 | $0,1,2,4,6,7,10,12,14,49$ |

For example, at $h=1$ take $(2,4,1)$ in column 2 and $(3,1,4)$ in column 3. Each of the three pairs sums to 5.

Fix a deficit and an applicable graph. If the deficit is absent from that graph's checklist, the positive-root condition in the first table is attainable separately in both columns. The representations may differ, but the three root residues are simultaneous negatives of one another, so the numerators can be paired. The roots are positive and odd, so all six numerators are at least 3. Only the 244 deficits on the checklists remain.

Let $m=1,2,3$ be the required lower bound. Write $r$ for the three numerator residues of column 3 in nondecreasing order. There are seven possibilities. Column 2 must use the opposite residues. For each residue $a$ the possible values of $2b-5$ are exactly
```math
2\bigl(m+((a-m)\bmod5)\bigr)-5+10k,\qquad k=0,1,2,\dots .
```
Their squares strictly increase. Use (1) to determine the required sum of three squares. Exhausting the first two terms and looking up the third gives a necessary and sufficient test for each residue pattern. This retains admissible small roots such as $-3,-1$. After all graphs are complete, `paircheck` in the verification program checks the three lists individually.
