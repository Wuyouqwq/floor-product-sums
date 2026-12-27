# Three terms for residues 1 and 4 on the square-root-of-5 lattice

**Proposition.** For every integer $h\ge0$ we can choose three positive integer numerators in each of the columns $j=1,4$, denoted by $b_i^{(j)}$, satisfying
```math
\sum_i b_i^{(j)}=5n_j+j,\qquad
5\binom{n_j}2+n_j j-\sum_{i \lt k}\left\lfloor b_i^{(j)} b_k^{(j)}/5\right\rfloor=h .
```
We can simultaneously arrange that
```math
b_i^{(1)}+b_i^{(4)}\equiv0\pmod5\quad(1\le i\le3).
```
Deleting a numerator 5 preserves the residue and deficit, so at most three exceptional numerators are needed. Section 8 proves optimality. The set of deficits requiring exactly three terms in both columns has natural density 1. For example, every $h\equiv8\bmod441$ requires three terms.

## 1. Scope of the proof and lower bounds for paired numerators

Together the congruence conditions of the graphs cover all classes modulo $51051=3\cdot7\cdot11\cdot13\cdot17$. Whenever the extra branches for target 012 are used, all nine branches of Section 5 are checked, so 5 can be omitted from the covering modulus. It suffices to check the least nonnegative representative of each class. The three-square norms increase with the deficit, so positivity also extends from the representative to the entire class.

If both columns must retain three terms paired coordinate by coordinate, the complete results for a common lower bound on the six numerators are as follows.

| Lower bound on numerators | Deficits with no pairing |
|---:|---|
| 1 | None |
| 2 | 2 |
| 3 | $0,1,2,3,5,8,10,14,24,31,32$ |

For instance, at $h=2$ take $(1,6,4)$ and $(4,4,6)$. We first establish a lower bound of 3 outside a finite list, then decide the cases on the list exactly from the original formula.

## 2. Six target patterns for positive roots

Let $N=40h+c>0$. In every row $N\equiv3\bmod8$. By [Gauss's primitive three-square theorem](https://www.ias.edu/sites/default/files/video/jean.pdf#page=2) there is a primitive integer representation $|x|^2=N$ with all three roots odd. Set $\delta=1$ for $j=1$ and $\delta=-1$ for $j=4$. If sorting $\delta f|x_i|\bmod5$ gives the target in the first column, take $b_i=(5+|x_i|)/2$.

| Target | $c$ | $f$ | $\lvert x_i\rvert\bmod5$ for $j=1$ |
|---|---:|---:|---|
| 124 | 11 | 1 | 124 |
| 112 | 19 | 2 | 133 |
| 011 | 27 | 1 | 011 |
| 012 | 35 | $-1$ | 034 |
| 001 | 59 | $-2$ | 002 |
| 114 | $-13$ | $-2$ | 223 |

In the other column the residues of the actual positive roots are simultaneously negated. Set $r_i=3|x_i|\bmod5$ in each row. These are the numerator residues, and one checks that
```math
\sum r_i\equiv j\pmod5,\qquad
c=75-4j(5-j)-8\sum_{i \lt k}(r_i r_k\bmod5).
```
To see directly that this gives the required deficit, substitute $S=\sum b_i=5n+j$ into the identity
```math
40\left(5\binom n2+nj\right)=4S^2-20S+4j(5-j).
```
For each floor term subtract $8b_i b_k-8(r_i r_k\bmod5)$. The cross terms cancel, leaving $40h=\sum(2b_i-5)^2-c$. In the reverse construction all three roots are positive and odd, so all six numerators are at least 3.

## 3. Reusing existing sieve graphs

Call a graph prime $p$ splitting if $-N$ is a nonzero square modulo it. All graph primes listed in the table must split. At an auxiliary prime $q$ we require only that $-N$ be a square, possibly zero. Every row requires $N>0$.

Section 6 of the [three-term proof for residues 2 and 3](root-5-residues-2-and-3.md) already verifies the following graphs, in rows 1, 3, 2, 12, 13, 15, 22, 27, 17 and 23 respectively. The bounds in the table are the primitive axis-norm bounds from those graphs. Although the three-square constants differ, the direction sieve uses only the normalized labels, positive-root targets, oddness of all roots and the splitting or auxiliary conditions at each prime. Under these same hypotheses the original norm restrictions apply unchanged. The finite lists of deficits must be recomputed with the new $c$. Both columns use the same normalized positive-root target, giving opposite actual numerator residues.

| Target | Graph primes | Auxiliary prime | Upper bound on primitive axis norms |
|---|---|---|---:|
| 124 | 3, 5 | None | 728921 |
| 112 | 3, 5, 11 | None | 118421 |
| 112 | 3, 5 | 7 | 6345626 |
| 124 | 5, 11 | 3 | 9113451 |
| 124 | 5, 13 | 3 | 141411219 |
| 124 | 5, 7 | 11 | 945139 |
| 112 | 3, 5 | 13 | 1147211 |
| 114 | 7, 11, 13 | None | 793558 |
| 001 | 5, 11, 13 | 3 | 22866 |
| 112 | 5, 11, 13 | 7 | 884131 |

Thus for the existing graphs only $0\le h\le 3535280$ needs rechecking. Enumerate $r_i\in[0,4]$ satisfying $\sum_i r_i\equiv j\bmod5$. Start with the deficit of the residue triple and write $b_i=r_i+5a_i>0$. Each term increases the deficit by $r_i a_i+5\binom{a_i}2$. Use bit $h$ of an integer to represent attainability of the deficit. For each term take the bitwise OR of left shifts by all admissible increments and discard high bits outside the range. If the initial deficit is negative, shift the entire range first and realign at the end. To check the pairing of the two columns simultaneously, first impose $b_i\ge3$. For each fixed residue pattern in column 1, intersect its bitset with the bitset for the opposite pattern in column 4, then take the union over patterns. Only the 11 deficits listed in Section 1 remain uncovered. For these use the same decomposition by residues to test lower bounds 2 and 1 separately.

## 4. Finite sieving for the new graphs

Use the reflections and directional clipping of the [proof for residue zero](../08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md) and the [supplementary three-term proof](root-5-residues-2-and-3.md). On an isotropic line modulo $p$ choose a representative of squared norm $|a|^2=p$ or $2p$ and put
```math
D=pI-\frac{2p}{|a|^2}aa^{\mathsf T}.
```
The program verifies that there are $p+1$ distinct lines for each prime. If $x\cdot a\equiv0\bmod p$, then $Dx/p$ is an integer vector of the same norm. At a splitting prime exactly two lines are available and both moves preserve primitivity. At each auxiliary prime record one isotropic line perpendicular to $x$ and try the corresponding reflection once for additional directional clipping. Transport this line under moves at other primes. Under its own reflection keep the same line, since $a\cdot x$ changes sign. We allow two auxiliary primes and do not require the reflected vectors to be primitive.

In the graph use labels modulo $p^\alpha$ to record unit multiples of $x$. Normalize the squared norm to $p-1$, except at graph prime 5, where it is normalized to 1 and the multiplier modulo 5 is fixed at $\delta f$. Even when 5 is not a graph prime, record the vector $\delta f x$ modulo 5. Once the normalized three-square label modulo 5 is fixed, lift one digit at a time as before. At every splitting prime the unit square roots lift because they are nonzero and the prime is odd. Apply the same signed permutation to all labels and the actual direction. Normalize auxiliary lines projectively and allow independent overall sign changes for each remaining label away from 5. Under each $D/p$ move, the corresponding label $v$ becomes $Dv/p$ with one digit of precision lost. Enumerate the missing last digit along the one-dimensional image of $D\bmod p$. For other labels divide by $p$ using a modular inverse. When increasing the precision of a label, the norm congruence gives $p^2$ lifts. Require both moves, reduced by one digit, to reach surviving labels at the preceding level.

Start each state with eight octants. In reverse order of the primes listed in the program, try successive segments of nonbacktracking paths allowed by the precision, including zero steps. Reserve one digit modulo 5 for sign tests. The program may shorten a segment to keep integers in range. At each intermediate point test the positive-root target using the label modulo 5 and the signs of the actual dot products with the rows of the reflection matrix. Ignore signs for zero residues. A successful region is the intersection of at most three strict half-spaces. Clip it from the candidate directions. Since actual outputs are all odd, for any finite set of sign tests one can avoid all clipping boundaries and their inverse images in a small neighborhood. Keeping only direction blocks with interior therefore loses no counterexample.

Each direction block must have a successor in every required direction. Test for intersection with matching orientation using the necessary condition that each inward normal of either block have positive dot product with some vertex of the other. Repeatedly remove blocks that cannot continue. When the two-diagonal test below is not used and auxiliary lines are present, one may first fold paired labels as in the [pairing method of the supplementary proof](root-5-residues-2-and-3.md), sieve them and restore the pairs afterward. Each round may stop early at its step limit. This only weakens the necessary conditions.

### Interchanging steps and testing both diagonals

Two reflections associated with distinct graph primes $p,q$ can be interchanged. For the two initial lines, after taking one step transport the other line by that step's matrix. The matrix is invertible modulo the other prime, so the corresponding reflection is admissible. The two paths of length two give integer matrices $X,Y$ with common denominator $pq$. Both row spaces modulo $p$ are the first line and both row spaces modulo $q$ are the second. Hence $YX^\mathsf T/(pq)^2$ is a signed permutation. Indeed, take one row $u,v$ from each matrix, both nonzero modulo $p$. Then $v=\lambda u+pw$ with $\lambda$ a unit. From $p^2\mid u^2,v^2$ we get $p\mid u\cdot w$, hence $p^2\mid u\cdot v$. For a zero row modulo $p$ add a row nonzero modulo $p$ and subtract it afterward. The same argument works modulo $q$. Thus the quotient matrix is integral and orthogonal. Normalizing signed permutations can be absorbed into subsequent moves or the terminal signed permutation. Different integer representatives for the normal of the same modular line also give reflections differing only by left multiplication by a signed permutation, by the single-prime argument above.

The program uses two refinements.

- The letter $g$ denotes a square test using labels only. Given a $p$-direction, the set of labels reachable by taking that direction followed by $q$ must intersect the candidate endpoints obtained by taking a given $q$-edge followed by $p$. Remove any $q$-edge that fails this test. If a required direction has no successor, remove the label. Transport auxiliary labels simultaneously.
- Levels marked with an asterisk also test actual directions. Suppose a $p$-edge leads from the source block $X_0$ to $Y_0$. For every $q$-direction at $Y_0$ there must be a path in the opposite order $X_0\to U_0\to Z_0$ to the same block $Z_0$. The two integer matrix products must coincide. Both diagonals $X_0,Z_0$ and $Y_0,U_0$ must be directionally compatible under their respective transformations, and the reverse edges must exist. Enumerate all signed permutations preserving the terminal label so that both paths can use the same terminal representative. This test does not fold auxiliary labels. See the [two-diagonal proof for denominator 7](root-7-residues-3-and-4.md).


## 5. Extra tests for target 012

In this row $N=40h+35$ is always divisible by 5, and $\delta f=\pm1$. Prefix 012 with a digit $k$ to specify the branch below. At each point where positive roots can be tested, we can also try the integer matrix $D=5I-2aa^\mathsf T,\ |a|^2=5$.

**If $5\parallel N$, take $`k=N/5\bmod5\in\{1,2,3,4\}`$.** Primitivity ensures that the label modulo 5 is $v=\delta f x\ne0$. It spans an isotropic line, the only isotropic line perpendicular to it. Choose $a$ parallel to this line. Besides testing $x$ directly we may test $Dx/5$. Adding $5u$ to any nonzero coordinate of $v$ uniquely determines $u\bmod5$ such that the lift $z$ satisfies $|z|^2\equiv 5k\bmod25$. Then $Dz/5\bmod5$ is the actual residue $\delta f Dx/5\bmod5$. Indeed, if two lifts differ by $5w$, then $v\cdot w\equiv0\bmod5$ and therefore $Dw\equiv0\bmod5$.

**If $25\mid N$, take $`k=5+(N/25\bmod5)\in\{5,6,7,8,9\}`$.** Start from a primitive representation $|x|^2=N/25$. The splitting conditions away from 5 are unchanged. For each of the six lines test $Dx$. These are integer three-square representations of norm $N$, with label given directly by $Dv\bmod5$. In these branches multiply the primitive axis norms by 25 after extracting them.

## 6. Reducing the final graphs to a finite set of cases

Rebuild edges between surviving labels, retaining all possible successors and their numerator matrices in each required direction. If a direction has just one remaining edge, a genuine counterexample must follow that edge when taking this step. The program chooses forced steps in priority order. For each prime $p$ used so far it records the one-dimensional image of the current matrix product modulo $p$. On first using $p$ take the image of the current matrix modulo $p$, then transport it under each subsequent left multiplication. If the image vanishes, choose another forced step. When the label and all image lines recur, we obtain a repeatable cycle.

Let $B$ be the product of the numerator matrices around a cycle, $m$ its denominator and $p$ the first prime used. The program asserts $p\nmid\mathrm{tr}(B)$, so $\mathrm{tr}(B/m)$ is not an integer. If a counterexample traverses this cycle, repeating it gives integer vectors of constant norm, so some positive power fixes the starting vector of the cycle. If the orthogonal matrix $B/m$ had finite order, its trace would be a rational algebraic integer, a contradiction. Thus its nonreal conjugate eigenvalues are not roots of unity. Periodic points must lie on the remaining real eigenline, whose eigenvalue may be $1$ or $-1$. A vector along this line is
```math
(B_{32}-B_{23},B_{13}-B_{31},B_{21}-B_{12})
```
Divide by the greatest common divisor of its coordinates to obtain the primitive direction. Only reflections at splitting primes occur along the path, so primitivity is preserved throughout. The only possible norm is therefore the squared norm of this primitive direction. The path leading into the cycle also preserves the norm.

Remove the starting points accounted for by known axis norms. Among the remaining labels repeatedly delete any label lacking a successor in some required direction. This remains necessary for every counterexample whose norm is not yet known. Continue with another priority order of the primes. Some formerly branching directions now give forced steps. The program asserts that no labels remain at the end. All norms not settled directly by the positive-root sieve are now in a finite table. For each possible deficit enumerate sums of increments for $b_i=r_i+5a_i$ in each column and substitute the three positive numerators found into the opening equation. The two columns may use different three-square representations, but the numerator residue patterns must be negatives of each other.


## 7. Reproducing the computation

The source files are [d514three.cpp](../../../lab/native/joint/d514three.cpp) and [d514three.py](../../../lab/native/joint/d514three.py) in the computation directory. No precomputed graphs are needed. The script's `REF` stores the bounds on the previous graphs from Section 3. The first 3 keys omit the refinement order and use 728921, 118421 and 6345626 from rows 1, 3 and 2 of the original table respectively. The new rows are listed in $\mathrm{ROWS}$. Negative primes in the command denote auxiliary primes. The target automatically determines whether 5 is included as a graph prime. The last string of each row starts at the initial precision. A hyphen requests one sieve pass, and a digit raises the precision of the corresponding label by one digit and repeats the sieve. Index 0 is reserved for 5. Other primes are numbered from 1 in order of appearance. An asterisk enables the two-diagonal test at the immediately following level. The letter $g$ applies the square test to the current surviving labels.

In the directory containing both source files use Python 3 and a C++17-capable g++. Paste the following commands separately into PowerShell. The first two quickly reproduce the congruence coverage and the initial range for both columns. The last includes both and rebuilds all new graphs from source. The computation is single-threaded throughout. Keep assertions enabled. To recompute just one new row, append its row number starting at 1.

~~~powershell
python -B -X utf8 d514three.py --coverage
python -B -X utf8 d514three.py --small
python -B -X utf8 d514three.py
~~~

Expected congruence output is `coverage 51051 51051 []`. The initial range runs from $0$ to $3535280$, listing the 11 deficits requiring separate checks for a lower bound of 3. The final summary for the 38 new graphs is `OK 38 232 242716357`. In the reduced list, graphs 37 and 38 together cover the 38 classes missed by the first 36 graphs and the older graphs. Graph 37 uses target 001 and graph primes 5, 7 and 17. Its final graph has 2991 labels and yields 191 primitive axis norms. Graph 38 uses target 112, graph primes 5 and 7 and auxiliary primes 3 and 13. Its final graph has 4967 labels and yields 129 primitive axis norms.

In total the new graphs require checking 232 distinct deficits. Only $242716357$ from graph 4 exceeds the initial range. Here is a direct pair of solutions with lower bound 3.
```math
(15,35600,34061),\quad(35,34275,35394).
```
For instructions on rebuilding the earlier graphs, see the reproduction checklist in the proof cited in Section 3. The present script reads only the ten built-in bounds for those graphs.

The three numbers on the last line are the graph count, the total number of distinct deficits and the largest deficit, respectively. If the program stops early, check the last row number displayed, its parameters and the full error message.

## 8. Optimality of the three-term bound

If two or fewer numerators suffice, pad the list to length two with 5. Denote the residues by $r,s$. Expanding as in Section 2 gives
```math
(2b_1-5)^2+(2b_2-5)^2=40h+34-8(rs\bmod5).
```
The possible constants in either column are $34,10,2$. Take $h\equiv8\bmod441$. The first two right-hand sides have residues 3 and 6 modulo 9 respectively, and the third has residue 28 modulo 49. A prime congruent to 3 modulo 4 dividing a sum of two squares must divide both roots. Thus none of the three right-hand sides is representable and both columns require exactly three terms.

In fact the congruence sieve in Section 7 of the [three-term proof for residues 2 and 3](root-5-residues-2-and-3.md) works for any fixed constant. Even after taking the union over the three constants, the deficits attainable with at most two terms have density zero. Hence a set of deficits of density 1 requires exactly three terms in both columns.
