# A four-term construction with at most three distinct numerators on the square-root-of-3 lattice

**Theorem.** For any integers $h\ge0$ and $`j\in\{0,1,2\}`$, there are at most four positive integer numerators $b_i$, taking at most three distinct values, such that

```math
W=\sum b_i=3m+j,\qquad
3\binom m2+mj-\sum_{i \lt l}\left\lfloor\frac{b_i b_l}3\right\rfloor=h .
```

The numerator 3 corresponds to the main term $\sqrt3$. Here we choose a solution separately for each residue. If we use four terms, at least two coincide. The [construction with three shared initial terms](root-3-positive-root-criterion.md) allows all four terms to be distinct. The [earlier five-term proof](../08-earlier-constructions-and-lemmas/root-3-five-terms-and-a-finite-graph.md) selects one of two quadratic forms according to the residue modulo 5. Here we use only the ordinary sum of three squares and two multiplicity patterns. For residue 0 the two candidate norms satisfy
```math
A=24h+11,\qquad B=12h-22,\qquad A=2B+55.
```
Since 2 is a nonsquare modulo 11, when $11\nmid A$ exactly one of $-A,-B$ is a nonzero square modulo 11. If the remaining case also gives divisibility by 5, combining the directions modulo 5 and 11 leaves a single candidate axis. The program checks finitely many congruence states, real directions and cycles, so no upper bound on $h$ is needed.

## 1. Completing the square and selecting a row

Denote the three odd roots by $u_i$. Set $b_i=(3+|u_i|)/2$ and repeat the entries with multiplicities $t$. Let $r_i$ be the least nonnegative residues modulo 3 of the resulting numerators, and put $Q_t(u)=\sum_{i=1}^3 t_i u_i^2$. When the sum of the numerators has residue $j$ modulo 3, expanding the squares gives the equivalent condition
```math
Q_t(u)=24h+c,\qquad
c=9\sum t_i-4j(3-j)-8\sum_{i \lt l}(r_i r_l\bmod3).
```

The table covers $h\ge2$ only. Write $N=(24h+c)/a$ and $D=3^k$. In rows with $P=5$ or 11, $-N$ is a nonzero square modulo $P$. In the row with $P=55$ we have $55\mid N$. The last column counts the states at the final level before a forward direction is chosen.

| $j$ | $h\bmod5$ | Additional condition | $t$ | $c$ | $a$ | $P$ | $k$ | States |
|---|---|---|---|---:|---:|---:|---:|---:|
| 0 | 0, 2 | | 111 | 11 | 1 | 5 | 6 | 3 |
| 0 | 3, 4 | | 112 | $-44$ | 2 | 5 | 6 | 50 |
| 0 | 1 | $-A$ is a nonzero square modulo 11 | 111 | 11 | 1 | 11 | 6 | 14 |
| 0 | 1 | $-B$ is a nonzero square modulo 11 | 112 | $-44$ | 2 | 11 | 6 | 306 |
| 0 | 1 | $11\mid A$ | 111 | 11 | 1 | 55 | 3 | 1 |
| 1, 2 | 0, 1 | | 112 | 28 | 2 | 5 | 6 | 21 |
| 1, 2 | 2 | | 111 | 11 | 1 | 5 | 6 | 109 |
| 1, 2 | 3, 4 | | 112 | $-44$ | 2 | 5 | 8 | 671 |

In each row $N>0$ and $N\equiv2\pmod3$. Start with a primitive representation $x^2+y^2+z^2=N$.

- In the $111$ rows, $N\equiv3\pmod8$. All three roots are odd. Take $u=(x,y,z)$.
- In the $112$ rows, $N\equiv2\pmod4$. Arrange for $x$ to be even and $y,z$ odd. Take $u=(x+y,y-x,z)$, optionally interchanging $y,z$ first. The three outputs are odd and $Q_{112}(u)=2N$.

Use $\lambda=1$ for $j=0,1$ and $\lambda=-1$ for $j=2$. The program checks the residues of twice $\lambda |u_i|$ modulo 3. Their sum, counted with multiplicities, must have residue $J$, where $J=0$ for $j=0$ and $J=1$ for $j=1,2$. Since $2|u_i|\equiv b_i\pmod3$ and simultaneous negation preserves pairwise products, these residues give the required $c$. Thus residues 1 and 2 share a verification, although all eight octants must still be retained for the real directions.

**A primitive starting point.** Write $N=ns^2$ with $n$ squarefree and $s$ odd. By [Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html), $n$ has a representation by three squares, automatically primitive. Restore the square of one odd prime $\ell\mid s$ at a time. Write $\ell=a^2+w^{\mathsf T}w$ with $w\in\mathbb Z^3$ and $a\ne0$. If $\ell\not\equiv7\pmod8$, obtain a representation from the three-square theorem, choose any nonzero coordinate as $a$ and append a zero. If $\ell\equiv7\pmod8$, take $a=1$ and represent $\ell-1\equiv6\pmod8$ by three squares. Put $Sv=w\times v$ and $F=\ell I+2aS+2S^2$. Substituting $S^3=-(\ell-a^2)S$ gives
```math
F^{\mathsf T}F=\ell^2 I,\qquad \operatorname{tr}F=4a^2-\ell\not\equiv0\pmod\ell.
```
The signed permutations of a primitive vector span three-dimensional space modulo $\ell$. Indeed, changing the sign of a nonzero coordinate and taking the difference isolates that coordinate. Thus one can choose a signed permutation whose image under $F$ is nonzero modulo $\ell$. At all other primes $F$ is invertible. This gives a primitive representation of $N$, which we then order by parity.

## 2. Finitely many states for a counterexample

If a row fails, every primitive starting point of the same norm fails. Write $X=(x,y,z)^{\mathsf T}$ and record the triple
```math
r=\lambda X\bmod3,\qquad e=\lambda X\bmod D,\qquad v=X\bmod F.
```
Here $F$ starts at $P$ and is raised to 25 only for $P=5$. We may multiply $e$ by any unit modulo $D$ congruent to 1 modulo 3, so as to preserve $r$. Normalize the first coordinate that is a unit modulo 3 to whichever of $1$ and $-1$ has the same residue. We may multiply $v$ by any unit modulo $F$. For a prime power, normalize the first unit coordinate to 1. Modulo 55, try all units and take the lexicographically least vector. This works even when no individual coordinate is coprime to 55.

We may apply the same signed permutation to the three records and the real direction. In the $111$ rows we allow all signed permutations. In the $112$ rows we require the first coordinate to stay in place. Denote this group by $G$. Normalize the transformed records as above and take the lexicographically least triple as the state. At the initial level enumerate all $r$ satisfying $`\|r\|^2\equiv2\bmod3`$ and set $e=r$. For prime $P$, enumerate vectors for which $`-\|v\|^2`$ is a nonzero square modulo $P$. For $P=55$ enumerate vectors of norm zero modulo 55 that are nonzero both modulo 5 and modulo 11.

For denominators $p=3,5,11$ the program tabulates integer matrices $M$ satisfying $M^{\mathsf T}M=p^2 I$. Only when $MX\equiv0\bmod p$ do we use $MX/p$. These matrices preserve the required parities. If $p\nmid N$, the new vector remains primitive at $p$ and also at all other primes, where the transformation is invertible. For $P=5,11$ there are two admissible directions for each of $p=3,P$. The program enumerates the directions and checks their number.

**Special rule modulo 55.** Use only denominator 3 for successive steps. At each point visited, also try one step with every available transformation of denominator 5 or 11, checking only for an immediate solution. This step may produce an imprimitive vector, since we never continue from it. Thus $25\mid N$ or $121\mid N$ causes no difficulty.

Suppose the record for denominator $p$ is the residue modulo $p^b$ represented by $u$. The possible updates lie in the set
```math
Mu/p+i p^{b-1}w\bmod p^b,\qquad 0\le i \lt p ,
```
where $w$ is a nonzero column of $M$ modulo $p$. Indeed, the column space of $M$ modulo $p$ is a nonzero totally isotropic subspace, necessarily one-dimensional in a nondegenerate space of dimension three. Substituting any lift of $u$ gives the formula. At the other moduli apply $M/p$ directly. For $e$, dividing by 5 or 11 amounts to an additional factor of $-1$. To increase the precision, add one digit to each of the two free coordinates. An allowed unit multiple fixes the unit coordinate. Discard a lift if any required neighbor reduces to a state already excluded at the preceding level.

## 3. Clipping the regions of directions and interchanging steps

At each level start with the eight octants. For finite paths determined by the available congruence precision, first take steps of denominator 3, then steps of denominator $P$. Use the special rule of the preceding section for the row modulo 55. The first segment has at most $k-1$ steps. Continue the second only as long as divisibility can be determined. Some paths may be skipped, since any successful path suffices to exclude the direction.

Along a path, express the odd roots in the table as a matrix applied to $X$ divided by a positive denominator. Compute their residues modulo 3 from the records and enumerate the possible signs of the roots. If the corresponding absolute values give the required $J,c$, remove the open cone defined by these sign conditions from the candidate region. The sign of a root divisible by 3 can be ignored. Decompose the remaining region into convex polygons bounded by integer rays. When clipping, suppose two rays $a,b$ lie on opposite sides of a plane and the linear form takes values $u,v$ there. For the new intersection ray use $|v|a+|u|b$ and divide out the common factor.

It suffices to retain polygons with nonempty interior. In any finite sequence of deletions, all outputs whose signs are tested are odd, so the signs at the original integer solution are stable in a small neighborhood. Perturb the initial real direction to avoid all clipping planes and their inverse images, propagating the perturbation along each path. The congruence records always come from the original integer vector. Thus even when an even coordinate of the starting point vanishes, no counterexample is lost on a boundary.

Each state must have at least one surviving successor in each direction allowed for repeated steps. For $P=5,11$ also check the blocks of real directions. The image of the starting block under the one-step matrix must be able to meet the target block. The program uses a necessary condition. Every inward normal of either block must have positive scalar product with some vertex of the other. When several signed permutations give the same minimal state, include all the transitions they induce.

For distinct denominators $`p,q\in\{3,P\}`$ the program directly verifies the matrix identity
```math
M_q H M_p=H' M'_p M'_q,\qquad H,H'\in G.
```
For each choice on the left, search the same matrix table for the right-hand side. If the left side gives an actual two-step path, the first step on the right also satisfies divisibility since $M'_p$ is invertible modulo $q$. The identity ensures divisibility at the second step. The intermediate normalizing signed permutation can be absorbed into the next matrix and the final permutation. Right multiplication by $G$ leaves the matrix table unchanged up to left multiplication by $G$.

Suppose a $p$-edge leads from block $X_0$ to $X_1$. For every $q$-direction at $X_1$, at least one surviving successor must also be reachable from $X_0$ by taking a $q$-step followed by a $p$-step. Indeed, the two actual paths can use the same normalization at their common endpoint. Delete the corresponding $p$-edge if no such successor exists. Delete a block if some required direction has no surviving edge. Repeat both operations until stable and remove states with no surviving block.

## 4. Cycles and direct substitution

Start each row at $(D,F)=(3,P)$. First raise $D$ to 9. If $P=5$, now raise $F$ to 25. Then multiply $D$ by 3 at each stage until reaching the precision in the table. Apply congruence pruning and directional clipping at every level. For the rows with $P=5,11$ also check the interchange of steps after the initial level.

Finally advance with denominator 3, taking
```math
M=3I-2aa^{\mathsf T},\quad a=(1,\pm1,\pm1)^{\mathsf T},\quad a\cdot e\equiv0\pmod3 .
```
There are exactly two such $a$. Choose one as the forward direction, apply $M/3$ and normalize the state. For the next step choose the direction other than the reverse direction. Obtain the latter by applying the same signed permutation to $a$, negating the whole vector if needed to make its first entry 1. Ties in normalization can be resolved by any fixed choice, since a genuine counterexample must survive every normalization. The program checks that each directed state has exactly one successor still in the table.

If a directed state enters a cycle of length $s$, write the cycle matrix as $T/3^s$. The program verifies $3\nmid\operatorname{tr}T$. This orthogonal matrix cannot have finite order, since its trace would then be a rational algebraic integer and hence an integer. Thus the plane perpendicular to its real eigenaxis contains no nonzero periodic vector. There are only finitely many integer vectors of a given norm, so an actual representation must lie on the real eigenaxis. The program finds a primitive integer vector on the axis, traces it back along predecessors and verifies every edge by substitution. Each axis contributes at most one primitive norm.

Recover the deficits from these norms using $24h=aN-c$, retaining nonnegative integers that meet the corresponding condition modulo 5, and add $h=0,1$. For residue 0 we need to check $0,1,2,3,9,24,51,326$. Each of the other two columns requires 25 checks, the largest at 36599. For every deficit the program finds three positive numerators and substitutes them into the floor formula in the theorem. At the largest deficit the two solutions are $(9,63,466)$ and $(4,11,470)$. This proves the theorem.

## Reproducing the computation

The four source files are in `lab/native/joint` in the repository.

[Shared clipping routines](../../../lab/native/joint/cones.hpp) · [Direction tests](../../../lab/native/joint/direction.hpp) · [Congruence pruning and directional clipping](../../../lab/native/joint/d34.cpp) · [Cycles and verification of the floor formula](../../../lab/native/joint/d34verify.py)

Run the following command in that directory. Use Python 3.9 or later and a version of g++ supporting signed 128-bit integers. Keep all assertions enabled.

~~~powershell
python -B -X utf8 .\d34verify.py
~~~

The program compiles the C++17 sources in a temporary directory. Directional clipping uses integer arithmetic with range-checked 128-bit intermediate values. Cycles and the final substitutions use Python's arbitrary-precision integers. Each of the eight rows should display `fails 0` once. The final line should be `2 36599 (4, 11, 470)`.

## Corollary. Sufficient conditions for three terms

Write $A=24h+11$. Each row of the next table gives an independent sufficient condition for three terms. It suffices that for some listed prime $p$, $-A$ be a nonzero square modulo $p$.

| Applicable $j$ | Available primes $p$ | Final state counts in the order of the primes |
|---|---|---|
| 0 | $5,7,11,13,17,19,23,29,31$ | $3,33,14,17,42,87,50,143,47$ |
| 1, 2 | $5,7,11,13$ | $109,383,305,497$ |

Follow the $111$ rows of the proof with $c=11$ and $P=p$. For $p=5$ still lift to $F=25$. For the other primes keep $F=p$. Use $D=3^6$ throughout the first row. In the second row use $D=3^6$ for $p=5$ and $D=3^8$ otherwise. If $p\equiv1\pmod3$, division by $p$ on $e$ is equivalent to multiplication by 1. For the remaining primes it is equivalent to multiplication by $-1$. Generate the additional denominator matrices by the quaternion formula in the primitive starting point argument. Enumerate quaternions of norm $p$, then permute and change the signs of the matrix rows to remove duplicates. The program verifies that there are $p+1$ representatives and checks orthogonality, admissible directions, interchange of steps and cycles as in the main proof.

For residue 0 another 19 deficits require checking, and for the other two columns 45 each. At the largest deficit $h=338491$ take, for $j=1,2$ respectively, $(12,42,1426)$ and $(8,69,1425)$. The following additional command should report `fails 0` a total of 13 times.

~~~powershell
python -B -X utf8 .\d34verify.py --three
~~~

By the Chinese remainder theorem, the conditions from the first four primes already cover $4501$ residue classes of the deficit modulo $5005$. For residue 0 the nine primes cover a proportion
```math
1-\prod_{p=5,7,11,13,17,19,23,29,31}\frac{p+1}{2p}>99.6\%.
```
If $3\mid h$, one can also multiply each root in a three-square representation of $8(h/3)+3$ by 3 and use the positive roots to form the numerators. The sum of squares is then $24h+27$ and all three numerators are multiples of 3. Including this independent condition raises the coverage for residue 0 above $`99.73\%`$. The [common congruence criterion for denominators 3 and 6](root-6-three-term-congruences.md) raises the lower bound for the denominator-3 column with residue 0 to $`99.98218\%`$. These proportions count only the listed sufficient conditions. It remains to prove that three terms suffice for every deficit.
