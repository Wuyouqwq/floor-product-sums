# Four terms for residues 1 and 5 on the square-root-of-6 lattice

**Theorem.** For $j=1,5$ and any integer $h\ge0$ there are at most four positive integer numerators taking at most three distinct values and satisfying
```math
W=\sum_i b_i=6n+j,\qquad
6\binom n2+nj-\sum_{i \lt l}\lfloor b_i b_l/6\rfloor=h.
```
We use primitive three-square representations and the directional sieve from the [four-numerator proof for residues 2 and 4](root-6-residues-2-and-4.md). The key in these columns is to assign the half-sum and half-difference of two odd roots to the two terms of multiplicity one, retaining their relative signs modulo 4 when necessary.

## 1. Construction table

For $j=1$ set $R=1$ and for $j=5$ set $R=-1$. The last column gives the target residues modulo 6 of three nonnegative offsets $t$ for $R=1$. Negate them all for $R=-1$. Positions of equal multiplicity may be exchanged.

| Group | Condition | Test | Sieve primes | Three-square norm $N$ | Multiplicities | $t\bmod6$ |
|---|---|---:|:---:|---:|:---:|:---|
| I | $h\bmod5=0,1$ | 14 | 3, 5 | $12h+14$ | 111 | 055, 235 |
| I | $h\bmod5=2$ | 31 | 3, 5 | $24h+26$ | 211 | 001, 034 |
| I | $h\bmod5=3$ | 31 | 3, 5 | $24h+62$ | 211 | 301, 334 |
| II | $h\bmod7=1,2,4$ | 14 | 3, 7 | $12h+14$ | 111 | 055, 235 |
| II | $h\bmod7=0,5$ | 13 | 3, 7 | $24h+26$ | 211 | 001, 034, 212 |
| II | $h\bmod7=3$ | 105 | 3, 7, 5 | $24h-10$ | 211 | 512, 545 |
| III | $h\bmod19=2$ | 231 | 3, 7, 19 | $24h+62$ | 211 | 301, 334 |
| III | $h\bmod19=1,4,5,10,12,14,15,16,17$ | 205 | 3, 5, 19 | $24h-10$ | 211 | 512, 545 |
| III | $h\bmod19=0,3,6,7,8,9,11,13,18$ | 14 | 3, 19 | $12h+14$ | 111 | 055, 235 |

Group I first tests modulo 5. For residue 4 proceed to Group II. Only if the residue modulo 7 is also 6, that is, $h\equiv-1\bmod35$, do we reach Group III. We choose 19 because the allowed residues at this prime for the three norms together cover all 19 classes. In each row $N$ is positive, $N\equiv2\bmod3$ and $`N\bmod8\in\{2,6\}`$. One checks directly that $-N$ is a nonzero square at every prime listed in the row.

**Which deficits already admit three terms?** The three rows of test 14 use multiplicities $111$. Following the selection order above, Group I covers $2\cdot7\cdot19=266$ classes modulo $665=5\cdot7\cdot19$, Group II adds $3\cdot19=57$ classes, and Group III adds 9. This gives 332 classes for both residues. The additional finite check in Section 3 also uses only three numerators. Pattern $211$ in the other rows gives a four-term upper bound without establishing that four terms are necessary.

By Legendre's three-square theorem and the [primitivity lemma](../08-earlier-constructions-and-lemmas/root-6-residues-2-and-4-eight-terms.md) take a primitive three-square representation of $N$. The absolute values of its roots consist of one even root $A$ and two odd roots $B\ge D$.

- For multiplicities 111 take $t=(A,B,D)$.
- For multiplicities 211 take $t=(A/2,(B+D)/2,(B-D)/2)$. Here $N\equiv2\bmod8$ corresponds to $4\mid A$, and $N\equiv6\bmod8$ corresponds to $A\equiv2\bmod4$.

Use $3+t_i$ as numerators with the indicated multiplicities. The weighted sums of squares are $N,N/2$ respectively. If there are $s$ numerators, write $r_i=b_i\bmod6$ for each. Substitution from the last column verifies
```math
\sum r_i\equiv j\bmod6,\qquad
\sum m_i t_i^2=12h+9s-5-2\sum_{i \lt l}(r_ir_l\bmod6).
```

### Test 14

The absolute values of both units modulo 3 are congruent to $-R$. If the multiple of 3 is even, the pattern is 055 times $R$. If odd, it is 235 times $R$.

### Tests 31 and 231

Require $3\mid A$ and $B\equiv R\bmod3$. Since $B,D$ are both units, one of their half-sum and half-difference is divisible by 3 and the other is congruent to $B$. Their parities are opposite. The first entry $A/2$ has residue 0 or 3 modulo 6 depending on the norm, giving the patterns in the table.

### Tests 105 and 205

Require $A\equiv R\bmod3$ and $3\mid B$. Now $B>D$, and the half-sum and half-difference have opposite residues modulo 3 and opposite parity. The entry $A/2$ is odd with residue $-R$ modulo 3. This gives 512 or 545 times $R$.

### Test 13

First allow the case of test 31. We may also take $A\equiv R\bmod3,\ 3\mid B$, subject to the additional condition
```math
B+Y\equiv0\bmod4,\qquad
Y=\begin{cases}
D,& D\equiv R\bmod3,\\[0pt]
-D,& D\equiv-R\bmod3.
\end{cases}
```
Then $A/2$ and $(B+Y)/2$ are even and both congruent to $-R\bmod3$. The entry $(B-Y)/2$ is odd and congruent to $R\bmod3$. This gives 212 times $R$. Without the condition modulo 4 we could also obtain 245 times $R$, changing the constant required in the sum of squares.

## 2. The directional sieve

Follow the [sieve for residues 2 and 4](root-6-residues-2-and-4.md) with the same primitivity argument, direction polygons and necessary intersection tests. We specify the labels and clipping conditions here.

Write the primes in each row as $(3,q)$ or $(3,q,r)$. For a signed primitive representation $\xi$ multiply by a unit at each of the moduli $3^\alpha,q^\beta$ and optionally $r$ to normalize the squared norms to $2,q-1,r-1$ respectively. This is possible because $-N$ is a nonzero square at each prime and unit square roots lift digit by digit. Fix the multiplier modulo 3 at $\eta$, taking $-R$ for test 14 and $R$ otherwise. The overall signs at the other two primes may be chosen independently. Apply each signed permutation simultaneously to the labels and the real vector. Test 14 needs no parity mark. All other rows record the position of the unique even root.

For each graph prime $l$ enumerate vectors $e$ with coordinates in $[-6,6]$. Retain those with $e\cdot e=l$ or $2l$ and deduplicate by isotropic line modulo $l$. The program verifies that there are $l+1$ lines. Use the matrix
```math
D=lI-\frac{2l}{e\cdot e}ee^{\mathsf T}.
```
Each representation admits two directions with $l\mid e\cdot\xi$, making $D\xi/l$ a primitive integer representation of the same norm. Each step loses one digit at its own prime. To return to the same level we must supply that digit along the one-dimensional column space of $D\bmod l$, giving at most $l$ candidates. At other primes update by modular inversion. Transport the even-root mark by the permutation induced by $D\bmod2$.

**The label modulo 4 in test 13.** The even root here is a multiple of 4 and the two odd roots have residues $\pm1$ modulo 4. We need only record whether they agree or are opposite, equivalently $\xi\bmod4$ up to overall negation. Apply the reflection matrix directly to this label. Inverting the odd denominator affects only the overall sign. If all odd-prime labels of an odd root vanish, its sign may still be changed. The program uses this freedom to make the two odd roots agree modulo 4.

### Directions to exclude

Multiply each unit by its corresponding label $\pm1$ modulo 3, calling the resulting roots $X,Y$. Then $X>0$ is equivalent to its absolute value being congruent to $\eta$ modulo 3. If the marked root is a unit, place it at $X$. Write $Z$ for the remaining root divisible by 3.

- Test 14 excludes $X,Y>0$.
- Tests 31 and 231 exclude $X+Y>0$ when $Z$ is even. Equal absolute values have the same oriented sign, so this means precisely that the larger unit satisfies the requirement.
- Tests 105 and 205 exclude $X>0,\ |Z|>|Y|$ when $X$ is even.
- Test 13 first applies the same exclusion as 31. When $X$ is even, also choose the sign of $Z$ so that $Z\equiv-Y\bmod4$ and exclude $X>0,\ Z>|Y|$. Only this sign meets the extra condition of Section 1.

At each state, if there is a third prime $r$, first try zero or one reflection of denominator $r$. Then take at most $\alpha-1$ steps in each direction with denominator 3, and from every position visited take at most $\beta$ steps in each direction with denominator $q$. Avoid immediate backtracking within each segment and test the open regions above at all intermediate points. In the compatibility sieve on the remaining polygons, require each compulsory move to reach at least one surviving target polygon with matching orientation. Repeat deletions until stable. The sign tests are strict since a unit is nonzero, cannot have the same absolute value as a multiple of 3, and the two oriented units have nonzero sum. Thus for any finite number of sieve rounds, once all labels are fixed, we may perturb the direction to avoid clipping boundaries without losing a genuine counterexample.

## 3. Forced cycles of denominator 3 and the remaining states

Finally relax all direction restrictions and connect states using only their modular labels. When a move has a unique destination and transition matrix, an actual representation can always follow that edge. Fix a denominator $l$ and seek closed paths consisting entirely of unique edges. Starting at each such edge, if the preceding integer matrix was $A$, the program next takes the unique edge with integer matrix $B$ satisfying $BA\not\equiv0\bmod l$, stopping if none exists. The matrices include the signed permutations restoring canonical form. Record only states that actually lie on a cycle.

Multiply around a cycle of length $d$ to get $F$ and verify $\operatorname{tr}F\not\equiv0\bmod l$. Then $F/l^d$ is orthogonal with rational nonintegral trace and hence has infinite order. The sphere of integer representations is finite, so an actual representation must lie on the real eigenaxis. Take
```math
(F_{32}-F_{23},F_{13}-F_{31},F_{21}-F_{12})
```
and divide by the greatest common divisor of its coordinates. The resulting squared norm is $N$, as in the [cycle argument for denominator 5](../08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md).

The lifting order in the table begins with 1, indicating the first power of each prime. Each remaining character multiplies the corresponding modulus by that prime once more, with $x$ standing for 19. The third prime stays at the first power.

| Test | Graph primes | Lifting order | Final states | Axis norms | Largest axis norm | Deficits to check |
|---:|:---:|:---:|---:|---:|---:|---:|
| 14 | 3, 5 | 135335 | 109 | 18 | 570251 | 5 |
| 31 | 3, 5 | 1353355 | 862 | 60 | 1077029 | 17 |
| 14 | 3, 7 | 137337 | 394 | 40 | 39692726 | 8 |
| 13 | 3, 7 | 133737 | 992 | 58 | 2996747 | 3 |
| 105 | 3, 7, 5 | 13373 | 513 | 32 | 49241 | 1 |
| 231 | 3, 7, 19 | 13373 | 275 | 26 | 159197 | 0 |
| 205 | 3, 5, 19 | 13353 | 1078 | 55 | 193214 | 2 |
| 14 | 3, 19 | 13x333 | 1222 | 109 | 171684338 | 3 |

Every state in the first seven rows lies on a forced cycle of denominator 3. Of the 1222 states in the last row, 1189 already lie on such cycles, giving 107 axis norms. If the actual norm is outside these 107, no actual representation can enter any of those 1189 states. Removing them leaves 33 states, each with two moves of denominator 19 and a unique candidate for each move. Cycles in this direction cover all remaining states and give two further axis norms $179,171684338$.

Finally substitute back using $N$ and the congruence conditions in Section 1. For each candidate deficit and each choice of $j$, find three positive numerators. Write $b_i=r_i+6a_i$, enumerate the three residues and use $\sum_i(r_ia_i+6\binom{a_i}{2})$ to supply the required increase over the deficit of the residue triple. Then check the original formula. All 39 distinct deficits pass, the largest being 22772. This proves the theorem.

## 4. Reproducing the computation

In `lab/native/joint` in the repository use the [sieve source](../../../lab/native/joint/d615four.cpp), [verification script](../../../lab/native/joint/d615four.py) and [shared graph-reading and formula-checking routines](../../../lab/native/joint/d624four.py). Use the Python 3.9 or later standard library and g++ with signed 128-bit integer support. Keep assertions enabled.

The shared [cones.hpp](../../../lab/native/joint/cones.hpp) is in the same directory. Run the following command there.

~~~powershell
python -B -X utf8 d615four.py
~~~

The single-threaded program builds the graphs from the first powers of the primes. Besides the constants and congruences of each row in Section 1, it independently enumerates representatives modulo 12 to verify the parity and sign conditions for the half-sum and half-difference. The last column of each graph summary lists the deficits requiring additional checks. The final output is `OK 39 22772`.

Rows of the sign-test matrices have length at most $D=\max(81\cdot361,27\cdot49\cdot19,27\cdot625)=29241$, normals at most $\sqrt2D$ and primitive vertex rays at most $2D^2<2^{31}$. When storing vertices the program also verifies that every coordinate has absolute value less than $2^{30}$. Compatibility dot products fit in signed 64-bit integers. Edge clipping combinations and intermediate cross products use signed 128-bit integers. Cycle products use Python's arbitrary-precision integers.
