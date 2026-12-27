# Four terms for residue 0 on the square-root-of-5 lattice

**Theorem.** For every integer $h\ge0$ there is a list of at most four positive integer numerators $b_i$ taking at most three distinct values and satisfying
```math
W=\sum b_i=5n,\qquad
5\binom n2-\sum_{i \lt l}\left\lfloor b_i b_l/5\right\rfloor=h.
```
The construction uses only multiplicity patterns $111$ and $112$. The former uses each of the three positions once, the latter uses the third twice. This proves a four-term bound for every nonnegative deficit in residue class 0. For three terms it remains to study the part of $h\equiv2\bmod3$ not covered by the [explicit criteria](root-5-residue-0-three-term-test.md).

## 1. Three norms cover the last class

For $h\equiv0,1\bmod3$ the first two rows of Section 1 of the [original proof for the entire column](../08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md) already give a construction with multiplicities $111$. Henceforth suppose $h\equiv2\bmod3$. Choose $N$ from any applicable row of the table. Let $A,B,C$ be a permutation of the absolute values of the coordinates of a primitive three-square representation. Require $C$ to be odd, $A>B$ and the listed residue conditions to hold.

| Index $k$ | $N$ | $h\bmod7$ | $(A,B,C)\bmod5$ | $(t_1,t_2,t_3)\bmod5$ |
|---|---|---|---|---|
| 68 | $20h+34$ | 0, 1, 3, 6 | $(0,\pm2,0)$ | 230 |
| 92 | $20h+46$ | 1, 4, 5, 6 | $(0,\pm1,0)$ | 140 |
| 44 | $20h+22$ | 2, 3, 5 | $(3,\pm2,2)$ or $(2,\pm2,3)$ | 012 or 043 |

In all three rows $N\equiv2\bmod4$ and $N\equiv2\bmod3$. By [Gauss's primitive three-square theorem](https://www.ias.edu/sites/default/files/video/jean.pdf#page=2), a primitive representation exists, with exactly one even coordinate. Given a representation as in the table, put
```math
(t_1,t_2,t_3)=(A+B,A-B,C),\qquad b_i=(5+t_i)/2.
```
The first two positions may be interchanged. Since $A,B$ have opposite parity, all three $t_i$ are positive odd integers. Counting with multiplicities $1,1,2$ gives $\sum t_i^2=2N=40h+k$. Let $r_i\equiv3t_i\bmod5$ be the least nonnegative residues. With multiplicities included, direct verification gives
```math
\sum r_i\equiv0\bmod5,\qquad
100-8\sum_{i \lt l}(r_i r_l\bmod5)=k .
```
Expanding the original formula now gives the required deficit.

## 2. A common finite graph for constants 68 and 92

In both rows $-N$ is a nonzero square modulo both 3 and 5. Put $m=3^\alpha,n=5^\beta$. As in the [original proof for the entire column](../08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md), take $u=\lambda x\bmod m,\ v=\mu x\bmod n$ of squared norms 2 and 1 respectively. In the first two rows $\mu$ is respectively $\pm2$ and $\pm1$ modulo 5, so the common target is $(\mu A,\mu B,\mu C)\equiv(0,\pm1,0)\bmod5$. Also record the position of the unique even coordinate.

The listed residues modulo 7 are precisely those for which $-N$ is a square modulo 7, possibly zero. We may therefore choose an isotropic line $w$ modulo 7 perpendicular to $x$. If $7\mid N$ take the line spanned by $x$. Otherwise $x^\perp$ has two isotropic lines, either of which will do. Representatives of the form $(1,\pm2,\pm3)$ or $(1,\pm3,\pm2)$ suffice. All eight vectors have squared norm 14. For a representative $a$ form
```math
H=7I-aa^{\mathsf T}.
```
Since $7\mid a^{\mathsf T}x$, the vector $Hx/7$ is an integer representation of the same norm. Modulo 2, $H$ swaps the positions of the two odd components of $a$, so update the even-coordinate label accordingly. Even if the extra representation loses primitivity, it is still available for finding numerators.

Starting separately from $x$ and $Hx/7$, check paths with at most $\alpha$ steps of denominator 3 followed by at most $\beta-1$ steps of denominator 5. Either direction may be taken first, with no immediate backtracking thereafter. If a coordinate vanishes modulo 5, exactly one more does, and the remaining position must be $B$. Try assigning the other two positions to $A,C$, skipping choices with even $C$. We must exclude directions with $|A|>|B|$. In terms of the two rows $R_A,R_B$ used for the sign test, this means that $R_A+R_B$ and $R_A-R_B$ have dot products with the direction that are both positive or both negative.

The final graph retains only the four compulsory moves of denominators 3 and 5. For a move $D/p$, replace $w$ by the line spanned by $Dw\bmod7$, still perpendicular to the new vector. All nonzero multiples represent the same line. Since the residue classes in Section 1 allow simultaneous negation, the program keeps four representative octants modulo antipodes and allows negation of the entire target direction in compatibility tests.

## 3. Transformations of denominators 3 and 7 for constant 44

In this row $N\equiv2\bmod5$, while $-N$ is a nonzero square modulo both 3 and 7. Use labels $u,w$ obtained by multiplying the actual vector modulo $3^\alpha,7^\beta$ respectively by units, normalizing the norms to 2 and 6 respectively. Also record $v=x\bmod5$ and the position of the unique even coordinate. Use the same formula for moves of denominator 7, updating the even position each time.

Test directions by first taking at most $\beta$ reflections of denominator 7 and then at most $\alpha$ of denominator 3. After each $D/p$ move, $v$ becomes $p^{-1}Dv\bmod5$, retaining a full digit throughout. If all three coordinates are nonzero modulo 5, their absolute residues must be $2,2,2$. Orient each of the three sign forms so that a positive sign corresponds to residue 2 after taking the absolute value. Enumerate permutations with odd $C$ and remove directions satisfying $A>B$ for which the signs of $A,C$ are opposite. These are precisely the directions in row 44.

Both programs use integer clipping and iterate compatibility for the four moves as in the [original proof for the entire column](../08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md). For strict sign tests, $A,B$ have opposite parity, so they cannot be equal. Rows 68 and 92 only compare their magnitudes. In row 44 all three coordinates are nonzero modulo 5 when the sign test starts. Thus for any finite number of filtering steps we can handle clipping boundaries by perturbation in an open neighborhood as in the original proof.

## 4. Finite checks and reproduction

| Moduli for 68 and 92 | Initial | Final | Moduli for 44 | Initial | Final |
|---|---:|---:|---|---:|---:|
| 3, 5 | 90 | 90 | 3, 7 | 224 | 155 |
| 9, 5 | 810 | 803 | 9, 7 | 836 | 31 |
| 9, 25 | 19748 | 7541 | 9, 49 | 33 | 31 |
| 27, 25 | 29880 | 526 | 27, 49 | 31 | 31 |
| 27, 125 | 530 | 502 | 81, 49 | 31 | 31 |
| 81, 125 | 502 | 502 | | | |

In the final graphs each state has a unique candidate for each of its four moves. Follow paths of denominator 3 without immediate backtracking and check cycle traces and axis norms using the [primitive rotation-axis argument](../08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md). The final graph shared by 68 and 92 gives 23 candidate norms, the largest $7721$. For 44 there are only 4, the largest $482$. Substitute back using $N$ from the first table and $h\equiv2\bmod3$.

- Row 68 requires only $8,29,56,62$.
- Row 92 requires only $5,26,167$.
- Row 44 requires only $23$.

For all eight deficits direct use of the original formula gives constructions with at most three numerators.

Use [d50four.py](../../../lab/native/joint/d50four.py), [d50line.cpp](../../../lab/native/joint/d50line.cpp), [d50d44.cpp](../../../lab/native/joint/d50d44.cpp) and [d5verify.py](../../../lab/native/joint/d5verify.py) in the project's `lab/native/joint` directory. Use g++ with signed 128-bit integer support and the Python 3.9 or later standard library. Paste the command below with assertions enabled.

The shared file [cones.hpp](../../../lab/native/joint/cones.hpp) is in the same directory. Run the following command there.

~~~powershell
python -B -X utf8 d50four.py
~~~

The program rebuilds both final graphs from the initial level in a single thread, without reading any existing graph. The summary lines should be as follows.

~~~text
68 502 23 7721 [8, 29, 56, 62]
92 502 23 7721 [5, 26, 167]
44 31 4 482 [23]
~~~

The rows of the direction-test matrices have length at most $\max(7\cdot81\cdot25,81\cdot49)=14175$. Boundary normals introduce at most another factor of $\sqrt2$. Primitive vertex rays have length at most $2\cdot14175^2<2^{30}$. Graph dot products, intermediate clipping values and cycle products use 64-bit, 128-bit and arbitrary-precision integers respectively.
