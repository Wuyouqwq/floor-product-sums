# Four terms for residues 2 and 4 on the square-root-of-6 lattice

**Theorem.** For $`j\in\{2,4\}`$ and any integer $h\ge0$ there are at most four positive integer numerators taking at most three distinct values and satisfying
```math
\sum_i b_i=6n+j,\qquad
6\binom n2+nj-\sum_{i \lt l}\lfloor b_i b_l/6\rfloor=h.
```
A numerator 6 corresponds to the main term $\sqrt6$ and can be deleted. After padding with main terms there are at most three distinct exceptional values and at most four distinct positive values including the main term.

## 1. Constructing at most three distinct numerators from three squares

The table lists all branches. Start with a primitive three-square representation of $N$. Use $R=1$ for $j=2$ and $R=-1$ for $j=4$. The final column gives the target residues modulo 6 for $R=1$ of the three nonnegative offsets $t$. For $R=-1$ negate every entry in the same row. Positions with equal multiplicity may be interchanged.

| $h$ | Additional condition | Test ID | Primes | $N$ | Multiplicities | $t\bmod6$ |
|:---|:---|---:|:---:|---:|:---:|:---|
| Even | $h\bmod5=0,2$ | 28 | 3, 5 | $6h+14$ | 211 | 335 |
| Even | $h\bmod5=1,3$ | 14 | 3, 5 | $6h-7$ | 211 | 124, 255, 522 |
| Even | $h\bmod5=4$ | 11 | 3, 5 | $12h+11$ | 111 | 113 |
| Odd | $h\bmod7=1,5,6$ | 22 | 3, 7 | $6h+11$ | 211 | 035, 302 |
| Odd | $h\bmod7=0,4$ | 8 | 3, 7 | $6h-4$ | 211 | 002, 115, 424 |
| Odd | $h\bmod7=3$ | 2 | 3, 7 | $6h-1$ | 211 | 415 |
| Odd | $h\bmod7=2,\ h\bmod5=0,3$ | 22 | 3, 5 | $6h+11$ | 211 | 035, 302 |
| Odd | $h\bmod7=2,\ h\bmod5=1,2$ | 17 | 3, 7, 5 | $12h+17$ | 111 | 344 |
| Odd | $h\bmod7=2,\ h\bmod5=4$ | 114 | 5, 7 | $6h+7$ | 211 | 011, 100 |

These conditions cover all deficits. Every row satisfies $N>0$, $`N\bmod8\in\{1,2,3,5,6\}`$ and $3\nmid N$, and $-N$ is a nonzero square at all listed primes. Check each condition by $h\bmod140$. Legendre's three-square theorem and the [primitivity lemma](../08-earlier-constructions-and-lemmas/root-6-residues-2-and-4-eight-terms.md) guarantee a primitive integer representation to start from.

**Using just three terms.** Test 11 applies to even $h$ with $h\equiv4\bmod5$, covering 7 classes modulo 70. Test 17 applies to odd $h$ with $h\equiv2\bmod7$ and $`h\bmod5\in\{1,2\}`$, adding 2 classes. All 9 use multiplicity pattern $111$, and the additional finite check at the end of Section 2 also uses just three terms. The other rows use at most four.

Write $a,b,d$ for a permutation of the absolute values of the three roots. For multiplicities 111 set $t=(a,b,d)$. For multiplicities 211 set
```math
t=(a,b+d,|b-d|).
```
Use the numerators $3+t_i$ with the indicated multiplicities. The weighted sums of squares are $N,2N$ respectively. Writing $r_i$ for the individual numerator residues modulo 6 and $s$ for their number, the original formula is equivalent to
```math
\sum r_i\equiv j\bmod6,\qquad
\sum m_i t_i^2=12h+9s-8-2\sum_{i \lt l}(r_i r_l\bmod6).
```
Substitute the last column to verify this. The congruences below concern the **nonnegative roots** modulo 3.

Except in test 114, denote the two units by $x,y$ and the unique multiple of 3 by $z$. Put $L=\max(x,y)$. If the roots are not all odd, mark the unique root whose parity differs from the others. Of $x+y,|x-y|$, one is divisible by 3 and the other is congruent to $-L$. If $y>z$, then $y+z,|y-z|$ are both congruent to $y$. If $y<z$, their residues modulo 3 are opposite.

- **11 and 17** both require $x\equiv y\equiv R$. In 11 all three roots are odd. Test 17 additionally requires the marked odd root to be $z$. Taking the three roots directly gives 113 and 344 times $R$ respectively.
- **28 and 22** both require $L\equiv R$. Set $a=z$. Test 28 also requires $z$ to be odd, meaning that the marked even root is a unit. This gives 335 times $R$. In 22 only one root is odd. According as $z$ is even or odd, we get 035 or 302 times $R$.
- **14** If $x\equiv y\equiv-R$ and $L>z$, set $(b,d)=(L,z)$. According as the remaining $a$ is even or odd, we get 255 or 522 times $R$. Alternatively, let the marked odd root be $x$, require $x\equiv R$ and $z>y$, and take $(a,b,d)=(x,y,z)$ to get 124 times $R$.
- **8** If the marked even root is $z$ and $L\equiv R$, take $a=z$ to get 002 times $R$. Alternatively choose any unit $x$ satisfying $x\equiv R,\ z>y$ and take $(a,b,d)=(x,y,z)$. According as $x$ is odd or even, we get 115 or 424 times $R$.
- **2** Require an even unit $x\equiv R$ and $z>y$. Take $(a,b,d)=(x,y,z)$ to get 415 times $R$.
- **114** Here $N\equiv1\bmod3$, so there is only one unit $x$. Require $x\equiv R$. If $x$ is odd, take $a=x$. The other two roots are even, giving 100 times $R$. If $x$ is even, also require it to exceed the unique odd root $d$. Take $b=x$ and use the remaining even root for $a$ to obtain 011 times $R$.

## 2. Restricting possible counterexample norms to a finite set

Follow the [two-prime sieve and cycle argument for denominator 5](../08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md). We list all parameters and criteria here. The sieve source, shared header and verification script are linked at the end.

### Residues and reflections

Denote the first two primes in the table by $p,q$. For a signed primitive representation $\xi$ record
```math
u=\lambda\xi\bmod p^\alpha,\qquad v=\mu\xi\bmod q^\beta,
```
with squared norms normalized respectively to $p-1,q-1$. Since $-N$ is a nonzero square at both primes, the unit multipliers exist and lift digit by digit. Test 17 also records $w=\nu\xi\bmod5$ of squared norm 1. Test 114 instead records $w=R\xi\bmod3$. Except in 114 we have $p=3$ and fix $\lambda\equiv\eta\bmod3$, with $\eta=-R$ in 14 and $\eta=R$ in the other tests. Each label away from 3 may be negated independently as a whole. Apply each signed permutation simultaneously to all labels and the actual vector. Tests 11 and 22 require no mark. All other rows record the marked position.

For each prime $l$ used choose integral representatives $e$ of the isotropic lines. For denominator 3 take $(1,\pm1,\pm1)$, for denominator 5 the cyclic permutations of $(0,1,\pm2)$ and for denominator 7 take $(1,\pm2,\pm3),(1,\pm3,\pm2)$. There are $l+1$ lines. Put
```math
D=lI-\frac{2l}{e\cdot e}ee^{\mathsf T}.
```
When $l\mid e\cdot\xi$, the vector $D\xi/l$ is still a primitive representation of the same norm. There are exactly two admissible directions, since modulo $l$ the nondegenerate binary form on $\xi^\perp$ splits. Transport the mark by the permutation induced by $D\bmod2$. Denominator 7 swaps the positions of the two odd entries of $e$. At its own prime, dividing the label by $l$ loses one digit. Update other labels by modular inversion. To maintain the same precision, the missing digit can only be restored along the one-dimensional column space of $D\bmod l$, giving $l$ candidates.

### Real directions

At each state first check short paths. In test 17 we may first take zero or one step with denominator 5. Then take at most $\alpha-1$ steps in either direction with denominator $p$, allowing $\alpha$ steps in test 114. From each position visited take up to $\beta$ steps in either direction with denominator $q$. Avoid immediate backtracking within each segment and test every intermediate point. This always leaves a label modulo 3.

Orient the linear forms of the unit roots by their labels $1,-1$ modulo 3 and call them $X,Y$. Then $X>0$ is equivalent to $x\equiv\eta$, and $X+Y>0$ is equivalent to $L\equiv\eta$. If the marked root is a unit, put it in position $X$. Other comparisons such as $X>|Z|$ amount to requiring both $X+Z,X-Z$ to be positive. Test 114 has just one unit, oriented by $R$. Thus every success condition in Section 1 is a union or intersection of strict linear inequalities. The program clips those regions from the direction polygons in the eight octants.

At each lift enumerate all $l^2$ digit completions allowed by the norm congruence. First require both moves at this prime to lead back to the preceding level. Then require the image of each direction polygon under every compulsory move to be compatible, with matching orientation, with some surviving target polygon. The program uses the boundary normals of both polygons to test necessary conditions for interior intersection, iterating deletion until stable. No actual point is lost at a boundary, since all sign comparisons are strict. Units are nonzero and their absolute values cannot equal a multiple of 3. Equal unit roots have matching oriented signs. For any finite number of deletion rounds, fix the labels in the tree of moves. Within an open neighborhood of the real direction we can avoid all finitely many clipping edges and their inverse images simultaneously.

### Final graphs and cycles

Start with both primes to the first power. The first 1 in the lifting order denotes the initial level. Each subsequent digit multiplies the corresponding modulus by that prime once more. For test 17 keep the third prime only modulo 5. Finally relax the directional restrictions and connect states using only modular labels. In each final graph every move has a unique destination and transition matrix.

Fix a prime $l$ and start at any state with either first step. For subsequent pairs of consecutive integer matrices $A,B$ choose the direction satisfying $BA\not\equiv0\bmod l$. The matrices incorporate the signed permutations restoring canonical form. The pair of current state and preceding matrix takes finitely many values and hence enters a cycle. Let $d$ be the cycle length and $F$ the integer matrix product around it. The program verifies $\operatorname{tr}F\not\equiv0\bmod l$ for each cycle. Thus the orthogonal matrix $F/l^d$ has rational nonintegral trace and cannot have finite order. Since the sphere contains finitely many integer points, an actual vector must lie on the real eigenaxis upon entering a cycle. Divide
```math
(F_{32}-F_{23},F_{13}-F_{31},F_{21}-F_{12})
```
by the greatest common divisor of its coordinates. Since the actual representation is primitive, the resulting squared norm is $N$. Every graph prime in a given final graph yields exactly the same set of axis norms.

| Test | Lifting order | Final states | Distinct axis norms | Maximum | Values of $h$ to check after substitution |
|---:|:---:|---:|---:|---:|:---|
| 28 | 135335 | 21 | 7 | 554 | 0, 2, 12, 90 |
| 14 | 135335 | 116 | 17 | 28694 | 6, 8, 16, 26, 66, 76, 1558 |
| 11 | 135335 | 109 | 18 | 570251 | 14, 24, 134, 484, 924 |
| 22 | 137337 | 6 | 3 | 122 | None |
| 8 | 137337 | 20 | 5 | 125 | None |
| 2 | 137337 | 236 | 31 | 17153 | 3, 31, 115, 353, 2859 |
| 22 | 135335 | 2 | 2 | 14 | None |
| 17 | 13373 | 1139 | 55 | 405929 | 37, 51, 107, 261 |
| 114 | 1575 | 34 | 8 | 1021 | None |

The last column contains 25 deficits. For each of the two values of $j$ write the three positive numerators as $r_i+6a_i$. Enumerate the residues and use
```math
\sum_i\left(r_i a_i+6\binom{a_i}{2}\right)
```
to supply the required increase from the deficit of the original residue triple to the target deficit. Three-numerator witnesses were found for all 50 cases and checked against the original formula. Thus neither residue has any exceptions. This proves the theorem.

## 3. Reproducing the computation

Use the [sieve source](../../../lab/native/joint/d624four.cpp) and the [verification script](../../../lab/native/joint/d624four.py) in the project's `lab/native/joint` directory. Use the standard library of Python 3.9 or later and g++ with signed 128-bit integer support. Keep assertions enabled.

The shared [cones.hpp](../../../lab/native/joint/cones.hpp) is in the same directory. Run the following command there.

~~~powershell
python -B -X utf8 d624four.py
~~~

The single-threaded program rebuilds the nine final graphs from the initial level and checks the construction constants, congruence coverage, uniqueness of moves, axis norms and witnesses in the original formula. A successful run ends with `OK 25 2859`. The largest level starts with 25291 candidate states. Rows of the sign-test matrices have length at most $D=\max(27\cdot343,27\cdot49\cdot5,125\cdot49)=9261$, edge normals at most $\sqrt2D$ and primitive vertex rays at most $2D^2$. Compatibility dot products fit in signed 64-bit integers. Intermediate cross products and clipping combinations use 128-bit integers, and cycle matrices use Python's arbitrary-precision integers.
