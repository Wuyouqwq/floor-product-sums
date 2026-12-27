# A square-factor criterion for three terms on the square-root-of-3 lattice

Put $H_3(3m+j)=3\binom m2+mj$. Given a residue $`j\in\{0,1,2\}`$ and a deficit $h\ge0$, seek three positive integer numerators $b_i$ satisfying
```math
W=\sum b_i\equiv j\pmod3,\qquad H_3(W)-\sum_{i \lt k}\lfloor b_i b_k/3\rfloor=h.
```
The numerator 3 corresponds to the main term $\sqrt3$ and may be grouped with the other main terms.

**Theorem.** Each row of the following table gives a sufficient condition. Here $p$ denotes a prime.

| Positive integer with a square factor | Permitted square factor | Possible choices of $j$ |
|---|---|---|
| $24h+11$ | Any $p^2$ | 0, 1, 2 |
| $24h+19$ | Any $p^2$ | 1, 2 |
| $24h+3$ | $p^2$ with $p\ge5$ and $p\ne7,13$ | 0 |
| $24h-21$ | $p^2$ with $p\ge11$ and $p\ne19$ | 1, 2 |

The numbers in the first two rows are automatically coprime to 6. Both criteria apply even if the odd prime $p$ cannot be the hypotenuse of a primitive Pythagorean triple. The last two rows give guarantees only for the listed primes. Section 6 shows that even combining square factors with conditions at any fixed finite set of auxiliary primes leaves infinitely many deficits uncovered. These deficits may have other three-term solutions. The [four-term bound](root-3-four-term-construction.md) holds for all three columns.

## 1. Conditions on positive odd roots

Take three positive odd integers $x_i$ and set $b_i=(x_i+3)/2$. Completing the square using $b_i\equiv-x_i\pmod3$ gives
```math
24h=\sum x_i^2-27+4j(3-j)+8\sum_{i \lt k}(b_i b_k\bmod3).
```
The table shows only the nonzero residues modulo 3 of the positive roots. Here $+$ stands for $1$ and $-$ for $-1$.

| Sum of squares $N$ | $j=0$ | $j=1$ | $j=2$ |
|---|---|---|---|
| $24h+11$ | $+-$ | $++$ | $--$ |
| $24h+19$ | | $-$ | $+$ |
| $24h+3$ | $+++$ or $---$ | | |
| $24h-21$ | | $+--$ | $++-$ |

If $p^2\mid N$, then $n=N/p^2\equiv3\pmod8$. [Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html) gives a representation of $n$ by three squares, with all three roots necessarily odd. The two values $n\bmod3=1,2$ force exactly one and two roots, respectively, to be nonzero modulo 3. If $3\mid n$, we can choose all three roots to be units modulo 3. Indeed, if all three are divisible by 3, first divide out the full common power of 3. Then restore the factors of 9 in the sum of squares one at a time. At each step choose $`e\in\{\pm1\}^3`$ such that $e\cdot u\not\equiv0\pmod3$ and replace $u$ by $(3I-2ee^{\mathsf T})u$. All three roots are then odd and nonzero modulo 3.

## 2. Quaternion rotations

Set $\ell=4$ if $p\equiv1\pmod3$ and $\ell=2$ if $p\equiv2\pmod3$. Put $L=\ell p$ and take
```math
L=a^2+B^2+u^2+v^2,\qquad a>0,\qquad B\ge u\ge v\ge0,\qquad 3\mid B,u,v.
```
Let $w=(B,u,v)^{\mathsf T}$ and use the matrix
```math
A z=(a^2-w^{\mathsf T}w)z+2(w^{\mathsf T}z)w+2a(w\times z),\qquad M=A/\ell .
```
Direct expansion gives $A^{\mathsf T}A=L^2 I$. If $\ell=2$, all entries of $A$ are even. If $\ell=4$, the four quaternion components are either all even or all odd, and substitution gives $4\mid A$. Thus
```math
M\in\operatorname{Mat}_3(\mathbb Z),\qquad M^{\mathsf T}M=p^2I,\qquad M\equiv pI\pmod3.
```
The roots remain odd since the sum of the squares in each row of $M$ is odd. We may also use $M^{\mathsf T}$, the conjugate $S^{-1}MS$ by any signed permutation $S$, and the trivial matrix $pI$. All send the sum of squares $n$ to $N$. If output $i$ is negative, taking its absolute value reverses its residue relative to the trivial matrix.

### One root is a unit

It suffices to find a negative diagonal entry of $M$. Place the unit root in that position and choose signs for the other two entries so that their contributions to that row are nonpositive. This reverses the residue of the unit root. Here is a short independent proof.

If $\ell=2$, choose $`a\in\{1,2,4\}`$ with $a^2\equiv L\pmod9$. If $\ell=4$, instead choose $`a\in\{1,5,7\}`$. For $p>49$ we have $4a^2<L$. Now $(L-a^2)/9$ has residue in $1,2,5,6$ modulo 8 when $\ell=2$, and residue 3 modulo 8 when $\ell=4$. Thus it is a sum of three squares. Multiplying the three roots by 3 gives $B,u,v$. Since $\operatorname{tr}A=4a^2-L<0$, the desired diagonal entry exists. For the small primes use the following table, with quaternion components in the order $(a,B,u,v)$.

| $p$ | Quaternion | $p$ | Quaternion |
|---:|---|---:|---|
| 5 | $(1,3,0,0)$ | 7 | $(1,3,3,3)$ |
| 11 | $(2,3,3,0)$ | 13 | $(4,6,0,0)$ |
| 17 | $(4,3,3,0)$ | 19 | $(2,6,6,0)$ |
| 23 | $(1,6,3,0)$ | 29 | $(2,6,3,3)$ |
| 31 | $(4,6,6,6)$ | 37 | $(2,12,0,0)$ |
| 41 | $(1,9,0,0)$ | 43 | $(1,9,9,3)$ |
| 47 | $(2,9,3,0)$ | | |

## 3. Controlling two or three roots simultaneously

When two roots are units, place them first in the order $x\ge y>0$ and allow arbitrary $z>0$. When all three are units, order them as $x\ge y\ge z>0$. A mask $r$ specifies which of entries 1, 2 and 3 to negate, assigning weights $1,2,4$ respectively. For example, 5 reverses the first and third signs. For tests on two roots ignore the third entry. Each row guarantees at least one of the listed masks. The parameter is $\rho=100a/\sqrt L$.

| Roots tested | Range of $\rho$ | Extra input condition | Possible masks |
|---:|---|---|---|
| 2 | $[10,30]$ | | 3 |
| 2 | $[10,30]$ | $x\ge2y$ | 1 |
| 2 | $[55,67]$ | $x\le2y$ | 1 |
| 2 | $[55,67]$ | | 2 |
| 3 | $[57,62]$ | | 1 or 6 |
| 3 | $[57,62]$ | | 2 or 5 |
| 3 | $[30,35]$ | | 3 or 4 |
| 3 | $[33,38]$ | | One of 3, 5, 6 |
| 3 | $[80,86]$ | | One of $i\mathbin{\mathrm{xor}}1,\ i\mathbin{\mathrm{xor}}2,\ i\mathbin{\mathrm{xor}}4$ for each $i=0,3,5,6$ |

For two roots, including mask 0 from the trivial matrix gives all four possibilities. For three roots, to make the residues equal we may leave them unchanged or reverse either the single dissenting sign or the other two. This uses precisely the three complementary pairs of masks in the table. To obtain two residues $+$ and one $-$, encode the positions of $-$ in the trivial output by the mask $i$. If $i$ has just one bit set, the trivial matrix already works. If $i=7$ we need to reverse two signs, so use the penultimate row. For the remaining $i$ use the last row. Interchanging the two signs gives the other case.

**Choosing the parameter.** For $p>25600$, each range in the table gives an interval of admissible $a$ of length at least $\sqrt{L}/20$. When $\ell=2$, consecutive solutions of $a^2\equiv L\pmod9$ are at most 7 apart. When $\ell=4$, use only odd solutions, whose gaps are at most 16. In both cases the interval length exceeds the respective bound. Represent $(L-a^2)/9$ as in Section 2.

**An integer check for continuous parameters.** Normalize to $B=256$ and allow the other three components to be real. Since $\rho\le86$, we have $a<3B$. On $0\le v\le u\le B$ and $0\le a\le3B$, start with three cubes and subdivide each unresolved box into eight. Use upper and lower bounds on $a^2/(a^2+B^2+u^2+v^2)$ to discard disjoint boxes. For each box enclose every entry of $A$ in an integer interval. For instance, $A_{12}=2(Bu-av)$ is necessarily nonnegative if $a\le B$. Split intervals crossing zero when needed and require both sides to pass.

Enumerate $S^{-1}AS$, allowing arbitrary input permutations and two independent signs. Multiply each row by $1$ or $-1$ according to the required output mask. Replace every matrix entry by the lower endpoint of its interval. For positive roots the resulting linear form bounds the original form from below. If all lower bounds for a single choice are nonnegative, the actual output has the specified signs, since each actual output is a nonzero odd integer times a positive number.

Represent the input directions by extreme rays. For two roots take the following three input regions, respectively,
```math
\begin{array}{lll}
(1,0,0),&(1,1,0),&(0,0,1),\\[0pt]
(1,0,0),&(2,1,0),&(0,0,1),\\[0pt]
(2,1,0),&(1,1,0),&(0,0,1).
\end{array}
```
For three roots take $(1,0,0),(1,1,0),(1,1,1)$. From each region of directions successively remove the parts where a given set of linear forms are all strictly positive. If $f$ takes opposite signs on adjacent vertices $P,Q$, the intersection ray is $|f(Q)|P+|f(P)|Q$. It suffices to cover a dense subset of the interior, since the success set defined by weak inequalities is a finite union of closed sets and contains its closure.

For the 2816 primes $5\le p\le25600$ first check the available $a$ in the same way. If an interval is missed, directly enumerate the nonnegative integer solutions of $L=a^2+9(b^2+c^2+d^2)$ and apply the same direction test to the actual matrices and their transposes. Only $7,13,17$ remain for two roots and $5,7,13,19$ for three roots. Of these, $p=5$ fails only for the target masks of $24h-21$.

## 4. Eliminating the last three primes for two roots

Now $n\equiv2\pmod3$ and two roots are units. For $p=7,13,17$ consider the rotation numerators arising from all integral quaternions of norm $p$, allowing transposition and signed permutations of the output. Include the trivial matrix $pI$. Suppose for a contradiction that these transformations fail to give the desired pattern from every representation of $n$ as a sum of squares.

Allow signs on the starting vector so that the residue vector $r$ is a permutation of $(0,1,-1)$. When the target residues coincide, we may multiply all recorded residues simultaneously by $1$ or $-1$, so it suffices to check that both are $+$. This sign does not act on the real direction. Write $\mathbf1=(1,1,1)^{\mathsf T}$ and put
```math
R=3I-2\mathbf1\mathbf1^{\mathsf T},\qquad T_i=D_i R,
```
where $D_i$ reverses only coordinate $i$. Since $3\mid\sum u_i$, the vector $Ru/3$ is an integer triple with the same sum of squares $n$. Its record modulo 3 is $r+q\mathbf1$ for some $`q\in\{0,1,2\}`$. Let $i$ be the unique zero position. Reversing that sign leaves the record unchanged, so we can continue iterating $u\mapsto T_i u/3$.

The program starts from the eight octants and the six initial records. At each position it first tests all rotation numerators against the target. For such a numerator $M$ set $g=Mr\bmod3$ and let $a,b$ be the indices of the two nonzero residues. Both roots have residue $+$ precisely when $g_a(Mu)_a>0$ and $g_b(Mu)_b>0$, using representatives $0,\pm1$. For opposite residues, test whether the two products have opposite signs. Successively remove successful directions and enumerate the possible values of $q$ for three steps. Only the following sequences of zero positions remain, indexed from 0.

| $p$ | Opposite residues | Both roots have the prescribed residue |
|---:|---|---|
| 7 | $iii$ | $iki,\ i\ne k$ |
| 13 | None | $iii$ |
| 17 | None | None |

In every three consecutive indices the first and last coincide, so an infinite path must be constant or alternating. The corresponding orthogonal matrices $T_i/3$ and $T_k T_i/9$ have traces $1/3,7/9$ respectively. Both have infinite order, since a rational trace of a finite-order matrix must be an integer. There are only finitely many integer vectors with fixed sum of squares, so the vector must lie on the rotation axis. Each type of axis has a zero coordinate. For example, the axis of $T_0$ is $(0,1,-1)$ and that of $T_1T_0$ is $(2,0,1)$. The others follow by permutation. This contradicts the oddness of all three roots and proves the theorem.

## 5. Attainable deficits for the three residues

Put $X_t=t(3t-1)/2$, $Y_t=t(3t+1)/2$ and $D_t=3t(t+1)/2$ for $t\ge0$. Let $X,Y,D$ denote the respective sets of values. Writing the numerators as $3t+1,3t+2,3t+3$ according to their residues and substituting directly gives the sets of deficits attainable with three terms. Addition below denotes the sum of sets.

| $j$ | Nonnegative deficits attainable with three terms |
|---:|---|
| 0 | $(X+X+X)\cup(Y+Y+Y)\cup(D+D+D)\cup(D+X+Y)$ |
| 1 | $(D+D+X)\cup(D+Y+Y)\cup(1+X+X+Y)$ |
| 2 | $(D+D+Y)\cup(D+X+X)\cup(1+X+Y+Y)$ |

For example, $j=0$ includes sums of three ordinary nonnegative pentagonal numbers. Even for this subset alone, [MathWorld's entry on pentagonal numbers](https://mathworld.wolfram.com/PentagonalNumber.html) lists the exact set of exceptions as a conjecture. Universal representation by generalized pentagonal numbers allowing negative indices does not settle the question here. The column $j=0$ is closed under simultaneous sign reversal, while $j=1,2$ are interchanged. The last two columns can share the same geometric check, but one must still check the specific orientation of the target residues.

There is also a local obstruction. For $h=188$ we have $24h+11=4523$. The following four representations form a closed set under arbitrary sign changes and permutations followed by admissible reflections of denominator 3 and reordering of the positive roots.
```math
(3,17,65),\quad(33,35,47),\quad(19,21,61),\quad(31,31,51).
```
This can be checked by substituting each into $u\mapsto u-2e(e\cdot u)/3$ for $e=(1,\pm1,\pm1)$. Their two units modulo 3 always have the same residue, yet the same number has another admissible representation $(3,5,67)$. Thus starting with an arbitrary primitive representation and using reflections of denominator 3 alone need not lead to opposite residues.


## 6. Limitations of a fixed finite set of auxiliary primes

Another three-term criterion requires $-(24h+11)$ to be a nonzero square at some small prime. See the [corollary to the four-term proof](root-3-four-term-construction.md). The next result shows that extending such criteria to all candidate norms and adding any finite set of primes still leaves infinitely many deficits uncovered.

**Proposition.** Fix any finite set of primes at least 5. For each column $j$ a set of $h$ of positive lower density satisfies the following conditions. Put $A=24h+11$. For $j=0$ use $`\mathcal N=\{A,A-8\}`$, and for $j=1,2$ use $`\mathcal N=\{A,A+8,A-32\}`$.

- We have $3\nmid h$, and every member of $\mathcal N$ is a positive squarefree integer.
- For each fixed prime $p$ and each $N\in\mathcal N$, the residue of $-N$ modulo $p$ is never a nonzero square. We may even require $5\parallel A$ and, at every fixed $p\ge7$, that $-N$ be a nonzero quadratic nonresidue.

This limits only the stated sufficient conditions. The proposition gives no counterexample to the three-term construction.

**Proof.** For $j=0$ prescribe $h\equiv2\bmod3$, and for $j=1,2$ prescribe $h\equiv1\bmod3$. This prevents every listed norm from being divisible by 9. Prescribe also $u=-A\equiv5\bmod25$. Then modulo 5 we have $u=0$, $u+8=3$ and $u-8=u+32=2$.

Fix $p\ge7$. Let $\chi$ be the quadratic character modulo $p$ with $\chi(0)=0$. For distinct $a,b$ we have
```math
\sum_u \chi((u-a)(u-b))=-1,
```
since for $u\ne b$ the ratio $(u-a)/(u-b)$ runs through every value except 1. For $j=0$ summing $(1-\chi(u))(1-\chi(u+8))$ over $u$ gives $p-1$. Removing the contributions at the two roots reduces the sum by at most 4, so an admissible $u$ remains.

For $j=1,2$ consider the sum of
```math
(1-\chi(u))(1-\chi(u-8))(1-\chi(u+32))
```
over all residues. The cubic $f(u)=u(u-8)(u+32)$ has distinct roots. Applying [Hasse's theorem, MIT notes, Section 8.1](https://math.mit.edu/classes/18.783/2015/LectureNotes8.pdf#page=1) to $y^2=f(u)$ gives $|\sum_u\chi(f(u))|\le2\sqrt p$. After discarding the contributions at the three roots, the remaining sum is at least $p-3-2\sqrt p-12$, positive for $p\ge29$. For $p=7,11,13,17,19,23$ take $u=6,7,2,5,2,5$ respectively.

The Chinese remainder theorem gives an arithmetic progression $h=h_0+mt$, where $m$ is 75 times the product of all fixed $p\ge7$. Discard finitely many initial terms to make all norms positive. They are odd, and we have already excluded square factors at $p\mid m$. For any remaining $p\ge7$, each norm is divisible by $p^2$ for just one residue class of $t$ modulo $p^2$. Thus the total number of values in $1\le t\le X$ removed by any square factor is at most
```math
3X\sum_{n\ge7}n^{-2}+O_m(\sqrt X)\le X/2+O_m(\sqrt X).
```
The error term comes from the bound $O_m(\sqrt X)$ on all possible primes. This gives the required positive lower density.

## Reproducing the computation

The [integer verification program d3triple.py](../../../lab/native/joint/d3triple.py) requires Python 3.9 or later with assertions enabled. Run it directly to check the 12 parameter intervals, the 2816 small primes and the final three reflection steps. No upper bound on $h$ is needed.
