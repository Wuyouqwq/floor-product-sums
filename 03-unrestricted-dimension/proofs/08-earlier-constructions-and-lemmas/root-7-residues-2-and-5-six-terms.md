# Six entries for residues 2 and 5 on the lattice with denominator √7

[The complete four-entry table in Part III](../07-three-and-four-term-constructions/root-7-residues-2-and-5.md#part-three-full-coverage-with-four-terms-and-275-classes-with-three) has reduced the bound to four entries for both residues throughout $h\ge-1$. See also [the supplementary three-entry construction in Part II](../07-three-and-four-term-constructions/root-7-residues-2-and-5.md#part-two-three-terms-from-the-constant-75). For readers tracing the sieve used in [the four-entry construction in Part I](../07-three-and-four-term-constructions/root-7-residues-2-and-5.md#part-one-covering-267-classes-modulo-315-with-four-terms), Section 3 below gives the modular states and direction sieve, and Section 4 proves that two successive transformations can be reordered. The four-entry proof also checks both diagonals when reordering the steps.

**Theorem.** Let $j=2$ or $5$. For every integer $h\ge-1$ there are at most six positive integer numerators $b_i$ taking at most three distinct values and satisfying
```math
 W=\sum_i b_i\equiv j\pmod7,\qquad
 H_7(W)-\sum_{i \lt k}\left\lfloor \frac{b_i b_k}{7}\right\rfloor=h ,
 \qquad H_7(7u+j)=7\binom u2+uj .
```
We may remove the numerator $7$. If $(j,h)$ corresponds to the minimum sum for some target, the [slack theorem](../../02-counts-and-inverse-questions/recurring-counts.md) supplies all remaining copies of the main term. For $h=-1$ take $(3,3,3)$ and $(4,4,4)$ for the two residues, respectively.

This construction also gives a five-entry bound for some residue classes. If $h\bmod45$ lies outside $`\{8,10,14,23,29,38,40,44\}`$, at most five numerators are needed. The multiplicities in each of the first five rows of the table in Section 1 sum to at most five, and the finitely many supplementary solutions use at most three entries.

The proof uses the primitive representations and finite graphs from [the case of residue 0](root-7-residue-0-seven-terms.md) and adds a constraint on reordering two successive steps in the graph. All sieving uses integer arithmetic. The files for reproducing the computation are listed at the end.

## 1. One table for both residues

Let $m=(m_1,m_2,m_3)$ be three positive multiplicities, writing $113$ for $(1,1,3)$ and similarly for the other triples. Put $Q_m(u)=\sum_i m_i u_i^2$. Given three odd integers $u_i$, take $m_i$ copies of the numerator $(7+|u_i|)/2$ for each index. Expand $4|u_i|\bmod7$ with the same multiplicities to obtain $r_a$. Writing each floor in terms of the product minus its remainder gives
```math
 \sum r_a\equiv j\pmod7,\quad
 Q_m(u)=56h+c,\quad
 c=49\sum m_i-40-8\sum_{a \lt b}(r_ar_b\bmod7).                 \tag{1}
```
Here $40=4j(7-j)$ is the same for both residues. The conditions in $(1)$ are equivalent to the ones required.

To handle both residues together, set $\epsilon=1$ for $j=2$ and $\epsilon=-1$ for $j=5$. The program always tests the three residues $\epsilon|u_i|\bmod7$ **after taking absolute values**. After multiplying by 4 and expanding with multiplicities, require the sum to be $2\bmod7$ and the constant in (1) to be $c$. Changing $\epsilon$ negates the residue sum and leaves the pairwise products unchanged. This step does not assume that both signs work for any given three-square representation.

Take $h\ge8$. After choosing a row, put $n=(56h+c)/a$. First find a representation $Q_q(x)=n$ and then obtain $u$ from $x$ as in the next section. For each row first check $h\bmod45$. The two rows of type $222$ also distinguish the parity of $h$. This is the parity of $h$ itself, so the two rows together use modulus 90.

| $m$ | $c$ | $q$ | $a$ | $h\bmod45$ |
|---|---:|---|---:|---|
| 113 | $-59$ | 113 | 1 | 2, 6, 11, 12, 17, 21, 22, 26, 27, 31, 32, 36, 41, 42 |
| 113 | $-83$ | 113 | 1 | 0, 5, 15, 16, 20, 25, 30, 35 |
| 111 | $3$ | 111 | 1 | 1, 13, 28, 43 |
| 111 | $27$ | 111 | 1 | 4, 7, 19, 34, 37 |
| 112 | $124$ | 111 | 2 | 3, 9, 18, 24, 33, 39 |
| 222 | $54$ | 111 | 2 | 8, 14, 23, 29, 38, 44, with $h$ even |
| 222 | $174$ | 111 | 2 | 8, 14, 23, 29, 38, 44, with $h$ odd |
| 123 | $-26$ | 111 | 6 | 10 |
| 123 | $-194$ | 111 | 6 | 40 |

## 2. Starting points and parity

All values of $n$ in the table are positive integers. The following conditions can be checked directly by reduction modulo the relevant integers. Write $J=\operatorname{diag}(q)$. In every row $-n\det J$ is a nonzero square modulo both 5 and 7.

For $q=113$ we have $n\equiv5\bmod8$ and $`n\bmod9\notin\{0,6\}`$. [Section 2 of the proof for residue 0](root-7-residue-0-seven-terms.md) gives a primitive representation with all roots odd, so take $u=x$. Primitive means that the three coordinates have greatest common divisor 1.

In all other rows $q=111$ and $n\equiv2\bmod3$. We may use the three-square theorem and the method for obtaining primitive representations cited in [Section 3 of the proof for residue 0](root-7-residue-0-seven-terms.md). Here $n\bmod8$ is one of $1,2,3,5,6$, so the norm is representable and is not divisible by 4. Order the primitive representation $x=(X,Y,Z)$ by parity and take $u$ as follows.

- For $m=111,222$ we have $n\equiv3\bmod8$. All three coordinates are odd, and $u=x$.
- For $m=112$ we have $n\equiv2\bmod4$. Take $X$ even and $Y,Z$ odd. Use $(X+Y,X-Y,Z)$, optionally interchanging $Y,Z$ first.
- For $m=123$ we have $n\equiv1\bmod4$. Take $X$ odd and $Y,Z$ even. We may use
  $`\displaystyle (X-2Y-Z,\ X+Y-Z,\ X+Z)`$
  with arbitrary sign changes and permutations of $Y,Z$ before substitution, giving eight choices in all.

Each transformation sends the specified parity pattern to three odd integers. Expansion gives $Q_m(u)=a Q_q(x)$. Below we write these outputs as $u=Ax$.

## 3. From a counterexample to a directed graph

Fix a row, a value of $h$ and a choice of $\epsilon$. Suppose the required numerators do not exist. Starting from any primitive representation satisfying Section 2, every representation reachable by the transformations below must satisfy all necessary conditions for a counterexample.

### Recording three moduli

Take $p_0=2$ for $q=113$ and $p_0=3$ otherwise. Write
```math
 D=p_0^\alpha,\quad F=5^\beta,\qquad
 s=(r,e,v)=\big(\epsilon x\bmod7,\ [x]_D,\ [x]_F\big).
```
Here $`[x]_{p^k}`$ means to scale the first coordinate invertible modulo $p$ to 1 and then take the least nonnegative representatives modulo $p^k$. The record $r$ modulo 7 is an actual residue vector retaining its overall sign. The real direction is given by $x$ **without** multiplying by $\epsilon$.

We may apply a signed permutation $G$ simultaneously to $r,e,v$ and the real direction. For $q=113$ we may exchange the first two entries, and otherwise the last two. All signs may be changed independently. Recompute the representatives of the three modular records by the above conventions each time and select the lexicographically least state. For steps using only modular records a single minimal representative suffices. For direction and two-step path checks, if several choices of $G$ attain the same minimum state, keep all such transformations.

Initialize by enumerating $Q_q(r)\equiv c/a\bmod7$ and $Q_q(v)\det J\equiv1,4\bmod5$. For the weighted form start with $D=4$ and all entries of $e$ odd. For ordinary sums of three squares start with $D=3$ and require $Q_q(e)\equiv2\bmod3$. In both cases start with $F=5$.

### Two required directions at each prime

The program lists integer numerator matrices for denominators $p=p_0,5,7$. Each matrix $B$ satisfies $B^{\mathsf T}JB=p^2J$. When $p\mid Bx$, move to $Bx/p$. For odd primes the record modulo $p$ determines availability. Each odd prime has exactly two available moves, which the code checks state by state. Matrices with odd denominators preserve the required parity pattern, and $p\nmid n$ ensures primitivity at $p$. At other primes the transformation is invertible.

When $p_0=2$ use the following transformation on each pair of coordinates with coefficients 1 and 3,
```math
 (y,z)\longmapsto ((y+3ez)/2,(y-ez)/2).
```
choosing the unique $e=\pm1$ that keeps both entries odd, as determined modulo 4. Both coordinate pairs must allow a move, and primitivity is preserved.

If the corresponding record modulo $p^k$ is $w$, then before renormalization the new record is one of
```math
 Bw/p + i p^{k-1} z\bmod p^k,\qquad 0\le i \lt p,                    \tag{2}
```
where $z$ may be any nonzero column of $B$ modulo $p$. The unknown higher digits contribute only $p^{k-1}$ times the image of $B$, and $B$ has rank 1 modulo $p$. At 2 this follows from the formula. At odd primes it follows because a totally isotropic subspace of a nondegenerate three-dimensional quadratic space has dimension at most one and the matrix has at least one unit entry. At all other primes apply $B/p$ directly, dropping the denominator for projective records.

For fixed moduli, delete a state if any required move has no surviving successor, and repeat until stable. When lifting $D$ or $F$ by one digit, keep the normalized 1 fixed and add a digit to each of the two other coordinates. First check that the states reached via the required moves at this prime still belong to the preceding level after reduction to the original precision.

### Removing successful directions

At each state start with the eight real octants. Try successive moves at $p_0$ followed by successive moves at 5, testing all $A$ along the way. Each step reduces the known precision of the corresponding projective record by one digit. Stop when the remaining precision cannot determine the next step. Backtracking steps for which the composite matrix is already divisible by the current prime may also be omitted.

For an output $u=Tx/b$ with $b>0$ we know $b^{-1}Tr\bmod7$. In each coordinate the actual sign of $Tx$ determines whether to negate this residue to obtain $\epsilon |u_i|\bmod7$. Every successful choice of signs gives a system of strict linear inequalities. A zero residue imposes no sign constraint. Cut the successful regions out of each polygon of directions. When the line $f=0$ cuts between two vertex rays $a,b$, represent the intersection by
```math
 |f(b)|a+|f(a)|b
```
and divide out the common factor.

The remaining regions of directions are the graph vertices. Under a step $GB/p$, the image of the original region must be able to meet the successor region. Test the necessary condition that each inward normal of either region be positive on some vertex of the other. When vectors transform by $T=GB$, normals may transform by $JTJ^{-1}$ because it is a positive multiple of $T^{-\mathsf T}$. Each of the six required moves must have at least one edge to a surviving region. Repeat deletions until stable.

## 4. An additional check by reordering two steps

For two distinct denominators $p,\ell$ write $\mathcal M_p,\mathcal M_\ell$ for their matrix lists and $\mathcal G$ for the group of allowed signed permutations. For every $A\in\mathcal M_p,\ B\in\mathcal M_\ell,\ G\in\mathcal G$ there exist $A'\in\mathcal M_p,\ B'\in\mathcal M_\ell,\ H\in\mathcal G$ such that
```math
 BGA=HA'B'.                                                   \tag{3}
```
This is a small finite check. Replace any integer matrix $T$ by the least element of $`\{UT:U\in\mathcal G\}`$ and compare the results for the four sets of products $BA,BGA,AB,AGB$. All four sets agree for each choice of $q$. For the denominator pairs $(p_0,5),(p_0,7),(5,7)$ their sizes are 24, 32 and 48, respectively. The code checks this before constructing the graph.

If each step of the original path is legal, both steps remain legal in the opposite order. Indeed, $HA'B'x$ is divisible by $p\ell$, and $A'$ is invertible modulo $\ell$, so $\ell\mid B'x$ and then $A'B'x/\ell$ is divisible by $p$. If one denominator is 2, we must also check that all coordinates remain odd. An odd-denominator move is invertible modulo 2 and fixes the vector with every coordinate odd modulo 2, so the vector after the denominator-2 move must have all coordinates odd. If the path requires another normalization, we can absorb the signed permutation into the next move. Specifically, multiplying a matrix on any list on the right by an allowed permutation gives another matrix on that list up to left multiplication by an allowed permutation. The program checks this one-step property as well.

This gives a stronger necessary condition on an edge $X\to Y$ of denominator $p$. For every required move from $Y$ of denominator $\ell\ne p$ there must be a surviving region $Z$ such that the two paths
```math
 X\xrightarrow{p}Y\xrightarrow{\ell}Z,\qquad
 X\xrightarrow{\ell}Y'\xrightarrow{p}Z
```
both exist. By (3) we can choose a signed permutation at the end of the other path to make the two matrix products identical entry by entry, so both paths can end in the same region. This explains why we retained every tie for the minimum at normalization. Delete any edge that fails the condition and any region missing a required move. Iterate until stable.

**A stronger test for $m=112,\ D=27$.** Fix $X,p,\ell$ and mark each region $Z$ reachable by the second path. If every second path reaching $Z$ has the same product, the first path must have that product too. If several products occur, the program skips this equality check. In either case, it uses the two-step product along the first path for a further direction intersection test between the image of $X$ and $Z$. On the first path $Z$ must still be reached via the specified $Y$ and the specified next move.

We retain only regions with nonempty interior. To justify ignoring boundaries, fix an actual counterexample and the transformation tree required for any finite number of sieve rounds. All output coordinates tested for success are nonzero odd integers, so with the modular labels fixed we can perturb the direction in a neighborhood without changing any sign tests. Choose a single initial perturbation avoiding the finitely many clipping planes and their preimages. Both orders of the two steps transport the perturbation identically because the matrix products agree. Thus every actual node and move survives any finite number of deletion rounds. Since the graph is finite, this holds also at stabilization.

## 5. The surviving graphs and finitely many candidate norms

For $q=113$ lift $(D,F)$ from $(4,5)$ to $(8,5)$ and then to $(8,25)$, and repeatedly double $D$ until it reaches 256. From $(8,25)$ onward perform direction and reordering checks at every level. For $q=111$ keep $F=5$ and multiply $D$ successively by 3 from 3 to 2187. Perform direction and reordering checks at $D=27,81,243,729$ and check only modular states at the last one-digit lift. At each lift inherit only the modular states with at least one surviving region at the previous level.

On the final graph use only $p_0$. Pair each state with each of its two possible forward directions to obtain two directed vertices.

- When $p_0=2$, after using one coordinate pair, switch to the other at the next step, accounting for any interchange during normalization.
- When $p_0=3$, we may instead use reflections with numerator $B=3I-2tt^{\mathsf T}$, where $t=(1,\pm1,\pm1)$ and $t\cdot e\equiv0\bmod3$. Since $Q_q(e)\equiv2\bmod3$, there are exactly two directions. The reflections preserve the required parity pattern and norm, and every primitive representation reached must also lie in the final graph. After normalization the direction just taken corresponds to the line through $Gt$. Choose the other line for the next step.

Enumerate successors by (2). If several choices tie for the minimum at normalization, fix one representative here. The program checks that each directed vertex has exactly one successor, so every path eventually enters a cycle. Let the cycle have length $s$ and actual transformation $R/p_0^s$. The program checks that $\operatorname{tr}R$ is not divisible by $p_0$. Thus the isometry has nonintegral rational trace and cannot have finite order, since a sum of roots of unity is an algebraic integer. It is conjugate to a three-dimensional real orthogonal transformation. Apart from one real eigenaxis, the other two eigenvalues are not roots of unity.

An actual vector traversing the cycle indefinitely remains an integer vector of the same norm, so it must repeat. It can therefore lie only on this axis. Solve
```math
 (R-\operatorname{sgn}(\det R)p_0^s I)w=0
```
and divide out common factors, then work back from the cycle to the predecessors. This gives a primitive axis vector for each directed vertex. The program checks $GBw=\pm p_0w'$ edge by edge. Since the actual vector is primitive, $n$ must equal the corresponding $Q_q(w)$.

| $m$ | $c$ | Modular states | Distinct axis norms | Largest axis norm | Values of $h\ge8$ after substitution |
|---|---:|---:|---:|---:|---:|
|113|$-59$|3584|101|1576677|35|
|113|$-83$|3683|106|703893|28|
|111|$3$|3113|65|218819|6|
|111|$27$|4390|85|83681|10|
|112|$124$|3412|103|589706|13|
|222|$54$|1288|36|20051|4|
|222|$174$|2381|57|42971|8|
|123|$-26$|1529|50|324509|3|
|123|$-194$|149|11|2099|0|

For the last column recover $h=(an-c)/56$ from each norm $n$, keeping only integral $h\ge8$ in the residue classes for the given row. Together with $-1\le h<8$, this leaves 116 deficits for direct verification, the largest being 28156.

## 6. Supplementary solutions and reproducibility

The list from Section 5 contains the candidate deficits recovered from cycle axes and the initial cases $-1\le h<8$ set aside at the outset.

For each deficit try $j=2,5$ separately, seeking three nonnegative numerators $a,b,z$. First try $a,b$ and use $z\equiv j-a-b\bmod7$ to determine the third residue. Use
```math
 (2z-7)^2=56h+107-
 8\big((ab\bmod7)+(az\bmod7)+(bz\bmod7)\big)
 -(2a-7)^2-(2b-7)^2
```
to recover $z$, then substitute back into the original formula with floors in the theorem. Both residues pass every check. For the maximum deficit 28156, examples are $(2,309,552)$ and $(359,521)$, respectively. Omit zero numerators.

[Graph sieve and reordering checks](../../../lab/native/joint/d725six.cpp) · [Row selection, cycles and supplementary solutions](../../../lab/native/joint/d725six.py)

Run the following command in `lab/native/joint`. Compilation also requires [cones.hpp](../../../lab/native/joint/cones.hpp) in the same directory. Use Python 3.9 or later and a g++ compiler supporting C++17 and signed 128-bit integers. Keep assertions enabled in both languages.

~~~powershell
python -B -X utf8 .\d725six.py
~~~

The script compiles the source in a temporary directory, then constructs and checks the graphs for the nine rows separately. Each row should show `fails 0` and the last line should be `done 116 28156`. The numbers following `edges` give the modular state count, directed edge count and maximum outdegree, in that order. In every row there are twice as many directed edges as modular states and the maximum outdegree is 1.

Intermediate values in clipping intersections and cross products use signed 128-bit integers. After reduction each intersection coordinate is below $10^{11}$, and the dot products used in clipping have absolute value below $2^{60}$. For region vertices, normals and the transformed quantities in intersection checks, the code checks that each coordinate has absolute value below $10^9$, so these three-term dot products fit in signed 64-bit integers. Cycle products and axis directions use Python's arbitrary-precision integers throughout.
