# Six entries for residues 1 and 6 on the lattice with denominator √7

[Part I of the four-entry proof](../07-three-and-four-term-constructions/root-7-residues-1-and-6.md#part-one-full-coverage-with-four-terms-and-219-classes-with-three) retains the common criterion for both residues from Section 1 below, along with the residue records and direction sieve for ordinary sums of three squares from Sections 3–5. To check just these steps, skip the nine choices in Section 2 and the supplementary verification of 91 deficits in Section 6. For the known range of three-entry constructions see [the classification modulo 495 in Part II](../07-three-and-four-term-constructions/root-7-residues-1-and-6.md#part-two-adding-192-classes-with-three-terms).

**Theorem.** For every integer $h\ge0$ and every $`j\in\{1,6\}`$ there are at most six positive integer numerators $b_i$ taking at most three distinct values such that, with $W=\sum_i b_i=7a+j$, we have
```math
7\binom a2+aj-\sum_{i \lt k}\left\lfloor\frac{b_i b_k}{7}\right\rfloor=h.
```
We can also realize $h=-1$ by taking $(3,5)$ and $(2,4)$ for the two residues, respectively. Deleting the numerator 7 changes neither the residue nor the deficit. If the parameters correspond to the minimum sum for some target, we can supply the remaining copies of the main term by the [plateau slack theorem](../../02-counts-and-inverse-questions/recurring-counts.md).

The proof uses nine rows of quadratic form constructions and finitely many integer checks. Each of three rows admits only one residue triple. To handle these sparse cases, we lift the main residue from modulo 7 to modulo 49 in some graphs and use it together with projective records at two other primes.

## 1. A common sieve graph for residues 1 and 6

Write $m=(m_1,m_2,m_3)$, for instance $113=(1,1,3)$, and put $Q_m(u)=\sum m_i u_i^2$. Given three odd integers $u_i$, take $m_i$ copies of each $(7+|u_i|)/2$. Set $\delta=1$ for $j=1$ and $\delta=-1$ for $j=6$. Expand $4\delta|u_i|\bmod7$ with the same multiplicities to obtain $r_a$. It suffices to check
```math
\sum r_a\equiv 1\pmod7,\qquad
c=49\sum_i m_i-24-8\sum_{a \lt b}(r_a r_b\bmod 7),\qquad Q_m(u)=56h+c. \tag{1}
```
Indeed, $4j(7-j)=24$, and the actual numerator residues modulo 7 are $\delta r_a$, so the pairwise products are unchanged. Expanding the original expression gives (1). Here $\delta$ enters only the congruence calculations. The real signs come from the actual vector. The computation covers both residues at once, so direction checks must retain all eight octants.

## 2. Nine starting points

In the table take $n=(56h+c)/s$. The target count is the number of ordered triples $(4\delta |u_i|\bmod7)_{i=1}^3$ allowed by (1).

| $m$ | $c$ | $s$ | $h\bmod45$ | Target count |
|:---:|---:|---:|---|---:|
| 113 | 29 | 1 | 3, 4, 9, 13, 14, 18, 19, 23, 24, 28, 33, 34, 39, 43 | 6 |
| 113 | 37 | 1 | 0, 1, 5, 6, 10, 11, 15, 20, 21, 26, 30, 35, 36, 41 | 4 |
| 112 | $-4$ | 2 | 2, 7, 16, 22, 31, 37 | 4 |
| 112 | 76 | 2 | 12, 27, 42 | 4 |
| 112 | 68 | 2 | 25, 40 | 4 |
| 111 | 115 | 1 | 29, 44 | 6 |
| 123 | $-82$ | 6 | 38 | 1 |
| 123 | 158 | 6 | 8, 17 | 1 |
| 123 | 254 | 6 | 32 | 1 |

**Type 113.** Take a primitive vector $x$ with all coordinates odd and $Q_{113}(x)=n$, and set $u=x$. Here $n\equiv5\pmod8$ and $`n\bmod9\notin\{0,6\}`$. For existence see [Section 2 of the proof for residue 0](root-7-residue-0-seven-terms.md), which derives a primitive representation with all roots odd from [Dickson's theorem as quoted by Meng and Sun on p. 243, equation (4.2)](https://www.impan.pl/shop/publication/transaction/download/product/92360#page=15). We also have $`n\bmod5\in\{2,3\}`$, and $-3n$ is a nonzero square modulo both 5 and 7.

**Other types.** If $h\equiv2\pmod{45}$, put $t=3$. In all other cases put $t=5$ if $25\mid n$ and $t=1$ otherwise. The entire case $t=3$ follows from the simple divisibility relation
```math
h=2+45k,\qquad m=112,\quad c=-4,\qquad
n=54+1260k=9(6+140k).
```
Take a primitive representation $|x|^2=n/t^2$ by three squares. The parity patterns below give $`n/t^2\bmod8\notin\{0,4,7\}`$, so existence also follows directly from the [lemma on obtaining primitive representations](root-6-residues-2-and-4-eight-terms.md). In every such row $-n$ is a nonzero square modulo 7 and $`n\bmod5\in\{0,1,4\}`$ holds. Except in the case $t=3$ we also have $n\equiv2\pmod3$. Put $z=tx$ and write the following linear transformations as $u=Az$.

- For type 111 we have $n\equiv3\pmod8$ and all three roots are odd. Take $A=I$.
- For type 112 we have $n\equiv2\pmod4$. Put the unique even root first. Take $u=(z_2+z_1,z_2-z_1,z_3)$, optionally interchanging $z_2,z_3$ first.
- For type 123 we have $n\equiv1\pmod4$. Put the unique odd root first. Take $u=(z_1-2z_2-z_3,z_1+z_2-z_3,z_1+z_3)$, optionally changing the signs of $z_2,z_3$ and interchanging them in any combination first.

Direct multiplication gives $Q_m(Az)=s|z|^2$, and all outputs are odd. When $t=3$ or $5$ we also try replacing $z$ by $Bx$, where $B$ is the numerator matrix of any of the three-square transformations below with denominator $t$. It preserves the required parity pattern and satisfies $|Bx|^2=t^2|x|^2$. These extra trials serve only to construct the desired output, so $Bx$ need not be primitive.

## 3. Lifting the record modulo 7 to modulo 49

Write $Q$ for the norm of the starting vector $x$, namely $Q_{113}$ in the first two rows and the ordinary sum of three squares in the others. For type 113 take $t=1$. If there is no construction for some $h,j$, then every primitive vector satisfying the initial conditions must fail, including those obtained by applying allowed transformations.

Record the three modular data $(r,e,v)$. Here $e$ is the projective class of $x$ modulo $D$. For type 113, $D$ is a power of 2 at least 4. For other types, $D$ is a power of 3 at least 3. When $t=3$ replace this record by zero. Similarly, $v$ is the projective class of $x$ modulo $F$, where $F$ is a positive power of 5. When $t=5$ replace it by zero. Normalize the first unit coordinate of each projective vector to 1.

Let $R$ be 7 or 49 and let $K$ be the least nonnegative representative of $n\bmod7$. Use the main record
```math
r=\lambda t x\bmod R,\qquad
\lambda\equiv\delta\pmod7,\qquad
\lambda^2 n\equiv K\pmod R.
```
When $R=49$ write $\lambda=\delta+7b$. Since $2\delta n$ is a unit modulo 7, exactly one digit $b\bmod7$ works. The actual $r$ satisfies $Q(r)\equiv K\pmod R$. To lift from modulo 7, first choose a unit coordinate of $r$ and append an arbitrary digit to each of the other two coordinates. The norm congruence then determines the chosen coordinate uniquely. Thus each lower-level vector requires only 49 trial lifts. The direction is always that of $x$.

Apply sign changes and allowed permutations simultaneously to the corresponding coordinates of $(r,e,v)$. Type 113 allows exchanging the first two roots, type 111 allows arbitrary permutations, and types 112 and 123 allow exchanging the last two roots. Choose the representative minimizing $(r\bmod7,r,e,v)$ lexicographically and apply the same signed permutation to the real direction.

## 4. Required transformations

For each denominator $p$ use integer matrices $B$ satisfying $B^{\mathsf T} J B=p^2J$, where $J$ is the diagonal matrix of $Q$. Move to $Bx/p$ only if $Bx$ vanishes modulo $p$. For type 113 take $p=2,5,7$. For denominator 2 use [equation (2) of the proof for residue 0](root-7-residue-0-seven-terms.md) on a pair of coordinates with coefficients 1 and 3. For ordinary sums of three squares use $p=3,5,7$. The source file lists the matrices at the beginning and checks the norm and parity for each. Except in the special cases below, each prime has two required moves, a count checked during enumeration. Each transformation is invertible away from its prime and preserves primitivity there because that prime does not divide the norm. For type 113 at 2 the oddness of all roots ensures primitivity.

**Candidate successors of modular records.** If the record modulo $p^a$ is $y$, its successor under the move must be of the form
```math
By/p+i p^{a-1}w\pmod{p^a},\qquad 0\le i \lt p,\tag{2}
```
where $w$ is a nonzero column of $B\bmod p$. Indeed, the unknown higher digits contribute only $p^{a-1}Bz'$, and the matrix has rank one modulo $p$. At odd primes this also follows because a totally isotropic subspace of a nondegenerate three-dimensional space has dimension at most one. Normalize projective records at the end. At other primes apply $B/p$ directly, dropping the denominator for projective records. This argument applies also to the main record with $R=49$, since the same $\lambda$ can be used throughout any actual path.

**Pairing when 5 divides the norm exactly once.** For ordinary sums of three squares with $5\parallel n$, both $x\bmod5$ and its projective record $v$ lie on an isotropic line. Here $F=5$. Each of the six lines has a representative $a$ obtained by cyclically permuting $(0,1,\pm2)$. Use the reflection
```math
P_a=5I-2aa^{\mathsf T},\qquad x'=P_ax/5.
```
The vector $x'$ is integral with unchanged parity pattern and norm $n$. Modulo 5 it is collinear with $a$ and cannot vanish because $25\nmid n$. Thus the reflection leaves $v$ unchanged, and applying it twice restores the original vector. If we interchange the magnitudes of the two nonzero coordinates of the representative $a$, the alternative representative is orthogonal to $a$, and the product of the two reflections only changes the signs of these two coordinates. Since signed permutations are already allowed, the pairing is well defined on states.

Find representatives for the two orientations and keep the one with lexicographically smaller $(r,e,v)$. After merging the pair, check just the four required moves of denominators 3 and 7. On reaching a new state, if its paired representative is used, multiply the real direction by $P_a/5$ as well. Finally expand the surviving states together with their partners and verify cycles on the unmerged denominator-3 graph. Pairing is used only when $5\parallel n$. When $t=5$ only 3 and 7 give required moves, with 5 used solely for the extra target check. When $t=3$ only 5 and 7 give required moves, with 3 used solely for the extra target check.

## 5. Eliminating impossible states by direction

Initially enumerate all records satisfying the relevant norm congruences and parity restrictions. On lifting by one digit at a prime, first require each mandatory move at that prime to reach a state allowed at the preceding level after dropping one digit.

Start each state with eight octants. The program tries paths of denominator 2 or 3 followed by paths of denominator 5, with one further step of denominator 7 available when $R=49$. At each step it checks all output transformations using (1). Each step at a prime costs one digit of known precision at that prime. Stop when precision no longer suffices. For the extra trials when $t=3,5$, start from $tx$, so division in this step of denominator $t$ is automatic. Each path output is an integer matrix times the initial direction divided by a positive integer. Enumerate the sign combinations that can satisfy (1) and subtract all corresponding open regions using the signs of the row dot products. A row whose output vanishes modulo 7 imposes no sign restriction.

[Section 4 of the proof for residue 0](root-7-residue-0-seven-terms.md) gives the details of integer clipping and direction compatibility. In brief, represent the vertices of a region of directions by primitive integer rays. If the cutting linear form takes values $u,v$ of opposite signs at adjacent vertices $a,b$, the intersection is the primitive ray of $|v|a+|u|b$. For each surviving region and each required move, the image must meet at least one successor region in a set with nonempty interior. The program tests the necessary condition that each inward edge normal of either region have positive dot product with some vertex of the other. When the actual transformation is $T$ divided by a positive number, use $JTJ^{-1}$ for normals in the forward test and $T^{\mathsf T}$ for the reverse test. Repeatedly delete regions that lose all candidates for any one move. Keep a state only if at least one region survives.

All output roots are nonzero odd integers. Thus, for a genuine counterexample, every sign test to any fixed finite depth remains unchanged in an open neighborhood of the real direction. Keep the modular records fixed and avoid the finitely many clipping planes and their preimages in this neighborhood. Ignoring lower-dimensional boundaries cannot lose a counterexample, even when one coordinate of the initial ordinary three-square representation is zero.

## 6. Cycles and final finite checks

At the end consider only the modular records. For type 113 specify a denominator-2 move and switch to the other coordinate pair after each step, adjusting positions for the normalizing permutation. For ordinary sums of three squares with $t\ne3$ specify a denominator-3 move
```math
B=3I-2aa^{\mathsf T},\qquad a=(1,\pm1,\pm1),\quad a\cdot e\equiv0\pmod3.
```
Since $|e|^2\equiv2\pmod3$, exactly two choices of $a$ are available. After a step exclude the return move and continue along the other one. The denominator-3 matrices used in the sieve may differ from these reflections because the reflections also preserve primitivity, norm and the parity of every coordinate. When $t=3$ use denominator-5 reflections with numerator $5I-2aa^{\mathsf T}$, where $a$ is a cyclic permutation of $(0,1,\pm2)$ and $a\cdot v\equiv0\pmod5$. In this case $n/9\equiv1\pmod5$, so two directions are available, as the program verifies individually. The line just used for reflection remains available. Exclude it and continue. A state with a specified move is called a directed state.

In the table $k=3,5$ correspond to $t=3,5$, respectively. When $t=1$ write $k=0$ for $5\nmid n$ and $k=1$ for $5\parallel n$. The values $k=1,5$ occur only for type 123. The state counts are after expanding pairs and before specifying moves. The program uses (2) to check the surviving successors of every directed state. **Each has exactly one.**

| $m$ | $c$ | $k$ | Final $(D,F,R)$ | States | Primitive axis norms | Largest norm |
|:---:|---:|---:|:---:|---:|---:|---:|
| 113 | 29 | 0 | $(64,25,7)$ | 1054 | 48 | 136893 |
| 113 | 37 | 0 | $(256,25,7)$ | 2440 | 86 | 1075197 |
| 112 | $-4$ | 0 | $(243,25,7)$ | 2265 | 68 | 53066 |
| 112 | $-4$ | 3 | $(3,625,49)$ | 212 | 27 | 3811 |
| 112 | 76 | 0 | $(243,25,7)$ | 1996 | 59 | 45611 |
| 112 | 68 | 0 | $(243,25,7)$ | 1203 | 50 | 29354 |
| 111 | 115 | 0 | $(243,25,7)$ | 781 | 56 | 42971 |
| 123 | $-82$ | 0 | $(243,25,7)$ | 1576 | 57 | 218819 |
| 123 | 158 | 0 | $(243,25,7)$ | 955 | 41 | 10811 |
| 123 | 158 | 1 | $(729,5,49)$ | 4214 | 115 | 5662205 |
| 123 | 158 | 5 | $(243,5,7)$ | 19 | 6 | 293 |
| 123 | 254 | 0 | $(729,5,49)$ | 4815 | 95 | 250109 |

Following unique successors must eventually lead to a cycle. For a cycle of length $l$ with step transformations $G_iB_i/p$, write $U$ for the product of the numerator matrices. For each cycle the program checks $\operatorname{tr}U\not\equiv0\pmod p$. If $U/p^l$ had finite order, its rational trace would be an integer as a sum of roots of unity, a contradiction. Over the reals it is conjugate to a three-dimensional orthogonal matrix and can have only one real eigenaxis. The other two conjugate eigenvalues are not roots of unity.

There are only finitely many integer vectors of a given norm, so repeated traversal of the same cycle must eventually repeat a vector. Thus the actual vector at the start of the cycle must lie on this axis. The program solves
```math
(U-\operatorname{sgn}(\det U)p^l I)w=0
```
for a primitive integer axis vector, propagates it back along the predecessors and checks $G_i B_iw=\pm p w'$ on every edge. The actual vector is primitive, so $Q(w)$ must be one of the candidate norms in the table. Substitute back into
```math
h=\frac{s t^2 Q(w)-c}{56}
```
and discard values that fail the row conditions. Including $0$, this leaves 91 nonnegative deficits to check, the largest being 606662. For each of the two residues the program finds a solution with at most three nonnegative numerators, verifies the original expression and then removes zero numerators. For example, when $h=606662$ we can use $(50,123,2915)$ for residue 1 and $(9,171,2913)$ for residue 6. This rules out all counterexamples.

## Reproducing the computation

Run the following command in `lab/native/joint`. The two programs share [cones.hpp](../../../lab/native/joint/cones.hpp).

[Weighted forms](../../../lab/native/joint/d7more.cpp) · [Ordinary sums of three squares](../../../lab/native/joint/d7more3.cpp) · [Checking the final graph and the finite set of remaining cases](../../../lab/native/joint/d7more_verify.py)

Use Python 3.9 or later and a g++ compiler supporting C++17, OpenMP and signed 128-bit integers. Keep assertions enabled.

~~~powershell
python -B -X utf8 .\d7more_verify.py
~~~

The verification program compiles the two C++17 files in a temporary directory and computes each level from the initial states without reading earlier graphs. For each row it first prints the state count after sieving and then the total directed edge count and maximum successor count. The latter should be 1. A line of norm statistics beginning with `fails 0 norms` follows for each row. The final summary is `checked 91 606662`.

Direction clipping and boundary cross products use signed 128-bit integers, with magnitude checks after reduction. When storing compressed data, the code checks that each vertex coordinate has absolute value below $2^{30}$ and each inward normal coordinate below $2^{22}$. For ordinary sums of three squares, the entries of each step matrix have absolute value at most 35, including pairing reflections. Type 113 uses $3JTJ^{-1}$ for inward normals, with entries of absolute value at most 108. In compatibility checks, the absolute values of the transformed normal coordinates are at most $3\cdot108\cdot 2^{22}<2^{31}$, so the absolute value of their dot product with a vertex is below $9\cdot108\cdot 2^{52}<2^{63}$. Cycle products and supplementary solutions use Python's arbitrary-precision integers throughout.
