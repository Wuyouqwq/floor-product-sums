# Seven entries and cycle verification for residue 0 on the lattice with denominator √7

The [four-entry construction for residue 0](../07-three-and-four-term-constructions/root-7-residue-0.md) has since reduced the bound from seven entries to four. The proofs for other residues also use several steps from this paper. Section 2 gives primitive representations by weighted sums of three odd squares, and Section 3 gives a primitive starting point for ordinary sums of three squares. Sections 4 and 5 cover direction clipping and cycle verification, respectively.

**Theorem.** For every integer $h\ge0$, there exist at most seven positive integer numerators taking at most three distinct values and satisfying
```math
W=\sum b_i\equiv0\pmod7,\qquad
7\binom{W/7}{2}-\sum_{i \lt k}\lfloor b_i b_k/7\rfloor=h.
```
We may delete all occurrences of the numerator $7$. The remaining list may be empty. For $h=-1,-2$ we may take $(3,4)$ and $(4,4,4,2)$, respectively. By the [plateau slack theorem](../../02-counts-and-inverse-questions/recurring-counts.md), if the parameters correspond to the minimum sum for some target, we can always supply the requisite copies of the main term after deleting the 7s.

We use three graphs for weighted sums of three squares to handle 44 classes modulo 45, two graphs for ordinary sums of three squares to handle the remaining class, and a direct check for 36 deficits. The largest deficit listed in Section 6 is 1,083. The four-entry construction also checks 36 deficits directly, on a different list with maximum 777.

## 1. Conditions on the positive roots

Write $m=113$ for the multiplicities $(1,1,3)$, and similarly for other three-digit strings. Put $Q_m(x)=\sum m_i x_i^2$. Starting from three odd integers $u_i$, take $m_i$ copies of the numerator $(7+|u_i|)/2$. List the residues $4|u_i|\bmod7$ with these multiplicities as $r_a$ and put
```math
C_m(|u|)=49\sum m_i-8\sum_{a \lt b}(r_a r_b\bmod7).
```
Provided that $\sum r_a\equiv0\pmod7$, the original equation is equivalent to
```math
Q_m(u)=56h+C_m(|u|). \tag{1}
```
Let $T_{m,c}$ be the set of residue triples satisfying $\sum r_a\equiv0$ and $C_m=c$. Here $T_{m,c}$ refers to the residues modulo 7 of the three roots **after taking absolute values**. Each set is closed under simultaneous negation.

First suppose $h\ge5$. Choose the multiplicities and $c$ from the table and put $N=56h+c$. In the first six rows we seek $Q_m(x)=N$ with $|x|\bmod7\in T_{m,c}$, so we simply take $u=x$.

| $h\bmod45$ | $m$ | $c$ | $c_0$ used in the computation | $\lambda$ |
|---|:---:|---:|---:|---:|
| 2, 6, 11, 12, 17, 21, 22, 26, 27, 31, 32, 36, 41, 42 | 113 | $-59$ | $-59$ | 1 |
| 4, 5, 10, 14, 15, 19, 20, 24, 25, 29, 34, 35, 40, 44 | 113 | $-27$ | $-59$ | 2 |
| 3, 7, 8, 13, 23, 28, 37, 38, 43 | 113 | $-75$ | $-59$ | 3 |
| 0, 30 | 133 | $199$ | $199$ | 1 |
| 9, 39 | 133 | $-233$ | $-233$ | 1 |
| 16, 18, 33 | 133 | $223$ | $199$ | 2 |
| 1 | 123 | $-26$ | See Section 3 | See Section 3 |

All six initial rows satisfy $\lambda^2c\equiv c_0\pmod7$ and $\lambda T_{m,c}=T_{m,c_0}$, as one can verify by enumerating 343 residue triples. Thus recording $r=\lambda x\bmod7$ modulo 7 lets us combine these rows into three graphs. We still use $x$ for the actual direction.

## 2. Primitive representations with all three roots odd in the first six rows

Primitivity means that the three roots have greatest common divisor 1. In rows 1–3 we have $N\equiv5\pmod8$ and $`N\bmod9\notin\{0,6\}`$. By [Dickson's theorem as quoted by Meng and Sun on p. 243, equation (4.2)](https://www.impan.pl/shop/publication/transaction/download/product/92360#page=15), the nonnegative integers omitted by $Q_{113}$ are precisely $9^a(9b+6)$.

To ensure primitivity, first write $N=ns^2$ with $n$ squarefree and $s$ coprime to 6. Then $n\equiv5\pmod8$ and $`n\bmod9\notin\{0,6\}`$, so $n$ has a primitive representation. If the roots are not all odd, inspection modulo 8 shows that, after interchanging the first two roots if necessary, we may assume that $x,z$ are even and $x/2,z/2$ have opposite parity. Replacing the two roots by $((x+3z)/2,(x-z)/2)$ makes all three odd. This transformation is invertible at every odd prime.

Restore the prime factors of $s$ one at a time. For a prime $p\mid s$ the same theorem gives $p=a^2+b^2+3c'^2$. Interchange $a,b$ if necessary so that $a\ne0$. Put
```math
J=\operatorname{diag}(1,1,3),\quad
S=\begin{pmatrix}0&-b&3c'\\ b&0&0\\-c'&0&0\end{pmatrix},\quad
F=pI+2aS+2S^2.
```
Direct multiplication gives $F^\mathsf TJF=p^2J$, $\operatorname{tr}F=4a^2-p\not\equiv0\pmod p$ and $F\equiv I\pmod2$. We can first arrange for the third root of the input and one other root to be nonzero modulo $p$. If exactly one member of the chosen pair $(x,z)$ is nonzero modulo this prime, apply
```math
(x,z)\longmapsto ((x+3ez)/2,(x-ez)/2) \tag{2}
```
with the unique choice of $e=\pm1$ that keeps both entries odd. Both are now nonzero modulo the prime. Arbitrary sign changes and interchanges of the first two roots then give vectors spanning the whole space modulo $p$, so $F$ sends at least one of them to a nonzero vector modulo $p$. Since $F$ is invertible at every other prime, this step preserves primitivity and the oddness of all three roots.

In rows 4–6 we have $N\equiv7\pmod8$ and $`N\bmod9\in\{1,3,7\}`$. If $3\mid N$, first write $N/3=a^2+b^2+3c'^2$ and take $(3c',a,b)$. If $3\nmid N$, first write $3N=a^2+b^2+3c'^2$. Reduction modulo 3 gives $3\mid a,b$, so take $(c',a/3,b/3)$. Both starting values satisfy all the hypotheses above for $Q_{113}$. The resulting representation by $Q_{133}$ has three odd roots. They cannot all vanish modulo 3, and primitivity is preserved at every other prime.

## 3. Three distinct multiplicities for the last class

When $h=45k+1$, we have
```math
n=(56h-26)/6=420k+5.
```
Set $t=5$ if $25\mid n$ and $t=1$ otherwise. Since $n/t^2\equiv1\pmod4$, we can take a primitive representation by three squares with
```math
|x|^2=n/t^2,\quad x_1\ \text{odd},\quad x_2,x_3\ \text{even}.
```
Existence follows from [Legendre's three-square theorem, Theorem 5 on p. 6](https://math.berkeley.edu/~avizeff/additive/talk_1.pdf#page=6) and Section 3 of the [lemma on obtaining primitive three-square representations](root-6-residues-2-and-4-eight-terms.md). We use a primitive representation of $n/t^2$, where $4\nmid n/t^2$. Even if $5$ occurs several times as a factor of $n$, we divide out just this one factor $t^2$. To invoke this step for the other residues one need only check that the corresponding norm is a sum of three squares and is not divisible by 4.

Consider the eight integer matrices $A$ obtained from the following identity by sign changes and permutations of $y,z$.
```math
(x-2y-z)^2+2(x+y-z)^2+3(x+z)^2=6(x^2+y^2+z^2).
```
Each $A$ sends the specified parity pattern to three odd integers. We seek $u=A(tx)$, allowing $tx$ to be replaced first by another representation with the same norm and parity pattern. Record $r=tx\bmod7$, so $|r|^2\equiv5\pmod7$. If taking absolute values gives a triple in $T_{123,-26}$ modulo 7, equation (1) holds.

When $t=1$ we have $5\parallel n$, so every representation is primitive at 5. When $t=5$ we may also try all $u=ABx$ where $B^\mathsf TB=25 I$ and $B$ preserves the parity pattern. Here we do not require $5\mid Bx$. The program records the vector before transformation as $5x$, so $B(5x)/5=Bx$ is automatically integral.

## 4. Necessary conditions on states in a counterexample

Write $Q$ for the quadratic form in any of the first six rows or the ordinary sum of three squares in the seventh. Suppose for a contradiction that every primitive representation satisfying the initial conditions fails to give the desired result. Record the vector $r$ modulo 7, the projective vector $e$ modulo $D$ and the projective vector $v$ modulo $F$. For a projective vector modulo a prime power, scale its first invertible coordinate to 1. We record the projective vectors of $x$, applying the factor $\lambda$ or $t$ only to $r$. In the special case $t=5$ we omit $v$ and fill its place with three zeros.

| Starting form | $D$ | $F$ | Allowed coordinate permutations |
|---|---|---|---|
| 113 or 133 | $2^a,\ a\ge2$ | $5^b$ | Interchange the two entries with equal coefficients |
| Ordinary sum of three squares | $3^a$ | $5$ | Interchange the last two entries |

We may also change any signs. Apply the same operations to all three records and choose the lexicographically least result as the state. Transform the direction accordingly. For the first six rows, the conditions in the table ensure that $-N\det(Q)$ is a nonzero square modulo both 5 and 7. At 5 the program need only enumerate projective vectors satisfying $`Q(v)\det(Q)\bmod5\in\{1,4\}`$. For the ordinary sum of three squares, $Q(e)\equiv2\pmod3$ holds and, when $t=1$, so does $Q(v)\equiv0\pmod5$.

### Required adjacencies

For denominator 2 in the first six rows, use (2) on every pair of coordinates with coefficients 1 and 3, with the sign determined modulo 4. For denominator 3 in the ordinary sum of three squares, take matrices $B$ preserving the parity pattern and satisfying $B^\mathsf TB=9I$. For denominators 5 and 7 use the integer matrices given at the beginning of the program. For each denominator $p$ the matrices satisfy
```math
B^\mathsf T J B=p^2J,\qquad J=\operatorname{diag}(\text{coefficients of }Q).
```
Use $Bx/p$ as a new representation only when $Bx$ vanishes modulo $p$. In the first six rows primitivity is preserved at $2,5,7$. For ordinary sums of three squares it is preserved at $3,7$, and when $t=1$ the condition $5\parallel n$ ensures that denominator 5 also preserves it. When $t=5$, denominator 5 is used only for the additional target check in Section 3 and does not update the state. All transformations are invertible at the other primes.

For a record $z$ modulo $p^a$, if $Bz\equiv0\pmod p$, the new record is among the vectors
```math
Bz/p+i p^{a-1}w\pmod{p^a},\qquad i=0,\ldots,p-1 \tag{3}
```
where $w$ is any nonzero column of $B$ modulo $p$. Normalize projective records at the end. Indeed, the unknown higher digits of $z$ can contribute only $p^{a-1}Bz'$. The column space modulo $p$ has dimension one. This is immediate from (2) at 2 and follows at the other primes because a totally isotropic subspace of a nondegenerate three-dimensional space has dimension at most one. For other moduli apply $B/p$ directly, dropping the denominator for projective records. For each required transformation at least one new state must remain in the candidate set.

To lift a projective record, add a digit to each free coordinate and first check that the states reached by the required transformations at this prime still survive one level down. At fixed moduli, repeatedly discard any state for which some required transformation has lost all its successors.

### Checking the directions

Modular data determine residues only before taking absolute values. The program writes every candidate output as $Ax/b$. The signs of the row dot products describe successful directions as intersections of open hemispheres. Subtract these intersections one at a time to leave the directions that fail. To strengthen the check, the program first takes successive available moves of denominator 2 or 3 and then successive moves of denominator 5, testing the target at every step. It stops when the recorded precision no longer suffices. Examining only some paths suffices.

Since the target sets are closed under simultaneous negation, real directions need only be recorded up to overall sign, starting with four octants. Reversing the entire real direction leaves the prescribed residue test after taking absolute values unchanged. Represent directions by integer rays. If a linear form $f$ has opposite signs at the endpoints $a,b$ of an edge, the intersection has direction $|f(a)|b+|f(b)|a$. The code also checks whether each feasible region of directions could map into a surviving successor region under each required transformation. A necessary condition is that for a common choice of overall sign, each inward normal of either region be positive on at least one vertex of the other. If directions transform by $B$, normals transform by $JBJ^{-1}$, which is a positive multiple of $B^{-\mathsf T}$. Repeat the deletions until the set stabilizes.

It suffices to keep regions with nonempty interior. Fix an actual counterexample and a transformation tree of any finite depth. All output roots whose signs are tested are nonzero odd integers. Keeping the modular records fixed, we may perturb the real direction in a small neighborhood to preserve all signs and avoid the finitely many clipping planes and their preimages. Thus no finite number of deletion rounds can discard a genuine counterexample.

## 5. The surviving graphs allow only finitely many candidate norms

The table gives the state counts after each lift from smaller moduli and the corresponding deletions. Each pair in parentheses is $(D,F)$. In the $t=5$ row for ordinary sums of three squares, 5 still denotes the additional check.

| $Q,c_0$ | $(4,5)$ | $(8,5)$ | $(16,5)$ | $(16,25)$ | $(32,25)$ | $(64,25)$ | $(128,25)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 113, $-59$ | 216 | 852 | 3384 | 792 | 793 | 751 | 751 |
| 133, $199$ | 216 | 850 | 3317 | 715 | 645 | 645 | 645 |
| 133, $-233$ | 216 | 850 | 3185 | 134 | 134 | 134 | 134 |

| Ordinary sum of three squares | $(3,5)$ | $(9,5)$ | $(27,5)$ | $(81,5)$ | $(243,5)$ |
|---|---:|---:|---:|---:|---:|
| $t=1$ | 132 | 175 | 172 | 172 | 172 |
| $t=5$ | 26 | 3 | 3 | 3 | 3 |

At the last level, specify a forward direction for each state to obtain a directed state. For the weighted forms, alternate between the two coordinate pairs in (2). For ordinary sums of three squares use reflections in the planes normal to
```math
a=(1,\pm1,\pm1),\quad a\cdot x\equiv0\pmod3
```
with numerator matrices $B_a=3I-2aa^\mathsf T$. Since $Q(e)\equiv2\pmod3$, exactly two directions are available. After a step the direction just taken is still available, and we continue in the other direction. We may use different isometries here from those used in the sieve, since any new primitive representation must still belong to the final state set. At each normalization the signed permutation $G$ also acts on the direction just taken.

For each directed state the verification program lists the successors using (3) and checks that **exactly one** survives in the final state set. Thus every actual path eventually enters a cycle. The five directed graphs have $1502,1290,268,344,6$ vertices, respectively.

Write $s$ for the cycle length, $G_iB_i/p$ for the actual step matrices and $H/p^s$ for the cycle product. The program checks that $\operatorname{tr}H$ is not divisible by $p$. If this isometry had finite order, all eigenvalues would be roots of unity and its rational trace would be an integer, a contradiction. It is conjugate over the reals to a three-dimensional orthogonal transformation with just one real eigenaxis. Its other two eigenvalues are not roots of unity. Repeated application of the cycle to integer vectors of fixed norm must produce a repetition, so the vector must lie on this axis. The program solves
```math
(H-\operatorname{sgn}(\det H)p^sI)w=0
```
for a primitive integer direction on the axis and propagates it back through all predecessors. Finally it verifies $G_iB_iw=\pm p w'$ on every edge. Since the actual representation is primitive, its norm must be one of the values $Q(w)$.

## 6. The 36 deficits requiring direct verification

Substitute all candidate norms into the row selection conditions and add $0\le h<5$. Only the following 36 deficits require direct verification.
```math
\begin{gathered}
0,1,2,3,4,5,6,7,16,21,22,24,25,26,27,29,33,40,\\[0pt]
45,58,67,78,110,112,122,126,128,134,157,161,256,294,321,331,638,1083 .
\end{gathered}
```
The program finds three nonnegative numerators for each case and checks them using the original formula with floors. For instance, for $1083$ we may take $(1,29,124)$. This proves the result for every $h\ge0$.

## Reproducing the computation

[Shared functions for direction clipping](../../../lab/native/joint/cones.hpp) · [Weighted graphs, d7cycles.cpp](../../../lab/native/joint/d7cycles.cpp) · [Last class, d7last.cpp](../../../lab/native/joint/d7last.cpp) · [Combined verification, d7verify.py](../../../lab/native/joint/d7verify.py)

Run the following command in `lab/native/joint`. Use Python 3.9 or later and a g++ compiler supporting C++17 and signed 128-bit integers. Keep assertions enabled. The Python program compiles both source files in a temporary directory and checks the cycles and the final supplementary solutions using arbitrary-precision integers.

~~~powershell
python -B -X utf8 .\d7verify.py
~~~

All five groups of output should contain `fails 0`, and the final line should be `1083 (1, 29, 124)`. The program uses no floating-point arithmetic. Clipping intersections and cross products use signed 128-bit integers. The code checks that the reduced intersection coordinates have absolute value below $10^{11}$ and that all other dot products and scalings have absolute value below $2^{60}$ before conversion back to 64 bits. If a run fails, retain the most recent line of state counts and the original error message.
