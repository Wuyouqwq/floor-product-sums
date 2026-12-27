# Four terms and a three-term criterion for residues 1 and 6 on the square-root-of-7 lattice

**Four-term bound.** For every integer $h\ge-1$ and each of the residues $j=1,6$ there are at most four positive integer numerators $b_i$, taking at most three distinct values, such that
```math
W=\sum b_i=7a+j,\qquad
7\binom a2+aj-\sum_{i \lt k}\left\lfloor\frac{b_i b_k}7\right\rfloor=h.
```
For $h=-1$ the two cases also admit $(3,5)$ and $(2,4)$, respectively. Deleting a numerator 7 leaves both the residue and the deficit unchanged.

**Range of the three-term construction.** Classify nonnegative deficits $h$ modulo 495. Part I proves that three terms suffice in 219 classes, and Part II adds another 192, giving **411 classes** for each residue. Part II begins with a list of the remaining 84 classes. In those classes [three terms are known to suffice](effective-three-term-threshold.md) for $h\le10^6$ and for all sufficiently large $h$. It remains open whether three terms suffice for every intervening deficit still uncovered.

Multiplicity pattern $111$ uses each of the three positions once, and $112$ repeats the third position. For example, when $h=19$, Section 1 of Part I uses $h\bmod15=4$ to select pattern $112$. Section 1 of Part II uses $c=27$ instead and gives three terms directly. Take $(8,10,18)$ for residue 1 and $(4,13,17)$ for residue 6. The two sums of numerators are 36 and 34, respectively, and substitution gives $h=19$ in both cases.

Sections are numbered separately in each part. Unless specified otherwise, a section reference is local to its part.

## Part one full coverage with four terms and 219 classes with three

Assume $h\ge0$. The [six-term proof](../08-earlier-constructions-and-lemmas/root-7-residues-1-and-6-six-terms.md) uses multiplicities $113,123$. Here we use only $111$ and $112$. First select a row modulo 45. For residues 23 and 38 consult the table modulo 11 in Section 4, which also counts the classes covered by the three-term rows of both tables.

### 1. Selecting a row

Write $m=(m_1,m_2,m_3)$, use $s=1$ for $111$ and $s=2$ for $112$, and set $n=(56h+c)/s$. First consider $`h\bmod45\notin\{23,38\}`$.

| $h\bmod15$ | $m$ | $c$ | $n$ |
|---|:---:|---:|---|
| 0, 9 | 112 | 28 | $28h+14$ |
| 1, 7 | 112 | $-4$ | $28h-2$ |
| 2, 5 | 111 | 19 | $56h+19$ |
| 3, 6, 8 (for 8 require $h\equiv8\pmod{45}$) | 111 | 83 | $56h+83$ |
| 4, 10 | 112 | 68 | $28h+34$ |
| 11, 14 | 111 | 115 | $56h+115$ |
| 12 | 112 | 76 | $28h+38$ |
| 13 | 112 | 164 | $28h+82$ |

All these values of $n$ are positive integers. Pattern $111$ gives $n\equiv3\pmod8$ and pattern $112$ gives $n\equiv2\pmod4$. The following conditions can be verified by hand or by enumerating $h\bmod45$.

- Every row satisfies $`n\bmod5\in\{1,4\}`$.
- The first row gives $7\mid n$. All other rows give $`n\bmod7\in\{3,5,6\}`$.
- In the range considered here, $h\equiv8\pmod{45}$ gives $9\mid n$, and all other classes give $n\equiv2\pmod3$.

Set $t=3$ if $9\mid n$ and $t=1$ otherwise. By the [primitive three-square theorem](https://www.ias.edu/sites/default/files/video/jean.pdf#page=2) take a primitive vector $x$ with $|x|^2=n/t^2$. Since $t$ is odd, dividing out $t^2$ leaves the parity conditions unchanged. Write $z=tx$. In pattern $111$ the three roots are odd and we take $u=z$. In pattern $112$ put the unique even root first and take
```math
u=(z_2+z_1,z_2-z_1,z_3)
```
or interchange $z_2,z_3$ before doing so. In either case all entries of $u$ are odd and $\sum m_i u_i^2=sn$.

Let $\delta=1$ for $j=1$ and $\delta=-1$ for $j=6$. Expand $4\delta|u_i|\bmod7$ with multiplicities $m_i$ into a list $(r_a)$. We require
```math
\sum r_a\equiv1\pmod7,\qquad
49\sum_i m_i-24-8\sum_{a \lt b}(r_ar_b\bmod7)=c. \tag{1}
```
When these hold, take the numerators $(7+|u_i|)/2$ with the prescribed multiplicities. See [Section 1 of the six-term proof](../08-earlier-constructions-and-lemmas/root-7-residues-1-and-6-six-terms.md) for the equivalent formulation. The factor $\delta$ acts only on the formal residues. The actual signs must be determined from the real direction.

### 2. Modular labels and transformations

Use the ordinary three-square labels $(r,e,v)$ of [Sections 3–5 of the six-term proof](../08-earlier-constructions-and-lemmas/root-7-residues-1-and-6-six-terms.md). These consist of the primary residue $r=\lambda t x\bmod R$ and two projective vectors representing $x$ modulo $D=3^\alpha,F=5^\beta$. Take $R$ equal to 7 or 49. Put $K=n\bmod7$ and choose $\lambda\equiv\delta\pmod7$ with $\lambda^2 n\equiv K\pmod R$. Lift $R$ only when $7\nmid n$. Projective normalization sets the first unit coordinate to 1. Pattern $111$ allows arbitrary coordinate permutations, while pattern $112$ allows interchange of the last two roots. Both allow arbitrary changes of sign. Transform the three modular labels simultaneously, choose the least representative in the order $(r\bmod7,r,e,v)$ and transform the actual direction accordingly.

For $p=3,5,7$ use the integer matrices $B$ at the start of the source file, with $B^{\mathsf T}B=p^2I$. Move to $Bx/p$ only when $Bx$ vanishes modulo $p$. These moves preserve the required parity pattern. At each split prime, meaning one at which $-n$ is a nonzero square, the program checks that each state has two available directions. For a label $y$ modulo $p^a$ all possible new labels lie in
```math
By/p+i p^{a-1}w\pmod{p^a},\qquad 0\le i \lt p,\tag{2}
```
where $w$ is any nonzero column of $B$ modulo $p$. This follows because $B\bmod p$ has rank one. At other moduli apply $B/p$ directly, omitting the denominator for projective labels if desired.

Two special cases arise.

- **$7\mid n$.** Use only moves of denominator 3 or 5. Retain $r$ modulo 7 and enumerate the nonzero solutions of $|r|^2\equiv0$. Every actual primitive representation occurs among them, even when $49\mid n$.
- **$9\mid n$.** No projective label modulo 3 is needed. The program uses zero in its place. Use only moves of denominator 5 or 7. Since $z=3x$, we may also test the target after replacing $z$ by $Bx$ for any of the four matrices of denominator 3. All these outputs have norm $n$ and need not be primitive.

### 3. Directional regions, compatibility and interchanging steps

Lift the labels one digit at a time. For each projective label add one digit to each of the two free coordinates. For the primary label, once the other two digits are chosen, $|r|^2\equiv K\pmod R$ uniquely determines the new digit of a unit coordinate. At each lift first check that each required move at this prime can reach a surviving lower-level state. At the current precision also repeatedly delete states that lack a successor for any required move.

Start with the eight octants at each state. Try a segment of moves of denominator 3, then one of denominator 5, and finally an optional segment of denominator 7. Each step consumes one digit of precision at its prime. Stop when precision runs out. For each output vector modulo 7 enumerate the sign choices satisfying (1). Use the rows of the actual output matrix as homogeneous linear forms and remove the open regions where the construction succeeds. An output row that vanishes modulo 7 imposes no sign condition. When a boundary form takes values $u,v$ of opposite signs at adjacent vertices $a,b$, use the primitive direction of $|v|a+|u|b$ for the intersection.

Under every required move, the image of each remaining directional region must intersect some successor region in a set with nonempty interior. The program checks a necessary condition. Each inward normal on either side must have positive dot product with at least one vertex on the other side. If $T$ is the numerator matrix of the move, both vertices and inward normals can be transformed by $T$ since $T$ is a positive multiple of an isometry. All actual candidate output roots are odd and therefore nonzero. In finitely many sieve rounds we may keep the modular labels fixed and perturb the real direction slightly to avoid finitely many cutting boundaries and their preimages without changing any actual signs. Thus restricting to regions with nonempty interior loses no genuine counterexamples.

Five of the first nine graphs also use the interchange test from [Section 4 of the proof for residues 3 and 4](../08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md). For coprime denominators $p,q$, given a two-step integer numerator matrix $A_q G A_p$ with $G$ an allowed signed permutation, there are matrices for the opposite order satisfying
```math
A_q G A_p=G' A'_p A'_q.
```
The program checks this identity for every case in the matrix table. If the left side divided by $pq$ takes the actual vector to an integral vector, invertibility of $A'_p$ modulo $q$ ensures divisibility at the first step of the alternative path as well. Both paths can use the same normalized endpoint. Thus for every edge $X\to Y$ and every move at a different prime from $Y$, at least one surviving successor region $Z$ must also be reachable from $X$ by taking the other prime first and the original prime second. The program keeps all normalizing matrices tied for the minimum. It repeatedly deletes edges failing the test and regions left without a successor for any one move.

One level for constant 28 also requires that the two-step image of $X$ could intersect $Z$. If the reordered path to this region has a unique numerator matrix, the matrices for the two paths must agree as well. The program caches the position of a successor that passed the test. It reuses that position only when the corresponding adjacency list has unchanged length, the target survives and the current interchange conditions still hold. Since adjacency lists change only by order-preserving deletion, the earlier two-step intersection test remains valid.

### 4. A check modulo 11 for the two remaining deficit classes

For $h\equiv23,38\pmod{45}$ choose $m,c$ from the following table and again use $n=(56h+c)/s$. Every row has $t=1$. In particular $-n$ is a nonzero square modulo both 7 and 11 in every row.

| $h\bmod11$ | $m$ | $c$ | $n$ | Required move denominators | Extra sign-test denominator |
|---|:---:|---:|---|---|---:|
| 0, 1, 2, 4, 7 | 111 | 83 | $56h+83$ | 5, 7, 11 | 3 |
| 3, 5, 9 | 112 | 132 | $28h+66$ | 3, 7, 11 | 5 |
| 8 | 112 | 12 | $28h+6$ | 3, 7, 11 | 5 |
| 6, 10 | 112 | 164 | $28h+82$ | 5, 7, 11 | 3 |

**Counting the 219 three-term classes.** The $111$ rows of Section 1 cover $`h\bmod15\in\{2,3,5,6,11,14\}`$ and $h\bmod45=8$, a total of $6\cdot3+1=19$ classes modulo 45. The first row above adds five residues modulo 11 for each of 23 and 38. Since 45 and 11 are coprime, this gives $19\cdot11+2\cdot5=219$ classes modulo 495. All deficits requiring separate verification in Section 5 also admit solutions with at most three terms.

In the first and fourth rows $3\parallel n$ and $-n$ is a nonzero square modulo 5. We can also merge two states joined by a move of denominator 3. Since $x\bmod3$ is nonzero and isotropic, it is collinear with some $a=(1,\pm1,\pm1)$. Write $P=3I-2aa^{\mathsf T}$. Then $Px/3$ is a primitive representation of the same norm, still collinear with $a$ modulo 3. It cannot vanish modulo 3 since $9\nmid n$. This reflection is an involution. Normalize $x$ and $Px/3$ separately by the signed permutations above and take the lesser in the order $(r,e,v)$. When selecting the partner state, transform the real direction as well. Separate the two states again only for the final cycle check.

In the second and third rows $5\mid n$ and $n\equiv2\pmod3$. By primitivity, $x$ modulo 5 is a nonzero isotropic vector, so one move of denominator 5 is available. Even if $25\mid n$, the resulting vector can be used to test (1). We are only testing a construction here and the output need not be primitive. The program determines availability from the modular labels and tests the original direction and the one obtained with the extra denominator.

#### Recording both moves modulo 11 in 66 bits

Take all signed permutations of $(3,\pm1,\pm1)$ and identify overall negatives to obtain 12 vectors $a_i$. Their lines modulo 11 are distinct and exhaust the isotropic lines. The reflection has numerator matrix $P_i=11I-2a_i a_i^{\mathsf T}$ satisfying $P_i^2=121 I$ and preserves the parity of each coordinate. It applies to $x$ exactly when $a_i\cdot x\equiv0\pmod{11}$.

Since $-n$ is a nonzero square modulo 11 and the determinant of the plane $x^\perp$ has square class $1/n$, the plane contains exactly two isotropic lines. Conversely, any two distinct isotropic lines are nonorthogonal, so they span a nondegenerate plane whose orthogonal complement is a line. Thus we need distinguish only $\binom{12}2=66$ pairs. For every directional region $X$ use 66 bits to record the set $M_X$ of still possible pairs of lines. Initially keep them all.

**First update.** For each required move of denominator 3 or 5 on the modular labels and every move of denominator 7, enumerate the successors $Y$ compatible with the directional region. The numerator matrix $T$ of the actual transformation is invertible modulo 11 and preserves orthogonality, so it induces a permutation $\pi_T$ of the 12 lines. The set $M_X$ must lie in the union of the preimages of the allowed sets of these successors. Update separately for each required move by
```math
M_X\ \gets\ M_X\cap\bigcup_{Y,T}\pi_T^{-1}(M_Y).
```
When pairing states, $T$ also includes the reflection matrix taking the state to its paired representative and still has the required properties.

**Second update.** For each line $i$ try $P_i/11$. All other modular labels are determined directly. For a given successor let $G$ be the numerator matrix of the signed permutation and any pairing transformation used in normalization. The original direction remains available after reflection, since reflecting twice gives the identity. Thus the successor's allowed set must contain a pair including the line $Ga_i\bmod11$. If this fails for every successor that could meet the image of $X$ in a set with nonempty interior, delete from $M_X$ all pairs containing $i$.

Repeat both updates until stable. For any genuine counterexample the actual pair of lines always survives. A modular label can be deleted if none of its regions admits any pair. When lifting, we may forget the previous directions and pairs of lines and keep only the modular labels. The final graph still uses just the three ordinary modular labels. This section uses no two-step interchange test.

### 5. Checking directed cycles

The final graph uses only modular labels. In the cases of Section 1 take $p=5$ when $9\mid n$ and $p=3$ otherwise. For the table in Section 4 take $p=5$ in rows one and four, and $p=3$ in rows two and three. Use the reflections of denominator $p$ with numerator matrices
```math
B=pI-2aa^{\mathsf T}.
```
For 3 take $a$ from $(1,\pm1,\pm1)$, and for 5 take cyclic permutations of $(0,1,\pm2)$. The program checks at each state that exactly two choices of $a$ are perpendicular to the corresponding projective vector. Specify one of them initially. After each move choose the other direction by excluding the image of the previous direction under the normalizing permutation. We can switch to reflections here because every primitive representation of the same norm must occur in the final graph.

In every row below each directed state has exactly one successor under (2). The state counts are taken before specifying the forward direction. The paired states of Section 4 have been separated again at this point. The first nine rows correspond to Section 1 and the last four to Section 4.

| $m$ | $c$ | $t$ | Final $(D,F,R)$ | States | Candidate norms | Largest candidate norm |
|:---:|---:|---:|---|---:|---:|---:|
| 112 | 28 | 1 | $(729,25,7)$ | 1130 | 34 | 581861 |
| 111 | 19 | 1 | $(2187,5,49)$ | 6525 | 222 | 4063169 |
| 111 | 83 | 1 | $(729,5,7)$ | 439 | 36 | 20051 |
| 111 | 83 | 3 | $(3,625,7)$ | 66 | 18 | 3414 |
| 112 | $-4$ | 1 | $(243,25,7)$ | 2265 | 68 | 53066 |
| 112 | 68 | 1 | $(243,25,7)$ | 1203 | 50 | 29354 |
| 112 | 76 | 1 | $(243,25,7)$ | 1996 | 59 | 45611 |
| 111 | 115 | 1 | $(243,25,7)$ | 781 | 56 | 42971 |
| 112 | 164 | 1 | $(729,25,7)$ | 3229 | 101 | 589706 |
| 111 | 83 | 1 | $(3,3125,49)$ | 1073 | 63 | 114054 |
| 112 | 132 | 1 | $(729,5,49)$ | 3694 | 70 | 229235 |
| 112 | 12 | 1 | $(729,5,49)$ | 6369 | 95 | 88490 |
| 112 | 164 | 1 | $(3,3125,49)$ | 6832 | 165 | 370086 |

Write $U/p^l$ for the matrix of a cycle of length $l$. The program checks $\operatorname{tr} U\not\equiv0\pmod p$ for every cycle. If the matrix had finite order its trace would be a rational sum of roots of unity, hence an integer, a contradiction. Thus the three-dimensional orthogonal matrix has a unique real eigenaxis and its other two eigenvalues are not roots of unity. Only finitely many integer vectors have a given norm. Repeated traversal of the cycle must therefore give a repetition, so its initial vector can only lie on that real axis.

The program solves $(U-\operatorname{sgn}(\det U)p^l I)w=0$ for a primitive integer axis vector, propagates it back through predecessors and checks $G B w=\pm p w'$ on every edge, where $G$ is the normalizing permutation for that step. By primitivity the actual representation must have norm $|w|^2$ for one of these vectors. Substituting
```math
h=\frac{s t^2 |w|^2-c}{56}
```
into the row conditions leaves 85 deficits to check for the first nine graphs and $23,38,83,173,428,743,1868,6683$ for the last four. There are 93 in total, the largest being 21058. For both residues the program finds at most three nonnegative numerators and verifies the original floor formula term by term. Zero numerators may be deleted. For example, for $h=21058$ take $(1,99,538)$ for residue 1 and $(5,221,501)$ for residue 6. This rules out every candidate counterexample.

### Reproducing the four-term construction

[Three-square directional sieve](../../../lab/native/joint/d716four.cpp) · [Sieve for pairs of lines modulo 11](../../../lab/native/joint/d716four.lines.cpp) · [Row selection, cycles and remaining finite cases](../../../lab/native/joint/d716four.py)

Run the commands in [lab/native/joint](../../../lab/native/joint). The headers [cones.hpp](../../../lab/native/joint/cones.hpp) and [direction.hpp](../../../lab/native/joint/direction.hpp) in the same directory are also required. Use Python 3.9 or later and g++ with signed and unsigned 128-bit integer support. Keep assertions enabled.

~~~powershell
python -B -X utf8 d716four.py
~~~

The program compiles the single-threaded C++17 sources in a temporary directory. The Python variables `tests` and `remaining` specify the computation order for each row. The symbol `1` denotes the initial level, and 3, 5 and 7 lift the corresponding label by one digit. The symbol `a` checks directional compatibility, `n` adds the interchange test and `s` strengthens the two-step matrix and direction checks further. At each level the sieve of Section 1 first removes successful directions and checks adjacency of modular labels. In Section 4, `n` jointly tests directions and pairs of lines, while `t` checks only adjacency of modular labels. Clipping uses signed 128-bit integers with range checks. The program verifies that compressed direction coordinates have absolute value less than $10^9$ and dot products have absolute value less than $3\cdot10^{18}$. The cycle and remaining solution checks use Python's arbitrary-precision integers.

For each graph the verification output should include one line beginning with `fails 0 norms`. The final summary should be `checked 93 21058`.

## Part two adding 192 classes with three terms

To check a nonnegative deficit, first consult the table below. If $h$ satisfies both conditions in any row, neither part's three-term row selection covers it. Otherwise use a row with multiplicity pattern $111$ from Section 1 or 4 of Part I or Section 1 of this part.

| $h\bmod45$ | Simultaneous condition on $h\bmod11$ | Classes |
|---|---|---:|
| 0, 15, 23, 30, 38 | 3, 5, 6, 8, 9, 10 | 30 |
| 10, 13, 16, 25, 28, 31, 40, 43 | 0, 4, 6, 7, 9, 10 | 48 |
| 12, 42 | 6, 9, 10 | 6 |

The rows are disjoint and account for $5\cdot6+8\cdot6+2\cdot3=84$ classes.

**An example in class 10 modulo 495.** The deficit $h=495t+10$ satisfies both conditions in the second row. Part I gives four terms, and the three-term rows of this part do not cover it. Taking $t=2021$ gives $`h=1\,000\,405`$, the least deficit in this class above one million. Both residues admit three terms, as one can verify directly from the opening formula.

| Residue $j$ | Three numerators | $a$ | Baseline $7\binom a2+aj$ | Sum of the three floored pairwise products |
|---|---|---:|---:|---|
| 1 | 5, 1,399, 3,476 | 697 | 1,698,589 | $999+2482+694703=698184$ |
| 6 | 8, 648, 3,690 | 620 | 1,346,950 | $740+4217+341588=346545$ |

Subtracting the last column from the preceding one gives $`1\,000\,405`$ in both rows. This shows that deficits outside the row selection table can still admit three-term solutions. To prove this for the entire residue class one must still handle the remaining cases [between the verified range and the range of sufficiently large deficits](effective-three-term-threshold.md).

### 1. Selecting three-square targets

Use pattern $111$ throughout. Specialize (1) from Section 1 of Part I to three terms, retaining the modular labels, directional clipping and two-step interchange test from Sections 2 and 3 of Part I. For a specified $c$ take the total norm $N=56h+c$. Let $\delta=1$ for $j=1$ and $\delta=-1$ for $j=6$. Once we have a vector $u$ with odd coordinates satisfying
```math
|u|^2=N,\qquad s_i=4\delta|u_i|\bmod7,\qquad
\sum_i s_i\equiv1\pmod7,\quad
123-8\sum_{i \lt k}(s_i s_k\bmod7)=c,
```
take $b_i=(7+|u_i|)/2$. Test these residue conditions on the absolute values of the actual roots. Below we call a prime $p$ split if $-N$ is a nonzero square modulo $p$. Dividing out a square factor coprime to $p$ first leaves the splitting condition unchanged.

Each count of new classes in the table excludes the 219 classes already covered by three terms in Part I and all classes in earlier rows of this table. Unless otherwise indicated, start with a primitive three-square representation of norm $N$.

| $h\bmod45$ | $h\bmod11$ | $c$ | Method | New classes |
|---|---|---:|---|---:|
| 4, 7, 19, 22, 34, 37 | Any | 27 | 3, 5 and 7 split | 66 |
| 27 | Any | 27 | Divide out 9 first | 11 |
| 1 | Any | 115 | Divide out 9 first | 11 |
| 9, 24, 39 | Any | 35 | Seven cases according to $N/7\bmod7$ | 33 |
| 12, 42 | 1, 2, 3, 5, 8 | 27 | $3\parallel N$ and 5, 7, 11 split | 10 |
| 10, 13, 16, 25, 28, 31, 40, 43 | 1, 2, 3, 5, 8 | 27 | 3, 7 and 11 split | 40 |
| 0, 12, 15, 30, 42 | 0, 1, 2, 4, 7 | 83 | 3, 7 and 11 split | 21 |

The seven rows add $66+11+11+33+10+40+21=192$ classes. Section 2 proves the seven cases of the fourth row.

In rows two and three, $9\mid N$ and the moves of denominator 5 and 7 are available. Starting from a primitive representation $x$ of $N/9$, test the target using $3x$ and the four images $Bx$ under the numerator matrices of denominator 3. The fifth row uses the pairing modulo 3 and the sieve for pairs of lines modulo 11 from Section 4 of Part I. The last two rows omit the label modulo 5 and need no extra move of denominator 5. There are then two required moves at each of 3 and 7, and we still use 66 bits to record the two isotropic lines modulo 11 perpendicular to the vector.

### 2. Seven cases for $h\equiv9\bmod15$

Take $c=35$, so $N=7(8h+5)$ and the moves of denominator 3 and 5 are available. Set $b=(8h+5)\bmod7$.

**$b\ne0$.** Start with a primitive vector $x$ and write $r=\delta x\bmod7$. This vector is nonzero and isotropic. The eight matrices $B$ of denominator 7 from Section 2 of Part I all have rank one modulo 7, and their row spaces give precisely the eight isotropic lines modulo 7. Since the only isotropic line in $r^\perp$ is $\langle r\rangle$, exactly one $B$ satisfies $Br\equiv0\bmod7$. This can be checked directly by enumerating the 48 nonzero vectors $r$.

Put $y=Bx/7$. It is still primitive, at 7 because $49\nmid N$. The key observation is that **$r$ and $b$ uniquely determine $\delta y\bmod7$**. Take any lift $w$ satisfying
```math
w\equiv r\pmod7,\qquad |w|^2\equiv 7b\pmod{49}.
```
This requires adding just one digit to a unit coordinate of $r$. If $w'=w+7v$ is another lift then $2r\cdot v\equiv0\bmod7$. Every row of $B$ is a multiple of $r$ modulo 7, so $Bv\equiv0\bmod7$. Thus $Bw/7\bmod7$ is independent of the lift. Taking $w'=\delta x$ proves the claim.

We can therefore add the unique move of denominator 7 at each state without enumerating 49 lifts. The program uses this move to test the construction, check for required successors and interchange steps at distinct primes. Moves of denominator 3 or 5 preserve $N\bmod49$, so the same $b$ applies throughout.

**$b=0$.** Now $49\mid N$. First take a primitive representation $|x|^2=N/49$ and record $\delta x$ modulo 7. It suffices to enumerate all nonzero vectors there. Check adjacent states using the moves of denominator 3 and 5. For the sign tests take $u=Bx$ in turn for the eight numerator matrices of denominator 7. Then $|u|^2=N$ and all coordinates remain odd. The test vector $u$ need not be primitive.

### 3. Finite verification

In the table $D,F,R$ are the final moduli of the three labels, with a dash for an omitted label. States are counted before a direction is specified. Norms are squared norms of the primitive starting vectors. Use $p=5$ for the cycle check in the three rows that divide out 9 or use pairing modulo 3, and $p=3$ in all other rows.

| $c$ | Case | $(D,F,R)$ | States | Candidate norms | Largest candidate norm |
|---:|---|---|---:|---:|---:|
| 27 | 3, 5 and 7 split | $(2187,5,7)$ | 578 | 44 | 218819 |
| 27 | Divide out 9 | $(-,3125,7)$ | 57 | 16 | 34291 |
| 115 | Divide out 9 | $(-,3125,7)$ | 151 | 31 | 81906 |
| 35 | $b=0$ | $(2187,5,7)$ | 28 | 8 | 131 |
| 35 | $b=1$ | $(6561,5,7)$ | 2215 | 72 | 302736371 |
| 35 | $b=2$ | $(2187,5,7)$ | 1167 | 46 | 1063601 |
| 35 | $b=3$ | $(2187,5,7)$ | 885 | 37 | 13372331 |
| 35 | $b=4$ | $(2187,5,7)$ | 850 | 37 | 452921 |
| 35 | $b=5$ | $(2187,25,7)$ | 1694 | 61 | 20117531 |
| 35 | $b=6$ | $(2187,5,7)$ | 205 | 16 | 23219 |
| 27 | 5, 7 and 11 split, pairing modulo 3 | $(3,3125,49)$ | 1033 | 59 | 127014 |
| 27 | 3, 7 and 11 split | $(2187,-,49)$ | 1334 | 84 | 685907 |
| 83 | 3, 7 and 11 split | $(2187,-,49)$ | 1383 | 82 | 328697 |

Each of the two $p$ moves at a state has a unique successor. A path without immediate backtracking must eventually cycle in the finite state space. On every cycle the product of the integer numerator matrices has nonzero trace modulo $p$. The corresponding orthogonal matrix has nonintegral trace and hence infinite order. The orbit of an integer vector of fixed norm is finite, so the vector must lie on the real eigenaxis. Find the primitive axis vector as in Section 5 of Part I, propagate it backwards and verify every edge. Multiply the candidate norm by $1,9,49$ as appropriate to recover $N$, and check that $(N-c)/56$ is a nonnegative integer satisfying the row conditions.

The 13 new graphs leave 30 distinct deficits to check, the largest being 3907. For each deficit and both residues the program finds at most three numerators directly and verifies them with the original floor formula. Delete any zero numerators.

### Reproducing the additional three-term construction

[Main sieve](../../../lab/native/joint/d716four.cpp) · [Sieve modulo 11](../../../lab/native/joint/d716four.lines.cpp) · [Row selection and cycle checks](../../../lab/native/joint/d716three.py) · [Shared functions for cycles and remaining solutions](../../../lab/native/joint/d716four.py)

Run the commands in [lab/native/joint](../../../lab/native/joint). The two parts share the two C++ sources listed above and the headers [cones.hpp](../../../lab/native/joint/cones.hpp) and [direction.hpp](../../../lab/native/joint/direction.hpp). Use the same compiler, Python version and assertion settings as in Part I.

~~~powershell
python -B -X utf8 d716three.py
~~~

The program checks the conditions modulo $3465=7\cdot495$, then confirms that coverage depends only on the residue modulo 495. The output should include a line `covered 411`, 13 lines beginning with `fails 0 norms` and a final line `checked 30 3907`. The program at the end of Part I independently reproduces the constructions for the first 219 classes.
