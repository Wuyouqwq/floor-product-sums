# Four terms and a three-term criterion for residues 2 and 5 on the square-root-of-7 lattice

**Four-term bound.** For every integer $h\ge-1$ and each of the residues $j=2,5$ there are at most four positive integer numerators $b_i$, taking at most three distinct values, such that
```math
 W=\sum_i b_i=7v+j,\qquad
 7\binom v2+vj-\sum_{i \lt k}\left\lfloor b_i b_k/7\right\rfloor=h .
```
For $h=-1$ take $(3,3,3)$ and $(4,4,4)$, respectively. Deleting a numerator 7 leaves the residue and the deficit unchanged.

By the [slack theorem](../../02-counts-and-inverse-questions/recurring-counts.md), if the parameters give the minimum sum for a target, we may complete the vector with copies of the main term. Thus for either residue, if the minimum number of exceptions is four, we can choose an exact optimizer with at least two of the four exceptional entries equal. Including the main term, this optimizer has at most four distinct positive values.

**Range of the three-term construction.** For $h\ge0$ the three-term criteria of the three parts together cover **275 classes** modulo 495 for both residues. In the remaining 220 classes [three terms are known to suffice](effective-three-term-threshold.md) for $h\le10^6$ and for all sufficiently large $h$. It remains open whether three terms suffice for every intervening deficit still uncovered.

**Selecting a row.** Section 1 of Part III gives the full four-term table and the three-term criterion. For four terms start modulo 15. For 12 classes use Section 1 of Part I directly. For residues 2, 8 and 11 consult the full table modulo 165, where the constant 75 of Part II handles five classes. When testing for three terms, also include all ten residues modulo 55 given in Part II.

For example, for $h=9$ Section 1 of Part I selects $c=124$ and pattern $112$. Part II instead allows $c=75$ and pattern $111$. For the two residues take $(7,10,13)$ and $(4,7,15)$, respectively. Removing the numerator 7 leaves just two terms in each case.

Sections and equations are numbered separately in each part. Unless specified otherwise, references to them are local to the current part.

## Part one covering 267 classes modulo 315 with four terms

Let $h\ge0$ and write $H_7(7v+j)=7\binom v2+vj$. We seek $W\equiv j\pmod7$ and $H_7(W)-\sum_{i<k}\lfloor b_i b_k/7\rfloor=h$. Any one of the following three conditions allows us to use the row selection table in this part.

- $`h\bmod15\notin\{2,8,11\}`$.
- $`h\bmod105\in\{23,26,47\}`$.
- $h\equiv2\pmod{45}$.

The first condition gives $12\cdot21=252$ classes modulo 315, and the second adds $3\cdot3=9$ classes. Of the 7 classes in the third condition, $h\equiv47\pmod{315}$ already occurs in the second. This gives $252+9+7-1=267$ classes in all. The full table in Section 1 of Part III covers the remaining 48 classes.

Three terms suffice directly when $`h\bmod15\in\{0,1,4,7,12,13\}`$ or $h\equiv2\pmod{45}$, giving $6\cdot3+1=19$ classes modulo 45.

### 1. A common table for both residues

Use only $m=111,112$ for the multiplicity triples $(1,1,1)$ and $(1,1,2)$, respectively. Take a vector $u$ with three odd coordinates. Include $(7+|u_i|)/2$ exactly $m_i$ times and expand $4|u_i|\bmod7$ with the same multiplicities to obtain $r_a$. Splitting each product into its quotient and remainder gives the equivalent conditions
```math
 \sum_a r_a\equiv j\pmod7,\quad
 \sum_i m_i u_i^2=56h+c,\quad
 c=49\sum_i m_i-40-8\sum_{a \lt b}(r_ar_b\bmod7).                 \tag{1}
```
The constant $40=4j(7-j)$ is the same for both residues. Take $\epsilon=1$ for residue 2 and $\epsilon=-1$ for residue 5. The program checks that the sum of the $\epsilon r_a$ is $2\bmod7$. Changing both signs preserves each pairwise product.

| $m$ | $c$ | Range | Scale factor $s$ |
|---|---:|---|---|
|111|3|$`h\bmod15\in\{1,13\}`$|1|
|111|27|$`h\bmod15\in\{4,7\}`$|1|
|111|59|$`h\bmod15\in\{0,12\}`$|1|
|112|76|$h\bmod15=6$|1|
|112|108|$`h\bmod15\in\{5,14\}`$|1|
|112|124|$`h\bmod15\in\{3,9\}`$|1|
|112|$-28$|$h\bmod15=10$|See below|
|112|$-84$|$`h\bmod105\in\{26,47\}`$|7|
|112|84|$h\bmod105=23$|7|
|111|59|$h\bmod45=2$|3|

Put $a=1$ for $111$ and $a=2$ for $112$, and let $N=(56h+c)/a$. If $c=-28$ then $N=14(2h-1)$. In this row take $s=7$ if $49\mid N$ and $s=1$ otherwise. The last row overlaps the row with $c=-84$. The computation gives priority to $c=-84$. To retain the three-term result, Section 4 checks this overlap separately.

Write $n=N/s^2$. All values of $n$ in the table are positive integers satisfying $`n\bmod5\in\{1,4\}`$. Except when $s=3$ they also satisfy $n\equiv2\bmod3$. The first three rows, the next three rows and the last row all give $`n\bmod7\in\{3,5,6\}`$. These claims follow by direct reduction modulo the indicated moduli.

Take $x=(X,Y,Z)$ satisfying $Q(x)=X^2+Y^2+Z^2=n$ and $\gcd(X,Y,Z)=1$. Such a primitive representation follows from the three-square theorem and the reduction to primitive representations cited in [Section 3 of the proof for residue 0](../08-earlier-constructions-and-lemmas/root-7-residue-0-seven-terms.md). The parity patterns and corresponding outputs are as follows.

- For $111$ we have $n\equiv3\bmod8$, so all three roots are odd. Set $A=I$.
- For $112$ we have $n\equiv2\bmod4$. Take $X$ even and $Y,Z$ odd. Use $Ax=(X+Y,Y-X,Z)$, optionally interchanging $Y,Z$ first.

Both cases give $\sum m_i (Ax)_i^2=aQ(x)$. When $s=1$ test $u=Ax$ directly. When $s>1$ first map $x$ to an integer vector of norm $N$, then apply $A$.

### 2. Ramified primes and square factors

The [verification code](../../../lab/native/joint/d725four.cpp) gives three tables $\mathcal M_p$ of integer matrices for $p=3,5,7$. Each contains $p+1$ matrices $B$ satisfying $B^{\mathsf T}B=p^2I$ and having rank one modulo $p$. All three tables preserve the required parity patterns of the preceding section. We discuss three special cases, in particular the six cases of the row $c=-28$ where $7$ divides the norm exactly once.

#### 1. $7\parallel N$

Here $s=1$. Write $b=N/7\bmod7$ and $r=\epsilon x\bmod7$. By primitivity of $x$ we have $r\ne0$ and $Q(r)=0\bmod7$. Exactly one $B\in\mathcal M_7$ satisfies $Br=0\bmod7$. This can be checked on each of the 48 nonzero isotropic residue vectors. After moving to $Bx/7$, **the new vector modulo 7 is uniquely determined by $r,b$**.

Indeed, substituting $\epsilon x=r+7w$ in the norm gives
```math
  2r\cdot w\equiv b-Q(r)/7\pmod7.
```
The row space of $B$ modulo 7 is the line spanned by $r$. Since $BB^{\mathsf T}=49I$, every row is isotropic, and each is also orthogonal to $r$. A totally isotropic subspace of a nondegenerate three-dimensional quadratic space has dimension at most one, so all rows are multiples of $r$. Thus the expression
```math
 \epsilon Bx/7\equiv Br/7+Bw\pmod7
```
is independent of the choice of $w$ satisfying the dot product condition above. In the computation we solve for just one unknown at the first nonzero coordinate of $r$. The new vector remains nonzero modulo 7 since $49\nmid N$.

#### 2. $49\mid N$ and $s=7$

Start with a primitive representation $x$ of $n=N/49$ and try $u=ABx$ for every $B\in\mathcal M_7$. All eight outputs are valid without first checking $7\mid Bx$. The graph uses only moves of denominator 3 or 5. Record $r=\epsilon x\bmod7$ and enumerate all nonzero vectors. Before applying the output map the vector modulo 7 is $Br\bmod7$.

#### 3. $s=3$

When $h\equiv2\bmod45$ we have $9\mid56h+59$. For a primitive representation of $n=(56h+59)/9$ try $u=3x$ and all $u=Bx$ with $B\in\mathcal M_3$. The graph uses only moves of denominator 5 or 7. Record $r=3\epsilon x\bmod7$. For the four extra outputs the vectors modulo 7 are $Br/3\bmod7$.

### 3. From a counterexample to a finite graph

Fix a row, $h$ and $\epsilon$. If every candidate for the row fails, then every primitive representation meeting the initial conditions and every such representation reachable from it must fail. We use the modular states and directional sieve of the [proof with six exceptional entries](../08-earlier-constructions-and-lemmas/root-7-residues-2-and-5-six-terms.md), testing both diagonals when interchanging steps.

#### Modular states

Take $D=3^\alpha,F=5^\beta$. In addition to $r$ as specified in the preceding section, record $`e=[x]_D,\ v=[x]_F`$. Here $[x]_{p^k}$ scales the first coordinate nonzero modulo $p$ to 1 and takes least nonnegative representatives modulo $p^k$. All rows with $s=1$ use $r=\epsilon x\bmod7$. When $s=3$ omit $e$. The real direction is given by $x$, independently of $\epsilon$.

Allow sign changes of all coordinates. Pattern $111$ allows arbitrary permutations and $112$ only interchange of the last two entries. Transform the three labels and the real direction simultaneously, taking the lexicographically least triple $(r,e,v)$ as representative. For modular checks alone choose any minimizing transformation. For direction comparisons and interchanging steps retain every signed permutation attaining the minimum.

Start with $(D,F)=(3,5)$. When $s\ne7$ require $Q(r)\equiv c/a\bmod7$ and $r\ne0$. When $e$ is present require $Q(e)\equiv2\bmod3$. For $v$ require $`Q(v)\bmod5\in\{1,4\}`$.

When $p\mid Bx$ we can move to $Bx/p$. Each prime in the graph has two available moves except that $7\parallel N$ in the preceding section gives a single move of denominator 7. The program checks this at each state. Such moves preserve primitivity by invertibility at other primes and by $p^2\nmid n$ at $p$.

Apart from the move of denominator 7 already determined exactly above, the possible images of a label $w$ modulo $p^k$ before renormalizing are contained in
```math
 Bw/p+i p^{k-1}z\bmod p^k,\qquad 0\le i \lt p,                 \tag{2}
```
where $z$ can be any nonzero column of $B$ modulo $p$. Since $B$ has rank one modulo $p$, the uncertainty in the highest digit lies along this line alone. At other primes apply $B/p$ as usual, omitting the denominator for projective labels if desired. Delete the current state if all possible successors for any available move have been deleted. Repeat to stability. When lifting by one digit add a digit to each of the two free projective coordinates. Require all available moves at that prime to lead to surviving states on reduction to the previous precision.

#### Real directions and interchanging two steps

Start with the eight octants at each state. As far as the recorded precision permits, try consecutive moves of denominator 3 followed by consecutive moves of denominator 5, testing each $A$ along the way. When $7\parallel N$ also try these paths from the unique neighbor of denominator 7. For $s=7$ start the paths at the eight vectors $Bx$. For $s=3$ try only paths of denominator 5 from the five candidate starting points. Backtracking steps for which the composite numerator matrix is already divisible by the current prime may be skipped. Write each candidate output as $u=Tx/b$ with $b>0$. Use the actual signs of $Tx$ to convert the known $\epsilon u\bmod7$ coordinatewise to $\epsilon |u|\bmod7$, then substitute in (1). Each successful sign pattern determines an open cone. Coordinates with residue zero require no sign check. Remove the successful regions from the current directional polygons. When a cutting plane $f=0$ crosses the edge between vertex rays $a,b$, take $|f(b)|a+|f(a)|b$ for the intersection and divide out the common factor.

Keep only directional regions with nonempty interior. Write $T/p$ for a move followed by normalization. If two regions can be connected, every inward face normal of the first region transformed by $T$ and of the second region must take a positive value on some vertex of the other region. The normals can also be transformed by $T$ since it differs from $T^{-\mathsf T}$ by a positive factor. First remove any edge failing this condition and require at least one surviving successor for every available move.

We also check reverse edges and both diagonals of each quadrilateral. Write $\mathcal G$ for the signed permutation group. For $p\ne q$ the matrix tables allow direct verification of
```math
 A_q G B_p=H B'_p A'_q,\qquad H,G\in\mathcal G
```
for every left-hand side, with the matrices on the right still in the corresponding lists. Transposing a listed matrix or multiplying it on the right by an allowed permutation also yields a listed matrix up to left multiplication by an allowed permutation. If the first two-step path is valid, the reordered path is valid as well. Since $B'_p$ is invertible modulo $q$ and $`H B'_p A'_q x`$ is divisible by $pq$, the first step $A'_q x/q$ must be integral, and divisibility for the second step follows. An intermediate normalization can be absorbed into the next matrix and the final permutation.

We thus impose the following necessary conditions on an edge $X\to Y$ of denominator $p$.

1. If its numerator matrix is $T$ there must be a reverse edge $Y\to X$ with numerator $T^{\mathsf T}$.
2. For every available move from $Y$ at a different prime $q$, the surviving graph must contain a completion of the square
   $`\displaystyle X\xrightarrow{T/p}Y\xrightarrow{V/q}Z,\qquad X\xrightarrow{U/q}Y'\xrightarrow{R/p}Z,\qquad VT=RU .`$
3. The image of $X$ under $VT$ and the region $Z$, and likewise the image of $Y$ under $UT^{\mathsf T}$ and the region $Y'$, must each pass the necessary intersection test above.

Remove invalid edges and delete a region if any available move has no remaining edge. Repeat until stable. Keeping all ties in the normalization ensures that the other path can reproduce the same endpoint representative and numerator matrix.

We may disregard boundaries in these checks. In the tree of transformations needed for any finite number of deletion rounds, all outputs used for sign tests are nonzero odd integers. With modular labels fixed, one sufficiently small perturbation of the real direction avoids all the finitely many clipping planes and their preimages at once without changing the signs. The matrix identities for reversal and interchange make the perturbation consistent along both paths, so no genuine counterexample can be deleted in finitely many rounds.

### 4. Final graphs and the remaining finite cases

The schedules below start with $(D,F)=(3,5)$. The symbol 1 denotes the initial sieve, 3 and 5 multiply the corresponding modulus by that prime and sieve again, and n runs another sieve at the current level using directional regions, reverse edges and two-step interchanges. Each lift starts only from states with surviving regions. The six rows labeled by $b$ use the first type of move in Section 2.

| $m$ | $c$ | Case | Schedule | Modular states | Distinct axis norms | Largest axis norm | Remaining values of $h$ |
|---|---:|---|---|---:|---:|---:|---:|
|111|$3$|Ordinary|`133n3n3n3n3`|1008|64|66611|12|
|111|$27$|Ordinary|`133n3n3n3n3`|1446|83|83681|11|
|111|$59$|Ordinary|`133n3n3n3n3`|308|27|20051|5|
|112|$76$|Ordinary|`133n3n3n3n3`|572|29|13214|2|
|112|$108$|Ordinary|`133n3n3n3n3`|608|32|14489|3|
|112|$124$|Ordinary|`133n3n3n3n3`|3176|100|589706|14|
|112|$-84$|$s=7$|`1n3n3n3n33`|212|9|146|4|
|112|$-28$|$b=1$|`13n3n3n3n3n3`|265|12|1372826|0|
|112|$-28$|$b=2$|`13n3n3n3n3n3`|365|14|105266|2|
|112|$-28$|$b=3$|`13n3n3n3n33`|483|20|1372826|1|
|112|$-28$|$b=4$|`13n3n3n3n33`|568|19|275786|1|
|112|$-28$|$b=5$|`13n3n3n3n3333`|1376|30|23389394|1|
|112|$-28$|$b=6$|`135n3n3n333`|3034|53|3953306|1|
|112|$-28$|$s=7$|`1n3n3n3n3n3`|31|7|146|1|
|111|$59$|$s=3$|`1n5n5n5n5`|35|11|654|2|
|112|$84$|$s=7$|`1n3n3n3n33`|341|23|6074|7|

In every final graph use only $p=3$ except for $s=3$, when we use $p=5$. We can switch to the numerator matrices
```math
 B=pI-2tt^{\mathsf T},\qquad t^{\mathsf T}t=p,\qquad t\cdot x\equiv0\pmod p .
```
For $p=3$ enumerate $(1,\pm1,\pm1)$, and for $p=5$ enumerate cyclic permutations of $(1,\pm2,0)$. Each list gives $p+1$ distinct isotropic lines modulo $p$. Exactly two are orthogonal to the recorded vector. These reflections also preserve the norm, parity and primitivity. For a genuine counterexample the representation reached by such a reflection must also occur among the surviving states.

Pair a modular state with one of these two lines to form a directed vertex. Enumerate successors by (2), now choosing a fixed minimizing normalization $G$. Exclude the line through $Gt$ modulo $p$ and continue along the other one. The code checks that every directed vertex has a unique successor, so every orbit eventually cycles.

For a cycle of length $k$ write the composite orthogonal transformation as $R/p^k$. For each cycle check $\operatorname{tr}R\not\equiv0\bmod p$. Since the trace of the orthogonal transformation is rational and nonintegral, it cannot have finite order. Otherwise its trace would be a sum of roots of unity and hence an algebraic integer. The eigenvalues of a three-dimensional orthogonal matrix then give a unique real eigenaxis and two eigenvalues that are not roots of unity. Only finitely many integer vectors have the same norm. The actual vector must repeat under indefinite traversal of the cycle and hence lie on this axis.

The program solves
```math
 (R-\operatorname{sgn}(\det R)p^k I)w=0
```
for a primitive vector and propagates it back through all predecessors. It checks $GBw=\pm p w'$ for every directed edge. By primitivity of the actual vector, $n$ must be the corresponding $Q(w)$.

Substitute $h=(a s^2 n-c)/56$, keeping only nonnegative integers and checking the row conditions. With integrality alone the row $s=3$ gives $2,20,92$. Intersecting with $h\equiv2\bmod45$ leaves $2,92$, so the overlap in the row selection has also been checked. Including $h=-1$ gives 68 deficits to handle directly, the largest being 10628.

For each of $j=2,5$ seek three nonnegative numerators $a,b,z$. First try $a,b$. Determine the third residue by $z\equiv j-a-b\bmod7$ and then use
```math
 (2z-7)^2=56h+107-8\big((ab\bmod7)+(az\bmod7)+(bz\bmod7)\big)
 -(2a-7)^2-(2b-7)^2
```
to recover $z$. Finally substitute into the original floor formula. Omit zero numerators. Both residues pass every check. For the largest deficit one can take $(1,179,347)$ and $(45,387)$, respectively.

### Reproducing the row selection and finite checks of Part I

[Directional regions and interchanging steps](../../../lab/native/joint/d725four.cpp) · [Row selection, cycles and remaining finite cases](../../../lab/native/joint/d725four.py)

Run the commands in [lab/native/joint](../../../lab/native/joint) with [cones.hpp](../../../lab/native/joint/cones.hpp) in the same directory. Use Python 3.9 or later and g++ with signed 128-bit integer support. Keep assertions enabled.

~~~powershell
python -B -X utf8 d725four.py
~~~

The script compiles in a temporary directory and checks the 16 rows in order. Each row should report `fails 0` and the last line should read `done 68 10628`. Clipping intersections and cross products use signed 128-bit intermediate values. After reduction, intersection coordinates have absolute value less than $10^{11}$, and general dot products have absolute value less than $2^{60}$. For intersection tests on directional regions the program checks each component of coordinates, normals and their images for absolute value less than $10^9$. Three-term dot products then fit in signed 64-bit integers. The cycles and final substitutions use Python's arbitrary-precision integers.

## Part two three terms from the constant 75

If $h\ge0$ and
```math
h\bmod55\in\{1,4,9,19,21,26,31,34,41,54\},
```
then both residues admit three positive integer numerators. The full four-term table in Section 1 of Part III uses only the five classes $`h\bmod165\in\{26,41,56,86,131\}`$ from this set. We give an independent proof for all ten residues modulo 55, with no additional conditions modulo 3 or 7.

### 1. Norms and signs

Write $N=56h+75$. The conditions above are precisely $`h\bmod5\in\{1,4\}`$ and $`h\bmod11\in\{1,4,8,9,10\}`$, so
```math
N\equiv3\pmod8,\quad
N\bmod5\in\{1,4\},\quad N\equiv5\pmod7,\quad
N\bmod11\in\{2,6,7,8,10\}.
```
Thus $-N$ is a nonzero square modulo each of 5, 7 and 11.

Start with a primitive three-square representation $X^{\mathsf T}X=N$. All three roots must be odd. Existence follows directly from [Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html) and the following argument for primitivity. First represent the squarefree part, which is still 3 modulo 8. Restore one square of an odd prime $\ell$ at a time. By the four-square theorem write $\ell=a^2+w^{\mathsf T}w$ with $a\ne0$. Let $Sv=w\times v$. Then $T=\ell I+2aS+2S^2$ satisfies $T^{\mathsf T}T=\ell^2 I$ and $\operatorname{tr}T=4a^2-\ell\not\equiv0\bmod\ell$. The signed permutations of a primitive vector span the whole space modulo $\ell$, since subtracting the vector obtained by changing the sign of a nonzero coordinate isolates that coordinate. Thus we can first take a signed permutation and then multiply by $T$ so the result is nonzero modulo $\ell$. At all other primes $T$ is invertible, so the representation is still primitive.

Let $\epsilon=1$ for $j=2$ and $\epsilon=-1$ for $j=5$. Take $b_i=(7+|X_i|)/2$. It suffices to have
```math
\{\epsilon b_i\bmod7\}_{i=1}^3=\{0,3,6\}
```
since the sum of the numerators then has the required residue and the residues of the three pairwise products sum to 4. Write $\sum b_i=7m+j$. Completing the square gives the identity
```math
56\left(7\binom m2+mj-\sum_{i \lt k}\lfloor b_i b_k/7\rfloor\right)
=\sum_i(2b_i-7)^2-147+4j(7-j)+8\sum_{i \lt k}(b_ib_k\bmod7)
```
and hence the deficit $h$.

### 2. Three labels for the starting vector

Use $F=5,25,125$ in order of increasing precision. For fixed $N$ choose units $\alpha,\beta,\gamma$ satisfying
```math
\alpha^2 N\equiv6\pmod {49},\quad \alpha\equiv2\pmod7,\qquad
\beta^2 N\equiv4\pmod {125},\qquad
\gamma^2 N\equiv10\pmod {11}.
```
The nonzero square conditions above guarantee these choices. In particular $2^2N\equiv6\bmod7$, and each nonzero square root lifts one digit at a time since the derivative is a unit. Record
```math
v=\epsilon\alpha X\bmod49,\qquad w=\beta X\bmod F,\qquad l=\gamma X\bmod11.
```
Always use the actual vector $X$ for the real direction. If the sign of root $i$ after a transformation is $\sigma_i$, the corresponding numerator residue satisfies $\epsilon b_i\equiv2\sigma_i v_i\bmod7$.

Allow simultaneous signed permutations of all labels and the real direction. Also allow independent multiplication of $w,l$ by $-1$. Represent each entry by an integer of least absolute value. For each choice of auxiliary signs make the first nonzero entry of $(v_i,w_i,l_i)$ positive in each coordinate, then sort the three triples lexicographically. Of the four choices take the lexicographically least $(v,w,l)$ to obtain the normalized state. At the first level enumerate and normalize all vectors of the three prescribed norms. When lifting a prime-power modulus $p^a$ add an arbitrary digit to two coordinates, then use the norm condition to determine the new digit of a unit coordinate uniquely.

For $p=5,7,11$ use the following vectors $t$. The numerator matrix of the reflection is $`B=pI-(2p/\|t\|^2)tt^{\mathsf T}`$.

- For $p=5$ take the cyclic permutations of $(0,1,\pm2)$.
- For $p=7$ take $(1,\pm2,\pm3)$ and $(1,\pm3,\pm2)$.
- For $p=11$ multiply any one coordinate of $(1,\pm1,\pm1)$ by 3.

Each list gives $p+1$ integer matrices satisfying $B^2=p^2 I$ and $B^{\mathsf T}=B$. Move to $BX/p$ only when $BX\equiv0\bmod p$. There are exactly two available directions for each denominator. The new representation remains primitive since $p\nmid N$ and the matrix is invertible at all other primes. The label $u$ modulo $p^a$ changes to one of the vectors
```math
Bu/p+i p^{a-1}t\bmod p^a,\qquad 0\le i \lt p .
```
Indeed, the image of $B$ modulo $p$ is the line spanned by $t$. Apply $B/p$ directly to the other two labels.

### 3. A finite graph of directions

If the three-term construction fails for fixed $N,\epsilon$, it fails at every reachable primitive representation. The program applies this necessary condition to eliminate states level by level.

For $F=5,25$ start from the eight octants. Try zero or one step of denominator 11, followed by at most $\log_5 F$ steps of denominator 5 and then zero or one step of denominator 7. Immediate backtracking may be skipped. The precision of the labels suffices to determine divisibility at every step and the output vector modulo 7. Remove the sign regions giving $`\{0,3,6\}`$ one at a time. A coordinate of residue zero requires no sign test. Record the remaining real directions as convex polygons bounded by integer rays. For rays $a,b$ on opposite sides of a plane with values $u,v$ under its defining form, use the ray $|v|a+|u|b$ for the intersection and divide out the common factor.

If a move followed by a signed permutation takes one region to another via the matrix $T/p$, the transformed first region must intersect the second. The program checks a necessary condition. Each inward face normal of either region must take a positive value at some vertex of the other. In case of ties for the minimum in normalization, list all corresponding matrices. For finitely many sign tests and deletions, perturbing the initial real direction avoids all clipping planes and their preimages while preserving every actual output sign, since those outputs are odd. Propagate the same perturbation along each path, retaining the modular labels of the original integers. Thus only regions with nonempty interior need to be considered.

Let $\mathcal G$ be the signed permutation group. The program directly checks that right multiplication by $\mathcal G$ leaves each matrix list unchanged up to left multiplication by $\mathcal G$, and that for any $p\ne q$ there is an interchange identity
```math
A_q G B_p=H B'_p A'_q,\qquad G,H\in\mathcal G.
```
For every left-hand side seek a right-hand side in the original matrix lists and group. If divisibility holds on the original path, it holds at the first step of the reordered path by invertibility of $B'_p$ modulo $q$. The identity guarantees the second step. Closure under right multiplication absorbs intermediate normalization, and we may choose the same final normalization.

Accordingly, iterate the following necessary conditions.

1. Each region must have a surviving successor in both directions for each of the three denominators. If the edge $X_0\to X_1$ has matrix $T/p$, the reverse edge must admit $T^{\mathsf T}/p$.
2. For every direction from $X_1$ at a different prime $q$ we must be able to find
   $`\displaystyle X_0\xrightarrow{T/p}X_1\xrightarrow{V/q}X_2,\qquad X_0\xrightarrow{U/q}Y\xrightarrow{R/p}X_2,\qquad VT=RU .`$
   The image of $X_0$ under $VT$ and the region $X_2$, and likewise the image of $X_1$ under $UT^{\mathsf T}$ and the region $Y$, must each pass the preceding necessary intersection test. Equality of the matrices along the two paths preserves compatibility of the perturbations.

Whenever $F$ is lifted, require both neighbors of denominator 5 to remain in the previous table on reduction to the original precision. At the final level $F=125$ we only repeat the check that each modular state has surviving successors in all six directions. There are no further real direction checks. The resulting counts are

| $F$ | States before sieving | States after sieving |
|---:|---:|---:|
| 5 | 56784 | 2037 |
| 25 | 2648 | 2007 |
| 125 | 2025 | 2007 |

### 4. Finite verification

Follow the two directions of denominator 5. After each step choose a fixed normalization $G$ and continue in the direction other than the reverse direction $Gt\bmod5$. The program checks that each directed state has exactly one surviving successor. Thus every orbit eventually cycles.

For a cycle of length $s$ write its matrix as $R/5^s$. The program checks $5\nmid\operatorname{tr}R$, so the orthogonal transformation has infinite order. Otherwise its rational trace would be an algebraic integer and hence an integer. There is no nonzero periodic vector in the plane perpendicular to the unique real eigenaxis. But there are only finitely many integer vectors of a given norm, so the actual representation lies on that real eigenaxis. The program solves
```math
(R-\operatorname{sgn}(\det R)5^s I)y=0
```
for a primitive vector, propagates it back through predecessors and verifies every edge. Each axis gives at most one primitive norm. There are 143 candidate norms, the largest being 580051.

Recover $h=(N-75)/56$ and keep nonnegative integers satisfying the congruences in this part. There are 20. For each residue the program seeks three positive numerators, first trying two and then recovering the third by completing the square. Finally it substitutes each solution into the original floor formula. For the largest deficit $h=1329$ the two solutions are $(1,52,131)$ and $(1,19,139)$, respectively. This proves the claim.

### Reproducing the construction with constant 75

[Congruence and directional sieve](../../../lab/native/joint/d725aux.cpp) · [Cycle and floor checks](../../../lab/native/joint/d725aux.py)

Run the commands in [lab/native/joint](../../../lab/native/joint) with [cones.hpp](../../../lab/native/joint/cones.hpp) in the same directory. Use the same compiler, Python version and assertion settings as in Part I.

~~~powershell
python -B -X utf8 d725aux.py
~~~

The program compiles the C++17 source in a temporary directory. Intersections, general dot products and cross products use signed 128-bit intermediate values with range checks. The fast intersection test first checks that components have absolute value less than $10^9$, then computes three-dimensional dot products in signed 64-bit integers. Cycles and direct substitutions use Python's arbitrary-precision integers. The final level should have 2007 states and 4014 unique successor transitions. The last line should read `done 20 1329`.

## Part three full coverage with four terms and 275 classes with three

### 1. Full coverage from the three tables

For $h\ge0$ with $`h\bmod15\notin\{2,8,11\}`$ use the row selection table in Section 1 of Part I. The other three classes split into 33 classes modulo 165, treated in the following table. Pattern $111$ uses three numerators and pattern $112$ repeats the third. See Section 3 of this part for the tests for E11, R, F, Q and P, and Section 5 for the remaining finite cases.

| Multiplicity pattern | $c$ | $h\bmod165$ | Proof |
|---|---:|---|---|
|112|108|11, 17, 38, 47, 62, 71, 77, 83, 113, 116, 128, 137, 143, 146, 161|E11|
|111|59|2, 92, 152|R|
|112|76|32, 101|F|
|112|$-36$|8, 23, 158|Q|
|112|$-60$|98|Q|
|111|75|26, 41, 56, 86, 131|Part II, Sections 1–4|
|112|84|53, 68|P or Part I, Section 2|
|112|$-84$|107, 122|P or Part I, Section 2|

Set $a=1$ for $111$ and $a=2$ for $112$, and write
```math
 n=(56h+c)/a .
```
In the last two rows $7\mid n$. Write $b=n/7\bmod7$. If $b=0$ then $c=84$ gives $h\equiv23\bmod105$ and $c=-84$ gives $`h\bmod105\in\{26,47\}`$. These are precisely cases handled by the table in Section 1 and the second construction in Section 2 of Part I. If $b\ne0$ use the six cases below. We verify all rows in this part except those just referred to Part I and the constant 75 of Part II.

**Coverage by three terms.** For the four-term bound we only need one available row for each deficit. For the three-term count take the union of all available three-term conditions in the three tables, removing duplicates modulo $495=\operatorname{lcm}(45,165,55)$.

| Three-term construction | Directly applicable conditions | New classes after excluding earlier rows |
|---|---|---:|
| Part I, Section 1 | $`h\bmod15\in\{0,1,4,7,12,13\}`$ or $h\equiv2\pmod{45}$ | 209 |
| Row R above | $`h\bmod165\in\{2,92,152\}`$ | 6 |
| Part II, Sections 1–4 | $`h\bmod55\in\{1,4,9,19,21,26,31,34,41,54\}`$ | 60 |

The first row gives $19\cdot11=209$ classes. Each of the three residues modulo 165 in row R gives three residues modulo 495. One of each triple already satisfies $h\equiv2\pmod{45}$, so this adds $3\cdot2=6$ classes.

The ten residues modulo 55 for constant 75 give $10\cdot9=90$ classes. They are 1 or 4 modulo 5, so they cannot meet row R or $h\equiv2\pmod{45}$. Overlap with the first row occurs exactly when $`h\bmod15\in\{1,4\}`$. Since $55\equiv10\bmod15$, each residue modulo 55 gives nine residues modulo 495, three of which overlap. Thus this adds $10\cdot(9-3)=60$ classes.

Substitution of $h=0,\ldots,494$ verifies the count directly. Together these three criteria cover $209+6+60=275$ classes for each residue. Three terms may still suffice in the other 220 classes.

### 2. Testing both residues with the same three-square representation

Take $\epsilon=1$ for $j=2$ and $\epsilon=-1$ for $j=5$. Use the multiplicity vector $m=(1,1,e)$ with $e=a$. For three odd integers $u_i$ include $(7+|u_i|)/2$ exactly $m_i$ times. Write
```math
 r_i=4\epsilon|u_i|\bmod7 ,
```
using least nonnegative residues, and expand the $r_i$ with the same multiplicities to obtain $R_k$. By the completed-square identity (1) of Section 1 of Part I, the conditions
```math
 \sum_k R_k\equiv2\pmod7,\qquad
 49(2+e)-40-8\sum_{k \lt l}(R_k R_l\bmod7)=c,\qquad
 u_1^2+u_2^2+e u_3^2=56h+c ,
 \tag{1}
```
give the desired numerators. Simultaneous negation preserves pairwise products, so the two residues can use the same graph. When testing a solution take the absolute value of each root first. The real direction always retains the orientation of $x$ itself.

Take a primitive three-square representation $Q(x)=x^{\mathsf T}x=n$. For existence see [Section 3 of the proof for residue 0](../08-earlier-constructions-and-lemmas/root-7-residue-0-seven-terms.md). In the table $n>0$. For $111$ we have $n\equiv3\bmod8$, so all three roots are odd and we take $u=x$. For $112$ we have $n\equiv2\bmod4$, so one root is even and two are odd. Keep one odd root as $u_3$ and take the sum and difference of the other two as $u_1,u_2$. Try both choices of the retained root. Each gives three odd integers satisfying the sum of squares in (1).

### 3. Introducing the prime 11

Suppose a row above fails for some $h,\epsilon$. Every primitive representation fails, and failure persists under any legal transformation preserving primitivity. For each prime $p=3,5,7,11$ use the integer matrices $B$ in the table, acting by $x\mapsto Bx/p$.

| $p$ | Vector $t$ | $B$ |
|---|---|---|
|3|$(1,\pm1,\pm1)$|$3I-2tt^{\mathsf T}$|
|5|Cyclic permutations of $(0,1,\pm2)$|$5I-2tt^{\mathsf T}$|
|7|$(1,\pm2,\pm3)$ or $(1,\pm3,\pm2)$|$7I-tt^{\mathsf T}$|
|11|Multiply any one coordinate of $(1,\pm1,\pm1)$ by 3|$11I-2tt^{\mathsf T}$|

Each matrix satisfies $B^{\mathsf T}B=p^2I$ and has rank one modulo $p$. Use it only when $Bx$ is divisible by $p$. The vectors $t$ in each row give $p+1$ distinct isotropic lines modulo $p$. The program also checks the number of available moves at each state during enumeration. Modulo 2 the matrices are permutation matrices, and for $112$ we update the position of the even coordinate at each step.

For every prime $p$ listed as a graph prime below, $-n$ is a nonzero square modulo $p$, so exactly two moves are available. The transformed vector is still primitive at $p$, and the transformation is invertible at all other primes. The two extra tests serve only to exclude directions and do not require repeated moves at the extra prime.

| Case | Graph primes in program order | Extra test |
|---|---|---|
|E11|3, 11, 7|Omit 5|
|R|5, 7, 11|$3\mid n$, try one additional step of denominator 3|
|F|5, 7, 11|Omit 3|
|Q|3, 5, 7, 11|Use all four primes|
|P|3, 5, 11|$7\parallel n$, try one additional step of denominator 7|

In row R, $x$ is nonzero and isotropic modulo 3. There is only one available move of denominator 3. Even if $9\mid n$, this integral output can still be tested for a solution. Primitivity of the output is immaterial to (1), and all subsequent test denominators are coprime to 3.

In row P put $v=\epsilon x\bmod7$. The unique available move of denominator 7 is determined by $v$. Writing $\epsilon x=v+7w$ gives
```math
 2v\cdot w\equiv b-Q(v)/7\pmod7.
```
The rows of $B$ modulo 7 are multiples of $v$, so this relation uniquely determines $Bv/7+Bw\bmod7$, the new label modulo 7. See case 1 in Section 2 of Part I for the detailed argument.

### 4. Modular labels and directional regions

Use moduli $D,F,G,11$ for the primes $3,5,7,11$, respectively. The moduli among $D,F,G$ that occur start at $3,5,7$, respectively, and increase in precision according to the schedules in the next section. For fixed $n$ choose unit multipliers in advance at the graph primes so that the corresponding vectors have norms at the highest precision of each modulus given respectively by
```math
 2,\quad 4,\quad 6,\quad 10 .
```
These numbers are each congruent to $-1$ modulo the corresponding prime, so the nonzero square conditions guarantee the choices. The derivative is invertible when lifting a square root one digit at a time. Write the multiplier at 7 as $\epsilon\alpha$ with $\alpha\bmod7=f$, taking the least $1\le f\le6$ satisfying $f^2 c/a\equiv6\bmod7$. To test a solution multiply the label modulo 7 by $f^{-1}$ to recover $\epsilon x\bmod7$. Row P uses $v=\epsilon x\bmod7$ directly and fixes $G=7$. Row R also records the nonzero vector $x\bmod3$ and fixes $D=3$.

Allow arbitrary simultaneous signed permutations of the labels and the same permutation with signs on the real direction. The auxiliary labels at 3, 5 and 11 also allow independent overall signs. Represent all entries by integers of least absolute value. For each choice of auxiliary signs, make the first nonzero entry of each coordinate positive in the order 7, 3, 5, 11. Sort by this order and the even-coordinate flag, then choose the least label over all auxiliary signs. The label modulo 7 admits no independent overall sign change.

After one step $B/p$ from a label $w$ modulo $p^k$, all possible new labels lie in
```math
 Bw/p+i p^{k-1}z\bmod p^k,\qquad 0\le i \lt p ,
 \tag{2}
```
where $z$ is any nonzero column of $B$ modulo $p$. The unknown higher digits contribute only through the one-dimensional image modulo $p$. Apply $B/p$ as usual to the remaining labels. To increase precision, add one digit to each of two coordinates. The norm determines the new digit of the remaining coordinate, chosen to be nonzero modulo $p$, uniquely. After reduction to the previous precision, both required directions at this prime must still lead to surviving states.

The directional sieve starts with eight octants for each modular state. First enumerate zero or one step of denominator 11, then consecutive steps of denominators 3, 5 and 7 in order, up to the available precision. Skip unused primes and immediate reversals. Row R allows at most one step of denominator 3. In row P also repeat the entire enumeration after taking the unique move of denominator 7 first. Each output sign condition is an intersection of open half-spaces. Test success by (1), placing no sign restriction on coordinates of residue zero. Clip the successful directional regions from the polygons one at a time.

Keep the remaining regions with nonempty interior. For each required graph move list possible successors using (2) and normalization. Require the image of the original region to be able to intersect at least one successor region. The necessary condition used is that every inward normal on either side takes a positive value at some vertex on the other side. In each round remove regions lacking a successor for any move, repeating until stable. The program caches just one verified successor per region and move, searching again when that successor is deleted. Only modular states with surviving regions are lifted to the next level.

The justification for clipping directions and ignoring boundaries is as in Section 3 of Part I. For any finite number of rounds all output roots needed are nonzero odd integers. With modular labels fixed, a single small perturbation of the starting direction can avoid the finitely many cutting planes and their preimages without changing the signs. Thus no genuine counterexample can be deleted. Here we sieve one edge at a time, with no need to compare two-step paths.

### 5. Final graphs and remaining finite cases

In each schedule 1 denotes the initial sieve. Each subsequent 3, 5 or 7 multiplies the corresponding modulus by that prime and runs the sieve again. The digit after P is $b=n/7\bmod7$. The prime $p$ in the table is the only one used for the final traversal.

| $c$ | Case | Schedule | $p$ | Final graph states | Distinct axis norms | Largest axis norm | Remaining cases |
|---:|---|---|---:|---:|---:|---:|---:|
|$108$|E11|`1733`|3|1462|56|44117|5|
|$59$|R|`175`|5|553|40|14181|2|
|$76$|F|`175`|7|808|46|226806|0|
|$-36$|Q|`1333`|3|2084|51|41366|4|
|$-60$|Q|`1333`|3|2934|66|140069|2|
|$84$|P1|`133`|3|677|19|33446|1|
|$84$|P2|`1333`|3|2304|45|816074|3|
|$84$|P3|`1333`|3|662|19|183134|0|
|$84$|P4|`1333`|3|457|17|11249|0|
|$84$|P5|`1333`|3|481|17|30401|0|
|$84$|P6|`1333`|3|722|17|26054|0|
|$-84$|P1|`1333`|3|93|4|1106|0|
|$-84$|P2|`1333`|3|346|9|25046|0|
|$-84$|P3|`1333`|3|200|6|13349|0|
|$-84$|P4|`1333`|3|370|12|38969|0|
|$-84$|P5|`1333`|3|164|6|13349|0|
|$-84$|P6|`1333`|3|1367|25|61859|1|

Combine each state with one of its forward directions of denominator $p$ to form a directed vertex. For the specified $p$ the program first verifies that each direction has a unique surviving successor. After a move with numerator matrix $T$ choose, among the two directions of denominator $p$ at the new state, the direction with numerator matrix $U$ satisfying $UT\not\equiv0\bmod p$. The program also checks uniqueness of this choice on every edge.

Every orbit eventually cycles. For a cycle of length $k$ write the orthogonal transformation as $M/p^k$. The code checks $p\nmid\operatorname{tr}M$. By the cycle argument in Section 4 of Part I the trace is rational and nonintegral, so the plane perpendicular to the unique real eigenaxis contains no nonzero periodic vector. But the integer vectors preserve their norm, so indefinite traversal of the cycle forces a repetition. The program finds a primitive solution of
```math
 (M-\operatorname{sgn}(\det M)p^k I)y=0
```
and propagates it back through predecessors, checking $Ty=\pm p y'$ on every edge. The original representation is primitive, so each axis gives only one candidate norm.

Recover $h=(an-c)/56$, retain nonnegative integers and check the row conditions. The 17 rows of this part leave
```math
 2,\ 8,\ 11,\ 17,\ 23,\ 53,\ 71,\ 92,\ 98,\ 113,\ 122,\ 353,\ 398,\ 428,\ 887,\ 1478,\ 2708,\ 4178 .
```
For each deficit try at most three numerators directly and substitute into the original formula. Both residues pass all checks. For the largest deficit $4178$ the two lists of numerators are $(2,29,244)$ and $(91,229)$, respectively.

### Reproducing the additional cases of the full table

[Modular labels and directional sieve](../../../lab/native/joint/d725more.cpp) · [Row selection, cycles and direct substitution](../../../lab/native/joint/d725more.py)

Run the commands in [lab/native/joint](../../../lab/native/joint) with [cones.hpp](../../../lab/native/joint/cones.hpp) in the same directory. Use the same compiler, Python version and assertion settings as in Part I. The programs at the ends of Parts I and II independently reproduce their respective constructions.

~~~powershell
python -B -X utf8 d725more.py
~~~

The script first checks coverage by the row conditions modulo $1155=165\cdot7$ and the conditions at each prime. It compiles the program from source, builds each graph in turn and verifies the state count, the number of distinct norms and the largest norm. Each row should display `fails 0` and the last line should read `done 18 4178`.

Intersections and cross products use signed 128-bit intermediate values. Each coordinate of a reduced clipping intersection has absolute value less than $10^{11}$. Under the schedules in the table, every row of a composite numerator matrix used for clipping has Euclidean length at most $\sqrt2\cdot81\cdot5\cdot7\cdot11$. Thus dot products in clipping sign tests fit in signed 64-bit integers. When passing to the sieve on directional regions, the program checks that vertex and normal coordinates have absolute values less than $2^{30}$ and $2^{25}$, respectively. A one-step matrix has row lengths at most 11, so the transformed normal coordinates have absolute value less than $2^{30}$ and three-term dot products still fit in signed 64-bit integers. Cycles and substitutions use Python's arbitrary-precision integers.
