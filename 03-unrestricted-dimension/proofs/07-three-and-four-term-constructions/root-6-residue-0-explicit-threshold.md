# An explicit threshold for three terms in residue 0 on the square-root-of-6 lattice

Let $h$ be a nonnegative integer. We seek three positive integer numerators with sum divisible by $6$ and deficit $h$, that is,
```math
W=b_1+b_2+b_3=6n,\qquad
6\binom n2-\sum_{i \lt j}\lfloor b_i b_j/6\rfloor=h.\tag{1}
```

**Theorem.** For all
```math
\boxed{h\ \ge\ 10^{250}}
```
equation (1) has a positive integer solution. Section 8 also proves that for odd deficits solutions exist from $10^{169}$ onward. Both thresholds are sufficient and need not be minimal.

The [finite interval check](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) covers $0\le h\le10^6$. To prove existence throughout the residue-0 column, we still have to treat the uncovered even integers in $10^6<h<10^{250}$ and odd integers in $10^6<h<10^{169}$. In both ranges the [congruence criteria](root-6-three-term-congruences.md) can first eliminate deficits already known to be attainable.

Section 8 also gives a combined bound for two other columns. For $h\ge10^{169}$, among denominator 6 with residue 3 and denominator 3 with residue 0 together, at most one triple $(d,j,h)$ may fail to admit three terms.

The proof uses three-square representations, length-preserving transformations of small denominators, elementary mean estimates for divisor counts and [Tatuzawa's class number estimate](https://www.jstage.jst.go.jp/article/jjm1924/21/0/21_0_163/_pdf/-char/en#page=2). Here is the counting argument.

- Suppose no representation gives the required positive roots. In a sufficiently small region of directions certain length-preserving transformations necessarily produce the desired positive roots. Excluding them allows us to bound the number of remaining long paths.
- A sufficiently long path determines the residue class of its central integer point modulo a large modulus, up to sign. If many points lie in one class, the inner products of the corresponding pairs lie in a sparse arithmetic progression. Section 4 bounds the number of such pairs.
- Combining these estimates, failure would force too few three-square representations. For each $h$ still to be treated, choose two candidate norms so that the single possible exception in the class number estimate cannot affect both.

## 1. Choosing two candidate norms for a sum of three squares

Write $b_i=3+t_i$ and concatenate the residues of $t_i$ modulo $6$ in ascending order. For instance, $012$ denotes $(0,1,2)$. Taking three nonnegative roots as in the following table gives (1) by substitution. For the check use
```math
\sum t_i^2=12h+c,\qquad
c=27-2\sum_{i \lt j}\bigl((3+t_i)(3+t_j)\bmod6\bigr).
```

| $c$ | Admissible residues | Condition |
|---:|---|---|
| 17 | 012, 045, 234 | Any $h$ |
| 23 | 135 | $h$ odd |
| 9 | 144, 225 | $h\equiv4\pmod6$ |
| 3 | 111, 555 | $h\equiv4\pmod6$ |
| 21 | 003 | $h\equiv2\pmod3$ |
| 27 | 333 | $h\equiv0\pmod6$ |

Put $N=12h+c$. In the first two rows $N\equiv2\pmod3$, so exactly two roots are nonzero modulo $3$. It suffices that their absolute values differ modulo $3$. Call this condition F. In the third and fourth rows $v_3(N)=1$ and all three roots are nonzero modulo $3$. It suffices that all three absolute values agree modulo $3$. Call this condition C. These tests follow by also considering the sum of squares modulo $4$ or $8$.

For $h=3k+2$ multiply the three roots of $4k+5$ by $3$ to obtain the fifth row. For $h=6k$ multiply the roots of $8k+3$ by $3$ to obtain the sixth. The representations exist by [Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html).

For odd $h$ use the first two rows. This leaves only $h\equiv4\pmod6$. If also $`h\bmod5\in\{1,2\}`$, then $-(12h+17)$ is a nonzero square modulo $5$. By the two-step graph for $p=5$ in the [path criterion for two unit roots](root-6-three-term-congruences.md), the only exceptions to F have sums of squares $11,59$, both smaller than the values here. In the remaining cases use one more row besides the first. For $h\equiv0\pmod5$ take $c=9$, and for $h\equiv3,4\pmod5$ take $c=3$. The second $N$ then has residue $1$ or $4$ modulo $5$.

Thus every remaining $h$ has two distinct values of $N$, each belonging to one of the following cases.

| Required condition | Restrictions on $N$ | Prime $p$ used |
|---|---|---:|
| F | $N\equiv2\pmod3$ | 3 |
| C | $v_3(N)=1$ and $N\equiv\pm1\pmod5$ | 5 |

## 2. Restrictions on square factors in the absence of solutions

Suppose henceforth that both candidates fail. For each $N$ write $N=s f^2$ with $s$ squarefree. Then
```math
\boxed{\text{if F fails, } f=1,\qquad
       \text{if C fails, } f\in\{1,7,13\}.}\tag{2}
```

We use the matrix tests in Sections 2–4 of the [square-factor criterion for three terms with denominator 3](root-3-square-factor-criterion.md). We explain why they also apply to the present odd $N$. If $P^2\mid N$, first represent $N/P^2$ by three squares. Since $P$ is odd its square modulo $8$ is $1$, so the quotient is still representable. In both cases $P$ is coprime to $3$, so the two roots for F or the three for C are still units modulo $3$.

The original proof takes positive odd roots as inputs. Its check of directional coverage uses closed cones and allows a coordinate to vanish. Passing from weak sign tests to strict signs requires only that the tested output entries be nonzero. The rotation numerators in Sections 2 and 3 reduce modulo $3$ to $P I$. All tested roots are units and hence nonzero. Thus for prime $P$ the proof applies directly to the following two targets.

- For F it suffices to be able to reverse one of the two residues. Section 3 of that proof does this for $P$ outside $7,13,17$. For the remaining primes use its three-step table in Section 4, again testing only units modulo $3$. For $13,17$ no failing path remains. For $7$ only a constant path can remain. Its axis is a permutation of $(0,1,-1)$, on which every integer point has even squared norm. This contradicts the oddness of $N/49$.
- For C it suffices to reverse the single dissenting residue or both of the others. The three corresponding mask pairs in Section 3 are $(1,6),(2,5),(3,4)$. All three pass for $P=5$. It remains to examine $7,13,19$. The accompanying program uses the same matrix enumeration and cone clipping to check all three pairs for each $P=19,49,91,169$. Here $P$ may be composite. To restore a factor of $P^2$ we need only an integer matrix satisfying $M^{\mathsf T}M=P^2I$ and $M\equiv PI\pmod3$, and the original quaternion formula works unchanged for these values of $P$.

Thus if C fails, the only possible prime factors of $f$ are $7,13$ and it is not divisible by any of $49,91,169$. This proves (2).

## 3. An upper bound on the number of paths when no solution exists

Fix one of the two values of $N$ and assume no representation satisfies the corresponding condition. Denote by $R$ the number of primitive ordered signed representations $`\|x\|^2=N`$, that is, points with $\gcd(x_1,x_2,x_3)=1$. Put
```math
n=\lfloor\log_p N^{1/4}\rfloor,\qquad m=p^n.
```
We show that the number $K$ of residue classes modulo $m$ occupied by these points satisfies
```math
\boxed{K\le6\cdot10^7 m^{38/25}}.\tag{3}
```

The two families of transformations have denominators $p=3,5$ respectively. At every point exactly two moves give integer outputs. After taking a step in one direction and excluding the reverse move, the continuation is unique. From any point take $n$ steps in each direction, forming a path of length $2n$ centered there. Since $p\nmid N$, each transformation preserves primitivity.

**Why the path determines the residue.** Write each move as $D/p$. Then $D^{\mathsf T}D=p^2 I$ and $D$ has rank $1$ modulo $p$. In the tables below distinct moves have distinct row spaces modulo $p$. Modulo $p$ each matrix is the product of a nonzero column and a nonzero row. The product of two successive integer matrices vanishes modulo $p$ exactly when the second step reverses the first, as shown separately below. Thus the matrix product for $n$ steps from the center still has rank $1$ modulo $p$ and its row space is that of the first step.

Take one product matrix in each direction. Since the endpoints are integral, the inner product of each row with the center $x$ is divisible by $m$. Choose one row from each matrix so that they are independent modulo $p$. Eliminating two coordinates with an invertible minor of order two shows that $x\bmod m$ is a multiple of a single vector. Using $`\|x\|^2=N`$, since $p\nmid N$ and $p$ is an odd prime, there are at most two choices of this multiple. Thus a path gives at most two residue classes for its center.

**A common partition of directions.** Project the direction of the left endpoint of the long path onto the boundary of $[-1,1]^3$ and divide each of the six faces into $440^2$ small squares. After rescaling to the unit sphere, points in the same patch are at distance at most $2\sqrt2/440$. Indeed, normalizing two vectors of lengths at least $1$ cannot increase their distance. Applying the same prefix of moves preserves the distance. Thus each time we restrict the possible continuations below, we need only a uniform bound for such a small cluster of directions. Extending a prefix requires no further factor for the number of patches.

Choose a unit vector $u$ in the current cluster. Scale the entire cluster by the same factor $`24/\|u\|_\infty`$ and round each coordinate of the scaled $u$ to the nearest integer. This gives an integer vector $v$ of maximum absolute coordinate $24$. At least one coordinate is already integral, so every point of the scaled cluster is at distance from $v$ less than
```math
\sqrt2/2+24\sqrt3\cdot 2\sqrt2/440<1 .
```
After $k$ numerator matrices without division by their denominators, the error is less than $p^k$. Thus finitely many $v$ suffice to bound the number of allowed paths in all directions.

### Short paths for F

There are four reflections with numerators
```math
D_e=3I-2ee^{\mathsf T},\qquad
e_0=(1,-1,-1),\ e_1=(1,-1,1),\quad
e_2=(1,1,1),\ e_3=(1,1,-1).
```
Regard vectors as columns. The vector $D_e x/3$ is integral exactly when $e\cdot x\equiv0\pmod3$, and the two unit coordinates modulo $3$ give precisely two such $e$. Each reflection is its own inverse. Any two distinct $e$ have inner product $\pm1$, so a nonbacktracking product is nonzero modulo $3$.

At an interior point of the path apply a single signed permutation to put the incoming and outgoing directions in the form $e_0,e_1$, allowing an overall sign change for each line. This is possible because the two vectors differ at just one sign after suitable overall negations. The first two coordinates now agree modulo $3$ and are nonzero there. Failure of F means these coordinates have the same real sign.

After moving along $e_1$ to the next point, the possible outgoing directions are $e_0,e_2,e_3$. Use the signed permutations $(y,x,z)$, $(z,-x,y)$ and $(y,z,x)$ respectively to normalize the new incoming and outgoing directions back to $e_0,e_1$. Composing these operations with the reflection gives the integer matrices
```math
T_0=\begin{pmatrix}2&1&2\\1&2&-2\\-2&2&1\end{pmatrix},
\quad T_1=\begin{pmatrix}-2&2&1\\-1&-2&2\\2&1&2\end{pmatrix},
\quad T_2=\begin{pmatrix}2&1&2\\-2&2&1\\1&2&-2\end{pmatrix}.
```
each divided by $3$. The permutations merely describe the path. Once we fix a signed permutation for each initial pair of directions, that pair and the subsequent word of indices recover every step in the original coordinate system.

If necessary negate the entire cluster to make the first two coordinates of the chosen $u$ positive. For every $v$ with its first two entries nonnegative, try the three matrices above. If after step $k$ one of the first two entries of the image of $v$ exceeds $3^k$ and the other is below $-3^k$, the entire cluster is excluded from this path. Applying this exclusion cumulatively at each step gives the following upper bounds on the numbers of continuation words of lengths $1,2,3,4$ respectively.
```math
3,\quad 6,\quad14,\quad28.
```

### Short paths for C

First change the signs of the coordinates to make them all congruent to $1$ modulo $3$. Since $v_3(N)=1$, none of the three roots is divisible by $3$. Recovering the original center residues costs at most another factor of $8$. Each move fixes one root and transforms the other two as follows, with one move for each sign.
```math
\frac15\begin{pmatrix}-4&3s\\-3s&-4\end{pmatrix},
\qquad s=\pm1 .
```
Both transformations are the identity modulo $3$. Thus C in these coordinates means exactly that all three coordinates have the same sign.

There are six moves. Given a pair of roots whose squares sum to a multiple of $5$, exactly one sign works unless both roots are multiples of $5$, in which case both signs work. Since $N\equiv\pm1\pmod5$, the only sorted triples of square residues are $001,004,114,144$. Thus exactly two moves are available at every point. The row spaces of the integer matrices modulo $5$ are six distinct lines. Each is spanned by a vector with entries $1,\pm2$ in two positions taken in fixed order and $0$ in the remaining position. Two such lines are orthogonal exactly when equal. The column space of a matrix is the row space of its inverse move, so a product without immediate backtracking is nonzero modulo $5$.

We can also test a companion point for the same direction. Put
```math
S=I-\tfrac23 J,\qquad J\text{ is the all-}1\text{ matrix}.
```
Since the three coordinates agree modulo $3$, the transformation $S$ still gives integer roots whose residues modulo $3$ agree. Since $v_3(N)=1$, all three residues are nonzero. Agreement of the three signs also achieves C.

Apply $k$ steps to $v$ to obtain $w$. If all three entries of either $w$ or $Sw$ exceed $5^k$, or all three are below $-5^k$, exclude this path. Since $S$ is orthogonal, the error bound remains $5^k$. For the computation we may simultaneously negate the whole cluster or permute its coordinates, since these operations preserve the move table and both same-sign tests. Thus it suffices to test $v=(24,x,y)$ with $24\ge|x|\ge|y|$.

Start each count at a position with a preceding move. Try all six next moves and discard those failing the first-step test above. The inverse of the preceding move must survive since it returns to an actual point of failure. For each surviving move continue enumerating nonbacktracking words that pass at every point. Subtracting the smallest word count over the surviving first-step branches from the total gives an upper bound after forbidding that inverse. The program gives the following respective bounds for lengths $1$ through $8$.
```math
5,\quad17,\quad53,\quad168,\quad547,\quad1740,\quad5472,\quad17350 .
```

### Combining short paths

The last entry of each table is at most $p^{19k/25}$ and every other entry is at most $\tfrac32 p^{19k/25}$. For a fixed patch and prefix already traversed, the same distance bound still holds for the directions. We can therefore multiply the bounds segment by segment. Only an incomplete final segment incurs the extra factor $\tfrac32$. For F first choose the two leftmost lines in $12$ ways, leaving $2n-2$ letters. For C choose the leftmost step in $6$ ways, leaving $2n-1$ steps. Thus
```math
K\le 2\cdot6\cdot440^2\cdot\frac32\cdot
\begin{cases}
12\cdot3^{(2n-2)19/25},&\text{F},\\[0pt]
8\cdot6\cdot5^{(2n-1)19/25},&\text{C}.
\end{cases}
```
This gives (3).

## 4. Pairs of points in one residue class

We prove directly the estimate for pairs of lattice points on a sphere needed here. Write $\tau$ for the divisor count and $\omega$ for the number of distinct prime divisors. By (2), all prime factors of $N$ occur to the first power except possibly one prime $`\ell\in\{7,13\}`$. Let $N_0$ be the product of the primes occurring to the first power. Define
```math
w(k)=(4/3)^{\omega(\gcd(N_0,k))}
\begin{cases}
2\ell,&\ell\text{ exists and }\ell^2\mid k,\\[0pt]
1,&\text{otherwise}.
\end{cases}
```

**Lemma.** If $-N<t=N-m^2 k<N$, then the number of primitive ordered pairs satisfying
```math
x\cdot x=y\cdot y=N,\qquad x\cdot y=t
```
is at most
```math
96\,\tau(N^2-t^2) w(k).\tag{4}
```

**Proof.** Put $D=N^2-t^2$. The integer points in the plane $\mathbb Rx+\mathbb Ry$ form a rank-two lattice $L$. Since $x$ is primitive, we can extend it to a basis $x,z$ of $L$ and write
```math
y=a x+r z,\qquad r>0,\quad 0\le a \lt r .
```
by choosing the sign of $z$ and adding an integer multiple of $x$. The squared areas of the two parallelograms differ by a factor of $r^2$, so $r^2\mid D$ and the Gram determinant of $L$ is $d=D/r^2$. Since $y$ is primitive, $\gcd(a,r)=1$. Fixing $a,r$ determines the Gram matrix of $x,z$.

Fix the abstract lattice $L$ with this basis. Count its embeddings into $\mathbb Z^3$ whose images contain all integer points of their planes. In every such embedding $u=x\times z$ is a primitive integer vector. Indeed, let $u_0$ be a primitive integer normal to the plane. By Bézout's identity there exists $w\in\mathbb Z^3$ with $u_0\cdot w=1$. Thus $x,z,w$ form a basis of $\mathbb Z^3$, giving $u=\pm u_0$. We also have $u\cdot u=d$.

The lattice $L\oplus\mathbb Zu$ has index $d$ in $\mathbb Z^3$. Project each integer point orthogonally onto the plane and the normal line, reducing modulo $L$ and $\mathbb Zu$ respectively. This embeds the quotient group in
```math
(L^\vee/L)\ \oplus\ \bigl((\mathbb Zu/d)/\mathbb Zu\bigr),
\qquad L^\vee=\{v\in\mathbb R L:v\cdot L\subseteq\mathbb Z\}.
```
Each factor has order $d$, the first being determined by the inverse Gram matrix. Projection of the quotient onto either factor is injective since all integer points of the plane and the normal line have been included. The subgroup is therefore the graph of an isomorphism between the two groups. The sum of the inner products on the two sides vanishes modulo $1$. The graph determines which cosets of the direct sum in its dual lattice make up the original integer lattice. If two embeddings give the same graph, the orthogonal map identifying the bases $x,z,u$ preserves $\mathbb Z^3$ and so is one of the $48$ signed permutations.

Given one such isomorphism, composing another with the inverse of the first gives an automorphism of the second factor preserving the inner product. This factor is generated by $u/d$, whose inner product with itself is $1/d$. Thus the automorphism is specified by $b\bmod d$ satisfying $b^2\equiv1\pmod d$. At odd prime powers there are at most two roots, and at powers of $2$ at most four. There are at most $2^{\omega(d)+1}$ choices in all.

**Counting the choices of $a$.** Integrality of the inner products involving $z$ requires
```math
r\mid t-aN,\qquad r^2\mid N(1+a^2)-2at .\tag{5}
```
For each prime $q$ let $E=v_q(D)$ and $b=v_q(r)\le E/2$. If $q\nmid N$, the first condition already determines $a\bmod q^b$ uniquely. If there were only one choice at every prime, then after removing the constant $96$ from the embedding bound and summing over $r$, the local factor would be
```math
\sum_{0\le b\le E/2}2^{[E>2b]}=E+1.
```
Multiplying over the primes gives exactly $\tau(D)$. We estimate the extra factors needed when there are multiple choices. We need consider only $q\mid N$ with $b>0$. This forces $q\mid t$, equivalently $q\mid k$, and $q$ is an odd prime.

If $v_q(N)=1$ write $N=q u,t=q v$. By (5) we can write $au-v=q^{b-1}z_0$ where $z_0\bmod q$ determines $a\bmod q^b$. Multiplying the second divisibility condition by $N$ gives
```math
z_0^2\equiv-D/q^{2b}\pmod q .
```
Thus for $E>2b$ there is at most one choice. Only when $E=2b$ can there be one extra choice, raising the local factor from $E+1$ to at most $E+2$. A factor of $4/3$ suffices.

If $q=\ell$ let $`s=v_q(N)\in\{2,3\}`$. The second condition of (5) and $q\nmid a$ force $q^2\mid t$, equivalently $q^2\mid k$. For $b\ge s$ the first condition gives $q^s\mid t$. Set $N=q^s u,t=q^s v$ and write $au-v=q^{b-s}z_0$. As before,
```math
z_0^2\equiv-D/q^{2b}\pmod{q^s}.
```
Modulo the square or cube of an odd prime, a number has at most $2q$ square roots, as one sees by treating units and roots divisible by $q$ separately. If $b<s$, then for $b=1$ there are clearly at most $q$ choices. Only $b=2,s=3$ remains. The second condition first gives $q^3\mid t$. Dividing by $q^3$ gives a quadratic equation modulo $q$, whose lifts modulo $q^2$ still number at most $2q$. Thus a factor of $2\ell$ suffices here. This proves the lemma.

If $x\equiv y\pmod m$, then $`2(N-t)=\|x-y\|^2`$ is divisible by $m^2$. Since $m$ is odd, after excluding $y=x$ we are left with $t=N-m^2 k$ for $1\le k<X=2N/m^2$. The case $y=-x$ is impossible because $p\nmid N$. Also
```math
D=m^2 k(2N-m^2 k).
```
Apply Cauchy–Schwarz to the counts in the residue classes. Their sum of squares counts exactly the ordered pairs in a common class. Therefore
```math
R^2\le K\left(R+96(2n+1)\sum_{1\le k \lt X}\tau(k)w(k)\tau(2N-m^2 k)\right).\tag{6}
```

## 5. Averaging the divisor counts

Using a pointwise maximum for $\tau$ would greatly increase the final threshold. We instead estimate the sum in (6) directly. Write $L=\log N$ with natural logarithms. Since $m\le N^{1/4}<5m$,
```math
\sqrt{2N}\le X<50\sqrt N,\qquad \log X \lt L/2+4.
```

Let $\tau_j(d)$ count the ways to write $d$ as an ordered product of $j$ positive integers. At prime powers $\tau_j(q^e)=\binom{e+j-1}{j-1}$. We use
```math
\sum_{d\le Y}\frac{\tau_j(d)}d\le\frac{(\log Y+j)^j}{j!},\quad Y\ge1.\tag{7}
```
Induct on $j$. Separate one factor $r$ and apply the induction hypothesis to the remaining $j-1$. Bound the sum of a decreasing function of $r$ by its first term plus the integral from $1$ to $Y$, then use $(a+1)^j\ge a^j+ja^{j-1}$.

**Sum of squares for the first factor.** For $L\ge575$ we have
```math
\sum_{k \lt X}\tau(k)^2 w(k)^2\le X U,\qquad
U=37\cdot128\,e^{L/2000}\frac{(L/2+7)^3}{6}.\tag{8}
```
First omit the factor $2\ell$ in $w$. Expand
```math
(16/9)^{\omega(\gcd(N_0,k))}=\sum_{d\mid\gcd(N_0,k)}(7/9)^{\omega(d)}.
```
Write $k=dj$ and use $\tau(dj)^2\le4^{\omega(d)}\tau(j)^2$ and $\tau(j)^2\le\tau_4(j)$. Applying (7) and counting the final factor in $\tau_4$ directly bounds the original sum by
```math
X\frac{(\log X+3)^3}6\prod_{q\mid N_0}\left(1+\frac{28}{9q}\right).
```
Including all odd primes below $1000$ still leaves the final product below $128$. For $q\ge1000$ we have $28/(9q)<(\log q)/2000$, so their combined contribution is at most a further factor of $e^{L/2000}$. To restore $2\ell$ we need only add the contribution from $k=\ell^2 j$. Since $\ell\nmid N_0$, the weight for primes of exponent one is unchanged, $\tau(k)^2\le9\tau(j)^2$, and the summation length drops to $X/\ell^2$. Thus a further factor of $1+4\ell^2\cdot9/\ell^2=37$ suffices.

**Sum of squares for the second factor.** We use the following short-divisor inequality.
```math
\tau(v)^2\le16\sum_{\substack{e\mid v\\e\le\sqrt v}}\tau_5(e).\tag{9}
```
Indeed, there are at least $\tau(v)/2$ short divisors. Applying Hölder's inequality to their count gives
```math
(\tau(v)/2)^4\le\left(\sum_{e\mid v,\ e\le\sqrt v}\tau_5(e)\right)
\left(\sum_{e\mid v}\tau_5(e)^{-1/3}\right)^3.
```
The second sum is at most $\tau(v)^{2/3}$ since at every prime power
```math
\binom{j+4}4^{-1/3}\le(j+1)^{2/3}-j^{2/3}.
```
Check $j=0,1$ directly. For $j\ge2$ use $\binom{j+4}4\ge(27/8)(j+1)$ and the lower bound $\tfrac23(j+1)^{-1/3}$ for the right-hand side. Summing over $j$ gives the claim.

Let $v=2N-m^2k$. It is coprime to $m$, so each possible short divisor $e$ allows only one residue class of $k$ modulo $e$. Since $e\le\sqrt{2N}\le X$ there are at most $X/e+1\le2X/e$ choices of $k$. Thus by (9) and (7),
```math
\sum_{k \lt X}\tau(2N-m^2k)^2\le XV,\qquad
V=32\frac{(L/2+9)^5}{120}.\tag{10}
```
By Cauchy–Schwarz the sum in (6) is at most $X\sqrt{UV}$.

## 6. Comparing upper and lower bounds for the number of three-square representations

Each candidate is congruent to $1$ modulo $4$ or to $3$ modulo $8$. By [Gauss's primitive three-square formula and Dirichlet's class number formula, lecture notes, pp. 23–24](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/SPE-Chap1.pdf#page=17), take $\Delta=-4N$ or $-N$ respectively. Then $\Delta=D f^2$ where $D$ is a fundamental discriminant and $f$ is precisely the number from Section 2. Multiplying the two formulas directly yields
```math
R=\frac{24}{\pi}\sqrt N\,L(1,\chi_D)\prod_{q\mid f}\left(1-\frac{\chi_D(q)}q\right).
```
The combined formula lower on the page of the notes omits a factor of $2$. Use the two original formulas above for verification. The primitive representation count is respectively $24/w$ or $48/w$ times the class number. The class number is $w\sqrt{|\Delta|}L(1,\chi_\Delta)/(2\pi)$, where $w$ is the number of units in the corresponding order.

The two candidate sums of squares differ by at most $14$ and cannot belong to the same square class in the range considered. Indeed, if two distinct positive integers have the form $s u^2,s v^2$, their difference in absolute value is at least twice the square root of the smaller. Thus the two values of $D$ are distinct. For both numbers **simultaneously** take
```math
\epsilon=1/(\log h-3).
```
From (2) we obtain
```math
|D|\ge N/169>h/e^3=e^{1/\epsilon}>e^{11.2},\qquad |D|\le4N.
```
By [Tatuzawa, Theorem 2, p. 164](https://www.jstage.jst.go.jp/article/jjm1924/21/0/21_0_163/_pdf/-char/en#page=2), for $0<\epsilon<1/2$ there is at most one exceptional fundamental discriminant in this range. Thus at least one $N$ satisfies $L(1,\chi_D)>0.655\epsilon |D|^{-\epsilon}$. For this candidate $L=\log N\ge575$, with $\epsilon>1/L$ and $\epsilon\log|D|<1.015$. The product is at least $6/7$. Consequently
```math
R>\sqrt N/L.
```

From (3) we have $K/R<6\cdot10^7 L e^{-3L/25}<1/2$. Using (8) and (10) in (6), together with $2n+1\le L/2$, gives
```math
\begin{aligned}
1&<\frac{2K\cdot96\,(2n+1)X\sqrt{UV}}{R^2}\\[0pt]
&\le192\cdot6\cdot10^7\cdot5^{12/25}
\, L^3 e^{-3L/25}\sqrt{UV}.
\end{aligned}
```
But the last expression is strictly decreasing for $L\ge575$. Its logarithmic derivative is at most $7/L-3/25+1/4000<0$. At $L=575$, direct use of $\sqrt{UV}<1.3\cdot10^{11}$, $e^{69}>9\cdot10^{29}$ and $5^{12/25}<2.25$ shows that the right-hand side is below $0.72$, a contradiction. At least one of the two candidates must work. This proves the theorem.

## 7. Reproducing the computation

Put [the short-path and constant checks d6triple0.py](../../../lab/native/joint/d6triple0.py) and [the original square-factor program d3triple.py](../../../lab/native/joint/d3triple.py) in the same directory. Run the former with Python 3.9 or later and assertions enabled. The program checks only the four additional square multipliers, the two direction tables and rational inequalities such as the product over small primes. Expect the following output.

~~~text
C squares 19 49 91 169
F [3, 6, 14, 28, 56, 108, 213, 434, 879, 1777]
C [5, 17, 53, 168, 547, 1740, 5472, 17350]
bounds ok
~~~

For the path criterion modulo $5$ used in Section 1 and the remaining square multipliers used in Section 2, see the respective reproduction instructions in the two cited proofs.

## 8. At most one exception across the other two columns for sufficiently large deficits

Treating F alone gives an improved bound for the other two columns. Among all
```math
N\ge10^{170},\qquad N\equiv2\pmod3,\qquad N\bmod8\in\{1,2,3,5,6\},
```
**at most one $N$ fails F**. The bound on exceptions applies to all these residue classes combined.

First revisit the square-factor argument of Section 2. Even for even $N$, failure of F still forces squarefreeness. The only case needing an extra argument is $P=7$. By the primitive three-square formula we can start with a primitive representation of $N/49$. The constant path in the three-step table repeatedly uses denominator $3$. Since $3\nmid N$, primitivity is preserved throughout. Thus the axis $(0,1,-1)$ forces $N/49=2$, below the range considered here.

Extend the direction check for F in Section 3 to ten steps. The resulting bounds appear in the second output line in Section 7. The tenth entry is less than $3^{150/22}$, and the earlier ones are each less than $\tfrac32 \cdot 3^{15k/22}$. Hence
```math
K\le 2\cdot6\cdot440^2\cdot\tfrac32\cdot12\cdot
3^{(2n-2)15/22}\le10^7 m^{15/11}.
```
The only change to Section 4 for $q=2\mid N$ is to remove it from $N_0$. Since $v_2(N)=1$, the same congruence $z_0^2\equiv-D/2^{2b}\pmod2$ gives at most one choice and needs no extra factor. There is no $\ell$ either, so we can replace $U$ in (8) by $U/37$.

This time fix $\epsilon=1/360$ throughout the range. For squarefree $N$ the fundamental discriminant $\Delta=D$ is $-4N$ or $-N$. Different numbers give different discriminants and $|D|\ge e^{360}$. By the formula in Section 6, for all but at most one $N$,
```math
R>\frac{\sqrt N}{75\,N^{1/360}}.
```
For $L=\log N\ge390$ we have $K/R<1/2$. Estimating as in (6), if failure persists then
```math
1<192\cdot10^7\cdot3^{7/11}\cdot75^2 L
  \exp\bigl((-7/44+1/180)L\bigr)\sqrt{UV/37}.
```
At $L=390$ the right-hand side is below $0.38$ and its logarithmic derivative is at most $5/L-7/44+1/180+1/4000<0$. This is a contradiction.

Take $h\ge10^{169}$. For odd deficits with denominator $6$ and residue $0$ we may try both $12h+17,12h+23$, at least one of which must satisfy F. For denominator $6$ with residue $3$ use $12h+14$, and for denominator $3$ with residue $0$ use $24h+11$. See Section 2 of the [path criterion for two unit roots](root-6-three-term-congruences.md) for the reconstruction. The last two expressions have opposite parities and each is strictly increasing in its column. Thus at most one case across both columns may fail to admit three terms.
