# Constructions along entire progressions with three exceptional values and coverage for denominator 7

Use the baseline $H_d$, residue $j$ and deficit $h$ of [Attaining the minimum number of exceptions with at most four distinct positive values](four-values-suffice-for-minimum-exceptions.md). We seek a sequence $b$ of nonnegative integers satisfying
```math
W=\sum b_i\equiv j\pmod d,\qquad
L(b)=H_d(W)-\sum_{i \lt l}\lfloor b_i b_l/d\rfloor=h .
```
The following constructions apply to $d=3,5,6,7$ with no unspecified threshold. In the table in Section 1, $m$ denotes the multiplicity of each numerator. Taking $m=1$ gives three entries and $m=2$ gives six, both with at most three distinct numerators. Discard $0,d$ and use the [slack theorem for plateaus](../../02-counts-and-inverse-questions/recurring-counts.md) to restore the main entries. If the corresponding sum is indeed minimal, the resulting optimizer has at most four distinct positive values and at most $3m$ exceptions.

**Two families for denominator 7.** Let $a\ge1$ with $a\equiv1\pmod7$ and put $n=(8a+13)/7$. Whenever any of the three conditions below holds, we have both of the following.

- A three-entry solution for $j=0,\ h=a$.
- A solution with at most six entries for $j=0,\ h=2a+3$, each of three numerators used twice.

The three sufficient conditions are
```math
\boxed{\quad 3\nmid a\quad\text{or}\quad a\equiv0,3\pmod5
\quad\text{or}\quad n\text{ has a square divisor greater than }1\text{.}\quad} \tag{1}
```

The condition modulo 5 is obtained from $n\equiv\pm1\pmod5$. Count the first family among deficits $h\equiv1\pmod7$ and the second among deficits $h\equiv5\pmod{14}$. Within each progression (1) covers a proportion of at least $`1-7/(4\pi^2)>82\%`$. For instance, the first family contains the entire classes 1 and 8 modulo 21. The first condition alone has a proof by hand.

**A common construction for four denominators.** Section 1 gives the full parameter table. In particular, all six nonzero residues for $d=7$ have a three-entry construction of step 567, and all four nonzero residues for $d=5$ have a three-entry construction for $h\equiv151\pmod{405}$.

For an upper bound on the number of entries, first consult the [table of constructions by residue class](four-values-suffice-for-minimum-exceptions.md). For these four denominators, all residues and $h\ge0$ it gives solutions with at most four entries and at most three distinct numerators. For denominator 5, [residues 1 and 4](../07-three-and-four-term-constructions/root-5-residues-1-and-4.md) and [residues 2 and 3](../07-three-and-four-term-constructions/root-5-residues-2-and-3.md) even admit three entries for every nonnegative deficit.

## 1. Prescribing residues with a common set of three-square transformations

In the table $k\ge0$, the $j$ column lists $\min(j,d-j)$ and $m$ is the number of times each numerator is used. Start with $n=8k+3$.

| $d$ | $m$ | $j$ column | $h$ | $C$ |
|---:|---:|:---|:---|---:|
|3|1|0|$243k+91$|3|
|3|1|1|$243k+92$|$-21$|
|3|2|0|$486k+185$|$-66$|
|3|2|1|$486k+188$|$-138$|
|5|1|1, 2|$405k+151$|35|
|5|2|1|$810k+303$|30|
|5|2|2|$810k+304$|$-10$|
|7|1|0|$567k+211$|91|
|7|1|1, 2|$567k+212$|35|
|7|1|3|$567k+213$|$-21$|
|7|2|0|$1134k+425$|14|
|7|2|1|$1134k+430$|$-266$|
|7|2|2|$1134k+428$|$-154$|
|7|2|3|$1134k+427$|$-98$|

The first two rows for $d=3$ already follow from the [positive-root construction for denominator 3](../07-three-and-four-term-constructions/root-3-positive-root-criterion.md). The two rows for $d=7,j=0$ are included in (1). The table gives additional sufficient conditions that may overlap other constructions.

**Common lemma.** Let $p=3,5,7$. For every $n=8k+3$ there are three positive odd integers $t_i$ satisfying
```math
\sum t_i^2=(9p)^2n,\qquad t\not\equiv0\pmod p,\qquad
\sum t_i\equiv s\pmod p .
```
For $p=3,7$ we may prescribe any $s$. For $p=5$ we may prescribe any nonzero $s$.

**Applying the lemma.** For odd $d$ put $p=d$ and use each $b_i=(d+t_i)/2$ exactly $m$ times. Prescribe $s=2j/m\bmod d$. Let $S$ be the sum of $(b_i b_l\bmod d)$ over all unordered index pairs after expanding multiplicities, including pairs within the same group. Expanding $2dH_d(W)=W(W-d)+j(d-j)$ gives
```math
m\sum t_i^2=8dh+C,\qquad C=3md^2-4j(d-j)-8S. \tag{2}
```
The three roots have sum of squares zero modulo $d$ and are not all zero. Their sorted absolute residues can only be $111,012,123$ for $3,5,7$, respectively. Try all eight choices of signs for each triple and substitute in (2) to obtain the table above. The constant $C$ depends only on the grouping in the table. The fourth column follows from $h=(m(9d)^2n-C)/(8d)$.

**Denominator 6.** Take $p=3$ and denote the roots in the lemma by $t_i$, so each $t_i$ is 1 or 5 modulo 6. Take the three numerators $b_i=3+e t_i$. Prescribe $s=j/e\bmod3$. The parity of the numerator sum is determined by $e$. Then
```math
e^2\sum t_i^2=12h+c,\qquad c=27-j(6-j)-2S .
```

| $e$ | $\min(j,6-j)$ | $h$ | $c$ |
|---:|:---|:---|---:|
|1|0, 2|$486k+182$|3|
|2|1|$1944k+729$|0|
|2|3|$1944k+728$|12|

All three rows use only three entries. Some parameters already have [five- or eight-entry constructions for denominator 6](../08-earlier-constructions-and-lemmas/root-6-positive-numerators.md).

### Proof of the lemma

Take $B_3,B_5,B_7$ from Section 1 of [How evenly can four exceptions be distributed?](../08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md). First use the three-square theorem to take positive odd roots $v=(x,y,z)$ representing $n$, ordered by $x\ge y\ge z$ and not all zero modulo $p$. If $p=5$ and two roots are divisible by 5, use the [two-square rotation for denominator 5](../08-earlier-constructions-and-lemmas/root-5-spherical-representation.md) to rotate those roots until neither is divisible by 5, then sort again.

We need an observation that will also be used below. Write $B=B_7$. The matrix $B/7$ is orthogonal and preserves the sum of the three coordinates. If the positive roots satisfy
```math
(x+y+z)^2>2n,\qquad x>z, \tag{3}
```
then $(B/7)^i v$ lies in the positive octant for all $i\ge0$. Indeed, if any coordinate were nonpositive, the other two would sum to at most $\sqrt{2n}$. These points cannot all be integer vectors. The matrix acts by a rotation on the plane perpendicular to $(1,1,1)$, with $2\cos\theta=\operatorname{tr}(B/7)-1=11/7$, so its eigenvalues on that plane are not roots of unity. An off-axis vector never recurs, while there are only finitely many integer vectors of fixed norm. The step just before the first nonintegral iterate gives a positive integer triple $w$ with $Bw\not\equiv0\pmod7$. If the coordinates of $w$ were all congruent modulo 7 then $Bw\equiv0$, so they cannot all be congruent here.

Now apply $B_3,B_3,B_p$ in sequence, allowing a permutation and sign changes of the input coordinates before each step. Finally take absolute values. The sum of squares is multiplied by $(9p)^2$. Each matrix row has odd squared norm, so all odd roots remain odd. The integer verification below gives the following alternatives.

1. Some choice of transformations satisfies the lemma.
2. $p=7$, all three input coordinates are congruent modulo 7, and (3) holds.

In the second case replace the input by $w$ above. After reordering only the first case is possible.

For nonzero $s$ the verification need only test target 1, since we can multiply the **input residue vector** by $s^{-1}$ while keeping the actual direction and signs of the rows unchanged. Dividing the direction vector by its first coordinate gives a closed triangle. If a matrix row takes no values of opposite sign at the three vertices, its sign is determined throughout the triangle. Actual odd roots cannot become zero. Subdivide uncovered regions into four triangles using the midpoints. Checking (3) also requires only the vertices since the cone defined by $`\sum v_i>\sqrt2\|v\|`$ is convex. Output permutations and sign changes at each step can be absorbed into the input operations of the following step. The program uses this to remove duplicates.

~~~python
from itertools import product, permutations

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def mul(A,B):
    return tuple(tuple(dot(r,c) for c in zip(*B)) for r in A)

B = {3:((1,2,2),(2,1,-2),(2,-2,1)),
     5:((3,4,0),(-4,3,0),(0,0,5)),
     7:((6,3,-2),(-2,6,3),(3,-2,6))}
def family(d):
    return [tuple(tuple(row[i]*s for i,s in zip(o,(1,a,b))) for row in B[d])
            for o in permutations(range(3)) for a,b in product((1,-1),repeat=2)]
def trim(A):
    def pos(r): return max(r,tuple(-x for x in r))
    return sorted({tuple(sorted(map(pos,M))) for M in A})
G = {d:trim(family(d)) for d in B}
F = trim(mul(P,Q) for P in G[3] for Q in G[3])
def check(d,j):
    A = trim(mul(P,Q) for P in G[d] for Q in F)
    R = [r for r in product(range(d),repeat=3)
         if any(r) and (d!=5 or r.count(0)<2)]
    def solve(V,R,k):
        for M in A:
            rows = []
            for row in M:
                w = [dot(row,v) for v in V]
                if min(w)<0<max(w): break
                rows.append(row if max(w)>0 else tuple(-x for x in row))
            if len(rows)<3: continue
            def good(r):
                t = [dot(row,r)%d for row in rows]
                return any(t) and sum(t)%d==j
            R = [r for r in R if not good(r)]
            if not R: return
        if (d==7 and all(x==y==z for x,y,z in R)
            and all(sum(v)**2>2*dot(v,v) and v[0]>v[2] for v in V)):
            return
        assert k>0
        a,b,c = V
        x,y,z = add(a,b),add(b,c),add(c,a)
        for U in ((add(a,a),x,z),(add(b,b),x,y),(add(c,c),z,y),(x,y,z)):
            solve(U,R,k-1)
    solve(((1,0,0),(1,1,0),(1,1,1)),R,6)
    print(d,j,len(A))
for d in (3,5,7):
    check(d,1)
    if d!=5: check(d,0)
~~~

In program order the numbers of distinct matrices are $40,40,78,104,104$. The check covers the entire triangle of directions and imposes no upper bound on $n$.

## 2. Restricting the uncovered directions for denominator 7 and residue zero

We now prove (1). We have $n=(8a+13)/7\equiv3\pmod8$ and seek
```math
t_i>0,\quad \sum t_i^2=49n,\quad t\not\equiv0\pmod7,\quad
\sum t_i\equiv0\pmod7. \tag{4}
```
In the two rows of (2) for $d=7,j=0$, taking $m=1$ gives $h=a$ and taking $m=2$ gives $h=2a+3$. Handle $n=3,27$ separately. Use each numerator in the second column of the table once and each in the third column twice.

| $a$ | $h=a$ | $h=2a+3$ |
|---:|:---|:---|
|1|$(1,5,8)$|$(1,4,9)$|
|22|$(13,14,15)$|$(3,13,19)$|

Suppose (4) fails. Take any positive odd roots $v=(x,y,z)$ representing $n$, with $x\ge y\ge z$ and off the diagonal. Condition (3) must fail, since otherwise we could take $t=Bw$. The three roots are odd, so $(x+y+z)^2\ne2n$ and hence
```math
x>y+z+2\sqrt{yz}.
```
Consider $Bv,\ B(x,y,-z)^{\mathsf T},\ B^{\mathsf T}v$, always viewing the inputs as column vectors. Each output has coordinate sum divisible by 7. By the preceding inequality the respective conditions for all coordinates to be positive are
```math
2x<6y+3z,\qquad 2x<6y-3z,\qquad 2x<3y+6z .
```
For example, the last entry of the second triple is $3x-2y-6z>y-3z+6\sqrt{yz}>0$. Any all-positive output must vanish modulo 7. Subtracting the first two outputs and then examining the first row gives
```math
2x<6y-3z\ \Longrightarrow\ v\equiv x(1,5,0)\pmod7 . \tag{5}
```
If in addition $2x<3y+6z$, the third output forces $x\equiv0\pmod7$. Thus for $v$ not identically zero modulo 7 we must have
```math
\boxed{2x>3y+5z,\qquad
 2x>6y-3z\ \text{or}\ 2x>3y+6z.} \tag{6}
```
The second inequality follows from the preceding argument and parity. For $y\le9z$ the first follows from $4\sqrt{yz}\ge y+3z$, and for $y>9z$ it follows from the second.

### First condition, $n\equiv0,2\pmod3$

First choose primitive positive odd roots, meaning that their greatest common divisor is 1. For existence see the [construction of primitive representations in Section 4 for denominator 3](../07-three-and-four-term-constructions/root-3-positive-root-criterion.md). Choose $s,t=\pm1$ so that $3\mid x-sy-tz$. This is possible because two or three coordinates are nonzero modulo 3. Take
```math
(A,D,E)=(x+2sy+2tz,\ 2x+sy-2tz,\ 2x-2sy+tz).
```
All three numbers are divisible by 3. Taking absolute values, dividing by 3 and sorting gives $v'$, still representing $n$ and not identically zero modulo 7. If $v'$ lies on the diagonal with common coordinate $q$, the inverse transformation shows that $q$ divides every entry of $3v$, hence $q\mid3$. This case and the case of $v$ itself on the diagonal have already been handled in the small table.

We claim $2x<6y-3z$. Otherwise (6) puts $v$ in the cone spanned by the four rays
```math
(1,0,0),\quad(6,2,0),\quad(39,16,6),\quad(4,1,1).
```
Simply intersect the inequalities $y\ge z\ge0,\ 2x\ge3y+5z,\ 2x\ge6y-3z$ on the section $x=1$. The table gives the values at the vertices. In the first two rows use $F=5\max(A,D,E)-3(A+D+E)$ and in the last two use $F=2E-3D-5A,\ 2E-3D-2A$, respectively.

| $(s,t)$ | First ray | Second ray | Third ray | Fourth ray |
|---|---:|---:|---:|---:|
| $+,+$ | $-5$ | $-26$ | $-236$ | $-26$ |
| $+,-$ | $-5$ | $-26$ | $-85$ | $-5$ |
| $-,+$ | $-7$ | $-8$ | $-13$ | $-13$ |
| $-,-$ | $-4$ | $-2$ | $-4$ | $-9$ |

In the first two rows all three entries are nonnegative, and in the last two $E\ge D\ge|A|$. These facts also require checking only the four rays. Each $F$ is strictly negative on the cone away from its vertex, since it is linear or a maximum of linear forms. This contradicts the first inequality of (6) for $v'$ in every case.

The same argument works in reverse. Removing the column signs makes the transformation matrix symmetric. For any signed permutation of the input, taking absolute values and sorting the output still gives one of the four transformations. This last fact can also be checked from the four matrices in $G[3]$ in the Section 1 program. Thus both $v,v'$ must satisfy the right-hand side of (5). This requires the entry of $A,D,E$ vanishing modulo 7 to have the smallest absolute value. But if $s=-1$ then $(A,D,E)\equiv x(-9,-3,12)\pmod7$, with no zero coordinate modulo 7. If $s=+1$ then $(A,D,E)\equiv x(11,7,-8)\pmod7$ and only $D$ is divisible by 7. In this case $D-E=3(y-tz)>0$ since $y,z$ have different residues and $E\ge2x-2y-z>0$, again a contradiction. This proves the first condition.

### Second condition, $n\equiv1,4\pmod5$

Having proved the first condition, for the remaining two we need only consider $n\equiv1\pmod3$. There is then no diagonal representation. If $49\mid n$ then $a\equiv127\pmod{343}$, and [Section 5 of the four-entry article](../08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md) already gives (4). We may therefore also assume $49\nmid n$, so every representation is automatically nonzero modulo 7.

Among the positive odd roots choose a triple minimizing its largest coordinate $x$. We may further require that $y,z$ are not both divisible by 5. If they are, rotate just the last two entries as in Section 1 until they meet the condition. By (6), $x^2>y^2+z^2$, so this step preserves the largest coordinate.

We now check finitely many linear inequalities with integer coefficients. Try two successive steps on $v$, allowing the identity at each step.

1. Independently change the signs of the last two columns of each of $B,B^{\mathsf T}$ to obtain eight matrices $P$. If $Pv\equiv0\pmod7$ we may apply $P/7$.
2. Apply to any pair of coordinates the matrix
   $`\displaystyle \frac15\begin{pmatrix}3&4s\\-4s&3\end{pmatrix},\qquad s=\pm1 .`$
   Leave the remaining coordinate unchanged. Write this as a three-dimensional matrix $Q/5$. After the first step the divisibility condition is exactly $QPv\equiv0\pmod5$. If the first step is the identity use $Qv\equiv0\pmod5$ instead.

For every admissible output, after taking absolute values and sorting, the largest coordinate must be at least the original $x$ and the triple must satisfy (6). Two stronger conditions are available.

- If $`n\bmod7\in\{1,2,4\}`$, then $2x>6y+3z$, also for each sorted output. Indeed, $Bv\equiv0\pmod7$ would imply $x\equiv3y-2z\pmod7$, giving $n\equiv3(y+5z)^2\pmod7$, which is either zero or a nonsquare residue.
- If $7\mid n$, (5) and $49\nmid n$ imply that every sorted output satisfies $2x>6y-3z$. Moreover, in every case, whenever the original vector satisfies $Bv\not\equiv0\pmod7$, the original triple must satisfy $2x>6y+3z$.

The program scales $v\bmod7$ and $v\bmod5$ separately to make the first nonzero coordinate 1. This preserves the divisibility conditions and the square class of the norm. For each admissible transformation enumerate the orderings and signs of the output. Intersecting the necessary conditions over all transformations leaves no directions. The computation uses only triangle clipping. If endpoints $a,b$ have values $u,v$ of opposite signs under the cutting linear form, their intersection with the cut can be represented up to positive scaling by $|v|a+|u|b$. For strict inequalities first clip by closed half-spaces, then check that for each corresponding row some vertex has strictly positive value.

~~~python
from itertools import combinations, permutations, product
from functools import lru_cache

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def mv(A,v): return tuple(dot(r,v) for r in A)
def mul(A,B): return tuple(mv(tuple(zip(*B)),r) for r in A)
def sc(k,v): return tuple(k*x for x in v)
V = ((1,0,0),(1,1,0),(1,1,1))
I = ((1,0,0),(0,1,0),(0,0,1))
B = ((6,3,-2),(-2,6,3),(3,-2,6))
P = [tuple(tuple(x*y for x,y in zip(row,(1,s,t))) for row in M)
     for M in (B,tuple(zip(*B))) for s,t in product((1,-1),repeat=2)]
Q = []
for i,j in combinations(range(3),2):
    for s in (-1,1):
        A = [sc(5,r) for r in I]
        A[i] = tuple(3*x+4*s*y for x,y in zip(I[i],I[j]))
        A[j] = tuple(3*y-4*s*x for x,y in zip(I[i],I[j]))
        Q.append(tuple(A))
def residues(p,S):
    return [r for r in product(range(p),repeat=3)
            if next((x for x in r if x),0)==1 and dot(r,r)%p in S]
def cut(U,r):
    if not U: return ()
    W = []
    a = U[-1]
    u = dot(a,r)
    for b in U:
        v = dot(b,r)
        if u*v<0:
            W.append(tuple(abs(v)*x+abs(u)*y for x,y in zip(a,b)))
        if v>=0: W.append(b)
        a,u = b,v
    return tuple(W)
@lru_cache(None)
def regions(A,m,mode):
    H = [(1,-1,0),(0,1,-1),(0,0,1),(2,-3,-5)]
    choices = [[(2,-6,-3)],[(2,-6,3)],[(2,-6,3),(2,-3,-6)]][mode]
    out = []
    for o in permutations(A):
        for s in product((-1,1),repeat=3):
            D = tuple(sc(k,r) for k,r in zip(s,o))
            for t in choices:
                R = mul(H+[t],D)+((D[0][0]-m,*D[0][1:]),)
                U = V
                for r in R: U = cut(U,r)
                if U: out.append(R)
    return out
def keep(L,A,m,mode):
    W = []
    for R in regions(A,m,mode):
        for U in L:
            for r in R: U = cut(U,r)
            if U and all(any(dot(r,v)>0 for v in U) for r in R[2:5]+(I[2],)):
                W.append(U)
    return W
for mode,S in enumerate(({1,2,4},{0},{3,5,6})):
    for r in residues(7,S):
        J = [A for A in P if all(x%7==0 for x in mv(A,r))]
        U = keep([V],I,1,0 if B not in J else mode)
        for A in J: U = keep(U,A,7,mode)
        for t in residues(5,{1,4}):
            if mode==0 and t==(1,0,0): continue
            W = U
            for A in [I]+J:
                for C in Q:
                    D = mul(C,A)
                    if W and all(x%5==0 for x in mv(D,t)):
                        W = keep(W,D,5 if A==I else 35,mode)
            assert not W,(r,t)
print('ok')
~~~

The output is `ok`. The program omits cases with both of the last two coordinates divisible by 5 only in the first class. In the other two classes it directly rules out even those cases.

### Third condition, $n$ has a nontrivial square factor

Continue to assume $n\equiv1\pmod3,\ 49\nmid n$. Take an odd prime $p$ with $p^2\mid n$, necessarily $p\ne3,7$. Represent $n/p^2\equiv3\pmod8$ as a sum of three squares of positive odd integers, ordering the roots $x\ge y\ge z$. If scaling directly by $p$ still fails, then $2x>3y+5z$.

Take $a^2+b^2+c^2+d^2=p$. In this section these four letters serve only as matrix parameters. Use
```math
R=\begin{pmatrix}
a^2+b^2-c^2-d^2&2(bc-ad)&2(bd+ac)\\[0pt]
2(bc+ad)&a^2+c^2-b^2-d^2&2(cd-ab)\\[0pt]
2(bd-ac)&2(cd+ab)&a^2+d^2-b^2-c^2
\end{pmatrix}.
```
We have $R^{\mathsf T}R=p^2I$. The direction check below shows that we can choose the parameters so that for every input satisfying $2x\ge3y+5z$, a suitable signed permutation followed by multiplication by $R$ gives an output whose sorted absolute values $X\ge Y\ge Z$ satisfy
```math
2X<3Y+5Z.
```
The output gives three odd roots representing $n$, contradicting (6).

**Reducing infinitely many primes to a single check.** If $p\ge2000$ choose an integer in
```math
\frac{2\sqrt p}{\sqrt5}\le a\le\frac{20\sqrt p}{\sqrt{449}}
```
choosing an even integer for $p\equiv1\pmod4$ and an odd integer for $p\equiv3\pmod4$. The interval has length greater than 2 and $p-a^2\equiv1,2\pmod4$, so the three-square theorem gives $b\ge c\ge d\ge0$. Thus
```math
49a^2\le400(b^2+c^2+d^2)\le100a^2 .
```
Check all real parameters in this range. For each odd prime below 2000 choose one set of parameters, using this range directly whenever possible.

Scale $(a,b,c,d)$ and $(x,y,z)$ separately to make $x=a$, then scale both together to set the first coordinate to the fixed value in the program. It suffices to enclose the remaining five quantities in closed intervals with integer endpoints. If the absolute values of the three output coordinates lie in $[L_i,H_i]$ respectively, it suffices to check for each $i$ and the other two indices $j,k$ that
```math
2H_i<3(L_j+L_k)+2\min(L_j,L_k).
```
Taking $i$ to be the index of the actual largest coordinate gives the desired result. The verification below uses exact integers and subdivides the longest interval on failure. The halves meet at the midpoint, so the check covers noninteger values and all boundaries as well.

~~~python
from itertools import permutations, product
from math import isqrt

# In R, a is fixed and b, c and d range over closed intervals of nonnegative numbers.
def matrix(a,b,c,d):
    def diag(x,y,z):
        return (a*a+x[0]**2-y[1]**2-z[1]**2,
                a*a+x[1]**2-y[0]**2-z[0]**2)
    def pair(x,y,z):
        u,v = x[0]*y[0],x[1]*y[1]
        return (2*(u-a*z[1]),2*(v-a*z[0])), (2*(u+a*z[0]),2*(v+a*z[1]))
    f,g = pair(b,c,d)
    h,i = pair(b,d,c)
    j,k = pair(c,d,b)
    return ((diag(b,c,d),f,i),(g,diag(c,b,d),j),(h,k,diag(d,b,c)))

def inside(M,a,y,z):
    for i,j,k in permutations(range(3)):
        for s,t in product((1,-1),repeat=2):
            A = []
            for row in M:
                L,H = (a*v for v in row[i])
                for idx,sign,(lo,hi) in ((j,s,y),(k,t,z)):
                    u,v = row[idx]
                    if sign<0: u,v = -v,-u
                    L += u*(lo if u>=0 else hi)
                    H += v*(hi if v>=0 else lo)
                A.append((max(0,L,-H),max(-L,H)))
            if all(2*X[1]<3*(Y[0]+Z[0])+2*min(Y[0],Z[0])
                   for X,Y,Z in (A,A[1:]+A[:1],A[2:]+A[:2])):
                return True
    return False

def cover(a,B,depth,wide):
    b,c,d,y,z = B
    if z[0]>y[1] or 3*y[0]+5*z[0]>2*a: return True
    if wide:
        if c[0]>b[1] or d[0]>min(b[1],c[1]): return True
        ss = [400*sum(u[i]**2 for u in (b,c,d)) for i in (0,1)]
        if ss[0]>100*a*a or ss[1]<49*a*a: return True
    if inside(matrix(a,b,c,d),a,y,z): return True
    if depth==0: return False
    k = max(range(0 if wide else 3,5),key=lambda i:B[i][1]-B[i][0])
    u,v = B[k]
    w = (u+v)//2
    return all(cover(a,B[:k]+[T]+B[k+1:],depth-1,wide)
               for T in ((u,w),(w,v)))

A = 1<<16
assert cover(A,[(0,A)]*5,50,True)
def small(p):
    for a in range(isqrt(p),0,-1):
        n = p-a*a
        if n%8 not in (0,4,7) and 49*a*a<=400*n<=100*a*a: return True
    for a in range(isqrt(p),0,-1):
        n = p-a*a
        for b in range(isqrt(n),-1,-1):
            for c in range(isqrt(n-b*b),-1,-1):
                d = isqrt(n-b*b-c*c)
                if b*b+c*c+d*d!=n: continue
                B = [(u<<12,u<<12) for u in (b,c,d)]+[(0,a<<12)]*2
                if cover(a<<12,B,24,False): return True
    return False
P = [p for p in range(3,2000,2) if all(p%i for i in range(2,isqrt(p)+1))]
assert all(small(p) for p in P)
print(len(P),'ok')
~~~

The output is `302 ok`. This proves (1).

### Counting uncovered parameters

The substitution $a=7k+1$ gives $n=8k+3$. Any $n$ not covered by (1) must be squarefree and satisfy $n\equiv19\pmod{24}$ and $`n\bmod5\in\{0,2,3\}`$. Within $n\equiv3\pmod8$ the relative density of these restrictions is
```math
\frac13\cdot\frac{14}{25}\prod_{p\ge7,\ p\ {\mathrm{prime}}}(1-p^{-2})
=\frac7{4\pi^2}.
```
There are 14 residues modulo 25 because among the five residues that are 0 modulo 5 we must exclude 0 modulo 25. For the product first apply the Chinese remainder theorem to finitely many primes, then use $\sum_{p>Y}p^{-2}$ to control the tail. This computes the proportion left uncovered by these sufficient conditions alone and does not imply the existence of counterexamples.

[Joint requirements](four-values-suffice-for-minimum-exceptions.md) · [How evenly can four exceptions be distributed?](../08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md) · [Trade-offs among three statistics](../../04-structure/simultaneous-constraints.md)
