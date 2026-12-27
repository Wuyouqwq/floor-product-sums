# A positive-root criterion for three terms on the square-root-of-3 lattice

Write the positive lattice coordinates as $b_i/\sqrt3$. Let $H_3(3n+j)=3\binom n2+nj$, where $0\le j<3$. Given a nonnegative deficit $h\ge0$, we seek positive integer numerators $b_i$ satisfying
```math
W=\sum_i b_i\equiv j\pmod3,\qquad H_3(W)-\sum_{i \lt k}\lfloor b_i b_k/3\rfloor=h.
```

**The four-term constructions for all three residues can share three numerators.** For fixed $h$ first choose three numerators, then use $j$ to decide whether to append 1 or 2. All four terms may be distinct in this construction. A separate proof gives [four terms with at most three distinct numerators](root-3-four-term-construction.md) for every $h$.

**Sufficient conditions for three terms.** Each row applies to the residues in its right column.

| Condition on $h$ | Applicable $j$ |
|---|---|
| $3\mid h$ | $0$ |
| $h\equiv0,2\pmod5$ | $0$ |
| $h\equiv3\pmod{25}$ | $0$ |
| $h\equiv11\pmod{25}$ | $0,1,2$ |
| $h\equiv19\pmod{25}$ | $1,2$ |
| $h\equiv91\pmod{243}$ | $0$ |
| $h\equiv92\pmod{243}$ | $1,2$ |

We prove the conditions in the table and give generalizations below. For deficits outside the table, see also the [square-factor criterion](root-3-square-factor-criterion.md) and the [small-prime criterion at the end of the four-term proof](root-3-four-term-construction.md).

## 1. A single three-square representation for all three residues

Put $t_i=2b_i-3$. Suppose exactly $s$ of the three $t_i$ are not divisible by 3. We have $b_i\equiv-t_i\pmod3$. The identity
```math
24h=\sum_{i=1}^3 t_i^2-27+4j(3-j)+8\sum_{i \lt k}(b_ib_k\bmod3)
```
gives the following table directly. We take three positive odd roots $t_i$ and use the numerators $(t_i+3)/2$. The symbols $+$ and $-$ denote residues $1$ and $-1$ of the positive roots modulo 3, respectively. They do not indicate the signs of the roots.

| $s$ | Nonzero residues | $j$ | Sum of squares |
|---:|---|---|---|
| 0 | None | 0 | $24h+27$ |
| 1 | $+$ or $-$ | 2 or 1 | $24h+19$ |
| 2 | $+-$, $++$, $--$ | 0, 1, 2 respectively | $24h+11$ |
| 3 | $+++$ or $---$ | 0 | $24h+3$ |
| 3 | $++-$ or $+--$ | 2 or 1 | $24h-21$ |

By [Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html) every positive integer $8k+3$ is a sum of three squares. Reduction modulo 8 shows that all three roots are odd. Take absolute values before considering their residues.

For $24h+19$ exactly one root is not divisible by 3. Take the resulting three numerators and denote the nonzero numerator residue by $r$. Append $c=(j-r)\bmod3$, omitting it if zero. Indeed, the first two numerators are multiples of 3, so pairing them with the new term incurs no rounding loss. For the remaining residue we have $H_3(r+c)=\lfloor rc/3\rfloor$ since $`r,c\in\{0,1,2\}`$. Hence adjusting the residue leaves $h$ unchanged.

If $h=3k$ and $j=0$, take a three-square representation of $8k+3$ and multiply each root by 3 to obtain the first row of the table.

## 2. Controlling the residues of positive roots with Pythagorean triples

Take positive integers $L,A,B$ satisfying
```math
A^2+B^2=L^2,\quad L\text{ odd},\quad A \lt B,\quad
(A,B,L)\equiv(0,1,-1)\pmod3.
```
Each of the following conditions then gives a construction with **at most three exceptional entries**.

| Divisibility condition | Possible choices of $j$ |
|---|---|
| $L^2\mid24h+3$ | 0 |
| $L^2\mid24h+11$ | 0, 1, 2 |
| $L^2\mid24h+19$ | 1, 2 |

For example, $(A,B,L)=(3,4,5)$ gives the three rows modulo 25 at the start, and $(9,40,41)$ gives three more rows modulo 1681. Taking $a=3k+2,\ b=a-1$, the triple $(a^2-b^2,2ab,a^2+b^2)$ satisfies the conditions for every $k\ge0$.

**Proof.** Let $N$ denote the dividend in the table. Write $N/L^2$ as a sum of squares of three positive odd integers $x,y,z$. Since $L^2\equiv1\pmod{24}$, the number of roots not divisible by 3 matches the target, except that for $N=24h+3$ we must also ensure that the roots are not all divisible by 3.

In this case, if all three are divisible by 3, first divide out the highest common power of 3. For roots $u_i$ not all divisible by 3, choose $`\epsilon_i\in\{-1,1\}`$ so that $S=\sum\epsilon_i u_i\not\equiv0\pmod3$. It suffices to reverse the sign of one nonzero residue if necessary. The transformation
```math
u_i\longmapsto |2S-3\epsilon_i u_i|
```
multiplies the sum of squares by 9, leaving three positive odd roots, none divisible by 3. Repeating this step restores the original sum of squares.

We may now permute the three roots arbitrarily and choose among the transformations below. Each multiplies the sum of squares by $L^2$. Since $A,B$ have opposite parity, all outputs are positive odd integers.

1. $(Lx,Ly,Lz)$ negates every nonzero residue.
2. If $x$ has residue $\sigma=\pm1$ and $3\mid y$, take
   $`\displaystyle (|Ax-By|,\ Bx+Ay,\ Lz).`$
   The first two residues are $0,\sigma$ and the last is negated.
3. If $x\ge y$ and both have residue $\sigma=\pm1$, take
   $`\displaystyle (Ax+By,\ Bx-Ay,\ Lz).`$
   Since $B>A$, the second root is strictly positive. The first two residues remain $\sigma,\sigma$ and the last is negated.

With one nonzero residue, transformations 1 and 2 allow either choice. With two equal nonzero residues, transformations 1 and 3 give the two equal-residue patterns, while transformation 2 gives opposite residues. If the two residues are initially opposite, transformation 1 keeps them opposite. Pair each unit root in turn with the root divisible by 3 and apply transformation 2 to obtain the other two patterns. With three nonzero residues, transformation 1 suffices if they are all equal. If one differs, apply transformation 3 to the matching pair to make all three residues equal. The table in Section 1 now gives the result.

## 3. Three multiplications by 9 prescribe the residue of the numerator sum

Two more results hold without an upper cutoff and require at most three exceptional entries.

| Condition on $h$ | Applicable $j$ |
|---|---|
| $h\equiv91\pmod{243}$ | $0$ |
| $h\equiv92\pmod{243}$ | $1,2$ |

Take $N=24h+3$ in the first row and $N=24h-21$ in the second. Both are positive integers of the form $8k+3$ divisible by $9^3$. Write $N/9^3$ as the sum of three positive odd squares and use the preceding section to ensure at least one root is not divisible by 3.

**Lemma.** Given any three positive odd integers $x\ge y\ge z$ not all divisible by 3, put $u=(x,y,z)$. Apply the following transformation three times in succession, choosing the signs afresh each time and taking absolute values only at the end.
```math
T_p(u)_i=2(p_1u_1+p_2u_2+p_3u_3)-3p_i u_i,
\quad p\in\{(1,\pm1,\pm1)\}.
```
One can arrange that none of the three final positive roots is divisible by 3 and that the negative of their sum has any prescribed residue $j$ modulo 3.

Each step multiplies the sum of squares by 9 and keeps all three roots odd. The lemma and the table in Section 1 therefore give the two rows immediately.

**Finite certificate.** Classify inputs by $u\bmod3$ and normalize their directions to $(1,y/x,z/x)$. These directions lie in the triangle with vertices $(1,0,0),(1,1,0),(1,1,1)$. Subdivide each triangle into four by joining the midpoints of its edges. Three rounds give 64 small triangles. Each sequence of transformations defines an integer matrix $Q$. If each row of $Q$ has the same strict sign at all three vertices of a small triangle, its sign is determined throughout that triangle. The three rows give the same residue $(Qu)_1\bmod3$. The following program uses only integer arithmetic at the vertices and covers all real directions, including the edges of each small triangle. Doubling every vertex at each subdivision preserves all signs.

~~~python
from itertools import product

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def move(Q,p):
    S = [2*dot(p,c) for c in zip(*Q)]
    return [tuple(s-3*q*t for s,t in zip(S,row)) for q,row in zip(p,Q)]

def split(v):
    a,b,c = [tuple(2*x for x in w) for w in v]
    f,g,l = [tuple(x+y for x,y in zip(v[i],v[(i+1)%3])) for i in range(3)]
    return [(a,f,l),(b,g,f),(c,l,g),(f,g,l)]

P = [(1,a,b) for a,b in product((-1,1),repeat=2)]
maps = [[(1,0,0),(0,1,0),(0,0,1)]]
cells = [[(1,0,0),(1,1,0),(1,1,1)]]
for _ in range(3):
    maps = [move(Q,p) for Q in maps for p in P]
    cells = [w for v in cells for w in split(v)]

checks = 0
for v in cells:
    signs = []
    for Q in maps:
        s = 0
        for row in Q:
            a = [dot(row,w) for w in v]
            if min(a)>0: s += 1
            elif max(a)<0: s -= 1
            else: break
        else:
            signs.append((Q[0],s))
    for r in product(range(3),repeat=3):
        if not any(r): continue
        ok = {(-s*dot(t,r))%3 for t,s in signs if dot(t,r)%3}
        assert ok == {0,1,2}
        checks += 1
print(checks)
~~~

The output is 1664, namely $64\cdot26$. The certificate covers directions and residues independently of any search bound on $h$.

## 4. Two different reflections cover the full residue classes modulo 5

**Theorem.** For $j=0$, every $h\equiv0,2\pmod5$ requires at most three exceptional entries.

We prove a separate result on three squares. Let $N$ be a positive integer with
```math
N\equiv11\pmod{24},\qquad N\equiv\pm1\pmod5.
```
Except for $N=11,59$, there exist three positive odd integers whose squares sum to $N$, two with residues $1,-1$ modulo 3 respectively and the third divisible by 3. Taking $N=24h+11$ proves the desired result. The two small values correspond to $h=0,2$, for which we may take the empty list and $(5,1)$ respectively.

### 1. Starting from a primitive representation

Primitive means that the three roots have greatest common divisor 1. Write $N$ as a squarefree integer $m$ times an odd square. Since $m\equiv3\pmod8$, first use the [three-square theorem](https://isa-afp.org/entries/Three_Squares.html) to represent $m$. The representation is automatically primitive. We show how to preserve primitivity each time we multiply the sum of squares by the square $\ell^2$ of an odd prime.

By the [four-square theorem](https://isa-afp.org/entries/Three_Squares.html) write $\ell=a^2+u\cdot u$ with $u\in\mathbb Z^3$, choosing $a\ne0$. On a vector $v$ use the integer linear transformation
```math
F(v)=(a^2-u\cdot u)v+2(u\cdot v)u+2a(u\times v).
```
Direct expansion gives $F^\mathsf TF=\ell^2I$ and $\operatorname{tr}F=4a^2-\ell\not\equiv0\pmod\ell$. The signed permutations of the original primitive triple span the whole space modulo $\ell$. Indeed, reversing the sign of a nonzero coordinate and taking the difference isolates that coordinate. Thus we can choose an input for which the output coordinates are not all divisible by $\ell$. At other primes $F$ is invertible, so the output remains primitive. Repeat until the norm is $N$.

### 2. Suppose all triples of positive roots fail

Reduction modulo 3 shows that exactly two positive roots are not divisible by 3. If no desired representation exists, we can write each triple of positive roots as $v=(x,y,z)^\mathsf T$ with
```math
x\equiv y\equiv\sigma\in\{1,-1\},\qquad z\equiv0\pmod3.
```
Reduce the triple modulo 5 and multiply by a nonzero scalar to make the first nonzero coordinate 1. Record the resulting vector as three digits, called the label of the triple.

**Restrictions from denominator 5.** For any two coordinates $a,b$, if $5\mid3a+4sb$ with $s=\pm1$, the transformation
```math
(a,b)\longmapsto\left(\frac{3a+4sb}{5},\frac{3b-4sa}{5}\right)
```
gives two integers with unchanged sum of squares. After taking absolute values the nonzero residues must still agree. Modulo 3 the two residues before taking absolute values are $-sb,sa$ respectively. Hence the following restrictions hold.

- For $(a,b)=(x,y)$, if $s=1$ then $4x>3y$, and if $s=-1$ then $4y>3x$.
- For $(a,b)=(x,z)$ or $(y,z)$, if $s=1$ then $3z>4a$. If $s=-1$ we always succeed, contrary to the assumption.

It suffices to enumerate triples modulo 5. Together with $N\equiv\pm1\pmod5$ this leaves just the six labels below.

**Reflections of denominator 3.** Take $p=(1,-1,e)^\mathsf T$ with $e=\pm1$. Since $p^\mathsf Tv$ is divisible by 3, the vector
```math
v'=(3I-2pp^\mathsf T)v/3
```
is an integer representation with unchanged sum of squares. Put $q\equiv(p^\mathsf Tv/3)/\sigma\pmod3$. The residues of $v'$ before taking absolute values are
```math
\sigma(1+q,1-q,eq)\pmod3.
```
Keep the two nonzero residues in their original relative order, move the entry divisible by 3 to the end and finally take absolute values. If the positive roots still fail, write the new vector as $Mv/3$. The table selects $e$ according to the label. Enumerating the three possible $q$ and eight sign patterns and checking the denominator-5 restrictions before and after the transformation gives all possible transitions. An empty row means that the desired positive roots must be attainable in that state.

| Label | $e$ | New label and matrix |
|---|---|---|
| 001 | $+$ | $134$ with $P$ or $A$ |
| 113 | $-$ | $113$, $R$ |
| 121 | $+$ | None |
| 133 | $-$ | None |
| 123 | $+$ | $001$ with $A$ or $A'$ |
| 134 | $+$ | $123$ with $B$, or $133$ |

Here the matrices are
```math
\begin{aligned}
P&=\begin{pmatrix}1&2&-2\\2&-2&-1\\2&1&2\end{pmatrix},
&A&=\begin{pmatrix}2&1&2\\-2&2&1\\1&2&-2\end{pmatrix},\\[0pt]
R&=\begin{pmatrix}-2&-1&2\\2&-2&1\\1&2&2\end{pmatrix},
&B&=\begin{pmatrix}1&2&-2\\2&1&2\\2&-2&-1\end{pmatrix}.
\end{aligned}
```
Obtain $A'$ by negating the last row of $A$. An edge to $133$ terminates at the very next step, so its matrix need not be recorded.

### 3. Both cycles force the vector onto a line

If failure persists, we can apply the transformations in the table indefinitely. Besides the loop at $113$, only the following cycle remains.
```math
001\longrightarrow134\longrightarrow123\longrightarrow001.
```
Starting at $001$, we cannot apply $P$ followed by $B$, since the first entry of $BPv$ is $x-4y-8z<0$. Here we use the fact that label $001$ forces $4y>3x$. Starting at $134$, we cannot apply $B$ followed by $A'$, since the last entry of $A'Bv$ is $-x-8y-4z<0$. The transformations for one complete turn around the two cycles are therefore
```math
R/3,\qquad
D/27,\quad D=ABA=\begin{pmatrix}10&2&25\\23&10&-10\\-10&25&2\end{pmatrix}.
```

Both are orthogonal matrices of determinant 1, with fixed axes spanned by $(1,1,3)$ and $(5,5,3)$ respectively. For the two rotations $2\cos\theta$ equals $-5/3$ and $-5/27$ respectively, given by the trace minus 1. Since rational algebraic integers are integers, $e^{i\theta}$ cannot be a root of unity. Hence a vector off the axis can never recur under repeated rotation.

There are only finitely many integer vectors of fixed sum of squares, so a vector on a cycle must recur. Every step preserves primitivity, since only 3 or 5 occur in denominators, the transformations are invertible at the other primes and $N$ is coprime to 15. Thus the primitive vector must be a primitive direction on one of the two axes. This gives $N=11$ or $59$, as claimed.

### 4. Checking the transition table

Each edge requires checking just one system of strict homogeneous linear inequalities $Hv>0$, including $v_i>0$. Intersect the closed cone $Hv\ge0$ with the plane where $\sum v_i$ equals 1 to obtain a bounded polygon. If the strict inequalities have a solution, each row is strictly positive at some vertex. The direction of each vertex is the cross product of two boundary-plane normals, up to sign. Conversely, summing these nonnegative feasible directions gives a strict solution. The following integer program produces seven candidate transitions. At each of $001$ and $123$ two transitions have the same destination but different matrices.

~~~python
from itertools import product,combinations

I = [(1,0,0),(0,1,0),(0,0,1)]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def mv(M,v): return tuple(dot(r,v) for r in M)
def mm(A,B): return tuple(mv(list(zip(*B)),r) for r in A)
def proj(v):
    k = pow(next(x for x in v if x%5),-1,5)
    return ''.join(str(x*k%5) for x in v)
def viable(rows):
    rays=[]
    for a,b in combinations(rows,2):
        for s in (1,-1):
            v=tuple(s*(a[i-2]*b[i-1]-a[i-1]*b[i-2]) for i in range(3))
            if min(mv(rows,v))>=0: rays.append(v)
    return all(any(dot(r,v)>0 for v in rays) for r in rows)

cells={}
for v in product(range(5),repeat=3):
    if dot(v,v)%5 not in (1,4): continue
    H=I.copy()
    for i,j in combinations(range(3),2):
        for s in (1,-1):
            if (3*v[i]+4*s*v[j])%5: continue
            if j==2:
                H.append(tuple(-4*a+3*b for a,b in zip(I[i],I[j]))
                         if s==1 else (0,0,0))
            else:
                H.append((4,-3,0) if s==1 else (-3,4,0))
    if viable(H): cells[proj(v)]=H
E={'001':1,'113':-1,'121':1,'133':-1,'123':1,'134':1}
assert set(cells)==set(E)
for k in sorted(cells):
    e=E[k]
    p=(1,-1,e)
    F=[tuple(3*a-2*t*b for a,b in zip(row,p)) for t,row in zip(p,I)]
    for q in range(3):
        r=((1+q)%3,(1-q)%3,e*q%3)
        order=sorted(range(3),key=lambda i:r[i]==0)
        for sg in product((1,-1),repeat=3):
            if (sg[0]*r[order[0]]-sg[1]*r[order[1]])%3: continue
            M=[tuple(s*x for x in F[i]) for i,s in zip(order,sg)]
            u=proj(mv(M,tuple(map(int,k))))
            if u in cells and viable(cells[k]+list(mm(cells[u],M))):
                print(k,u,M)
~~~

[Trade-offs for three terms](../../04-structure/simultaneous-constraints.md) · [Attaining the minimum number of exceptions with at most four distinct positive values](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) · [Four-term constructions for all denominators](../08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md)
