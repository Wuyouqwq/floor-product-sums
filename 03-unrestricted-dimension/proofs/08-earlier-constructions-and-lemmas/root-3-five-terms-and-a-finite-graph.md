# A five-entry construction and a finite graph on the lattice with denominator √3

**Five-entry construction.** If target $M$ has minimum sum $p/\sqrt3$, there is an exact optimizer with at most five entries different from $\sqrt3$, taking at most three distinct values among them. Divide the numerators constructed below by $\sqrt3$ and append copies of $\sqrt3$ as needed. See the [remainder theorem](../../02-counts-and-inverse-questions/recurring-counts.md).

The [four-entry construction](../07-three-and-four-term-constructions/root-3-four-term-construction.md) has reduced the bound to four entries while still allowing at most three distinct exceptional values. The [three-entry construction](../07-three-and-four-term-constructions/root-3-positive-root-criterion.md) gives sufficient conditions for some deficits. The five-entry proof here chooses between two ternary quadratic forms according to $h\bmod5$.

Set $H_3(3n+j)=3\binom n2+nj$ for $0\le j<3$.

**Theorem.** For every $j=0,1,2$ and every integer $h\ge0$, we can choose at most five positive integer numerators taking at most three distinct values and satisfying
```math
W=\sum_i b_i\equiv j\pmod3,\qquad
H_3(W)-\sum_{i \lt k}\left\lfloor\frac{b_i b_k}3\right\rfloor=h .
```
The empty list is allowed. Numerators equal to 3 can always be counted among the main entries.

The verification splits into two ranges of deficits. For $0\le h\le740$ the last part of the program in Section 6 directly verifies that at most three numerators suffice. For $h>740$ Sections 1 and 2 choose the construction and a primitive starting point. Sections 3–5 use transitions of directions and congruences to confine possible counterexamples to a finite range. Section 6 gives the complete integer verification program.

## 1. Six constructions

With $m$ numerators, put $t_i=2b_i-3$ and $E=\sum_{i<k}(b_ib_k\bmod3)$. Since $6H_3(W)=W(W-3)+j(3-j)$, the required relation is equivalent to the congruence for the numerator sum together with
```math
24h=\sum_i t_i^2-9m+4j(3-j)+8E. \tag{1}
```
We construct positive odd $t_i$ and take $b_i=(3+t_i)/2$, so $b_i\equiv-t_i\pmod3$.

Write $Q_d(x,y,z)=x^2+y^2+dz^2$ for $d=1,3$. From here on consider only $h>740$. The column $N$ gives the number to be represented by $Q_d$, and the last column gives the parameter used in the program.

| $j$ | $h\bmod5$ | $d$ | $N$ | Multiplicities of $t_i$ | Parameter |
|---|---|---:|---|---|---|
| 0 | 2 | 1 | $24h+11$ | $1,1,1$ | S |
| 0 | 3, 4 | 1 | $12h-22$ | $1,1,2$ | S |
| 0 | 0, 1 | 3 | $24h-67$ | $1,1,3$ | 2 |
| 1, 2 | 1, 2 | 3 | $24h-11$ | $1,1,3$ | $-1$ |
| 1, 2 | 3 | 3 | $24h-35$ | $1,1,3$ | 1 |
| 1, 2 | 0, 4 | 3 | $24h+37$ | $1,1,3$ | 0 |

**Goal for S.** Mark the third coordinate in a three-square representation. For $N=24h+11$ all roots are odd, and any one can be marked. For $N=12h-22$, since $N\equiv2\pmod4$, exactly one root is even. Mark that root. In both rows $N$ is 2 modulo 3, so exactly one root is divisible by 3. Take absolute values, writing $B$ for this root and $A,Z$ for the others. We need an ordering of $A,Z$ satisfying the following conditions.

- $A\equiv-Z\not\equiv0\pmod3$ and $A>B$.
- One of $A,B$ is marked.

In the first row take $t_i=A,B,Z$ directly. The numerator residues are $0,1,2$ and $E=2$. In the second row take
```math
t_i=A+B,\ A-B,\ Z,\ Z .
```
Here $A,B$ have opposite parity and $Z$ is odd, so all four entries are positive and odd. The first two and last two entries have opposite residues modulo 3, giving numerator residues $1,1,2,2$ and $E=10$. Also $\sum t_i^2=2N$. Both rows satisfy (1) by substitution.

**Goal for $d=3$.** Choose positive odd $x,y,z$ and put $t_i=x,y,z,z,z$. For parameter 2 require $x\equiv-y\not\equiv0\pmod3$ and $3\nmid z$. The numerator residues are then four ones and a two or four twos and a one, with $E=14$.

Write the remaining three parameters as $\eta=-1,1,0$. Require the first two coordinates of $j(x,y,z)\bmod3$ to be $0,-1$ in either order and the last to be $\eta$. Since $j^2\equiv1\pmod3$, the numerator residues are $0,j,-j\eta,-j\eta,-j\eta$, with $E$ equal to $6,9,0$, respectively. Equation (1) verifies the last three rows of the table.

## 2. A primitive starting point for every row

A representation is primitive if the three coordinates have greatest common divisor 1. Write $N=ns^2$ with $n$ squarefree. Throughout the table $4\nmid N$ and $3\nmid N$, so $n\equiv N\pmod{24}$. For $d=1$ the residue $n\bmod8$ is one of $2,3,6$, and [Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html) gives a representation. For $d=3$ we have $n\equiv5\pmod8$. By [Dickson's theorem as quoted by Meng and Sun on p. 243, equation (4.2)](https://www.impan.pl/shop/publication/transaction/download/product/92360#page=15), the nonnegative integers missed by $Q_3$ are precisely $9^a(9b+6)$, so a representation exists here too. Every vector representing $n$ is automatically primitive.

For $d=3$ we can also make all three roots odd. If they are not already odd, inspection modulo 8 shows that after interchanging the first two entries if necessary, $y$ is odd, $x,z$ are even and $x/2,z/2$ have opposite parity. Take
```math
(x,z)\longmapsto ((x+3ez)/2,(x-ez)/2),\qquad e=\pm1, \tag{2}
```
In this case $e=1$ gives an all-odd representation. If $x,z$ are both odd, exactly one choice of $e$ keeps both entries odd.

**Restoring one prime square at a time.** For a prime $\ell\mid s$ take $\ell=a^2+b^2+d(c^2+f^2)$ with $a\ne0$. For $d=1$, if $\ell\not\equiv7\pmod8$, apply the three-square theorem to $\ell$ and append a zero. If $\ell\equiv7\pmod8$, apply it to $\ell-1$, which is 6 modulo 8, and append a one. Reorder to ensure $a\ne0$. For $d=3$ use Dickson's theorem above with $f=0$. Since $\ell\ne3$, we can interchange $a,b$ to ensure $a\ne0$. Put
```math
J=\operatorname{diag}(1,1,d),\quad
S=\begin{pmatrix}0&-b&dc\\b&0&-df\\-c&f&0\end{pmatrix},
\qquad F=\ell I+2aS+2S^2 .
```
From $S^\mathsf TJ=-JS$ and $S^3=-(\ell-a^2)S$ we obtain
```math
F^\mathsf TJF=\ell^2J,\qquad F\equiv I\pmod2,\qquad
\operatorname{tr}F=4a^2-\ell\not\equiv0\pmod\ell.
```

For $d=1$ the signed permutations of a primitive vector span the whole space modulo $\ell$. Indeed, changing the sign of a nonzero coordinate and taking the difference isolates it. For $d=3$ first arrange that both $z$ and at least one of $x,y$ are nonzero modulo $\ell$. If this fails, choose a pair $(x,z)$ or $(y,z)$ with exactly one entry nonzero modulo $\ell$ and apply the all-odd transformation (2). Since $\ell\ne2,3$ both entries become nonzero, and this transformation is invertible at every odd prime. Sign changes and interchange of the first two entries now suffice to span the whole space.

Thus we can choose an input whose image under $F$ is not divisible in every coordinate by $\ell$. At all other primes $F$ is invertible, so the output remains primitive. Restoring all prime squares in succession gives a primitive starting point.

## 3. Two iterations preserving the quadratic form

Suppose some row has no representation satisfying the requirements. Write $u$ for the current integer vector in the actual iteration. The iterations below preserve primitivity throughout. At each step the denominator has only one prime factor, coprime to $N$. Only finitely many integer vectors have fixed norm $N$, so the actual sequence eventually enters a cycle. We need consider only vectors on the cycle.

**Transformation with denominator 3 for S.** Retain the coordinate signs. Initially choose signs so that the two units modulo 3 have opposite residues and interchange the first two entries so that the root divisible by 3 is outside the second position. Then $3\mid\sum u_i$. Put $\mathbf 1=(1,1,1)^\mathsf T$ and
```math
w=(3I-2\mathbf 1\mathbf 1^\mathsf T)u/3 .
```
This reflection gives an integer vector, preserves the sum of squares and satisfies $\sum w_i=-\sum u_i$. Negate the unique coordinate of $w$ divisible by 3. If it is second, interchange the first two entries. This preserves the mark and allows the iteration to continue. Write the three updates as $u'=T_i u/3$, where $i=0,1,2$ indicates which coordinate is negated. The label $r$ records only the position vanishing modulo 3 and takes values 0 or 2. Represent the corresponding residue vectors by $(0,1,-1)$ or $(1,-1,0)$, since simultaneous negation has no effect on the goal.

**Transformation with denominator 2 for $d=3$.** Always take a positive all-odd representation. Apply the all-odd transformation (2) to $(x,z)$, take absolute values and move the original $y$ to the first position. This step has the form $u'=T_i u/2$, with the four choices of $T_i u$ given in order by
```math
(2y,x+3z,x-z),\quad (2y,x+3z,z-x),\quad
(2y,x-3z,x+z),\quad (2y,3z-x,x+z).
```
Put $r=u\bmod3$ for parameter 2 or $r=ju\bmod3$ for parameters $-1,1,0$. Each update gives $-T_i r\bmod3$. The program allows all branches giving positive output, relaxing the parity conditions.

## 4. Direction constraints with denominator 5 and the finite graph

In the first two rows $N\bmod5$ is 1 or 4, and in the last four it is 2 or 3. For $m=5^a$ multiply $u\bmod m$ by a unit to make its first coordinate prime to 5 equal to 1. Denote the result by $v$. For either iteration in the previous section the new $v$ is the normalization of $T_i v$. To lift each old label to five times the modulus, add one base-5 digit to each of the other two coordinates.

**Vector directions.** For each $Q_d$ the program lists six integer matrices satisfying $Q_d(Mu)=25Q_d(u)$. For $d=1$ they use $(3,4,5)$ to rotate a pair of coordinates, preserving the parity of each coordinate. For $d=3$ they take all-odd vectors to all-odd vectors. We may apply these matrices successively. Continue to write $M$ for a product, with corresponding denominator $n=5^l\le m$, including $M=I,n=1$. Use only paths satisfying divisibility at each step and for which no nonempty product is entrywise divisible by 5. To decide whether $Mu/n$ is an integer vector, we need only test $Mv\equiv0\pmod n$.

When applicable, the label modulo 3 becomes $g=nMr\bmod3$ since $n^{-1}\equiv n\pmod3$. For S use the corresponding triple to represent $r$ here. Let $f_i$ be the dot product of row $i$ of $M$ with $u$. Below we try both signs $s=\pm1$ and use $0,\pm1$ as residue representatives.

- For S let $g_k=0$ and denote the other two indices by $a,b$. Put $U=sg_a f_a$ and $V=-sg_b f_b$. If $k$ or $a$ is marked, then $V>0$ and $U>|f_k|$ suffice for success. Interchange $U,V$ and $a,b$ and test again.
- For parameter 2, success follows if $g_3\ne0$ and $sg_1f_1>0,-sg_2f_2>0$.
- For parameters $\eta=-1,1,0$, first require $g_3$ and $\eta$ to be both zero or both nonzero. Choose the unique index $i$ among the first two for which $g_i\ne0$. Success follows if $-g_i f_i>0$ and, when $\eta\ne0$, also $\eta g_3f_3>0$.

Each success condition is an intersection of strict homogeneous linear inequalities. The program removes them successively, retaining directions that may fail. No linear form actually tested vanishes, since the entries whose signs are tested are units modulo 3 and the two roots compared in S cannot have equal absolute values.

**Exact clipping.** Represent each direction cone by its extreme rays. For $d=3$ start with the positive octant. For S, simultaneous negation preserves all restrictions, so we need only the four octants with first coordinate positive. At each cut, if $f$ has opposite signs at adjacent vertices $a,b$, the intersection ray is $|f(b)|a+|f(a)|b$. When removing a success region, partition the remainder by the first failed condition. Discard a piece if it has no strictly feasible direction. On every finite segment, the sign and size comparisons along the actual path are strict. Thus we can perturb the real direction to avoid the cutting planes while retaining the congruence labels. Even a zero coordinate whose sign is never tested cannot cause an actual path to be missed.

**Edges of the graph.** For each $(v,r)$ first filter the initial directions. Then enumerate $L$ iteration steps. At each step transform the direction by $T_i$, update the label and remove the success regions. A vertex records the current label and the digits of the preceding $L-1$ steps. For $d=3$ the digit is $i$, and for S it is $r+3i$, where $r$ is the old zero position. The final label and last digit uniquely determine the penultimate label because $T_i$ is invertible modulo $m$ and the digit for S records the old $r$. Each feasible $L$-step path gives an edge from its penultimate vertex to its final vertex. Repeatedly remove edges without predecessors or successors. Every edge of an actual cycle survives. At the next level lift only the surviving labels. Directions can start again from full octants.

| Parameter | Successive moduli | Steps $L$ per level | Surviving labels at each level |
|---|---|---|---|
| S | 25, 125 | 7, 8 | 306, 259 |
| 2 | 25 | 4 | 10 |
| $-1$ | 25, 125, 625 | 9, 9, 9 | 214, 216, 216 |
| 1 | 25, 125, 625, 3125 | 7, 8, 8, 9 | 1690, 686, 580, 526 |
| 0 | 25, 125, 625, 3125, 15625 | 7, 7, 9, 9, 9 | 1492, 644, 592, 540, 574 |

## 5. Bounding candidate deficits using the finite graph

**The final graph for S has 259 vertices and 259 edges, with one successor per vertex.** Along a cycle of length $l$ successively left-multiply by the matrices to obtain $B$, and put $t=3^l$. The matrix $B/t$ is orthogonal. For each cycle the program verifies that $\operatorname{tr}(B)/t$ is nonintegral. If the matrix had finite order, its trace would be both rational and an algebraic integer, a contradiction. Its two nonreal eigenvalues therefore cannot be roots of unity. Repetition of this cycle must eventually reproduce the actual integer vector, which must consequently lie on the real eigenaxis. Take a primitive direction for the eigenvalue $\operatorname{sgn}(\det B)t$ of $B$. Its squared norm is $N$. All candidate values are
```math
11,\ 14,\ 59,\ 86,\ 101,\ 161,\ 266,\ 521.
```
None gives $h>740$.

**The graph for $d=3$ admits branching.** Project $v$ in the final labels to the modulus $m$ in the table below, retain $r$ and remove duplicates. For each label $k=(v,r)$ choose an auxiliary vector $w_k$. Enumerate $1\le a\le(m-1)/2$ with $5\nmid a$, taking the entries of $av\bmod m$ in $[-(m-1)/2,(m-1)/2]$. Among all-odd candidates choose one minimizing $Q_3$ and divide out the common factor. Negative entries are allowed.

For every pair of retained labels connected by some update $T_i$, verify directly that
```math
T_iw_k=\pm2w_{k'}.
```
This check does not even need the earlier restrictions on directions and digits. The last column below is computed from $N=24h+C$.

| Parameter | $m$ | Labels | Edges checked | Maximum $Q_3(w_k)$ | Upper bound on $h$ |
|---|---:|---:|---:|---:|---:|
| 2 | 25 | 10 | 10 | 53 | 5 |
| $-1$ | 625 | 216 | 243 | 2077 | 87 |
| 1 | 625 | 272 | 320 | 2677 | 113 |
| 0 | 3125 | 446 | 560 | 17797 | 740 |

Suppose an actual primitive vector $u$ on a cycle has label $k$. Follow the actual path for $n$ steps and put $R=2^{-n}T_{i_n}\cdots T_{i_1}$. Then $Ru,Rw_k$ are integer vectors. If $u,w_k$ are not collinear,
```math
L=\big[u,\ w_k,\ 3J^{-1}(u\times w_k)\big]
```
is an invertible integer matrix. From $R^\mathsf TJR=J$ and the cross product transformation law,
```math
R\,3J^{-1}(u\times w_k)
=\det(R)\,3J^{-1}\big((Ru)\times(Rw_k)\big).
```
Thus $RL$ has integer entries. Multiplying by the adjugate of $L$ shows that $\det(L)R$ also has integer entries. But the four matrices $T_i$ all reduce modulo 2 to the same nonzero idempotent matrix
```math
\begin{pmatrix}0&0&0\\1&0&1\\1&0&1\end{pmatrix}.
```
Hence $2^n\mid\det(L)$ for every $n$, a contradiction. We must have $u=\pm w_k$, giving $N=Q_3(w_k)$ and proving the bounds in the table.

Finally enumerate $0\le x\le y\le z<70$ directly as three numerators and discard zeros. For every $0\le h\le740$ the program finds all three residues attainable. Together with the preceding bounds this proves the theorem.

## 6. Verification program

Use Python 3.9 or later with assertions enabled. The program denotes S by the parameter pair $d=1$ and `z=None`. For each level it prints $d$, the parameter, the modulus, the step count, the number of cones at the last step, and the numbers of edges and labels after pruning, in that order. Each group ends with the squared norms of the cycle axes or the results of the auxiliary vector checks. The final output is `ok` if all checks pass. It suffices to verify the quadratic form identities on $`\{0,1\}^3`$, since those eight points determine every coefficient.

~~~python
from itertools import product, combinations_with_replacement
from math import gcd

I=((1,0,0),(0,1,0),(0,0,1))
def dot(x,y): return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]
def mv(M,x): return dot(M[0],x),dot(M[1],x),dot(M[2],x)
def mm(M,N):
    A=tuple(zip(*N))
    return tuple(mv(A,r) for r in M)
def mul(c,v): return c*v[0],c*v[1],c*v[2]
def add(v,w,c=1): return tuple(a+c*b for a,b in zip(v,w))
def prim(v):
    d=gcd(*v)
    return v[0]//d,v[1]//d,v[2]//d
def q(v,d): return dot(v,v)+(d-1)*v[2]**2
def mod3(v): return tuple((x+1)%3-1 for x in v)
def proj(v,m):
    c=pow(next(x for x in v if x%5),-1,m)
    return tuple(x*c%m for x in v)

T={1:[],3:[((0,2,0),(1,0,3),(1,0,-1)),
           ((0,2,0),(1,0,3),(-1,0,1)),
           ((0,2,0),(1,0,-3),(1,0,1)),
           ((0,2,0),(-1,0,3),(1,0,1))]}
F={1:[],3:[((3,-4,0),(4,3,0),(0,0,5)),((3,4,0),(4,-3,0),(0,0,5))]}
for a,b in product((-1,1),repeat=2):
    F[3].append(((2,3*a,6*b),(3,2*a,-6*b),(2,-2*a,b)))
for i in range(3):
    M=[add(mul(3,r),(2,2,2),-1) for r in I]
    M[i]=mul(-1,M[i])
    if i==1: M[0],M[1]=M[1],M[0]
    T[1].append(tuple(M))
    for j in range(i+1,3):
        for s in (-4,4):
            A=[mul(5,r) for r in I]
            A[i]=add(mul(3,I[i]),I[j],s)
            A[j]=add(mul(3,I[j]),I[i],-s)
            F[1].append(tuple(A))
for d,b in ((1,3),(3,2)):
    for M in T[d]+F[d]:
        c=b if M in T[d] else 5
        assert all(q(mv(M,x),d)==c*c*q(x,d) for x in product((0,1),repeat=3))
        if M in F[d]: assert all(x%2 for x in mv(M,(1,1,1)))

def cut(P,f):
    a=[dot(x,f) for x in P]
    if max(a)<=0: return ()
    if min(a)>=0: return P
    R=[]
    for j,v in enumerate(P):
        if a[j]*a[j-1]<0:
            R.append(prim(add(mul(abs(a[j]),P[j-1]),v,abs(a[j-1]))))
        if a[j]>=0: R.append(v)
    return tuple(R)
def clip(P,L):
    for f in L:
        P=cut(P,f)
        if not P: break
    return P
def avoid(P,H):
    C=[P]
    for L in H:
        D=[]
        for V in C:
            if not clip(V,L):
                D.append(V)
                continue
            for f in L:
                W=cut(V,mul(-1,f))
                if W: D.append(W)
                V=cut(V,f)
        C=D
        if not C: break
    return C

def moves(v,m,d):
    C=[I]
    yield I,1
    n=1
    while n<m:
        n*=5
        D=[]
        for M in C:
            for A in F[d]:
                B=mm(A,M)
                if not any(x%5 for row in B for x in row): continue
                if any(x%n for x in mv(B,v)): continue
                D.append(B)
                yield B,n
        C=D
def forbidden(r,matrices,d,z):
    if d==1: r=(0,1,-1) if r==0 else (1,-1,0)
    for M,n in matrices:
        g=mod3(mul(n,mv(M,r)))
        if d==1:
            k=g.index(0)
            a,b=[j for j in range(3) if j!=k]
            for s in (1,-1):
                U=mul(s*g[a],M[a])
                V=mul(-s*g[b],M[b])
                if k==2 or a==2: yield V,add(U,M[k]),add(U,M[k],-1)
                if k==2 or b==2: yield U,add(V,M[k]),add(V,M[k],-1)
        elif z==2:
            if g[2]:
                for s in (1,-1): yield mul(s*g[0],M[0]),mul(-s*g[1],M[1])
        elif bool(g[2])==bool(z):
            i=0 if g[0] else 1
            U=mul(-g[i],M[i])
            yield (U,mul(z*g[2],M[2])) if z else (U,)

def lifts(old,m):
    for u,r in old:
        i=next(i for i,x in enumerate(u) if x%5)
        for a,b in product(range(5),repeat=2):
            w=list(u)
            w[i-2]+=a*(m//5)
            w[i-1]+=b*(m//5)
            yield tuple(w),r
def step(k,i,m,d):
    v,r=k
    M=T[d][i]
    return (proj(mv(M,v),m),
            (2 if i==2 else 0) if d==1 else mod3(mul(-1,mv(M,r))))
def stage(old,m,L,d,z):
    S=[]
    H={}
    aux={}
    start=[(I[0],mul(a,I[1]),mul(b,I[2])) for a,b in product((-1,1),repeat=2)]
    for v,r in lifts(old,m):
        if v not in aux: aux[v]=list(moves(v,m,d))
        K=list(forbidden(r,aux[v],d,z))
        for P in (start if d==1 else [I]):
            for A in avoid(P,K):
                H[v,r]=K
                S.append(((v,r),A,()))
    out={}
    inv={}
    for k in H:
        out[k]=[]
        for i,M in enumerate(T[d]):
            t=step(k,i,m,d)
            if t not in H: continue
            a=k[1]+3*i if d==1 else i
            assert (t,a) not in inv
            inv[t,a]=k
            out[k].append((t,M,a))
    for _ in range(L):
        R=[]
        for k,P,w in S:
            for t,M,a in out[k]:
                V=P if d==1 else clip(P,M)
                if not V: continue
                V=tuple(prim(mv(M,x)) for x in V)
                for A in avoid(V,H[t]):
                    R.append((t,A,w+(a,)))
        S=R
    E={((inv[k,w[-1]],w[:-1]),(k,w[1:])) for k,P,w in S}
    while True:
        A={x for x,y in E}
        B={y for x,y in E}
        R={(x,y) for x,y in E if x in B and y in A}
        if len(R)==len(E): break
        E=R
    keep={x[0] for x,y in E}
    print(d,z,m,L,len(S),len(E),len(keep),flush=True)
    return keep,E

def axes(E):
    def cross(x,y):
        return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))
    G=dict(E)
    assert len(G)==len(E)
    seen=set()
    values=set()
    for k in G:
        if k in seen: continue
        u,M,t=k,I,1
        while u not in seen:
            seen.add(u)
            u=G[u]
            M=mm(T[1][u[1][-1]//3],M)
            t*=3
        assert u==k
        det=dot(M[0],cross(M[1],M[2]))
        assert abs(det)==t**3 and sum(M[i][i] for i in range(3))%t
        a=t if det>0 else -t
        R=[add(r,e,-a) for r,e in zip(M,I)]
        v=prim(next(y for i in range(3) if any(y:=cross(R[i-1],R[i]))))
        assert mv(M,v)==mul(a,v)
        values.add(q(v,1))
    assert max(values)<=521
    print(sorted(values),flush=True)

def refs(A,m,bound):
    def pick(v):
        b=m//2
        V=(tuple((a*x+b)%m-b for x in v) for a in range(1,b+1) if a%5)
        return prim(min((w for w in V if all(x%2 for x in w)),key=lambda w:q(w,3)))
    W={(tuple(x%m for x in v),r) for v,r in A}
    R={k:pick(k[0]) for k in W}
    count=0
    for k,x in R.items():
        for i,M in enumerate(T[3]):
            t=step(k,i,m,3)
            if t in R:
                count+=1
                assert mv(M,x) in (mul(2,R[t]),mul(-2,R[t]))
    largest=max(q(x,3) for x in R.values())
    assert largest<=bound
    print(len(W),count,largest,flush=True)

def solve(d,z,steps,m=0,bound=0):
    labels=(0,2) if d==1 else [r for r in product((-1,0,1),repeat=3)
                               if r[0]**2+r[1]**2==1+(z==2)]
    A={(v,r) for v in product(range(5),repeat=3)
       if q(v,d)%5 in ((1,4) if d==1 else (2,3)) and proj(v,5)==v
       for r in labels}
    for h,L in enumerate(steps,2): A,E=stage(A,5**h,L,d,z)
    if d==1: axes(E)
    else: refs(A,m,bound)

solve(1,None,(7,8))
solve(3,2,(4,),25,53)
solve(3,-1,(9,9,9),625,2077)
solve(3,1,(7,8,8,9),625,2677)
solve(3,0,(7,7,9,9,9),3125,17797)

good=set()
for x,y,z in combinations_with_replacement(range(70),3):
    n,j=divmod(x+y+z,3)
    h=3*n*(n-1)//2+n*j-x*y//3-y*z//3-z*x//3
    good.add((h,j))
assert all((h,j) in good for h in range(741) for j in range(3))
print("ok")
~~~
