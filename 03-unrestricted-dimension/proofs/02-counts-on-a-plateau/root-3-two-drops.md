# Only two decreases in the count on the $1/\sqrt3$ lattice

**Both decreases occur in the same residue column.** For example, when $309\le M\le315$ we have $g(M)=15\sqrt3$. Starting at [M = 315](../../../reader.html#score/315) and decreasing the target by 1 at each step, the successive exact optimizer counts $N(M)$ are
```math
4,\ 2,\ 4,\ 11,\ 8,\ 12,\ 20.
```
The decreases are from $N(315)=4$ to $N(314)=2$ and from $N(312)=11$ to $N(311)=8$.

In general, let $g(M)=p/\sqrt3$, $j=p\bmod3$ and $h=H_3(p)-M$. As in the [plateau counting formula](../../02-counts-and-inverse-questions/recurring-counts.md), write $A_{3,j}(h)$ for the lattice count. Here the reference value $H_3(p)$ equals the right endpoint of the plateau. The table labels a comparison by its starting index $h$, while the difference coefficients below use the endpoint $n=h+1$. These correspond to targets $M$ and $M-1$ respectively.

**Theorem.** The table lists every decrease and equality in the three infinite sequences. The last column gives the minimum increment for $h\ge13$ and the unique position attaining it.

| $j$ | Decreases at $h$ | Equalities at $h$ | Minimum increment for $h\ge13$ |
|---|---|---|---|
| 0 | Down 2 at 0, down 3 at 3 | 6, 12 | 6 at $h=15$ |
| 1 | None | None | 14 at $h=14$ |
| 2 | None | None | 17 at $h=13$ |

**From lattice counts to exact optimizer counts.** Apply this table only to targets on the same plateau. By the [classification of real solutions](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md), the only correction occurs at $p=12$. That plateau contains only 17 and 18. The lattice count drops from 4 to 2, but two additional solutions lie outside the lattice for $M=17$, so $N(18)=N(17)=4$. The existence result at the end of the plateau counting formula shows that any fixed initial segment of each column occurs on infinitely many plateaus.

There is also a result for individual levels. Fix the respective counts $u,v$ of numerators congruent to 1 and 2 modulo 3. If $u\ge1$ and $u+v\ge7$, the lattice count at that level is itself nondecreasing. The hypothesis $u+v\ge7$ cannot be relaxed to $u+v\ge6$. If $u=0$, then however large $v$ is, after subtracting the fixed weight of that level the step from 0 to 1 always gives a decrease.

Section 1 gives the generating functions for the levels and the required lower bounds. Section 2 uses these bounds to complete the induction. Section 3 proves the bounds for all large indices. The final section checks the remaining finite range.

## 1. Retaining only seven geometric series

Write $j=(u+2v)\bmod3$. The fixed weight, the additional weights for the two numerator classes and the unrestricted positive weights are respectively
```math
s(u,v)=\frac{u^2+v^2+4uv-3u-3v+j(3-j)}6,\qquad
g_a(b)=3\binom b2+ab,\qquad d_t=3t(t+1)/2.
```
where $a=1,2$, $b\ge0$ and $t\ge1$. Put
```math
S_{a,k}(q)=[z^k]\prod_{b\ge0}(1-zq^{g_a(b)})^{-1},\quad
E(q)=\prod_{t=1}^7(1-q^{d_t})^{-1},\quad
D_{u,v}(q)=(1-q)E(q)S_{1,u}(q)S_{2,v}(q).
```
Write $D_{u,v}(n)$ for coefficient $n$, taking zero at negative indices. By the plateau counting formula, sum $q^{s(u,v)}D_{u,v}(q)$ over all $(u,v)$ with the same $j$ and multiply back the geometric series for $t\ge8$. Coefficient $n$ is then $A_{3,j}(n)-A_{3,j}(n-1)$ with $A_{3,j}(-1)=0$.

We need only the following nine ordered lists and, at the end, the three residue classes.
```math
\begin{aligned}
& (0,0),(1,0),\ldots,(8,0),\\[0pt]
& (u,0),(u,1),\ldots,(u,8-u)\qquad(0\le u\le7).
\end{aligned}
```
Extend each row in its original direction. Denote entry $k$ by $P_k$, numbering the first entry 0 and the last entry of the original list $K$. Abbreviate $D_k=D_{P_k}$ and set $L=600$.

**Coefficient bounds.** For each of the nine lists put
```math
C(n)=D_K(n)-\sum_{k \lt K}\max\left(0,\max_{0\le i\le n}(-D_k(i))\right).
```
Then
```math
C(n)\ge-8400\quad(n\ge0),\qquad
C(n)\ge11000\sqrt n\quad(n\ge L). \tag{1}
```
Also, for each $j$,
```math
\sum_{\substack{u+v\le8\\u+2v\equiv j\bmod3}}D_{u,v}\bigl(n-s(u,v)\bigr)\ge11000\sqrt n\qquad(n\ge L). \tag{2}
```
We also use nonnegativity of every $D_{u,v}(n)$ with $u\ge1,u+v=7$. Section 3 proves these bounds.

## 2. How finitely many tables cover all multiplicities

First consider $0\le n<L$. On the nine lists and their extensions, the program checks $D_k(n)\ge0$ for $k\ge K$, with the sole relaxation to $D_k(n)\ge-3$ on the column $(0,k)$. In the first direction one need only compute through $k=L$, and in the second through $k=L/2$. Positive additional weights are at least 1 or 2 respectively, so more numerators merely supply zeros.

Take one column and denote the varying direction by $a$. The logarithmic derivative of the product defining $S_{a,k}$ gives
```math
mD_m(n)=\sum_{b\ge0}\sum_{k \lt m}D_k\bigl(n-(m-k)g_a(b)\bigr). \tag{3}
```
We prove $D_m(n)>0$ for every $m\ge K$ when $n\ge L$. Equation (1) gives the case $m=K$. Suppose $m>K$ and the result holds at smaller indices.

- For $b=0$ the sum over $k\le K$ is at least $C(n)$ and the remaining terms are nonnegative.
- For $b>0$ let $x=n-(m-K)g_a(b)$. The sum over $k\le K$ is at least $C(x)\ge-8400$ when $x\ge0$ and zero when $x<0$. Terms with $K<k<m$ can be negative only for indices in $[0,L)$. The indices increase strictly with $k$, so there are at most $L$ such terms, each at least $-3$.
- Since $g_a(b)\ge b^2$, there are at most $\sqrt n$ contributing positive values of $b$. The right side is at least $(11000-8400-3L)\sqrt n>0$.

The first column handles $u\ge8,v=0$. Multiplication by any $S_{2,v}$ preserves nonnegativity. The other eight columns handle $u\le7$. Thus for $u+v\ge8$ all coefficients are nonnegative except possibly for $u=0$ and $0\le n<L$. Include the result for total multiplicity 7 and restore the geometric series for $t\ge8$ to prove the asserted levelwise rule for $u\ge1$. A counterexample $D_{6,0}(n)<0$ already occurs for $n<108=d_8$.

**Returning to the three full sequences.** For $n\ge L$ every potentially negative term outside (2) comes from $u=0,v>8$ and is at least $-3$. Since $s(0,v)\ge v(v-3)/6$, at most $3\sqrt n$ values of $v$ contribute. Thus the sum is still at least $10991\sqrt n$.

Write $F_{j,T}(n)$ for the coefficient after summation with geometric series included through $t=T$. For $n<L$ the program verifies $F_{j,T}(n)\ge-3$ for all $T\ge7$. Use
```math
F_{j,T}(n)=F_{j,T-1}(n)+F_{j,T}(n-d_T)
```
and induct on $T$, proceeding for each $T$ in increasing order of $n$. When $n\ge L$, a new term can be negative only if $0\le n-d_T<L$. Since the $d_T$ are distinct, this occurs at most $L$ times for fixed $n$, so the coefficient always remains at least $10991\sqrt n-3L>100000$. For $n<L$ we need only $T\le19$ since $d_{20}=630$. Also $6s(u,v)\ge(u+v)(u+v-3)$, so only $u+v<64$ needs counting here. The final section computes all exceptions and the minima in the table directly.

## 3. An explicit threshold for (1) and (2)

Express the modulo 3 fluctuation from the seven geometric series as two complex exponentials to eliminate summation variables one at a time. Put
```math
W=\prod_{t=1}^7d_t,\qquad f_p(x)=\max(x,0)^p/p!,\qquad
P=f_6+126f_5+\tfrac{14679}2 f_4 .
```
For $m\ge0$ with $3\mid m$,
```math
\left|W[q^m]E(q)-3P(m)\right|\le1620000 f_3(m+60). \tag{4}
```
This is a finite check. Each $d_t$ divides 1260, so $E$ can be written as a polynomial of degree less than $7\cdot1260$ divided by $(1-q^{1260})^7$. For $m=r+1260k$ with $0\le r<1260$, coefficient $m$ is a polynomial of degree at most six in $k\ge0$. The numerator term at $r+1260i$ gives the factor $\binom{k-i+6}6$, with $0\le i\le6$, which vanishes also for $k<i$. Split (4) into two nonnegativity statements, check forward differences of orders zero to six at $k=0$ for nonnegativity and apply Newton interpolation. The program multiplies the entire expression by 720.

Write $\omega=e^{2\pi i/3}$ and $\chi(m)=\omega^m+\omega^{-m}$. Then
```math
W[q^m]\,(1-q)E(q)=P(m)-P(m-1)+\chi(m)P(m)-\chi(m-1)P(m-1)+\rho_m ,
```
where $|\rho_m|\le1620000 f_3(m+60)$. At most one of two adjacent integers is divisible by 3, so the remainder bound need not be doubled. Set $\rho_m=0$ at negative indices. For the first two terms alone $P(m)-P(m-1)\ge f_5(m-1)$.

Expand for $u,v$ using the respective integer partitions $\lambda,\mu$. Put $z_\lambda=\prod_{k\in\lambda} k\prod_i c_i!$, where $c_i$ is the multiplicity of $i$. Taking the logarithm of the defining product and expanding the exponential gives
```math
S_{a,r}(q)=\sum_{\lambda\vdash r}\frac1{z_\lambda}\prod_{k\in\lambda}\sum_{b\ge0}q^{k g_a(b)}.
```
Include the empty partition. The two partitions have $l$ parts in all, of which $o$ are indivisible by 3. In the oscillatory part each such part gives a factor $\omega^{\pm kab}$, since $g_a(b)\equiv ab\bmod3$.

**Each $f_p$ term allows elimination of up to $p$ such variables.** For $\eta=\omega$ or $\omega^{-1}$ we have $\left|\sum_{b=0}^j\eta^b\right|\le1$. If $F$ is locally absolutely continuous and zero on the nonpositive half-line, summation by parts gives
```math
\left|\sum_{b\ge0}\eta^b F(x-kg_a(b))\right|\le\int_{-\infty}^x|F'(y)|\,dy.
```
The summation operator commutes with differentiation almost everywhere, since only finitely many terms occur on bounded intervals. Applying it to $f_p$ at most $p$ times therefore gives an absolute value at most $f_p$. Induct using $f_p'=f_{p-1}$ and apply the preceding formula directly for $p=1$. It remains to take absolute bounds on only $l-\min(o,p)$ variables.

**Comparing the remaining sums with integrals.** For $a=1,2$ completing the square gives
```math
(6b/5)^2-2\le g_a(b)\le (5b/4)^2+1 .
```
Write
```math
c_{p,i}=\frac{(\sqrt\pi/2)^i}{\Gamma(1+p+i/2)},\qquad
U_{p,l}(x)=\sum_{i=0}^l\binom li c_{p,i}(5/6)^i x^{p+i/2}.
```
The $i$-dimensional integral of $`f_p(x-\|y\|^2)`$ over the nonnegative orthant is $c_{p,i}x^{p+i/2}$ by successive beta integrals. Bound the sum in each coordinate from above by its value at zero plus its integral and from below by its integral. Thus when the sum of all $k$ is at most 8,
```math
\sum_{b_i\ge0} f_p\left(x-\sum_i k_i g_{a_i}(b_i)\right)\le U_{p,l}(x+16)
\qquad(x\ge0).
```
For the lower bound retain only the positive term in which both partitions consist entirely of 1s. For $r=u+v\le8$ and $0\le s\le12$, when $n\ge21$ this positive term of $WD_{u,v}(n-s)$ is at least
```math
\frac{c_{5,r}(4/5)^r}{u!v!}(n-21)^{5+r/2}.
```
Here we used $s+1+r\le21$. Indeed every $s(u,v)$ in (2) is at most 12.

**One comparison at $N=180^2$ suffices.** For $n\ge N$ replace $(n-21)^{5+r/2}$ above by the smaller $\frac9{10}n^{5+r/2}$. In the error terms increase each $U_{p,l}(n+76)$ to $\frac{11}{10}U_{p,l}(n)$, since every exponent is at most 10. Write
```math
\begin{aligned}
M_{u,v}(n)&=\frac9{10}\frac{c_{5,r}(4/5)^r}{u!v!}\,n^{5+r/2},\\[0pt]
V_{u,v}(n)&=\frac{11}{10}\sum_{\lambda\vdash u,\ \mu\vdash v}
\frac{1620000\,U_{3,l}(n)+4\sum_{p=4}^6 v_p U_{p,l-\min(o,p)}(n)}
{z_\lambda z_\mu}, \qquad (v_4,v_5,v_6)=(7340,126,1).
\end{aligned}
```
The factor 4 comes from the two complex exponentials in each of the two $\chi$ terms. For any $0\le i\le n$, keeping only the error still gives $WD_{u,v}(i)\ge-V_{u,v}(n)$. For $i=n-s$ and $0\le s\le12$ we can add back $M_{u,v}(n)$.

Sum separately over the nine lists and the three residue classes. Include $M$ only for $u+v=8$, but sum every $V$. The degree of $M$ is 9 and each term of $V$ has degree at most 9. Only $p=6$ needs care. If $l\ge7$ and the sum is at most 8 then at least two parts are indivisible by 3. The same reasoning applies to the separate check for $u+v=7$, with degree at most $5+7/2$.

To use rational arithmetic only, write $k=p+\lfloor i/2\rfloor$. Express $c_{p,i}$ as
```math
(\pi/4)^{\lfloor i/2\rfloor}
\begin{cases}
1/k!,&i\text{ even},\\[0pt]
2^k/(2k+1)!!,&i\text{ odd}.
\end{cases}
```
In $M$ replace $\pi/4$ by $3/4$, and in $V$ use $4/5$. For the twelve sets above the program gives the following respective values of $\lfloor1000V/M\rfloor$ at $N$,
```math
584,584,481,430,401,386,386,401,432,\quad399,402,402.
```
All satisfy $V<2M/3$ and $M>3W\cdot11000\sqrt N$, so (1) and (2) hold for $n\ge N$. A separate check for $u+v=7,u\ge1$ gives $M_{u,v}>V_{u,v}$. Compute the remaining $0\le n<N$ directly from the definitions.

## 4. Verification program

Use the standard library of Python 3.9 or later in normal mode with assertions enabled. The program convolves two partition polynomials by large-integer multiplication. It first checks that the product of the two coefficient sums is below $2^{64}$, then packs 64 bits per term, preventing carries across slots. After extracting the required coefficients, all geometric series and differences use ordinary integers. Each of the last three lines gives the residue, the nonpositive increments with their left endpoints, and the minimum increment for $h=13$ and where it occurs. For column 0 the nonpositive increments should read `[(0, -2), (3, -3), (6, 0), (12, 0)]`.

~~~python
from math import comb, factorial as fac, prod, isqrt
from fractions import Fraction as F
from functools import cache
from operator import add

X=180
N=X*X
w=[3*t*(t+1)//2 for t in range(1,8)]
W=prod(w)
a=[1]+[0]*(7*1260-1)
for d in w:
    for n in range(d,len(a)):
        a[n]+=a[n-d]
for s in (-1,1):
    for r in range(0,1260,3):
        v=[120*1620000*(n+60)**3+s*(720*W*a[n]-3*(n**6+756*n**5+220185*n**4))
           for n in range(r,len(a),1260)]
        while v:
            assert v[0]>=0
            v=[y-x for x,y in zip(v,v[1:])]

def c(p,i,x):
    k=p+i//2
    return x**(i//2)*(F(1,fac(k)) if i%2==0 else F(2**k,prod(range(1,2*k+2,2))))
@cache
def U(p,l):
    return sum(comb(l,i)*c(p,i,F(4,5))*F(5,6)**i*X**(2*p+i) for i in range(l+1))
def parts(n,m=1):
    if n==0: yield ()
    for i in range(m,n+1):
        for a in parts(n-i,i):
            yield (i,)+a
def z(a):
    return prod(a)*prod(fac(a.count(k)) for k in set(a))
R=8
profiles=[(u,v) for u in range(R+1) for v in range(R-u+1)]
V={}; M={}
for u,v in profiles:
    S=0
    for a in parts(u):
        for b in parts(v):
            l=len(a+b)
            o=sum(k%3!=0 for k in a+b)
            S+=(1620000*U(3,l)+4*sum(y*U(p,l-min(o,p)) for p,y in [(6,1),(5,126),(4,7340)]))/(z(a)*z(b))
    V[u,v]=S*F(11,10)
    M[u,v]=F(9,10)*c(5,R,F(3,4))*F(4,5)**R*X**(10+R)/(fac(u)*fac(v)) if u+v==R else 0

rays=[[(k,0) for k in range(R+1)]]+[[(u,k) for k in range(R-u+1)] for u in range(R)]
groups=[[(u,v) for u,v in profiles if (u+2*v)%3==j] for j in range(3)]
for p in rays+groups:
    m=sum(M[a] for a in p); v=sum(V[a] for a in p)
    print(p[-1],1000*v//m)
    assert 3*v<2*m and m>3*W*11000*X
for u in range(1,8):
    m=F(9,10)*c(5,7,F(3,4))*F(4,5)**7*X**17/(fac(u)*fac(7-u))
    assert V[u,7-u]<m
from struct import pack, unpack
def slots(a,m,k):
    p=[[1]+[0]*(m-1) for _ in range(k+1)]
    b=1
    while (d:=3*b*(b-1)//2+a*b)<m:
        for j in range(1,k+1):
            p[j][d:]=map(add,p[j][d:],p[j-1][:-d])
        b+=1
    return [(sum(v),int.from_bytes(pack('<%dQ'%m,*v),'little')) for v in p]

def multiply(A,B,m):
    assert A[0]*B[0]<2**64
    x=(A[1]*B[1])&((1<<(64*m))-1)
    return list(unpack('<%dQ'%m,x.to_bytes(8*m,'little')))
def geom(p,d):
    for i in range(d,len(p)): p[i]+=p[i-d]
def diff(p):
    for d in w: geom(p,d)
    for i in range(len(p)-1,0,-1): p[i]-=p[i-1]
    return p
def base(u,v):
    j=(u+2*v)%3
    return (u*u+v*v+4*u*v-3*u-3*v+j*(3-j))//6

L=600
A,B=slots(1,N,8),slots(2,N,8)
D={(u,v):diff(multiply(A[u],B[v],N)) for u,v in profiles}
assert min(D[6,0][:108])<0
for u in range(1,8):
    assert min(D[u,7-u])==0
for p in rays:
    s=0
    loss=[0]*len(p)
    for n in range(N):
        for i,a in enumerate(p[:-1]):
            loss[i]=max(loss[i],-D[a][n])
        d=D[p[-1]][n]-sum(loss)
        assert d>=-8400
        if n>=L: assert d>=11000*(isqrt(n)+1)
for p in groups:
    for n in range(L,N):
        assert sum(D[u,v][n-base(u,v)] for u,v in p)>=11000*(isqrt(n)+1)
print('middle OK')
A,B=slots(1,L,L),slots(2,L,L//2)
for u in range(8,L+1):
    assert min(diff(multiply(A[u],B[0],L)))>=0
for u in range(8):
    for v in range(8-u,L//2+1):
        assert min(diff(multiply(A[u],B[v],L)))>=(-3 if u==0 else 0)
print('rays OK')
Fj=[[0]*L for _ in range(3)]
for u in range(64):
    for v in range(64-u):
        d=base(u,v)
        if d>=L: continue
        j=(u+2*v)%3
        f=multiply(A[u],B[v],L)
        for n in range(d,L): Fj[j][n]+=f[n-d]
for j,f in enumerate(Fj):
    diff(f)
    assert min(f)>=-3
    for t in range(8,20):
        geom(f,3*t*(t+1)//2)
        assert min(f)>=-3
    bad=[(n-1,x) for n,x in enumerate(f) if x<=0]
    assert bad==([(0,-2),(3,-3),(6,0),(12,0)] if j==0 else [])
    assert min(f[14:])==[6,14,17][j]
    print(j,bad,min(f[14:]),[n-1 for n in range(14,L) if f[n]==min(f[14:])])
~~~
