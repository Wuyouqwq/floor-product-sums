# The last decrease in the count on the $1/\sqrt2$ lattice occurs at $h=122$

Suppose $g(M)=p/\sqrt2$ and put $H_2(p)=\lfloor(p-1)^2/4\rfloor$ and $h=H_2(p)-M$. Let $B_\varepsilon(h)$ count exact optimizers on the $1/\sqrt2$ lattice, with $\varepsilon=p\bmod2$. The even and odd columns are distinguished by the **parity of the numerator $p$**. Before applying the results to $M$ and $M-1$, check that they lie on the same plateau.

**Theorem.** Label a step by its starting index $h$ and consider $B_\varepsilon(h+1)-B_\varepsilon(h)$.

- The even column decreases at $h=0,2,\ldots,118,122$, a total of 61 positions, and strictly increases elsewhere. The maximum decrease is 908 at $h=104$. The count increases by 8 at $h=120$ and decreases again by 305 at $h=122$.
- The odd column has equal adjacent terms at $h=1,4$ and strictly increases elsewhere.
- For $h\ge123$ the minimum increase in the even column is 333, attained only at $h=128$. In the odd column the minimum increase is 13522, attained only at $h=123$.

**An actual plateau.** For $`19\,326\le M\le19\,460`$ we have $g(M)=280/\sqrt2$. This plateau contains the final decrease and all adjacent targets in the table below.

| Target $M$ | Deficit $h$ | $N(M)$ | $N(M-1)$ | $N(M-1)-N(M)$ |
|---:|---:|---:|---:|---:|
| [19,356](../../../reader.html#score/19356) | 104 | 97,817 | 96,909 | $-908$ |
| [19,340](../../../reader.html#score/19340) | 120 | 232,233 | 232,241 | $+8$ |
| [19,338](../../../reader.html#score/19338) | 122 | 257,899 | 257,594 | $-305$ |
| [19,337](../../../reader.html#score/19337) | 123 | 257,594 | 285,523 | $+27,929$ |
| [19,332](../../../reader.html#score/19332) | 128 | 349,787 | 350,120 | $+333$ |

The [two solutions outside the lattice](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) can occur only when $4\mid p$ and $h=p/2-4$. Then $h$ is even and is the largest deficit on the plateau, corresponding to its left endpoint. See the [location of the two extra solutions](injections-and-step-sizes.md). This correction therefore only adds 2 to an adjacent difference starting at an odd $h$. The locations of decreases and equalities are unchanged and the lower bounds above remain valid. The minimum increase in the odd column is attained for $p=311$ when $M$ decreases from 23,902 to 23,901.

**Proof outline.** In the [partition representation](injections-and-step-sizes.md) fix the number $r$ of odd numerators and first subtract the baseline deficit $\lfloor(r-1)^2/4\rfloor$. Section 1 shows that each level with $r\ge9$ is nondecreasing and that 9 cannot be replaced by 8. Section 2 shifts and sums the levels to find the last decrease of the entire column. Sections 3 and 4 prove the shift estimate used here. A single level can decrease later, as shown in the [classification for a fixed number of odd numerators](root-2-fixed-odd-count.md).

## 1. Only the first thirteen levels require control

After subtracting the baseline deficit, an odd numerator $2b+1$ has weight $b^2$ and an even numerator $2(t+1)$ has weight $t(t+1)$. Leave the zero-weight numerator 2 for the final padding. Let $S_r(q)$ generate unordered partitions into exactly $r$ nonnegative squares, with $S_0=1$. Put
```math
d_t=t(t+1),\qquad E(q)=\prod_{t=1}^7(1-q^{d_t})^{-1},\qquad
D_r(q)=(1-q)E(q)S_r(q).
```
Write $D_r(n)$ for the coefficients and take zero at negative indices. For now retain only the first seven positive weights of even numerators, restoring the rest at the end. From
```math
\sum_{r\ge0}S_r(q)z^r=\prod_{b\ge0}(1-zq^{b^2})^{-1}
```
the logarithmic derivative with respect to $z$ gives
```math
rD_r(q)=\sum_{b\ge0}\sum_{j=0}^{r-1}q^{(r-j)b^2}D_j(q). \tag{1}
```

We will prove the following estimate.

**Shift estimate.** For $n\ge300$ we have $D_9(n),D_{10}(n)>0$. For $r=11,12$, provided $0\le a_r\le30$ and the remaining $a_j$ are arbitrary nonnegative integers, we have
```math
D_r(n-a_r)+\sum_{j \lt r}D_j(n-a_j)\ \ge\ 100000. \tag{2}
```
where any terms with $j<r$ may be omitted, equivalently by taking $a_j>n$.

First see how this applies to the other levels. Write
```math
G_b(q)=\sum_{j=0}^{12} q^{(12-j)b^2}D_j(q).
```
By (2), $G_b(n)$ is at least 100000 for every $n\ge300$. We also need two small-range calculations, verified by the same program in the last section.

1. For $0\le n<300$ the coefficients $D_r(n)$ are nonnegative for $9\le r\le300$, with zeros $1,3,5,7$ and an additional zero at $11$ for $r=10$. The coefficients do not change further for $r\ge300$, since a deficit at most $n$ uses at most $n$ positive squares and all other slots are padded with zeros.
2. For $0\le n<300$ we have $G_b(n)$ nonnegative for $b\ge1$. Only $b=1,\ldots,17$ needs checking, since for larger values only $D_{12}(n)$ remains.

Induct on $r>12$. The first thirteen terms in (1) combine to $q^{(r-12)b^2}G_b(q)$. For $n\ge300$ the contribution at $b=0$ is strictly positive and those at $b\ge1$ are nonnegative. The remaining terms are nonnegative by induction. Thus $D_r(n)>0$. Restoring the geometric series for $t\ge8$ can only increase nonnegative coefficients. All zeros lie below 72 and so are preserved. The counterexample for $r=8$ also lies below 72. This proves the fixed-$`r`$ assertion.

## 2. Restoring all even numerators

Let $F_{\varepsilon,T}(n)$ be coefficient $n$ of the following series, with $T\ge7$.
```math
\prod_{t=8}^T(1-q^{d_t})^{-1}
\sum_{r\equiv\varepsilon\;(\mathrm{mod}\;2)}
q^{\lfloor(r-1)^2/4\rfloor}D_r(q).
```
Here $r\ge0$. For fixed $n$ the coefficient stabilizes for sufficiently large $T$ at $B_\varepsilon(n)-B_\varepsilon(n-1)$, with $B_\varepsilon(-1)=0$ by convention.

For $n\ge300$ take $r=12,a_r=30$ in (2) for the even column and $r=11,a_r=25$ for the odd column. All higher levels of the same parity are nonnegative. Thus $F_{\varepsilon,7}(n)\ge100000$. For $0\le n<300$ the program checks $F_{\varepsilon,T}(n)\ge-1000$ for every $T$. It suffices to go up to $T=16$.

The geometric series recurrence
```math
F_{\varepsilon,T}(n)=F_{\varepsilon,T-1}(n)+F_{\varepsilon,T}(n-d_T)
```
gives for $n\ge300$
```math
F_{\varepsilon,T}(n)\ge100000-1000\,\#\{8\le t\le T:0\le n-d_t<300\}\ge83000. \tag{3}
```
Indeed, induct on $T$ and for each $T$ proceed in increasing order of $n$. If $n-d_T\ge300$, the second term of the recurrence is already known to be positive. If its index lies in the small range, the loss is at most 1000. Adjacent $d_t$ differ by at least 18, so at most 17 lie in any interval of length 300. Equation (3) and direct computation for $n<300$ give every adjacent change and the two minima.

## 3. Separating the alternating fluctuation from the main term

We now prove (2). Write
```math
W=\prod_{t=1}^7d_t=203212800,\qquad
f_p(x)=\frac{\max(x,0)^p}{p!},\qquad
P(x)=f_6(x)+84f_5(x)+3262f_4(x).
```
For every even $m\ge0$ we have
```math
\left|W[q^m]E(q)-2P(m)\right|\le320000 f_3(m+40). \tag{4}
```
This polynomial inequality needs just 5880 coefficients. Each $d_t$ divides 840, so $E(q)$ is a polynomial of degree less than $7\cdot840$ divided by $(1-q^{840})^7$. For fixed residue $u\in[0,839]$ the coefficient at $u+840k$ is therefore a polynomial of degree at most six in $k\ge0$. Indeed the numerator term at $u+840j$ supplies the factor $\binom{k-j+6}6$, where $0\le j\le6$, which vanishes also for $0\le k<j$. Split (4) into two nonnegativity statements. For each even residue check nonnegativity of the forward differences of orders zero to six at $k=0$ and apply Newton interpolation. The program multiplies the entire expression by 360.

Since the odd coefficients of $E$ vanish, for $m\ge0$ we have
```math
W[q^m]\,(1-q)E(q)=
P(m)-P(m-1)+(-1)^m\{P(m)+P(m-1)\}+\rho_m,
\qquad |\rho_m|\le320000 f_3(m+40). \tag{5}
```
Take $\rho_m=0$ at negative indices, where both sides also vanish. The first difference is at least $f_5(m-1)$ by integrating the derivative of $f_6$.

For any integer partition $\lambda=(m_1,\dots,m_l)$ of $j$ let $c_a$ be the multiplicity of part $a$ and put $z_\lambda=\prod_i m_i\prod_a c_a!$. Taking the logarithm of the generating function and expanding the exponential gives
```math
S_j(q)=\sum_{\lambda\vdash j}\frac1{z_\lambda}
\prod_{i=1}^l\sum_{b_i\ge0}q^{m_i b_i^2}. \tag{6}
```
The case $j=0$ includes one empty partition. Substitute (5) into the coefficient convolution in (6). In the alternating term every odd $m_i$ gives a factor $(-1)^{b_i}$, allowing us to eliminate a summation variable from the estimate.

Specifically put $A_a f(x)=\sum_{b\ge0}(-1)^b f(x-ab^2)$ for $a>0$. If $f$ vanishes on the nonpositive half-line and is nondecreasing, then $0\le A_af\le f$. On $f_p$ we can apply up to $p$ such operators successively and still obtain a result between $0$ and $f_p$. Indeed, after $s<p$ operations the function remains nondecreasing. Its derivative almost everywhere is given by the same $s$ operations on $f_{p-1}$, nonnegative by induction on $p$. All sums on bounded intervals are finite and the functions are locally absolutely continuous. Thus if $\lambda$ has $o$ odd parts, the alternating $f_p$ term requires an absolute bound on only the remaining $l-\min(o,p)$ variables.

## 4. An explicit threshold from integrals

Write $\theta=\sqrt\pi/2$ and define
```math
C_{p,i}=\frac{\theta^i}{\Gamma(1+p+i/2)},\qquad
U_{p,l}(x)=\sum_{i=0}^{l}\binom li C_{p,i}x^{p+i/2}\qquad(x\ge0).
```
For each $m_i\ge1$,
```math
\sum_{b_1,\ldots,b_l\ge0} f_p\left(x-\sum m_ib_i^2\right)\le U_{p,l}(x).
```
since dropping the weight $m_i$ only increases the terms. Bound the sum in each coordinate for a decreasing function by its value at zero plus its integral. On expanding, the term integrating $i$ coordinates is
```math
\int_{[0,\infty)^i} f_p(x-\|y\|^2)\,dy=C_{p,i}x^{p+i/2},
```
This follows by successive substitutions of $y_k^2$ and the beta integral. If all $m_i=1$, the same sum is bounded below by the term integrating all $l$ coordinates.

Take $r=9,10,11,12$ with $0\le a_r\le30$ and retain any subset of the terms with nonnegative shifts for $j<r$. For the positive term use only the contribution of $\lambda=(1,\ldots,1)$ in $S_r$. By the lower bound involving $f_5$ in (5) and the integral lower bound just derived, the sum multiplied by $W$ is at least
```math
\frac{C_{5,r}}{r!}(n-31)^{5+r/2}-V_r(n), \tag{7}
```
where for $n\ge31$ we may take
```math
V_r(n)=\sum_{j=0}^r\sum_{\lambda\vdash j}\frac{1}{z_\lambda}
\left\{320000\,U_{3,l}(n+40)
+2\sum_{p=4}^6 v_p U_{p,l-\min(o,p)}(n)\right\},
\quad(v_4,v_5,v_6)=(3262,84,1).
```
Both $l,o$ depend on $\lambda$. Every shift can only reduce the error bound.

Take $N=160^2=25600$. For $n\ge N$ the factor $(n-31)^{5+r/2}$ in the first term is at least $\frac9{10}n^{5+r/2}$, and $U_{3,l}(n+40)\le\frac{11}{10}U_{3,l}(n)$ since all terms have degree at most 9. After these relaxations each error exponent is at most $5+r/2$. Only $p=6$ needs care. If $l\ge r-1$, the partition has at least two odd parts and the alternating estimate has already eliminated them.

Thus one comparison at $N$ suffices. For an entirely rational calculation put $k=p+\lfloor i/2\rfloor$. Then
```math
C_{p,i}=(\pi/4)^{\lfloor i/2\rfloor}
\begin{cases}
1/k!,&i\text{ even},\\[0pt]
2^k/(2k+1)!!,&i\text{ odd}.
\end{cases}
```
Replace $\pi/4$ in the positive term by $3/4$ and in the error by $4/5$. Write $M_r(N)$ for the relaxed positive lower bound and $\overline V_r(N)$ for the error upper bound. The program gives
```math
\left\lfloor 1000\overline V_r(N)/M_r(N)\right\rfloor
=278,\ 339,\ 391,\ 575\qquad(r=9,10,11,12),
```
and $M_r(N)>300000W$. Thus throughout $n\ge N$ the error is less than $3/5$ of the positive term and (7) exceeds $100000W$.

It remains to treat $300\le n<N$. For $r=11,12$ the program checks term by term that
```math
\min_{0\le a\le30}D_r(n-a)
-\sum_{j \lt r}\max\left(0,\max_{0\le i\le n}(-D_j(i))\right)\ge100000,
```
and verifies $D_9(n),D_{10}(n)>0$. This proves (2).

## 5. Reproducing the computation

The following program uses only the standard library of Python 3.9 or later. Leave assertions enabled. It verifies (4) and (7) first, then computes the finite coefficients. The four columns of the final two lines give $\varepsilon$, the minimum difference among the first 300 terms, the small-range minimum for $h\ge123$ and the positions attaining it. The expected lines are `0 -908 333 [128]` and `1 0 13522 [123]`. Equation (3) ensures that later terms do not change these minima.

~~~python
from math import comb, factorial as fac, prod, isqrt
from fractions import Fraction as F
from functools import cache
from operator import add

N=160**2
w=[t*(t+1) for t in range(1,8)]
W=prod(w)
e=[1]+[0]*(7*840-1)
for d in w:
    for n in range(d,len(e)):
        e[n]+=e[n-d]
for s in [-1,1]:
    for r in range(0,840,2):
        a=[120*160000*(n+40)**3+s*(360*W*e[n]-n**6-504*n**5-97860*n**4)
           for n in range(r,len(e),840)]
        while a:
            assert a[0]>=0
            a=[y-x for x,y in zip(a,a[1:])]

def c(p,i,x):
    k=p+i//2
    return x**(i//2)*(F(1,fac(k)) if i%2==0 else F(2**k,prod(range(1,2*k+2,2))))
@cache
def U(p,l):
    return sum(comb(l,i)*c(p,i,F(4,5))*160**(2*p+i) for i in range(l+1))
def parts(n,m=1):
    if n==0: yield ()
    for j in range(m,n+1):
        for a in parts(n-j,j):
            yield (j,)+a
V=0
for r in range(13):
    for a in parts(r):
        z=prod(a)*prod(fac(a.count(j)) for j in set(a))
        l=len(a)
        o=sum(j%2 for j in a)
        V+=(352000*U(3,l)+2*sum(v*U(p,l-min(o,p)) for p,v in [(6,1),(5,84),(4,3262)]))/z
    if r>=9:
        M=F(9,10)*c(5,r,F(3,4))*160**(10+r)/fac(r)
        print('bound',r,1000*V//M,M//(3*W))
        assert 5*V<3*M and M>300000*W

def table(m,k):
    p=[[1]+[0]*(m-1) for _ in range(k+1)]
    for b in range(1,isqrt(m-1)+1):
        d=b*b
        for j in range(1,k+1):
            p[j][d:]=map(add,p[j][d:],p[j-1][:-d])
    for row in p:
        for d in w:
            for n in range(d,m): row[n]+=row[n-d]
        for n in range(m-1,0,-1): row[n]-=row[n-1]
    return p
D=table(N,12)
u=[0]*13
for n in range(N):
    for j in range(13): u[j]=max(u[j],-D[j][n])
    if n>=300:
        assert D[9][n]>0 and D[10][n]>0
        for r in [11,12]:
            assert min(D[r][n-30:n+1])-sum(u[:r])>=100000
D=table(300,300)
assert D[8][23]<0
for r in range(9,301):
    assert min(D[r])==0
    assert [n for n,x in enumerate(D[r]) if x==0]==[1,3,5,7]+[11]*(r==10)
for n in range(300):
    for b in range(1,18):
        assert sum(D[j][n-(12-j)*b*b] for j in range(13) if n>=(12-j)*b*b)>=0

def H(j,k):
    a=[0]*300
    for r in range(j,k+1,2):
        d=(r-1)**2//4
        for n in range(d,300): a[n]+=D[r][n-d]
    return a
for j in [0,1]:
    f=H(j,300)
    assert min(f)>=-1000
    for t in range(8,17):
        d=t*(t+1)
        for n in range(d,300):
            f[n]+=f[n-d]
        assert min(f)>=-1000
    assert [i-1 for i in range(1,300) if f[i]<0]==([*range(0,120,2),122] if j==0 else [])
    assert [i-1 for i in range(1,300) if f[i]==0]==([1,4] if j else [])
    if j==0: assert (f[121],f[123])==(8,-305)
    m=min(f[124:])
    h=[i-1 for i in range(124,300) if f[i]==m]
    assert (m,h)==[(333,[128]),(13522,[123])][j]
    print(j,min(f),m,h)
~~~
