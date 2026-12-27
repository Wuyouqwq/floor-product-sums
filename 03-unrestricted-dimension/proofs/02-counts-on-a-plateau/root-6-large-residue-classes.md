# Negative mass on the $1/\sqrt6$ lattice when at least 13 numerators have residue 1 or at least 13 have residue 5

The second stage of the [three-stage computation](root-6-only-tie.md#computational-appendix-on-three-ranges-of-consecutive-differences) sums only levels with at most 12 numerators in each of the classes 1 and 5 modulo 6. Here we bound the sum of the absolute values of the negative terms over the remaining levels. [Section 2 of the proof combining the six columns](root-6-only-tie.md) also uses this bound at larger indices.

We use the [counting formula within a plateau](../../02-counts-and-inverse-questions/recurring-counts.md). Order the multiplicities as $m=(a,x,z,y,b)=(m_1,m_2,m_3,m_4,m_5)$ and write $H_{ij}=ij\bmod6$ and $j=\sum i m_i\bmod6$. The baseline deficit is
```math
s(m)=\{m^{\mathsf T}Hm-6(a+b)-12(x+y+z)+j(6-j)\}/12.
```
Let $g_i(t)=3t(t-1)+it$. Let $S_{i,k}$ count partitions into at most $k$ positive parts of weights $g_i(t)$, and let $E$ contain only the seven geometric factors for $g_0(2),\ldots,g_0(8)$. Write
```math
D_m(v)=[q^v]\,(1-q)E\prod_{i=1}^5 S_{i,m_i}.
```
Label the step from $h$ to $h+1$ by the deficit $n=h+1$ at its right endpoint. For fixed $m$ the remaining deficit is $v=n-s(m)$. If $a\ge13$ or $b\ge13$, we prove below that $D_m(v)>3\cdot10^8$ for $v\ge2500$. Even when the total deficit $n$ is large, many levels may have just appeared and have very small $v$. We must therefore also estimate their negative contributions.

Fix $n$ and sum $\max(0,-D_m(n-s(m)))$ over all multiplicity vectors $m$ satisfying $a\ge13$ or $b\ge13$. Even the **total across all six columns** is at most the corresponding bound in the table. Each bound applies separately at every $n$ in its range. It does not sum over different $n$.

| Range of the right endpoint $n$ | Upper bound for the sum of absolute values of negative terms |
|---|---:|
| $0\le n\le999$ | $`7\,900\,367\,044\,342`$ |
| $0\le n\le3999$ | $`565\,607\,552\,733\,014\,471`$ |

For any $n\ge0$ we also have the following uniform bound. Write $M=6+\lfloor\sqrt{36+12n}\rfloor$. The local symbol $M$ bounds the total number of numerators with nonzero residue and is unrelated to the target in the original problem.
```math
16448\binom{M-8}{5}+368089\binom{M-10}{4}
+418924267728888231\binom{M-10}{3}.
```
A binomial coefficient is zero when the upper index is smaller than the lower index.

## Positivity for remaining deficits of at least 2500

Take $r=1$ or $5$ and require $m_r\ge13$. Consider $`D^r_k(v)=[q^v]\,(1-q)E S_{r,k}`$ in isolation. On $0\le v<4000$ take the pointwise minimum over $k\ge13$ as our lower bound $f(v)$. Thereafter use $f(v)=v^{10}/10^{27}$ by the [single-class estimate](root-6-shifted-differences.md).

Write $S$ for the product of the other four factors $S_{i,m_i}$ and $S(u)$ for its coefficients. Define
```math
p_r(l)=\sum_{\substack{i\in\{1,\ldots,5\}\setminus\{r\},\ t\ge1\\g_i(t)\mid l}}g_i(t).
```
For $u>0$,
```math
uS(u)\le\sum_{l=1}^{u}p_r(l)S(u-l).
```
Indeed, in each tuple of partitions, if a part of weight $g$ occurs $k$ times, count $g$ once for each $j=1,\ldots,k$. For fixed $j$, removing $j$ copies of this part and padding with zeros gives an injection into the level of weight $u-jg$.

For any $v\ge2500$ we seek a lower bound for $\sum_i f(i)S(v-i)$. Process $i=0,\ldots,2499$ in order. Whenever $f(i)<0$, set
```math
 c_i=10^{-9}\left\lceil\frac{-10^9 f(i)}{2500-i}\right\rceil,
 \quad f(w)\leftarrow f(w)-c_i p_r(w-i)\quad(w>i),\qquad f(i)\leftarrow0.
```
By the deletion inequality above and $v-i\ge2500-i$, no operation increases the convolution. For the first 4000 terms the program gives

| $r$ | $\sum c_i$ | Floor of the smallest updated lower bound on $2500\le w<4000$ |
|---:|---:|---:|
| 1 | 0.100291871 | 774328805 |
| 5 | 1499.709622693 | 336539338 |

The positive weights are distinct, so $p_r(l)\le l(1+\log l)$, since the sum of reciprocals of all divisors is at most the harmonic sum. For $w\ge4000$ each $p_r(w-i)\le w^2/400$. Hence the updated tail is at least
```math
w^{10}/10^{27}-1500w^2/400>3\cdot10^8 .
```
All coefficients are now nonnegative. Retaining only the term with $S(0)=1$ in the convolution gives $D_m(v)>3\cdot10^8$, independently of the four remaining multiplicities.

## Grouped estimates for the first 2500 terms

**Why separate the cases by odd residues?** All weights for residues 2 and 4 are even, so negative terms of the same parity can accumulate. For example, with $m=(0,2,0,2,14)$ the counts at $v=606,607$ are 215097427 and 214783347 respectively, a difference of $-314080$. Thus $-10^5$ cannot serve as a uniform lower bound for the difference of an individual vector. The program verifies the following grouped bounds.

| Condition | Lower bound for $D_m(v)$ |
|---|---:|
| $a\ge13,\ b+z>0$ | $-8224$ |
| $b\ge13,\ 1\le a\le12$ | $-812$ |
| $b\ge13,\ a=0,\ z>0$ | $-368089$ |
| $a\ge13,\ b=z=0$ | $-170220724231$ |
| $b\ge13,\ a=z=0$ | $-418924097508164000$ |

Let $R$ be the total number of numerators in the five classes. Write $u=a+b$ and $w=x+y$. Then
```math
m^{\mathsf T}Hm\ge u^2+3w^2+3z^2+4uw+6uz\ge R^2 .
```
Thus $s(m)\le n$ implies $R\le M$. In each of the first two rows, removing 13 specified numerators leaves at most $\binom{M-8}5$ possibilities. In the third row one class is empty. After removing 13 numerators of residue 5 and 1 of residue 3, there are at most $\binom{M-10}4$ possibilities. Each of the last two rows has at most $\binom{M-10}3$ possibilities, giving the bound for arbitrary $n$.

**A finer count by $x,y$ in the last two rows.** Write $`r\in\{1,5\}`$ for the only odd residue present and $k$ for its multiplicity. For fixed $x,y$,
```math
12s(m)\ge 4(x^2+y^2+xy)-12(x+y)+k(k+w_r),
\quad w_1=4(x+2y)-6,\quad w_5=4(2x+y)-6.
```
The right side is increasing for $k\ge13$ and is at least $4x^2+4y^2$, so $x,y\le110$ suffices when $n\le3999$. Let $`s_*`$ be the floor of the right side divided by 12. For each $`x,y`$ first take the pointwise lower bound over $`k\ge13`$. Then for each $`k`$ we need only look up the prefix minimum over $`0\le v\le\min(2499,n-s_*)`$. Adding these losses to the coarse bounds for the first three rows gives the bounds for the two initial ranges.

## Verification program

Use Python and NumPy with assertions enabled. The two `tail` lines check the estimate for $v\ge2500$, expressing $\sum c_i$ in units of $10^{-9}$. The final two lines print upper bounds on the total loss for $n\le999$ and $n\le3999$ for direct comparison with the opening table. The assertions use the slightly looser bounds $8\cdot10^{12}$ and $566\cdot10^{15}$, which still suffice for comparison with the positive increments already counted.

Given a lower bound $f$, after adding residue class $r$ the bound in row $k$ is $fS_{r,k}$. Grouping the allowed multiplicities, taking pointwise minima, and then multiplying by a nonnegative series still gives a lower bound. Introduce weights in decreasing order. When adding $g$, add the updated row $k-1$ shifted right by $g$ to row $k$. When retaining the first $N$ terms, rows with $k>\lfloor(N-1)/g\rfloor$ agree with the last computed row. Here $N\le4000$, so $t>40$ makes no contribution. After each addition cap large positive values at $2^{60}$, which can only lower the bound. Values below $-2^{60}$ trigger an error, so all intermediate sums have absolute value at most $2^{61}$.

~~~python
import numpy as np
from math import comb,isqrt,prod
def cost(r,t):return 3*t*(t-1)+r*t
def mat(f,r,cap=10000):
    n=len(f)
    k=min((n-1)//r,cap)
    v=np.empty((k+1,n),dtype=np.int64)
    v[0]=f
    m=0
    for i in range(40,0,-1):
        g=cost(r,i)
        if g>=n:continue
        M=min((n-1)//g,k)
        if M>m:v[m+1:M+1]=v[m]
        for j in range(1,M+1):
            y=v[j,g:]
            y+=v[j-1,:-g]
            if y.min()<-2**60:raise OverflowError
            np.minimum(y,2**60,out=y)
        m=M
    return v[:m+1]
def anchor(r,n=2500):
    assert prod(1+(n-1)//cost(0,t) for t in range(2,9))<2**60
    f=np.zeros(n,dtype=np.int64)
    f[0]=1
    for k in range(2,9):
        w=cost(0,k)
        for i in range(w,n):f[i]+=f[i-w]
    f[1:]-=f[:-1]
    return mat(f,r)[13:].min(axis=0)


def tail(r):
    p=[0]*4000
    for s in range(1,6):
        if s==r:continue
        for i in range(1,41):
            g=cost(s,i)
            for j in range(g,4000,g):p[j]+=g
    Q=10**9
    y=[int(x)*Q for x in anchor(r,4000)]
    C=0
    for i in range(2500):
        if y[i]>=0:continue
        c=(-y[i]+2499-i)//(2500-i)
        C+=c
        y[i]=0
        for j in range(1,4000-i):y[i+j]-=c*p[j]
    assert C<=1500*Q and min(y[2500:])>300000000*Q
    print('tail',r,C,min(y[2500:])//Q)
for r in (1,5):tail(r)
def meet(A,a,b=None):return A[a:b].min(axis=0)
def ev(f):return int(mat(meet(mat(f,2),0),4).min())
f,g=anchor(1),anchor(5)
b=meet(mat(f,5),1)
assert min(ev(b),ev(meet(mat(f,3),1)),ev(meet(mat(b,3),1)))>=-8224
X=mat(g,1)
for i,j in [(1,2),(2,3),(3,5),(5,10),(10,13)]:
    Z=mat(meet(X,i,j),3)
    for k,l in [(0,1),(1,2),(2,4),(4,8),(8,None)]:
        assert ev(meet(Z,k,l))>=-812
Z=mat(g,3)
for i,j in [(1,2),(2,3),(3,5),(5,10),(10,None)]:
    assert ev(meet(Z,i,j))>=-368089
assert ev(f)>=-170220724231 and ev(g)>=-418924097508164000
def pure(F,r,H):
    P=0
    for x,A in enumerate(mat(F,2,110)):
        for y,X in enumerate(mat(A,4,110)):
            q=4*(x*x+y*y+x*y)-12*(x+y)
            w=4*(x+2*y if r==1 else 2*x+y)-6
            if q+13*(w+13)>12*H:continue
            neg=np.minimum.accumulate(X)
            for a in range(13,7+isqrt(36+12*H)):
                v=(q+a*(w+a))//12
                if v>H:break
                P+=max(0,-int(neg[min(2499,H-v)]))
    return P
for H,B in [(999,8*10**12),(3999,566*10**15)]:
    M=6+isqrt(36+12*H)
    u=pure(f,1,H)+pure(g,5,H)
    total=u+2*8224*comb(M-8,5)+368089*comb(M-10,4)
    print(H,total)
    assert total<B
~~~
