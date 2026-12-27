# The largest decrease on the $1/\sqrt6$ lattice when both class multiplicities are at least 17

**The count on a single level can drop sharply while the whole column remains nondecreasing.** The [main theorem for the 1/√6 lattice](root-6-only-tie.md) sums the increments over all multiplicity levels in a column. Here we fix the multiplicity vector $m=(a,x,z,y,b)$, recording the numbers of numerators of residues $1,2,3,4,5$ modulo 6, respectively. We require at least 17 numerators of residue 3 and at least 17 of some even nonzero residue, that is,
```math
z\ge17,\qquad \max(x,y)\ge17.
```
Both $a,b$ and the multiplicity of the remaining even residue may be arbitrary nonnegative integers. Let
```math
g_r(t)=3t(t-1)+rt,\quad
S_{r,k}=[u^k]\prod_{t\ge0}(1-uq^{g_r(t)})^{-1},\quad
E_T=\prod_{t=2}^{T}(1-q^{3t(t-1)})^{-1}.
```
Since $g_r(0)=0$, $S_{r,k}$ counts unordered sums of at most $k$ positive weights. Set
```math
D_{T,m}(v)=[q^v]\,(1-q)E_T\prod_{r=1}^5 S_{r,m_r}.
```

Write $n=h+1$ for the total deficit at the right endpoint of an adjacent comparison. Subtracting [the baseline deficit of this level](root-6-only-tie.md#how-the-proofs-cover-the-entire-table) gives $v=n-s(m)$, so the formula above compares the counts on this level as the remaining deficit goes from $v-1$ to $v$. For $T=8$ we use only seven types of parts with numerator divisible by 6, as required in Section 2 of the main theorem. Taking $T=\infty$ restores all such parts and gives the largest decrease for the full multiplicity level.

**Theorem.** For $T=8,\infty$ the following table applies over all the multiplicities above and all $v\ge0$. The last column gives a lower bound for $v\ge L$. In both cases we also have a lower bound of $195v^{10}/10^{24}$ for $v\ge1300$.

| $T$ | Exact minimum | Last possible $v$ with a negative value | $L$ | Lower bound for $v\ge L$ |
|---|---:|---:|---:|---:|
| 8 | $`-503\,783\,786`$ | 637 | 638 | $27v^{10}/10^{24}$ |
| $\infty$ | $`-521\,292\,457`$ | 649 | 650 | $13v^{10}/10^{24}$ |

Both minima are attained at $m=(0,267,18,133,0)$ and $v=535$. With just seven types of parts with numerator divisible by 6, the partition count on this level falls from 465,909,834,936 to 465,406,051,150. With all such parts restored it falls from 467,288,214,732 to 466,766,922,275. Both adjacent counts increase, as does the size of the drop.

The last negative value in each row is attained with $m=(0,0,18,18,0)$, giving $-8634,-187807$ respectively. For the total negative mass we have
```math
\sum_{v\ge0}\max_m(-D_{T,m}(v))_+
\le
\begin{cases}
32\,482\,239\,600 & T=8,\\[0pt]
33\,797\,086\,327 & T=\infty.
\end{cases}
```

## 1. Nonnegativity at large indices

Take $r=2$ or 4. First retain only the two classes $r,3$, both with multiplicity at least 17. For $v<800$ let $f_r(v)$ be the pointwise minimum of
```math
[q^v]\,(1-q)E_8 S_{r,i}S_{3,k},\qquad i,k\ge17
```
over the allowed multiplicities. By the paired estimate in Section 1 of [Lower bounds for differences with one class, paired classes, and shifts on the lattice with denominator six](root-6-shifted-differences.md), for $v\ge800$ we can use $f_r(v)=\lfloor v^{10}/(5\cdot10^{21})\rfloor$ as a lower bound.

Multiply the factors for the other three classes by the tail of parts with numerator divisible by 6 appropriate to $T$. Denote the product by $S(q)$ and its coefficients by $S(u)$. Take the set of weights
```math
\mathcal G=\{g_i(t):i=1,5,6-r,\ t\ge1\}\ \cup\ \{g_0(t):t\ge9\},
\qquad p(d)=\sum_{\substack{w\in\mathcal G\\w\mid d}}w.
```
These weights are distinct. For fixed $t$ they increase with the residue, and $g_5(t)<g_0(t+1)$. Weighting each positive part by its weight and deleting $l\ge1$ identical copies gives
```math
u S(u)\le\sum_{d=1}^{u}p(d) S(u-d).
```
Indeed, a part of multiplicity $k$ is counted once for each $l=1,\ldots,k$. Deleting copies respects every multiplicity limit, and specifying the weight and the number deleted allows unique reconstruction. When $T=8$ the extra tail of parts with numerator divisible by 6 in $\mathcal G$ only relaxes the upper bound.

Fix $v\ge1300$. Process $f_r(0), f_r(1),\ldots$ in order. At a negative term $f_r(i)$ verify that $i<1300$ and take
```math
c_i=\left\lceil\frac{-f_r(i)}{1300-i}\right\rceil .
```
Replace that term by 0 and subtract $c_i p(w-i)$ at every $w>i$. Since $v-i\ge1300-i$, the weighted inequality above shows that this can only decrease the convolution $\sum_i f_r(i)S(v-i)$.

Checking through 4000 gives $C=\sum_i c_i$ equal to $90035,356945$ for the two orderings respectively. All negative terms are eliminated before 1300, and at least $195w^{10}/10^{24}$ remains for $1300\le w\le4000$. If $w>4000$ then $p(w-i)\le w(1+\log w)\le10w^2/4000$, so even after all deductions we have
```math
\left\lfloor\frac{w^{10}}{5\cdot10^{21}}\right\rfloor
-357000\frac{10w^2}{4000}\ \ge\ \frac{195w^{10}}{10^{24}} .
```
To see this, allow a rounding loss of 1, divide by $w^2$ and substitute $w=4000$. Keeping just the term with $S(0)=1$ in the convolution proves the claim for the upper range.

## 2. Six cases on the finite range

Truncate at $N=1299$. Compute lower bounds separately for $T=8$ and $T=\infty$. In the latter case include all parts with numerator divisible by 6 and weight at most $N$ from the outset to preserve cancellation between paired levels.

- If $x\ge17$, first divide $x$ into the five groups $[17,35],[36,55],[56,95],[96,174],[175,\infty)$. Compute the exact differences for the two classes with $z\ge17$, then take the pointwise minimum separately in each group. Add residues $1,5,4$ in order, each time taking the pointwise minimum over all multiplicities of the new class.
- If $x\le16$, handle all $y,z\ge17$ together, then add residues $1,5,2$ in order. For the final class minimize only over $0\le x\le16$.

Each series we multiply by has nonnegative coefficients, so pointwise minimization gives a rigorous lower bound. Increasing the multiplicity of class $r$ beyond $\lfloor N/r\rfloor$ adds only zero-weight parts. The six final bounds are as follows.

| Group | $T=8$ | $T=\infty$ |
|---|---:|---:|
| $17\le x\le35$ | $-416386498$ | $-432803444$ |
| $36\le x\le55$ | $-405693431$ | $-419477159$ |
| $56\le x\le95$ | $-482343601$ | $-498875157$ |
| $96\le x\le174$ | $-503560509$ | $-521069180$ |
| $x\ge175$ | $-503783786$ | $-521292457$ |
| $x\le16,\ y\ge17$ | $-106688755$ | $-111592711$ |

## 3. Verification program

Use Python 3.9 or later and NumPy with assertions enabled. The two `OK` lines correspond in order to $T=8$ and $T=\infty$. Each verifies the minimum, the starting index $L$ of the positive bound, the numerator of its coefficient, the upper bound on the negative mass, and an example attaining the last negative value.

The function `rows` introduces parts in decreasing order of weight. For fixed $r$ it computes the products with the various $S_{r,k}$ simultaneously. When weight $w$ is added, row $i$ becomes the old row $i$ plus the updated row $i-1$ shifted right by $w$. Rows with $i>N/w$ coincide with the last computed row and are copied only when more rows are next needed.

The program first checks with Python integers that after multiplying $E_T$ by the three classes $2,3,4$ with unrestricted multiplicities, every coefficient in the range is less than $2^{60}$. Thus in exact computations involving only these colors, each intermediate sum is a difference of two partition counts subject to this bound, and signed 64-bit integers suffice. When adding the three other classes, cap positive values at $2^{60}$ after each addition and check that negative values are at least $-2^{60}$. Each summand lies in this interval, preventing overflow, and capping can only weaken the lower bound. Both examples attaining equality use exact computations without capping.

~~~python
import numpy as np

N=1299
cap=2**60
def costs(r,H):
    t=1 if r else 9
    while (w:=t*(3*t+r-3))<=H:
        yield w
        t+=1

def geom(f,w):
    for i in range(w,len(f)):
        f[i]+=f[i-w]

# Truncate at N and introduce positive weights in descending order. Apply cap to the three outer colors.
def rows(f,r,k=None,clip=False):
    if k is None:k=N//r
    a=np.empty((k+1,N+1),np.int64)
    a[0]=f
    m=0
    for w in reversed(list(costs(r,N))):
        M=min(k,N//w)
        if M>m:a[m+1:M+1]=a[m]
        for i in range(1,M+1):
            v=a[i,w:]
            v+=a[i-1,:-w]
            if clip:
                assert v.min()>=-cap
                np.minimum(v,cap,out=v)
        m=M
    return a

constE=[1]+[0]*N
for i in range(2,9):geom(constE,3*i*(i-1))
def high(r,v):
    H=4000
    p=[0]*(H+1)
    for s in (1,5,6-r,0):
        for w in costs(s,H):
            for j in range(w,H+1,w):p[j]+=w
    a=v[:800].tolist()+[i**10//(5*10**21) for i in range(800,H+1)]
    C=0
    for i in range(H+1):
        if a[i]>=0:continue
        assert i<=N
        c=(-a[i]+N-i)//(N+1-i)
        C+=c
        a[i]=0
        for j in range(1,H+1-i):a[i+j]-=c*p[j]
    assert C<=357000
    assert all(a[i]*10**24>=195*i**10 for i in range(N+1,H+1))
    print('high',r,C)

def check(e,B,L,A,loss,last):
    g=e.copy()
    for r in (2,3,4):
        for w in costs(r,N):geom(g,w)
    assert max(g)<cap
    f=np.array(e,np.int64)
    f[1:]-=f[:-1]
    assert rows(rows(rows(f,3,18)[18],2,267)[267],4,133)[133,535]==B

    u=np.full(N+1,cap,np.int64)
    for r in (2,4):
        t=rows(f,r)
        y=np.array([rows(w,3)[17:].min(axis=0) for w in t[17:]])
        if L==638:high(r,y.min(axis=0))
        starts=[17,36,56,96,175,len(t)] if r==2 else [17,len(t)]
        for a,b in zip(starts,starts[1:]):
            v=y[a-17:b-17].min(axis=0)
            for s,k in [(1,None),(5,None),(6-r,None if r==2 else 16)]:
                v=rows(v,s,k,True).min(axis=0)
            print(r,a,int(v.min()),np.flatnonzero(v<0)[-1])
            u=np.minimum(u,v)
    assert u.min()==B and np.flatnonzero(u<0)[-1]==L-1
    assert all(int(u[i])*10**24>=A*i**10 for i in range(L,N+1))
    assert sum(-int(a) for a in u if a<0)==loss
    assert rows(t[18],3,18)[18,L-1]==last
    print('OK',B,L,A,loss,last)

check(constE,-503783786,638,27,32482239600,-8634)
for w in costs(0,N):geom(constE,w)
check(constE,-521292457,650,13,33797086327,-187807)
~~~
