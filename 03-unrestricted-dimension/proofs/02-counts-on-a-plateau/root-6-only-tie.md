# The only equality of adjacent counts on the $1/\sqrt6$ lattice

**Theorem.** If $g(M)=g(M-1)=p/\sqrt6$, the exact optimizer counts satisfy $N(M-1)\ge N(M)$. Equality holds only when $6\mid p$ and $M=H_6(p)$, in which case both counts are 27. In all other cases $N(M-1)-N(M)\ge5$.

The smallest equality occurs at [M = 15,768](../../../reader.html#score/15768), comparing $M$ with $`M-1=15\,767`$. Here $g(M)=g(M-1)=438/\sqrt6$. Decreasing the target by 1 at each step from the right endpoint 15,770 gives successive exact optimizer counts $1,8,27,27,\ldots$. Thus the first step from the reference value is precisely the third step from the right endpoint.

Write $p=6k+j$ with $0\le j<6$. A vector of $k$ copies of $\sqrt6$ and one $j/\sqrt6$ has objective equal to the reference value $H_6(p)=6\binom k2+kj$. Set $h=H_6(p)-M$ and denote by $A_{6,j}(h)$ the lattice count in the [plateau counting formula](../../02-counts-and-inverse-questions/recurring-counts.md). The starting index $L_j$ of a column in the table may be negative. The number of steps from that index to $h$ is $\ell=h-L_j$.

| $j$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Starting index $L_j$ | $-2$ | $-1$ | $-1$ | $-1$ | $-1$ | $-1$ |
| Smallest strictly positive increment | 7 | 8 | 6 | 5 | 7 | 8 |
| Unique starting index $h$ attaining this minimum | $-2$ | $-1$ | 0 | 0 | 0 | $-1$ |

This table applies to the six infinite sequences. For $N(M)$ compare only two targets on the same plateau. Every fixed initial segment of each column occurs on infinitely many plateaus.

**Why combine residue levels?** Remove the entries with numerator 6 and classify the remaining numerators by residue modulo 6. Increments for residues 2 and 4 are even, while those for residue 3 are multiples of 3. With these multiplicities fixed, the increment of a single level may be negative. For example, [one fixed multiplicity vector](root-6-two-large-multiplicities.md) gives adjacent difference $`-521\,292\,457`$. The monotonicity above concerns the sum of all multiplicity levels for the same $j$.

## How the proofs cover the entire table

Let $m=(a,x,z,y,b)$ record the respective multiplicities of numerators of residues $1,2,3,4,5$. Put $j=(a+2x+3z+4y+5b)\bmod 6$. Set
```math
\begin{aligned}
12s(m)={}&a^2+b^2+10ab-6(a+b)\\[0pt]
 &+4\big(x^2+y^2+xy-3(x+y)+(a+2b)x+(2a+b)y\big)\\[0pt]
 &+3z(z-4+2a+2b)+j(6-j).
\end{aligned}
```
This is the baseline deficit when each numerator first takes its least positive residue. For $g_r(i)=3i(i-1)+ri$ define
```math
 S_{r,k}=[w^k]\prod_{i\ge0}(1-wq^{g_r(i)})^{-1},\qquad
 E=\prod_{i=2}^8(1-q^{3i(i-1)})^{-1}.
```
Initially allow only seven types of parts with numerators divisible by 6, namely $12,18,\ldots,48$. Index adjacent deficits by the right endpoint $n=h+1$. We seek nonnegativity of
```math
 F_j(n)=\sum_{m\text{ in column }j} D_m(n-s(m)),\qquad
 D_m(v)=[q^v]\,(1-q)E\prod_{r=1}^5 S_{r,m_r}.
```
Here $D_m(v)$ is the difference for a fixed multiplicity level and $v=n-s(m)$ is the remaining deficit at the right endpoint after subtracting the baseline deficit. For $v<0$ the level has yet to appear and contributes zero. The sum $F_j(n)$ includes all multiplicity levels but only seven types of multiples of 6. Multiplying back the geometric series for the remaining multiples yields $A_{6,j}(n)-A_{6,j}(n-1)$. These series have nonnegative coefficients, constant term 1 and smallest positive weight 216. Thus nonnegativity of $F_j$ from the start of each column preserves the small indices in the table and all strictly positive lower bounds.

**What to check in the four ranges.** Every level of a given column satisfies $s(m)\ge L_j$, so $F_j(L_j)$ is the positive initial count in the column. After that, finite computations give the contributions of specified multiplicities. We bound the negative terms from omitted multiplicities separately. In each case subtract the possible losses from the positive lower bound for a single column.

1. **Through $n=500$.** The first calculation in the computational appendix enumerates all contributing multiplicities, yielding the minimum positive increase in each column, the unique equality and all positions of attainment.
2. **From 501 to 3999.** Sum the levels with $a,b\le12$ and no restrictions on the other three multiplicities. The second calculation in the appendix and the [total possible decrease from the other levels](root-6-large-residue-classes.md) give the following table. The right entry in each row is smaller than the left by more than $10^{12}$.

   | Right endpoint $n$ | Lower bound on the counted increment per column | Upper bound on omitted losses over all six columns |
   |---|---:|---:|
   | 501 to 999 | 16,851,803,882,623 | 7,900,367,044,342 |
   | 1000 to 3999 | 831,561,944,539,375,791 | 565,607,552,733,014,471 |

3. **From 4000 to 11000.** Sum over the finite range $\mathcal B$ below. The third calculation in the appendix gives an increase of at least $6\cdot10^{30}$ per column. Section 2 bounds the absolute negative contribution of the remainder by $3\cdot10^{30}$.
4. **Beyond 11000.** Section 3 proves that even a small portion of the positive contribution from $\mathcal B$ exceeds all remaining negative terms in magnitude.

The finite range here is
```math
 \mathcal B=\{0\le a\le18,\quad 0\le b\le12,\quad
 0\le x,y\le16,\quad 0\le z\le18\}.
```

## 2. Bounding the total negative contribution outside the finite range

Take $n\ge4000$, $\rho=\max(1,n/11000)$ and $R=6+\lfloor\sqrt{36+12n}\rfloor$. Only multiplicities or groups of multiplicities with $s(m)\le n$ need consideration. By the [bound on total multiplicity](root-6-large-residue-classes.md), every contributing vector satisfies $\sum m_i\le R$, in particular $R+5\le375\sqrt\rho$. All groupings below preserve $j$.

**First part.** Outside $\mathcal B$ first take levels with $a\ge13$ or $b\ge13$. Even including negative terms of levels satisfying this condition inside $\mathcal B$, the bound on the total number of numerators gives a sum of absolute negative contributions at most
```math
16448\binom{R-8}5+368089\binom{R-10}4+418924267728888231\binom{R-10}3
 <4\cdot10^{24}\rho^{5/2}.
```

All remaining levels satisfy $a,b\le12$.

**Second part.** For $z\ge19$, if $y\ge17$ or $x\ge20$, the [lower bound when both classes have at least 17 entries](root-6-two-large-multiplicities.md) bounds the sum of absolute negative contributions by
```math
503783786\binom{R+5}5 <4\cdot10^{19}\rho^{5/2}.
```

**Third part.** The remaining levels split exactly into the following three cases. Fix $a,b$ and the multiplicities excluded from the grouping in the table. Here $r$ denotes a residue class with at least 17 numerators, $s$ the residue class to be grouped and $c$ the remaining even residue.

| Condition | $(r,s,c)$ | Multiplicities grouped together | Parameter $t$ |
|---|---|---|---|
| $z\le18,\ x\ge17$ | $(2,3,4)$ | $z\le18$ of the same parity | $a+b$ |
| $z\le18,\ x\le16,\ y\ge17$ | $(4,3,2)$ | $z\le18$ of the same parity | $a+b$ |
| $z\ge19,\ y\le16,\ x\le19$ | $(3,2,4)$ | $x\le19$ congruent modulo 3 | $a+2b+y$ |

We need **a contribution of at least $-2\cdot10^{23}$ per group**, proved in Section 4. With $j$ fixed, each $(a,b,x,y)$ in the first two rows allows only one parity, and each $(a,b,y,z)$ in the last row allows only one residue modulo 3. Select one contributing vector per group to count the groups. Thus each column has at most
```math
 169\left(\binom{R+2}2+17(R+1)\right)
```
such groups. Summing all three parts and using $R+5\le375\sqrt\rho$ gives a sum of absolute negative contributions less than $3\cdot10^{30}\rho^{5/2}$.

## 3. How positive contributions inside the finite range dominate all negative terms

We first give an estimate used repeatedly. Let $S$ be a product of factors $S_{r,k}$ yet to be restored, with coefficients $S(u)$. Let $p_A(l)$ sum all positive weights in these classes that divide $l$. For each repeated part delete one copy, two copies and so on up to all copies in turn. This gives the [deletion inequality](root-6-large-residue-classes.md)
```math
 uS(u)\le\sum_{l=1}^u p_A(l) S(u-l).
```
To estimate the convolution $\sum_i f(i)S(v-i)$ for $v\ge H$, eliminate negative $f(i)$ in increasing order. At each step require $i<H$ and put
```math
 c_i=10^{-4}\left\lceil\frac{-10^4 f(i)}{H-i}\right\rceil,\qquad
 f(i)\gets0,\qquad f(w)\gets f(w)-c_i p_A(w-i)\quad(w>i).
```
Since $v-i\ge H-i$, this still gives a lower bound. The positive weights are distinct, so for $w\ge4000$
```math
 p_A(w-i)\le w(1+\log w)\le w^2/400.
```
If we compare only $v<N$, we need compute only through term $N-1$.

For each $(x,z,y,b)$ in $\mathcal B$ and fixed column $j$, group the admissible $a=e,e+6,\ldots\le18$, where $`e\in\{0,\ldots,5\}`$. Put $t=2x+3z+4y+5b\le210$ and $s_0=s(e,x,z,y,b)\le768$. Changing $a$ to $u$ adds the deficit
```math
 \delta_u=(u-e)(u+e-6+2t)/12\in[0,800].
```
First combine the levels for residue 1 to obtain
```math
 (1-q)E\sum_{u=e,e+6,\ldots\le18}q^{\delta_u} S_{1,u}.
```
For $w<4000$ take a pointwise lower bound over all $e,t$. At larger indices the [single-class shift estimate](root-6-shifted-differences.md) shows that the final level $13\le u\le18$ still contributes at least $6w^{10}/10^{27}$ after all possible losses at earlier levels of the same congruence class.

Take $H=10000$ and $`A=\{2,3,4,5\}`$. After eliminating negative terms among the first 4000 coefficients, the verification program gives $\sum_i c_i\le50000$. Each later coefficient is still at least
```math
 6w^{10}/10^{27}-50000w^2/400\ge3w^{10}/10^{27}.
```
Thus for $n\ge11000$ we have $v=n-s_0\ge10000$, and each group contributes a nonnegative amount. Keep just the group with $(x,z,y,b)=(16,18,16,12)$. The remaining four classes admit more than $10^{27}$ choices with total additional weight $u\le5000$, as verified by the program. Here $w=n-s_0-u\ge5000\rho$, so this group alone contributes more than
```math
 10^{27}\cdot\frac{3(5000\rho)^{10}}{10^{27}}>10^{37}\rho^{10}.
```
This covers all negative terms of Section 2.

## 4. A uniform estimate after combining two residue classes

Use the last table of Section 2. Write $u$ for the values of $m_s$, with minimum $e$ and step $6/s$. Subtracting the baseline deficits of Section 1 gives
```math
 d_u=
 \begin{cases}
 (u-e)(u+e-4+2t)/4,&s=3,\\[0pt]
 (u-e)(u+e-3+t)/3,&s=2 .
 \end{cases}
```
Put $\delta_u=d_u-\min d_u$. Only the first two terms need be considered for the minimum. Start at the smallest baseline deficit of the group and write $v$ for the remaining deficit after subtracting it. First consider the combined series for the two classes
```math
 P=(1-q)E S_{r,m_r}\sum_u q^{\delta_u} S_{s,u}.
```
When $s=3$, the last $u$ is 17 or 18 and the shift is at most 300. When $s=2$, the last $u$ is 17, 18 or 19 and the shift is at most 450. By the [two-class shift estimate](root-6-shifted-differences.md), for $w\ge4000$,
```math
 [q^w]P\ge8w^{10}/10^{21}.
```
We must still restore the three factors $S_{1,a},S_{5,b},S_{c,m_c}$. Perform the following two checks for each of the three values of $r$.

**For $v\ge20000$.** For $w<4000$ enumerate all $e,t$ and take the pointwise lower bound over every case with $m_r\ge17$. Take $H=20000$ and $`A=\{1,5,c\}`$, and eliminate negative terms as in Section 3. The values of $\sum_i c_i$ rounded upward for the three rows are respectively
```math
 137860479395,\qquad18291244538,\qquad401031457.
```
all less than $1.4\cdot10^{11}$. Therefore for $w\ge4000$ the remaining coefficient lower bound is still at least $8w^{10}/10^{21}-1.4\cdot10^{11}w^2/400>0$.

**For $0\le v<20000$.** Retain $t,e$ this time and take pointwise lower bounds on smaller intervals of $m_r$. The left endpoints of the intervals are

- $17,21,25,28,31,34,38,43,49,60,90$ for $r=2$.
- $17,25,42,90$ for $r=4,3$.

The last interval is unbounded. Since the positive weights are at least $r$, multiplicities above $\lfloor3999/r\rfloor$ give the same first 4000 coefficients as that multiplicity itself. Append the lower bound $\lfloor8w^{10}/10^{21}\rfloor$ for $4000\le w<20000$. For each $a,b$ consistent with $t$ multiply back $S_{1,a}$ and $S_{5,b}$ in turn. If restoring the first class gives nonnegativity throughout, the two remaining classes preserve it. For the other cases take a pointwise lower bound $V$.

Only the final factor $S_{c,m_c}$ remains. For $4000\le v<20000$ take $H=4000$ and $`A=\{c\}`$. After elimination check directly that the first 20000 coefficients are all nonnegative. For $0\le v<4000$ let $B$ count class $c$ without a multiplicity limit. The absolute negative contribution is at most
```math
 \max_{0\le u<4000}B(u)\cdot\sum_{w<4000}(-V(w))_+ .
```
For the three rows the results are respectively below $7.25\cdot10^{20},9.93\cdot10^{20},1.22\cdot10^{23}$, all within the required bound $2\cdot10^{23}$. This proves the final estimate of Section 2.

## 5. Reproducing the checks

This section and the appendix each give an independent Python program. Keep assertions enabled in both. The first requires NumPy and checks the estimates in Sections 3 and 4. The `core` line checks the positive contribution after combining the residue-1 levels. The three `pair` lines correspond respectively to $r=2,4,3$ in the last table of Section 2. Each loss bound in the final column must be at most $2\cdot10^{23}$. The second code block, in the appendix, uses only the standard library and checks the three finite computations in Section 1. The loss bounds for the first two parts of Section 2 are checked separately in the cited proofs.

- When multiplying by $S_{p,k}$, group the terms by number of positive weights. If exactly $k$ occur, reduce each index by one and use $g_p(i+1)=p+g_{p+6}(i)$ to obtain $S_{p,k}=S_{p,k-1}+q^{pk}S_{p+6,k}$. In the function `chain`, the variable $h$ records only the weight already deducted per part, allowing shorter arrays.
- With signed 64-bit integers, cap each positive result after addition at $3\cdot10^{18}$ and verify that no negative value falls below $-4\cdot10^{18}$. Both operands belong to this interval, so addition cannot overflow. Only addition, shifting and minima are used here, so truncating positive values downward preserves lower bounds. Elimination and large counts use Python integers separately.

~~~python
from itertools import product, groupby
from operator import add
import numpy as np

def coeff(a,b):return 3*b*(b-1)+a*b
def geom(p,s):
    for i in range(s,len(p)):p[i]+=p[i-s]
def base():
    p=[1]+[0]*3999
    for i in range(2,9): geom(p,coeff(0,i))
    assert max(p)<10**16
    return np.array([p[0]]+[y-x for x,y in zip(p,p[1:])],dtype='int64')

cap=3*10**18
def chain(f,p,h=0,K=10**9):
    N=len(f)-1
    assert min(int(f.min()),0)>=-4*10**18 and f.max()<=cap
    if h+p>N:return [f]
    pre=chain(f,p+6,h+p,K)
    cur=f.copy();out=[cur]
    for k in range(1,1+min(K,N//(h+p))):
        w=p*k;n=N+1-h*k
        cur=cur[:n].copy()
        cur[w:]+=pre[min(k,len(pre)-1)][:n-w]
        assert cur[w:].min()>=-4*10**18
        np.minimum(cur,cap,out=cur)
        out.append(cur)
    return out

def remove(f,A,H):
    n=len(f);p=[0]*n
    for a in A:
        b=1
        while (w:=coeff(a,b))<n:
            for i in range(w,n,w):p[i]+=w
            b+=1
    g=[int(x)*10000 for x in f];mass=0
    for i in range(n):
        if g[i]>=0:continue
        assert i<H
        c=(-g[i]+H-i-1)//(H-i)
        mass+=c;g[i]=0
        for j in range(1,n-i):g[i+j]-=p[j]*c
    return (mass+9999)//10000

def cost(a,x,z,y,b):
    j=(a+2*x+3*z+4*y+5*b)%6
    A=a*a+b*b+10*a*b-6*(a+b)
    U=x*x+y*y+x*y-3*(x+y)+(a+2*b)*x+(2*a+b)*y
    V=z*z-4*z+2*(a+b)*z
    return (A+4*U+3*V+j*(6-j))//12

def core():
    assert max(cost(*p) for p in product(range(6),range(17),range(19),
                                          range(17),range(13)))==768
    C=chain(base(),1,K=18)
    low=np.full(4000,cap,dtype='int64')
    for t in range(211):
        for e in range(6):
            v=C[e].copy()
            for u in range(e+6,19,6):
                d=(u-e)*(u+e-6+2*t)//12
                assert 0<=d<=800
                v[d:]+=C[u][:4000-d]
                assert v.min()>=-4*10**18
                np.minimum(v,cap,out=v)
            np.minimum(low,v,out=low)
    amount=remove(low,[2,3,4,5],10000)
    assert amount<=50000
    p=[1]+[0]*5000
    for r,k in [(2,16),(3,18),(4,16),(5,12)]:
        a=[p.copy()for _ in range(k+1)]
        i=1
        while (d:=coeff(r,i))<=5000:
            for j in range(1,k+1):
                a[j][d:]=map(add,a[j][d:],a[j-1][:-d])
            i+=1
        p=a[-1]
    assert sum(p)>10**27
    print('core',amount,sum(p),flush=True)

def joined(C,s,e,t):
    if s==3:shift=lambda u:(u-e)*(u+e-4+2*t)//4
    else:shift=lambda u:(u-e)*(u+e-3+t)//3
    step=6//s
    offset=-min(0,shift(e+step))
    f=np.zeros_like(C[0])
    for u in range(e,len(C),step):
        d=shift(u)+offset
        assert 0<=d<=(300 if s==3 else 450)
        f[d:]+=C[u][:4000-d]
        assert f.min()>=-4*10**18
        np.minimum(f,cap,out=f)
    return f

def outside(r):
    s=2 if r==3 else 3
    c=2 if r==4 else 4
    cuts=[17,21,25,28,31,34,38,43,49,60,90] if r==2 else [17,25,42,90]
    C=chain(base(),s,K=19 if r==3 else 18)
    U=np.full(4000,cap,dtype='int64')
    V=np.full(20000,cap,dtype='int64')
    ext=np.array([min(cap,8*w**10//10**21) for w in range(4000,20000)],dtype='int64')
    for t in range(53 if r==3 else 25):
        ab=[(a,b) for a in range(13) for b in range(13)
            if (0<=t-a-2*b<=16 if r==3 else a+b==t)]
        for e in range(6//s):
            D=chain(joined(C,s,e,t),r)
            for i,j in zip(cuts,cuts[1:]+[len(D)]):
                f=np.minimum.reduce(D[i:j])
                np.minimum(U,f,out=U)
                v=chain(np.concatenate((f,ext)),1,K=12)
                for a,group in groupby(ab,lambda ab:ab[0]):
                    if v[a].min()>=0:continue
                    z=chain(v[a],5,K=12)
                    for _,b in group:np.minimum(V,z[b],out=V)
    amount=remove(U,[1,5,c],20000)
    assert amount<=140000000000
    other=remove(V,[c],4000)
    B=[1]+[0]*3999;i=1
    while (d:=coeff(c,i))<4000:
        geom(B,d);i+=1
    loss=max(B)*sum(max(0,-int(x)) for x in V[:4000])
    assert loss<=2*10**23
    print('pair',r,amount,other,loss,flush=True)

core()
for r in (2,4,3):outside(r)
~~~

## Computational appendix on three ranges of consecutive differences

### Summation ranges and results

The sum $F_j(n)$ in Section 1 includes all multiplicity levels of column $j$. Restricting to a multiplicity range $\mathcal C$ gives the sum
```math
 F_{j,\mathcal C}(n)=
 \sum_{\substack{m\in\mathcal C\\m\text{ in column }j}}D_m(n-s(m)).
```
All three calculations use $E$ from Section 1, allowing only the seven positive weights $6,18,36,60,90,126,168$ from numerators divisible by 6.

**First range.** Multiplicities are unrestricted. Checking each $L_j<n\le500$ gives a unique zero difference at $(j,n)=(0,1)$, starting at the left index $h=0$. The opening table gives the minimum strictly positive increment in each column and all left indices attaining it. The program checks these using $h=n-1$.

**Second and third ranges.** Sum the specified levels within each column and then minimize over all $(j,n)$ in the indicated range. Positions here use the right index $n$.

| Right index range | Multiplicity conditions | Minimum increment | Position $(j,n)$ |
|---|---|---:|---|
| $501\le n\le999$ | $a,b\le12$, unrestricted $x,y,z$ | $`16\,851\,803\,882\,623`$ | $(3,501)$ |
| $1000\le n\le3999$ | $a,b\le12$, unrestricted $x,y,z$ | $`831\,561\,944\,539\,375\,791`$ | $(3,1000)$ |
| $4000\le n\le11000$ | $a\le18,\ b\le12,\ x,y\le16,\ z\le18$ | $`6\,802\,278\,948\,303\,110\,911\,193\,986\,320\,747`$ | $(3,4000)$ |

The second range is split at $n=1000$ to compare with the two loss bounds in the table in Section 1. The third includes only levels in $\mathcal B$. Its minimum increment exceeds $6\cdot10^{30}$. Here $\rho=1$, so even after subtracting the loss bound $3\cdot10^{30}$ from Section 2 for all levels outside $\mathcal B$, each column still increases strictly.

### Removing formally infinite upper limits

To bound $a,b$, $x,y$ and $z$ separately, split the baseline deficit from Section 1 into three parts.
```math
\begin{aligned}
j&=(a-b+2x-2y+3z)\bmod6,\qquad t=a+b,\\[0pt]
A&=a^2+b^2+10ab-6t,\\[0pt]
U&=x^2+y^2+xy-3(x+y)+(a+2b)x+(2a+b)y,\\[0pt]
V&=z^2-4z+2tz,\qquad s(m)=\frac{A+4U+3V+j(6-j)}{12}.
\end{aligned}
```
These expressions imply
```math
A=(t-3)^2-9+8ab\ge-9,\quad U\ge-3,\quad V\ge(z-2)^2-4 .
```
where $x^2+y^2+xy-3(x+y)+3=(x-1)^2+(y-1)^2+(x-1)(y-1)\ge0$. Thus $12s(m)\ge-33$ and, since $s(m)$ is an integer, $s(m)\ge-2$. When computing only terms with $s(m)\le N$ we have $A\le12N+24$, $V\le4N+7$ and $U\le3N+21/4$. Also $U\ge x^2-3x-2$ and similarly for $y$, so the following integer upper limits suffice.
```math
a,b\le 3+\lfloor\sqrt{12N+33}\rfloor,\qquad
x,y\le 3+\lfloor\sqrt{3N+9}\rfloor,\qquad
z\le2+\lfloor\sqrt{4N+11}\rfloor .
```
The program multiplies the total generating function by $q^3$, so the zero-based array index $i=n+3$ corresponds to right endpoint $n$ and left endpoint $h=i-4$. It suffices to retain $L=N+4$ coefficients.

### Fixing the two outer multiplicities and separating the middle three

Given $a,b$, only $x,y$ occur in $U$ and only $z$ in $V$. Set
```math
l=(x-y)\bmod3,\quad e=z\bmod2,\quad i=(a-b+2l)\bmod6.
```
Then $U\bmod3=(l^2+(a-b)l)\bmod3$ and $V\bmod4=e(1+2t)\bmod4$. For the initial shifts of the three groups use respectively
```math
1+\lfloor A/12\rfloor,\qquad 1+\lfloor U/3\rfloor,\qquad 1+\lfloor V/4\rfloor
```
These three numbers are nonnegative. The extra 3 in their sum is the table's index offset. Split the product for $x,y$ into three classes by $l$ and the series for $z$ into two classes by $e$, summing within each class.

Combine the first two groups first and add the carry $\lfloor((A\bmod12)+4(U\bmod3))/12\rfloor$. Since $A+4U\equiv-i(6-i)\pmod{12}$, the remaining residue modulo 12 depends only on $i$. We may now combine again by $(t,i)$ since $V$ depends only on $t$ and $z$. Finally multiply by the series for the $z$ group, put $j=(i+3e)\bmod6$, and shift right by
```math
\frac{(-i(6-i)\bmod12)+3(V\bmod4)+j(6-j)}{12}
```
positions to obtain exactly $s(m)+3$.

**Two further savings for the middle pair.** First put $\alpha=a+2b$, $\beta=2a+b$ and $w=x^2+y^2+xy-3(x+y)+3$. For fixed $y,\alpha,l$,
```math
1+\lfloor U/3\rfloor
=\left\lfloor\frac{w+\alpha x}3\right\rfloor+
 \left\lfloor\frac{((l^2+\alpha(l+y))\bmod3)+\beta y}3\right\rfloor.
```
The second term is independent of $x$. We need only sum the results for equal $\alpha,l$ with the shift of the first term. Every combination satisfying $a+2b=\alpha$ can reuse them.

Second, $S_{2,x}$ and $S_{4,y}$ contain only even powers. Halve their indices before multiplication and accumulate the results separately according to the parity of the shift. In the program $k=\lfloor w/6\rfloor$ is the minimum shift guaranteed after halving, so the final $k$ coefficients can be omitted before multiplication. Interleave the two outputs at the end.

### Exact verification with decimal fixed-point arithmetic

The following program uses the standard library of Python 3.9 or later and performs integer convolutions in batches by decimal fixed-point arithmetic. At width $B$ it packs the coefficient sequence $p$ as $\sum_i p_i10^{-Bi}$. Before differencing all numbers are nonnegative. Each intermediate coefficient is bounded by the product of the corresponding coefficient sums, each summed over all allowed multiplicities and retained degrees of its class. The code chooses the width from the decimal digit count of this integer bound, preventing carries across slots even at high degrees of the product. The half-length convolution of the middle pair uses its own width, expanded to the common width for all five classes on restoration.

The decimal context keeps $2BL+10$ digits, sufficient for the full product of two packed numbers of length $L$. Intermediate shifts in the halved computation take at most two more half-lengths, still within this precision. Truncation downward only discards whole slots no longer needed. Finally extract each slot as an ordinary integer, include the seven geometric series and difference term by term. The first checkpoint is `full 500 OK`. The next three lines follow the table order and give triples of minimum increase, $j$ and right endpoint $n$.

~~~python
from math import isqrt,prod
from decimal import Decimal,localcontext,ROUND_DOWN
def full(N):
    R=3+isqrt(12*N+33)
    return R,3+isqrt(3*N+9),2+isqrt(4*N+11),R
def g(i,r): return 3*r*(r-1)+i*r
def slots(i,K,L):
    p=[[1]+[0]*(L-1) for k in range(K+1)]
    b=1
    while (d:=g(i,b))<L:
        for k in range(1,K+1):
            p[k][d:]=map(int.__add__,p[k][d:],p[k-1][:-d])
        b+=1
    return p

def encode(v,B):
    return Decimal(''.join(str(n).zfill(B) for n in v)).scaleb(-B*(len(v)-1))

def mulXY(P,R,S,X,L,B):
    A=len(str(sum(map(sum,P[2]))*sum(map(sum,P[4]))))
    h=(L+1)//2
    cut=[Decimal(1).scaleb(-A*i) for i in range(h)]
    p=[encode(v[::2],A) for v in P[2]]
    q=[encode(v[::2],A) for v in P[4]]
    groups=[[] for _ in range(R+2*S+1)]
    U={}
    for a in range(R+1):
        for b in range(S+1):
            groups[a+2*b].append((a,b,2*a+b))
            U[a,b]=[Decimal(0)]*6
    for y in range(X+1):
        pairs=[]
        for x in range(X+1):
            w=x*x+y*y+x*y-3*(x+y)+3
            k=(w//3)//2
            if k>=h: continue
            c=cut[h-1-k]
            v=(p[x].quantize(c)*q[y].quantize(c)).quantize(c)
            pairs.append((w,x,(x-y)%3,v))
        for i,G in enumerate(groups):
            if not G: continue
            H=[Decimal(0)]*6
            for w,x,l,v in pairs:
                t=(w+i*x)//3
                if t<L:H[2*l+t%2]+=v.scaleb(-A*(t//2))
            for l in range(3):
                r=(l*l+i*(l+y))%3
                for a,b,j in G:
                    t=(r+j*y)//3
                    for e in (0,1):
                        if t+e<L:
                            U[a,b][2*l+(t+e)%2]+=H[2*l+e].scaleb(-A*((t+e)//2))
    def widen(D):
        s=[format(v.quantize(cut[-1]),'f').replace('.','').zfill(A*h) for v in D]
        return Decimal(''.join(s[i%2][A*(i//2):A*(i//2+1)].zfill(B) for i in range(L))).scaleb(-B*(L-1))
    def fetch(a,b):
        D=U[a,b]
        return [widen(D[2*l:2*l+2]) for l in range(3)]
    return fetch

def calc(N,bounds):
    R,X,Z,S=bounds; L=N+4
    P={i:slots(i,k,L) for i,k in enumerate((R,X,Z,X,S),1)}
    B=len(str(prod(sum(map(sum,A)) for A in P.values())))
    with localcontext() as c:
        c.prec=2*B*L+10
        c.Emax=c.prec*4; c.Emin=-c.Emax
        c.rounding=ROUND_DOWN
        cut=Decimal(1).scaleb(-B*(L-1))
        def multiply(x,y):return (x*y).quantize(cut)
        def shift(x,d):return x.scaleb(-B*d).quantize(cut)
        p={i:[encode(v,B) for v in P[i]] for i in (1,3,5)}
        fetch=mulXY(P,R,S,X,L,B)
        out=[Decimal(0)]*6
        for t in range(R+S+1):
            V=[Decimal(0)]*2
            for z in range(Z+1):
                d=(z*z-4*z+2*t*z)//4+1
                if d<L:V[z%2]+=shift(p[3][z],d)
            H=[Decimal(0)]*6
            for a in range(max(0,t-S),min(t,R)+1):
                b=t-a
                A=a*a+b*b+10*a*b-6*t
                if A>12*(N+2):continue
                B0=A//12+1
                Q=shift(multiply(p[1][a],p[5][b]),B0)
                for l,v in enumerate(fetch(a,b)):
                    j=(a-b+2*l)%6
                    h=(A%12+4*((l*l+(a-b)*l)%3))//12
                    H[j]+=shift(multiply(Q,v),h)
            for i in range(t%2,6,2):
                if not H[i]:continue
                for e in range(2):
                    j=(i+3*e)%6
                    h=((-i*(6-i))%12+3*((e*(1+2*t))%4)+j*(6-j))//12
                    out[j]+=shift(multiply(H[i],V[e]),h)
        ans=[]
        for x in out:
            v=format(x,'f').replace('.','').zfill(B*L)
            assert len(v)==B*L
            p=[int(v[i:i+B]) for i in range(0,len(v),B)]
            for t in range(2,9):
                d=3*t*(t-1)
                for i in range(d,L):p[i]+=p[i-d]
            for i in range(L-1,0,-1):p[i]-=p[i-1]
            ans.append(p)
        return ans

def minimum(P,lo,hi):
    return min((v,j,i-3) for j,a in enumerate(P)
               for i,v in enumerate(a) if lo+3<=i<=hi+3)

A=calc(500,full(500))
for j,a in enumerate(A):
    start=2 if j==0 else 3
    assert [(i-3,x) for i,x in enumerate(a) if i>=start and x<=0]==([(1,0)] if j==0 else [])
    v=min(x for x in a[start:] if x>0)
    assert (v,[i-4 for i in range(start,len(a)) if a[i]==v])==[(7,[-2]),(8,[-1]),(6,[0]),(5,[0]),(7,[0]),(8,[-1])][j]
print('full 500 OK',flush=True)

_,X,Z,_=full(3999)
A=calc(3999,(12,X,Z,12))

for lo,hi,m in [(501,999,16851803882623),(1000,3999,831561944539375791)]:
    result=minimum(A,lo,hi)
    print(result,flush=True)
    assert result==(m,3,lo)

A=calc(11000,(18,16,18,12))
result=minimum(A,4000,11000)
print(result)
assert result==(6802278948303110911193986320747,3,4000)
~~~
