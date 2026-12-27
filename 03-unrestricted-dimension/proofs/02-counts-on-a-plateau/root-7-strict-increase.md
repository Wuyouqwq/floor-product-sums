# Strict increase of the counts with the deficit on the $1/\sqrt7$ lattice

**Theorem.** Let $g(M)=p/\sqrt7$, $j=p\bmod7$ and $h=H_7(p)-M$. For $j=0,\ldots,6$ the seven residue columns given by the [counting formula within a plateau](../../02-counts-and-inverse-questions/recurring-counts.md) are all strictly increasing. More precisely,
```math
A_{7,j}(h+1)>A_{7,j}(h)\qquad (h\ge L_j).
```

| Numerator residue $j$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Starting index $L_j$ | $-2$ | $-1$ | $-1$ | $-1$ | $-1$ | $-1$ | $-1$ |
| Minimum one-step increase | 6 | 6 | 9 | 10 | 11 | 3 | 9 |
| All left endpoints $h$ attaining the minimum | $-2$ | 0 | 0 | 0 | 0, 1 | 2 | 0 |

**The smallest increment across the seven columns is 3.** For example, [M = 6,862,098](../../../reader.html#score/6862098) and $`M-1=6\,862\,097`$ both have minimum sum $9805/\sqrt7$. Here $j=5$ and the reference value is $`H_7(p)=6\,862\,100`$. As $h$ increases from 2 to 3, the number of exact optimizers increases from 59 to 62. The right endpoint of the plateau is 6,862,101, so the initial target $M$ lies at distance $h-L_5=3$ from it.

To apply this result to counts of exact optimizers we require $g(M)=g(M-1)=p/\sqrt7$, in which case $N(M-1)>N(M)$. The existence proof for the counting formula within a plateau ensures that every fixed finite initial segment of each column occurs on infinitely many plateaus.

Counts on a single multiplicity level can decrease. We also prove the following result for individual levels. If some nonzero residue occurs at least 10 times, then with only the first seven types of parts with numerator divisible by 7 retained, the decrease between adjacent terms is at most 2000. If the remaining deficit at the endpoint after subtracting the baseline deficit of that level is at least 2000, the count on that level increases strictly even after all parts with numerator divisible by 7 are restored.

## 1. Notation and outline of the proof

Let $m_i$ count the numerators of residue $i$ for $1\le i\le6$. Write
```math
H_{ik}=ik\bmod7,\quad b_i=i(7-i)+H_{ii},\quad
j=\sum i m_i\bmod7,\qquad
s(m)=\frac{m^{\mathsf T}Hm-b\cdot m+j(7-j)}{14}.
```
Note that $b=(7,14,14,14,14,7)$. For each $j$ we sum only over the corresponding vectors $m$. Throughout, $n=h+1$ is the deficit at the right endpoint of an adjacent comparison. Write
```math
g_r(t)=7\binom t2+rt,\qquad
S_{r,k}=[z^k]\prod_{t\ge0}(1-zq^{g_r(t)})^{-1}\quad(1\le r\le6),
\qquad E=\prod_{t=2}^8(1-q^{g_0(t)})^{-1}.
```
The series $S_{r,k}$ allows at most $k$ positive weights, with zeros filling unused slots. After omitting numerator 7, we temporarily allow only the seven types of parts with numerator divisible by 7 in $E$. The contribution of this level to the difference is
```math
D_m(n-s(m)),\qquad D_m(v)=[q^v]\,(1-q)E
\prod_{i=1}^6 S_{i,m_i}.
\tag{1}
```
Coefficients at negative indices are zero. Here $n$ is the right endpoint for the entire column, and $v=n-s(m)$ is the remaining deficit after subtracting the baseline deficit of one level. **The proof must control both indices.** Sections 2 and 3 fix the multiplicities and bound the increment on one level when $v$ is large. Section 4 divides the range of $n$ into intervals, sums positive and negative contributions, and restores all parts with numerator divisible by 7. Section 5 proves the starting thresholds needed for the single-class estimate. The computational appendix gives the two finite checks used in Section 4 for $n\le2000$.

## 2. Retaining a single nonzero residue

Write $D_{r,k}=(1-q)E S_{r,k}$ and denote its coefficients by $D_{r,k}(v)$. When discussing a single residue class we omit $r$ and write $D_k(v)$, where $k$ is an integer. Let $F(v)=5\cdot10^6(v/3000)^8$. We prove in this section that for every $r$ and $k\ge10$,
```math
D_{r,k}(v)\ge-300,\qquad
D_{r,k}(v)\ge0\ (v\ge600),\qquad
D_{r,k}(v)\ge F(v)\ (v\ge3000).
\tag{2}
```
For the first 3000 terms it suffices to compute directly through $k=\lfloor2999/r\rfloor$. Each positive weight is at least $r$, so further slots merely add zeros.

Let
```math
B_i(v)=\max\bigl(0,\max_{0\le u\le v}(-D_i(u))\bigr),
\quad G(v)=D_{10}(v)-\sum_{i<10}B_i(v).
```
Section 5 proves the following three bounds.
```math
G(v)\ge-160000,\quad G(v)\ge16 F(v)\ (v\ge3000),\quad
\sum_{i<10} B_i(v)\le F(v)/10\quad(r=1,\ v\ge20000).
\tag{3}
```
Taking the logarithmic derivative of the partition generating function with respect to $z$ gives
```math
k D_k=\sum_{t\ge0}\sum_{i=0}^{k-1}q^{(k-i)g_r(t)}D_i.
```
For $v\ge3000$ we induct on $k$. Equation (3) already gives the case $k=10$. For $k>10$ the contribution from $t=0$ is at least $16F(v)+(k-11)F(v)$. For each $t>0$ the terms $i=0,\ldots,10$ together contribute at least $G(v-(k-10)g_r(t))$, with negative indices interpreted as zero. Terms with $i>10$ can be negative only at remaining indices from 0 to 599. There are at most 600 of them, each at least $-300$. Since $g_r(t)\ge t^2$, the total loss is at most
```math
(160000+600\cdot300)\sqrt v<5F(v).
```
This proves (2).

## 3. Combining arbitrarily many residue classes

Let $S$ be the product of all factors in (1) except $D_{r,m_r}$. We need a single bound valid for all other multiplicities. Set
```math
p_r(a)=\sum_{g\mid a}g
```
Here $g$ runs over all positive weights from the other five residue classes and $g_0(t),t\ge9$, restricted to divisors of $a$. This choice of $p_r$ covers both versions of $S$. We may restore just the five residue classes or also restore every unused part with numerator divisible by 7. In the first case the extra weights only relax the upper bound. All weights are distinct. For fixed $t$ adjacent residues give weights differing by $t$, and the minimum in the next group exceeds the maximum in the current one. Write $S(u)=[q^u]S$. Then
```math
u S(u)\le\sum_{a=1}^u p_r(a) S(u-a).
\tag{4}
```
This counts each tuple of partitions with weights given by its parts. Count $g$ once whenever weight $g$ occurs at least $l$ times. For each $l\ge1$ delete $l$ such parts. The resulting multiplicities still satisfy the same upper bounds, and the deleted parts can be restored uniquely. Summing gives (4).

Given a coefficient lower bound $f(v)$, we seek an estimate of $\sum_v f(v)S(n-v)$ valid for every $n\ge L$. Process the indices in increasing order from $a=0$. Whenever $f(a)<0$ require $a<L$ and set
```math
c_a=\frac{\lceil10^6(-f(a))/(L-a)\rceil}{10^6},
\qquad
f(w)\leftarrow f(w)-c_a p_r(w-a)\quad(w>a),
\qquad f(a)\leftarrow0.
\tag{5}
```
Each operation can only decrease the convolution, because in (4) we have $u=n-a\ge L-a$. Thus if the resulting coefficients are all nonnegative, the original convolution is at least the sum of all retained terms. Write $C=\sum c_a$. Since $p_r(a)\le a(1+\log a)$, for $w\ge3000$ the total deduction over all operations is at most $10Cw^2/3000$.

For $0\le v<3000$ take the pointwise minimum in (2) over all $k\ge10$, and for $v\ge3000$ take $F(v)$. With $L=2000$ the program checks that all negative terms in the initial range are eliminated before $L$, that $C\le40$, and that at least 22000 remains for $L\le v<3000$. The tail also satisfies
```math
F(v)-400v^2/3000\ge22000 .
```
Consequently, whenever $m_r\ge10$ and $v=n-s(m)\ge2000$, keeping only the term with $S(0)=1$ in the convolution gives a difference of at least 22000 on that level. This remains true after restoring all parts with numerator divisible by 7. For levels with $v<2000$, Section 4 need only control the negative contributions in the truncated formula (1).

### Combining several levels of residue 1

First consider the levels with all $m_i<10$. Fix $m_2,\ldots,m_6<10$. Given $j$ let $a\in[0,6]$ be the prescribed residue of $m_1$, and put $u=\sum_{i=2}^6 i m_i\le180$. Take the baseline deficit $s_0=s(a,m_2,\ldots,m_6)$. Then for $m_1=a+7t$,
```math
s(m)=s_0+\delta_t,\qquad \delta_t=t(a+u)+7\binom t2 .
```
Combine all levels with $m_1<10$ and half of the corresponding level with $10\le m_1\le16$. Temporarily multiply the sum by 2 to obtain the following single-class series.
```math
\sum_{\substack{k=a+7t\\0\le k\le16}}
(1+[k<10])\,q^{\delta_t}D_{1,k}(q).
\tag{6}
```
Every shift lies in $[0,380]$.

For $0\le w<3000$ take the pointwise minimum in (6) over all choices of $a,u$. For $3000\le w<20500$ use the lower bound
```math
\min_{\substack{10\le k\le16\\w-380\le v\le w}}D_{1,k}(v)-2\sum_{i<10} B_i(w).
```
For larger indices (2) and (3) give the lower bound $F(w-380)-F(w)/5\ge F(w)/2$. Apply (5) to this sequence of lower bounds with $L=7000$. In the first 20500 terms the program verifies $C<2500$ and a remaining contribution of at least $w^3/3$ from 7000 onward. At larger indices $F(w)/2-25000w^2/3000>w^3/3$. Thus we can retain a strictly positive term whenever $n-s_0\ge7000$.

## 4. From finite-range lower bounds to the global theorem

In this section $M=\sum_i m_i$ denotes the total number of numerators of nonzero residue, independently of the target in the original problem. Since $H_{ij}\ge1$ and $b_i\le14$, we have $14s(m)\ge M^2-14M$. Thus the number of vectors with $s(m)\le n$ is at most
```math
B_*(n)=\binom{6+\lfloor7+\sqrt{49+14n}\rfloor}{6}.
```
We treat vectors with at least one $m_i\ge10$ separately from vectors with every $m_i\le9$.

### At least one residue class has multiplicity at least 10

For any such vector and any remaining deficit $v$ we have
```math
D_m(v)\ge-2000.
\tag{7}
```
Section 3 covers $v\ge2000$. For $0\le v<2000$ choose any $m_r\ge10$. Take each of $m_r=10,\ldots,16$ as a separate group, then use one group for $17\le m_r\le22$ and one for $m_r\ge23$. In each group first take the pointwise minimum of the single-class differences. Add the other five classes one at a time in increasing order of residue. If the preceding lower bound is $f$ and the new class $i$ has allowed multiplicity interval $J$, then
```math
f_{\mathrm{new}}(v)=\min_{k\in J}\sum_{a=0}^v f(v-a)[q^a]S_{i,k}
```
is still a lower bound, since the multiplying series have nonnegative coefficients. Split $J$ into $`\{0\},\{1\},[2,3],[4,7],[8,\infty)`$ and continue separately for each interval. For the last class we may compare all multiplicities directly. Each multiplicity need only run through $\lfloor1999/i\rfloor$. The program checks (7) index by index, ending a branch early whenever an intermediate lower bound is everywhere nonnegative.

### Right endpoints up to 2000

The computational appendix first checks all differences for $L_j<n\le300$. They are strictly positive in every column, with minima and locations as in the opening table. For $301\le n\le2000$ the appendix uses the congruence condition to give an upper bound $B(n)$ on the number of vectors in a single column satisfying $s(m)\le n$. It verifies that levels with all six multiplicities at most 9 contribute more than $8000B(n)$ in total. By (7) the remaining levels can offset at most $2000B(n)$, so each column still has a positive increment exceeding $6000B(n)$. The coarser bound $`B_*(n)`$ above suffices for the next two ranges.

### Right endpoints from 2001 to 8499

When every $m_i\le9$, each row of the matrix $H$ sums to 21, so $s(m)\le(6\cdot21\cdot9^2+12)/14<730$. More precisely, $m^{\mathsf T}Hm\le189M$ and $b\cdot m\ge7M$, hence $s(m)\le(182\cdot54+12)/14<703$. Also $s(m)\ge-2$. It suffices to compute for $1280\le v\le8502$.

In this range the program proves $D_m(v)\ge-10^{10}$ for every vector with all $m_i\le9$. Treat each value of $m_1$ separately and first take the pointwise minima above for the other multiplicities grouped into $`\{0\},\{1\},[2,3],[4,9]`$. If the resulting bound is insufficient, bisect the relevant interval, return to the preceding step and recompute. Large positive numbers may be capped at $2^{60}$ at any time. All updates use only addition, coefficient extraction and minima, so capping can only weaken the lower bound.

On the other hand, for $m=(a,9,9,9,9,9)$ with $3\le a\le9$ a direct check gives $D_m(v)\ge7\cdot10^{17}$. These seven vectors lie one in each column. Combining this with (7), the total increment in each column is at least
```math
7\cdot10^{17}-10^6\cdot10^{10}-2000 B_*(8500)>10^{17}.
```

### Right endpoints of at least 8500

Now $`B_*(n)\le(\sqrt{14n}+14)^6/720<5n^3`$. At the end of Section 3 we have $`s_0<703`$, so $`n-s_0\ge0.9n`$ and this quantity is at least 7000. Given $`j`$, each choice of $`m_2,\ldots,m_6\in[0,9]`$ determines a unique $`a`$. Apply the convolution bound for (6) and divide out the factor of 2 introduced in summation. Each group contributes at least $`(0.9n)^3/6`$. All remaining levels satisfy (7), including those from which we already took half. Thus the total increment in each column is at least
```math
10^5(0.9n)^3/6-2000 B_*(n)>2000n^3 .
```

### Restoring all parts with numerator divisible by 7

Set the coefficients before the first term of each column to zero. The first term itself is positive. We have proved that the sequence of differences is nonnegative, so multiplying back all missing geometric series cannot decrease any term. The least new part weight is $7\binom92=252$. This leaves the minimizing positions in the table unchanged and introduces no new ones. The global theorem follows.

## 5. An effective threshold for the single-class estimate

We give the analytic part of (3). The program checks indices below $N=160000$ directly. Write
```math
f_p(x)=x_+^p/p!,\quad W=\prod_{t=2}^8g_0(t),\quad
P=f_6+294f_5+3262(7/2)^2f_4.
```
Multiplying every weight in the periodic estimate (4) for the [1/√2 lattice](root-2-last-drop.md) by $7/2$ gives, when $7\mid u$,
```math
|W[q^u]E-7P(u)|\le 7\cdot160000(7/2)^3 f_3(u+140).
```
The coefficients vanish elsewhere. Taking $\zeta=e^{2\pi i/7}$ and forming adjacent differences gives
```math
W[q^u]\,(1-q)E=\sum_{a=0}^6\zeta^{au}\{P(u)-\zeta^{-a}P(u-1)\}+\rho_u,
\qquad |\rho_u|\le50000000 f_3(u+140).
```
At most one of two adjacent terms comes from a multiple of 7. Negative indices give zero.

For $\lambda=(l_1,\ldots,l_s)\vdash m$ write $`z_\lambda=\prod l_i\prod_j(\#\{i:l_i=j\})!`$. Expanding the cycle type formula for $S_{r,m}$ amounts to summing the expression above for each $\lambda$ with weight $1/z_\lambda$ over $u=n-\sum l_i g_r(t_i)$, $t_i\ge0$.

The main term for $a=0$ is at least $f_5(u-1)$. When $a\ne0$ each $7\nmid l_i$ gives a nontrivial factor $\zeta^{-arl_i t_i}$. In $f_p$ we may eliminate up to $p$ such coordinates, each introducing a factor of $5/2$. Specifically, choose $k\le p$ coordinates to eliminate. Write
$f_p(x-\sum l_i g_r(t_i))$ as the $k$-fold integral of $f_{p-k}(x-\sum y_i)$ over $y_i\ge l_i g_r(t_i)$, where $f_0=[x>0]$. Interchanging summation and integration gives $k$ partial sums of geometric series, each of modulus at most $1/\sin(\pi/7)<5/2$. The absolute value is therefore at most $(5/2)^k f_p(x)$.

Define
```math
I_{p,s}(x)=\frac{(\pi/14)^{s/2} x^{p+s/2}}{\Gamma(1+p+s/2)},\qquad
U_{p,s}(x)=\sum_{k=0}^s\binom sk2^{s-k}I_{p,k}(x).
```
The former is the integral of $f_p(x-\frac72\sum y_i^2)$ over the nonnegative orthant. Since $g_r(t)\ge\frac72(t-1)^2$ for $t\ge1$, using twice the value at zero plus the integral in each coordinate gives the upper bound $U_{p,s}(x)$. When all $l_i=1$ we reverse the comparison using $g_r(t)\le\frac72(t+1)^2$ and take the integral over $[1,\infty)^s$ as a lower bound. Accounting for the $s$ omitted strips of width 1, the sum is at least $I_{p,s}(x)-sI_{p,s-1}(x)$.

Therefore for $n\ge N$ the main term of $W D_m(n)$, even counting only the identity permutation, is at least
```math
L_m(n)=\frac{0.999 I_{5,m}(n)-mI_{5,m-1}(n)}{m!}\qquad(5\le m\le10),
```
Here we used $(1-1/n)^{5+m/2}\ge0.999$. For $0\le v\le n$ the error in $W D_m(v)$ is uniformly bounded by
```math
V_m(n)=\sum_{\lambda\vdash m}\frac1{z_\lambda}
\left\{51000000 U_{3,s}(n)+
12\sum_{p=4}^6 c_p(5/2)^{k_p} U_{p,s-k_p}(n)\right\},
```
where $(c_4,c_5,c_6)=(40000,294,1)$ and $`k_p=\min(p,\#\{i:7\nmid l_i\})`$. Here $(1+140/n)^8<1.02$. The quantity $V_m$ also bounds $WB_m(n)$ because the main term is nonnegative.

At $N$ the program uses the rational bounds $\pi/14\in[11/50,9/40]$ and $1/\sqrt{14}\in[4/15,27/100]$ to verify
```math
V_m \lt L_m\ (5\le m\le10),\qquad L_{10}-\sum_{m=0}^{10}V_m>16WF,\qquad
\sum_{m=0}^4 V_m \lt WF/20 .
```
All three inequalities continue to hold for $n\ge N$. Divide each by the power corresponding to its leading positive term. The ratios of the other terms to that power are nonincreasing. The leading exponents are $5+m/2$ in the first inequality, 10 in the second and 8 in the third, as one checks by substituting the definition of $s-k_p$. This proves the first two bounds in (3). For the last bound, the negative parts for $5\le i<10$ can arise only below $N$. At $N-1$ the program has already checked that the sum of all prefix bounds on the negative parts is at most $F(N-1)/20$. Adding the third inequality gives the result.

## 6. Verification program

Run the two Python programs in this section and the appendix separately using Python 3.9 or later with assertions enabled. The first program, in this section, requires NumPy and verifies the single-class estimate, (7), and the bounds needed for the middle range and the tail. The second program, in the appendix, uses only the standard library and checks sums of differences for the specified multiplicity ranges when $n\le2000$.

In the single-class tables each generating function is stored as one integer with 64, 144 or 176 bits reserved per coefficient. The 64-bit table is checked against unrestricted partition counts accumulated term by term. For the other two tables a sufficient bound to exclude carries is the product of the numbers of possible multiplicities for each type of part with numerator divisible by 7 times the number of multisets of at most $k$ other parts. In the small table the coefficients stabilize once $k$ reaches $\lfloor2999/r\rfloor$.

The multicolor convolution program introduces parts in decreasing order of positive weight. When adding $g$, the row with multiplicity limit $j$ becomes the original row plus the updated row $j-1$ shifted right by $g$. For a computed length of $n$, rows with $j>\lfloor(n-1)/g\rfloor$ agree with the last computed row and need only be copied when next required. In the multicolor table of the first 2000 terms, before adding each color we cap positive lower bounds at $10^8$ and verify that the sum of coefficients for this color with unrestricted multiplicity times $10^8$ is less than $2^{63}$. The program also checks that negative inputs are at least $-10^8$. For the middle range it caps values at $2^{60}$ after every addition. Any value below $-2^{60}$ stops that estimate and triggers subdivision and recomputation. Both operands in each addition lie in $[-2^{60},2^{60}]$, so both computations can be checked exactly using signed 64-bit integers.

~~~python
from math import comb,factorial as fac,prod,isqrt
from fractions import Fraction as F
from functools import cache
N=160000
d=7
W=prod(d*t*(t+1)//2 for t in range(1,8))
def cost(r,t): return 7*t*(t-1)//2+r*t
def parts(n,m=1):
    if n==0: yield ()
    for k in range(m,n+1):
        for p in parts(n-k,k): yield (k,)+p
@cache
def I(j,k,up=True):
    a,e=divmod(k,2)
    z=(F(9,40) if up else F(11,50))**a*400**(2*j+k)
    y=j+a
    if e:
        return z*(F(27,100) if up else F(4,15))*2**(y+1)/prod(range(1,2*y+2,2))
    return z/fac(y)
@cache
def U(j,k):
    return sum(comb(k,i)*2**(k-i)*I(j,i) for i in range(k+1))
def err(m):
    s=F(0)
    for p in parts(m):
        l=len(p)
        o=sum(k%7!=0 for k in p)
        z=prod(p)*prod(fac(p.count(k)) for k in set(p))
        v=51000000*U(3,l)
        for j,b in [(6,1),(5,294),(4,40000)]:
            a=min(j,o)
            v+=12*F(5,2)**a*b*U(j,l-a)
        s+=v/z
    return s
V=[err(m) for m in range(11)]
for m in range(5,11):
    L=(F(999,1000)*I(5,m,False)-m*I(5,m-1))/fac(m)
    print(m,1000*V[m]//L)
    assert V[m]<L
print('bounds',1000*sum(V)//L,(L-sum(V))//W,1000*sum(V[:5])*3000**8//(W*5000000*N**8))
assert (L-sum(V))*3000**8>80000000*N**8*W
assert 20*sum(V[:5])*3000**8<5000000*N**8*W
from operator import sub
def rows(r,k,n,bits):
    w=[cost(0,i) for i in range(2,9)]
    mask=(1<<(bits*n))-1
    E=1
    for v in w:
        while v<n:
            E=(E+(E<<(bits*v)))&mask
            v*=2
    p=[E]*(k+1)
    t=1
    while (g:=cost(r,t))<n:
        for j in range(1,k+1):
            p[j]=(p[j]+(p[j-1]<<(bits*g)))&mask
        t+=1
    if bits==64:
        h=[1]+[0]*(n-1)
        for v in w+[cost(r,j) for j in range(1,t)]:
            for i in range(v,n): h[i]+=h[i-v]
        assert max(h)<2**64
    else:
        assert prod(1+(n-1)//v for v in w)*comb(t+k-1,k)<(1<<bits)
    b=bits//8
    for q in p:
        a=q.to_bytes(b*n,'little')
        u=[int.from_bytes(a[i:i+b],'little') for i in range(0,b*n,b)]
        yield list(map(sub,u,[0]+u[:-1]))
def checklarge(r):
    D=list(rows(r,10,N,144))
    v=[0]*10
    lo=0
    ratio=10**10
    for n in range(N):
        for j in range(10):
            if D[j][n]<v[j]: v[j]=D[j][n]
        G=D[10][n]+sum(v)
        lo=min(lo,G)
        assert G>=-160000
        if n>=3000:
            ratio=min(ratio,G*3000**8//n**8)
            assert G*3000**8>=80000000*n**8
        if r==1 and n>=20000:
            assert -20*sum(v)*3000**8<=5000000*n**8
    print('table',r,lo,ratio,flush=True)
for r in range(1,7):
    checklarge(r)
def kernel(r,H):
    p=[0]*(H+1)
    for s in range(7):
        if s==r:continue
        t=1 if s else 9
        while (g:=cost(s,t))<=H:
            for i in range(g,H+1,g):p[i]+=g
            t+=1
    return p
def reduce(f,p,N0,D=1000000):
    x=[int(v)*D for v in f]
    C=0
    last=-1
    for i in range(len(f)):
        if x[i]>=0: continue
        assert i<N0
        v=(-x[i]+N0-i-1)//(N0-i)
        C+=v
        last=i
        for w in range(1,len(x)-i): x[i+w]-=v*p[w]
    return x,C,last


Q=10**6
import numpy as np
def propagate(f,r,k,mid):
    n=len(f)
    assert len(f)<=8503 and cost(r,51)>=n
    v=np.empty((k+1,n),dtype=np.int64)
    v[0]=f
    m=0
    for t in range(50,0,-1):
        g=cost(r,t)
        if g>=n:continue
        M=min(k,(n-1)//g)
        if M>m:v[m+1:M+1]=v[m]
        for j in range(1,M+1):
            x=v[j,g:]
            x+=v[j-1,:-g]
            if mid:
                if x.min()<-(2**60):return None
                np.minimum(x,2**60,out=x)
        m=M
    return v[:m+1]
def visit(f,aa):
    if f.min()>=0:return
    if not aa:
        assert f.min()>=-2000
        return
    assert f.min()>=-10**8
    r=aa[0]
    v=propagate(np.minimum(10**8,f),r,1999//r,False)
    if len(aa)==1:
        assert v.min()>=-2000
        return
    for a,b in [(0,1),(1,2),(2,4),(4,8),(8,len(v))]:
        visit(v[a:b].min(axis=0),aa[1:])
def onelow(r):
    g=[1]+[0]*1999
    for t in range(1,26):
        w=cost(r,t)
        for n in range(w,2000):g[n]+=g[n-w]
    assert cost(r,26)>1999 and sum(g)*10**8 < 2**63
    p=kernel(r,3000)
    starts=[10,11,12,13,14,15,16,17,23]
    A=[[10**40]*3000 for _ in starts]
    for m,f in enumerate(rows(r,2999//r,3000,64)):
        if m<10:continue
        i=max(j for j,v in enumerate(starts) if v<=m)
        A[i]=list(map(min,A[i],f))
    low=list(map(min,*A))
    assert min(low)>=-300 and min(low[600:])>=0
    y,c,last=reduce(low,p,2000)
    assert c<=40*Q and min(y[2000:])>=22000*Q
    for a in A:
        visit(np.array(a[:2000],dtype=np.int64),[i for i in range(1,7) if i!=r])
    print('color',r,min(low),last,c,flush=True)
for r in range(1,7):onelow(r)

H=8503
def base():
    f=np.zeros(H,dtype=np.int64)
    f[0]=1
    for t in range(2,9):
        w=cost(0,t)
        for i in range(w,H):f[i]+=f[i-w]
    f[1:]-=f[:-1]
    return f
def step(f,r):
    if f.min()>=0:return True
    if r==7:return f[1280:].min()>=-10**10
    v=propagate(f,r,9,True)
    if v is None:return False
    def group(a,b):
        if step(v[a:b].min(axis=0),r+1):return True
        if b==a+1:return False
        m=(a+b)//2
        return group(a,m) and group(m,b)
    return group(0,1) and group(1,2) and group(2,4) and group(4,10)
assert prod(1+8502//cost(0,i) for i in range(2,9))<2**60
for f in propagate(base(),1,9,True):assert step(f,2)
for a in range(3,10):
    f=base()
    for i in range(1,7):
        f=propagate(f,i,9,True)[a if i==1 else 9]
    assert min(f[1280:])>=7*10**17
print('middle OK',flush=True)
def core():
    H=20500
    D=list(rows(1,16,H,176))
    p=kernel(1,H)
    low=[10**60]*3000
    for a in range(7):
        for u in range(181):
            f=[0]*len(low)
            for k in range(a,17,7):
                t=(k-a)//7
                shift=t*(u+a)+7*t*(t-1)//2
                for w in range(shift,len(low)):
                    f[w]+=D[k][w-shift]*(1 if k>=10 else 2)
            low=list(map(min,low,f))
    U=[min(0,min(y[:3000])) for y in D[:10]]
    B=list(map(min,*D[10:]))
    for w in range(3000,H):
        for k in range(10): U[k]=min(U[k],D[k][w])
        low.append(min(B[w-380:w+1])+2*sum(U))
    x,c,last=reduce(low,p,7000)
    assert c<2500*Q and all(3*x[n]>=Q*n**3 for n in range(7000,H))
    print('core',c,last,min(x[7000:])//Q,flush=True)
core()
~~~

## Computational appendix. The first two thousand steps

### The two finite checks

Use the single-level difference $D_m$ from (1) and bound each multiplicity by $K$. For the right endpoint $n=h+1$ write
```math
F_{j,K}(n)=\sum_{\substack{\sum a m_a\equiv j\bmod7\\0\le m_a\le K}}
D_m(n-s(m)),
```
In $F_{j,\infty}$ we remove only the multiplicity restrictions $m_a\le K$. The product $E$ still has just seven factors.

1. When $L_j<n\le300$, $F_{j,\infty}(n)$ is strictly positive. Taking the minimum in each column and converting all minimizing positions to left endpoints $h=n-1$ gives the opening table.
2. When $301\le n\le2000$ we have $F_{j,9}(n)>8000 B(n)$. Below we give the upper bound $B(n)$ on the number of all multiplicity vectors in the same column with $s(m)\le n$.

The second check counts only levels with all six multiplicities at most 9. Section 4 uses (7) to supply a lower bound for the remaining levels and then restores the parts with numerator divisible by 7 outside $E$. Both the proof and the verification of (7) are independent of this appendix.

### How the congruence condition reduces the counting bound

The program function `s` expands the matrix expression of Section 1 into diagonal and cross terms,
```math
14s(m)=j(7-j)+\sum_{a=1}^6\{a(a-7)m_a+(a^2\bmod7)m_a(m_a-1)\}
 +2\sum_{a \lt c}(ac\bmod7)m_a m_c .
```
Write $r=\sum m_a$. Since $a(a-7)\ge-12$ and the nonzero residue of a product of two numerators is at least 1, we obtain
```math
14s(m)\ge r^2-13r.
```
Thus $s(m)\le n$ implies $r\le R(n)=\lfloor(13+\sqrt{169+56n})/2\rfloor$. This justifies the truncation for the first short table.

Group complementary residues into three pairs and write $x=m_1+m_6$, $y=m_2+m_5$ and $z=m_3+m_4$. The quadratic terms within the three pairs are respectively
```math
x^2+10m_1m_6,\qquad 4y^2-2m_2m_5,\qquad 2z^2+6m_3m_4.
```
The middle term is at least $7y^2/2$. The minimum product residues between the three pairs are 2, 3 and 1 respectively, so
```math
28s(m)\ge 2x^2+7y^2+4z^2+8xy+12xz+4yz-14x-28y-28z.
```
For each fixed triple, first determine the individual multiplicities in the last two pairs. The residue condition then fixes $m_1\bmod7$. Hence there are at most $(\lfloor x/7\rfloor+1)(y+1)(z+1)$ possibilities. We may likewise leave either other pair to the end, since $2,4,6$ are all invertible modulo 7. Define $B(n)$ by summing the minimum of these three bounds over triples with $x+y+z\le R(n)$ for which the right side above is at most $28n$. For example, $B(300)=3963547$ and $B(2000)=718570496$.

The program considers $x+y+z\le R(2000)$ in a single pass. For each triple it adds the counting bound at the first index allowed by the quadratic expression and then takes prefix sums. This also respects $x+y+z\le R(n)$ at every smaller index. Indeed, writing $r=x+y+z$ and subtracting $2r^2-26r$ from the right side above leaves
```math
 y(5y-2)+2z(z-1)+4xy+8xz+12x\ge0.
```
Thus the quadratic constraint already implies the constraint on the total count.

### Reducing a sixfold sum to a few polynomial multiplications

Let $X=(m_1,m_2,0,0,m_5,m_6)$ and $Y=(0,0,m_3,m_4,0,0)$. Apart from the column index, combining the two groups requires us to record just two quantities for $X$,
```math
u=m_1+m_2+m_5+m_6,\qquad t=3m_1+6m_2+m_5+4m_6.
```
since the first gives the total count and the second gives the sum of residues after multiplication by a numerator of residue 3. The corresponding sum after multiplication by a numerator of residue 4 is therefore $7u-t$. Let the total residues of $X,Y$ be $i,l$ and let $j=(i+l)\bmod7$. Then
```math
s(X+Y)-s(X)-s(Y)
=\frac{2tm_3+2(7u-t)m_4+j(7-j)-i(7-i)-l(7-l)}{14}.
```
Thus we first sum the polynomials of $X$ by $(u,t,i)$. Next, for each $Y$, sum the appropriately shifted $X$ polynomials by $j$. Only one multiplication is then needed for each $Y,j$. To construct $X$ we precompute the products for the two pairs $(1,6)$ and $(2,5)$ separately. This avoids a long multiplication for each sextuple.

The program multiplies the full generating function by $q^5$ before truncating, so zero-based array index $n+5$ corresponds to right endpoint $n$. By the counting formula within a plateau every vector has fixed weight at least $-2$. Combining two groups changes the fixed weight by an additional amount of at least $-1$, since the two subtracted terms in the numerator sum to at most 24 and the numerator is a multiple of 14. Adding 2 within $X$ and then 3 upon multiplication by $Y$ makes all shifts nonnegative. If the weight of any pair reaches $N+7$, even taking $-2$ for each other pair and subtracting 1 at both combinations cannot produce a contribution at $n\le N$.

### Checking the differences on the two ranges

First allow unrestricted repetitions of all positive weights for the six nonzero residues and sum the partition counts over the truncated range. This sum bounds every retained coefficient for any fixed multiplicity vector. An intermediate polynomial involves at most $(K+1)^6$ vectors, so multiplying by this factor gives a coefficient bound. The program uses the bound to select a whole number of bytes per coefficient, preventing carries between retained terms during packed multiplication. It incorporates $E$ and takes differences only after unpacking.

The last two groups of assertions check the two claims above respectively. The short table uses array index $i=n+5$, so the minimizing positions are written as $i-6$. In the middle range the program prints the minimum of $F_{j,9}(n)-2000B(n)$ over $301\le n\le2000$ for each column. The smallest across the seven columns is $`29\,321\,883\,029`$.

~~~python
from math import isqrt
from operator import add
from itertools import product
def g(a,b):return 7*b*(b-1)//2+a*b
def s(m):
    j=sum(i*a for i,a in enumerate(m,1))%7
    x=j*(7-j)
    for i,a in enumerate(m,1):
        x+=a*(i*(i-7)+(a-1)*(i*i%7))
        x+=2*a*sum((k*i%7)*b for k,b in enumerate(m[:i-1],1))
    return j,x//14
def upper(L,K):
    p=[1]+[0]*(L-1)
    for a in range(1,7):
        b=1
        while (d:=g(a,b))<L:
            for i in range(d,L):p[i]+=p[i-d]
            b+=1
    return (sum(p)*(K+1)**6).bit_length()

def calc(N,K):
    L=N+6
    B=(upper(L,K)+7)//8
    bits=8*B
    masks=[(1<<(bits*i))-1 for i in range(L+1)]
    M=masks[-1]
    def rows(a):
        p=[1]*(K+1)
        b=1
        while (d:=g(a,b))<L:
            for k in range(1,K+1):
                p[k]=(p[k]+(p[k-1]<<(bits*d)))&M
            b+=1
        return p
    def pairs(i):
        p,q=rows(i),rows(7-i)
        data=[]
        for a,b in product(range(K+1),repeat=2):
            m=[0]*6
            m[i-1],m[6-i]=a,b
            j,h=s(m)
            assert h>=-2
            if h<L+1:data.append((a,b,j,h,(p[a]*q[b])&M))
        return data
    A,C,Y=[pairs(i) for i in (1,2,3)]
    U={};low={}
    for a,b,i,h,x in A:
        for c,d,l,k,y in C:
            j=(i+l)%7
            z=h+k+2+(4*(a*c+b*d)+10*(a*d+b*c)+j*(7-j)-i*(7-i)-l*(7-l))//14
            if z>=L: continue
            assert z>=0
            key=(a+b+c+d,3*a+4*b+6*c+d,j)
            cut=masks[L-z]
            addend=(((x&cut)*(y&cut))&cut)<<(bits*z)
            U[key]=U.get(key,0)+addend
            low[key]=min(z,low.get(key,L))
    G=[0]*7
    Q=[(s,t,i,i*(7-i),low[key],x) for key,x in U.items() for s,t,i in [key]]
    for e,f,l,k,y in Y:
        H=[0]*7
        for u,t,i,phi,z,x in Q:
            j=(i+l)%7
            shift=k+3+(2*(t*e+(7*u-t)*f)+j*(7-j)-phi-l*(7-l))//14
            if shift+z>=L: continue
            assert shift>=0
            H[j]+=(x&masks[L-shift])<<(bits*shift)
        for j,x in enumerate(H):
            G[j]+=(x*y)&M
    ans=[]
    for x in G:
        v=x.to_bytes(L*B,'little')
        a=[int.from_bytes(v[i:i+B],'little') for i in range(0,len(v),B)]
        for t in range(1,8):
            d=7*t*(t+1)//2
            for i in range(d,L):a[i]+=a[i-d]
        for i in range(L-1,0,-1):a[i]-=a[i-1]
        ans.append(a)
    return ans

def layers(N):
    R=(13+isqrt(169+56*N))//2
    v=[0]*(N+1)
    for x in range(R+1):
        for y in range(R+1-x):
            for z in range(R+1-x-y):
                h=(2*x*x+7*y*y+4*z*z+8*x*y+12*x*z+4*y*z-14*x-28*y-28*z+27)//28
                if h>N:continue
                m=min((x//7+1)*(y+1)*(z+1),(y//7+1)*(x+1)*(z+1),(z//7+1)*(x+1)*(y+1))
                v[max(0,h)]+=m
    for i in range(1,N+1):v[i]+=v[i-1]
    return v

# Short table and middle range
A=calc(300,(13+isqrt(169+56*300))//2)
for j,a in enumerate(A):
    start=4 if j==0 else 5
    v=min(a[start:])
    loc=[i-6 for i in range(start,len(a)) if a[i]==v]
    print(j,v,loc,flush=True)
    assert (v,loc)==[(6,[-2]),(6,[0]),(9,[0]),(10,[0]),(11,[0,1]),(3,[2]),(9,[0])][j]
B=layers(2000)
assert (B[300],B[2000])==(3963547,718570496)
Y=calc(2000,9)
for j,a in enumerate(Y):
    print(j,min(a[n+5]-2000*B[n] for n in range(301,2001)),flush=True)
    assert all(a[n+5]>8000*B[n] for n in range(301,2001))
assert min(a[n+5]-2000*B[n] for a in Y for n in range(301,2001))==29321883029
~~~
