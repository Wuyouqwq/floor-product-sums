# Only one decrease across the five residue columns of the $1/\sqrt5$ lattice

**The only decrease occurs in the column of residue 0.** For example, at [M = 1,381,1,380,1,379](../../../reader.html#score/1381) the minimum sum is $g(M)=24\sqrt5$ and the respective exact optimizer counts are $1,11,7$. The reference value of this plateau is 1,380 and its right endpoint is 1,381. Thus when $M$ decreases by 1 at each step from the right endpoint, the count first falls on the second step.

Put $g(M)=p/\sqrt5$, $j=p\bmod5$ and $h=H_5(p)-M$. Denote the lattice count by $A_{5,j}(h)$ as in the [plateau counting formula](../../02-counts-and-inverse-questions/recurring-counts.md). The table uses $h$ for the start of a step, so the corresponding difference is $A_{5,j}(h+1)-A_{5,j}(h)$. Column 0 starts at $h=-1$ and the others at $h=0$.

**Theorem.** The only decrease is $11\to7$ at $h=0$ in column 0. There are also three equalities. The last column gives the minimum increase for $h\ge6$ and the unique position attaining it.

| $j$ | Decreases at $h$ | Equalities at $h$ | Minimum increase for $h\ge6$ |
|---|---|---|---|
| 0 | 0 | 5 | 25 at $h=6$ |
| 1 | None | None | 23 at $h=6$ |
| 2 | None | 0 | 20 at $h=6$ |
| 3 | None | None | 15 at $h=6$ |
| 4 | None | 1 | 14 at $h=7$ |

For exact optimizer counts $N(M)$ use this table only for two targets on the same plateau. By the [classification of real solutions](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md), the only correction outside this lattice occurs at $M=31$. The [individual results](../../../04-computations/exact-results-through-381.md) show that 31 forms a singleton plateau, so the table needs no changes. The existence result in the plateau counting formula also shows that every fixed initial segment of each column occurs on infinitely many plateaus.

Section 1 gives two estimates sufficient to control entire columns. Section 2 uses a part-deletion inequality to multiply the partitions of three residue classes back into a single-class generating function. Section 3 uses Newton's recurrence to prove the required single-class lower bounds. Individual sequences may decrease. We need only control the negative contribution remaining after summation.

## 1. Lower bounds for fixed residue multiplicities

Write $m=(m_1,m_2,m_3,m_4)$, where $m_a$ counts numerators of residue $a$ modulo 5. Put $j=(\sum a m_a)\bmod5$ and $r=\sum m_a$. By the plateau counting formula the fixed weight of this level is
```math
10s(m)=j(5-j)+\sum_{a=1}^4\{a(a-5)m_a+(a^2\bmod5)m_a(m_a-1)\}
 +2\sum_{a \lt c}(ac\bmod5)m_a m_c .
```
In each nonzero residue class the available additional weights are $g_a(b)=5\binom b2+ab$ for $b\ge0$. Initially allow only the first seven positive weights $d_t=5t(t+1)/2$ of residue 0 modulo 5. Write
```math
E(q)=\prod_{t=1}^7(1-q^{d_t})^{-1},\qquad
S_{a,k}(q)=[z^k]\prod_{b\ge0}(1-zq^{g_a(b)})^{-1},\qquad
D_m(q)=(1-q)E(q)\prod_a S_{a,m_a}(q).
```
Let $D_m(n)$ denote the coefficients, with zero at negative indices. For one residue class denote $(1-q)E S_{a,k}$ by $D^{(a)}_k$. We first compute
```math
F_{j,7}(n)=\sum_{m:\,\sum a m_a\equiv j\bmod5}D_m\bigl(n-s(m)\bigr).
```
Here $n$ is the right endpoint of an adjacent comparison, with left endpoint $h=n-1$.

We will prove two estimates.

1. If any $m_a\ge9$, then $D_m(x)\ge-72$ for every $x$, with nonnegativity for $x\ge500$.
2. Fix $`m_2,m_3,m_4\in\{0,\ldots,8\}`$ and $j$. Let $`r_0\in\{0,\ldots,4\}`$ be the required residue of $m_1$, and put $s_0=s(r_0,m_2,m_3,m_4)$. If $n-s_0\ge1800$, then
   $`\displaystyle \sum_{\substack{0\le m_1\le13\\m_1\equiv r_0\bmod5}}D_m\bigl(n-s(m)\bigr)\ge3(n-s_0)^2. \tag{1}`$

**Deducing the entire table.** Each nonzero pairwise product residue is at least 1 and each individual term satisfies $a(a-5)\ge-6$, so $10s(m)\ge r^2-7r$. The number of $m$ with $s(m)\le n$ is at most
```math
B(n)=\binom{4+\lfloor(7+\sqrt{49+40n})/2\rfloor}4
```
For $n\ge2000$ we have $B(n)\le6n^2$, using $\bigl(\sqrt{10n}+8\bigr)^4/24$ as an upper bound. Direct enumeration gives a maximum of 172 for $s_0$ in (1). For fixed $j$ every triple $m_2,m_3,m_4$ supplies an instance of (1). Every remaining vector has a component at least 9, so
```math
F_{j,7}(n)\ge 729\cdot3(n-172)^2-72B(n)>8000000 \qquad(n\ge2000).
```

For $200\le n<2000$ the program counts only vectors with all four entries at most 8. Even after subtracting $72B(n)$ the result exceeds 8 million. For $-1\le n<200$ count all vectors directly, since then $r<50$.

**Restoring the remaining geometric series.** Replace the upper limit of $E$ by $T$ to obtain $F_{j,T}$. For fixed $n$ this stabilizes at $A_{5,j}(n)-A_{5,j}(n-1)$, taking the counts before the start of each column to be zero. In the small range $-1\le n<200$ we have $F_{j,T}(n)\ge-4$ throughout. It suffices to check $T=7,8$ since $d_9=225$. Use
```math
F_{j,T}(n)=F_{j,T-1}(n)+F_{j,T}(n-d_T)
```
and induct on $T$, proceeding for fixed $T$ in increasing order of $n$. For $n\ge200$ the second term can be negative only when $-1\le n-d_T<200$, which occurs at most 201 times for fixed $n$. Thus the result always exceeds $8000000-4\cdot201$. Only the first 201 coefficients require direct comparison, giving the theorem.

## 2. Restoring the other three residue classes

Let $S(q)$ be a product of $S_{a,m_a}$ over several distinct residue classes, with coefficients $S(x)$. Let $G$ be the set of all positive weights $g_a(b)$ of those classes. For $x>0$,
```math
xS(x)\le\sum_{\substack{g\in G,\ l\ge1\\lg\le x}}g\,S(x-lg). \tag{2}
```
The left side counts the total contribution of each part type. A part occurring $k$ times contributes once for each $l=1,\ldots,k$. Delete $l$ copies and insert the same number of zeros in their class, producing a term on the right. For fixed $g,l$ this is reversible. Weights from distinct classes do not overlap since $g_4(b)<g_1(b+1)$.

Suppose $f(i)$ is a coefficientwise lower bound for the series to multiply and we seek a lower bound on its convolution with $S$ for all $n\ge H$. Proceed in order through $i=0,\ldots,H-1$. If the current $f(i)=-u<0$, set it to zero and at every $w=i+lg$ subtract
```math
\frac{ug}{\max(H-i,w-i)} \quad\text{or equivalently}\quad
f(w)\ \longleftarrow\ f(w)-\frac{ug}{\max(H-i,w-i)}. \tag{3}
```
This preserves a lower bound on the convolution. Indeed apply (2) to $S(n-i)$ in the original negative term. Only $w\le n$ contribute, and then $n-i\ge\max(H-i,w-i)$. The subtraction in (3) is at least as large. If all resulting coefficients are nonnegative, the convolution can be bounded below by just the term with $S(0)=1$.

Throughout take $L=2000$. The program operates only for $w<L$ and rounds each subtraction upward in units of $10^{-8}$. Denote the sum of all eliminated $u$ by $U$. For $w\ge L$ the total subtraction in (3) is at most
```math
U(1+\log w)\le Uw/200.
```
because for fixed $i,w$ we have $g/(w-i)=1/l$ and each $l$ corresponds to at most one part type. The last inequality holds at $w=2000$ and the right side grows faster thereafter.

### When one class contains at least nine numerators

Section 3 will prove that for every $a$ and $k\ge9$,
```math
D^{(a)}_k(x)\ge x^2\qquad(x\ge L). \tag{4}
```
For $`0\le x<L`$ use $`f(x)=\min_{k\ge9}D^{(a)}_k(x)`$ directly. Since every positive weight is at least $a$, we need $k$ only through $\lfloor L/a\rfloor$. Apply (3) to this lower bound using the other three classes for $G$ and taking $H=500$. For the four values of $a$ the respective values of $U$ are at most 16, 236, 4279 and 3776. All resulting lower bounds for $500\le x<L$ are nonnegative. For $x\ge L$ we have $x^2-5000x/200>0$, establishing the required nonnegativity.

For $0\le x<500$ distinguish which other classes occur. Start again with $f$ above. Each time a residue $c$ known to occur is added, replace the lower bound by
```math
f_{\mathrm{new}}(x)=\min_{1\le k\le\lfloor500/c\rfloor}
\sum_{i=0}^x f(i)S_{c,k}(x-i).
```
Since the multiplying coefficients are nonnegative, this bound holds for every earlier choice. For $a=3$ add the classes present in the order $2,4,1$. Otherwise use increasing order. The program checks every subset, and every lower bound is at least $-72$. The order affects only the sharpness of the estimate because successive minima may combine different multiplicity choices. This proves the first estimate.

### Combining several multiplicity levels of residue 1

Fix $m_2,m_3,m_4$ in (1) and put $t=2m_2+3m_3+4m_4\le72$. For $u=m_1\equiv r_0\bmod5$,
```math
s(m)-s_0=z(u)=\frac{(u-r_0)(u+r_0-5+2t)}{10}.
```
For $0\le u\le13$ we have $0\le z(u)\le155$. Define
```math
f(x)=\min_{\substack{0\le t\le72\\ 0\le r_0\le4}}
\sum_{\substack{0\le u\le13\\ u\equiv r_0\bmod5}}
D^{(1)}_u\bigl(x-z(u)\bigr).
```
Section 3 will prove $f(x)\ge12x^2$ for $x\ge L$. For $0\le x<L$ compute directly, then apply (3) with $H=1800$ and use all positive weights of the other three residues for $G$. An absent residue merely causes an admissible extra subtraction. The program gives $U\le2293680<3000000$ and a resulting lower bound of at least $3x^2$ for $1800\le x<L$. For $x\ge L$ we still have $12x^2-3000000x/200\ge3x^2$. Taking $x=n-s_0$ gives (1).

## 3. Two single-class estimates

Fix $a$, abbreviate $`D_k=D^{(a)}_k`$ and put
```math
C(n)=D_9(n)-\sum_{j=0}^8\max\left(0,\max_{0\le i\le n}(-D_j(i))\right).
```
The required finite-level estimates are
```math
\begin{aligned}
C(n)&\ge-50000 &&(n\ge0),\\[0pt]
C(n)&\ge10n^2+150000\sqrt n &&(n\ge L),\\[0pt]
\min_{0\le z\le155} D_k(n-z)
-\sum_{j=k\bmod5,\,k\bmod5+5,\,\ldots,\,k-5}\max\left(0,\max_{0\le i\le n}(-D_j(i))\right)
&\ge12n^2 &&(a=1,\ 9\le k\le13,\ n\ge L).
\end{aligned} \tag{5}
```
The last line gives exactly the required bound for $f$ at the end of Section 2. We explain how it yields (4). In the small range $0\le n<L$ the program's minimum checks give $D_m(n)\ge-50$ for every $m\ge9$. For $n\ge L$ induct on $m$. The case $m=9$ follows from (5). For $m>9$ the logarithmic derivative of the product defining $S_{a,m}$ gives
```math
mD_m(n)=\sum_{b\ge0}\sum_{j \lt m}D_j\bigl(n-(m-j)g_a(b)\bigr).
```
The contribution of $b=0$ is at least $C(n)+(m-10)n^2$. For each $b>0$ the first ten terms together contribute at least $-50000$. Indeed if the tenth index $y=n-(m-9)g_a(b)$ is nonnegative we can use $C(y)$, and otherwise all ten terms vanish. In the remaining terms the indices increase strictly with $j$ and can yield a negative term only within $[0,L)$. Their sum is at least $-50L$. Also $g_a(b)\ge b^2$, so at most $\sqrt n$ positive values of $b$ contribute. Altogether $mD_m(n)\ge mn^2$.

### The polynomial main term and fifth roots of unity

Put $W=\prod_{t=1}^7d_t$, $f_p(x)=\max(x,0)^p/p!$ and $P=f_6+210 f_5+\tfrac{40775}2 f_4$. For $5\mid m,\ m\ge0$,
```math
\left|W[q^m]E(q)-5P(m)\right|\le12500000 f_3(m+100). \tag{6}
```
This is a finite verification. All $d_t$ divide 2100, so $E$ can be written with numerator of degree less than $7\cdot2100$ over $(1-q^{2100})^7$. For $m=r+2100k$ and fixed $0\le r<2100$ the coefficient is a polynomial of degree at most six in $k\ge0$. The numerator term at $r+2100i$ contributes $\binom{k-i+6}6$, where $0\le i\le6$, which vanishes even for $k<i$. Separate the two sides of the absolute value bound, verify nonnegativity of forward differences of orders zero to six at $k=0$ and apply Newton interpolation. The program multiplies the entire expression by 720.

Put $\omega=e^{2\pi i/5}$ and $\chi(m)=\sum_{b=1}^4\omega^{bm}$. Then
```math
W[q^m]\,(1-q)E(q)
=P(m)-P(m-1)+\chi(m)P(m)-\chi(m-1)P(m-1)+\rho_m .
```
Here $|\rho_m|\le12500000 f_3(m+100)$ since at most one of two adjacent indices is divisible by 5. Take zero remainder for negative indices. The difference of the first two terms is at least $f_5(m-1)$.

Expand $S_{a,k}$ over integer partitions,
```math
S_{a,k}=\sum_{\lambda\vdash k}\frac1{z_\lambda}
\prod_{c\in\lambda}\sum_{b\ge0}q^{c g_a(b)},\qquad
z_\lambda=\prod_{c\in\lambda}c\prod_j m_j(\lambda)! .
```
where $m_j(\lambda)$ is the multiplicity of part $j$. Taking the logarithm of the defining product and expanding the exponential gives this identity, including the empty partition. Let $\lambda$ have length $l$ with $o$ parts indivisible by 5.

Each such part $c$ produces in every term of $\chi$ powers $\eta^b$ of a nontrivial fifth root of unity, since $g_a(b)\equiv ab\bmod5$. The geometric sum gives $\left|\sum_{b=0}^j\eta^b\right|\le1/\sin(\pi/5)<2$. If $F$ is locally absolutely continuous and vanishes on the nonpositive half-line, summation by parts yields
```math
\left|\sum_{b\ge0}\eta^b F(x-cg_a(b))\right|\le2\int_{-\infty}^x |F'(y)|\,dy.
```
The sums are finite on bounded intervals and therefore commute with differentiation almost everywhere. Applying $s\le p$ such summations successively to $f_p$ gives an absolute value at most $2^s f_p$ by induction using $`f'_p=f_{p-1}`$ and the preceding inequality, integrating directly for $p=1$. Thus each oscillating term allows elimination of $s=\min(o,p)$ variables. Only the remaining variables require absolute bounds.

### Orthant integrals and the threshold

Completing the square gives
```math
(25b/16)^2-10\le g_a(b)\le(8b/5)^2+10.
```
Put
```math
c_{p,i}=\frac{(\sqrt\pi/2)^i}{\Gamma(1+p+i/2)},\qquad
U_{p,l}(x)=\sum_{i=0}^l\binom li c_{p,i}(16/25)^i x^{p+i/2}.
```
The $i$-dimensional integral of $`f_p(x-\|y\|^2)`$ over the nonnegative orthant is exactly $c_{p,i}x^{p+i/2}$ by successive beta integrals. For each coordinate use the value at zero plus the integral as an upper bound on the sum and the integral as a lower bound. Thus for $k\le13,\ \lambda\vdash k,\ x\ge0$,
```math
\sum_{b_1,\ldots,b_l\ge0} f_p\left(x-\sum_i\lambda_i g_a(b_i)\right)\le U_{p,l}(x+130).
```
Here $10\sum\lambda_i\le130$. For $WD_k(n-z)$ with $0\le z\le155$, retain in the positive term only the lower bound involving $f_5$ arising from $\lambda=(1,\ldots,1)$, giving at least
```math
\frac{c_{5,k}(5/8)^k}{k!}(n-286)^{5+k/2}\qquad(n\ge286).
```

Take $N=360^2=129600$. For $n\ge N$ reduce the positive factor $(n-286)^{5+k/2}$ to $\frac{19}{20}n^{5+k/2}$ and increase the error bound $U_{p,l}(n+230)$ to $\frac{21}{20}U_{p,l}(n)$, since each exponent is at most $12.5$. Write
```math
\begin{aligned}
M_k(n)&=\frac{19}{20}\frac{c_{5,k}(5/8)^k}{k!}n^{5+k/2},\\[0pt]
V_j(n)&=\frac{21}{20}\sum_{\lambda\vdash j}\frac1{z_\lambda}
\left\{12500000\,U_{3,l}(n)
+8\sum_{p=4}^6 v_p\,2^{s_p}U_{p,l-s_p}(n)\right\},
\end{aligned}
```
Here $(v_4,v_5,v_6)=(20388,210,1)$, $s_p=\min(o,p)$ and the factor 8 counts the eight complex exponentials in the two $\chi$ terms. Thus $WD_k(n-z)\ge M_k(n)-V_k(n)$, while for $0\le i\le n$ we have $WD_j(i)\ge-V_j(n)$. For $9\le k\le13$ all exponents in $\sum_{j\le k}V_j$ are at most $5+k/2$. Only $p=6$ needs care. If $l\ge k-1$, the partition has at least two parts indivisible by 5, already eliminated by the oscillatory estimate.

Thus one comparison at $N$ suffices. Write $h=p+\lfloor i/2\rfloor$. Then $c_{p,i}$ equals $(\pi/4)^{\lfloor i/2\rfloor}$ times $1/h!$ or $2^h/(2h+1)!!$ according as $i$ is even or odd. Replace $\pi/4$ by $157/200$ in the positive term and $11/14$ in the error for an entirely rational computation. The program gives
```math
\left\lfloor1000\,\frac{\sum_{j\le k}V_j(N)}{M_k(N)}\right\rfloor
=166,\ 223,\ 303,\ 418,\ 586\qquad(k=9,\ldots,13).
```
Every entry satisfies $\sum V_j<2M_k/3$ and $M_k(N)>60WN^2$. After relaxation the corresponding left sides of (5) are therefore at least $20n^2$ for $n\ge N$. The program verifies $0\le n<N$ directly, proving (5).

## 4. Reproducing the finite checks

Run the following with the standard library of Python 3.9 or later, leaving assertions enabled. All three fast multiplications check coefficient bounds before packing. The last five lines give, for $j=0,\ldots,4$, each column's nonpositive increments and left endpoints, followed by the minimum increment for $h\ge6$ and its position. For example column 0 should read `0 [(0, -4), (5, 0)] 25 [6]`.

- The long single-class tables use 96 bits per entry. There are at most $X=\sqrt N$ available positive weight types since $g_a(b)\ge b^2$. Including zero padding, the number of choices of exactly $K$ terms is at most $\binom{X+K}K$.
- The convolution for the first 500 terms in Section 2 uses 64 bits per entry. Add a constant to the lower bound containing negative terms, multiply, then subtract the adjustment using prefix sums of the other factor.
- The full table in Section 1 uses 128 bits per entry and checks carries via the product of the two coefficient sums. Compute separately for $(m_1,m_3)$ and $(m_2,m_4)$. Set $t=2m_1+m_3$ and $r=m_2+2m_4$. The respective residues are $i=3t\bmod5$ and $l=2r\bmod5$ and the sum of the cross-group product residues is exactly $tr$. Thus after adding the two fixed weights we need only add
  $`\displaystyle \frac{2tr+j(5-j)-i(5-i)-l(5-l)}{10},\qquad j=(i+l)\bmod5 .`$
  This quantity may be $-1$, so index zero in the full table corresponds to deficit $-1$. Each $t,r$ thus requires just one long multiplication. Table index $i$ corresponds to the right-end deficit $n=i-1$, so the program reports the left endpoint $h=i-2$.

~~~python
from math import isqrt,comb,factorial as fac,prod
from fractions import Fraction as F
from functools import cache
from operator import add
from struct import pack,unpack
from itertools import accumulate

X=360; N=X*X; L=2000
w=[5*t*(t+1)//2 for t in range(1,8)]
W=prod(w)
def coeff(a,b): return 5*b*(b-1)//2+a*b
def slot(a,m,k):
    p=[[1]+[0]*(m-1) for _ in range(k+1)]
    b=1
    while (s:=coeff(a,b))<m:
        for j in range(1,k+1):
            p[j][s:]=map(add,p[j][s:],p[j-1][:-s])
        b+=1
    return p
def geom(p,s):
    for i in range(s,len(p)): p[i]+=p[i-s]
def dif(p):
    a=p.copy()
    for s in w: geom(a,s)
    for i in range(len(a)-1,0,-1):a[i]-=a[i-1]
    return a
def profile(a):
    j=sum((i+1)*v for i,v in enumerate(a))%5
    x=j*(5-j)
    for i,u in enumerate(a,1):
        x+=u*(i*(i-5)+(u-1)*(i*i%5))
        x+=2*u*sum((k*i%5)*v for k,v in enumerate(a[:i-1],1))
    return j,x//10

def longtab(a,K):
    p=[1]*(K+1)
    bits=96
    assert comb(X+K,K)<1<<bits
    mask=(1<<(bits*N))-1
    b=1
    while (s:=coeff(a,b))<N:
        for k in range(1,K+1):
            p[k]=(p[k]+(p[k-1]<<(bits*s)))&mask
        b+=1
    def dec(x):
        z=x.to_bytes(12*N,'little')
        return [int.from_bytes(z[i:i+12],'little') for i in range(0,len(z),12)]
    return [dif(dec(x)) for x in p]
def mid(a):
    K=13 if a==1 else 9
    D=longtab(a,K)
    u=[0]*(K+1)
    for n in range(N):
        for k in range(K+1):u[k]=max(u[k],-D[k][n])
        C=D[9][n]-sum(u[:9])
        assert C>=-50000
        if n>=L:
            assert C>=10*n*n+150000*(isqrt(n)+1)
            if a==1:
                for k in range(9,14):
                    assert min(D[k][n-155:n+1])-sum(u[k%5:k:5])>=12*n*n
    print('middle OK',a,flush=True)


# Quasipolynomials and integral bounds
e=[1]+[0]*(7*2100-1)
for y in w:geom(e,y)
for r in range(0,2100,5):
    for s in (-1,1):
        p=[120*12500000*(n+100)**3+s*(720*W*e[n]-5*(n**6+1260*n**5+611625*n**4))
           for n in range(r,len(e),2100)]
        while p:
            assert p[0]>=0
            p=[y-x for x,y in zip(p,p[1:])]
def c(p,i,x):
    k=p+i//2
    return x**(i//2)*(F(1,fac(k)) if i%2==0 else F(2**k,prod(range(1,2*k+2,2))))
@cache
def U(p,l):
    return sum(comb(l,i)*c(p,i,F(11,14))*F(16,25)**i*X**(2*p+i) for i in range(l+1))
def parts(n,m=1):
    if n==0: yield ()
    for i in range(m,n+1):
        for a in parts(n-i,i):
            yield (i,)+a
def z(a):
    return prod(a)*prod(fac(a.count(k)) for k in set(a))
@cache
def V(a):
    s=0
    for p in parts(a):
        l=len(p);o=sum(k%5!=0 for k in p)
        s+=(12500000*U(3,l)+8*sum(y*2**min(o,k)*U(k,l-min(o,k)) for k,y in [(6,1),(5,210),(4,20388)]))/z(p)
    return s*F(21,20)
def M(r):
    return F(19,20)*c(5,r,F(157,200))*F(5,8)**r*X**(10+r)/fac(r)

for k in range(9,14):
    v=sum(V(j) for j in range(k+1))
    print(k,1000*v//M(k))
    assert 3*v<2*M(k) and M(k)>60*N*N*W


for a in range(1,5):mid(a)

def eliminate(f,aa,H):
    T=10**8; g=[x*T for x in f]; mass=0
    for i in range(H):
        if g[i]>=0: continue
        u=-g[i];g[i]=0;mass+=u
        for a in aa:
            b=1
            while (w:=coeff(a,b))<L-i:
                for k in range(i+w,L,w):
                    y=max(H-i,k-i)
                    g[k]-=(u*w+y-1)//y
                b+=1
    return [x//T for x in g],mass//T+1

def lowest(a):
    f=[10**80]*L
    for m,v in enumerate(slot(a,L,L//a)):
        if m>=9: f=list(map(min,f,dif(v)))
    assert min(f)>=-50
    g,b=eliminate(f,[x for x in range(1,5) if x!=a],500)
    assert b<=5000 and min(g[500:])>=0
    print('pure',a,min(f),b,flush=True)
    return f[:500]

def small_groups():
    A=[dif(x) for x in slot(1,L,13)]
    f=[10**80]*L
    for t in range(73):
        for r in range(5):
            p=[0]*L
            for u in range(r,14,5):
                z=(u-r)*(u+r-5+2*t)//10
                assert 0<=z<=155
                p[z:]=map(add,p[z:],A[u][:L-z])
            f=list(map(min,f,p))
    g,b=eliminate(f,[2,3,4],1800)
    assert b<=3000000
    assert all(g[i]>=3*i*i for i in range(1800,L))
    print('group mass',b,flush=True)
    assert max(profile((r,a,b,c))[1] for r in range(5)
               for a in range(9) for b in range(9) for c in range(9))<=172

def pad(v):
    return int.from_bytes(pack('<500Q',*v),'little')
slots500={a:slot(a,500,500//a) for a in range(1,5)}
def support(f,aa):
    assert min(f)>=-72
    off=max(0,-min(f))
    p=[x+off for x in f]
    x=pad(p)
    for i,a in enumerate(aa):
        g=[10**80]*500
        for s in slots500[a][1:]:
            assert sum(p)*sum(s)<1<<64
            z=(x*pad(s))&((1<<32000)-1)
            q=unpack('<500Q',z.to_bytes(4000,'little'))
            g=list(map(min,g,(u-off*v for u,v in zip(q,accumulate(s)))))
        support(g,aa[i+1:])

small_groups()
for a in range(1,5):
    order=[2,4,1] if a==3 else [x for x in range(1,5) if x!=a]
    support(lowest(a),order)


def total(L,K):
    m=L+2; bits=128
    mask=(1<<(bits*m))-1
    labs=[slot(a,m,K) for a in range(1,5)]
    assert prod(sum(map(sum,A)) for A in labs)<1<<bits
    P=[[int.from_bytes(b''.join(x.to_bytes(16,'little') for x in p),'little') for p in A] for A in labs]
    U,V=[0]*(3*K+1),[0]*(3*K+1)
    for a in range(K+1):
        for b in range(K+1):
            i=profile((a,0,b,0))[1]
            l=profile((0,a,0,b))[1]
            assert min(i,l)>=0
            if i<m:U[2*a+b]+=((P[0][a]*P[2][b])<<(bits*i))&mask
            if l<m:V[a+2*b]+=((P[1][a]*P[3][b])<<(bits*l))&mask
    G=[0]*5
    for t,x in enumerate(U):
        if not x:continue
        i=3*t%5
        for r,y in enumerate(V):
            if not y:continue
            l=2*r%5;j=(i+l)%5
            h=1+(2*t*r+j*(5-j)-i*(5-i)-l*(5-l))//10
            if h<m:G[j]+=((x*y)<<(bits*h))&mask
    def dec(z):
        b=(z&mask).to_bytes(16*m,'little')
        return [int.from_bytes(b[i:i+16],'little') for i in range(0,len(b),16)]
    return [dif(dec(x)) for x in G]


for j,f in enumerate(total(L,8)):
    assert min(f[n+1]-72*comb((7+isqrt(49+40*n))//2+4,4) for n in range(200,L))>8000000
for j,f in enumerate(total(200,50)):
    assert min(f)>=-4
    geom(f,180)
    assert min(f)>=-4
    bad=[(i-2,x) for i,x in enumerate(f) if i>=2-(j==0) and x<=0]
    assert bad==[[(0,-4),(5,0)],[],[(0,0)],[],[(1,0)]][j]
    g=min(f[8:201])
    loc=[i-2 for i in range(8,201) if f[i]==g]
    assert (g,loc)==[(25,[6]),(23,[6]),(20,[6]),(15,[6]),(14,[7])][j]
    print(j,bad,g,loc)
~~~
