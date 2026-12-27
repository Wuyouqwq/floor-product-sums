# Only one pair of correction terms two indices apart is equal on integer plateaus

Suppose $g(M)=k$ is an integer and $k\ge12$. Write $M=\binom k2-h$ and $L=2h-k$. Let $P(h)$ count unordered partitions of $h$ into triangular numbers $\binom j2$ with $j\ge2$. By [Sections 2 and 3 of the plateau counting formula](injections-and-step-sizes.md), the exact optimizer count on this plateau is $N_k(h)=N(M)=P(h)+Q(L)$.

The correction has two components. $J(L)$ counts half-integral solutions with at least one nonintegral coordinate, and $B(L)$ counts triangular partitions whose associated coordinate sum exceeds $k$. Let $S(u)$ count unordered partitions of $u$ into parts $j(j-2)$ with $j\ge3$. Take $S(0)=1$ and zero at negative indices. Then
```math
B(L)=\sum_{0\le u \lt L}S(u),\qquad Q(L)=J(L)-B(L).
```

**Two-step theorem.** For $L\ge-1$ we have $Q(L+2)>Q(L)$ with the sole exception $Q(0)=Q(2)=5$. This is exactly the change in the correction when $k$ stays fixed and $M$ decreases by 1. For $L<-1$ we have $Q(L)=0$, so all statements on repeated values are restricted to $L\ge-1$.

Indeed, the table begins with
```math
Q(-1),Q(0),\ldots,Q(5)=2,5,3,5,11,8,12.
```
The odd column starts with $2,3,11$ and then increases strictly, never taking the value 5. The even column starts with $5,5,8$ and then also increases strictly. Thus every value occurs at most twice, and any repetition other than 5 must involve both columns.

**Excluding repetitions across columns.** We must compare $Q(L+1)$ with $Q(L)$, indexing the difference by $N=L+2$. Section 4 first gives the sufficient condition $N\ge10^{16}$. Its first subsection also provides the subtraction estimate used in the [tail proof starting at two million](eventual-strict-increase.md). The [finite-range proof](the-only-repeated-correction.md) fills the intervening interval and gives the global result. Adjacent terms decrease only at $L=0,3$, and 5 is indeed the only repeated value. The two-step proof in the first three sections is independent of this argument.

## 1. Including the subtracted terms in the same series

Record the difference from $L$ to $L+2$ as the coefficient of $x^{L+3}$. Write
```math
W(x)=\prod_{d\in\{8,24,48,80\}}(1-x^d)^{-1},\qquad
H_k^\pm(x)=[z^k]\prod_{i\ge0}(1-zx^{2i(2i\pm1)})^{-1}.
```
For $J$ use the decomposition in Sections 1 and 2 of the [difference argument for the half-integral branch](monotonicity-on-integer-plateaus.md). Fix the multiset of even integers $2b$ with $b\ge6$ and the multiset of odd integers $2a+1$ with $a\ge2$. Let the latter have $y$ terms. Factor out
```math
x^c,\qquad c=4\sum_{b\ge6}b(b-1)+\sum_{a\ge2}(4a^2+1)
```
The remaining contribution of this pair of multisets to $(1-x^2)x\sum_L J(L)x^L$ is
```math
\begin{aligned}
F_y(x)&=\sum_{v\ge1}x^{(v-1)(v-1+2y)}G_v(x),\\[0pt]
G_v(x)&=\frac{(1-x^2)W(x)}{(1-x^{2v-1})(1-x^{2v+3})}
\sum_{r+s=2v}x^{rs}H_r^-(x)H_s^+(x).
\end{aligned}
```
Section 2 of the same proof gives, for every $y\ge0$ and $m\ge4000$,
```math
[x^m]\,(F_y-G_1)\ge-45000m. \tag{1}
```

On the other hand $B(L+2)-B(L)=S(L)+S(L+1)$. Its generating function is
```math
x^2(1+x)\prod_{b\ge2}(1-x^{4b(b-1)})^{-1}
          \prod_{t\ge1}(1-x^{4t^2-1})^{-1}.
```
Here $b\ge6$ stays unchanged and $t\ge3$ corresponds to the previously fixed $a=t-1$. This is a bijection between the multisets on the two sides. Corresponding parts differ in weight by $8t-6\ge18$. Thus on extracting the same factor $x^c$, the term to subtract is
```math
x^\delta K(x),\qquad
K(x)=\frac{x^2(1+x)W(x)}{(1-x^3)(1-x^{15})},\qquad
\delta=\sum_{t\ge3}(8t-6)\ge18y.
```
In particular $\delta=0$ when $y=0$.

## 2. A margin from the volume bound for two-part partitions

Write $e(i,j)=i(i-1)+j(j-1)+((i+j)\bmod2)$. Taking $v=1$ gives
```math
G_1(x)=\frac{(1+x)W(x)}{1-x^5}\sum_{0\le i\le j}x^{e(i,j)}.
```
The count $T(R)$ of nonnegative integer pairs satisfying $e(i,j)\le R$ is at least $\pi R/8\ge R/3$. Indeed $e(i,j)\le i^2+j^2$. In the first-quadrant portion of the disk of radius $\sqrt R$, round the coordinates down and sort them. Each pair has a preimage of area at most 2.

For each integer pair and each choice from $1+x$, first use zero to seven copies of 5 to make the remaining weight divisible by 8. This costs at most 36 extra units. In units of 8 the available parts are then $1,3,6,10,5$, the last representing blocks of eight 5s. Fix the multiplicities of the last four types and fill the rest with 1s. Rounding down each coordinate of the four-dimensional simplex gives
```math
\begin{aligned}
[x^m]G_1
&\ge \frac{2}{8^4\cdot4!\cdot3\cdot6\cdot10\cdot5}
 \sum_{i\le j}(m-36-e(i,j))_+^4\\[0pt]
&\ge \frac{2(m-36)^5}{3\cdot8^4\cdot5!\cdot3\cdot6\cdot10\cdot5}
\qquad(m\ge36).
\end{aligned}
```
The last step uses $`\sum(M-e)_+^4=4\int_0^M(M-u)^3T(u)\,du`$.

For $K$ we need an upper bound. Reduce the multiplicities of 3 and 15 modulo 8. Once the choice from $1+x$ is fixed, at most eight residue pairs give the required total modulo 8. In units of 8 the remaining weights are $1,3,6,10,3,15$. After eliminating the 1s, attach a positive unit cube to each lattice point. The union lies inside the five-dimensional simplex whose weight bound has been increased by $3+6+10+3+15=37$. Thus for any $\delta\ge0$,
```math
[x^{m-\delta}]K\le\frac{16(m+296)^5}{8^5\cdot5!\cdot3\cdot6\cdot10\cdot3\cdot15}.
```
For $m\ge4000$ the lower bound for $G_1$ exceeds this upper bound plus $45000m$. After division by $m^5$ we need only substitute $m=4000$. Together with (1) this gives strict positivity of $`[x^m]\,(F_y-x^\delta K)`$ for every pair of multisets in this range.

## 3. The finite range

For $0\le m\le4000$ subtract $K(m)$ directly when $y=0$. When $y\ge1$ subtract the maximum of $K(0),\ldots,K(m-18y)$, taking zero for an empty set. For $y\ge2000$ only $G_1$ remains and the subtraction vanishes. The integer check below gives a unique nonpositive position $(y,m)=(0,3)$, where both terms equal 1.

With both multisets empty we have $m=L+3$. Thus the total difference is strictly positive except at $L=0$. For $L=0$ all nonempty multisets have $c$ greater than 3, so the total difference is indeed zero.

The following Python standard-library check of $0\le m\le4000$ should print `[(0, 3, 1, 1)]`. The products use 24 bytes per coefficient. First verify the upper bound for the product of coefficient sums. For $m\ge4000$ use (1) and the volume comparison of Section 2.

~~~python
from math import isqrt
from itertools import accumulate
def repeat(f,d):
    for j in range(d,len(f)):f[j]+=f[j-d]
    return f
def slots(f,R,b,limit=None):
    M=len(f)-1
    if limit is None:limit=M
    H=[f.copy() for _ in range(R+1)]
    i=1
    while (w:=i*(2*i+b))<=min(M,limit):
        for t in range(1,R+1):
            h=H[t]
            h[w:]=map(int.__add__,h[w:],H[t-1])
        i+=1
    return H


def check_shifts(M=4000):
    V=1+isqrt(M)
    B=24
    def pack(f):
        return int.from_bytes(b''.join(t.to_bytes(B,'little') for t in f),'little')
    seed=[1]+[0]*(M//2)
    e=slots(seed,2*V,-1)
    o=slots(seed,2*V,1)
    assert sum(e[-1])*sum(o[-1])<1<<(8*B)
    E=list(map(pack,e))
    O=list(map(pack,o))
    G=[None]
    for v in range(1,V+1):
        D=M-(v-1)**2
        a=[0]*(D+1)
        for r in range(2*v+1):
            s=2*v-r
            if r*s>D:continue
            z=(D-r*s)//2+1
            mask=(1<<(8*B*z))-1
            p=((E[r]&mask)*(O[s]&mask)&mask).to_bytes(B*z,'little')
            for j in range(z):
                a[r*s+2*j]+=int.from_bytes(p[j*B:(j+1)*B],'little')
        for w in (8,24,48,80,2*v-1,2*v+3):a=repeat(a,w)
        for i in range(D,1,-1):a[i]-=a[i-2]
        G.append(a)
    k=[0,0,1,1]+[0]*(M-3)
    for d in (3,15,8,24,48,80):repeat(k,d)
    h=list(accumulate(k,max))
    bad=[]
    for y in range(M//2+1):
        a=G[1].copy()
        for v in range(2,len(G)):
            d=(v-1)*(v-1+2*y)
            if d>M:break
            a[d:]=map(int.__add__,a[d:],G[v])
        for i,t in enumerate(a):
            b=k[i] if y==0 else (h[i-18*y] if i>=18*y else 0)
            if t<=b:bad.append((y,i,t,b))
    assert bad==[(0,3,1,1)]
    print(bad)
check_shifts()
~~~

## 4. Strict increase of adjacent terms from an explicit threshold

We turn to adjacent terms across the two parity columns. Put $N=L+2$. The direct estimates below give
```math
\boxed{N\ge10^{16}\quad\Longrightarrow\quad Q(L+1)>Q(L).}
```
This large threshold follows from the estimates of this section alone. We first show that the positive contribution from $v=1$ covers the subtraction of $B$. We then confine possible decreases for $v\ge2$ to a range of small remaining weights and use the surplus from the first level to cover these decreases. To verify the smaller current threshold, proceed after subsection 1 to the [proof starting at two million](eventual-strict-increase.md).

### 1. An exponential surplus in the first branch after subtracting $B$

Consider coefficient $N$ of $(1-x)x\sum_L Q(L)x^L$. The subtraction from $B$ is $x^2\sum_{u\ge0}S(u)x^u$. Retain only the terms of $J$ with $v=1$ and use the correspondence between the two fixed classes of large parts in Section 1. After extracting $x^c$ each pair contributes
```math
[x^{N-c}]\left(\frac{G_1(x)}{1+x}-x^\delta\frac{K(x)}{1+x}\right).
```
Put $m=N-c$. For $m\ge4000$ the two volume bounds in Section 2 remain valid after division by 2, since only the 1 in $1+x$ is used. Thus their difference is strictly positive. For $0\le m\le4000$ the final program checks $\delta=0$ and $\delta\ge18$ separately. Equality holds only at $m=2,\delta=0$, with strict positivity elsewhere. Negative indices contribute zero.

Put $t=\lfloor(N-5)^{1/3}/2\rfloor$. Use only the large parts with $2\le a\le t,\ 6\le b\le t$, of respective weights $4a^2+1$ and $4b(b-1)$. Take nonnegative integer multiplicities with total weight $c\le N-5$. Each choice contributes at least 1. Setting $d=2t-6$ and counting by simplex volume gives
```math
\#\{\text{such choices}\}
\ge\frac{(N-5)^d}{d!\,16^t(t!)^4}.
```
Here the product of the two weights with the same index is at most $16a^4$. By $\log(k!)\le(k+1)\log k-k+1$ and $N-5\ge8t^3$, the logarithm of the right side is at least
```math
6t-11-17\log t-13\log2>2.95 N^{1/3}\qquad(N\ge10^{16}). \tag{2}
```

### 2. How far from the start of a level can a decrease occur for fixed $v\ge2$?

Write
```math
p_i=2v-1+4i^2,\quad P=p_{23}=2v+2115,\quad
H=3\cdot10^{10}+160P^{24/23},\quad c_0=17000+12P,\quad
T=H+(H+c_0)^{3/2}/32.
```
Fix $r+s=2v$. The remaining weight is $n=N-(v-1)^2-rs$. We prove that the difference coefficient at this level is nonnegative when $n\ge T$.

Write $w_t=4t(t+1)$, $W_j(x)=\prod_{t=1}^j(1-x^{w_t})^{-1}$ and $A_j=\prod_{t=1}^j w_t$. Start with just the following 49 geometric series and multiply by a positive normalization factor.
```math
D(n)=A_{25}\left(\prod_{i=0}^{23}p_i\right)
[x^n]\,(1-x)W_{25}(x)\prod_{i=0}^{23}(1-x^{p_i})^{-1}.
```
Put $f_j(u)=\max(u,0)^j/j!$. Subsection 3 will prove
```math
D(n)\ge f_{47}(n)
 -15\cdot3^{24}P^{24} f_{24}(n+c_0)
 -25000000 f_{46}(n+c_0).\tag{3}
```
We have $c_0/H\le1/27$ by using the two terms in $H$ for $P\le8\cdot10^7$ and $P>8\cdot10^7$ respectively. At $n=H$ the ratios of the two errors on the right to the positive term sum to less than $1/4$. The program at the end checks this in rational arithmetic. Comparing the exponents gives
```math
\begin{aligned}
D(i)&\ge-\tfrac14 f_{47}(H)\left(\frac{i+c_0}{H+c_0}\right)^{24}
&& (0\le i \lt H),\\[0pt]
D(i)&\ge\tfrac34 f_{47}(i)&& (i\ge H).
\end{aligned} \tag{4}
```

**Restoring the remaining parts.** Denote the remaining generating function by $R(x)$ and its coefficients by $R(j)$. It includes three classes of positive weights. For the two classes of nonintegral indices with bounded multiplicity, keep the original zero-weight padding rule.

- $k(k-1)$ with $k\ge2$, padding the groups for even and odd $k$ to $r,s$ terms respectively.
- $4t(t+1)$, $t\ge26$.
- $p_i$, $i\ge24$.

Collect these positive weights by type in the multiset $\mathcal G$. Put $\sigma(d)=\sum_{g\in\mathcal G,\ g\mid d}g$. Weight by the total weight, remove some number of identical parts, and fill the vacant slots with zeros. For each fixed type and number removed this is reversible, so
```math
jR(j)\le\sum_{d=1}^j\sigma(d) R(j-d).
```
There are at most $2\sqrt u$ part types of weight at most $u$. Each contributes at most $u$ to $\sum_{d\le u}\sigma(d)$, whence $\sum_{d\le u}\sigma(d)\le2u^{3/2}$. Partial summation followed by the beta integral gives
```math
\sum_{d\le z}\sigma(d)(z-d)^{24}
\le 2z^{24+3/2}\prod_{j=1}^{24}\frac{2j}{2j+3}
<0.021 z^{24+3/2}. \qquad (5)
```

Fix $n\ge T$. In the convolution of $D$ and $R$, process the positions $i<H$ in the order $i=0,1,\ldots$. If the current value is $-u_i<0$, set it to zero and subtract $u_i\sigma(j-i)/(T-H)$ at every $j>i$. At nonnegative positions put $u_i=0$. By the deletion inequality just proved and $n-i\ge T-H$, this operation can only lower convolution coefficient $n$.

Induction gives
```math
u_i\le\tfrac45 f_{47}(H)\left(\frac{i+c_0}{H+c_0}\right)^{24}.
```
Indeed (5) bounds the cumulative subtraction from earlier positions at any $j$ by
```math
\tfrac45\cdot32\cdot0.021\, f_{47}(H)
\left(\frac{j+c_0}{H+c_0}\right)^{24+3/2}.
```
For $j<H$ combine (4) with $1/4+(4/5)\cdot32\cdot0.021<4/5$ to complete the induction. For $j\ge H$ this subtraction is less than $\tfrac34 f_{47}(j)$ since the exponents satisfy $24+3/2<47$. All coefficients after the operation are therefore nonnegative, proving the assertion for this level.

### 3. Proof of (3)

When $8\mid m,\ m\ge0$,
```math
\left|A_7[x^m]W_7-8(f_6+336f_5+52192f_4)(m)\right|
 \le81920000 f_3(m+160). \tag{6}
```
All of $w_1,\ldots,w_7$ divide 3360, so $W_7$ is a polynomial of degree less than $7\cdot3360$ divided by $(1-x^{3360})^7$. For fixed $m\bmod3360$ the coefficient is a polynomial of degree at most six in the quotient $\lfloor m/3360\rfloor$. A numerator term with this residue in period $i$ gives the factor $\binom{\lfloor m/3360\rfloor-i+6}6$ for $0\le i\le6$, which also vanishes below its starting point. Split (6) into two nonnegativity statements. Check that the forward differences of orders zero to six at quotient zero are nonnegative, and apply Newton interpolation. The program multiplies both sides by 720 for the check.

To restore $w_8,\ldots,w_{25}$ use the following midpoint estimate. For $k\ge3,\ d>0$,
```math
0\le f_{k+1}(u+d/2)-d\sum_{b\ge0}f_k(u-bd)
\le \frac{d^2}{24}f_{k-1}(u+d/2).
```
On each interval of length $d$ the integral minus the midpoint value times $d$ equals the integral of the second derivative against the kernel $(d/2-|y|)^2/2$, with $y$ measured from the midpoint. Integrating by parts twice on each half proves this identity. The second derivative $f_{k-2}$ is nonnegative and convex. Its symmetric average is nondecreasing in $|y|$, while the kernel is nonincreasing. Thus the mean of their product is at most the product of their means, and the kernel has mean $d^2/24$. Summing over the intervals proves the estimate.

Apply this successively to a list of positive numbers $d_i$. If there are $b$ numbers with half-sum $D_0$, then the weighted summation operator $`\prod_i(d_i\sum_{\ell\ge0}\mathrm{shift}_{\ell d_i})`$ applied to $f_k$ gives at most $f_{k+b}(u+D_0)$, where $`\mathrm{shift}_a f(u)=f(u-a)`$. The difference from this upper bound is at most
```math
\left(\sum_i d_i^2/24\right) f_{k+b-2}(u+D_0).
```
Replace each sum by its integral in turn and use the upper bound for the remaining operators in each error term. By convexity the midpoint upper bound alone holds for every $k\ge1$.

In (6) keep only $8(f_6+336f_5)$. The absolute remainder is at most $500000 f_4(m+5000)$. This also holds at negative indices, with coefficient zero by convention. For $w_8,\ldots,w_{25}$ the half-sum is $D_0=11364$ and the sum of squares divided by 24 is $4728072/3$. Put $P_0=f_{24}+336f_{23}$. The midpoint estimate gives for any integer $m$
```math
A_{25}[x^m]W_{25}=\mathbf{1}_{8\mid m}\{8P_0(m+D_0)+R_m\},\qquad
|R_m|\le25000000 f_{22}(m+17000).
```
For $m\ge0$ use $f_{21}(m+D_0)\le22f_{22}(m+D_0)/D_0$. The resulting coefficient is at most $8(4728072/3)(1+336\cdot22/D_0)+500000<25000000$. For $m<0$ use $8P_0(m+D_0)\le25000000 f_{22}(m+D_0)$ directly. Taking adjacent differences does not double the remainder bound, since at most one index is divisible by 8. Weighted summation over the 24 odd weights using the midpoint upper bound gives a remainder at most the last term in (3).

Put $\omega=e^{2\pi\mathrm i/8}$ and write $`8\mathbf{1}_{8\mid m}`$ as $`\sum_{k=0}^7\omega^{km}`$. The adjacent difference of the constant term gives
```math
P_0(m+D_0)-P_0(m-1+D_0)\ge f_{23}(m).
```
Sum with weights over the 24 odd weights. Since the sum of a decreasing function over the nonnegative integers is at least its integral, successive applications give $f_{47}(n)$.

In each of the other seven terms all $p_i$ are odd. Each variable therefore carries powers $z^\ell$ of a nontrivial eighth root of unity, whose partial sums have absolute value less than 3. For a locally absolutely continuous function $F$ vanishing on the nonpositive half-line, summation by parts gives
```math
\left|\sum_{\ell\ge0}z^\ell F(u-\ell d)\right|\le3\int_{-\infty}^u |F'(t)|\,dt.
```
On bounded intervals these sums are finite and commute with differentiation almost everywhere. Applying $k$ such summations to $f_k$ gives an absolute value at most $3^k f_k$. Induct using $`f'_k=f_{k-1}`$ and integrate directly for $k=1$.

Eliminate every variable for $f_{24}$. For $f_{23}$ eliminate the first 23 and use the midpoint upper bound for the last one. The two adjacent positions together contribute at most
```math
14\left(3^{24}P^{24}+336\cdot3^{23}P^{23}\right) f_{24}(n+c_0)
\le 15\cdot3^{24}P^{24} f_{24}(n+c_0)
```
in error. The last step needs only $P\ge1568$. This proves (3).

### 4. Total possible negative contribution

Put $N\ge10^{16}$ and $`s_*=N/10^{16}`$. A contributing level has $v\le1+\sqrt N$, so
```math
P\le201000000\,s_*^{1/2},\quad
H\le104000000000\,s_*^{12/23},\quad
c_0\le2500000000\,s_*^{1/2}.
```
Hence $T<N/9$. It suffices to compare at $`s_*=1`$, with the constants verified below. Thus each potentially negative level has remaining weight $n<N/9$.

Put $Y=N/9$. For each fixed $v,r,s$ the absolute negative contribution is at most the count at remaining weight $n-1$. Removing the multiplicity bounds on positive weights of nonintegral entries gives weights $k(k-1)$, $4t(t+1)$ and $2v-1+4i^2$, where $k\ge2,t\ge1,i\ge0$. For any $\lambda>0$ evaluate the three geometric products at $x=e^{-\lambda}$. Separate $i=0$ and use the following bound on the rest,
```math
\sum_{k\ge1}e^{-u k^2}\le\frac{\sqrt\pi}{2\sqrt u}.
```
The three square-sum bounds have respective factors $1,1/2,1/2$. Expanding the logarithm of the product and using $`\sqrt\pi\,\zeta(3/2)<5`$ gives the per-level upper bound
```math
(1+1/\lambda)\exp(\lambda Y+5/\sqrt\lambda).
```
Here $\zeta(3/2)\le1+2^{-3/2}+\sqrt2$ suffices. Taking $\lambda=(5/(2Y))^{2/3}$ gives a bound less than $N\exp(6Y^{1/3})$. There are at most $4N$ contributing triples $(v,r,s)$, so the sum of the absolute negative contributions is less than
```math
4N^2\exp(6(N/9)^{1/3})<\exp(2.9N^{1/3}).
```
This is strictly below the net positive contribution in (2), completing the proof.

### 5. Reproducing the tail constants

Run the following in the same Python session after the code in Section 3 to reuse the function `repeat`. First it checks the comparison between $G_1/(1+x)$ and the subtracted term, using $j(j-1)>4000$ for $j\ge66$. The remaining assertions check the polynomial and rational bounds. The final line should print `tail constants OK`.

~~~python
from math import factorial as fac, prod
from fractions import Fraction as F
m=4000
a=[0]*(m+1)
for j in range(66):
    for i in range(j+1):
        d=i*(i-1)+j*(j-1)+(i+j)%2
        if d<=m:a[d]+=1
k=[0,0,1]+[0]*(m-2)
for b in (8,24,48,80):
    repeat(a,b)
    repeat(k,b)
repeat(a,5)
repeat(k,3)
repeat(k,15)
assert min(a)>0
assert [i for i in range(m+1) if a[i]<=k[i]]==[2] and a[2]==k[2]
assert all(a[i]>max(k[:i-17]) for i in range(18,m+1))

d=[4*t*(t+1) for t in range(1,26)]
T=3360
P=prod(d[:7])
a=[1]+[0]*(7*T-1)
for w in d[:7]: repeat(a,w)
for s in (-1,1):
    for r in range(0,T,8):
        f=[120*81920000*(n+160)**3+s*(720*P*a[n]-8*(n**6+2016*n**5+1565760*n**4))
           for n in range(r,len(a),T)]
        while f:
            assert f[0]>=0
            f=[v-u for u,v in zip(f,f[1:])]
assert sum(d[7:])==2*11364 and sum(w*w for w in d[7:])==8*4728072
A=15*3**24*F(fac(47),fac(24))*F(28,27)**24/160**23
B=25000000*47*F(28,27)**46/(3*10**10)
assert A+B<F(1,4)
assert 2*prod(F(2*j,2*j+3) for j in range(1,25))<F(21,1000)
assert (201000000)**24 < ((104000000000-30000000000)//160)**23
assert 106500000000**3 < (32*(10**16//9-104000000000))**2
print('tail constants OK')
~~~
