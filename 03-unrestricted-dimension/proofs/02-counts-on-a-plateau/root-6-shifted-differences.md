# Lower bounds for differences on the $1/\sqrt6$ lattice with one class, paired classes, and shifts

In the [main theorem for the six residue columns](root-6-only-tie.md), $h+1$ denotes the endpoint of a step. Here we fix the number of numerators in one or two residue classes and first subtract the baseline deficit for the corresponding multiplicity vector $\mathbf m$. Throughout, $n=h+1-s(\mathbf m)$ is the remaining deficit.

Write $r,s$ for nonzero residues and $m,k$ for the respective numbers of numerators in these classes, also called the numbers of slots. Repetitions are allowed. The part weights and generating functions are
```math
 g_r(i)=3i(i-1)+ri,\qquad
 S_{r,m}(q)=[z^m]\prod_{i\ge0}(1-zq^{g_r(i)})^{-1},\qquad
 E(q)=\prod_{t=2}^8(1-q^{6\binom t2})^{-1}.
```
Since $g_r(0)=0$, we may pad the positive parts to exactly $m$ entries. We use only the seven factors in $E$. Write
```math
 D^r_m(n)=[q^n]\,(1-q)E S_{r,m},\qquad
 D^{r,s}_{m,k}(n)=[q^n]\,(1-q)E S_{r,m}S_{s,k}.
```
These coefficients vanish for $n<0$. Write $`B(f,n)=\max_{0\le u\le n}(-f(u))_+`$ and $`\nu(f)=\sum_{u\ge0}(-f(u))_+`$, where $`x_+=\max(x,0)`$.

## 1. Bounds for use in the proofs

The next three estimates serve different purposes. The single-class bound estimates the [negative mass for residue 1 or 5](root-6-large-residue-classes.md). The paired bound applies to [levels with at least 17 numerators each of residue 3 and of one even residue](root-6-two-large-multiplicities.md). The shifted bound allows a different baseline deficit to be subtracted for each number of slots. Sections 3 and 4 of the main theorem use it to combine levels.

**One class.** For $r=1,5$ and $m\ge13$,
```math
 D^r_m(n)\ \ge\ \max\left(\frac{n^{10}}{10^{27}},\frac{n^6}{2\cdot10^{13}}\right)
 \qquad(n\ge1000).
```
For $n\ge3500$ the first term also exceeds $n^6/10^{13}$. We need a further comparison with the number of slots fixed. Set
```math
 U_{r,k}(n;b,I)=\min_{0\le d\le b}D^r_k(n-d)-\sum_{i\in I} B(D_i^r,n).
```
In the following table, $13\le k\le19$, $`I_0=\{0,\ldots,k-1\}`$ and $`I_6=\{i\in I_0:i\equiv k\bmod6\}`$.

| $r$ | $b$ | $I$ | Starting index | Lower bound for $U_{r,k}$ |
|---|---:|---|---:|---:|
| 1 | 0 | $I_0$ | 2000 | $2n^{10}/10^{26}$ |
| 5 | 0 | $I_0$ | 2000 | $n^{10}/(2\cdot10^{26})$ |
| 5 | 0 | $I_6$ | 2000 | $n^{10}/10^{26}$ |
| 1 | 800 | $I_6$ | 4000 | $60n^{10}/10^{28}$ |

**Paired classes.** Take $(r,s)=(2,3),(4,3)$ or interchange the classes. For $m,k\ge17$,
```math
 D^{r,s}_{m,k}(n)\ge n^{10}/(5\cdot10^{21})\qquad(n\ge800).
```
For the single classes and pairs above, let $f(n)$ be the pointwise minimum over all slot counts allowed in the corresponding row. The minimizing slot counts may vary with the index. Thus $\nu(f)$ bounds the negative mass for every fixed choice of slot counts. We have yet to multiply by the factors for the other residue classes.

| Classes | $\min f$ | $\nu(f)$ | Last index with $f(n)<0$ |
|---|---:|---:|---:|
| 1 | $-9$ | 167 | 211 |
| 5 | $-3088$ | 142660 | 745 |
| 2 and 3 | $-684596$ | 20044988 | 541 |
| 4 and 3 | $-1434616$ | 42705846 | 637 |

**Paired classes with deductions for earlier levels.** Set
```math
 Z_{m,k}^{r,s}(n;b)=
 \min_{0\le d\le b}D^{r,s}_{m,k}(n-d)
 -\sum_{j \lt k}B(D^{r,s}_{m,j},n).
```
Shift the leading term by any number of steps from $0$ to $b$. Then add back any of the lower levels, each at most once, shifting each independently by any nonnegative number of steps toward higher degrees. The result is always at least $Z$. The following bounds hold for each of $k=17,18,19$.

| Ordering $(r,s)$ | $b$ | $m$ | $n$ | Lower bound for $Z$ |
|---|---:|---:|---:|---:|
| All four | 0 | $\ge17$ | $\ge2000$ | $3n^{10}/10^{21}$ |
| All four | 0 | $\ge11$ | $\ge8000$ | $4n^{10}/10^{21}$ |
| $(2,3),(4,3)$ | 300 | $\ge17$ | $\ge4000$ | $8000n^{10}/10^{24}$ |
| $(3,2),(3,4)$ | 450 | $\ge17$ | $\ge4000$ | $8000n^{10}/10^{24}$ |

Fix the ordering and $k$ and let $z(n)=\min_{m\ge17} Z_{m,k}^{r,s}(n;0)$. For $(2,3),(4,3)$ we have $z\ge-6.3\cdot10^{12}$ and $\nu(z)\le1.1\cdot10^{15}$, with nonnegativity from $1832$ onward. For the reverse orderings $(3,2),(3,4)$, we have $z\ge-5.2\cdot10^9$ and $\nu(z)\le5.2\cdot10^{11}$, with nonnegativity from $1154$ onward. The ordering matters because $Z$ incorporates earlier levels only for the second residue. All terminating decimals denote exact rational numbers.

## 2. Reducing infinitely many slot counts to finitely many sequences

Let $P_m(n)=[q^n]A(q)S_{r,m}(q)$, where $A$ is independent of $m$. Taking the logarithmic derivative of the bivariate generating function for $S$ with respect to $z$ gives
```math
 mP_m(n)=\sum_{u\ge0}\sum_{i \lt m}P_i\big(n-(m-i)g_r(u)\big). \tag{1}
```

For $Z$ we can vary $A$ as well. Fix $s,k,b$ and take
```math
 A(q)=(1-q)E(q)\sum_{j=0}^k q^{d_j}S_{s,j}(q),\qquad
 0\le d_k\le b,\quad d_j\ge0\ (j \lt k).
```
For each $n$, minimizing over all these shifts gives exactly $Z_m(n)=Z_{m,k}^{r,s}(n;b)$. To omit a lower level, simply take $d_j>n$. We may use these minima term by term on the right of (1).

### Pointwise lower bounds on a finite range

Take $R\ge17$ and compute $Z_0,\ldots,Z_R$ directly. For $w=g_r(u)>0$ set
```math
 L_w(t)=\sum_{i=0}^R Z_i\big(t-(R-i)w\big),\qquad
 H_w(t)=\min\big(0,\min_{0\le a\le t} L_w(a)\big).
```
Put $H_w(t)=0$ when $t<0$. In increasing order of $n$ define
```math
 F(n)=\left\lceil\frac{
 \sum_{i=0}^R Z_i(n)+
 \sum_{w>0}\left(H_w(n-w)-\sum_{j\ge1}(-F(n-jw))_+\right)}
 {R+1}\right\rceil . \tag{2}
```
Here $w$ ranges only over the positive weights above, and $F$ vanishes at negative indices.

Then $Z_m(n)\ge F(n)$ for all $m>R$. We argue by induction on $m$. In (1) the first $R+1$ terms for $u=0$ contribute at least the first sum in (2), and the rest contribute at least $(m-R-1)F(n)$. For each $w>0$ the first $R+1$ terms contribute at least $L_w(n-(m-R)w)\ge H_w(n-w)$, and the remaining terms cost at most the negative part deducted in (2). Hence $mP_m(n)>(m-R-1)F(n)+(R+1)(F(n)-1)\ge m(F(n)-1)$, and integrality gives the claim. In particular this argument retains the cancellation between positive and negative contributions among the first $R+1$ terms.

For $0\le n<T$ put $f_m=Z_m$ when $m\le R$ and $f_m=F$ when $m>R$. Then set $y=\min_{m\ge11}f_m$ and $`z_*=\min_{m\ge17} f_m`$. The appendix uses the following parameters.

| $(r,s)$ | $R$ for $b=0$ | $R$ with shifts |
|---|---:|---:|
| $(2,3)$ | 148 | 200 |
| $(4,3)$ | 94 | 130 |
| $(3,2)$ | 95 | 110 |
| $(3,4)$ | 95 | 130 |

Take $T=8000$ without shifts and $T=13000$ with shifts. Direct verification shows that $`z_*`$ satisfies all the finite-range lower bounds and negative-part estimates required in Section 1 for $Z$ with $m\ge17$. For $y$ the values of $\nu(y)$ in the two cases are at most $1.1\cdot10^{15},1.2\cdot10^{20}$, respectively. Here $\nu$ is summed only through $T-1$.

### Control beyond the finite range

For the first twelve levels in the $m$ direction, write
```math
 C(n)=\min_{0\le d\le b}D^{r,s}_{11,k}(n-d)
 -\sum_{\substack{0\le i\le11,\ 0\le j\le k\\(i,j)\ne(11,k)}}
 B(D^{r,s}_{i,j},n).
```
Section 4 proves the bounds in this table.

| Case | Lower bound $-B$ for all $n$ | Lower bound $G(n)$ for $n\ge T$ | Required lower bound $p(n)$ for $Z_m$ |
|---|---:|---:|---:|
| Without shifts | $-1.2\cdot10^{16}$ | $60n^{10}/10^{21}$ | $4n^{10}/10^{21}$ |
| With shifts | $-1.2\cdot10^{18}$ | $200n^{10}/10^{21}$ | $8000n^{10}/10^{24}$ |

For all $m\ge11$ and $n\ge T$ we prove $P_m(n)\ge p(n)$ by induction on $m$. When $m=11$ we have $Z_{11}\ge C$. When $m>11$ the row $u=0$ of (1) contributes at least $G(n)+(m-12)p(n)$. For each positive $w$ the first twelve terms sum to at least $C(n-(m-11)w)$, since every other index is at most the unshifted index of the leading term. The remaining terms have distinct indices and cost at most another $\nu(y)$. Since $g_r(u)\ge u^2$, it suffices that
```math
 G(n)\ge12p(n)+(B+\nu(y))\sqrt n
```
With the constants in the table this already holds at $n=T$, hence for all larger $n$. This reduces all the bounds for $Z$ in Section 1 to finite checks and the proof of the bounds for $C$.

## 3. Extending bounds on earlier levels to all slot counts

**One class.** For $n<3500$ we compute $\min_{m\ge13}D^r_m(n)$ directly. Its negative mass is less than $2\cdot10^5$. Write $C_{13}=U_{r,13}(n;0,I_0)$. The bounds in Section 4 and the appendix give
```math
 C_{13}(n)\ge-5400000,\qquad
 C_{13}(n)\ge 14n^{10}/10^{27}+5600000\sqrt n\qquad(n\ge3500).
```
We use (1) to induct over $m\ge13$. The case $m=13$ is immediate. When $m>13$, for $u=0$ we take the first fourteen terms together and apply the inductive bound to the remaining terms. Each $u>0$ costs at most $5400000+200000$, giving $D^r_m(n)\ge n^{10}/10^{27}$. This also yields the required sixth-power bound.

**Paired classes.** First fix one of $r=2,4$ and fix $m\ge17$. In the $s=3$ direction we induct on $k$. Set $P(n)=n^{10}/(5\cdot10^{21})$. For $n<2300$ we check the pointwise minimum over all $m,k\ge17$ directly. The negative mass is at most $43000000$ for either ordering.

For $2300\le n<8000$ use the sequences $f_m$ of Section 2 with $b=0$ and terminal level $17$. Put $`B_m=\max_{0\le t<8000}(-f_m(t))_+`$. The appendix checks pointwise that
```math
 f_m(n)\ge18P(n)+(B_m+43000000)\sqrt{n/3}.
```
When $`n\ge8000`$ extend $`f_m`$ by $`4n^{10}/10^{21}`$. The inequality continues to hold since $`B_m\le6.3\cdot10^{12}`$. At $`k=17`$ we have $`D_{m,17}^{r,3}\ge Z_{m,17}^{r,3}\ge f_m`$. For $k>17$ use (1), grouping the first eighteen terms for each $u$. For $u=0$ they contribute at least $f_m(n)$, and for $u>0$ at least $-B_m$. By induction, the remaining terms contribute another $(k-18)P(n)$ for $u=0$ and cost at most another $43000000$ for each $u>0$. There are at most $\sqrt{n/3}$ relevant positive values of $u$ since $g_3(u)=3u^2$. Thus $D_{m,k}^{r,3}\ge P(n)$, and interchanging the classes has no effect.

## 4. Effective tail bounds for finitely many fixed levels

Write
```math
 W=\prod_{j=1}^7 3j(j+1),\quad
 f_p(t)=\frac{(t_+)^p}{p!}\ (p>0),\qquad f_0(t)=\mathbf1_{t\ge0}.
```
Take
```math
 \begin{aligned}
 P(t)&= f_6+252 f_5+29358 f_4+2063880 f_3+95000000 f_2,\\[0pt]
 R(t)&=120960 f_3+35000000 f_2+20300000000 f_1+800000000000 f_0 ,
 \end{aligned}
```
All functions on the right are evaluated at $t$. Then
```math
 |W[q^t]E-6\mathbf1_{6\mid t}P(t)|\le R(t).
```
All seven part weights divide $2520$. The partial fraction expansion at the roots of unity of the denominator therefore gives a polynomial of degree at most six for the coefficients in each residue class modulo $2520$. In each class consisting of multiples of $6$ the appendix computes the first seven values. It verifies that subtracting $6P$ leaves a polynomial of degree at most three whose coefficients are bounded in absolute value by the corresponding coefficients of $R$. At most one of two adjacent indices is divisible by $6$, so $R(t)$ still suffices after differencing.

### Cycle partitions and volume bounds

We now count by $(K,L)$. For a single class take $(K,L)=(13,0),\ldots,(19,0)$. For a pair, put the class $r=2,4$ in the first coordinate and $3$ in the second. Take $(11,j),(j,11)$ with $j=17,18,19$. Write
```math
 S_{r,a}=\sum_{\lambda\vdash a}\frac1{z_\lambda}
 \prod_{j\in\lambda}\sum_{u\ge0}q^{j g_r(u)},\qquad
 z_\lambda=\prod_j j^{m_j}m_j!,
```
Here $m_j$ is the multiplicity. This identity follows by taking the logarithm of the bivariate generating function and expanding the exponential. We label each occurrence of a part in the partition separately.

Let $x=\sqrt n$, $\delta_r=|r-3|/6$, $\alpha_r=1+2\delta_r$ and $\beta_j=\sqrt{\pi/(12j)}$. In a list $J$ of labelled variables, each variable carries a label $(j,r)$. Define the linear operator
```math
 \mathcal I_p(X^\ell)=\frac{x^{2p+\ell}}{\Gamma(1+p+\ell/2)} .
```
For any $p\ge0$,
```math
 \sum_{u_i\ge0} f_p\left(n-\sum_{(j_i,r_i)\in J}j_i g_{r_i}(u_i)\right)
 \le \mathcal I_p\left(\prod_{(j,r)\in J}(\alpha_r+\beta_j X)\right). \tag{3}
```
For the lower bound replace the polynomial in parentheses by
```math
 \prod_i(\beta_{j_i} X)-\sum_i\delta_{r_i}\prod_{h\ne i}(\beta_{j_h} X). \tag{4}
```
To prove these two formulas, solve the quadratic inequality. The number of terms $jg_r(u)$ in $[0,t]$ lies between $\sqrt{t/(3j)}-\delta_r$ and $\sqrt{t/(3j)}+\alpha_r$. The test function is nonincreasing in each coordinate. For the upper bound, replace the measure in each coordinate in turn by the continuous measure $d\sqrt{t/(3j)}$ plus a mass $\alpha_r$ at the origin. For the lower bound, remove mass $\delta_r$ from the left end of the continuous measure and bound the total loss by the sum of the losses in individual coordinates. Successive beta integrals give $\mathcal I_p$.

### Error from sixth roots of unity

Expand $6\mathbf1_{6\mid t}$ as the sum of the $t$-th powers of the six roots of unity. The root $1$ contributes $P(t)-P(t-1)\ge f_5(t)$ to the adjacent difference. This inequality is immediate at $t=0$. For $t\ge1$ it suffices to estimate the difference of $f_6$ together with that of $252f_5$.

For each remaining root $\omega$, its order $o$ is one of $2,3,6$. If $o\nmid jr$, the partial sums of $\omega^{-jg_r(u)}=\omega^{-jru}$ have absolute value at most $1$, except that we use $2$ when $o=6$ and $\gcd(jr,6)=1$. For $f_p$ we may eliminate up to $p$ such variables. Indeed, apply summation by parts successively in the selected variables. The mixed differences of the kernel in those coordinates are nonnegative because the first $p$ derivatives of $t_+^p$ are nonnegative, with the last order handled by integrating a step function. Summing all these differences telescopes to the value obtained by setting all selected variables to zero. Thus it suffices to multiply by the corresponding partial sum bounds and apply (3) to the unselected variables.

The appendix selects parts in increasing order of $j$ within each class, stopping when the quota is reached or no eligible parts remain. For a single class take at most $p$ parts. For pairs only the second class is eligible when $o=2$, and only the first when $o=3$. In either case the eligible class receives the full quota of $p$. When $o=6$ the first class receives $\lfloor p/2\rfloor$ and the second the remaining quota. Multiplying the number of roots by the two terms in the difference gives coefficients $2,4,4$ for the three orders, respectively.

### Extending a finite comparison to the entire tail

We take the leading term $(K,L)$ once and deduct the worst negative contribution of every other level $0\le a\le K,0\le b\le L$ once. The leading term may be shifted only within the allowed range, whereas the indices of the other levels may be chosen independently from $[0,n]$.

- Retain the contribution of the root $1$ only in the leading term. For each pair of partitions in this term use (4) and $\mathcal I_5$, adding the first positive term to $G(x)$ and the deductions to $H(x)$.
- For partitions throughout the rectangle, first bound the terms of $R$ by (3) and then estimate the other five roots as above. Add all these bounds to $H(x)$. They are nondecreasing in $n$. On the levels for which we make deductions, the contribution of the root $1$ is already nonnegative.
- Retain the weight $1/(z_\lambda z_\mu)$ in every sum, with a factor of $1$ for an empty partition. To clear denominators the program multiplies both $G,H$ by $`K!L!\,300000^{K+L}`$. The formulas below use the unscaled quantities.

Without shifts the desired difference is at least $(G-H)/W$. For a single class with a shift of up to $800$ toward smaller indices, replacing $G$ by $0.79G$ still gives a lower bound for $n\ge240^2$. Indeed all positive terms have degree at most $15$ in $n$, and $(1-800/240^2)^{15}\ge0.79$. For paired classes a shift of up to $450$ is handled in the same way for $n\ge200^2$, now using $(1-450/200^2)^{20}\ge0.79$.

For the parameters below the appendix checks that expanding $cG-H-Wa x^{20}$ at $x=X_0$ as a polynomial in $x-X_0$ gives only nonnegative coefficients. Here $a n^{10}$ is the required lower bound.

| Type | $X_0$ | $a$ without shifts, $c=1$ | $a$ with shifts allowed, $c=0.79$ |
|---|---:|---:|---:|
| Single class | 240 | $2/10^{26}$ | $60/10^{28}$ |
| Paired classes | 200 | $60/10^{21}$ | $200/10^{21}$ |

The analytic estimates agree for $r=1,5$, and likewise for $r=2,4$, since the constants and divisibility conditions agree. The stronger numerical bound in the shifted column for pairs absorbs the negative contributions of the shifted lower levels from a larger starting index. For $n<X_0^2$ we compute the finitely many levels in the rectangle directly. In the single-class congruence comparison we deduct only the congruent levels. For pairs we check from $8000$ without shifts and from $13000$ with shifts, connecting the bounds in each case to the tails needed in Section 2. We then check the worst loss over the entire preceding range starting at zero. This gives an explicit starting point for every bound used.

## 5. Reproduction instructions and program

Use Python 3.10 or later and NumPy with assertions enabled. The program should print `OK 2` followed by `OK 4`. The analytic range uses integer and rational arithmetic. For $\beta_j$ we round outward using $3.14<\pi<22/7$ and integer square roots. For the gamma function at half-integers we use $1.772<\sqrt\pi<1.773$. We round positive terms down and errors up, including all integer partition weights before summation.

To reduce the finite computation we use
```math
 S_{p,k}=\sum_{j=0}^k q^{pj}S_{p+6,j}.
```
First determine the number of positive parts, then decrease the original index of each positive part by one, using $g_p(i+1)=p+g_{p+6}(i)$. In computing $fS_{p,k}$, if the current level is needed only through degree $N-hk$, the lower level $j$ is needed only through degree $N-(h+p)j$. Further slots can only add zeros, so we reuse the last row. The program implements this recurrence in `grow` and `chain`.

We use signed $64$-bit integers only when minimizing over all slot counts for a single class with $n<3500$ or a pair with $n<2300$. First compute the undifferenced series with no slot restriction using arbitrary-precision integers and check that the maximum coefficient is less than $2^{63}$. Each intermediate sum in the recurrence is the difference of the cardinalities of two subsets of partitions. If the inner level represents parts whose indices have all been decreased, restoring those indices still gives an original degree within the truncation limit. Thus the same bound controls all intermediate sums. In the actual computation each new row is the old row plus one complete additional branch, so there is no partial double counting.

~~~python
from collections import deque
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from math import isqrt, prod, comb, factorial
from operator import add
from itertools import accumulate

def geom(f,w):
    for i in range(w,len(f)):f[i]+=f[i-w]
def base(M):
    f=[1,-1]+[0]*(M-1)
    for j in range(1,8):geom(f,3*j*(j+1))
    return f

def grow(f,p,R,h=0):
    M=len(f)-1
    if h+p>M:return [f]
    prev=grow(f,p+6,R,h+p)
    rows=[f]
    for k in range(1,min(R,M//(h+p))+1):
        d=p*k
        a=rows[-1][:M+1-h*k]
        a[d:]=map(add,a[d:],prev[min(k,len(prev)-1)])
        rows.append(a)
    return rows

def loss(H):
    B=[0]*len(H[0])
    for f in H[:-1]:B=list(map(add,B,accumulate((max(0,-v) for v in f),max)))
    return [x-y for x,y in zip(H[-1],B)]

from collections import deque
def slide(f,d):
    q=deque()
    for i,x in enumerate(f):
        while q and q[0]<i-d:q.popleft()
        while q and f[q[-1]]>=x:q.pop()
        q.append(i)
        yield min(f[q[0]],0) if i<d else f[q[0]]

def envelope(Z,r):
    R=len(Z)-1
    N=len(Z[0])-1
    f=[sum(t) for t in zip(*Z)]
    W=[]
    b=1
    while (w:=b*(3*b+r-3))<=N:
        y=Z[R].copy()
        for j in range(1,min(R,N//w)+1):
            d=j*w
            y[d:]=map(add,y[d:],Z[R-j])
        y=list(accumulate([0]+y,min))[1:]
        for n in range(w,N+1):f[n]+=y[n-w]
        W.append(w)
        b+=1
    B=[[0]*w for w in W]
    for n in range(N+1):
        for i,w in enumerate(W):f[n]+=B[i][n%w]
        f[n]=-((-f[n])//(R+1))
        if f[n]<0:
            for i,w in enumerate(W):B[i][n%w]+=f[n]
    return f

W=prod(3*j*(j+1) for j in range(1,8))
M=300000
def Wcheck():
    a=[1]+[0]*(7*2520-1)
    for j in range(1,8):geom(a,3*j*(j+1))
    for i in range(0,2520,6):
        u=list(range(i,len(a),2520))
        y=[Q(W*a[t])-6*sum(Q(c*t**p,factorial(p)) for p,c in lead) for t in u]
        for p,B in reversed(remain):
            c=sum((-1)**(p-j)*comb(p,j)*y[j] for j in range(p+1))/2520**p
            assert abs(c)<=B
            y=[b-c*t**p/factorial(p) for b,t in zip(y,u)]
        assert not any(y)

lead=[(2,95000000),(3,2063880),(4,29358),(5,252),(6,1)]
remain=[(0,800000000000),(1,20300000000),(2,35000000),(3,120960)]
@lru_cache(None)
def parts(n,m=1):
    if n==0:return [((),1)]
    return [((j,)+a,k*j*(1+a.count(j))) for j in range(m,n+1)
            for a,k in parts(n-j,j)]
def beta(j,h):
    return (isqrt(22*M*M//(7*12*j))+1 if h else isqrt(314*M*M//(100*12*j)))
def mult(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def gm(p,h):
    if p%2==0:return Q(factorial(p//2-1))
    if p==1:return Q(1773 if h else 1772,1000)
    return Q(p-2,2)*gm(p-2,h)

@lru_cache(None)
def upper(K,r,d,o):
    y=[0]*(K+1)
    for i in range(K+1):
        for a,z in parts(i):
            k=d
            v=[1]
            s=factorial(K)//z
            for j in a:
                if k and (r*j)%o:
                    k-=1
                    if o==6 and (r*j)%2 and (r*j)%3:s*=2
                else:
                    v=mult(v,[M+M//3*abs(r-3),beta(j,1)])
            s*=M**(K-len(v)+1)
            for i0,x in enumerate(v):y[i0]+=s*x
    return y

def lower(K,r):
    a=[0]*(K+1)
    b=a.copy()
    for T,z in parts(K):
        c=factorial(K)//z*M**(K-len(T))
        a[len(T)]+=c*prod(beta(j,0) for j in T)
        if T:
            p=c*prod(beta(j,1) for j in T)
            b[len(T)-1]+=M//6*abs(3-r)*sum(p//beta(j,1) for j in T)
    return a,b

def ratio(K,L,r):
    a,b=lower(K,r)
    c,_=lower(L,3)
    g=[Q(0)]*(13+K+L)
    h=g.copy()
    for i,v in enumerate(mult(a,c)):g[10+i]+=Q(v)/gm(12+i,True)
    for i,v in enumerate(mult(b,c)):h[10+i]+=Q(v)/gm(12+i,False)
    u=mult(upper(K,r,0,1),upper(L,3,0,1))
    for p,w in remain:
        for i,v in enumerate(u):h[2*p+i]+=Q(v*w)/gm(2+2*p+i,False)
    for p,w in lead:
        for o,s in ((2,2),(3,4),(6,4)):
            d=p//2 if o==6 and L else p
            e=p-d if o==6 and L else p
            u=mult(upper(K,r,d,o),upper(L,3,e,o))
            for i,v in enumerate(u):h[2*p+i]+=Q(v*w*s)/gm(2+2*p+i,False)
    scale=W*factorial(K)*factorial(L)*M**(K+L)
    X=200 if L else 240
    assert Q(X*X-(450 if L else 800),X*X)**(20 if L else 15)>=Q(79,100)
    for c,tgt in ((1,Q(60,10**21) if L else Q(2,10**26)),
                  (Q(79,100),Q(200,10**21) if L else Q(60,10**28))):
        v=h.copy()
        v[20]+=scale*tgt
        for j in range(len(g)):
            assert sum((c*a-b)*comb(i,j)*X**i for i,(a,b) in enumerate(zip(g,v)))>=0

def chain(f,p,h=0):
    n=len(f)-1
    if h+p>n:return [f]
    prev=chain(f,p+6,h+p)
    cur=f.copy()
    out=[cur]
    for k in range(1,n//(h+p)+1):
        d=p*k
        cur=cur[:n+1-h*k].copy()
        cur[d:]+=prev[min(k,len(prev)-1)][:len(cur)-d]
        out.append(cur)
    return out

def signed(N,classes):
    f=list(accumulate(base(N)))
    for r in classes:
        i=1
        while (w:=i*(3*i+r-3))<=N:
            geom(f,w)
            i+=1
    assert max(f)<2**63
    return np.asarray(base(N),dtype=np.int64)

def bottom(r):
    n=2299
    A=chain(signed(n,(r,3)),r)
    lo=np.full(n+1,2**63-1,dtype=np.int64)
    for f in A[17:]:
        P=chain(f,9,3)
        u=f.copy()
        for j in range(1,n//3+1):
            d=3*j
            u[d:]+=P[min(j,len(P)-1)][:n+1-d]
            if j>=17:
                i=0 if j==17 else d
                np.minimum(lo[i:],u[i:],out=lo[i:])
    return lo.tolist()
def primlo(r):
    return np.minimum.reduce(chain(signed(3499,(r,)),r)[13:]).tolist()
def stat(f):
    return min(f),sum(-v for v in f if v<0),max([-1]+[i for i,x in enumerate(f) if x<0])

def rectangle(r):
    n=40000
    P=[[0]*n for _ in range(20)]
    target={(11,i) for i in range(17,20)}|{(i,11) for i in range(17,20)}
    for a,F in enumerate(grow(base(n-1),r,19)):
        row=[0]*n
        for b,H in enumerate(grow(F,3,19 if a<=11 else 11)):
            v=list(accumulate((max(0,-x) for x in H),max))
            row=list(map(add,row,v))
            P[b]=list(map(add,P[b],row))
            if (a,b) in target:
                h=[x-y+z for x,y,z in zip(H,P[b],v)]
                assert all(h[t]*10**21>=60*t**10 for t in range(8000,n))
                assert min(h)>=-12000000000000000
                d=300 if a==11 else 450
                u=[x-y+z for x,y,z in zip(slide(H,d),P[b],v)]
                assert min(u)>=-1200000000000000000
                assert all(u[t]*10**21>=200*t**10 for t in range(13000,n))

def primitive(r):
    H=grow(base(57599),r,19)
    for k in range(13,20):
        C=loss(H[:k+1])
        U=loss(H[k%6:k+1:6])
        for n in range(2000,len(C)):
            assert C[n]*10**26*(1 if r==1 else 2)>=(2 if r==1 else 1)*n**10
            assert U[n]*10**26>=n**10
        if r==1:
            u=loss(H[k%6:k:6]+[list(slide(H[k],800))])
            assert all(u[t]*10**28>=60*t**10 for t in range(4000,len(u)))
        if k==13:
            assert min(C)>=-5400000
            assert all((C[n]-5600000*(isqrt(n)+1))*10**27>=14*n**10
                       for n in range(3500,len(C)))
    z=primlo(r)
    assert stat(z)==((-9,167,211) if r==1 else (-3088,142660,745))
    assert all(z[n]*10**27>=n**10 and z[n]*2*10**13>=n**6
               for n in range(1000,3500))


def tables(f,s,lo,hi,d):
    H=grow(f,s,hi)
    B=[0]*len(f)
    for k,j in enumerate(H):
        if k>=lo:yield [x-y for x,y in zip(slide(j,d) if d else j,B)]
        if k<hi:B=list(map(add,B,accumulate((max(0,-v) for v in j),max)))
def source(r,s,R,B=8000,d=0):
    return list(zip(*(list(tables(f,s,17,19,d)) for f in grow(base(B-1),r,R))))

def checkZ(r,s,R):
    for j,Z in enumerate(source(r,s,R),17):
        f=envelope(Z,r)
        y=list(map(min,zip(*Z[11:],f)))
        z=list(map(min,zip(*Z[17:],f)))
        assert sum(-t for t in y if t<0)<=1100000000000000
        assert all(z[n]*10**21>=3*n**10 for n in range(2000,8000))
        a,b,c=stat(z)
        if s==3:
            assert a>=-6300000000000 and b<=1100000000000000 and c<=1831
        else:
            assert a>=-5200000000 and b<=520000000000 and c<=1153
        if j==17 and s==3:
            for g in (*Z[17:],f):
                loss0=max(0,-min(g))+43000000
                assert all((g[n]-(isqrt(n//3)+1)*loss0)*5*10**21>=18*n**10
                           for n in range(2300,8000))

def check_move(r,s,R):
    d=300 if s==3 else 450
    for Z in source(r,s,R,13000,d):
        f=envelope(Z,r)
        y=list(map(min,zip(*Z[11:],f)))
        z=list(map(min,zip(*Z[17:],f)))
        assert sum(-t for t in y if t<0)<=120000000000000000000
        assert all(z[n]*10**24>=8000*n**10 for n in range(4000,13000))

def check_all():
    assert 104*13000**10>=121200000000000000000*(isqrt(13000)+1)*10**21
    Wcheck()
    for k in range(13,20):ratio(k,0,1)
    for k in range(17,20):
        ratio(11,k,2)
        ratio(k,11,2)
    for r in (1,5):primitive(r)
    for r in (2,4):
        rectangle(r)
        checkZ(r,3,148 if r==2 else 94)
        checkZ(3,r,95)
        check_move(r,3,200 if r==2 else 130)
        check_move(3,r,110 if r==2 else 130)
        z=bottom(r)
        assert stat(z)==((-684596,20044988,541) if r==2 else (-1434616,42705846,637))
        assert all(z[n]*5*10**21>=n**10 for n in range(800,2300))
        print('OK',r,flush=True)
check_all()
~~~
