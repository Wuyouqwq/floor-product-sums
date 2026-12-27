# The 52-family formula for the minimum sum and all optimizers at right endpoints of plateaus

Let $x$ be a nonnegative real vector of arbitrary finite dimension, with $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<k}\lfloor x_ix_k\rfloor$. Write $F(t)=\max_{T(x)\le t}\Phi(x)$ and $g(M)=\min_{\Phi(x)\ge M}T(x)$. Restricting the vectors to the [52 families of the unified formula](../../01-minimum-sum/minimum-sum-formula.md) gives $F_{52},g_{52}$, respectively, excluding the separate construction for $M=213$. A maximal interval of constancy of $g$ is called a plateau. Its right endpoint $M$ satisfies $g(M)<g(M+1)$. Ignore permutations and zero padding.

## Main theorem and five critical values

**Theorem.** For $M\ge381$ we have $g(M)=g_{52}(M)$. If $M$ is the right endpoint of a plateau, all optimizers are exact and the [equality table](classification-at-right-endpoints.md) lists them all.

The constructions in the table give $g(M)\le g_{52}(M)$. The reverse inequality requires ruling out feasible vectors of smaller sum. Completeness of the equality table requires ruling out unlisted optimizers of the same sum. Section 1 reduces both questions to the same necessary conditions. Sections 2 and 3 use weights on tight edges to show that any counterexample satisfying these conditions has $`T=T(x)<30\,000`$. Sections 4 and 5 estimate the remaining $T$ values interval by interval, giving the following results.

1. **For every $M\ge790$ we have $g(M)=g_{52}(M)$, and for every real $T\ge41$ we have $F(T)=F_{52}(T)$.** The first assertion also holds for all $M\ge381$ outside the table below.
2. If $M\ge381$ and $g(M)<g_{52}(M)$, then $M$ and $T=g(M)$ must lie in the ranges below. Interval endpoints have been rounded outward. The last column gives the 52-family upper bound, so a counterexample must also have $T$ strictly below the value in that column.
3. Suppose $M\ge381$ is a right endpoint and $g(M)=g_{52}(M)$ is known. **Except for $M=381,786$, all optimizers are given by the equality classification in the row attaining the minimum.** These two exceptions require a direct check for further solutions at $T(x)=g_{52}(M)$. A lower bound on the minimum sum alone does not determine the count.

| $M$ | Lower bound on $T$ | Upper bound on $T$ | $g_{52}(M)$ |
|---:|---:|---:|---|
| 381 | 28.78024 | 28.81584 | $15\sqrt2+17\sqrt5/5$ |
| 382 | 28.81676 | 28.86752 | $50/\sqrt3$ |
| 383 | 28.85323 | 28.86752 | $50/\sqrt3$ |
| 444 | 30.99291 | 31.00001 | $31$ |
| 535 | 33.92519 | 33.94113 | $24\sqrt2$ |
| 786 | 40.91449 | 40.95141 | $22\sqrt2+22\sqrt5/5$ |
| 787 | 40.92519 | 40.99188 | $71/\sqrt3$ |
| 788 | 40.95902 | 40.99188 | $71/\sqrt3$ |
| 789 | 40.97650 | 40.99188 | $71/\sqrt3$ |

The nine rows require only six lower bounds. For example, $g(382)\le g(383)\le50/\sqrt3$, so equality of the two extremes suffices. The same applies to $M=787,788,789$. The [proof for M = 381](uniqueness-at-213-and-381.md) and the [proof for the other five critical values](five-critical-values.md) complete these checks and establish uniqueness of the two mixed-radical optimizers. The solution at $M=381$ consists of 15 copies of $\sqrt2$, three of $\sqrt5$ and one $2/\sqrt5$. The solution at $M=786$ consists of 22 copies of $\sqrt2$, four of $\sqrt5$ and one $2/\sqrt5$.

### From the minimum sum to the optimizer count at a right endpoint

For a main entry $\sqrt d$, residue $r$, offset $e$ and increment $K$ in the [offset table](../../01-minimum-sum/minimum-sum-formula.md), let $b=dn+r$. The row gives
```math
t=(b+e)/\sqrt d,\qquad S=H_d(b)+K,\qquad H_d(b)=d\binom n2+rn .
```
Run through all rows, including the zero-offset ones. In each row take only the least nonnegative integer $n$ with $S\ge M$ and $t>28$, found by solving a quadratic inequality or by doubling and binary search. The smallest $t$ over the rows is $g_{52}(M)$. Here $n$ is the quotient on dividing the numerator by $d$. To find the actual number of main entries to add, first subtract the numerator used by the fixed remaining entries.

Why does $t>28$ suffice? The [verification for 1 ≤ M ≤ 381](real-interval-proof-through-381.md) gives $F(28)=\binom{28}2=378$. For $t>28$, in order of $d=1,2,3,5,6,7$, the largest sums of integer parts required after removing the main entries from the equality vectors are $8,18,9,30,37,22$, all at most $\lfloor28\sqrt d\rfloor$. Thus whenever the residue matches, the required multiplicities of the main entry are nonnegative. For $d=1$ we use the merged numerator. The two parities have the same sum and increment parameters, and the parity determines the choice when reconstructing the vector.

If $M$ is a right endpoint, count the vectors listed in the corresponding row of the [equality table](classification-at-right-endpoints.md). We must also rule out equal sums from different rows. For a given $d$, the condition $0\le e<1$ determines $b,e$ uniquely from the sum. For different $d$, single-radical sums are distinguished by their squarefree parts. Mixed radicals involving $\sqrt3,\sqrt6$ occur only for $d=3$. All other mixed radicals involve only $\sqrt2,\sqrt5$. In mixed radicals for $d=2$ the coefficient of $\sqrt5$ is at most 6, so for $t>28$ the coefficient of $\sqrt2$ exceeds 10. In mixed radicals for $d=5$ the latter can only be 3 or 4. Linear independence of distinct squarefree radicals over the rationals therefore distinguishes the sums from all rows. Successively refining rational intervals suffices for rigorous comparisons.

This gives all optimizers only at right endpoints. Exact optimizers at other targets on the same plateau cannot be read directly from the table.

## 1. Necessary conditions outside the equality classification

Let $T=g(M)$. To investigate $g(M)<g_{52}(M)$, choose a vector maximizing $\Phi=\Phi(x)$ subject to $T(x)\le T$ and remove zero entries. Even if $\Phi>M$, we must have $T(x)=T$ by the definition of $g(M)$. Hence $g(\Phi)=T$ and $\Phi=F(T)$. If $M$ is itself a right endpoint, every optimizer satisfies both identities and $\Phi=M$. We may therefore use both $\Phi=F(T)$ and $T>28$ below.

Write
```math
B_j=\sum_i\lfloor\sqrt j\,x_i\rfloor,\qquad E_j=\sqrt j\,T-B_j,\qquad
(\rho_1,\ldots,\rho_7)=(0.915,1,0.95,0.829,2/3,7/15,1/4).
```
**The main entry determines the unit of comparison.** For the same nonnegative real vector, successively take $`t_i=\sqrt j\,x_i`$. The symbols $d,B,E$ in the five local proofs correspond here to $j,B_j,E_j$. The original vector need not contain $\sqrt j$. Adding a coordinate $\sqrt j$ increases both $\Phi$ and $H_j(B_j)$ by the original $B_j$, leaving the increment $\Delta=\Phi-H_j(B_j)$ unchanged. Thus the minimum offset for a fixed residue can be used for any sufficiently large numerator in that class.

| Local result | Proven conditions | Checks when returning to the offset table |
|---|---|---|
| [Main entry 1 or 2](main-value-1-or-2.md) | $E_1<0.915$, or $E_4<0.829$ with odd $B_4$ | For $j=1$ a positive increment requires offset at least $13/\sqrt5-5>2/3$. Switching to main entry 2 reduces the sum. For $j=4$ put $p=(B_4-1)/2$. Then $H_4(B_4)=H_1(p)$ and the converted offset is $(1+E_4)/2$. |
| [Main entry √2](main-value-root-2.md) | $E_2<1$ | Use the lower bound for the parity of $B_2$. For even $B_2$ and required $\Delta\ge2$, the minimum offset corresponds to $\Delta=3$. |
| [Main entry √3](main-value-root-3.md) | $E_3<19/20$ | Use the result for fixed $B_3$ directly. The condition $T>28$ excludes the small-numerator exceptions. |
| [Main entry √5](main-value-root-5.md) | $E_5<2/3$ | Check $B_5\bmod5$ and add main entries to reach $B_5$. |
| [Main entry √6 or √7](main-value-root-6-or-root-7.md) | $E_6<7/15$ or $E_7<1/4$ | Even at zero offset we need the largest increment attainable for that residue. |

Whenever a row applies, the table contains a vector $y$ with $T(y)\le T$ and $\Phi(y)\ge\Phi$. If $\Delta\le0$, the zero-offset row with the same numerator suffices. But $T(y)<T$ contradicts $g(\Phi)=T$, and $\Phi(y)>\Phi$ contradicts $\Phi=F(T)$. Thus the original optimizer must attain equality at the corresponding minimum offset. This determines the minimum sum. Recovering the original vector additionally requires the successive reverse splits in the [row-by-row equality checks](classification-at-right-endpoints.md).

Hence any solution outside the classification, apart from the case of even $B_4$ and $E_4<0.829$ excluded separately below, must satisfy
```math
E_j\ge\rho_j\qquad (1\le j\le7). \tag{1}
```

## 2. Raising the reference value in the tight-edge estimate to 3

Write $D=T^2-2\Phi$ and $u_+=\max(u,0)$. This section needs only the tight-edge weights of an optimizer, without assuming $\Phi=F(T)$. Its results will therefore also apply to smaller targets within a plateau. If $R\le3$ and
```math
R\sqrt j-j\le2E_j\qquad(1\le j\le8),
```
then
```math
G_R=RT-D\le 15.1+31(R-\sqrt8)_+. \tag{2}
```

To prove (2) allocate the loss to [edges with integer products](../../../00-problem-and-methods.md). The nonnegative weight condition for optimality assigns $\lambda_{ik}\ge0$ to tight edges whose products are positive integers, with incident weights summing to $x_i$ at each vertex. Call a tight edge type I if both endpoint squares are integers and type II otherwise. Denote the weights incident to vertex $i$ from the two types by $p_i,b_i$, so $p_i+b_i=x_i$. Set $`K_{ik}=\{x_i x_k\}/(x_i x_k)`$ with zero diagonal. Then
```math
D=\sum_i x_i^2+\sum_{i,k}x_i x_k K_{ik},\qquad
G_R=\sum_i x_i(R-x_i)-\sum_{i,k}x_i x_k K_{ik}.
```
Substitute the two parts of $x_i$. First collect the $b_i$ part of the linear terms and the $b_i b_k$ part of the quadratic terms, reserving the cross terms for the type I estimate. Write
```math
G_B=\sum_i b_i(R-x_i)-\sum_{i,k} b_i b_k K_{ik},\qquad G_P=G_R-G_B.
```

### Type II edges

Write $e=(a,b)$ using the values at its endpoints. Set $m=ab,\ c=(a+b)/2,\ w_e=\lambda_e/m$. Retain the edges satisfying
```math
\beta_e(3,0)\ge0,\qquad
\beta_e(R,d)=m(R-c)+\frac{1+d}{2m}\sum_{\substack{x\in\{a,b\}\\x^2\notin\mathbb Z}}x
```
and discard the other edges, since their linear contributions are nonpositive and we can omit their flooring losses. Retained edges have $m\le9$, since $\beta_e(3,0)\le3m-(m-1/m)\sqrt m$ is negative for $m\ge10$. Write $Z=\sum w_e$, summing only over the retained edges.

Expand $b_i b_k$ into products of edge weights. An ordered pair of edges $e=(a,b),f=(c',d')$ with labels $m=ab,n=c'd'$ contributes $w_e w_f$ times the sum of $K$ over the four endpoint pairings, multiplied by $mn$. Temporarily include the fractional parts on the diagonal. Unless all four cross products are integers, this coefficient is at least 1. Indeed $ac'$ and $bd'$, and likewise $ad'$ and $bc'$, form pairs of product $mn$. For a pair $u,v$ containing a noninteger we have
```math
mn\left(\frac{\{u\}}u+\frac{\{v\}}v\right)
=v\{u\}+u\{v\}\ge mn-\lfloor u\rfloor\lfloor v\rfloor\ge1.
```

Call two edges compatible when all four cross products are integers. Record the type of an edge as $\tau=(m,A)$, where $A$ is the smaller endpoint square and the other is $B=m^2/A$. For compatible edge types,
```math
A=uv/n,\quad A'=un/v,\qquad u\mid mn,\quad v\mid mn,\quad u\le v,\quad uv\le mn.
```
This follows by taking $u$ as the product of the smaller endpoints and $v$ as the product of the smaller endpoint of the first edge with the larger endpoint of the second. The program below supplies positive weights $\theta_{\tau\nu}$ that become reciprocals on exchanging indices. Write $d_\tau=\sum_{\nu\sim\tau}\theta_{\tau\nu}$, taking zero in the absence of neighbors. The program verifies
```math
m^2(\{A\}/A+\{B\}/B)\ge1+d_\tau .
```
Define $W_\tau=\sum_{e\in\tau} w_e$. The baseline quadratic term is $Z^2$. Pairs of the same type add at least $\sum d_\tau W_\tau^2$, while compatible types leave a shortfall $2\sum_{\tau\sim\nu}W_\tau W_\nu$, summed over unordered pairs. Thus by $2uv\le\theta u^2+v^2/\theta$ the extra loss within each type compensates for the shortfall between compatible types, giving a lower bound $Z^2$ on the total loss with the diagonal temporarily included.

To restore the zero diagonal, whenever two edges share an endpoint with nonintegral square, discard the 1 just counted for this pair and, for identical types, also discard $d_\tau$. Deducting a pair at both endpoints only weakens the lower bound. At vertex $i$ take any collection $\mathcal A$ of incident edges. By Cauchy–Schwarz and $\sum_{e\in\mathcal A}\lambda_e\le x_i$,
```math
\left(\sum_{e\in\mathcal A} w_e\right)^2
\le x_i\sum_{e\in\mathcal A}\frac{\lambda_e}{m_e^2}.
```
Apply this to the entire collection and to each type separately. Thus each edge needs a deduction of at most $(1+d_\tau)x_i\lambda_e/m_e^2$ at such an endpoint, precisely compensated by the second term in $\beta_e$. Combining gives
```math
G_B\le2\sum_e w_e\beta_e(R,d_{\tau(e)})-Z^2.
```
The program bounds the coefficients at $R=\sqrt8,3$ by $3.87,4.5$, respectively. For edges without compatible partners use $mR-(m-1/m)\sqrt m$ directly. The retained edges and compensating weights are independent of $R$, so we may interpolate linearly between the two endpoints.

### Type I edges

Let $r_j=\sum_{x_i=\sqrt j}p_i/\sqrt j$, $`E_j^B=\sum (b_i/x_i)\{\sqrt j\,x_i\}`$ and $E_j^P=E_j-E_j^B$, and write $U_j=R\sqrt j-j-2E_j^B$. Then
```math
G_P=\sum_j r_j U_j-\sum_{j,k}r_jr_k\{\sqrt{jk}\}.
```
For $j\ge9$ we have $U_j\le0$. We can still use the cross losses involving these vertices. For $1\le j\le8$ set $A_j=3\sqrt j-j$. Let $Z_j$ be the sum of $w_e$ over retained edges whose two endpoint values both become integral on multiplication by $\sqrt j$. The same inequality for two numbers with integer product gives $E_j^B\ge(Z-Z_j)/\sqrt j$. Also $A_j\sqrt j/2\le2$, so
```math
(U_j)_+\le A_j(1-(Z-Z_j)/2)_+.
```
Group $1,\ldots,8$ by squarefree part. For $j,k$ in different groups, $Z_j+Z_k\le Z$. By the arithmetic–geometric mean inequality and the constant checks below,
```math
\frac{(U_j)_+(U_k)_+}{2\{\sqrt{jk}\}}
\le\frac{A_jA_k}{2\{\sqrt{jk}\}}(1-Z/4)_+^2
\le Q,\qquad Q=12(1-Z/4)_+^2 .
```
For each group define $`z_g=\sum_{j\in g}r_j(U_j)_+`$ and put $`S=\sum_g z_g`$. If $`Q>0`$, the preceding estimate gives $`G_P\le S-\sum_{g<h}z_g z_h/Q`$. On the other hand, for $1\le j\le8$ the hypothesis gives
```math
U_j\le2E_j^P=2\sum_{k\ge1}r_k\{\sqrt{jk}\}.
```
Fix one group. Charge to it the cross losses in both directions between its vertices with $U_j>0$ and all other vertices. Products within the group are integral, so no term is deducted twice and $G_P\le S-z_g$. This also shows that the hypothesis of (2) need only be checked at indices with $r_j>0$.

Hence $G_P\le Q$. To see this, let $u=\max z_g,\ v=S-u$. If $v\le Q$ the result follows immediately. If $v>Q$ and $u\ge v$ use $\sum_{g<h}z_gz_h\ge uv$. If $v>Q$ and $u<v$ use $\sum_{g<h} z_gz_h\ge Sv/2$. In the first case $u\ge v$ gives $G_P\le 2v-v^2/Q\le Q$. In the second case $G_P\le S(1-v/(2Q))$. For $v\ge2Q$ this is already nonpositive. For $Q<v<2Q$ use $S\le2v$ to get $G_P\le 2v-v^2/Q\le Q$ again. When $Q=0$ at most one group contributes positively, and the second upper bound applies directly.

### Combining the estimates

For $R=\sqrt8$ with coefficient bound $3.87$ the total is at most
```math
7.74Z-Z^2+12(1-Z/4)_+^2\le15.1.
```
On $0\le Z\le4$ the quadratic on the right has maximum $12+1.74^2$. Elsewhere complete the square directly. For $R=3$ with bound $4.5$ the same argument gives a total at most $4.5^2=20.25$. Interpolate for fixed $Z$ and use $20.25<15.1+31(3-\sqrt8)$ to obtain (2). When $R<\sqrt8$ use the type II coefficient bound at the smaller endpoint and the type I argument above.

## 3. Excluding two easily overlooked units

**Even $B_4$ with $E_4<0.829$.** Suppose none of the other units falls within the classification and take $R=\min(\sqrt8,2+E_4)$. Then (2) applies. Here $`\{T\}=E_4/2`$ and taking an integer number of ones gives
```math
G_R\ge (R-1-E_4)T>0.999 T>15.1,
```
a contradiction. This excludes the exception preceding (1).

**The cases $j=2,8$.** By (1), $R=\sqrt8$ satisfies the hypotheses of (2), so $G_{\sqrt8}\le15.1$. Take $`p=\lfloor\sqrt2\,T\rfloor`$ and write $`u=\{\sqrt2\,T\}`$. The elementary construction gives
```math
G_{\sqrt8}\ge\sqrt2(1-u)T+u+u^2/2\ge1.5 .
```
For $T\ge31$ we must have $u>0.65$, since otherwise the first term alone exceeds $15.1$. Since $E_2\ge1$ and $E_2-u$ is an integer, $E_2\ge1+u$. Also $\sqrt8=2\sqrt2$, so $`E_8\ge\{2u\}>0.3`$. Thus $\sqrt j+2E_j/\sqrt j>3$ for both $j=2,8$.

**Remaining units.** Let $`I=\{1,3,4,5,6,7\}`$. For $T\ge31$ take
```math
R=\min\left(3,\min_{j\in I}(\sqrt j+2E_j/\sqrt j)\right).
```
A direct check gives $\sqrt j+2\rho_j/\sqrt j>\sqrt8+1/2000$. Hence (2) yields
```math
\underbrace{\sqrt8\,T-T^2+2\Phi}_{G_{\sqrt8}}
+(T-31)(R-\sqrt8)\le15.1. \tag{3}
```
The left side is at least $1.5+(T-31)/2000$, so no unclassified solution is possible for $T\ge30000$. For $28<T<31$ we use only $G_{\sqrt8}\le15.1$.

## 4. Excluding the remaining values of $T$ interval by interval

On a closed interval $l\le T\le u$, integrality of $B_j$ and (1) give
```math
q_j=\lfloor\sqrt j\,u-\rho_j\rfloor\ge B_j,\qquad
\sqrt j+2E_j/\sqrt j\ge
\max\left(\sqrt j+2\rho_j/\sqrt j,\ 2l+\sqrt j-2q_j/\sqrt j\right).
```
Take the minimum of the right side over $I$ and cap it at 3. Call this $R_-$. Formula (3) and the estimate for $T<31$ give directly
```math
2\Phi\le15.1-\sqrt8\,l+u^2-(l-31)_+(R_--\sqrt8). \tag{4}
```
All intervals under consideration lie on the positive half-line. The function `upper` in the program below bounds $q_j$ upward and rounds all other terms in the direction that relaxes (4), giving an upper bound for $\Phi$ throughout the interval. The function `floor52` includes only constructions whose sums are guaranteed not to exceed the left endpoint $l$, giving a lower bound for $F_{52}(l)$. Incompatible bounds exclude the entire interval.

- When testing $g(M)<g_{52}(M)$, the target $M$ satisfies $F_{52}(l)+1\le M\le\Phi$. The program also requires $M\ge381$. Incompatible bounds exclude the entire interval. Otherwise bisect until the width is at most $10^{-5}$. The smallest enclosing intervals for each surviving $M$ give the nine rows of the opening table. No intervals survive in $41\le T\le63$.
- For $63\le T\le30000$ use $\Phi\ge F_{52}(l)$ instead, also excluding unclassified solutions with equal sums.
- If a right endpoint $M$ satisfies $g(M)=g_{52}(M)$, precisely one row gives $\Phi=M$ at coordinate sum $g(M)$. Indeed, the rows have distinct sums and $\Phi>M$ contradicts the right endpoint condition. For $28<T<63$ check the candidates $(b+e)/\sqrt j$ in the table individually, where $b<200$. Take $l$ strictly below the candidate, exclude cases with $F_{52}(l)\ge M$ and apply (4). Only $(j,b,K,M)=(2,40,1,381)$ and $(2,57,2,786)$ remain.

Thus apart from the listed exceptions every optimizer at a right endpoint meets the equality conditions of Section 1. If $T\ge41$ and $F(T)>F_{52}(T)$, choose a vector of least sum among those with $\Phi(x)=F(T)$. Then $\Phi(x)>F_{52}(41)\ge820$ and $g(\Phi(x))\le T<g_{52}(\Phi(x))$, contradicting the conclusion for $M\ge790$.

## 5. Verification code

The first block checks the constants in (2) and prints the vertex and undirected edge counts of the compatibility graph. It uses only the Python standard library.

~~~python
from fractions import Fraction as F
from math import isqrt
from collections import defaultdict

def lo(x):
    return F(isqrt(int(x*10**16)),10**8)

def hi(x):
    return lo(x)+F(1,10**8)

def bound(e,R,D=0):
    m,a=e
    b=m*m/a
    if a%1==b%1==0:
        return -100
    return (m*R-m*(lo(a)+lo(b))/2
            +(1+D)*sum(hi(x) for x in (a,b) if x%1)/(2*m))

def wt(e,f):
    if e==(3,F(3,2)):
        return {(4,F(8,3)):F(3,4),(4,F(2,3)):F(1,4)}.get(f,F(1,2))
    if e==(6,F(3,2)):
        return F(2)
    return F(1)

edges=defaultdict(set)
for m in range(1,10):
    for n in range(1,10):
        div=[u for u in range(1,m*n+1) if m*n%u==0]
        for u in div:
            for v in div:
                if u>v or u*v>m*n:
                    continue
                e,f=(m,F(u*v,n)),(n,F(u*n,v))
                if min(bound(e,3),bound(f,3))>=0:
                    assert e!=f
                    edges[e].add(f)
                    edges[f].add(e)
for e in edges:
    m,a=e
    b=m*m/a
    D=sum(wt(e,f)/wt(f,e) for f in edges[e])
    assert m*m*((a%1)/a+(b%1)/b)>=1+D
    assert bound(e,hi(8),D)<F(387,100)
    assert bound(e,3,D)<F(9,2)

assert 3<(1-F(1,100))*lo(10)
for m in range(1,10):
    r=(m-F(1,m))*lo(m)
    assert m*hi(8)-r<F(387,100)
    assert 3*m-r<=F(9,2)
for j in range(1,9):
    assert 3*j-j*lo(j)<=4
    for k in range(1,j):
        if isqrt(j*k)**2==j*k:
            continue
        assert (3*hi(j)-j)*(3*hi(k)-k)<24*(lo(j*k)-isqrt(j*k))
assert 12+F(174,100)**2<F(151,10)
assert F(81,4)<F(151,10)+31*(3-hi(8))
assert 31*F(35,100)*lo(2)>F(151,10)
assert lo(8)+F(6,10)/hi(8)>3
print(len(edges),sum(map(len,edges.values()))//2)
~~~

The output is `23 17`. The second block checks the candidate intervals and possible missing equality cases. The scale factor is $P$. Since $L_j=\lfloor P\sqrt j\rfloor$, the true square root lies between $L_j/P$ and $(L_j+1)/P$. The offset stored for each row is a scaled upper bound with error less than 100 integer units. Thus whenever the program finds the coordinate sum within the given bound, the corresponding vector is indeed feasible. When checking the remaining equality cases, subtracting 100 from the offset upper bound gives a strict lower bound.

~~~python
from math import isqrt

P = 420000000
L = [isqrt(j*P*P) for j in range(11)]
A = [0,915*P//1000,P,19*P//20,829*P//1000,2*P//3,7*P//15,P//4]
I = (1,3,4,5,6,7)
for j in I:
    assert L[j]+2*A[j]*P//(L[j]+1)>L[8]+1+P//2000

z = L[10]+1
v = L[2]+1
rows = {
  1: [[(0,0),(2*P//3,1),(5*P//6,2)]],
  2: [[(0,0),((17*z+4)//5-10*P,1),(6*z-18*P,3)],
      [(0,0),(5*z-15*P,1),((22*z+4)//5-13*P,2)]],
  3: [[(0,0),(P//2,1),(7*v-9*P,2)]]+2*[[(0,0),(P//2,1)]],
  5: [[(0,1),(P//2,2)],[(0,0),(P//4,1),(3*z-9*P,2)],
      [(0,0),(P//4,1),(P//2,2),(4*z-12*P,3)],
      [(0,0),(P//4,1),(P//2,2)],
      [(0,0),(P//4,1),(3*z-9*P,2),(4*z-12*P,3)]],
  6: [[(0,2)]]+5*[[(0,1),(2*P//5,2)]],
  7: [[(0,2)]]+6*[[(0,1)]]
}

def floor52(x):
    best=0
    for j,choices in rows.items():
        b,f=divmod(L[j]*x//P,P)
        n,r=divmod(b,j)
        value=j*n*(n-1)//2+n*r
        for e,k in choices[r]:
            if e<=f and value+k>best:
                best=value+k
    return best

def upper(x,y):
    r=3*P
    for j in I:
        q=((L[j]+1)*y-A[j]*P)//(P*P)
        e=max(L[j]+2*A[j]*P//(L[j]+1),
              2*x+L[j]+(-2*q*P*P)//L[j])
        r=min(r,e)
    c=151*P*P//10-L[8]*x+y*y-max(0,x-31*P)*(r-L[8]-1)
    return c//(2*P*P)

def check(left,right,gap):
    todo=[(left*P,right*P)]
    hit={}
    count=0
    while todo:
        x,y=todo.pop()
        count+=1
        low=max(381,floor52(x)+gap)
        high=upper(x,y)
        if low>high:
            continue
        if y-x<=P//100000:
            for M in range(low,high+1):
                a,b=hit.get(M,(x,y))
                hit[M]=(min(a,x),max(b,y))
            continue
        t=(x+y)//2
        todo.extend([(x,t),(t,y)])
    print(count,[(m,x*100000//P,-((-y)*100000//P))
                 for m,(x,y) in sorted(hit.items())])
    return set(hit)

assert check(28,41,1)=={381,382,383,444,535,786,787,788,789}
assert not check(41,63,1)
assert not check(63,30000,0)

same=[]
for j,choices in rows.items():
    for b in range(1,200):
        n,r=divmod(b,j)
        for e,k in choices[r]:
            score=j*n*(n-1)//2+n*r+k
            if score<381:
                continue
            x=(b*P+e-100)*P//(L[j]+1)
            y=(b*P+e)*P//L[j]+1
            if x>=63*P or floor52(x)>=score:
                continue
            if score<=upper(x,y):
                same.append((j,b,k,score))
print(same)
assert same==[(2,40,1,381),(2,57,2,786)]
~~~

The three checks visit 60,513, 213 and 183,505 interval nodes, respectively. The first output line scales the surviving interval endpoints by $10^5$. Neither of the other two checks leaves any interval. The last line gives the two equality cases requiring further checks. Keep all assertions enabled.


## Completing the proof by verifying the critical values

The integer and rational calculations above confine possible instances of $g(M)<g_{52}(M)$ to the nine targets at the beginning. Monotonicity and direct verification of six critical values then prove $g(M)=g_{52}(M)$ for $M\ge381$. Uniqueness has also been checked directly in both outstanding cases. Thus the [equality table](classification-at-right-endpoints.md) gives all optimizers at every right endpoint. Smaller targets are covered by the [real-variable verification for 1 ≤ M ≤ 381](real-interval-proof-through-381.md).

For targets other than right endpoints, $M<F(T)$. To adapt the preceding argument to such targets, compare instead with the maximum of $\Phi(x)$ subject to $T(x)<T$. See [From real solutions to integer partitions](reduction-to-integer-partitions.md).
