# Changes in the count on the $1/\sqrt2$ lattice for a fixed number of odd numerators

The [total lattice count](root-2-last-drop.md) can decrease only in the even column at $h\le122$. Here we separate levels by the number of odd numerators. A single level can decrease at larger indices, even infinitely often.

Suppose $g(M)=p/\sqrt2$ and count only exact optimizers on the $1/\sqrt2$ lattice. The number $r$ of odd numerators necessarily satisfies $r\equiv p\pmod2$. Put $h=\lfloor(p-1)^2/4\rfloor-M$. Subtract the baseline deficit of this level from $h$ and write
```math
n=h-\lfloor (r-1)^2/4\rfloor .
```

By the [numerator decomposition and remaining-sum lemma](injections-and-step-sizes.md), the count at this level is
```math
F_r(n)=[q^n]S_r(q)\prod_{t\ge1}(1-q^{t(t+1)})^{-1},
\qquad S_r(q)=\sum_{0\le b_1\le\cdots\le b_r}q^{\sum b_i^2}.
```
Set negative-index coefficients to zero, with $F_r(0)=1$. The following results hold for all indices of the generating function. For actual targets compare only terms on the same plateau. The [two solutions outside the lattice](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) are possible only when $4\mid p$ and are excluded from the table.

## All decreases and equalities

The table uses $n$ for the endpoint of a step from $n-1$ to $n$, with $n\ge1$. **Every step strictly increases the count except for the listed decreases and equalities.** In each row “other odd indices” excludes the equality positions in that row.

| Odd numerators $r$ | Decreases | Equalities |
|---:|---|---|
| 0 | All odd indices | None |
| 1 | Other odd indices | 1, 2, 3, 9, 15 |
| 2 | Other odd indices | 1 |
| 3 | Other odd indices | 1, 3, 5, 9, 11, 17 |
| 4 | Other odd indices | 1, 3, 9 |
| 5 | The 28 positions below | 1, 3, 5, 7, 9, 11, 15, 17 |
| 6 | Other odd indices through 807 except 787, 793, 799, 805, giving 394 positions | 1, 3, 5, 9, 11, 17 |
| 7 | None | 1, 3, 5, 7, 11, 23 |
| 8 | 23, a decrease of one | 1, 3, 5, 7, 9, 11, 15, 17, 21, 27, 35 |
| 10 | None | 1, 3, 5, 7, 11 |
| 9 or at least 11 | None | 1, 3, 5, 7 |

For $r=5$ the decreases occur precisely at
```math
\{21,23,27,29,33,35,39,41,45,47,51,53,57,59,63,65\}
\ \cup\ \{71,77,83,\ldots,137\},
```
The second set has step 6.

**Example.** For $r=6$ the baseline deficit is 6. The last decrease ending at $n=807$ in the table corresponds to $h=812\to813$ after combining levels. This level drops from 88,118,400,675 to 88,118,240,170. Summing all even levels already gives a strict increase at this step. Each level's index must be shifted before summation,
```math
 B_\varepsilon(h)=\sum_{\substack{r\ge0\\ r\equiv\varepsilon\pmod2}}
 F_r\!\left(h-\lfloor(r-1)^2/4\rfloor\right).
```
These results apply to the lattice counting sequence. For a comparison of adjacent targets on an actual plateau, both targets corresponding to $h=812,813$ must also belong to that plateau.

**Only levels 3 and 5 need to be combined for the odd column.** Retaining only solutions with $r=3,5$, the step from $h$ to $h+1$ gives equality only at $h=1$ and strict increase elsewhere. Restoring $r=1$ gives equality only at $h=1,4$. Both statements allow any subset or all of the levels $r=7,9,11,\ldots$ to be added. Thus even imposing any odd upper bound $R\ge5$ on the number of odd numerators leaves the rule for adjacent terms in the combined count unchanged.

## 1. Retaining the first seven even-numerator parts

For $r\ge9$ the result follows from the Newton recurrence in the [one-step difference theorem for the total lattice count](root-2-last-drop.md). For $r=0$ all weights are even, giving the result directly. We treat $1\le r\le8$ using the notation of that proof, $d_t=t(t+1)$, $W=\prod_{t=1}^7d_t$, $E=\prod_{t=1}^7(1-q^{d_t})^{-1}$ and $D_r=(1-q)ES_r$.

We first prove that for $n\ge25600$,
```math
\begin{cases}
(-1)^n[q^n]D_r>0,&1\le r\le4,\\[0pt]
[q^n]D_r>2\cdot10^9,&5\le r\le8.
\end{cases} \tag{1}
```

To make the constants directly reproducible we give the bounds used. Put $f_j(x)=(x_+)^j/j!$ and $P=f_6+84f_5+3262f_4$ with coefficients denoted by $c_j$. By the periodic polynomial estimate for $E$ in the proof of the total count theorem,
```math
W[q^u]\,(1-q)E
=P(u)-P(u-1)+(-1)^u(P(u)+P(u-1))+R(u),
\qquad |R(u)|\le320000f_3(u+40).
```
Take $R(u)=0$ for $u<0$.

For a cycle type $\lambda=(l_1,\ldots,l_s)\vdash r$ put $z_\lambda=\prod_j j^{m_j}m_j!$, where $m_j$ is the multiplicity of $j$. By the cycle type formula in the proof of the total count theorem, to compute $W[q^n]D_r$ take $u=n-\sum l_i b_i^2$ in the preceding expression, sum over all $b_i\ge0$ and then sum with weights $1/z_\lambda$. Write $\langle\cdot\rangle_r$ for this weighted sum over cycle types.

Put
```math
I_j(L;x)=\frac{x^{j+|L|/2}}{\Gamma(1+j+|L|/2)}
\prod_{l\in L}\frac{\sqrt\pi}{2\sqrt l},
\qquad U_j(L;x)=\sum_{J\subseteq L}I_j(J;x).
```
Distinguish indices by position. Integration over the positive orthant places $\sum_{\mathbf b\ge0} f_j(x-\sum l_i b_i^2)$ between $I_j(L;x)$ and $U_j(L;x)$. For the lower bound integrate in every coordinate. For the upper bound choose the zero term or the integral in each coordinate.

The smooth contribution from $P(u)-P(u-1)$ sums to a value between $L_r$ and $B_r$. The total absolute remainder is at most $C_r$, where
```math
\begin{aligned}
L_r&=I_5(1^r;n-1)/r!,\\[0pt]
B_r&=\left\langle\sum_{j=4}^6 c_j U_{j-1}(\lambda;n)\right\rangle_r,\\[0pt]
C_r&=320000\langle U_3(\lambda;n+40)\rangle_r .
\end{aligned}
```
The lower bound retains only the identity permutation and the leading term, using $f_6(u)-f_6(u-1)\ge f_5(u-1)$.

After factoring $(-1)^n$ out of the alternating term, each odd cycle contributes a sign $(-1)^{b_i}$. On $f_j$ we can successively eliminate at most $j$ odd cycles. The absolute result is bounded by the sum with all these variables set to zero. If every odd cycle can be eliminated, the result is also nonnegative. Indeed, for a nonnegative increasing function the alternating sum lies between zero and the first term. To eliminate another variable, differentiate in the argument and apply the same reasoning to the power one degree lower. This shows that the summed function remains increasing. In the last step use $f_0(x)=[x>0]$. The derivative identity need hold only almost everywhere.

Remove as many of the shortest odd cycles of $\lambda$ as possible up to $j$, denoting the resulting sequence by $\lambda_j$. The absolute value of the alternating term is at most
```math
A_r=2\left\langle\sum_{j=4}^6 c_j U_j(\lambda_j;n)\right\rangle_r .
```

## 2. Why signs alternate in the first four levels

When $r\le4$ each component of the alternating term is nonnegative after extracting $(-1)^n$. Keeping only $\lambda=(2^a,1^e)$, where $a=\lfloor r/2\rfloor$ and $e=r\bmod2$, and using only $f_6$ gives a sufficient lower bound.

To handle $e=1$ we first prove that for $x\ge0$,
```math
\sum_{b\ge0}(-1)^b f_6(x-b^2)
\ge \tfrac12 f_6(x)-2x^{11/2}/720. \tag{2}
```
Set $g(y)=12y(x-y^2)_+^5/720$. The left side sums the integrals of $g$ over $[0,1],[2,3],\ldots$, while the integral over all intervals is $f_6(x)$. Twice the left side minus the full integral equals the integral of $g$ times a unit step function alternating between $+1,-1$. Its primitive starting at 0 stays between 0 and 1. Since $g$ first increases and then decreases, integration by parts bounds the difference below by $-\max g$. The maximum occurs at $y=\sqrt{x/11}$, so $\max g\le4x^{11/2}/720$.

Apply (2) separately to $u,u-1$. For the remaining $a$ variables use the integral lower bound. For the error it suffices to multiply by the number of possible values. Thus after extracting $(-1)^n$ the alternating term is at least
```math
T_r=\frac{(2-e)I_6(2^a;n-1)-4e\, n^{11/2}(1+\sqrt{n/2})^a/720}{2^a a!}.
```
Here $1^r,2^a$ denote respectively $r$ copies of 1 and $a$ copies of 2.

**Checking the constants.** All entries below are rounded upward. Let $T_r^+$ retain only the positive terms in the formula for $T_r$, and put $T_r^-=T_r^+-T_r$.

| Upper bound for the ratio at $n=25600$ | $r=1$ | $r=2$ | $r=3$ | $r=4$ |
|---|---:|---:|---:|---:|
| $C_r/L_r$ | 0.013 | 0.016 | 0.020 | 0.024 |
| $(B_r+C_r)/T_r$ | 0.015 | 0.012 | 0.456 | 0.319 |

| Upper bound for the ratio at $n=25600$ | $r=5$ | $r=6$ | $r=7$ | $r=8$ |
|---|---:|---:|---:|---:|
| $(A_r+C_r)/L_r$ | 0.472 | 0.405 | 0.101 | 0.108 |

Sum directly using the formulas above or run the rational interval program at the end. Divide each term by the power of $(n-1)$ in the lower bound. The powers of $n$ or $n+40$ in the numerator never exceed the denominator exponent, so the bounds persist for larger $n$. In the row involving $T_r$, first divide the numerator and $T_r^-$ by $T_r^+$. Both ratios are nonincreasing and $T_r>0$.

Hence for $r\le4$ the even positions are positive by $L_r>C_r$, and the odd positions are negative by $T_r>B_r+C_r$. For $5\le r\le8$ we have $W[q^n]D_r\ge L_r-A_r-C_r>L_r/2$. Substituting $n=25600$ already gives $L_r/(2W)>2\cdot10^9$. This proves (1).

## 3. Restoring all large parts

Use the integer recurrence at the end to check $0\le n<25600$.

- For $1\le r\le4$ we have $(-1)^n[q^n]D_r\ge0$ with the zeros in the opening table. All restored parts have even weights at least 72, so contributions of the same sign add and all zeros persist.
- For $5\le r\le8$ the respective minima of $[q^n]D_r$ on $1600\le n<25600$ are $2291404616,3520936421,29525152560,61334939187$. Thus by (1) all four rows exceed $2\cdot10^9$ for $n\ge1600$.
- For $0\le n<1600$ start with $D_r$ and restore the geometric factors for $t=8,9,\ldots,39$ in turn. The respective minimum coefficients over all stages, including the initial ones, are $-38,-7427409,0,-1$. The opening table gives the final signs.

Specifically, let $X_t(n)$ denote the coefficient after restoring through $t$. Then
```math
X_t(n)=X_{t-1}(n)+X_t(n-d_t).
```
Induct on $n$ to prove strict positivity at all stages for $n\ge1600$. If $n-d_t\ge1600$, the increment is positive. A negative increment is possible only for $0\le n-d_t<1600$ and costs at most $8\cdot10^6$. Any 1600 consecutive integers contain at most 40 values $d_t$ since $d_{t+40}-d_t>1600$. The total loss is at most $3.2\cdot10^8$, far below the initial lower bound. Positivity therefore persists after restoring all factors.

## 4. Why combining levels 3 and 5 suffices

Let $m$ denote the final deficit after combining levels, so $m=h+1$. Continue to use $n$ for each level's own remaining deficit. For now use only the first seven even-numerator parts. Set $D_r(i)=[q^i]D_r(q)$. The increments for the two combinations are exactly
```math
D_5(m-4)+D_3(m-1)+\delta D_1(m),\qquad \delta=0,1.
```
For $m\ge25600$ apply the bounds of Section 1, using $m$ to bound all errors and absolute alternating terms uniformly from above. For the smooth term retain only the identity permutation at level five. The increment multiplied by $W$ is at least
```math
\frac{I_5(1^5;m-5)}{5!}-\sum_{r\in\{1,3,5\}}(A_r(m)+C_r(m)).
```
At $m=25600$ the total subtracted is less than $`53\%`$ of the positive term, as checked by the program below. No subtracted exponent exceeds $15/2$. The division used in Section 2 therefore preserves this ratio bound.

For $1\le m<25600$ the integer recurrence verifies that both expressions are nonnegative. The zeros are 2 for $\delta=0$ and 2, 5 for $\delta=1$. Both expressions are nonnegative at $m=0$ as well. Restoring the geometric factors for $t\ge8$ does not change the conclusion. For each odd $r\ge7$ the corresponding increment is nonnegative by the table, and this level first occurs for $m\ge9$. Adding any selection of these levels thus preserves the original zeros.

## 5. Rational verification program

The following program uses only the standard library of Python 3.9 or later. It bounds $\pi/4$ in the integral constants between $333/424$ and $355/452$ and rounds square roots outward using integer square roots. It checks all strict inequalities before computing the finite range. Each cycle length retains its own weight when bounding $U_j$. In the output `zeros` lists endpoints of equalities and `drops` lists endpoints of decreases. For $r=6$ the program instead lists under `omitted` the odd endpoints through 807 without a decrease, including both equalities and increases.

~~~python
from math import factorial as fac, isqrt, prod
from fractions import Fraction as F
from itertools import combinations
from functools import cache
from collections import Counter

N=25600
W=prod(t*(t+1) for t in range(1,8))
K=10**10
def rt(x,y=1,up=True):
    return F(isqrt(x*K*K//y)+int(up),K)

def I(j,L,x,up=False):
    a,e=divmod(len(L),2)
    k=j+a
    c=(F(355,452) if up else F(333,424))**a
    c*=F(2**k,prod(range(1,2*k+2,2))) if e else F(1,fac(k))
    return c*x**k*rt(x**e,prod(L),up)
@cache
def U(j,L,x=N):
    return sum(I(j,J,x,True) for i in range(len(L)+1) for J in combinations(L,i))
def parts(n,m=1):
    if n==0: yield ()
    for k in range(m,n+1):
        for a in parts(n-k,k): yield (k,)+a
def drop(a,p):
    out=[]
    for k in a:
        if k%2 and p: p-=1
        else: out.append(k)
    return tuple(out)

odd_error=F(0)
for r in range(1,9):
    L=I(5,(1,)*r,N-1)/fac(r)
    A=B=C=F(0)
    for m in parts(r):
        z=prod(m)*prod(fac(t) for t in Counter(m).values())
        C+=320000*U(3,m,N+40)/z
        for j,c in [(6,1),(5,84),(4,3262)]:
            B+=c*U(j-1,m)/z
            A+=2*c*U(j,drop(m,j))/z
    if r in (1,3,5): odd_error+=A+C
    if r<=4:
        a,e=divmod(r,2)
        T=((2-e)*I(6,(2,)*a,N-1)
           -F(4*e*160**11,720)*(1+rt(N,2))**a)/(2**a*fac(a))
        assert T>0 and 1000*C < [13,16,20,24][r-1]*L
        assert 1000*(B+C) < [15,12,456,319][r-1]*T
    else:
        assert 1000*(A+C) < [472,405,101,108][r-5]*L
        assert L>4*10**9*W

assert 100*odd_error < 53*I(5,(1,)*5,N-5)/fac(5)

D=[[1]+[0]*(N-1) for _ in range(9)]
for b in range(1,isqrt(N-1)+1):
    w=b*b
    for r in range(1,9):
        f,g=D[r],D[r-1]
        for i in range(w,N): f[i]+=g[i-w]
for r in range(1,9):
    f=D[r]
    for t in range(1,8):
        w=t*(t+1)
        for i in range(w,N): f[i]+=f[i-w]
    for i in range(N-1,0,-1): f[i]-=f[i-1]
    if r<=4:
        assert all((-1)**i*v>=0 for i,v in enumerate(f))
        print(r,'zeros',[i for i,v in enumerate(f) if not v])
        continue
    tail=min(f[1600:])
    assert tail>2*10**9
    f=f[:1600]
    low=min(f)
    for t in range(8,40):
        w=t*(t+1)
        for i in range(w,1600): f[i]+=f[i-w]
        low=min(low,min(f))
    assert low>=-8000000
    print(r,tail,low,'zeros',[i for i,v in enumerate(f) if not v])
    bad=[i for i,v in enumerate(f) if v<0]
    if r==6:
        assert len(bad)==394 and bad[-1]==807
        print('omitted',[i for i in range(1,808,2) if i not in bad])
    else: print('drops',bad)
    if r==8: assert f[23]==-1

for delta in (0,1):
    h=[(D[5][m-4] if m>=4 else 0)+(D[3][m-1] if m else 0)+delta*D[1][m]
       for m in range(N)]
    assert min(h)>=0
    assert [m for m in range(1,N) if h[m]==0]==[2]+[5]*delta
~~~
