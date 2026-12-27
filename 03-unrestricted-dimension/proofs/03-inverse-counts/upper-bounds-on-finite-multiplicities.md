# An upper bound on the frequency of counts that occur finitely often

Let $N(M)$ count the exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. Conversely, for a positive integer $r$ write
```math
\mu(r)=\#\{M\ge1:N(M)=r\}.
```
**The frequency on a single plateau is at most 3.** Targets 13, 14 and 15 all have minimum sum 6 and each has one exact optimizer. The [step criterion on a plateau](../../02-counts-and-inverse-questions/largest-one-step-drop.md) proves that on any fixed plateau the same count occurs at most three times. Over all plateaus the count 1 occurs infinitely often, that is, $\mu(1)=\infty$. The count [55](../../../reader.html#inverse/55) occurs on three plateaus with minimum sums 31, 45 and 50 respectively and occurs exactly three times over all positive integer targets.

We count all plateaus together below. By the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md) first exclude the counts in the 24 stable columns that occur infinitely often. For the remaining $r$, **$\mu(r)\le3$ is still a conjecture**. The strongest current [global bound](a-double-logarithmic-bound.md) is $O(B^2\log(2B))$, where $B=1+\log\log(3r)$.

**Fixing the degree of the auxiliary polynomial first.** Section 1 reduces the problem to an additive equation for partition numbers. Using only fixed-order expansions and interpolation, Sections 2 and 3 first prove that for every $\epsilon>0$,
```math
\boxed{\quad\mu(r)<\infty\quad\Longrightarrow\quad
\mu(r)\ll_\epsilon (\log(2r))^\epsilon .\quad} \tag{1}
```
The implied constant here may depend on $\epsilon$. The subsequent proof allows the degree of the auxiliary polynomial to grow with $r$, requiring separate control of these constants. Readers interested only in checking the following finite-range results can go directly from Section 1 to Section 4. The computation does not use (1).

**Exact computation over a finite range.** Let $P(h)$ count unordered partitions of $h$ into triangular numbers $1,3,6,10,\ldots$. We restrict the count $r$ while the target $M$ still runs over all positive integers. Every count in the range
```math
1\le r\le P(2000)=27\,791\,955\,539\,139\,291
```
with $\mu(r)<\infty$ occurs at most three times. The only counts occurring exactly three times are the five listed below.

| $r$ | All targets satisfying $N(M)=r$ |
|---:|---|
| 29 | 158, 611, 684 |
| 55 | 445, 966, 1,199 |
| 94 | 1,739, 1,860, 2,048 |
| 337 | 3,036, 3,609, 4,324 |
| 874 | 5,194, 6,843, 7,080 |

In the same range, if $`r>99\,723`$ and $\mu(r)=2$ then necessarily $r=P(h)+5$, and the two targets have minimum sums $2h$ and $2h-2$ respectively. Section 4 also lists 31 counts occurring twice without this pairing. There are infinitely many counts like [97](counts-that-occur-twice.md) given precisely by this pair of minimum sums. The program explicitly skips these pairs.

## 1. Reduction to counting integer solutions of an additive equation

Use the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md). When the minimum sum is an integer $k\ge12$, write
```math
h=\binom k2-M,\qquad L=2h-k,\qquad
N(M)=P(h)+Q(L).
```
Here $P(h)$ counts partitions into positive triangular numbers. The correction $Q(L)$ is the number of half-integer solutions containing a nonintegral entry minus the number of purely integral partitions requiring a sum greater than $k$. See Section 1 of [Counts occurring exactly twice](counts-that-occur-twice.md). For $L<-1$ the correction vanishes, giving only counts that occur infinitely often. For $L\ge-1$ we have $Q(L)>0$. On the plateau $g(M)=k$, $h\le k-2$ and hence $L\le h-2$.

Apart from a bounded number of small targets, the only other possible sources of counts of finite multiplicity are plateaus with two additional exact optimizers off the lattice with denominator √2. They require $p=2h+8$, even $h\ge6$ and $r=A_{2,0}(h)+2$. This column increases strictly every two steps, so for a given $r$ it adds at most one occurrence. Each pair $(h,L)$ determines $k$ and $M$ uniquely. Thus to prove (1) it suffices to establish the same bound on the number of integer solutions of
```math
P(h)+Q(L)=r,\qquad h\ge0,\quad L\ge-1 \tag{2}
```
Here we have dropped $L\le h-2$ and the minimum-sum condition. To convert an integer solution to an actual target we must set $k=2h-L$ and $M=\binom k2-h$ and check $k\ge12$, $M\ge1$ and $g(M)=k$. Thus (2) gives an upper bound, while an exact count requires restoring these checks.

## 2. Grouping the smaller summand by size

Write $S_1=P,\ S_2=Q$. By the [expansion to arbitrary order of lattice counts](../04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) and (2) of [Counts occurring exactly twice](counts-that-occur-twice.md), for each fixed $D>0$ there are smooth functions $\Phi_i$ satisfying
```math
\log S_i(n)=\Phi_i(n)+O_D(n^{-D}),\qquad
\Phi_i(x)=c_i x^{1/3}+O_D(x^{2/9}),
```
where $c_1=2^{1/3}C,\ c_2=4^{1/3}C$ and $`C=3(\sqrt\pi\,\zeta(3/2)/4)^{2/3}`$. The smooth functions are finite sums of powers, logarithms and constants. Thus every fixed derivative of order $m$ of the smooth remainder on the right is $O_{D,m}(x^{2/9-m})$. We never differentiate the error in the discrete counts. In particular each column is eventually strictly increasing, so the multiplicity of each value is bounded by a uniform constant.

Take $T=(\log r)^2$ and let $r\to\infty$. When $S_i(n)$ lies between $r/T^2$ and $r$, uniformly we have
```math
n\sim c_i^{-3}T^{3/2},\qquad T\Phi_i'(n)\to a_i=c_i^3/3.
```
If the smaller summand in (2) is at most $r/T^2$, the other lies in $[r-r/T^2,r]$. Consecutive values of the latter are spaced by $\asymp r/T$, so at most one index is possible. Once this index is fixed, the number of choices for the smaller term has a uniform bound. This contributes only $O(1)$ solutions.

For the remaining solutions specify which term is smaller, temporarily denoting it by $S_i(n)$ and the other by $S_j(m)$. Divide the range into $O(\log T)$ intervals as follows,
```math
A/2 \lt S_i(n)/r\le A,\qquad A=2^{-l},\quad l\ge1,\qquad T^{-2}\le A\le1/2 .
```
Choose sufficiently large real solutions $u,v$ of
```math
\Phi_i(u)=\log r+\log A,\qquad \Phi_j(v)=\log r.
```
Set $x=(n-u)/T,\ y=(m-v)/(AT)$. We use a horizontal scale $T$ and a vertical scale $AT$ so that the limiting curve retains its curvature even for very small $A$.

### A family of curves on a common interval

Take a fixed interval $I=[-B,\delta]$, with $B$ sufficiently large and $\delta>0$ sufficiently small. For $x,y$ in fixed bounded ranges set
```math
U(x)=\Phi_i(u+Tx)-\Phi_i(u),\qquad
V(y)=\frac{\Phi_j(v+ATy)-\Phi_j(v)}A.
```
Then $U(x)\to a_i x,\ V(y)\to a_j y$ uniformly in $C^m$ for every fixed order. The limits of the first derivatives are given above. Each derivative of order two or higher is $O_m(T^{(1-m)/2})$ or smaller. Integration gives the functions themselves. By the interval conditions and monotonicity all relevant lattice points satisfy $x\in I$ and $|y|\le B'$ for a sufficiently large constant $B'$. Specifically, $U(x)$ lies in $[-\log 2-o(1),o(1)]$, while $\log(S_j(m)/r)/A$ is uniformly bounded. Taking $D$ sufficiently large absorbs the discrete error.

Let
```math
f_{r,A}(x)=V^{-1}\!\left(\frac{\log(1-Ae^{U(x)})}A\right),\qquad
f_A(x)=
\begin{cases}
\dfrac{\log(1-Ae^{a_i x})}{a_j A},&A>0,\\[4pt]
-e^{a_i x}/a_j,&A=0 .
\end{cases}
\tag{3}
```
Choose $\delta$ so that $Ae^{U(x)}<3/4$. Since $V'$ has a uniform positive lower bound, increasing $B'$ makes both functions defined on the whole of $I$. The expression in parentheses extends smoothly to $A=0$. Thus for every fixed order $m$,
```math
\sup_A\|f_{r,A}-f_A\|_{C^m(I)}\to0.
```
For any prescribed $K$, taking $D$ in the initial expansion sufficiently large also ensures that the lattice points of (2) satisfy
```math
|y-f_{r,A}(x)|=O_K(T^{-K}). \tag{4}
```
Indeed $n,m\asymp T^{3/2}$, and replacing both terms by smooth approximations and then taking logarithms amplifies the error by a factor of at most $O(A^{-1})=O(T^2)$. The final inverse function introduces only a constant factor.

## 3. A fixed upper bound on the number of integer points in a short interval

Fix a positive integer $b$ and take all monomials $x^p y^q$ of total degree at most $b$. Set
```math
s=(b+1)(b+2)/2,\quad U_*=\sum_{p+q\le b}(p+q)=b(b+1)(b+2)/3,\quad
V_*=s(s-1)/2 .
```

**Step 1. A low-degree polynomial cannot vanish to infinite order along the limiting curve.** For every $0\le A\le1/2$ and every nonzero real polynomial $F$, the function $F(x,f_A(x))$ cannot vanish identically on $I$. For $A=0$ extend the identity to the entire real line. As $x\to+\infty$ the polynomial coefficient of the largest exponential cannot be canceled by the other terms. For $A>0$ extend the identity to $`x<x_*=\log(1/A)/a_i`$ and approach $`x_*`$ from the left. Expand $F$ in powers of $y$ and divide out the highest common factor $`(x-x_*)^l`$ of the coefficient polynomials at $`x_*`$. At least one remaining coefficient is nonzero at $`x_*`$. Replacing each coefficient by its value at $`x_*`$ introduces an error of at most $`O_F((x_*-x)(1+|\log(x_*-x)|^b))=o(1)`$. Yet the result is a nonzero polynomial in $f_A(x)\to-\infty$ and cannot tend to zero.

Normalize $F$ to have maximum absolute coefficient 1 and restrict its degree to at most $b$. Real analyticity and compactness give constants $J,c>0$ depending only on $b$ and the two columns such that
```math
\max_{0\le l\le J}
\left|\frac{d^l}{dx^l} F(x,f_A(x))\right|\ge c \qquad (5)
```
for all $x\in I,\ A\in[0,1/2]$ and normalized $F$. Otherwise, as $J\to\infty$ we could take a convergent subsequence of parameters witnessing failure. The limiting nonzero polynomial would have all derivatives zero along the limiting curve at the limiting point, a contradiction. Now fix $K>\max(J+1,s)$ and choose the initial expansion order $D$. By uniform convergence of derivatives in (3), replacing $f_A$ by $f_{r,A}$ in (5) leaves a lower bound of at least $c/2$. Each derivative of fixed order also has a uniform upper bound.

**Step 2. The lattice points in a short interval lie on a low-degree algebraic curve.** Divide $I$ into subintervals of length at most
```math
\Delta=\eta T^{-U_*/V_*}
```
where $\eta>0$ is a sufficiently small fixed constant. Take any $s$ distinct lattice points in the same subinterval. Both indices tend to infinity and the counts are eventually strictly increasing, so their horizontal coordinates are distinct and separated by at least $1/T$. Form the integer determinant
```math
\mathcal D=\det(n_l^p m_l^q)_{l,(p,q)}.
```
Since $`n=u+Tx,\ m=v+ATy`$ and translation acts triangularly on the full set of monomials, we have
```math
|\mathcal D|=T^{U_*}A^{\sum q}|\det(x_l^p y_l^q)|.
```
Take successive Newton divided differences in each column of the matrix on the right, factoring out the Vandermonde product $\prod_{l<l'}(x_{l'}-x_l)$. By (4) and the spacing lower bound, these divided differences differ from the corresponding divided differences of $x^p f_{r,A}(x)^q$ by at most $O_b(T^{s-1-K})$. The latter are controlled by the derivative bounds. Thus
```math
|\mathcal D|\le C_b T^{U_*}\Delta^{V_*}=C_b\eta^{V_*}<1.
```
Hence every minor of order $s$ vanishes. There is therefore a real polynomial $F$ of degree at most $b$ with maximum absolute coefficient 1 that vanishes at all $(x_l,y_l)$ in this subinterval. If the subinterval has fewer than $s$ points we can include them directly in the fixed upper bound.

**Step 3. Only a bounded number of points in the subinterval can lie on the auxiliary curve.** If we have $J+1$ points, then by (4) the function $G(x)=F(x,f_{r,A}(x))$ is $O_b(T^{-K})$ at each of their horizontal coordinates. For $0\le l\le J$, take the divided difference at the first $l+1$ points. By the mean value theorem for divided differences, at some point of the interval $|G^{(l)}|=O_b(T^{l-K})$. For each $l$ moving this estimate to the first point costs only $O_b(\Delta)$, since derivatives through order $J+1$ are uniformly bounded. All these derivatives therefore tend to zero simultaneously at that first point, contradicting (5). Thus the number of points per subinterval is $O_b(1)$.

Considering the two possible orderings of the summands and combining the estimates on the $O(\log T)$ intervals in each case, we obtain an upper bound for the number of solutions of (2) of
```math
O_b\left(T^{8/(3(b+3))}\log T\right)
=O_b\left((\log r)^{16/(3(b+3))}\log\log r\right).
```
Taking a sufficiently large fixed $b$ gives (1). The constants have no effective numerical values here, so the maximum multiplicity in a small range still requires a separate check.

## 4. Largest counts with three occurrences or exceptional pairs in the verified range

Call the two terms with $L=0,2$ and the same $h$ a standard pair. Both give $P(h)+5$. At this stage we require only this relation between the parameters and do not yet require both candidates to be the corresponding minimum sums. By the [unique repeated value of the correction](../02-counts-on-a-plateau/the-only-repeated-correction.md), among integer plateau candidates with $L\ge-1$ this is the only possible coincidence at fixed $h$. A third occurrence must have another source.

**Three occurrences can arise in two ways.** For example, two of the three targets with count 874 form a standard pair,
```math
P(59)+Q(15)=793+81=869+5=P(60)+Q(0)=P(60)+Q(2).
```
whereas the count 337 comes from three different deficits,
```math
P(45)+Q(11)=295+42,\quad P(46)+Q(6)=320+17,\quad P(47)+Q(0)=332+5.
```
Both mechanisms occur for actual targets.

**Two occurrences can also come from entirely different deficits.** In the verified range the largest count with exactly two occurrences of this kind is
```math
P(150)+Q(83)=79\,312+20\,411=96\,222+3\,501=P(155)+Q(55).
```
The first corresponds to $M=23{,}286$ with $g(M)=217$, and the second to $M=32{,}230$ with $g(M)=255$. Thus the upper threshold 99,723 in the introduction cannot be reduced.

Among $r\le P(2000)$ there are 31 counts with $\mu(r)=2$ whose two occurrences do not form a standard pair. The complete list is
```math
\begin{gathered}
47,\ 80,\ 99,\ 115,\ 134,\ 161,\ 198,\ 270,\ 303,\ 374,\ 419,\ 580,\ 662,\ 756,\ 844,\\[0pt]
1566,\ 2119,\ 2233,\ 2426,\ 2936,\ 3742,\ 4394,\ 4663,\ 5208,\\[0pt]
10462,\ 11000,\ 15923,\ 18564,\ 19157,\ 26869,\ 99723 .
\end{gathered}
```
This list covers only $r\le P(2000)$. It cannot decide whether larger ranges contain further examples with three occurrences or any with four.

## 5. Truncating the deficit and proving completeness on the finite range

1. **Truncate the deficit.** For counts of finite multiplicity on integer plateaus, $Q(L)>0$ and $P$ is nondecreasing, so $r\le P(2000)$ forces $h\le2000$. Also $k\ge12,\ L=2h-k\ge-1$ forces $h\ge6$. The program starts at 5 to include one extra level. For the additional source with denominator √2 we need only even $h\ge6$. We compute $`A_{2,0}(2000)+2=26\,842\,199\,489\,661\,873\,518>P(2000)`$ and exclude all later terms by strict two-step increase. If the minimum sum is an integer $k<12$, then the target is at most 55. Direct verification shows that all counts in this range occur infinitely often. The classification in the inverse counting theorem excludes positive offsets and other corrections for small targets.

2. **Find equal counts first.** List the integer expressions $P(h)+Q(L)$, requiring only $5\le h\le2000,\ -1\le L\le h-2$ for now and postponing the minimum-sum test. Add the candidates with denominator √2 above. For each $h$ sort the terms by increasing $Q$ and merge the sorted sequences without storing the whole table. Skip any count occurring only once or only as a standard pair. The largest remaining candidate count is 266,235,695. Requiring at least three candidates reduces this maximum to 29,217.

3. **Check the minimum-sum condition.** For example, the two candidate pairs $(h,L)$ for 266,235,695 are $(362,354)$ and $(446,91)$. The former requires $g(M)=370$, but the deficit $h$ on this plateau is at most 143 and cannot reach 362. Test each candidate against the minimum sum, discard invalid terms, and remove cases where only a standard pair remains. This leaves 53 counts.

4. **Check the stable columns last.** The largest of these 53 counts is only 99,723, so there is no need to compute the 24 stable columns through $P(2000)$. For denominator 1 use $P$ directly. For denominator parameters $3,5,6,7$ compute through $110,60,45,42$ respectively. Every last term already exceeds 99,723, and no column decreases thereafter. For both columns with denominator parameter 2 check that the terms at $h=120,121$ both exceed 99,723. We use [strict two-step increase](../02-counts-on-a-plateau/injections-and-step-sizes.md), with the two indices controlling the even and odd deficits separately. The even-numerator column [still decreases](../02-counts-on-a-plateau/root-2-last-drop.md) from $122$ to $123$, which does not affect this truncation.

Of the 53 counts, 17 appear in stable columns. For example, three candidate targets for the count 68 pass the minimum-sum test, but $P(29)=68$, so this count must still be classified as occurring infinitely often. The remaining 36 are precisely the 31 exceptional pairs and 5 triples listed above. A fourth occurrence would give at least four terms at the merge stage and would leave more than just a standard pair after the minimum-sum test, so the program could not skip it.

## 6. Reproducing the computation

The program uses only the existing minimum-sum and counting modules of this project. Run the code below from the project's [lab directory](../../../lab/README.md) with Python 3.10 or later. It merges about two million candidates row by row without writing an intermediate table. On successful completion it lists 31 exceptional pairs and 5 triples and ends with “All checks passed”. Keep Python assertions enabled.

For the lattice with denominator √2 the program first forms unrestricted partitions using the even-numerator weights $i(i+1)$. To have $2u$ odd numerators, first include weight $u(u-1)$. The remainder may use at most $2u$ positive squares, filling unused slots with zeros. Each row of t in the code stores the combined possibilities for even numerators and bounded numbers of squares.

To speed up the final check of the stable columns, full computes an entire column at once. Use profiles in counts.py to enumerate the underlying multiplicities at the upper endpoint $n$. If the remainder is $t$, the fixed deficit of the level is $n-t$. Shift the polynomial by $n+2-t$ places and sum. The term at index $h+2$ gives the count at deficit $h$. The program asserts that each multiplicity is at most 120, so the number of underlying multiplicity vectors is bounded by $121^6<2^{42}$. An extra 64 bits beyond the width Series already reserves for each term suffice to prevent carries between coefficients.

~~~python
from math import isqrt
from heapq import merge
from itertools import accumulate, groupby
from functools import cache
from math_ai.theory.counts import Series, profiles, half_series, sqrt2_count, count
from math_ai.theory.prices import H, query, grid

N=2000
def ways(n, cost):
    t=[1]+[0]*n
    for j in range(2,2+isqrt(2*n)):
        b=cost(j)
        if b:
            for i in range(b,n+1): t[i]+=t[i-b]
    return t

P=ways(N,lambda j:j*(j-1)//2)
bad=[0,0]+list(accumulate(ways(N,lambda j:j*(j-2))))
Q=[u-v for u,v in zip(half_series(N),bad)]
order=sorted(range(-1,N-1),key=lambda L:Q[L+1])
assert Q[1]==Q[3]==5 and len(set(Q))==len(Q)-1
assert P[-1]==27791955539139291

def root2(n):
    f=ways(n,lambda j:j*(j-1))
    t=[f.copy() for _ in range(2*isqrt(n)+3)]
    for j in range(1,1+isqrt(n)):
        w=j*j
        for a,b in zip(t,t[1:]):
            for i in range(w,n+1): b[i]+=a[i-w]
    for h in range(6,n+1,2):
        value=2+sum(t[2*u][h-u*(u-1)] for u in range(isqrt(h)+2)
                    if u*(u-1)<=h)
        yield value,2,h,0

E=list(root2(N))
assert E[-1][0]>P[-1] and E==sorted(E)
def row(h):
    for L in order:
        if L<=h-2:
            yield P[h]+Q[L+1],1,h,L

def fixed(g):
    return len(g)==2 and g[0][1:3]==g[1][1:3] and [x[-1] for x in g]==[0,2]

@cache
def maxloss(k):
    top=H(1,k)
    start,_,price,_=query(top)
    assert grid(price)==(1,k)
    return top-start

def actual(d,h,L):
    k=2*h-L if d==1 else 2*h+8
    if k<12: return None
    m=H(d,k)-h
    if d==1: return m if h<=maxloss(k) else None
    return m if grid(query(m)[2])==(2,k) else None

hits={}
last=last3=0
source=merge(E,*(row(h) for h in range(5,N+1)))
for r,g in groupby(source,key=lambda t:t[0]):
    if r>P[-1]: break
    g=list(g)
    if len(g)<2 or fixed(g): continue
    last=r
    if len(g)>=3: last3=r
    real=[(t,m) for t in g if (m:=actual(*t[1:])) is not None]
    if len(real)>=2 and not fixed([t for t,m in real]):
        hits[r]=sorted(m for t,m in real)
print('max',last,last3,max(hits),len(hits),flush=True)
assert last==266235695 and last3==29217 and max(hits)==99723

def full(d,j,n):
    s=Series(n+2,d,64)
    base=s.unlimited(lambda i:d*i*(i+1)//2)
    table={a:s.bounded(lambda i:a*i+d*i*(i-1)//2,120) for a in range(1,d)}
    total=0
    for v,t in profiles(d,n,j):
        assert max(v)<=120 and t<=n+2
        mask=(1<<((t+1)*s.bits))-1
        p=base
        for a,m in enumerate(v,1):
            if m: p=(p*table[a][m])&mask
        total+=p<<((n+2-t)*s.bits)
    return [s.coeff(total,h+2) for h in range(-2,n+1)]

inf=set(P)
for j in range(2):
    a=[sqrt2_count(j,h) for h in range(122)]
    assert min(a[-2:])>max(hits)
    inf.update(a)
for d,n in [(3,110),(5,60),(6,45),(7,42)]:
    for j in range(d):
        a=full(d,j,n)
        assert a[-1]>max(hits)
        inf.update(a)
assert all(count(m) in inf for m in range(1,56))
double=[r for r,u in hits.items() if len(u)==2 and r not in inf]
triple={r:u for r,u in hits.items() if len(u)>=3 and r not in inf}
assert len(hits)==53 and len(double)==31 and len(set(hits)&inf)==17
assert max(double)==99723 and hits[99723]==[23286,32230]
assert triple=={29:[158,611,684],55:[445,966,1199],
                94:[1739,1860,2048],337:[3036,3609,4324],
                874:[5194,6843,7080]}
print('double',double)
print('triple',triple)
print('All checks passed')
~~~
