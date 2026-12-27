# Uniqueness and numerator bounds when $g(M)=p/\sqrt2$

Suppose the minimum sum for target $M$ is $p/\sqrt2$. Write $j=p\bmod 2$ and $h=\lfloor(p-1)^2/4\rfloor-M$. An exact optimizer is a vector satisfying $T(x)=g(M)$ whose floored pairwise products sum to $M$. Up to zeros and permutations there are $N(M)$ exact optimizers in total, of which $K_3(M)$ have at most three distinct positive values.

**We have $K_3(M)=1$ if and only if**
```math
\boxed{(j,h)=(1,0),\ (0,1),\ (0,3),\ (0,7),\ (0,19),\ (0,43).}
```
The six cases first occur at targets $4,11,107,335,1037,2713$, respectively. For example, at [M = 2713](../../05-few-distinct-values/one-optimizer-with-at-most-three-values.md) there are $`1\,125`$ exact optimizers in total, only one of which has at most three distinct positive values.

**How small a numerator bound suffices to exhibit two or three distinct optimizers?** Every coordinate of the selected optimizers can be taken to be an integer multiple of $1/\sqrt2$. The bound applies only to the selected optimizers. Others may contain larger numerators.

- For $K_3\ge2$, the best uniform numerator bound for two optimizers is **33**. The least deficit requiring 33 is $`113\,126\,274\,661`$. Section 4 lists all such deficits and Section 5 finds the first actual target.
- For $K_3\ge3$, the best uniform numerator bound for three optimizers is **85**. The numerator 85 is necessary only for even $p$ and $h=1819$. The smallest such target is $`3\,924\,523`$. Section 6 gives the proof.

## 1. Reduction to even $p$ and odd $h$

By the [minimum-sum formula](../../01-minimum-sum/minimum-sum-formula.md) we have $h\ge0$. First consider lattice optimizers, writing each entry as a numerator divided by $\sqrt2$. By the [partition formula for the square-root-of-2 lattice](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), if there are $2q+j$ odd numerators, then
```math
h=q(q-1+j)+
\sum_{\text{odd numerators }2a+1} a^2+
\sum_{\text{even numerators }2a} a(a-1).
\tag{1}
```
The numerators other than 2 sum to at most $2h+2<p$. Thus the sum can always be completed with copies of 2, using at least one. The two real optimizers outside this lattice can occur only for $p=4k\ge20$ and $h=2k-4$. Then $p$ and $h$ are both even, so they do not affect the conclusions below. The [classification of real optimizers](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) also verifies the small targets.

Complete each of the following lists with copies of 2. Write $a^{[u]}$ for $u$ copies of the numerator $a$.

- $j=0$, $h$ even. Use $4^{[h/2]}$, with or without two additional 1s.
- $j=1$, $h=0$. The only possibility is a single 1.
- $j=1$, $h$ odd. Use $4^{[(h-1)/2]}$ and add either one 3 or three 1s.
- $j=1$, $h=2$. Use $(1,4)$ or $(1,1,3)$.
- $j=1$, even $h\ge4$. Use $(1,4^{[h/2]})$ or $(5,4^{[h/2-2]})$.

It remains to consider $j=0$ with $h$ odd. If there were only one distinct odd numerator, its multiplicity would be even and (1) could not be odd. Thus besides 2 there are exactly two distinct odd numerators $2a+1,2b+1$, where $a>b\ge0$ and the two indices have opposite parity. Both multiplicities $u,2q-u$ are positive and odd. Write
```math
f_c(q)=q(q-1+2c^2),\qquad N=a^2-b^2 .
```
Here $N$ denotes a difference of squares and will serve as the modulus. The equation is $h=f_b(q)+Nu$, equivalently
```math
\boxed{f_b(q) \lt h \lt f_a(q),\qquad f_b(q)\equiv h\pmod N,\qquad q\ge1.}
\tag{2}
```
Choose $n$ so that $n(n-1)<h<n(n+1)$. The endpoints are consecutive numbers of the form $k(k+1)$ and both are even, so $n$ is unique. The pair $(a,b)=(1,0)$ gives exactly one optimizer, with $q=n$ and $u=h-n(n-1)$. Finding a second optimizer is equivalent to requiring $a\ge2$ in (2).

## 2. Constructing a second optimizer from two roots of a congruence

Write
```math
D_c=c^2(c^2-1),\quad n_A=\max(1,D_A/2-1),\quad H(A)=n_A(n_A-1)+1.
```
If $h\ge H(A)$ and $2\le a\le A$, a second optimizer exists whenever the congruence in (2) has at least two distinct roots modulo $N$.

Indeed, $f_c(s-c^2)=s(s-1)-D_c$. Set
```math
q_0=n+1-a^2,\qquad q_1=n+1-b^2=q_0+N .
```
Then $q_0\ge1$ and
```math
f_b(q_1-1)=n(n-1)-D_b \lt h,\qquad
f_a(q_0+1)=(n+2)(n+1)-D_a\ge n(n+1)>h .
```
Thus all $N-1$ integers strictly between the endpoints satisfy the inequalities and miss at most one residue.

The choice $A=19$ suffices to cover every large deficit. The program below tracks odd integers for which a second optimizer has yet to be found by their residue classes modulo $m$. Start with $m=2$ and successively multiply by $3,5,7,11,13,17,19$. For a pair $(a,b)$ write $g=\gcd(m,N)$. If a residue $x\bmod m$ satisfies
```math
\text{for all }i\equiv x\pmod g,\quad f_b(q)\equiv i\pmod N\text{ has at least two roots},
```
the entire residue class can be removed. The program checks this only when the newly added prime divides $N$. Skipping a sieve step can at most leave more cases to check. For $A=19$ no residue classes remain at the end, settling every case with $`h\ge H(19)=4\,222\,205\,463`$.

## 3. Checking the 209,795 deficits left by the sieve

**Order of computation.** Run the Python code in Sections 3–5 in sequence in the same session. Section 4 reuses `classes`, `T` and other definitions from this section. Section 5 also needs `E` from Section 4 and `witness` from this section. Section 6 can be run independently.

Apply the sieve above separately on $H(A)\le h<H(A+1)$ for $1\le A\le18$. For each remaining $h$, search directly for an optimizer with $2\le a\le15$. For a fixed root $r$ of the congruence, first take $Q$ to be the largest nonnegative integer satisfying $f_b(Q)<h$. Since $h$ is odd and $f_b$ takes even values, the integer square-root formula below gives precisely $Q$. Set $q=Q-((Q-r)\bmod N)$. If this is positive and $f_a(q)>h$, the search succeeds. Otherwise all other candidates for this root are smaller and must also fail.

The following Python code uses only the standard library. Its output is `4222205463 209795 [1, 3, 7, 19, 43]`. None of the five remaining cases can have a further optimizer with $a>15$, since (1) requires $a^2\le h$. This completes the classification of uniqueness.

~~~python
from math import gcd, isqrt

P = [3, 5, 7, 11, 13, 17, 19]
T = {}
for a in range(2, 20):
    for b in range(1 - a%2, a, 2):
        N = a*a - b*b
        L = [[] for _ in range(N)]
        for q in range(N):
            L[q*(q - 1 + 2*b*b) % N].append(q)
        T[a, b] = L

def D(a):
    return a*a*(a*a - 1)

def H(A):
    n = max(1, D(A)//2 - 1)
    return n*(n-1) + 1

def classes(A):
    m, R = 2, [1]
    for p in P:
        if p+1 > 2*A:
            break
        R = [y for x in R for y in range(x, m*p, m)]
        m *= p
        for (a,b), L in T.items():
            N = len(L)
            if a <= A and N%p == 0:
                g = gcd(m, N)
                bad = {i%g for i, v in enumerate(L) if len(v) < 2}
                R = [x for x in R if x%g in bad]
    return m, R

def witness(h, limit=15):
    for (a,b), L in T.items():
        if a > limit or a*a > h:
            break
        N, t = len(L), 2*b*b - 1
        for r in L[h%N]:
            Q = (isqrt(t*t + 4*h) - t)//2
            q = Q - (Q-r)%N
            if q > 0 and h < q*(q+t+2*N):
                return a, b, q, (h-q*(q+t))//N

assert classes(19)[1] == []
total, missing = 0, []
for A in range(1, 19):
    m, R = classes(A)
    for x in R:
        for h in range(H(A) + (x-H(A))%m, H(A+1), m):
            total += 1
            if not witness(h):
                missing.append(h)
print(H(19), total, sorted(missing))
~~~

## 4. When a second optimizer requires the numerator 33

We now consider only targets with at least two qualifying optimizers. Let $B$ be the smallest numerator bound allowing us to exhibit two, still requiring each to have at most three distinct positive values.

**We have $B\le33$.** Equality occurs only for $j=0$ and odd $h$. As before, take $n(n-1)<h<n(n+1)$ and write $\delta=n(n+1)-h$. Equality holds if and only if
```math
h\equiv321721\pmod{510510}
```
and all four conditions in a single row of the following table hold simultaneously.

| $\delta$ | $h\bmod19$ | $h\bmod23$ | $h\bmod29$ |
|---:|:---|:---|:---|
| 565 | 4, 16 | 7, 17, 20 | 6, 17, 21, 23, 26, 27, 28 |
| 2645 | 15, 16 | 7, 17, 20, 21 | 1, 6, 7, 17, 21, 23, 24, 26 |
| 4855 | 4, 15 | 15, 17, 21 | 1, 11, 17, 19, 20, 23, 24, 28 |

The three rows give $8514$ pairs $(n\bmod L,\delta)$ modulo $`L=3\,234\,846\,615`$, with $1344,6720,450$ pairs in the respective rows. Thus the number of distinct such deficits up to $Y$ is
```math
\frac{8514}{3\,234\,846\,615}\sqrt Y+O(1).
```
Every fixed odd deficit occurs on a plateau with even $p$ and $g(M)=p/\sqrt2$. For instance, choose a sufficiently large integer $k$ with $`\{k\sqrt2\}>1/2`$. Under $T(x)<k\sqrt2$, the baselines on the integer lattice and on every lattice with $d\ge3$ fall short of $k(k-1)$ by a quantity of order $k$, and the baseline on the square-root-of-2 lattice falls short by $k-1$. By the [error bound of 3 for the maximum](../../01-minimum-sum/minimum-sum-formula.md), the fixed deficit $h$ eventually lies on this plateau.

### Criterion for failure when the congruence has a unique root

Section 3 has already treated $h<H(19)$. Every odd deficit in that range for which uniqueness fails admits a second optimizer with $a\le15$. Now suppose $h\ge H(19)$. For $2\le a\le15$, no root modulo the given modulus means no solution, and at least two roots guarantee a solution. With exactly one root, **there is no solution if and only if**
```math
D_b<\delta \lt D_a,\qquad \delta\equiv D_b\pmod N .
\tag{3}
```
Indeed, the endpoints $q_0,q_1$ in Section 2 are $N$ apart. A residue class can be missed only if it is the class of these two endpoints. Since $f_b(q_1)=n(n+1)-D_b$, this condition is precisely $\delta\equiv D_b\bmod N$. The left endpoint $q_0$ is usable only if $\delta>D_a$, and the right endpoint $q_1$ only if $\delta<D_b$. The odd number $\delta$ cannot equal either of the even numbers $D_a,D_b$. Monotonicity rules out points farther away on either side.

### Reproducing the residue table

Rerun the sieve from Section 3 with $A=15$. This leaves 88 residues $x$ modulo $`m=9\,699\,690`$. For each $x$ there is at least one pair $(a,b)$ with $N\mid m$ and exactly one root of the congruence. Thus if all $a\le15$ fail, (3) already restricts $\delta$ to a finite range. Checking $x+\delta\equiv n(n+1)\pmod p$ for every odd prime $p\mid m$ leaves 16 pairs $(x,\delta)$.

All satisfy $x+\delta\equiv1\bmod5$, so $n\equiv2\bmod5$ and hence $n(n+1)\equiv6\bmod25$. Lift $x$ to residues $y$ modulo $`W=5\cdot23\cdot29\,m`$ and apply this condition modulo 25 together with the conditions modulo 23 and 29. For all pairs with $N\mid W$ check (3) directly. For every remaining $y$ the program verifies the following two facts individually.

- If $2\le a\le15$ and $N\nmid W$, the congruence has no root for any residue modulo $N$ compatible with $y$.
- For $(a,b)=(16,3)$ the congruence modulo $247$ has four roots, guaranteeing a second optimizer.

Finally solve $n(n+1)\equiv y+\delta\bmod p$ for the odd primes $p=3,5,\ldots,29$. The condition modulo 2 is automatic, and the one modulo 25 is already determined by $n\bmod5$. Thus each class of $n$ modulo $L=W/10$ does correspond to a single $y$. The smallest nonnegative representative among the resulting classes of $n$ is $336342$, already above the threshold $n_{19}=64979$ in Section 2, and all three values of $\delta$ are less than $2n$. Hence the classes apply from their first terms. The end of the program checks the Cartesian product of the three residue sets, giving the three rows of the table in this section.

~~~python
m, R = classes(15)
P1 = P + [23, 29]
T1 = [(a,b,L) for (a,b), L in T.items() if a <= 15]
W = 5*23*29*m
trace = {p: {n*(n+1)%p for n in range(p)} for p in P1}

def hole(a,b,d):
    return D(b) < d < D(a) and (d-D(b))%(a*a-b*b) == 0

def succeeds(a,b,L,h,d):
    k = len(L[h%len(L)])
    return k >= 2 or (k == 1 and not hole(a,b,d))

def solve_n(h,d):
    s, Z = 1, [0]
    for p in P1:
        Z = [n for x in Z for n in range(x, s*p, s)
             if (n*(n+1)-h-d)%p == 0]
        s *= p
    return Z

E, mids = set(), []
for x in R:
    B = [(a,b) for a,b,L in T1
         if m%len(L) == 0 and len(L[x%len(L)]) == 1]
    assert B
    lo = max(D(b) for a,b in B)
    hi = min(D(a) for a,b in B)
    for d in range(lo+1, hi, 2):
        if not all(hole(a,b,d) for a,b in B):
            continue
        if any((x+d)%p not in trace[p] for p in P):
            continue
        mids.append((x,d))
        assert (x+d)%5 == 1
        for y in range(x, W, m):
            if (y+d)%25 != 6 or any((y+d)%p not in trace[p] for p in (23,29)):
                continue
            if any(succeeds(a,b,L,y,d) for a,b,L in T1 if W%len(L) == 0):
                continue
            for a,b,L in T1:
                if W%len(L):
                    g = gcd(W, len(L))
                    assert not any(L[y%g::g])
            assert len(T[16,3][y%247]) == 4
            E.update((n,d) for n in solve_n(y,d))

print(m, len(R), len(mids), W//10, len(E))
for d in sorted({d for n,d in E}):
    z = [n for n,k in E if k == d]
    print(d, len(z), min(z))
print(sorted(E)[:3])

for d in sorted({d for n,d in E}):
    hs = [n*(n+1)-d for n,k in E if k == d]
    assert {v%510510 for v in hs} == {321721}
    cols = [sorted({v%p for v in hs}) for p in (19,23,29)]
    rows = {(v%19, v%23, v%29) for v in hs}
    assert len(rows) == len(cols[0])*len(cols[1])*len(cols[2])
    print(d, cols)
~~~

## 5. The smallest target requiring the numerator 33 for a second optimizer

The two smallest pairs $(n,\delta)$ from Section 4 are $(336342,2645)$ and $(717502,565)$. Hence the first deficit and actual target are
```math
h_*=113\,126\,274\,661,\qquad
M_*=12\,797\,554\,492\,901\,358\,439\,145.
```
The minimum sum is $`113\,126\,276\,758\sqrt2`$. The two optimizers below are listed by numerators and multiplicities, with all numerators to be divided by $\sqrt2$.

| Multiplicity of numerator 2 | Second numerator and multiplicity | Third numerator and multiplicity |
|---:|---:|---:|
| 113,125,270,377 | 2,645 copies of 1 | 670,039 copies of 3 |
| 113,120,277,174 | 392,003 copies of 7 | 280,459 copies of 33 |

To find the earliest plateau, let $F_0^-(k)$ denote the maximum of $\Phi(x)$ among the six basic constructions under the constraint that the sum is strictly less than $k\sqrt2$. The square-root-of-2 lattice attains $(k-1)^2$, so a necessary condition for a plateau to contain deficit $`h_*`$ is $`k\ge h_*+2`$. Starting here, find the first $k$ satisfying $`F_0^-(k)<k(k-1)-h_*`$. No earlier plateau contains $`h_*`$ or a larger deficit. The first candidate returned by the program is $`k=113\,126\,276\,758`$, with corresponding target 2096 above $F_0^-(k)$. Under the strict inequality, the maximum of $\Phi(x)$ exceeds the best of the six constructions by at most 3, so $`g(M_*)=k\sqrt2`$ here. The largest possible deficit on this plateau is $`k-2`$, below the second deficit from Section 4. Thus $`M_*`$ is the smallest target sought.

~~~python
n, d = min(E)
h = n*(n+1) - d
print(h, witness(h,16))
def left(k):
    z = []
    for e in (1, 2, 3, 5, 6, 7):
        u, v = divmod(isqrt(2*e*k*k - 1), e)
        z.append(e*u*(u-1)//2 + u*v)
    return max(z)
k = h+2
while left(k) >= k*(k-1)-h:
    k += 1
M = k*(k-1)-h
print(k, M, M-left(k))
~~~

## 6. The best uniform numerator bound for three optimizers

At [M = 3,924,523](../../../reader.html#score/3924523) we have $p=3964$ and $h=1819$. There are exactly three qualifying optimizers, one containing the numerator 85. We prove that for every other target with at least three qualifying optimizers we can select three with all numerators strictly below 85.

First consider the cases that can be checked directly. For $j=1$ or $j=0,h$ even, [Section 3 of the general sieve](small-restricted-counts-on-five-lattices.md) already constructs at least three optimizers with numerators at most 7 when $h>9$. Indeed, when $d=2$ the starting deficit is at most 9, the added numerator is 4, and the general construction needs only 1 and 3. For $h\le9$, (1) directly bounds all lattice numerators by 7. When off-lattice optimizers occur, the even deficit is at least 6, and the table in Section 2 of the general sieve shows that at least three lattice optimizers already exist.

Continue with $j=0,h$ odd, using the notation of the preceding two sections. The pair $(1,0)$ already gives one optimizer. We seek two more. For fixed $(a,b)$, if the congruence modulo $N$ has $k$ roots and $h\ge H(A),\ a\le A$, Section 2 gives at least $\max(k-1,0)$ optimizers. Thus in the sieve of Section 3 we need only replace the indicator by this lower bound, counting each pair of numerators once.

Specifically, take $A=36$. At and above $`H(36)=704\,186\,988\,123`$ there are already two additional optimizers with numerator bound 73. Sieving the lower ranges separately leaves 1,065,658 deficits. First try $a\le22$. Only 18 deficits still lack two additional optimizers. Of these, 15 genuinely have fewer than three, and the other three are as follows.

| Deficit | Least numerator bound for three optimizers |
|---:|---:|
| 1,009 | 57 |
| 1,819 | 85 |
| 2,551 | 83 |

No further optimizer from the same root has been missed. Since $f_b(q+N)-f_a(q)=N(N+2b^2-1)>0$, at most one $q$ in a given residue class lies in the open interval in (2). For each root we need try only the largest candidate $q$. The 15 deficits with fewer than three optimizers are all below $43^2$, so (1) rules out $a\ge43$.

In reproducing the calculation, count each pair of numerators only when the largest listed prime dividing $N$ is added. For current modulus $m$ set $g=\gcd(m,N)$. For a fixed residue modulo $g$ check all possible residues modulo $N$ and take the smallest contribution among them. On a finite interval it is safe to stop the sieve early because each remaining deficit will be checked individually.

~~~python
from math import gcd, isqrt

P = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]
T = {}
for a in range(2, 43):
    for b in range(1 - a%2, a, 2):
        N = a*a - b*b
        L = [[] for _ in range(N)]
        for q in range(N):
            L[q*(q - 1 + 2*b*b) % N].append(q)
        T[a, b] = L

def D(a):
    return a*a*(a*a - 1)

def H(A):
    n = max(1, D(A)//2 - 1)
    return n*(n-1) + 1


def classes2(A):
    m, R = 2, [(1,0)]
    for p in P:
        if p+1 > 2*A:
            break
        R = [(y,c) for x,c in R for y in range(x, m*p, m)]
        m *= p
        for (a,b), L in T.items():
            N = len(L)
            if a <= A and N%p == 0 and all(t<=p or N%t for t in P):
                g = gcd(m, N)
                bound = [min(max(0,len(l)-1) for l in L[i::g]) for i in range(g)]
                R = [(x,c+bound[x%g]) for x,c in R if c+bound[x%g] <2]
        if not R or len(R)>50000 or (A<36 and m>H(A+1)):break
    return m, R
def witness2(h, limit=22):
    count=0
    for (a,b), L in T.items():
        if a > limit or a*a > h:
            break
        N, t = len(L), 2*b*b - 1
        Q = (isqrt(t*t + 4*h) - t)//2
        for r in L[h%N]:
            q = Q - (Q-r)%N
            if q > 0 and h < q*(q+t+2*N):
                count+=1
                if count>=2:return count
    return count

assert not classes2(36)[1]
left=[]
checked=0
for A in range(1,36):
    m, R = classes2(A)
    for x,_ in R:
        for h in range(H(A)+(x-H(A))%m,H(A+1),m):
            checked+=1
            if witness2(h)<2:
                left.append(h)
print(checked,sorted(left))
for h in sorted(left):
    if witness2(h,42)>=2:
        a=next(i for i in range(23,43) if witness2(h,i)>=2)
        print(h,2*a+1)
    else:
        assert h<43**2
~~~
